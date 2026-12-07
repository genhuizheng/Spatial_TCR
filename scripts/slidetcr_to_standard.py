#!/usr/bin/env python3
"""SCP1348 Slide-TCR-seq pucks, melanoma and RCC (Liu et al., Broad Single Cell Portal SCP1348) -> standard schema (METHODS.md
section 2) with A shells. Unit = the Slide-seqV2 bead (10 um, near-hexagonal packing) that the authors annotated (a row of
other/Puck_<puck>_cell_clones.csv); a bead is not a cell and no cell coordinates are made up. Beads in the expression file
without an author row (failed the authors' RCTD step) are counted in the manifest, not converted.

Linkage (metadata/scp1348_samples.tsv, verified before this step): author bead id = expression barcode + "-1" at identical
x, y; the converter re-checks that every author bead is in the expression file with the same coordinates and stops otherwise.

Sources (read only; no pickles):
  expression  MelA_p09: Puck_220408_09_sparse_matrix.npz (+ genenames_barcodes.csv; = matched.digital_expression.txt, which
              validate_standard.py compares in full); MelB: 2022-05-1x_Puck_<puck>.h5ad dense X (integer-valued float32),
              read in row blocks with h5py and stored as int32 CSR. Melanoma pucks without expression in SCP1348
              (220215_11/13/14, 220408_07/08/12): CELLxGENE h5ad (expression_format cellxgene_h5ad; sparse raw integer X,
              symbols = var `gene`, xy = obsm spatial; checked first by scripts/cellxgene_check.py, which found p09 equal to
              the SCP npz on all 28,747 shared genes; CELLxGENE lacks ~2% of genes, 0.11% of p09 counts).
  author      cell_clones.csv: RCTD weights per type (author_w_*), type (author_cell_type), maxw, TRBs (one CDR3 aa per bead
              or empty), CloneSize (beads of the TRB pooled over the patient's pucks), region `spot` (author_region =
              author_structure, verbatim: MelA Lobe1 / Lobe2 / Fibrostromal / TLS, MelB Tumor / Fibrostromal / TLS; the Lobes
              are NOT relabelled Tumor because only 22% / 59% of their beads are typed Tumor). mel09 label files for p09.
  unified     comp_<class> = the authors' RCTD weights summed into 8 classes shared by both patients (CD4 = CD4 + Tfh, Tfh
              exists only in MelA's reference) and divided by their row sum = deconvolution PROPORTIONS (not marker scores).
              The reference has no stromal / endothelial class, so those cells are spread over the 8 classes.
  TCR         the authors' per-bead TRB call (TRBs) = observations. MelB: count = distinct UMIs of that CDR3 on the bead in
              Puck_<puck>_clone_bcumi.csv (bc + "-1"; CDR3 = clones.txt aaSeqImputedCDR3), V/J/nt from the bead's clone(s);
              the full per-UMI table (TRA and TRB) is copied verbatim to tcr_source_raw.parquet. MelA_p09: no per-UMI table
              is deposited, count = NaN (as GSE328481). Co-captured TRA CDR3s on a called bead are listed (co_captured_TRA)
              and are NOT a pairing.
Specimen identity comes from --specimens (metadata/specimens.tsv, author donor ids via CELLxGENE), never from TRB sharing.
Evidence: evidence_tier E0-E3 per observation (support for a T cell on the bead; the author call is kept as is) and
bead_trb_evidence.parquet / qc_trb_evidence.tsv / qc_trb_call_by_umis.tsv (TRB UMIs in the TCR library vs author call vs
T-cell evidence = author T type or >= 1 T-marker transcript).
Tiers: tier_all; tier_productive (no * or _ in the CDR3 aa); tier_T = productive AND author T type (CD4, Tfh, Treg, CD8
Exh., CD8 NonExh.; obs ref_T); tier_T_supported = productive AND (ref_T OR T / TR transcripts on the bead).
A: shell 0 = focal bead; physical rings of --width um to --max-radius; graph shells = Delaunay hops to --max-hops.
"""
import argparse
import ast
import json
import os
import platform
import re
import subprocess
import sys
import time

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from stereo_xcr_to_standard import colsum, file_info  # noqa: E402
from visium_to_standard import T_GENES, TR_CONST, TR_VJ  # noqa: E402
from xenium_shells import build, coverage, delaunay_adjacency, graph_members, physical_members  # noqa: E402

DATASET = "SCP1348"
UM_PER_PX = 0.65  # Slide-seqV2 puck imaging; checked against the 10 um bead pitch (median nearest neighbour, manifest)
HARM = {"B-cell": "B", "B cell": "B", "CD4": "CD4", "Tfh": "Tfh", "Treg": "Treg", "CD8 Exh.": "CD8_Exh",
        "CD8 NonExh.": "CD8_NonExh", "Myeloid": "Myeloid", "Plasma": "Plasma", "Tumor": "Tumor"}
UNIFIED = {"CD4": "CD4", "Tfh": "CD4", "Treg": "Treg", "CD8_Exh": "CD8_Exh", "CD8_NonExh": "CD8_NonExh", "B": "B",
           "Plasma": "Plasma", "Myeloid": "Myeloid", "Tumor": "Tumor"}
CLASSES = ["CD4", "Treg", "CD8_Exh", "CD8_NonExh", "B", "Plasma", "Myeloid", "Tumor"]
COARSE = {"CD4": "T", "Tfh": "T", "Treg": "T", "CD8_Exh": "T", "CD8_NonExh": "T", "B": "B_plasma", "Plasma": "B_plasma",
          "Myeloid": "Myeloid", "Tumor": "Tumour"}
T_TYPES = {"CD4", "Tfh", "Treg", "CD8_Exh", "CD8_NonExh"}
AUTHOR_COLS = ("x", "y", "type", "maxw", "TRBs", "CloneSize", "LogCloneSize", "spot")


def read_author(path):
    d = pd.read_csv(path, index_col=0)
    d.index = d.index.astype(str)
    if not d.index.is_unique:
        sys.exit(f"{path}: duplicated bead ids")
    wcols = [c for c in d.columns if c not in AUTHOR_COLS]
    bad = [c for c in wcols if c not in HARM]
    if bad:
        sys.exit(f"{path}: unknown weight columns {bad}")
    trb = d["TRBs"].dropna().astype(str)
    if trb.str.contains(r"[,;\[\] ]").any():
        sys.exit(f"{path}: more than one TRB in a bead string")
    return d, wcols


def expression(root, r, ids, block=2048):
    """-> (CSR int32 rows = ids, gene names, xy of the expression file for ids (or None), n beads in the file)."""
    f = os.path.join(root, r["expression_file"])
    if r["expression_format"] == "npz_csc":
        z = np.load(f, allow_pickle=False)
        M = sparse.csc_matrix((z["data"], z["indices"], z["indptr"]), shape=tuple(z["shape"]))
        gb = pd.read_csv(os.path.join(root, r["genes_barcodes"]))
        genes = ast.literal_eval(gb["Genes"].iat[0]); bcs = ast.literal_eval(gb["Barcodes"].iat[0])
        M = M.tocsr() if M.shape[0] == len(bcs) else M.T.tocsr()
        bcs = [b if b.endswith("-1") else b + "-1" for b in bcs]
        pos = pd.Index(bcs).get_indexer(ids)
        if (pos < 0).any():
            sys.exit(f"{r['sample']}: {int((pos < 0).sum())} author beads not in {f}")
        X = M[pos]
        n_file, xy = len(bcs), None
    elif r["expression_format"] == "cellxgene_h5ad":
        # CELLxGENE curated h5ad (collection 02b01703; scripts/cellxgene_download.py, checked by scripts/cellxgene_check.py):
        # sparse X of raw integer counts, gene symbols in var `gene` (the authors' symbols), bead xy in obsm['spatial'] (pixels)
        import h5py
        with h5py.File(f, "r") as h:
            dec = lambda ds: [b.decode() if isinstance(b, bytes) else str(b) for b in ds[:]]
            idx = np.array(dec(h["obs"][h["obs"].attrs.get("_index", "_index")]))
            g = h["var"]["gene"]
            genes = list(np.array(dec(g["categories"]), dtype=object)[g["codes"][:]]) if isinstance(g, h5py.Group) else dec(g)
            if len(set(genes)) != len(genes):
                sys.exit(f"{r['sample']}: var gene not unique in {f}")
            x = h["X"]
            if x.attrs.get("encoding-type") != "csr_matrix":
                sys.exit(f"{r['sample']}: expected csr X in {f}")
            M = sparse.csr_matrix((x["data"][:], x["indices"][:], x["indptr"][:]), shape=tuple(x.attrs["shape"]))
            pos = pd.Index(idx).get_indexer(ids)
            if (pos < 0).any():
                sys.exit(f"{r['sample']}: {int((pos < 0).sum())} author beads not in {f}")
            xy = h["obsm"]["spatial"][:][pos].astype(float)
            if (M.data < 0).any() or not np.all(M.data == np.round(M.data)):
                sys.exit(f"{r['sample']}: X is not non-negative integer")
            X = M[pos]
            n_file = len(idx)
    else:
        import h5py
        with h5py.File(f, "r") as h:
            idx = np.array([b.decode() if isinstance(b, bytes) else str(b) for b in h["obs"]["_index"][:]])
            idx = np.array([b if b.endswith("-1") else b + "-1" for b in idx])
            genes = [g.decode() if isinstance(g, bytes) else str(g) for g in h["var"]["_index"][:]]
            pos = pd.Index(idx).get_indexer(ids)
            if (pos < 0).any():
                sys.exit(f"{r['sample']}: {int((pos < 0).sum())} author beads not in {f}")
            xy = np.c_[h["obs"]["x"][:], h["obs"]["y"][:]][pos].astype(float)
            Xd = h["X"]; want = np.zeros(Xd.shape[0], bool); want[pos] = True
            parts, order = [], []
            for s in range(0, Xd.shape[0], block):
                sel = np.where(want[s:s + block])[0]
                if not len(sel):
                    continue
                B = Xd[s:s + block][sel]
                if not np.all(B == np.round(B)) or (B < 0).any():
                    sys.exit(f"{r['sample']}: X is not non-negative integer")
                parts.append(sparse.csr_matrix(B.astype(np.int32))); order.append(s + sel)
            X = sparse.vstack(parts).tocsr()
            order = np.concatenate(order)
            X = X[pd.Index(order).get_indexer(pos)]
            n_file = len(idx)
    X = sparse.csr_matrix(X)
    if X.nnz and not np.all(X.data == np.round(X.data)):
        sys.exit(f"{r['sample']}: expression is not integer")
    return X.astype(np.int32), list(genes), xy, n_file


def read_labels(path):
    with open(path) as fh:
        b = [x.strip().strip('"') for x in fh.readline().strip().split(",")]
        v = [x.strip().strip('"') for x in fh.readline().strip().split(",")]
    b = [x if x.endswith("-1") else x + "-1" for x in b]
    if len(b) != len(v):
        sys.exit(f"{path}: {len(b)} barcodes vs {len(v)} values")
    return pd.Series(v, index=b)


def best_hit(s):
    s = str(s)
    return "" if s in ("nan", "") else s.split(",")[0].split("(")[0].split("*")[0]


def bead_clones(root, r, ids):
    """MelB per-UMI table -> per (bead, TRB CDR3 aa) UMIs and clones; per bead TRA CDR3s. Returns (G, tra, raw, clones)."""
    u = pd.read_csv(os.path.join(root, r["clone_bcumi"]))
    cl = pd.read_csv(os.path.join(root, r["clones_txt"]), sep="\t").set_index("cloneId")
    u["uid"] = u["bc"].astype(str) + "-1"
    u["cdr3_aa"] = u["cloneId"].map(cl["aaSeqImputedCDR3"])
    on = u[u["uid"].isin(set(ids))]
    tb = on[on["chains"] == "TRB"]
    G = tb.groupby(["uid", "cdr3_aa"]).agg(umis=("umi", "nunique"), clone_ids=("cloneId", lambda v: sorted(set(v)))).reset_index()
    G["rank"] = G.groupby("uid")["umis"].rank(ascending=False, method="min")
    G["n_trb_clones_on_bead"] = G.groupby("uid")["cdr3_aa"].transform("size")
    G["bead_trb_umis"] = G.groupby("uid")["umis"].transform("sum")
    G["n_top"] = G.groupby("uid")["rank"].transform(lambda v: int((v == 1).sum()))
    ta = on[on["chains"] == "TRA"]
    tra = ta.groupby("uid")["cdr3_aa"].apply(lambda v: ";".join(sorted(set(v.dropna().astype(str)))))
    return G, tra, u, cl


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sheet", default="metadata/scp1348_samples.tsv")
    ap.add_argument("--root", default="data/raw/SCP1348/SCP1348")
    ap.add_argument("--out", required=True)
    ap.add_argument("--samples", default=None)
    ap.add_argument("--width", type=float, default=10.0)
    ap.add_argument("--max-radius", type=float, default=100.0)
    ap.add_argument("--max-hops", type=int, default=6)
    ap.add_argument("--edge-filter", default="cellcharter+gap", choices=["none", "cellcharter", "cellcharter+gap"])
    ap.add_argument("--edge-percentile", type=float, default=99.0)
    ap.add_argument("--clone-radius", type=float, default=20.0)
    ap.add_argument("--radii", default="20,30,50")
    ap.add_argument("--specimens", default="metadata/specimens.tsv",
                    help="specimen provenance table (scripts/build_specimens.py); every converted section must have a row whose "
                         "patient_id equals the sheet's patient and whose patient_id_source is not inferred")
    args = ap.parse_args()
    SP = pd.read_csv(args.specimens, sep="	", comment="#", dtype=str).fillna("")
    SP = SP[SP["dataset"] == DATASET].set_index("section")
    import anndata as ad
    os.makedirs(args.out, exist_ok=True)
    commit = subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
    sheet = pd.read_csv(args.sheet, sep="\t", comment="#", dtype=str).fillna("")
    if args.samples:
        sheet = sheet[sheet["sample"].isin(args.samples.split(","))]
    for _, r in sheet.iterrows():
        t0 = time.time()
        smp, pat, puck = r["sample"], r["patient"], r["puck"]
        if smp not in SP.index:
            sys.exit(f"{smp}: no row in {args.specimens} (specimen provenance is required before conversion)")
        spec = SP.loc[smp].to_dict()
        if spec["patient_id"] != pat or spec["section_or_puck"] != puck or "inferred" in spec["patient_id_source"].lower():
            sys.exit(f"{smp}: sheet patient/puck {pat}/{puck} disagree with {args.specimens} "
                     f"({spec['patient_id']}/{spec['section_or_puck']}, source {spec['patient_id_source']})")
        d = os.path.join(args.out, smp); os.makedirs(d, exist_ok=True)
        cc_f = os.path.join(args.root, "other", f"Puck_{puck}_cell_clones.csv")
        D, wcols = read_author(cc_f)
        ids = np.array(D.index)
        X, genes, xy_src, n_file = expression(args.root, r, list(ids))
        if xy_src is not None and not np.allclose(xy_src, D[["x", "y"]].to_numpy(float)):
            sys.exit(f"{smp}: expression-file coordinates differ from the author table (linkage check failed)")
        sym = list(genes)
        vn = list(ad.utils.make_index_unique(pd.Index(sym)))
        tot = np.asarray(X.sum(axis=1)).ravel()
        xr, yr = D["x"].to_numpy(float), D["y"].to_numpy(float)
        xy = np.c_[xr, yr] * UM_PER_PX
        keys = np.array([f"{DATASET}:{smp}:{b}" for b in ids])
        typ = D["type"].astype(str).map(lambda t: HARM.get(t, t)).to_numpy()
        if not set(typ) <= set(COARSE):
            sys.exit(f"{smp}: unknown author types {sorted(set(typ) - set(COARSE))}")
        Wr = D[wcols].to_numpy(float)
        Wu = np.zeros((len(D), len(CLASSES)))
        for j, c in enumerate(wcols):
            Wu[:, CLASSES.index(UNIFIED[HARM[c]])] += Wr[:, j]
        ws = Wu.sum(axis=1, keepdims=True)
        comp = np.divide(Wu, ws, out=np.zeros_like(Wu), where=ws > 0)
        T_cnt, t_used = colsum(X, sym, set(T_GENES))
        TRc, tr_c = colsum(X, sym, set(TR_CONST))
        TRvj, _ = colsum(X, sym, regex=TR_VJ)
        PT, _ = colsum(X, sym, {"PTPRC"})
        refT = np.isin(typ, list(T_TYPES))
        obs = pd.DataFrame({
            "unit_id": ids, "dataset": DATASET, "patient": pat, "section": smp, "puck": puck, "unit_type": "slideseq_bead",
            "x_um": xy[:, 0], "y_um": xy[:, 1], "x_raw": xr, "y_raw": yr, "bead_diameter_um": 10.0,
            "total_counts": tot, "gene_counts": tot, "n_genes": np.diff(X.indptr),
            "cluster": typ, "cell_type": typ, "cell_type_fine": typ, "cell_type_coarse": [COARSE[t] for t in typ],
            "cell_type_source": "authors' RCTD bead type (cell_clones.csv `type`; spelling harmonised, e.g. 'B cell' / 'B-cell' -> B)",
            "author_cell_type": D["type"].astype(str).to_numpy(), "author_maxw": D["maxw"].to_numpy(float),
            "author_region": D["spot"].astype(str).to_numpy(), "author_structure": D["spot"].astype(str).to_numpy(),
            "author_trb": D["TRBs"].fillna("").astype(str).to_numpy(), "author_clone_size": D["CloneSize"].to_numpy(float),
            "unit_T_transcripts": T_cnt, "unit_TR_transcripts": TRc + TRvj, "unit_TR_constant": TRc, "unit_PTPRC": PT, "ref_T": refT,
            "specimen_id": spec["specimen_id"], "cancer_type": spec["cancer_type"],
        }, index=pd.Index(keys, name="unit_key"))
        for j, c in enumerate(wcols):
            obs["author_w_" + HARM[c]] = Wr[:, j]
        for j, c in enumerate(CLASSES):
            obs["comp_" + c] = comp[:, j]
        labs = {}
        for k in ("label_filt_tumor", "label_exclusive"):
            if r[k]:
                s = read_labels(os.path.join(args.root, r[k]))
                obs["author_tcr_" + k] = s.reindex(ids).fillna("").astype(str).to_numpy()
                labs[k] = dict(file=r[k], n=len(s), in_units=int(s.index.isin(ids).sum()), values=s.value_counts().to_dict())
        var = pd.DataFrame({"feature_id": sym, "feature_name": sym, "feature_class": "gene",
                            "tcr_gene": [bool(TR_VJ.match(g) or g in TR_CONST) for g in sym]}, index=pd.Index(vn, name="feature"))
        A = ad.AnnData(X=X, obs=obs, var=var)
        tree = cKDTree(xy); nn = tree.query(xy, k=2)[0][:, 1]
        A.uns["coordinates"] = json.dumps(dict(unit="um", scale_to_um=UM_PER_PX, source="cell_clones.csv x / y (pixels) x 0.65 um "
                                               "(Slide-seqV2 puck imaging)", median_nn_um=float(np.median(nn))))
        A.uns["provenance"] = json.dumps(dict(dataset=DATASET, section=smp, patient=pat, puck=puck, converter="slidetcr_to_standard.py",
                                              git_commit=commit, source=r["expression_file"]))
        A.write_h5ad(os.path.join(d, "expression.h5ad"), compression="gzip")

        nq = []
        for rad in [float(x) for x in args.radii.split(",")]:
            cnt = np.array([len(h) for h in tree.query_ball_point(xy, r=rad)])
            nq.append(dict(section=smp, radius_um=rad, median_cells=float(np.median(cnt)), p10=float(np.percentile(cnt, 10)),
                           p90=float(np.percentile(cnt, 90))))
        pd.DataFrame(nq).to_csv(os.path.join(d, "qc_neighbourhood.tsv"), sep="\t", index=False)
        mq = obs.groupby("cell_type").agg(units=("unit_id", "size"), median_counts=("total_counts", "median"),
                                          median_maxw=("author_maxw", "median"),
                                          T_transcripts_ge1=("unit_T_transcripts", lambda v: float((v > 0).mean())),
                                          TR_transcripts_ge1=("unit_TR_transcripts", lambda v: float((v > 0).mean())),
                                          PTPRC_ge1=("unit_PTPRC", lambda v: float((v > 0).mean())),
                                          author_TRB=("author_trb", lambda v: float((v != "").mean()))).reset_index()
        mq.insert(0, "section", smp)
        mq.to_csv(os.path.join(d, "qc_annotation_markers.tsv"), sep="\t", index=False, float_format="%.4f")

        # TCR observations: the authors' per-bead TRB
        ti = np.where(obs["author_trb"].to_numpy() != "")[0]
        Tb = pd.DataFrame(dict(i=ti, uid=ids[ti], cdr3_aa=obs["author_trb"].to_numpy()[ti]))
        rep, raw_n = {}, 0
        if r["clone_bcumi"]:
            G, tra, U, CL = bead_clones(args.root, r, ids)
            Gi = G.set_index(["uid", "cdr3_aa"])
            k_ = pd.MultiIndex.from_arrays([Tb["uid"], Tb["cdr3_aa"]])
            found = k_.isin(Gi.index)
            g = Gi.reindex(k_)
            Tb["count"] = g["umis"].to_numpy(float); Tb["rank_on_bead"] = g["rank"].to_numpy(float)
            Tb["n_trb_clones_on_bead"] = g["n_trb_clones_on_bead"].to_numpy(float); Tb["bead_trb_umis"] = g["bead_trb_umis"].to_numpy(float)
            Tb["umis_tied_top"] = g["n_top"].to_numpy(float)
            cid = g["clone_ids"].to_numpy()
            nseq = "nSeqImputedCDR3" if "nSeqImputedCDR3" in CL else "nSeqCDR3"
            pick = [max(c, key=lambda x: CL.at[x, "cloneCount"]) if isinstance(c, list) else None for c in cid]
            Tb["mixcr_clone_ids"] = [";".join(map(str, c)) if isinstance(c, list) else "" for c in cid]
            Tb["cdr3_nt"] = [str(CL.at[p, nseq]) if p is not None else "" for p in pick]
            for col, src in (("v_gene", "allVHitsWithScore"), ("d_gene", "allDHitsWithScore"), ("j_gene", "allJHitsWithScore"),
                             ("c_gene", "allCHitsWithScore")):
                Tb[col] = [best_hit(CL.at[p, src]) if p is not None else "" for p in pick]
            Tb["co_captured_TRA"] = Tb["uid"].map(tra).fillna("").to_numpy()
            rep = dict(author_cdr3_among_bead_trb_clones=float(found.mean()),
                       author_cdr3_is_top_clone=float((Tb["rank_on_bead"] == 1).mean()),  # ties at the top count as top
                       author_cdr3_is_unique_top_clone=float(((Tb["rank_on_bead"] == 1) & (Tb["umis_tied_top"] == 1)).mean()),
                       beads_with_trb_umis=int(G["uid"].nunique()), author_trb_beads=int(len(Tb)),
                       author_trb_beads_with_tra=float((Tb["co_captured_TRA"] != "").mean()),
                       selection_rule="not reproduced: the authors call a TRB on a subset of the beads with TRB UMIs; "
                                      "neither T type nor a UMI threshold reproduces the subset")
            R = U.drop(columns=["uid", "cdr3_aa"]).copy()
            R.insert(0, "section", smp); R.insert(1, "author_bead", (U["uid"]).isin(set(ids)).to_numpy())
            R.to_parquet(os.path.join(d, "tcr_source_raw.parquet"), index=False); raw_n = len(R)
            count_rule = "distinct UMIs of the author CDR3 (TRB) on the bead in clone_bcumi.csv"
        else:
            for c in ("count", "rank_on_bead", "n_trb_clones_on_bead", "bead_trb_umis"):
                Tb[c] = np.nan
            for c in ("mixcr_clone_ids", "cdr3_nt", "v_gene", "d_gene", "j_gene", "c_gene", "co_captured_TRA"):
                Tb[c] = ""
            count_rule = "NaN: no per-UMI table deposited for this puck"
            G = None
        Tb["clonotype_id"] = DATASET + ":" + pat + ":TRB:" + Tb["cdr3_aa"]
        Tb["clonotype_units"] = Tb["clonotype_id"].map(Tb.groupby("clonotype_id")["i"].nunique()).astype(int)
        isT = refT[Tb["i"].to_numpy()]
        Tb["clonotype_T_units"] = Tb["clonotype_id"].map(Tb[isT].groupby("clonotype_id")["i"].nunique()).fillna(0).astype(int)
        nwin = np.zeros(len(Tb), int); dT = np.full(len(Tb), np.inf)
        for cid_, gg in Tb.groupby("clonotype_id"):
            ui = np.unique(gg["i"].to_numpy()); pts = xy[gg["i"].to_numpy()]
            nwin[gg.index] = np.array([len(h) - 1 for h in cKDTree(xy[ui]).query_ball_point(pts, r=args.clone_radius)])
            uT = ui[refT[ui]]
            if len(uT):
                dd, jj = cKDTree(xy[uT]).query(pts, k=min(2, len(uT)))
                dd = dd.reshape(len(pts), -1); jj = jj.reshape(len(pts), -1)
                self_ = uT[jj[:, 0]] == gg["i"].to_numpy()
                alt = dd[:, 1] if dd.shape[1] > 1 else np.full(len(pts), np.inf)
                dT[gg.index] = np.where(self_, alt, dd[:, 0])
        ii = Tb["i"].to_numpy()
        prod = ~Tb["cdr3_aa"].astype(str).str.contains(r"[*_]").to_numpy()
        Tt, TR = T_cnt[ii], (TRc + TRvj)[ii]
        ev = np.where(isT, "T_label", np.where((Tt > 0) | (TR > 0), "nonT_label_T_transcripts",
                      np.where(dT <= args.clone_radius, "nonT_label_near_same_clone_T",
                               np.where(Tb["clonotype_T_units"] > 0, "nonT_label_clone_seen_in_T", "nonT_label_unexplained"))))
        O = pd.DataFrame(dict(
            dataset=DATASET, patient=pat, section=smp, unit_id=ids[ii], unit_key=keys[ii], unit_type="slideseq_bead",
            x_um=xy[ii, 0], y_um=xy[ii, 1], x_raw=xr[ii], y_raw=yr[ii], assay="slide_tcr_seq", probe="", probe_group="",
            probe_owner="own_patient", chain="TRB", cdr3_aa=Tb["cdr3_aa"].to_numpy(), cdr3_nt=Tb["cdr3_nt"].to_numpy(),
            v_gene=Tb["v_gene"].to_numpy(), d_gene=Tb["d_gene"].to_numpy(), j_gene=Tb["j_gene"].to_numpy(), c_gene=Tb["c_gene"].to_numpy(),
            mixcr_clone_ids=Tb["mixcr_clone_ids"].to_numpy(), clonotype_id=Tb["clonotype_id"].to_numpy(), clone_group="",
            count=Tb["count"].to_numpy(float), count_rule=count_rule, rank_on_bead=Tb["rank_on_bead"].to_numpy(float),
            n_trb_clones_on_bead=Tb["n_trb_clones_on_bead"].to_numpy(float), bead_trb_umis=Tb["bead_trb_umis"].to_numpy(float),
            author_clone_size=obs["author_clone_size"].to_numpy()[ii], productive=prod, n_cdr3_in_unit=1,
            cell_type=typ[ii], cell_type_fine=typ[ii], cell_type_coarse=obs["cell_type_coarse"].to_numpy()[ii],
            author_cell_type=obs["author_cell_type"].to_numpy()[ii], author_maxw=obs["author_maxw"].to_numpy()[ii], in_t_cluster=isT,
            call_rule="authors' per-bead TRB call (SCP1348 other/Puck_<puck>_cell_clones.csv TRBs)",
            probe_valid=True, probe_strict=isT & prod, tcr_bearing_cell=True, strict_cell=isT & prod,
            tier_T=isT & prod, tier_T_supported=(isT | (Tt > 0) | (TR > 0)) & prod, tier_all=True, tier_productive=prod,
            structural_annotation=obs["author_structure"].to_numpy()[ii], origin_evidence=ev,
            unit_T_transcripts=Tt, unit_TR_transcripts=TR, unit_total_counts=tot[ii],
            clonotype_units=Tb["clonotype_units"].to_numpy(), clonotype_T_units=Tb["clonotype_T_units"].to_numpy(),
            dist_nearest_same_clone_T_um=np.where(np.isfinite(dT), dT, np.nan), same_clone_units_within_r=nwin,
            clone_radius_um=args.clone_radius, co_captured_TRA=Tb["co_captured_TRA"].to_numpy(),
            pairing_status="unpaired: one TRB per bead; TRA CDR3s on the same 10 um bead are co-capture, not pairing",
            paired_chain="", paired_cdr3_aa=""))
        for k in labs:
            O["author_tcr_" + k] = obs["author_tcr_" + k].to_numpy()[ii]
        # evidence tiers (author calls kept as deposited; the tier only says what independent support the bead has)
        O["specimen_id"] = spec["specimen_id"]; O["cancer_type"] = spec["cancer_type"]
        O["t_evidence"] = np.where(isT, "author_T_type", np.where(Tt > 0, "T_marker_transcripts",
                                   np.where(TR > 0, "TR_transcripts_only", "none")))
        O["evidence_tier"] = np.where(~prod, "E0_nonproductive", np.where(isT, "E1_called_on_author_T_bead",
                                      np.where((Tt > 0) | (TR > 0), "E2_called_T_or_TR_transcripts", "E3_called_no_T_evidence")))
        O["evidence_tier_rule"] = ("E1 productive author call on an author-T (RCTD) bead; E2 productive call on a non-T bead with >= 1 "
                                   "T-marker or TR transcript; E3 productive call without either; E0 nonproductive CDR3")
        # bead layer: three separate concepts per author bead (TRB UMIs in the TCR library / author call / T-cell evidence)
        called = obs["author_trb"].to_numpy() != ""
        tev = refT | (T_cnt > 0)
        Bd = pd.DataFrame(dict(section=smp, unit_key=keys, unit_id=ids, author_called=called, author_cdr3=obs["author_trb"].to_numpy(),
                               ref_T=refT, T_marker_transcripts=T_cnt, TR_transcripts=TRc + TRvj, total_counts=tot,
                               t_cell_evidence=tev, cell_type=typ))
        if G is not None:
            gb = G.sort_values(["uid", "umis"], ascending=[True, False]).groupby("uid")
            top = gb.first()
            Bd["trb_umis"] = Bd["unit_id"].map(G.groupby("uid")["umis"].sum()).fillna(0).to_numpy(float)
            Bd["n_trb_clones"] = Bd["unit_id"].map(G.groupby("uid").size()).fillna(0).to_numpy(float)
            Bd["top_cdr3"] = Bd["unit_id"].map(top["cdr3_aa"]).fillna("").to_numpy()
            Bd["top_cdr3_umis"] = Bd["unit_id"].map(top["umis"]).fillna(0).to_numpy(float)
            Bd["has_trb_umi"] = Bd["trb_umis"] > 0
            Bd["trb_umi_layer"] = "clone_bcumi.csv (TRB rows, distinct umi per bead x CDR3)"
        else:
            for c in ("trb_umis", "n_trb_clones", "top_cdr3_umis"):
                Bd[c] = np.nan
            Bd["top_cdr3"] = ""; Bd["has_trb_umi"] = pd.array([pd.NA] * len(Bd), dtype="boolean")
            Bd["trb_umi_layer"] = "not deposited for this puck"
        keep_b = Bd["author_called"] | (Bd["has_trb_umi"].fillna(False).astype(bool)) | (Bd["TR_transcripts"] > 0)
        Bd[keep_b.to_numpy()].to_parquet(os.path.join(d, "bead_trb_evidence.parquet"), index=False)
        hu = Bd["has_trb_umi"].astype("string").fillna("not_deposited")
        qe = (pd.DataFrame(dict(has_trb_umi=hu, author_called=Bd["author_called"], t_cell_evidence=Bd["t_cell_evidence"]))
              .value_counts().rename("beads").reset_index())
        qe.insert(0, "section", smp)
        qe.to_csv(os.path.join(d, "qc_trb_evidence.tsv"), sep="	", index=False)
        if G is not None:
            bins = pd.cut(Bd["trb_umis"], [-0.5, 0.5, 1.5, 2.5, 4.5, 9.5, np.inf], labels=["0", "1", "2", "3-4", "5-9", ">=10"])
            qu = Bd.groupby([bins, Bd["t_cell_evidence"]], observed=False).agg(beads=("unit_id", "size"),
                                                                          called=("author_called", "sum")).reset_index()
            qu = qu.rename(columns={"trb_umis": "bead_trb_umis_bin"})
            qu["called_frac"] = qu["called"] / qu["beads"].where(qu["beads"] > 0)
            qu.insert(0, "section", smp)
            qu.to_csv(os.path.join(d, "qc_trb_call_by_umis.tsv"), sep="	", index=False, float_format="%.4f")
        O.to_parquet(os.path.join(d, "tcr_observations.parquet"), index=False)
        O.to_csv(os.path.join(d, "tcr_observations.tsv"), sep="\t", index=False, float_format="%.5g")
        qo = O.groupby(["chain", "origin_evidence", "productive"]).agg(observations=("unit_key", "size"), units=("unit_key", "nunique"),
                                                                       clonotypes=("clonotype_id", "nunique"),
                                                                       umis=("count", lambda v: v.sum(min_count=1))).reset_index()
        qo.insert(0, "section", smp)
        qo.to_csv(os.path.join(d, "qc_tcr_origin.tsv"), sep="\t", index=False, float_format="%.4g")

        made, K = [], int(np.floor(args.max_radius / args.width + 1e-9))
        width = args.width
        occ = float(np.quantile(nn, 0.99))
        adj, elen, _, eqc = delaunay_adjacency(xy, None, args.edge_filter, args.edge_percentile, occ, tree)
        eqc.update(median_edge_kept_um=float(np.median(elen)), median_nn_um=float(np.median(nn)))
        json.dump(eqc, open(os.path.join(d, "edge_filter.json"), "w"), indent=1)
        focal = np.unique(ii)
        if len(focal):
            tcr_unit = np.zeros(len(keys), float); tcr_unit[focal] = 1
            clos = sorted(O["clonotype_id"].unique()); cpos = {c: j for j, c in enumerate(clos)}
            Pm = sparse.csr_matrix((np.ones(len(O)), (ii, [cpos[c] for c in O["clonotype_id"]])), shape=(len(keys), len(clos)))
            Pm.data[:] = 1
            Sm = (Pm @ Pm[focal].T).tocsc()

            def share(fidx, c):
                out = np.zeros(len(c))
                order = np.argsort(fidx, kind="stable"); fs = fidx[order]
                b = np.searchsorted(fs, np.arange(len(focal) + 1))
                for k in range(len(focal)):
                    sel = order[b[k]:b[k + 1]]
                    out[sel] = np.isin(c[sel], Sm.indices[Sm.indptr[k]:Sm.indptr[k + 1]])
                return out

            cov = coverage(tree, xy, focal, width, K, occ)
            for scheme, (n_shell, members) in (("physical", (K + 1, physical_members(tree, xy, focal, width, K))),
                                                ("graph", (args.max_hops + 1, graph_members(adj, xy, focal, args.max_hops)))):
                raw, lognorm, st_ = build(focal, n_shell, members, X, np.arange(X.shape[1]), tcr_unit, share)
                fi = np.repeat(np.arange(len(focal)), n_shell); sh = np.tile(np.arange(n_shell), len(focal)); fc = focal[fi]
                so = pd.DataFrame(dict(sample=smp, focal_key=keys[fc], focal_cell_id=ids[fc], focal_strict=np.where(refT[fc], "yes", "no"),
                                       focal_cell_type=typ[fc], shell=sh, scheme=scheme))
                if scheme == "physical":
                    ri = np.where(sh == 0, 0.0, (sh - 1) * width); ro = np.where(sh == 0, 0.0, sh * width)
                    so["r_inner_um"], so["r_outer_um"] = ri, ro
                    so["area_um2"] = np.where(sh == 0, np.nan, np.pi * (ro ** 2 - ri ** 2)); so["coverage"] = cov[fi, sh]
                else:
                    so["r_inner_um"] = so["r_outer_um"] = so["area_um2"] = so["coverage"] = np.nan
                so["n_cells"] = st_["n_cells"]; so["n_cells_with_counts"] = st_["n_nonzero"]; so["gene_counts"] = st_["gene_total"]
                so["dist_median_um"] = st_["dmed"]; so["dist_max_um"] = st_["dmax"]
                so["n_tcr_cells"] = st_["n_tcr"] - (sh == 0); so["n_same_probe_cells"] = st_["same"] - (sh == 0)
                so.index = pd.Index([f"{k}:{scheme}:{s_}" for k, s_ in zip(so["focal_key"], so["shell"])], name="shell_key")
                Sd = ad.AnnData(X=raw, obs=so, var=var.copy())
                Sd.layers["lognorm"] = lognorm.astype(np.float32)
                cfg = dict(dataset=DATASET, sample=smp, unit="slideseq_bead (n_cells = beads)", width_um=width,
                           width_rule="~1 bead pitch (10 um beads)", n_physical_rings=K, max_radius_um=args.max_radius,
                           max_hops=args.max_hops, edge_filter=args.edge_filter, edge_percentile=args.edge_percentile, edge_filter_qc=eqc,
                           coverage_occupancy_um=occ, n_focal=int(len(focal)), focal_rule="every author bead with a TRB call",
                           n_same_probe_cells="beads sharing the focal bead's TRB clonotype", python=platform.python_version())
                Sd.uns["shell_definition"] = json.dumps(cfg)
                Sd.write_h5ad(os.path.join(d, f"shells_{scheme}.h5ad"), compression="gzip")
                made.append(scheme)
                nc = st_["n_cells"].reshape(len(focal), n_shell)
                print(f"  {scheme}: {raw.shape[0]} rows ({len(focal)} focal x {n_shell}); median beads per shell "
                      + " ".join(f"{int(np.median(nc[:, s_]))}" for s_ in range(n_shell)), flush=True)
        srcs = [file_info(cc_f), file_info(os.path.join(args.root, r["expression_file"]))]
        for k in ("genes_barcodes", "label_filt_tumor", "label_exclusive", "clone_bcumi", "clones_txt"):
            if r[k]:
                srcs.append(file_info(os.path.join(args.root, r[k])))
        dge = os.path.join(args.root, "other", f"Puck_{puck}.matched.digital_expression.txt")
        man = dict(dataset=DATASET, section=smp, patient=pat, puck=puck,
                   platform="Slide-seqV2 (10 um beads) + Slide-TCR-seq TCR enrichment from the same beads (SCP1348)", unit_type="slideseq_bead",
                   n_units=int(A.n_obs), n_features=int(A.n_vars), source_slideseq=dict(
                       root=args.root, expression_format=r["expression_format"], expression_file=os.path.join(args.root, r["expression_file"]),
                       genes_barcodes=os.path.join(args.root, r["genes_barcodes"]) if r["genes_barcodes"] else "",
                       dge_text=dge if os.path.exists(dge) else "", cell_clones=cc_f,
                       clone_bcumi=os.path.join(args.root, r["clone_bcumi"]) if r["clone_bcumi"] else "",
                       clones_txt=os.path.join(args.root, r["clones_txt"]) if r["clones_txt"] else "",
                       labels={k: os.path.join(args.root, r[k]) for k in ("label_filt_tumor", "label_exclusive") if r[k]}),
                   beads_in_expression_file=int(n_file), beads_not_annotated_by_authors=int(n_file - A.n_obs),
                   linkage=dict(rule="author bead id = expression barcode + '-1'" + (" at identical x, y (re-checked)" if xy_src is not None else
                                                                                       " (npz barcodes; coordinates only in the author table)"),
                                patient_rule=f"author donor id ({spec['patient_id_source']}); TRB sharing between pucks is NOT used for identity"),
                   specimen=spec,
                   coordinates=dict(unit="um", scale_to_um=UM_PER_PX, scale_rule="Slide-seqV2 0.65 um per pixel",
                                    median_nn_um=float(np.median(nn)), p10_nn_um=float(np.percentile(nn, 10))),
                   author_annotation=dict(types=pd.Series(D["type"]).value_counts().to_dict(), region=obs["author_region"].value_counts().to_dict(),
                                          weight_columns=wcols, weight_rowsum_median=float(np.median(Wr.sum(axis=1))), labels=labs),
                   unified=dict(rule="comp_c = sum of the authors' RCTD weights of the types in class c / row sum (deconvolution proportion)",
                                classes=CLASSES, map={c: UNIFIED[HARM[c]] for c in wcols}),
                   tcr=dict(call_rule="authors' per-bead TRB (cell_clones.csv TRBs)", count_rule=count_rule,
                            n_observations=int(len(O)), n_tcr_bearing_cells=int(O["unit_key"].nunique()), n_units_TRB=int(O["unit_key"].nunique()),
                            n_units_TRB_T=int(O.loc[O["tier_T"], "unit_key"].nunique()), productive_obs=int(O["productive"].sum()),
                            umis=float(O["count"].sum(min_count=1)), clonotypes=int(O["clonotype_id"].nunique()),
                            reproduction=rep, raw_umi_rows=raw_n, origin_evidence=O.groupby("origin_evidence").size().to_dict()),
                   ref_T_rule="author RCTD type in CD4 / Tfh / Treg / CD8 Exh. / CD8 NonExh.", n_ref_T=int(refT.sum()),
                   markers=dict(T=t_used, TR_constant=tr_c), shells=made, shell_width_um=width, shell_rings=K, sources=srcs,
                   converter="scripts/slidetcr_to_standard.py", git_commit=commit, created=time.strftime("%Y-%m-%dT%H:%M:%S"),
                   versions=dict(anndata=ad.__version__, pandas=pd.__version__, numpy=np.__version__))
        json.dump(man, open(os.path.join(d, "manifest.json"), "w"), indent=1, default=str)
        row = dict(dataset=DATASET, section=smp, patient=pat, puck=puck, n_units=A.n_obs, n_genes=A.n_vars, beads_in_file=n_file,
                   median_counts=float(np.median(tot)), median_nn_um=float(np.median(nn)), n_ref_T=int(refT.sum()), frac_ref_T=float(refT.mean()),
                   n_tcr_observations=len(O), n_tcr_units=int(O["unit_key"].nunique()), n_TRB_units_T=man["tcr"]["n_units_TRB_T"],
                   productive_obs=int(O["productive"].sum()), trb_umis=float(O["count"].sum(min_count=1)), n_clonotypes=int(O["clonotype_id"].nunique()),
                   raw_umi_rows=raw_n, author_cdr3_in_bead_clones=rep.get("author_cdr3_among_bead_trb_clones", np.nan),
                   author_cdr3_top_clone=rep.get("author_cdr3_is_top_clone", np.nan),
                   author_cdr3_unique_top=rep.get("author_cdr3_is_unique_top_clone", np.nan), ring_width_um=width, rings=K, shells=",".join(made),
                   types=";".join(f"{k}:{v}" for k, v in pd.Series(typ).value_counts().items()),
                   regions=";".join(f"{k}:{v}" for k, v in obs["author_region"].value_counts().items()))
        pd.DataFrame([row]).to_csv(os.path.join(d, "section_row.tsv"), sep="\t", index=False)
        print(f"{smp}: {A.n_obs} beads ({n_file} in file); nn {np.median(nn):.1f} um; ref T {refT.mean():.0%}; {len(O)} TRB obs "
              f"({int(prod.sum())} productive, {int((isT & prod).sum())} tier_T); reproduction {rep.get('author_cdr3_among_bead_trb_clones', '-')} "
              f"/ top {rep.get('author_cdr3_is_top_clone', '-')}; raw UMI rows {raw_n}; {time.time() - t0:.0f} s", flush=True)
    parts = [os.path.join(args.out, s_, "section_row.tsv") for s_ in sorted(os.listdir(args.out))
             if os.path.exists(os.path.join(args.out, s_, "section_row.tsv"))]
    pd.concat([pd.read_csv(p_, sep="\t") for p_ in parts]).to_csv(os.path.join(args.out, "sections.tsv"), sep="\t", index=False)
    print(f"done -> {args.out} ({len(parts)} sections)")


if __name__ == "__main__":
    main()
