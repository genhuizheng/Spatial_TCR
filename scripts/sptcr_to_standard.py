#!/usr/bin/env python3
"""GSE238071 SPTCR-seq (long-read spatial TCR, Kada Benotmane et al. 2023) + Dryad h70rxwdmj Visium (Ravi et al. 2022)
-> standard schema (METHODS.md section 2) with A shells. Unit = the Visium spot (55 um, 100 um lattice); no cell
coordinates are made up. Same spot conventions as scripts/visium_to_standard.py (GSE179572), whose helpers are reused.

Linkage (metadata/gse238071_samples.tsv, verified before this step by scripts/sptcr_match_check.py): each SPTCR sample
belongs to the same-name Dryad *_T_ST section. The converter re-checks it: the authors' per-spot table must hold exactly
the section's in-tissue spots, otherwise the section stops.

Sources (read only):
  expression  data/extracted/dryad_h70rxwdmj_visium/<section>/filtered_feature_bc_matrix.h5 + spatial/ (extracted
              byte-for-byte from data/raw/dryad_h70rxwdmj/10XVisium_2.zip by sptcr_match_check.py; sizes re-checked)
  TCR         OSF 65y3t Processed_SPTCR_seq.rds = the authors' processed TRB calls per spot (`spot_TCR`), their clone
              table (`clones`, TCR-BERT cluster `bert`) and per-spot summary (`Clonality_Index`). Read with
              scripts/rds_read.py (no R). The table repeats rows; the authors' per-spot TCR_UMI is reproduced by taking,
              per (spot, CDR3 aa), the maximum `expression` over repeated rows and summing (agreement reported per section).
  raw TCR     GEO GSE238071 CSV (all loci TRA/TRB/TRD/TRG, before the authors' filtering) copied verbatim per section to
              tcr_source_raw.parquet (UKF260: GEO file is 0 bytes, none). Not used as observations.
  author      OSF Processed_SPTCR_seq_Histology.rds: IVY GAP histology per spot (author_ivy), the authors' TCR spot class
              (author_tcr_class: NoTcell / undetermined / Diverse / Clonal), Clonality_Index, TCR_UMI, number_clones,
              Diversity_index; Dryad spatial/Tab_GeneSet_<id>.csv module scores where present (author_program_*).
              author_structure = IVY grouped: Tumor (IVY_CT, CTmvp, CTpan, CTpnz, CThbv = cellular tumour), Infiltrating
              (IVY_IT), LeadingEdge (IVY_LE), Necrosis (IVY_Necrosis). This is the tumour reference for B2.
  unified     marker-score proportions (metadata/visium_marker_classes_GSE238071.tsv), as GSE179572. NOT cell fractions.

TCR observations: one row per (spot, TRB CDR3 aa) of the authors' processed table; count = UMIs (rule above). The
authors define clones by CDR3 aa; V/D/J and the TCR-BERT cluster are kept (all distinct values listed). No TRA/TRB
pairing exists at spot level. Quality: productive = no stop (*) or frameshift (_) in the CDR3 aa; v_identity_min is
kept (UKF334's processed calls include V identities ~50%). Tiers: tier_all; tier_productive; tier_T = productive AND
the spot passes the T reference rule (CD3D/E/G + CD2 + CD247 UMIs >= --t-min; obs ref_T, used by spatial_b2.py
--ref-col ref_T); tier_T_supported = productive AND (ref_T or TR transcripts); tier_author_tcell = the authors' spot class
is Diverse or Clonal.
A: shell 0 = focal spot; physical rings of --width um (110 = 1.1 x spacing: ring k = k-th hexagonal ring) to
--max-radius; graph shells = Delaunay hops to --max-hops.
"""
import argparse
import hashlib
import json
import os
import platform
import re
import subprocess
import sys
import time
import zipfile

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rds_read import read_rds, to_py  # noqa: E402
from stereo_xcr_to_standard import colsum, file_info  # noqa: E402
from visium_to_standard import SPOT_UM, T_GENES, TR_CONST, TR_VJ, lattice_um_per_px, marker_positions  # noqa: E402
from xenium_shells import build, coverage, delaunay_adjacency, graph_members, physical_members  # noqa: E402

DATASET = "GSE238071"
IVY_GROUP = {"IVY_CT": "Tumor", "IVY_CTmvp": "Tumor", "IVY_CTpan": "Tumor", "IVY_CTpnz": "Tumor", "IVY_CThbv": "Tumor",
             "IVY_IT": "Infiltrating", "IVY_LE": "LeadingEdge", "IVY_Necrosis": "Necrosis"}


def read_positions_csv(path):
    raw = open(path).read().strip().splitlines()
    lines = [l.split(",") for l in raw]
    if lines[0][0] == "barcode":
        lines = lines[1:]
    P = pd.DataFrame(lines, columns=["barcode", "in_tissue", "array_row", "array_col", "pxl_row", "pxl_col"])
    for c in P.columns[1:]:
        P[c] = P[c].astype(int)
    return P.set_index("barcode")


def load_processed(path, hist):
    """Authors' processed list -> {histology sample: element}; elements are matched by their spot set (no order assumed)."""
    X = to_py(read_rds(path))
    hs = {k: set(g["barcodes"]) for k, g in hist.groupby("sample")}
    out = {}
    for i, x in enumerate(X):
        s = set(x["Clonality_Index"]["barcodes"])
        m = [k for k, v in hs.items() if v == s]
        if len(m) != 1:
            sys.exit(f"processed element {i}: spot set matches {len(m)} histology samples")
        out[m[0]] = dict(x, index=i)
    return out


def observations(st, bc):
    """Authors' spot_TCR -> one row per (spot, CDR3 aa); count = max expression over repeated rows (authors' TCR_UMI rule)."""
    st = st.copy()
    st["barcodes"] = st["barcodes"].astype(str)
    n_out = int((~st["barcodes"].isin(set(bc))).sum())
    st = st[st["barcodes"].isin(set(bc))]
    uj = lambda v: ";".join(sorted({str(x) for x in v if str(x) not in ("nan", "None")}))
    agg = dict(count=("expression", "max"), source_rows=("expression", "size"), v_gene=("V", lambda v: v.mode().iat[0] if len(v) else ""),
               d_gene=("D", lambda v: v.mode().iat[0] if v.notna().any() else ""), j_gene=("J", lambda v: v.mode().iat[0] if len(v) else ""),
               v_genes=("V", uj), j_genes=("J", uj), tcrbert_leiden=("tcrbert_leiden", uj),
               v_identity_min=("v_identity", "min"), j_identity_min=("j_identity", "min"))
    if "valid" in st:
        agg["valid_min"] = ("valid", "min")
    T = st.groupby(["barcodes", "CDR3_aa"], as_index=False).agg(**agg).rename(columns={"barcodes": "barcode", "CDR3_aa": "cdr3_aa"})
    if "valid_min" not in T:
        T["valid_min"] = np.nan
    return T, n_out


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sheet", default="metadata/gse238071_samples.tsv")
    ap.add_argument("--raw", default="data/raw")
    ap.add_argument("--extract", default="data/extracted/dryad_h70rxwdmj_visium")
    ap.add_argument("--zip", default="data/raw/dryad_h70rxwdmj/10XVisium_2.zip")
    ap.add_argument("--processed", default="data/raw/osf_65y3t/Processed_SPTCR_seq.rds")
    ap.add_argument("--histology", default="data/raw/osf_65y3t/Processed_SPTCR_seq_Histology.rds")
    ap.add_argument("--markers", default="metadata/visium_marker_classes_GSE238071.tsv")
    ap.add_argument("--out", required=True)
    ap.add_argument("--samples", default=None)
    ap.add_argument("--width", type=float, default=110.0)
    ap.add_argument("--max-radius", type=float, default=660.0)
    ap.add_argument("--max-hops", type=int, default=6)
    ap.add_argument("--edge-filter", default="cellcharter+gap", choices=["none", "cellcharter", "cellcharter+gap"])
    ap.add_argument("--edge-percentile", type=float, default=99.0)
    ap.add_argument("--clone-radius", type=float, default=110.0)
    ap.add_argument("--t-min", type=int, default=1)
    ap.add_argument("--radii", default="110,210,310")
    args = ap.parse_args()
    import anndata as ad
    import scanpy as sc
    os.makedirs(args.out, exist_ok=True)
    commit = subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
    sheet = pd.read_csv(args.sheet, sep="\t", comment="#", dtype=str).fillna("")
    if args.samples:
        sheet = sheet[sheet["sample"].isin(args.samples.split(","))]
    mk = pd.read_csv(args.markers, sep="\t", comment="#", dtype=str)
    classes = list(mk["class"])
    hist = to_py(read_rds(args.histology))
    hist["barcodes"] = hist["barcodes"].astype(str)
    proc = load_processed(args.processed, hist)
    zsize = {m.filename: m.file_size for m in zipfile.ZipFile(args.zip).infolist()}

    data = {}
    for _, r in sheet.iterrows():
        d = os.path.join(args.extract, r["dryad_section"])
        h5 = os.path.join(d, "filtered_feature_bc_matrix.h5")
        A0 = sc.read_10x_h5(h5)
        gid = A0.var["gene_ids"].astype(str).to_numpy(); sym = np.array(A0.var_names.astype(str)); A0.var_names_make_unique()
        X = sparse.csr_matrix(A0.X)
        if X.nnz and not np.all(X.data == np.round(X.data)):
            sys.exit(f"{r['sample']}: X is not integer")
        X = X.astype(np.int32)
        tot = np.asarray(X.sum(axis=1)).ravel()
        L = X.astype(np.float32).multiply(1e4 / np.maximum(tot, 1)[:, None]).tocsr(); L.data = np.log1p(L.data)
        pos, dup_res = marker_positions(sym, gid, {g for m in mk['markers'] for g in m.split(',')})
        S = np.zeros((X.shape[0], len(classes)), np.float32); used = {}
        for j, (c, genes) in enumerate(zip(mk["class"], mk["markers"])):
            idx = [pos[g] for g in genes.split(",") if g in pos]
            used[c] = [sym[i] for i in idx]
            S[:, j] = np.asarray(L[:, idx].mean(axis=1)).ravel() if idx else 0
        data[r["sample"]] = (A0, X, gid, sym, tot, S, used, d, h5)
    q99 = np.quantile(np.vstack([v[5] for v in data.values()]), 0.99, axis=0)
    q99 = np.where(q99 > 0, q99, 1.0)

    for _, r in sheet.iterrows():
        t0 = time.time()
        smp, pat = r["sample"], r["patient"]
        A0, X, gid, sym, tot, S, used, dsrc, h5 = data[smp]
        d = os.path.join(args.out, smp); os.makedirs(d, exist_ok=True)
        pos_f = os.path.join(dsrc, "spatial", "tissue_positions_list.csv")
        sf_f = os.path.join(dsrc, "spatial", "scalefactors_json.json")
        extracted = [h5, pos_f, sf_f]
        for f in extracted:
            member = f"10XVisium 2/#{r['dryad_section']}/outs/" + os.path.relpath(f, dsrc).replace(os.sep, "/")
            if zsize.get(member) != os.path.getsize(f):
                sys.exit(f"{smp}: extracted {f} size differs from the zip member {member}")
        P = read_positions_csv(pos_f); sf = json.load(open(sf_f))
        bc = np.array(A0.obs_names.astype(str))
        if not P.index.is_unique or not pd.Index(bc).isin(P.index).all():
            sys.exit(f"{smp}: barcodes missing from tissue positions")
        H = hist[hist["sample"] == r["histology_sample"]].set_index("barcodes")
        intis = set(P.index[P["in_tissue"] == 1])
        if set(H.index) != intis:
            sys.exit(f"{smp}: authors' spot set != in-tissue spots of {r['dryad_section']} (linkage check failed)")
        Pp = P.loc[bc]
        scale, n_pairs = lattice_um_per_px(P)
        diam_um = float(sf["spot_diameter_fullres"]) * scale
        xy = np.c_[Pp["pxl_col"].to_numpy(float), Pp["pxl_row"].to_numpy(float)] * scale
        keys = np.array([f"{DATASET}:{smp}:{b}" for b in bc])
        W = np.minimum(S / q99, 1.0); ws = W.sum(axis=1, keepdims=True)
        comp = np.divide(W, ws, out=np.zeros_like(W), where=ws > 0)
        dom = np.where(ws.ravel() > 0, np.array(classes)[comp.argmax(axis=1)], "exclude")
        cmap = dict(zip(mk["class"], mk["coarse"]))
        T_cnt, t_used = colsum(X, list(sym), set(T_GENES))
        TRc, tr_c = colsum(X, list(sym), set(TR_CONST))
        TRvj, _ = colsum(X, list(sym), regex=TR_VJ)
        PT, _ = colsum(X, list(sym), {"PTPRC"})
        refT = T_cnt >= args.t_min
        Hb = H.reindex(bc)
        obs = pd.DataFrame({
            "unit_id": bc, "dataset": DATASET, "patient": pat, "section": smp, "gsm": r["gsm"], "dryad_section": r["dryad_section"],
            "unit_type": "visium_spot", "x_um": xy[:, 0], "y_um": xy[:, 1], "x_raw": Pp["pxl_col"].to_numpy(), "y_raw": Pp["pxl_row"].to_numpy(),
            "array_row": Pp["array_row"].to_numpy(), "array_col": Pp["array_col"].to_numpy(), "in_tissue": Pp["in_tissue"].to_numpy(),
            "spot_diameter_um": SPOT_UM, "total_counts": tot, "gene_counts": tot, "n_genes": np.diff(X.indptr),
            "cluster": dom, "cell_type": dom, "cell_type_fine": dom, "cell_type_coarse": [cmap.get(t, "exclude") for t in dom],
            "cell_type_source": "unified marker-score proportions (" + os.path.basename(args.markers) + "); no author cell-type spot labels",
            "unit_T_transcripts": T_cnt, "unit_TR_transcripts": TRc + TRvj, "unit_TR_constant": TRc, "unit_PTPRC": PT, "ref_T": refT,
            "author_ivy": Hb["Histology_IVY"].astype(str).to_numpy(),
            "author_structure": Hb["Histology_IVY"].astype(str).map(IVY_GROUP).fillna("unassigned").to_numpy(),
            "author_tcr_class": Hb["TCR_prams"].astype(str).to_numpy(), "author_clonality_index": Hb["Clonality_Index"].to_numpy(float),
            "author_tcr_umi": Hb["TCR_UMI"].to_numpy(float), "author_number_clones": Hb["number_clones"].to_numpy(float),
            "author_diversity_index": Hb["Diversity_index"].to_numpy(float),
        }, index=pd.Index(keys, name="unit_key"))
        sid = r["histology_sample"].split("_")[0]
        gs = os.path.join(dsrc, "spatial", f"Tab_GeneSet_{sid}_T.csv")
        if os.path.exists(gs):
            G = pd.read_csv(gs).drop(columns=["Unnamed: 0"], errors="ignore").set_index("barcodes")
            for c in G.columns:
                obs["author_program_" + re.sub(r"[^A-Za-z0-9]+", "_", c).strip("_")] = G[c].reindex(bc).to_numpy(float)
            extracted.append(gs)
        for j, c in enumerate(classes):
            obs[f"score_{c}"] = S[:, j]; obs[f"comp_{c}"] = comp[:, j]
        vn = list(A0.var_names.astype(str))
        var = pd.DataFrame({"feature_id": gid, "feature_name": sym, "feature_class": "gene",
                            "tcr_gene": [bool(TR_VJ.match(g) or g in TR_CONST) for g in sym]}, index=pd.Index(vn, name="feature"))
        A = ad.AnnData(X=X, obs=obs, var=var)
        A.uns["coordinates"] = json.dumps(dict(unit="um", scale_to_um=scale, source=f"tissue_positions_list.csv pxl_col / pxl_row x 100 um / "
                                               f"median lattice-neighbour pixel distance ({n_pairs} pairs)", spot_diameter_um=SPOT_UM,
                                               spot_diameter_fullres_at_lattice_scale_um=diam_um))
        A.uns["provenance"] = json.dumps(dict(dataset=DATASET, section=smp, patient=pat, converter="sptcr_to_standard.py", git_commit=commit, source=h5))
        A.write_h5ad(os.path.join(d, "expression.h5ad"), compression="gzip")

        tree = cKDTree(xy); nn = tree.query(xy, k=2)[0][:, 1]
        nq = []
        for rad in [float(x) for x in args.radii.split(",")]:
            cnt = np.array([len(h) for h in tree.query_ball_point(xy, r=rad)])
            nq.append(dict(section=smp, radius_um=rad, median_cells=float(np.median(cnt)), p10=float(np.percentile(cnt, 10)),
                           p90=float(np.percentile(cnt, 90))))
        pd.DataFrame(nq).to_csv(os.path.join(d, "qc_neighbourhood.tsv"), sep="\t", index=False)
        mq = obs.groupby("cell_type").agg(units=("unit_id", "size"), median_counts=("total_counts", "median"),
                                          T_transcripts_ge1=("unit_T_transcripts", lambda v: float((v > 0).mean())),
                                          TR_transcripts_ge1=("unit_TR_transcripts", lambda v: float((v > 0).mean())),
                                          PTPRC_ge1=("unit_PTPRC", lambda v: float((v > 0).mean())), ref_T=("ref_T", "mean")).reset_index()
        mq.insert(0, "section", smp)
        mq.to_csv(os.path.join(d, "qc_annotation_markers.tsv"), sep="\t", index=False, float_format="%.4f")

        # TCR observations: the authors' processed TRB calls
        pr = proc[r["histology_sample"]]
        Tb, n_out = observations(pr["spot_TCR"], bc)
        ii = pd.Index(bc).get_indexer(Tb["barcode"]); Tb["i"] = ii
        Tb["clonotype_id"] = DATASET + ":" + pat + ":TRB:" + Tb["cdr3_aa"]
        cl = pr["clones"].drop_duplicates("CDR3_aa").set_index("CDR3_aa")
        Tb["author_bert_cluster"] = Tb["cdr3_aa"].map(cl["bert"])
        Tb["clone_group"] = np.where(Tb["author_bert_cluster"].notna(),
                                     DATASET + ":" + pat + ":TRB:bert" + Tb["author_bert_cluster"].fillna(-1).astype(int).astype(str), "")
        Tb["author_clone_reads"] = Tb["cdr3_aa"].map(cl["reads"]); Tb["author_clone_nr_spots"] = Tb["cdr3_aa"].map(cl["nr_spots"])
        Tb["clonotype_units"] = Tb["clonotype_id"].map(Tb.groupby("clonotype_id")["i"].nunique()).astype(int)
        Tb["n_cdr3_in_unit"] = Tb.groupby("i")["cdr3_aa"].transform("size")
        nwin = np.zeros(len(Tb), int)
        for cid, g in Tb.groupby("clonotype_id"):
            ui = np.unique(g["i"].to_numpy())
            nwin[g.index] = np.array([len(h) - 1 for h in cKDTree(xy[ui]).query_ball_point(xy[g["i"].to_numpy()], r=args.clone_radius)])
        Tb["same_clone_units_within_r"] = nwin
        prod = ~Tb["cdr3_aa"].astype(str).str.contains(r"[*_]")
        Tt, TR = T_cnt[ii], (TRc + TRvj)[ii]
        ev = np.where(Tt >= args.t_min, "spot_T_transcripts", np.where(TR > 0, "spot_TR_transcripts_only",
                      np.where(nwin > 0, "spot_near_same_clone", "spot_no_T_evidence")))
        acls = obs["author_tcr_class"].to_numpy()[ii]
        O = pd.DataFrame(dict(
            dataset=DATASET, patient=pat, section=smp, unit_id=bc[ii], unit_key=keys[ii], unit_type="visium_spot",
            x_um=xy[ii, 0], y_um=xy[ii, 1], x_raw=Pp["pxl_col"].to_numpy()[ii], y_raw=Pp["pxl_row"].to_numpy()[ii],
            assay="sptcr_seq_long_read", probe="", probe_group="", probe_owner="own_patient", chain="TRB",
            cdr3_aa=Tb["cdr3_aa"].to_numpy(), cdr3_nt="", v_gene=Tb["v_gene"].astype(str).to_numpy(), d_gene=Tb["d_gene"].astype(str).to_numpy(),
            j_gene=Tb["j_gene"].astype(str).to_numpy(), v_genes=Tb["v_genes"].to_numpy(), j_genes=Tb["j_genes"].to_numpy(),
            clonotype_id=Tb["clonotype_id"].to_numpy(), clone_group=Tb["clone_group"].to_numpy(),
            author_bert_cluster=Tb["author_bert_cluster"].to_numpy(float), author_tcrbert_leiden=Tb["tcrbert_leiden"].to_numpy(),
            author_clone_reads=Tb["author_clone_reads"].to_numpy(float), author_clone_nr_spots=Tb["author_clone_nr_spots"].to_numpy(float),
            count=Tb["count"].to_numpy(float), source_rows=Tb["source_rows"].to_numpy(), v_identity_min=Tb["v_identity_min"].to_numpy(float),
            j_identity_min=Tb["j_identity_min"].to_numpy(float), valid_min=Tb["valid_min"].to_numpy(float), productive=prod.to_numpy(),
            n_cdr3_in_unit=Tb["n_cdr3_in_unit"].to_numpy(), cell_type=dom[ii], cell_type_fine=dom[ii],
            cell_type_coarse=obs["cell_type_coarse"].to_numpy()[ii], in_t_cluster=refT[ii],
            call_rule="authors' processed SPTCR-seq TRB call on the spot barcode (OSF 65y3t Processed_SPTCR_seq.rds spot_TCR); "
                      "count = max expression over repeated rows per (spot, CDR3 aa)",
            probe_valid=True, probe_strict=refT[ii] & prod.to_numpy(), tcr_bearing_cell=True, strict_cell=refT[ii] & prod.to_numpy(),
            tier_T=refT[ii] & prod.to_numpy(), tier_T_supported=(refT[ii] | (TR > 0)) & prod.to_numpy(), tier_all=True,
            tier_productive=prod.to_numpy(), tier_author_tcell=np.isin(acls, ["Diverse", "Clonal"]),
            author_tcr_class=acls, author_ivy=obs["author_ivy"].to_numpy()[ii], structural_annotation=obs["author_structure"].to_numpy()[ii],
            origin_evidence=ev, unit_T_transcripts=Tt, unit_TR_transcripts=TR, unit_total_counts=tot[ii],
            clonotype_units=Tb["clonotype_units"].to_numpy(), clonotype_T_units=Tb["clonotype_id"].map(
                Tb[refT[ii]].groupby("clonotype_id")["i"].nunique()).fillna(0).astype(int).to_numpy(),
            same_clone_units_within_r=nwin, clone_radius_um=args.clone_radius,
            pairing_status="unpaired: spot-level TRB; the authors' processed table has no TRA, and TRA/TRB in one spot would be co-capture",
            paired_chain="", paired_cdr3_aa=""))
        O.to_parquet(os.path.join(d, "tcr_observations.parquet"), index=False)
        O.to_csv(os.path.join(d, "tcr_observations.tsv"), sep="\t", index=False, float_format="%.5g")
        qo = O.groupby(["chain", "origin_evidence", "productive"]).agg(observations=("unit_key", "size"), units=("unit_key", "nunique"),
                                                                       clonotypes=("clonotype_id", "nunique"), umis=("count", "sum")).reset_index()
        qo.insert(0, "section", smp)
        qo.to_csv(os.path.join(d, "qc_tcr_origin.tsv"), sep="\t", index=False, float_format="%.4g")
        # reproduction of the authors' per-spot summary
        ours = O.groupby("unit_id").agg(umi=("count", "sum"), n=("cdr3_aa", "size")).reindex(bc).fillna(0)
        rep = dict(tcr_umi_equal=float(np.mean(ours["umi"].to_numpy() == obs["author_tcr_umi"].fillna(0).to_numpy())),
                   tcr_umi_spearman=float(pd.Series(ours["umi"].to_numpy()).corr(pd.Series(obs["author_tcr_umi"].fillna(0).to_numpy()), method="spearman")),
                   number_clones_equal=float(np.mean(ours["n"].to_numpy() == obs["author_number_clones"].fillna(0).to_numpy())))
        # verbatim raw GEO calls (all loci) for provenance
        raw_n = 0
        if r["geo_csv"]:
            R = pd.read_csv(os.path.join(args.raw, r["geo_csv"]), low_memory=False)
            R.insert(0, "section", smp); R.insert(1, "in_tissue_spot", R["barcode"].astype(str).isin(intis))
            R.to_parquet(os.path.join(d, "tcr_source_raw.parquet"), index=False); raw_n = len(R)
            raw_loci = R.groupby("Locus").size().to_dict()
        else:
            raw_loci = {}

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
                so = pd.DataFrame(dict(sample=smp, focal_key=keys[fc], focal_cell_id=bc[fc], focal_strict=np.where(refT[fc], "yes", "no"),
                                       focal_cell_type=dom[fc], shell=sh, scheme=scheme))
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
                cfg = dict(dataset=DATASET, sample=smp, unit="visium_spot (n_cells = spots)", width_um=width,
                           width_rule="1.1 x spot spacing (ring k = k-th hexagonal ring)", n_physical_rings=K, max_radius_um=args.max_radius,
                           max_hops=args.max_hops, edge_filter=args.edge_filter, edge_percentile=args.edge_percentile, edge_filter_qc=eqc,
                           coverage_occupancy_um=occ, n_focal=int(len(focal)), focal_rule="every in-tissue spot with >= 1 processed TRB call",
                           n_same_probe_cells="spots sharing >= 1 TRB clonotype with the focal spot", python=platform.python_version())
                Sd.uns["shell_definition"] = json.dumps(cfg)
                Sd.write_h5ad(os.path.join(d, f"shells_{scheme}.h5ad"), compression="gzip")
                made.append(scheme)
                nc = st_["n_cells"].reshape(len(focal), n_shell)
                print(f"  {scheme}: {raw.shape[0]} rows ({len(focal)} focal x {n_shell}); median spots per shell "
                      + " ".join(f"{int(np.median(nc[:, s_]))}" for s_ in range(n_shell)), flush=True)
        srcs = [file_info(f) for f in extracted] + [file_info(args.processed), file_info(args.histology)]
        if r["geo_csv"]:
            srcs.append(file_info(os.path.join(args.raw, r["geo_csv"])))
        man = dict(dataset=DATASET, section=smp, patient=pat, gsm=r["gsm"], dryad_section=r["dryad_section"],
                   platform="10x Visium (55 um spots) + SPTCR-seq long-read TCR from the same cDNA (Kada Benotmane 2023)", unit_type="visium_spot",
                   n_units=int(A.n_obs), n_features=int(A.n_vars), source_10x_h5=h5, source_positions_csv=pos_f, source_dryad_zip=args.zip,
                   source_tcr_processed=args.processed, source_histology=args.histology, processed_list_index=int(pr["index"]),
                   source_tcr_raw_geo=os.path.join(args.raw, r["geo_csv"]) if r["geo_csv"] else "GEO file is 0 bytes (UKF260)",
                   linkage=dict(rule="authors' per-spot spot set == in-tissue spots of the Dryad section (re-checked here)",
                                jaccard_hist=r["jaccard_hist"], jaccard_geo=r["jaccard_geo"], spearman_same=r["spearman_same"]),
                   coordinates=dict(unit="um", scale_to_um=scale, scale_rule="100 um / median lattice-neighbour pixel distance",
                                    lattice_pairs=n_pairs, spot_diameter_fullres=float(sf["spot_diameter_fullres"]),
                                    spot_diameter_fullres_um_at_lattice_scale=diam_um, median_nn_um=float(np.median(nn))),
                   author_annotation=dict(ivy=obs["author_ivy"].value_counts().to_dict(), structure=obs["author_structure"].value_counts().to_dict(),
                                          tcr_class=obs["author_tcr_class"].value_counts().to_dict(),
                                          programs=[c for c in obs.columns if c.startswith("author_program_")]),
                   marker_classes=used, marker_duplicates_resolved=dup_res, marker_q99=dict(zip(classes, map(float, q99))),
                   tcr=dict(call_rule="authors' processed TRB per spot; count = max over repeated rows per (spot, CDR3 aa)",
                            n_observations=int(len(O)), n_tcr_bearing_cells=int(O["unit_key"].nunique()), n_units_TRB=int(O["unit_key"].nunique()),
                            n_units_TRB_T=int(O.loc[O["tier_T"], "unit_key"].nunique()), productive_obs=int(O["productive"].sum()),
                            source_rows=int(len(pr["spot_TCR"])), rows_outside_tissue=n_out, umis=float(O["count"].sum()),
                            clonotypes=int(O["clonotype_id"].nunique()), clone_groups=int(O.loc[O["clone_group"] != "", "clone_group"].nunique()),
                            authors_spot_summary_reproduced=rep, raw_geo_rows=raw_n, raw_geo_loci=raw_loci,
                            origin_evidence=O.groupby("origin_evidence").size().to_dict()),
                   ref_T_rule=f"CD3D/E/G+CD2+CD247 UMIs >= {args.t_min}", n_ref_T=int(refT.sum()), markers=dict(T=t_used, TR_constant=tr_c),
                   shells=made, shell_width_um=width, shell_rings=K, sources=srcs, converter="scripts/sptcr_to_standard.py", git_commit=commit,
                   created=time.strftime("%Y-%m-%dT%H:%M:%S"),
                   versions=dict(anndata=ad.__version__, scanpy=sc.__version__, pandas=pd.__version__, numpy=np.__version__))
        json.dump(man, open(os.path.join(d, "manifest.json"), "w"), indent=1, default=str)
        row = dict(dataset=DATASET, section=smp, patient=pat, n_units=A.n_obs, n_genes=A.n_vars, median_counts=float(np.median(tot)),
                   median_nn_um=float(np.median(nn)), n_ref_T=int(refT.sum()), frac_ref_T=float(refT.mean()), n_tcr_observations=len(O),
                   n_tcr_units=int(O["unit_key"].nunique()), n_TRB_units_T=man["tcr"]["n_units_TRB_T"], productive_obs=int(O["productive"].sum()),
                   trb_umis=float(O["count"].sum()), n_clonotypes=int(O["clonotype_id"].nunique()), raw_geo_rows=raw_n,
                   author_tcr_umi_equal=rep["tcr_umi_equal"], author_number_clones_equal=rep["number_clones_equal"],
                   ivy_tumor_frac=float((obs["author_structure"] == "Tumor").mean()), ring_width_um=width, rings=K, shells=",".join(made),
                   dominant_classes=";".join(f"{k}:{v}" for k, v in pd.Series(dom).value_counts().items()))
        pd.DataFrame([row]).to_csv(os.path.join(d, "section_row.tsv"), sep="\t", index=False)
        print(f"{smp}: {A.n_obs} spots; nn {np.median(nn):.1f} um; ref T {refT.mean():.0%}; {len(O)} TRB obs ({int(prod.sum())} productive) in "
              f"{O['unit_key'].nunique()} spots; authors' TCR_UMI equal {rep['tcr_umi_equal']:.3f}, number_clones equal "
              f"{rep['number_clones_equal']:.3f}; raw GEO rows {raw_n}; {time.time() - t0:.0f} s", flush=True)
    parts = [os.path.join(args.out, s_, "section_row.tsv") for s_ in sorted(os.listdir(args.out))
             if os.path.exists(os.path.join(args.out, s_, "section_row.tsv"))]
    pd.concat([pd.read_csv(p_, sep="\t") for p_ in parts]).to_csv(os.path.join(args.out, "sections.tsv"), sep="\t", index=False)
    print(f"done -> {args.out} ({len(parts)} sections)")


if __name__ == "__main__":
    main()
