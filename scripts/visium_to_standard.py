#!/usr/bin/env python3
"""GSE179572 (Visium + spatial TRB-seq, 6 brain metastases, Sudmeier/Hudson 2022) -> standard schema (METHODS.md section 2),
with A shells. The unit is the Visium spot (55 um, 100 um centre spacing); no cell coordinates are made up.

Read-only on data/raw and outputs/visium_tcr; writes --out/<section>/ only. One section per patient.

Sources (checked 2026-12-07): filtered_feature_bc_matrix.h5 (in-tissue spots, integer UMI counts, 36,601 genes with
some duplicated names: var_names made unique, gene_ids kept as feature_id); spatial.tar.gz (tissue_positions_list.csv
without header = barcode, in_tissue, array_row, array_col, pxl_row_in_fullres, pxl_col_in_fullres; scalefactors_json
spot_diameter_fullres). Coordinates: x_um = pxl_col * s, y_um = pxl_row * s, s = 100 um / median pixel distance between
lattice neighbours (same array_row, array_col + 2; Visium centre spacing 100 um). The scalefactors' spot_diameter_fullres
is NOT used for the scale: at the lattice scale it is ~65 um, not the 55 um spot (first run 1200154 used 55 / diameter and
gave an 84.5 um spacing; superseded). It is kept in the manifest. TRB: outputs/visium_tcr/<pt>/spot_clone_long.tsv (our reproduction of the published pipeline,
whhudson/spatialTCR + MiXCR, test output matched the authors'); rows with chain TRB only (IG chains are BCR). Spots
outside the tissue are counted in the manifest and not kept. Matched scTCR links: outputs/sctcr_link/spot_links.tsv
(exact TRB CDR3 nt match to the patient's own 10x VDJ; gives the cell-level TRA of the linked clonotype).

Annotation tracks:
  author   none deposited (GEO has matrices + spatial folders only); author_* columns are absent, stated in the manifest
  unified  marker-score proportions (metadata/visium_marker_classes_GSE179572.tsv): score = mean log1p(CP10k) of the
           class markers, weight = min(score / dataset q99, 1), comp_<class> = weight / sum. NOT cell fractions.
           cell_type = cell_type_coarse = dominant class; spots with no marker signal = "exclude".
xenium_niches.py --soft-prefix comp_ uses comp_* as each spot's own composition.

TCR observations: one row per (spot, TRB CDR3 nt) in tissue; count = UMIs. Evidence (a description, not a call):
  unit_T_transcripts   CD3D/E/G + CD2 + CD247 UMIs in the spot;  unit_TR_transcripts  TRAC/TRBC/TR[AB][VJ] UMIs
  origin_evidence  spot_T_transcripts | spot_TR_transcripts_only | spot_near_same_clone | spot_no_T_evidence
  sc_linked / sc_links / sc_tra_cdr3_aa   matched single-cell clonotype (TRA from the same single cell = a real pair)
Tiers: tier_T = the spot passes the T reference rule (unit_T_transcripts >= --t-min; the same rule defines the T
reference spots `ref_T` in obs used by spatial_b2.py --ref-col ref_T); tier_T_supported = tier_T or TR transcripts;
tier_all = every in-tissue observation; tier_sc_linked = clonotype found in the patient's scTCR.
A: shell 0 = the focal spot; physical rings of --width um (default 110 = 1.1 x spot spacing, so ring k holds the k-th
hexagonal neighbour ring); graph shells = Delaunay hops on spot centres (hop k = hex ring k) to --max-hops.
"""
import argparse
import json
import os
import platform
import re
import subprocess
import sys
import tarfile
import time

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from xenium_shells import build, coverage, delaunay_adjacency, graph_members, physical_members  # noqa: E402
from stereo_xcr_to_standard import colsum, file_info  # noqa: E402

DATASET = "GSE179572"
T_GENES = ["CD3D", "CD3E", "CD3G", "CD2", "CD247"]
TR_CONST = ["TRAC", "TRBC1", "TRBC2"]
TR_VJ = re.compile(r"^TR[AB][VJ]\d")
SPOT_UM = 55.0


# A symbol that names two 10x features (GRCh38-2020-A: RGS5 = ENSG00000143248 HGNC gene and ENSG00000232995) must not
# silently resolve to whichever feature comes last (Atlas v2.1 finding, METHODS §14.2): marker symbols map to the
# declared canonical gene id; a duplicated marker symbol without a declaration stops the converter.
CANONICAL_GENE_IDS = {"RGS5": "ENSG00000143248"}


def marker_positions(sym, gid, marker_genes):
    """symbol -> feature index for the marker genes; duplicated symbols resolved by CANONICAL_GENE_IDS.
    Returns (pos, resolution) with resolution = {symbol: {"used": id, "ignored": [ids]}} for every duplicated marker."""
    pos, res = {}, {}
    sym = np.asarray(sym); gid = np.asarray(gid)
    for g in marker_genes:
        idx = np.where(sym == g)[0]
        if len(idx) == 0:
            continue
        if len(idx) == 1:
            pos[g] = int(idx[0]); continue
        want = CANONICAL_GENE_IDS.get(g)
        hit = [int(i) for i in idx if gid[i] == want]
        if not hit:
            sys.exit(f"marker symbol {g} names {len(idx)} features ({', '.join(gid[idx])}) and has no canonical id in CANONICAL_GENE_IDS")
        pos[g] = hit[0]
        res[g] = dict(used=str(gid[hit[0]]), ignored=[str(gid[i]) for i in idx if i != hit[0]])
    return pos, res


def read_spatial(tar_path):
    with tarfile.open(tar_path, "r:gz") as tf:
        names = {os.path.basename(m.name): m for m in tf.getmembers() if m.isfile()}
        sf = json.load(tf.extractfile(names["scalefactors_json.json"]))
        pos_name = "tissue_positions_list.csv" if "tissue_positions_list.csv" in names else "tissue_positions.csv"
        raw = tf.extractfile(names[pos_name]).read().decode()
    lines = [l.split(",") for l in raw.strip().splitlines()]
    if lines[0][0] == "barcode":
        lines = lines[1:]
    P = pd.DataFrame(lines, columns=["barcode", "in_tissue", "array_row", "array_col", "pxl_row", "pxl_col"])
    for c in P.columns[1:]:
        P[c] = P[c].astype(int)
    return P.set_index("barcode"), sf, pos_name


def lattice_um_per_px(P):
    """100 um / median pixel distance between horizontal lattice neighbours (array_col + 2, same array_row), all spots."""
    q = P.reset_index().set_index(["array_row", "array_col"])[["pxl_row", "pxl_col"]]
    nb = q.copy(); nb.index = pd.MultiIndex.from_arrays([q.index.get_level_values(0), q.index.get_level_values(1) - 2])
    j = q.join(nb, rsuffix="_nb", how="inner")
    d = np.hypot(j["pxl_row"] - j["pxl_row_nb"], j["pxl_col"] - j["pxl_col_nb"])
    return 100.0 / float(np.median(d)), int(len(d))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sheet", default="metadata/gse179572_samples.tsv")
    ap.add_argument("--raw", default="data/raw")
    ap.add_argument("--markers", default="metadata/visium_marker_classes_GSE179572.tsv")
    ap.add_argument("--links", default="outputs/sctcr_link/spot_links.tsv")
    ap.add_argument("--out", required=True)
    ap.add_argument("--samples", default=None)
    ap.add_argument("--width", type=float, default=110.0, help="um ring width (1.1 x 100 um spot spacing)")
    ap.add_argument("--max-radius", type=float, default=660.0)
    ap.add_argument("--max-hops", type=int, default=6)
    ap.add_argument("--edge-filter", default="cellcharter+gap", choices=["none", "cellcharter", "cellcharter+gap"])
    ap.add_argument("--edge-percentile", type=float, default=99.0)
    ap.add_argument("--clone-radius", type=float, default=110.0, help="um: neighbouring spots")
    ap.add_argument("--t-min", type=int, default=1, help="T reference rule: CD3D/E/G+CD2+CD247 UMIs in the spot >= this")
    ap.add_argument("--radii", default="110,210,310", help="um, neighbourhood sizes (spots) reported for B1")
    args = ap.parse_args()
    import anndata as ad
    import scanpy as sc
    os.makedirs(args.out, exist_ok=True)
    commit = subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
    sheet = pd.read_csv(args.sheet, sep="\t", dtype=str)
    if args.samples:
        sheet = sheet[sheet["sample"].isin(args.samples.split(","))]
    mk = pd.read_csv(args.markers, sep="\t", comment="#", dtype=str)
    classes = list(mk["class"])
    links = pd.read_csv(args.links, sep="\t", dtype=str) if os.path.exists(args.links) else pd.DataFrame()

    # pass 1: matrices and marker scores (q99 of each class over every in-tissue spot of the dataset)
    data = {}
    for _, r in sheet.iterrows():
        A0 = sc.read_10x_h5(os.path.join(args.raw, r["h5"]))
        gid = A0.var["gene_ids"].astype(str).to_numpy()
        sym = np.array(A0.var_names.astype(str))
        A0.var_names_make_unique()
        X = sparse.csr_matrix(A0.X)
        if X.nnz and not np.all(X.data == np.round(X.data)):
            sys.exit(f"{r['sample']}: X is not integer")
        X = X.astype(np.int32)
        tot = np.asarray(X.sum(axis=1)).ravel()
        L = X.astype(np.float32).multiply(1e4 / np.maximum(tot, 1)[:, None]).tocsr(); L.data = np.log1p(L.data)
        pos, dup_res = marker_positions(sym, gid, {g for m in mk['markers'] for g in m.split(',')})
        S = np.zeros((X.shape[0], len(classes)), np.float32)
        used = {}
        for j, (c, genes) in enumerate(zip(mk["class"], mk["markers"])):
            idx = [pos[g] for g in genes.split(",") if g in pos]
            used[c] = [sym[i] for i in idx]
            S[:, j] = np.asarray(L[:, idx].mean(axis=1)).ravel() if idx else 0
        data[r["sample"]] = (A0, X, gid, sym, tot, S, used)
    q99 = np.quantile(np.vstack([v[5] for v in data.values()]), 0.99, axis=0)
    q99 = np.where(q99 > 0, q99, 1.0)

    rows_sec = []
    for _, r in sheet.iterrows():
        t0 = time.time()
        smp, pat = r["sample"], r["patient"]
        A0, X, gid, sym, tot, S, used = data[smp]
        d = os.path.join(args.out, smp)
        os.makedirs(d, exist_ok=True)
        P, sf, pos_name = read_spatial(os.path.join(args.raw, r["spatial_tar"]))
        bc = np.array(A0.obs_names.astype(str))
        if not P.index.is_unique or not pd.Index(bc).isin(P.index).all():
            sys.exit(f"{smp}: barcodes missing from tissue positions")
        Pp = P.loc[bc]
        if (Pp["in_tissue"] != 1).any():
            print(f"  {smp}: {(Pp['in_tissue'] != 1).sum()} matrix spots flagged out of tissue (kept as in the matrix)")
        scale, n_pairs = lattice_um_per_px(P)
        diam_um = float(sf["spot_diameter_fullres"]) * scale
        xy = np.c_[Pp["pxl_col"].to_numpy(float), Pp["pxl_row"].to_numpy(float)] * scale
        keys = np.array([f"{DATASET}:{smp}:{b}" for b in bc])
        W = np.minimum(S / q99, 1.0)
        ws = W.sum(axis=1, keepdims=True)
        comp = np.divide(W, ws, out=np.zeros_like(W), where=ws > 0)
        dom = np.where(ws.ravel() > 0, np.array(classes)[comp.argmax(axis=1)], "exclude")
        cmap = dict(zip(mk["class"], mk["coarse"]))
        T_cnt, t_used = colsum(X, list(sym), set(T_GENES))
        TRc, tr_c = colsum(X, list(sym), set(TR_CONST))
        TRvj, _ = colsum(X, list(sym), regex=TR_VJ)
        PT, _ = colsum(X, list(sym), {"PTPRC"})
        refT = T_cnt >= args.t_min
        obs = pd.DataFrame({
            "unit_id": bc, "dataset": DATASET, "patient": pat, "section": smp, "gsm": r["gsm"], "primary_tumour": r["primary_tumour"],
            "unit_type": "visium_spot", "x_um": xy[:, 0], "y_um": xy[:, 1], "x_raw": Pp["pxl_col"].to_numpy(), "y_raw": Pp["pxl_row"].to_numpy(),
            "array_row": Pp["array_row"].to_numpy(), "array_col": Pp["array_col"].to_numpy(), "in_tissue": Pp["in_tissue"].to_numpy(),
            "spot_diameter_um": SPOT_UM, "total_counts": tot, "gene_counts": tot, "n_genes": np.diff(X.indptr),
            "cluster": dom, "cell_type": dom, "cell_type_fine": dom, "cell_type_coarse": [cmap.get(t, "exclude") for t in dom],
            "cell_type_source": "unified marker-score proportions (" + os.path.basename(args.markers) + "); no author spot labels deposited",
            "unit_T_transcripts": T_cnt, "unit_TR_transcripts": TRc + TRvj, "unit_TR_constant": TRc, "unit_PTPRC": PT, "ref_T": refT,
        }, index=pd.Index(keys, name="unit_key"))
        for j, c in enumerate(classes):
            obs[f"score_{c}"] = S[:, j]; obs[f"comp_{c}"] = comp[:, j]
        vn = list(A0.var_names.astype(str))
        var = pd.DataFrame({"feature_id": gid, "feature_name": sym, "feature_class": "gene",
                            "tcr_gene": [bool(TR_VJ.match(g) or g in TR_CONST) for g in sym]}, index=pd.Index(vn, name="feature"))
        A = ad.AnnData(X=X, obs=obs, var=var)
        A.uns["coordinates"] = json.dumps(dict(unit="um", scale_to_um=scale, source=f"{pos_name} pxl_col / pxl_row x 100 um / median "
                                               f"lattice-neighbour pixel distance ({n_pairs} pairs)", spot_diameter_um=SPOT_UM,
                                               spot_diameter_fullres_at_lattice_scale_um=diam_um))
        A.uns["provenance"] = json.dumps(dict(dataset=DATASET, section=smp, patient=pat, converter="visium_to_standard.py",
                                              git_commit=commit, source=os.path.join(args.raw, r["h5"])))
        A.write_h5ad(os.path.join(d, "expression.h5ad"), compression="gzip")

        tree = cKDTree(xy)
        nn = tree.query(xy, k=2)[0][:, 1]
        nq = []
        for rad in [float(x) for x in args.radii.split(",")]:
            cnt = np.array([len(h) for h in tree.query_ball_point(xy, r=rad)])
            nq.append(dict(section=smp, radius_um=rad, median_cells=float(np.median(cnt)), p10=float(np.percentile(cnt, 10)),
                           p90=float(np.percentile(cnt, 90))))
        pd.DataFrame(nq).to_csv(os.path.join(d, "qc_neighbourhood.tsv"), sep="\t", index=False)
        mq = obs.groupby("cell_type").agg(units=("unit_id", "size"), median_counts=("total_counts", "median"),
                                          T_transcripts_ge1=("unit_T_transcripts", lambda v: float((v > 0).mean())),
                                          TR_transcripts_ge1=("unit_TR_transcripts", lambda v: float((v > 0).mean())),
                                          PTPRC_ge1=("unit_PTPRC", lambda v: float((v > 0).mean())),
                                          ref_T=("ref_T", "mean")).reset_index()
        mq.insert(0, "section", smp)
        mq.to_csv(os.path.join(d, "qc_annotation_markers.tsv"), sep="\t", index=False, float_format="%.4f")

        # TCR observations (TRB, in tissue)
        L = pd.read_csv(os.path.join(r["tcr_dir"], "spot_clone_long.tsv"), sep="\t", dtype={"barcode": str, "cdr3_nt": str})
        trb_all = L[L["chain"] == "TRB"]
        n_out = int((~trb_all["barcode"].isin(bc)).sum())
        Tb = trb_all[trb_all["barcode"].isin(bc)].copy()
        Tb = Tb.groupby(["barcode", "cdr3_nt"], as_index=False).agg(
            cdr3_aa=("cdr3_aa", "first"), v_gene=("v_gene", "first"), j_gene=("j_gene", "first"), count=("umi_count", "sum"))
        ii = pd.Index(bc).get_indexer(Tb["barcode"])
        Tb["i"] = ii
        Tb["clonotype_id"] = DATASET + ":" + pat + ":TRB:" + Tb["cdr3_nt"]
        cu = Tb.groupby("clonotype_id")["i"].nunique()
        Tb["clonotype_units"] = Tb["clonotype_id"].map(cu).astype(int)
        Tb["n_cdr3_in_unit"] = Tb.groupby("i")["cdr3_nt"].transform("size")
        nwin = np.zeros(len(Tb), int)
        for cid, g in Tb.groupby("clonotype_id"):
            ui = np.unique(g["i"].to_numpy())
            nwin[g.index] = np.array([len(h) - 1 for h in cKDTree(xy[ui]).query_ball_point(xy[g["i"].to_numpy()], r=args.clone_radius)])
        Tb["same_clone_units_within_r"] = nwin
        Tt, TR = T_cnt[ii], (TRc + TRvj)[ii]
        ev = np.where(Tt >= args.t_min, "spot_T_transcripts", np.where(TR > 0, "spot_TR_transcripts_only",
                      np.where(nwin > 0, "spot_near_same_clone", "spot_no_T_evidence")))
        lk = links[links["visium_patient"] == pat.replace("pt", "")] if len(links) else pd.DataFrame()
        if len(lk):
            lk = lk.drop_duplicates(["barcode", "cdr3_nt"]).set_index(["barcode", "cdr3_nt"])
            kk = list(zip(Tb["barcode"], Tb["cdr3_nt"]))
            scl = lk["sc_links"].reindex(kk).fillna("").to_numpy()
            sct = lk["tra_cdr3_aa"].reindex(kk).fillna("").to_numpy()
        else:
            scl = sct = np.array([""] * len(Tb))
        scl = np.array([str(x) if str(x) != "nan" else "" for x in scl]); sct = np.array([str(x).strip(";") if str(x) != "nan" else "" for x in sct])
        O = pd.DataFrame(dict(
            dataset=DATASET, patient=pat, section=smp, unit_id=bc[ii], unit_key=keys[ii], unit_type="visium_spot",
            x_um=xy[ii, 0], y_um=xy[ii, 1], x_raw=Pp["pxl_col"].to_numpy()[ii], y_raw=Pp["pxl_row"].to_numpy()[ii],
            assay="visium_spatial_trb_seq", probe="", probe_group="", probe_owner="own_patient", chain="TRB",
            cdr3_aa=Tb["cdr3_aa"].to_numpy(), cdr3_nt=Tb["cdr3_nt"].to_numpy(), v_gene=Tb["v_gene"].astype(str).to_numpy(),
            j_gene=Tb["j_gene"].astype(str).to_numpy(), clonotype_id=Tb["clonotype_id"].to_numpy(), count=Tb["count"].to_numpy(float),
            n_cdr3_in_unit=Tb["n_cdr3_in_unit"].to_numpy(), cell_type=dom[ii], cell_type_fine=dom[ii],
            cell_type_coarse=obs["cell_type_coarse"].to_numpy()[ii], in_t_cluster=refT[ii],
            call_rule="spatial TRB-seq UMI on the spot barcode (whhudson/spatialTCR pipeline reproduced; outputs/visium_tcr)",
            probe_valid=True, probe_strict=refT[ii], tcr_bearing_cell=True, strict_cell=refT[ii],
            tier_T=refT[ii], tier_T_supported=refT[ii] | (TR > 0), tier_all=True, tier_sc_linked=scl != "",
            origin_evidence=ev, unit_T_transcripts=Tt, unit_TR_transcripts=TR, unit_total_counts=tot[ii],
            clonotype_units=Tb["clonotype_units"].to_numpy(), clonotype_T_units=Tb["clonotype_id"].map(
                Tb[refT[ii]].groupby("clonotype_id")["i"].nunique()).fillna(0).astype(int).to_numpy(),
            same_clone_units_within_r=nwin, clone_radius_um=args.clone_radius,
            sc_linked=scl != "", sc_links=scl, sc_tra_cdr3_aa=sct,
            pairing_status=np.where(sct != "", "TRA from the linked single-cell clonotype (cell-level pair, linked by exact TRB CDR3 nt)",
                                    "unpaired: spatial library is TRB only"),
            paired_chain=np.where(sct != "", "TRA", ""), paired_cdr3_aa=sct, structural_annotation=""))
        O.to_parquet(os.path.join(d, "tcr_observations.parquet"), index=False)
        O.to_csv(os.path.join(d, "tcr_observations.tsv"), sep="\t", index=False, float_format="%.5g")
        qo = O.groupby(["chain", "origin_evidence"]).agg(observations=("unit_key", "size"), units=("unit_key", "nunique"),
                                                         clonotypes=("clonotype_id", "nunique"), umis=("count", "sum"),
                                                         sc_linked=("sc_linked", "mean")).reset_index()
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
                raw, lognorm, st = build(focal, n_shell, members, X, np.arange(X.shape[1]), tcr_unit, share)
                fi = np.repeat(np.arange(len(focal)), n_shell); sh = np.tile(np.arange(n_shell), len(focal)); fc = focal[fi]
                so = pd.DataFrame(dict(sample=smp, focal_key=keys[fc], focal_cell_id=bc[fc], focal_strict=np.where(refT[fc], "yes", "no"),
                                       focal_cell_type=dom[fc], shell=sh, scheme=scheme))
                if scheme == "physical":
                    ri = np.where(sh == 0, 0.0, (sh - 1) * width); ro = np.where(sh == 0, 0.0, sh * width)
                    so["r_inner_um"], so["r_outer_um"] = ri, ro
                    so["area_um2"] = np.where(sh == 0, np.nan, np.pi * (ro ** 2 - ri ** 2)); so["coverage"] = cov[fi, sh]
                else:
                    so["r_inner_um"] = so["r_outer_um"] = so["area_um2"] = so["coverage"] = np.nan
                so["n_cells"] = st["n_cells"]; so["n_cells_with_counts"] = st["n_nonzero"]; so["gene_counts"] = st["gene_total"]
                so["dist_median_um"] = st["dmed"]; so["dist_max_um"] = st["dmax"]
                so["n_tcr_cells"] = st["n_tcr"] - (sh == 0); so["n_same_probe_cells"] = st["same"] - (sh == 0)
                so.index = pd.Index([f"{k}:{scheme}:{s_}" for k, s_ in zip(so["focal_key"], so["shell"])], name="shell_key")
                Sd = ad.AnnData(X=raw, obs=so, var=var.copy())
                Sd.layers["lognorm"] = lognorm.astype(np.float32)
                cfg = dict(dataset=DATASET, sample=smp, unit="visium_spot (n_cells = spots)", width_um=width,
                           width_rule="1.1 x spot spacing (ring k = k-th hexagonal ring)", n_physical_rings=K, max_radius_um=args.max_radius,
                           max_hops=args.max_hops, edge_filter=args.edge_filter, edge_percentile=args.edge_percentile, edge_filter_qc=eqc,
                           coverage_occupancy_um=occ, n_focal=int(len(focal)), focal_rule="every in-tissue spot with >= 1 TRB UMI",
                           n_same_probe_cells="spots sharing >= 1 TRB clonotype with the focal spot", python=platform.python_version())
                Sd.uns["shell_definition"] = json.dumps(cfg)
                Sd.write_h5ad(os.path.join(d, f"shells_{scheme}.h5ad"), compression="gzip")
                made.append(scheme)
                nc = st["n_cells"].reshape(len(focal), n_shell)
                print(f"  {scheme}: {raw.shape[0]} rows ({len(focal)} focal x {n_shell}); median spots per shell "
                      + " ".join(f"{int(np.median(nc[:, s_]))}" for s_ in range(n_shell)), flush=True)
        tsrc = os.path.join(r["tcr_dir"], "spot_clone_long.tsv")
        man = dict(dataset=DATASET, section=smp, patient=pat, gsm=r["gsm"], primary_tumour=r["primary_tumour"], slide=r["slide"],
                   platform="10x Visium (55 um spots) + spatial TRB-seq from the same cDNA (Sudmeier/Hudson 2022)", unit_type="visium_spot",
                   n_units=int(A.n_obs), n_features=int(A.n_vars), source_10x_h5=os.path.join(args.raw, r["h5"]),
                   source_spatial_tar=os.path.join(args.raw, r["spatial_tar"]), source_tcr_long=tsrc,
                   coordinates=dict(unit="um", scale_to_um=scale, scale_rule="100 um / median lattice-neighbour pixel distance",
                                    lattice_pairs=n_pairs, spot_diameter_fullres=float(sf["spot_diameter_fullres"]),
                                    spot_diameter_fullres_um_at_lattice_scale=diam_um,
                                    median_nn_um=float(np.median(nn))),
                   author_annotation="none deposited", marker_classes=used, marker_duplicates_resolved=dup_res, marker_q99=dict(zip(classes, map(float, q99))),
                   tcr=dict(call_rule="spatial TRB-seq UMIs per spot barcode", n_observations=int(len(O)), n_tcr_bearing_cells=int(O["unit_key"].nunique()),
                            n_units_TRB=int(O["unit_key"].nunique()), n_units_TRB_T=int(O.loc[O["tier_T"], "unit_key"].nunique()),
                            trb_rows_outside_tissue=n_out, umis_in_tissue=int(O["count"].sum()), sc_linked_observations=int(O["sc_linked"].sum()),
                            origin_evidence=O.groupby("origin_evidence").size().to_dict()),
                   ref_T_rule=f"CD3D/E/G+CD2+CD247 UMIs >= {args.t_min}", n_ref_T=int(refT.sum()), markers=dict(T=t_used, TR_constant=tr_c),
                   shells=made, shell_width_um=width, shell_rings=K,
                   sources=[file_info(os.path.join(args.raw, r["h5"])), file_info(os.path.join(args.raw, r["spatial_tar"])), file_info(tsrc)],
                   converter="scripts/visium_to_standard.py", git_commit=commit, created=time.strftime("%Y-%m-%dT%H:%M:%S"),
                   versions=dict(anndata=ad.__version__, scanpy=sc.__version__, pandas=pd.__version__, numpy=np.__version__))
        json.dump(man, open(os.path.join(d, "manifest.json"), "w"), indent=1)
        row = dict(dataset=DATASET, section=smp, patient=pat, primary_tumour=r["primary_tumour"], n_units=A.n_obs, n_genes=A.n_vars,
                   median_counts=float(np.median(tot)), median_nn_um=float(np.median(nn)), n_ref_T=int(refT.sum()),
                   frac_ref_T=float(refT.mean()), n_tcr_observations=len(O), n_tcr_units=man["tcr"]["n_tcr_bearing_cells"],
                   n_TRB_units_T=man["tcr"]["n_units_TRB_T"], trb_umis=man["tcr"]["umis_in_tissue"], n_clonotypes=int(O["clonotype_id"].nunique()),
                   sc_linked_obs=man["tcr"]["sc_linked_observations"], ring_width_um=width, rings=K, shells=",".join(made),
                   dominant_classes=";".join(f"{k}:{v}" for k, v in pd.Series(dom).value_counts().items()))
        pd.DataFrame([row]).to_csv(os.path.join(d, "section_row.tsv"), sep="\t", index=False)
        print(f"{smp}: {A.n_obs} spots x {A.n_vars} genes; median counts {np.median(tot):.0f}; nn {np.median(nn):.1f} um; "
              f"ref T spots {refT.mean():.0%}; {len(O)} TRB obs in {O['unit_key'].nunique()} spots ({n_out} TRB rows outside tissue); "
              f"{time.time() - t0:.0f} s", flush=True)
    parts = [os.path.join(args.out, s_, "section_row.tsv") for s_ in sorted(os.listdir(args.out))
             if os.path.exists(os.path.join(args.out, s_, "section_row.tsv"))]
    pd.concat([pd.read_csv(p_, sep="\t") for p_ in parts]).to_csv(os.path.join(args.out, "sections.tsv"), sep="\t", index=False)
    print(f"done -> {args.out} ({len(parts)} sections)")


if __name__ == "__main__":
    main()
