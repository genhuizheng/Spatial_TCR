#!/usr/bin/env python3
"""GSE328481 (Stereo-XCR-seq, 11 LUAD patients, one chip each) -> standard schema (METHODS.md section 2), with A shells.

Read-only on data/raw; writes --out/<section>/ only. One section per chip (section id = <patient>_<chip>).

Source (checked on the files, 2026-12-06): one AnnData per chip, uns bin_type = "cell_bins", uns resolution = 500
(nm per DNB), obs x / y = cell-bin centroid in DNB units, obsm cell_border = polygon offsets (DNB), area in DNB^2,
X = integer UMI counts over the whole transcriptome (the GEO text calls the matrices "normalized"; the values are
integers, so they are stored as raw counts and checked to be integers). Author annotations in obs: anno, anno2,
"bin50 structural annotation" (25 um grid), PCAcluster, TLScluster, CSR, classes. TCR / BCR: TRAcdr3aa, TRBcdr3aa,
IGHcdr3aa, IGK/Lcdr3aa = CDR3 amino-acid sequences that the authors assigned to the cell bin (no counts, no V/J, no nt).

Coordinates: x_um = x_raw * resolution / 1000 (0.5 um per DNB; uns resolution must be 500 or it is used as given).
Cell size check printed per chip: median centroid spacing and median bin area in um.

Two annotation tracks are stored side by side:
  author   cell_type = anno, cell_type_fine = anno2, author_structure = bin50 structural annotation, author_* columns
  unified  cell_type_coarse / cell_type_coarse_l2 from --coarse-map (by label); unmapped labels -> "unmapped"
xenium_niches.py --label-map <coarse map> reads cell_type and maps it, exactly as for Xenium.

TCR observations: one row per (cell bin, chain, CDR3), TRA and TRB. A bin can carry one CDR3 per chain in the files
(multiple values separated by , ; | would be split and counted in n_cdr3_in_unit). TRA + TRB in one bin = co-capture,
not a verified pair (paired_* columns hold the co-captured chain for convenience). Every observation is kept; none is
deleted because of the bin's label. Evidence columns describe how plausible a T-cell origin is:
  unit_T_transcripts       CD3D/E/G + CD2 + CD247 counts in the bin
  unit_TR_transcripts      TRAC + TRBC1/2 + TR[AB][VJ] gene counts in the bin
  clonotype_units / clonotype_T_units   bins of the section carrying this clonotype (any label / author T label)
  dist_nearest_T_um        nearest other bin labelled T
  dist_nearest_same_clone_T_um   nearest other T-labelled bin with the same clonotype
  same_clone_units_within_r      bins with the same clonotype within --clone-radius um (spatial clumping)
  origin_evidence  T_label | nonT_label_T_transcripts | nonT_label_near_same_clone_T | nonT_label_clone_seen_in_T |
                   nonT_label_unexplained    (first matching rule, in this order; a description, not a call)
Tiers (boolean columns): tier_T (author T label; primary), tier_T_supported (T label or T/TR transcripts in the bin),
tier_all (every observation). tcr_bearing_cell = True for every unit with a CDR3 call (all are shell focal units);
strict_cell = tier_T.

A: shells per section, as xenium_shells.py (functions imported unchanged): shell 0 = the focal bin alone; physical
rings of width = median Delaunay edge (one cell layer) out to --max-radius; graph shells = Delaunay hops with the same
long-edge filter (cellcharter+gap) up to --max-hops. Cell bins are segmented cells (cell borders in obsm), so the
centroid Delaunay graph has the same meaning as for Xenium cells. Raw counts summed per shell + layers["lognorm"].

Outputs per section: expression.h5ad, tcr_observations.parquet/.tsv, shells_physical.h5ad, shells_graph.h5ad,
manifest.json, qc_neighbourhood.tsv (cells within r um, for the B1 radius choice), qc_annotation_markers.tsv,
qc_tcr_origin.tsv, edge_filter.json. Dataset level: sections.tsv.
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

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from xenium_shells import build, coverage, delaunay_adjacency, graph_members, physical_members  # noqa: E402

DATASET = "GSE328481"
T_GENES = ["CD3D", "CD3E", "CD3G", "CD2", "CD247"]
TR_CONST = ["TRAC", "TRBC1", "TRBC2"]
TR_VJ = re.compile(r"^TR[AB][VJ]\d")
EPI_GENES = ["EPCAM", "KRT8", "KRT18", "KRT19", "KRT7"]
IG_GENES = re.compile(r"^IG[HKL][CVGAMDE]")
SPLIT = re.compile(r"[,;|]")


def file_info(path, sha_max=200 * 1024 ** 2):
    st = os.stat(path)
    info = dict(path=path, bytes=st.st_size)
    if st.st_size <= sha_max:
        h = hashlib.sha256()
        with open(path, "rb") as fh:
            for b in iter(lambda: fh.read(1 << 20), b""):
                h.update(b)
        info["sha256"] = h.hexdigest()
    return info


def colsum(X, var_names, genes=None, regex=None):
    idx = [i for i, g in enumerate(var_names) if (genes and g in genes) or (regex is not None and regex.match(g))]
    return (np.asarray(X[:, idx].sum(axis=1)).ravel().astype(np.int64) if idx else np.zeros(X.shape[0], np.int64)), \
        [var_names[i] for i in idx]


def cdr3_list(v):
    if v is None or (isinstance(v, float) and np.isnan(v)):
        return []
    s = str(v).strip()
    if s in ("", "nan", "NA", "None"):
        return []
    return [x.strip() for x in SPLIT.split(s) if x.strip()]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sheet", default="metadata/gse328481_samples.tsv")
    ap.add_argument("--raw", default="data/raw")
    ap.add_argument("--coarse-map", default="metadata/celltype_coarse_map_GSE328481.tsv")
    ap.add_argument("--out", required=True)
    ap.add_argument("--samples", default=None, help="comma list of sample ids; default all")
    ap.add_argument("--width", default="auto", help="physical ring width um, or auto = median Delaunay edge")
    ap.add_argument("--max-radius", type=float, default=100.0,
                    help="um; whole-transcriptome shells are stored for every focal bin, so the Xenium 250 um would "
                         "multiply storage ~6x for rings beyond the niche scale (B1 radius <= 48 um)")
    ap.add_argument("--max-hops", type=int, default=12)
    ap.add_argument("--edge-filter", default="cellcharter+gap", choices=["none", "cellcharter", "cellcharter+gap"])
    ap.add_argument("--edge-percentile", type=float, default=99.0)
    ap.add_argument("--clone-radius", type=float, default=20.0, help="um, for same_clone_units_within_r and the near-T rule")
    ap.add_argument("--radii", default="8,12,16,20,24,32,48", help="um, neighbourhood sizes reported for the B1 radius choice")
    args = ap.parse_args()
    import anndata as ad
    os.makedirs(args.out, exist_ok=True)
    commit = subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
    sheet = pd.read_csv(args.sheet, sep="\t", dtype=str)
    if args.samples:
        sheet = sheet[sheet["sample"].isin(args.samples.split(","))]
    cmap = pd.read_csv(args.coarse_map, sep="\t", comment="#", dtype=str)
    c1, c2 = dict(zip(cmap["cell_type"], cmap["coarse"])), dict(zip(cmap["cell_type"], cmap["coarse_l2"]))
    rows_sec = []
    for _, r in sheet.iterrows():
        t0 = time.time()
        smp, pat = r["sample"], r["patient"]
        src = os.path.join(args.raw, r["file"])
        d = os.path.join(args.out, smp)
        os.makedirs(d, exist_ok=True)
        A0 = ad.read_h5ad(src)
        o0 = A0.obs
        res_nm = float(A0.uns.get("resolution", np.nan))
        scale = res_nm / 1000.0 if np.isfinite(res_nm) else np.nan
        if not np.isfinite(scale):
            sys.exit(f"{smp}: no uns resolution")
        X = sparse.csr_matrix(A0.X)
        if X.nnz and not np.all(X.data == np.round(X.data)):
            sys.exit(f"{smp}: X is not integer")
        X = X.astype(np.int32)
        vn = [str(v) for v in A0.var_names]
        unit_id = o0["cellID"].astype(str).to_numpy()
        if len(set(unit_id)) != len(unit_id):
            sys.exit(f"{smp}: cellID not unique")
        keys = np.array([f"{DATASET}:{smp}:{u}" for u in unit_id])
        xr, yr = o0["x"].to_numpy(float), o0["y"].to_numpy(float)
        xy = np.c_[xr, yr] * scale
        anno = o0["anno"].astype(str).to_numpy()
        T_cnt, t_used = colsum(X, vn, set(T_GENES))
        TRc, tr_c = colsum(X, vn, set(TR_CONST))
        TRvj, tr_vj = colsum(X, vn, regex=TR_VJ)
        EPc, ep_used = colsum(X, vn, set(EPI_GENES))
        IGc, _ = colsum(X, vn, regex=IG_GENES)
        PT, _ = colsum(X, vn, {"PTPRC"})
        tot = np.asarray(X.sum(axis=1)).ravel()
        obs = pd.DataFrame({
            "unit_id": unit_id, "dataset": DATASET, "patient": pat, "section": smp, "gsm": r["gsm"], "chip": r["chip"],
            "unit_type": "cell_bin", "x_um": xy[:, 0], "y_um": xy[:, 1], "x_raw": xr, "y_raw": yr,
            "cell_area_um2": o0["area"].to_numpy(float) * scale ** 2, "dnb_count": o0["dnbCount"].to_numpy(float),
            "total_counts": tot, "gene_counts": tot, "n_genes": np.diff(X.indptr),
            "cluster": o0["anno2"].astype(str).to_numpy(), "cell_type": anno, "cell_type_fine": o0["anno2"].astype(str).to_numpy(),
            "cell_type_coarse": [c1.get(a, "unmapped") for a in anno], "cell_type_coarse_l2": [c2.get(a, "unmapped") for a in anno],
            "cell_type_source": "author anno / anno2 (GSE328481 h5ad obs); coarse via " + os.path.basename(args.coarse_map),
            "author_structure": o0["bin50 structural annotation"].astype(str).to_numpy() if "bin50 structural annotation" in o0 else "",
            "author_bin50_id": o0["bin50_location_id"].astype(str).to_numpy() if "bin50_location_id" in o0 else "",
            "author_PCAcluster": o0["PCAcluster"].astype(str).to_numpy() if "PCAcluster" in o0 else "",
            "author_TLScluster": o0["TLScluster"].astype(str).to_numpy() if "TLScluster" in o0 else "",
            "author_CSR": o0["CSR"].astype(str).to_numpy() if "CSR" in o0 else "",
            "author_TRA_cdr3aa": o0["TRAcdr3aa"].astype(str).replace("nan", "").to_numpy(),
            "author_TRB_cdr3aa": o0["TRBcdr3aa"].astype(str).replace("nan", "").to_numpy(),
            "author_IGH_cdr3aa": o0["IGHcdr3aa"].astype(str).replace("nan", "").to_numpy() if "IGHcdr3aa" in o0 else "",
            "author_IGKL_cdr3aa": o0["IGK/Lcdr3aa"].astype(str).replace("nan", "").to_numpy() if "IGK/Lcdr3aa" in o0 else "",
            "unit_T_transcripts": T_cnt, "unit_TR_transcripts": TRc + TRvj, "unit_TR_constant": TRc,
            "unit_epithelial_transcripts": EPc, "unit_IG_transcripts": IGc, "unit_PTPRC": PT,
        }, index=pd.Index(keys, name="unit_key"))
        var = pd.DataFrame({"feature_id": vn, "feature_name": vn, "feature_class": "gene",
                            "tcr_gene": [bool(TR_VJ.match(g) or g in TR_CONST) for g in vn]}, index=pd.Index(vn, name="feature"))
        A = ad.AnnData(X=X, obs=obs, var=var)
        A.uns["coordinates"] = json.dumps(dict(unit="um", scale_to_um=scale, source=f"obs x/y in DNB units x uns resolution "
                                               f"{res_nm:g} nm / 1000", bin_type=str(A0.uns.get("bin_type", ""))))
        A.uns["provenance"] = json.dumps(dict(dataset=DATASET, section=smp, patient=pat, converter="stereo_xcr_to_standard.py",
                                              git_commit=commit, source=src))
        A.write_h5ad(os.path.join(d, "expression.h5ad"), compression="gzip")

        # QC: geometry, neighbourhood sizes, author labels vs marker transcripts
        tree = cKDTree(xy)
        nn = tree.query(xy, k=2)[0][:, 1]
        nq = []
        for rad in [float(x) for x in args.radii.split(",")]:
            cnt = np.array([len(h) for h in tree.query_ball_point(xy, r=rad)])
            nq.append(dict(section=smp, radius_um=rad, median_cells=float(np.median(cnt)), p10=float(np.percentile(cnt, 10)),
                           p90=float(np.percentile(cnt, 90))))
        pd.DataFrame(nq).to_csv(os.path.join(d, "qc_neighbourhood.tsv"), sep="\t", index=False)
        mk = obs.groupby("cell_type").agg(units=("unit_id", "size"), median_counts=("total_counts", "median"),
                                          T_transcripts_ge1=("unit_T_transcripts", lambda v: float((v > 0).mean())),
                                          TR_transcripts_ge1=("unit_TR_transcripts", lambda v: float((v > 0).mean())),
                                          PTPRC_ge1=("unit_PTPRC", lambda v: float((v > 0).mean())),
                                          epithelial_ge1=("unit_epithelial_transcripts", lambda v: float((v > 0).mean())),
                                          IG_ge1=("unit_IG_transcripts", lambda v: float((v > 0).mean()))).reset_index()
        mk.insert(0, "section", smp)
        mk.to_csv(os.path.join(d, "qc_annotation_markers.tsv"), sep="\t", index=False, float_format="%.4f")

        # TCR observations
        isT = anno == "Tcell"
        recs = []
        per_chain = {}
        for chain in ("TRA", "TRB"):
            col = obs[f"author_{chain}_cdr3aa"].to_numpy()
            lst = [cdr3_list(v) for v in col]
            per_chain[chain] = lst
            for i in np.where([len(x) > 0 for x in lst])[0]:
                for c in lst[i]:
                    recs.append((i, chain, c, len(lst[i])))
        T = pd.DataFrame(recs, columns=["i", "chain", "cdr3_aa", "n_cdr3_in_unit"])
        T["clonotype_id"] = DATASET + ":" + pat + ":" + T["chain"] + ":" + T["cdr3_aa"]
        T["isT"] = isT[T["i"].to_numpy()]
        cu = T.groupby("clonotype_id")["i"].nunique()
        cT = T[T["isT"]].groupby("clonotype_id")["i"].nunique()
        T["clonotype_units"] = T["clonotype_id"].map(cu).astype(int)
        T["clonotype_T_units"] = T["clonotype_id"].map(cT).fillna(0).astype(int)
        Tidx = np.where(isT)[0]
        treeT = cKDTree(xy[Tidx]) if len(Tidx) > 1 else None
        dT = np.full(len(T), np.nan)
        if treeT is not None:
            dd, jj = treeT.query(xy[T["i"].to_numpy()], k=2)
            self_ = Tidx[jj[:, 0]] == T["i"].to_numpy()
            dT = np.where(self_, dd[:, 1], dd[:, 0])
        T["dist_nearest_T_um"] = dT
        dsame = np.full(len(T), np.nan)
        nwin = np.zeros(len(T), int)
        for cid, g in T.groupby("clonotype_id"):
            ui = np.unique(g["i"].to_numpy())
            ti = np.unique(g.loc[g["isT"], "i"].to_numpy())
            pts = xy[g["i"].to_numpy()]
            if len(ti):
                dd, jj = cKDTree(xy[ti]).query(pts, k=min(2, len(ti)))
                if dd.ndim == 1:
                    dd, jj = dd[:, None], jj[:, None]
                self_ = ti[jj[:, 0]] == g["i"].to_numpy()
                alt = dd[:, 1] if dd.shape[1] > 1 else np.full(len(g), np.nan)
                dsame[g.index] = np.where(self_, alt, dd[:, 0])
            tu = cKDTree(xy[ui])
            nwin[g.index] = np.array([len(h) - 1 for h in tu.query_ball_point(pts, r=args.clone_radius)])
        T["dist_nearest_same_clone_T_um"] = dsame
        T["same_clone_units_within_r"] = nwin
        ii = T["i"].to_numpy()
        Tt, TR = T_cnt[ii], (TRc + TRvj)[ii]
        ev = np.where(T["isT"], "T_label",
                      np.where((Tt > 0) | (TR > 0), "nonT_label_T_transcripts",
                               np.where(T["dist_nearest_same_clone_T_um"].fillna(np.inf) <= args.clone_radius, "nonT_label_near_same_clone_T",
                                        np.where(T["clonotype_T_units"] > 0, "nonT_label_clone_seen_in_T", "nonT_label_unexplained"))))
        # co-captured other chain in the same unit
        other = {"TRA": "TRB", "TRB": "TRA"}
        paired = [";".join(per_chain[other[ch]][i]) for i, ch in zip(ii, T["chain"])]
        O = pd.DataFrame(dict(
            dataset=DATASET, patient=pat, section=smp, unit_id=unit_id[ii], unit_key=keys[ii], unit_type="cell_bin",
            x_um=xy[ii, 0], y_um=xy[ii, 1], x_raw=xr[ii], y_raw=yr[ii], assay="stereo_xcr_seq_sscirpcr", probe="", probe_group="",
            probe_owner="own_patient", chain=T["chain"].to_numpy(), cdr3_aa=T["cdr3_aa"].to_numpy(), cdr3_nt="", v_gene="", j_gene="",
            clonotype_id=T["clonotype_id"].to_numpy(), count=np.nan, n_cdr3_in_unit=T["n_cdr3_in_unit"].to_numpy(),
            cell_type=anno[ii], cell_type_fine=obs["cell_type_fine"].to_numpy()[ii],
            cell_type_coarse=obs["cell_type_coarse"].to_numpy()[ii], in_t_cluster=isT[ii],
            call_rule="authors' CDR3 assignment to the cell bin (GSE328481 obs TRAcdr3aa / TRBcdr3aa)",
            probe_valid=True, probe_strict=isT[ii], tcr_bearing_cell=True, strict_cell=isT[ii],
            tier_T=isT[ii], tier_T_supported=isT[ii] | (Tt > 0) | (TR > 0), tier_all=True,
            origin_evidence=ev, unit_T_transcripts=Tt, unit_TR_transcripts=TR, unit_total_counts=tot[ii],
            clonotype_units=T["clonotype_units"].to_numpy(), clonotype_T_units=T["clonotype_T_units"].to_numpy(),
            dist_nearest_T_um=T["dist_nearest_T_um"].to_numpy(), dist_nearest_same_clone_T_um=T["dist_nearest_same_clone_T_um"].to_numpy(),
            same_clone_units_within_r=T["same_clone_units_within_r"].to_numpy(), clone_radius_um=args.clone_radius,
            pairing_status="unpaired: TRA and TRB in one cell bin = co-capture, not a verified pair",
            paired_chain=[other[c] if p else "" for c, p in zip(T["chain"], paired)], paired_cdr3_aa=paired,
            structural_annotation=obs["author_structure"].to_numpy()[ii]))
        O.to_parquet(os.path.join(d, "tcr_observations.parquet"), index=False)
        O.to_csv(os.path.join(d, "tcr_observations.tsv"), sep="\t", index=False, float_format="%.5g")
        qo = O.groupby(["chain", "origin_evidence"]).agg(observations=("unit_key", "size"), units=("unit_key", "nunique"),
                                                         clonotypes=("clonotype_id", "nunique"),
                                                         median_dist_same_clone_T_um=("dist_nearest_same_clone_T_um", "median")).reset_index()
        qo.insert(0, "section", smp)
        qo.to_csv(os.path.join(d, "qc_tcr_origin.tsv"), sep="\t", index=False, float_format="%.4g")

        # A: shells for every unit with a CDR3 call
        focal = np.unique(ii)
        tcr_unit = np.zeros(len(keys), float); tcr_unit[focal] = 1
        clos = sorted(O["clonotype_id"].unique())
        cpos = {c: j for j, c in enumerate(clos)}
        P = sparse.csr_matrix((np.ones(len(O)), (ii, [cpos[c] for c in O["clonotype_id"]])), shape=(len(keys), len(clos)))
        P.data[:] = 1
        S = (P @ P[focal].T).tocsc()

        def share(fidx, c):
            out = np.zeros(len(c))
            order = np.argsort(fidx, kind="stable")
            fs = fidx[order]
            b = np.searchsorted(fs, np.arange(len(focal) + 1))
            for k in range(len(focal)):
                sel = order[b[k]:b[k + 1]]
                colk = S.indices[S.indptr[k]:S.indptr[k + 1]]
                out[sel] = np.isin(c[sel], colk)
            return out

        occ = float(np.quantile(nn, 0.99))
        _, elen_all, _, _ = delaunay_adjacency(xy, None, "none")
        adj, elen, n_edges_all, eqc = delaunay_adjacency(xy, None, args.edge_filter, args.edge_percentile, occ, tree)
        med_edge = float(np.median(elen_all))
        eqc.update(median_edge_all_um=med_edge, median_edge_kept_um=float(np.median(elen)))
        json.dump(eqc, open(os.path.join(d, "edge_filter.json"), "w"), indent=1)
        width = med_edge if args.width == "auto" else float(args.width)
        K = int(np.floor(args.max_radius / width + 1e-9))
        cov = coverage(tree, xy, focal, width, K, occ)
        gene_cols = np.arange(X.shape[1])
        made = []
        for scheme, (n_shell, members) in (("physical", (K + 1, physical_members(tree, xy, focal, width, K))),
                                            ("graph", (args.max_hops + 1, graph_members(adj, xy, focal, args.max_hops)))):
            raw, lognorm, st = build(focal, n_shell, members, X, gene_cols, tcr_unit, share)
            fi = np.repeat(np.arange(len(focal)), n_shell)
            sh = np.tile(np.arange(n_shell), len(focal))
            fc = focal[fi]
            so = pd.DataFrame(dict(sample=smp, focal_key=keys[fc], focal_cell_id=unit_id[fc],
                                   focal_strict=np.where(isT[fc], "yes", "no"), focal_cell_type=anno[fc], shell=sh, scheme=scheme))
            if scheme == "physical":
                ri = np.where(sh == 0, 0.0, (sh - 1) * width); ro = np.where(sh == 0, 0.0, sh * width)
                so["r_inner_um"], so["r_outer_um"] = ri, ro
                so["area_um2"] = np.where(sh == 0, np.nan, np.pi * (ro ** 2 - ri ** 2))
                so["coverage"] = cov[fi, sh]
            else:
                so["r_inner_um"] = so["r_outer_um"] = so["area_um2"] = so["coverage"] = np.nan
            so["n_cells"] = st["n_cells"]; so["n_cells_with_counts"] = st["n_nonzero"]; so["gene_counts"] = st["gene_total"]
            so["dist_median_um"] = st["dmed"]; so["dist_max_um"] = st["dmax"]
            so["n_tcr_cells"] = st["n_tcr"] - (sh == 0); so["n_same_probe_cells"] = st["same"] - (sh == 0)
            so.index = pd.Index([f"{k}:{scheme}:{s_}" for k, s_ in zip(so["focal_key"], so["shell"])], name="shell_key")
            Sd = ad.AnnData(X=raw, obs=so, var=var.copy())
            Sd.layers["lognorm"] = lognorm.astype(np.float32)
            cfg = dict(dataset=DATASET, sample=smp, width_um=width, width_rule=args.width, n_physical_rings=K, max_radius_um=args.max_radius,
                       max_hops=args.max_hops, edge_filter=args.edge_filter, edge_percentile=args.edge_percentile, edge_filter_qc=eqc,
                       coverage_occupancy_um=occ, n_focal=int(len(focal)), focal_rule="every cell bin with >= 1 TRA or TRB CDR3 call",
                       n_same_probe_cells="bins sharing >= 1 clonotype (any chain) with the focal bin", python=platform.python_version())
            Sd.uns["shell_definition"] = json.dumps(cfg)
            Sd.write_h5ad(os.path.join(d, f"shells_{scheme}.h5ad"), compression="gzip")
            made.append(scheme)
            nc = st["n_cells"].reshape(len(focal), n_shell)
            print(f"  {scheme}: {raw.shape[0]} rows ({len(focal)} focal x {n_shell}), nnz {raw.nnz}; median cells per shell "
                  + " ".join(f"{int(np.median(nc[:, s_]))}" for s_ in range(min(n_shell, 8))), flush=True)

        man = dict(dataset=DATASET, section=smp, patient=pat, gsm=r["gsm"], chip=r["chip"],
                   platform="Stereo-XCR-seq (Stereo-seq cell bins + sscirPCR TCR/BCR enrichment)", unit_type="cell_bin",
                   n_units=int(A.n_obs), n_features=int(A.n_vars), source_h5ad=src,
                   coordinates=dict(unit="um", scale_to_um=scale, resolution_nm=res_nm, median_nn_um=float(np.median(nn)),
                                    median_area_um2=float(np.median(obs["cell_area_um2"]))),
                   tcr=dict(call_rule="authors' CDR3 per cell bin", valid_probes=[], strict_probes=[], n_observations=int(len(O)),
                            n_tcr_bearing_cells=int(O["unit_key"].nunique()),
                            n_units_TRB=int(O.loc[O["chain"] == "TRB", "unit_key"].nunique()),
                            n_units_TRB_T=int(O.loc[(O["chain"] == "TRB") & O["tier_T"], "unit_key"].nunique()),
                            origin_evidence=O.groupby("origin_evidence").size().to_dict()),
                   markers=dict(T=t_used, TR_constant=tr_c, TR_VJ_genes=len(tr_vj), epithelial=ep_used),
                   shells=made, shell_width_um=width, shell_rings=K, sources=[file_info(src, sha_max=0)],
                   coarse_map=args.coarse_map, unmapped_labels=sorted(set(a for a in anno if a not in c1)),
                   converter="scripts/stereo_xcr_to_standard.py", git_commit=commit, created=time.strftime("%Y-%m-%dT%H:%M:%S"),
                   versions=dict(anndata=ad.__version__, pandas=pd.__version__, numpy=np.__version__))
        json.dump(man, open(os.path.join(d, "manifest.json"), "w"), indent=1)
        row = dict(dataset=DATASET, section=smp, patient=pat, n_units=A.n_obs, n_genes=A.n_vars,
                   median_counts=float(np.median(tot)), median_nn_um=float(np.median(nn)),
                   median_area_um2=float(np.median(obs["cell_area_um2"])), n_T_label=int(isT.sum()),
                   n_tcr_observations=len(O), n_tcr_units=man["tcr"]["n_tcr_bearing_cells"],
                   n_TRB_units=man["tcr"]["n_units_TRB"], n_TRB_units_T=man["tcr"]["n_units_TRB_T"],
                   n_clonotypes=int(O["clonotype_id"].nunique()), ring_width_um=width, rings=K, shells=",".join(made))
        pd.DataFrame([row]).to_csv(os.path.join(d, "section_row.tsv"), sep="\t", index=False)
        print(f"{smp}: {A.n_obs} bins x {A.n_vars} genes; median counts {np.median(tot):.0f}; nn {np.median(nn):.1f} um; "
              f"{len(O)} TCR obs in {man['tcr']['n_tcr_bearing_cells']} bins; ring {width:.1f} um x {K}; "
              f"{time.time() - t0:.0f} s", flush=True)
        del A0, A, X
    # dataset-level table from every finished section (array tasks write their own section_row.tsv)
    parts = [os.path.join(args.out, s_, "section_row.tsv") for s_ in sorted(os.listdir(args.out))
             if os.path.exists(os.path.join(args.out, s_, "section_row.tsv"))]
    pd.concat([pd.read_csv(p_, sep="\t") for p_ in parts]).to_csv(os.path.join(args.out, "sections.tsv"), sep="\t", index=False)
    print(f"done -> {args.out} ({len(parts)} sections in sections.tsv)")


if __name__ == "__main__":
    main()
