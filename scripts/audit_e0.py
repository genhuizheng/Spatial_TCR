#!/usr/bin/env python3
"""E0 read-only audit: recompute reported numbers from the output files and add geometry QC.

Writes into --out (never touches the audited runs):
  claims_observed.tsv     claim id -> value recomputed from files
  sample_qc.tsv           per section: cells, labels, T cells, tumour cells, TCR observations, density,
                          Delaunay edge-length distribution, graph-shell distance QC, tsi / ts QC
  graph_shell_qc.tsv      per section and hop: distribution of the farthest member distance (um)
  tsi_components.tsv      per section: tumour-niche cells in connected components by size cutoff
  patient_balance.tsv     per patient: sections, cells, T cells, TCR cells, niche spread
  tcr_blind_check.txt     niche labels refit without any TCR file vs the accepted labels
Inputs are the accepted runs listed in the arguments; all reads are read-only.
"""
import argparse
import json
import os
import shutil
import subprocess
import sys
import time

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.sparse.csgraph import connected_components
from scipy.spatial import Delaunay, cKDTree

SKIP = {"exclude", "not clustered", ""}


def delaunay_edges(xy):
    tri = Delaunay(xy, qhull_options="QJ")
    s = tri.simplices
    e = np.unique(np.sort(np.vstack([s[:, [0, 1]], s[:, [1, 2]], s[:, [0, 2]]]), axis=1), axis=0)
    return tri, e, np.linalg.norm(xy[e[:, 0]] - xy[e[:, 1]], axis=1)


def tissue_edge_cells(xy, tri, alpha):
    """Cells on the boundary of the alpha shape of all cells (Delaunay triangles, circumradius < alpha)."""
    P = xy[tri.simplices]
    a = np.linalg.norm(P[:, 1] - P[:, 2], axis=1); b = np.linalg.norm(P[:, 0] - P[:, 2], axis=1)
    c = np.linalg.norm(P[:, 0] - P[:, 1], axis=1)
    area = 0.5 * np.abs((P[:, 1, 0] - P[:, 0, 0]) * (P[:, 2, 1] - P[:, 0, 1]) - (P[:, 2, 0] - P[:, 0, 0]) * (P[:, 1, 1] - P[:, 0, 1]))
    R = np.where(area > 0, a * b * c / (4 * np.maximum(area, 1e-12)), np.inf)
    keep = tri.simplices[R < alpha]
    e = np.sort(np.vstack([keep[:, [0, 1]], keep[:, [1, 2]], keep[:, [0, 2]]]), axis=1)
    u, cnt = np.unique(e, axis=0, return_counts=True)
    edge = np.zeros(len(xy), bool)
    edge[u[cnt == 1].ravel()] = True
    return edge


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", default="/scratch/10119/ghzheng/spatial_TCR")
    ap.add_argument("--std", required=True)
    ap.add_argument("--niches", required=True)
    ap.add_argument("--b2run", required=True, help="run folder with boundaries/ and b2/")
    ap.add_argument("--names", required=True)
    ap.add_argument("--validation", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--python", default=sys.executable)
    ap.add_argument("--tissue-alpha", type=float, default=50.0, help="um, alpha for the all-cell tissue outline (QC)")
    ap.add_argument("--skip-refit", action="store_true")
    args = ap.parse_args()
    import anndata as ad
    t0 = time.time()
    os.makedirs(args.out, exist_ok=True)
    claims = []

    def claim(cid, value, note=""):
        claims.append(dict(claim_id=cid, observed=value, note=note))
        print(f"  {cid}: {value} {note}")

    # ---------------- raw data and archive
    raw = os.path.join(args.root, "data/raw")
    claim("raw_dataset_dirs", len([d for d in os.listdir(raw) if os.path.isdir(os.path.join(raw, d))]))
    man = "/corral/utexas/MCB26031/genhui/TCR_raw_data/MANIFEST.tsv"
    try:
        M = pd.read_csv(man, sep="\t")
        claim("corral_manifest_rows", len(M), f"columns {list(M.columns)[:6]}")
    except Exception as ex:  # corral may not be mounted on compute nodes
        claim("corral_manifest_rows", "UNREADABLE", str(ex)[:80])

    # ---------------- per section
    nic = pd.read_csv(os.path.join(args.niches, "niches.tsv.gz"), sep="\t", dtype={"unit_key": str})
    names = pd.read_csv(args.names, sep="\t", comment="#")
    tumour_niches = set(names.loc[names["compartment"] == "tumour", "niche"])
    secs = sorted(d for d in os.listdir(args.std) if os.path.exists(os.path.join(args.std, d, "expression.h5ad")))
    qc, gq, comp_rows = [], [], []
    for s in secs:
        A = ad.read_h5ad(os.path.join(args.std, s, "expression.h5ad"), backed="r")
        o = A.obs
        xy = o[["x_um", "y_um"]].to_numpy(float)
        ct = o["cell_type"].astype(str).to_numpy()
        lab = ~np.isin(ct, list(SKIP))
        tri, e, L = delaunay_edges(xy)
        pct = np.percentile(L, [50, 95, 99])
        T = pd.read_parquet(os.path.join(args.std, s, "tcr_observations.parquet"))
        V = T[T["tcr_bearing_cell"]]
        row = dict(section=s, patient=str(o["patient"].iloc[0]), n_cells=len(o), n_labelled=int(lab.sum()),
                   n_T=int((ct == "T").sum()), n_tumour_cells=int(np.isin(ct, ["Tumor 1", "Tumor 2"]).sum()),
                   n_excluded=int((~lab).sum()),
                   probe_detections=len(T), own_detections=int((T["probe_owner"] == "own_patient").sum()) if "probe_owner" in T else np.nan,
                   valid_observations=len(V), tcr_cells=int(V["unit_key"].nunique()),
                   tcr_cells_TRA_only=int((V.groupby("unit_key")["chain"].agg(set) == {"TRA"}).sum()),
                   tcr_cells_TRB_only=int((V.groupby("unit_key")["chain"].agg(set) == {"TRB"}).sum()),
                   edge_median_um=pct[0], edge_p95_um=pct[1], edge_p99_um=pct[2], edge_max_um=float(L.max()),
                   edges_gt_50um=int((L > 50).sum()), edges_gt_100um=int((L > 100).sum()), edges_gt_500um=int((L > 500).sum()),
                   edges_total=len(L))
        # edges longer than the 99th percentile that remain above 3 x median after the percentile cut: none by construction;
        # what matters is whether the 99th percentile itself is far above cell spacing
        row["p99_over_median"] = pct[2] / pct[0]
        # graph shells: farthest member per (focal, hop)
        gpath = os.path.join(args.std, s, "shells_graph.h5ad")
        if not os.path.exists(gpath):  # section without TCR-bearing cells has no shells
            row.update(graph_rows_gt_1mm=np.nan, graph_first_hop_p95_gt_250um=np.nan, graph_first_hop_max_gt_1mm=np.nan,
                       phys_rings_empty_frac=np.nan, phys_coverage_median_outer=np.nan)
            g = None
        else:
            g = ad.read_h5ad(gpath, backed="r").obs
            g = g[g["shell"] > 0]
        for h, gh in (g.groupby("shell") if g is not None else []):
            d = gh["dist_max_um"].dropna()
            gq.append(dict(section=s, hop=int(h), focal_rows=len(gh), empty_rows=int((gh["n_cells"] == 0).sum()),
                           dist_max_median=float(d.median()) if len(d) else np.nan,
                           dist_max_p95=float(d.quantile(.95)) if len(d) else np.nan,
                           dist_max_max=float(d.max()) if len(d) else np.nan,
                           frac_gt_250um=float((d > 250).mean()) if len(d) else np.nan,
                           frac_gt_1000um=float((d > 1000).mean()) if len(d) else np.nan,
                           um_per_hop_median=float((d / h).median()) if len(d) else np.nan))
        if g is not None:
            gg = pd.DataFrame([x for x in gq if x["section"] == s])
            row["graph_rows_gt_1mm"] = int(sum((g["dist_max_um"] > 1000)))
            row["graph_first_hop_p95_gt_250um"] = int(gg.loc[gg["dist_max_p95"] > 250, "hop"].min()) if (gg["dist_max_p95"] > 250).any() else -1
            row["graph_first_hop_max_gt_1mm"] = int(gg.loc[gg["dist_max_max"] > 1000, "hop"].min()) if (gg["dist_max_max"] > 1000).any() else -1
            ph = ad.read_h5ad(os.path.join(args.std, s, "shells_physical.h5ad"), backed="r").obs
            ph = ph[ph["shell"] > 0]
            row["phys_rings_empty_frac"] = float((ph["n_cells"] == 0).mean()) if len(ph) else np.nan
            row["phys_coverage_median_outer"] = float(ph.loc[ph["shell"] == ph["shell"].max(), "coverage"].median()) if len(ph) else np.nan
        # boundaries: ts and tsi
        B = pd.read_parquet(os.path.join(args.b2run, "boundaries", s, "boundaries.parquet"))
        Bi = B.set_index("unit_key")
        tedge = tissue_edge_cells(xy, tri, args.tissue_alpha)
        key = o.index.to_numpy()
        edge_keys = set(key[tedge])
        border = B[B["ts_region"] == "Border"]
        if len(border):
            bxy = border[["x_um", "y_um"]].to_numpy(float)
            de = cKDTree(xy[tedge]).query(bxy)[0] if tedge.any() else np.full(len(bxy), np.inf)
            row["ts_border_cells"] = len(border)
            row["ts_border_on_tissue_edge_frac"] = float((de <= 15).mean())
        else:
            row["ts_border_cells"] = 0; row["ts_border_on_tissue_edge_frac"] = np.nan
        row["ts_inside_frac_all_cells"] = float((B["ts_region"] == "Inside").mean())
        row["tissue_edge_cells"] = int(tedge.sum())
        if "tsi_compartment" in B:
            row["tsi_status"] = "no_tumour_region" if (B["tsi_compartment"] == "no_tumour_region").all() else "available"
            row["tsi_interface_frac"] = float(B["tsi_interface"].mean())
            row["tsi_zero_distance_cells"] = int((B["tsi_signed_distance_um"] == 0).sum())
        # tumour-niche components at several cutoffs, same graph as xenium_boundaries.py (long links > p99 removed)
        bl = Bi.loc[key[lab], "niche"].to_numpy() if lab.any() else np.array([])
        bxy_l = xy[lab]
        if len(bxy_l) > 3:
            _, e2, L2 = delaunay_edges(bxy_l)
            e2 = e2[L2 <= np.percentile(L2, 99)]
            tn = np.isin(bl, list(tumour_niches))
            et = e2[tn[e2[:, 0]] & tn[e2[:, 1]]]
            _, cc = connected_components(sparse.coo_matrix((np.ones(len(et)), (et[:, 0], et[:, 1])), shape=(len(bl),) * 2), directed=False)
            sizes = np.bincount(cc[tn]) if tn.any() else np.array([])
            sizes = sizes[sizes > 0]
            r2 = dict(section=s, tumour_niche_cells=int(tn.sum()), tumour_label_cells=row["n_tumour_cells"],
                      components=len(sizes), largest_component=int(sizes.max()) if len(sizes) else 0)
            for cut in (1, 10, 50, 100, 250, 1000):
                r2[f"cells_in_components_ge{cut}"] = int(sizes[sizes >= cut].sum()) if len(sizes) else 0
                r2[f"components_ge{cut}"] = int((sizes >= cut).sum()) if len(sizes) else 0
            comp_rows.append(r2)
        qc.append(row)
        print(f"{s}: {len(o)} cells, edges p99 {pct[2]:.1f} max {L.max():.0f} um, graph rows >1 mm {row['graph_rows_gt_1mm']} "
              f"({time.time() - t0:.0f} s)")
    Q = pd.DataFrame(qc)
    Q.to_csv(os.path.join(args.out, "sample_qc.tsv"), sep="\t", index=False, float_format="%.4g")
    pd.DataFrame(gq).to_csv(os.path.join(args.out, "graph_shell_qc.tsv"), sep="\t", index=False, float_format="%.4g")
    pd.DataFrame(comp_rows).to_csv(os.path.join(args.out, "tsi_components.tsv"), sep="\t", index=False)

    claim("xenium_sections", len(Q)); claim("xenium_cells_total", int(Q["n_cells"].sum()))
    claim("xenium_labelled_cells", int(Q["n_labelled"].sum())); claim("xenium_T_cells", int(Q["n_T"].sum()))
    claim("niche_rows", len(nic))
    claim("validation_checks_line", subprocess.run(["grep", "-h", "total:", os.path.join(args.root, "logs/standardize_xenium_1191412.out")],
                                                   capture_output=True, text=True).stdout.strip())
    v = pd.read_csv(os.path.join(args.validation, "validation/probe_table.tsv"), sep="\t")
    focus = {1, 9, 12, 13, 17, 19, 20, 23, 28}
    m = v[(v["kind"] == "matched") & v["patient"].isin(focus) & (v["count"] > 0)]
    claim("mccord_matched_detected", len(m)); claim("mccord_matched_RE1", int((m["relative_enrichment"] == 1).sum()))
    claim("mccord_selected_ge5T", int((m["selected_ge5_T"] == "yes").sum()))
    claim("mccord_selected_countgt5", int((m["selected"] == "yes").sum()))
    O = pd.read_parquet(os.path.join(args.b2run, "b2/b2_observations.parquet"))
    claim("b2_observations", len(O)); claim("b2_tcr_cells", O["unit_key"].nunique())
    claim("b2_sections", O["section"].nunique()); claim("b2_patients", O["patient"].nunique())
    claim("b2_clonotypes", O["clonotype_id"].nunique(), str(O.drop_duplicates("clonotype_id")["chain"].value_counts().to_dict()))
    cells = O.drop_duplicates("unit_key")
    claim("b2_p9_cells", int((cells["patient"].astype(str) == "9").sum()))
    claim("b2_complete_frac", float(cells["complete"].mean())); claim("b2_has_tsi_frac", float(cells["has_tsi"].mean()))
    claim("b2_tsi_tumour_side_frac", float((cells["tsi_compartment"] == "tumour").mean()))
    claim("b2_tsi_interface_flag_frac", float(cells["tsi_interface"].mean()))
    claim("b2_tsi_distance_zero_frac", float((cells["tsi_signed_distance_um"] == 0).mean()), "flag != zero distance")
    claim("b2_ts_inside_frac", float((cells["ts_region"] == "Inside").mean()))
    claim("cells_with_multiple_observations", int((O.groupby("unit_key").size() > 1).sum()))
    claim("cells_with_TRA_and_TRB_obs", int((O.groupby("unit_key")["chain"].nunique() > 1).sum()))

    # ---------------- patient balance
    P = Q.groupby("patient").agg(sections=("section", "size"), cells=("n_cells", "sum"), T_cells=("n_T", "sum"),
                                 tumour_cells=("n_tumour_cells", "sum"), tcr_cells=("tcr_cells", "sum")).reset_index()
    nic["patient"] = nic["section"].map(dict(zip(Q["section"], Q["patient"])))
    sp = pd.crosstab(nic["niche"], nic["patient"])
    P["niches_with_ge5pct_of_patient_cells"] = [int((sp[p] / sp[p].sum() >= .05).sum()) for p in P["patient"]]
    P["tcr_cell_share"] = P["tcr_cells"] / P["tcr_cells"].sum()
    P.to_csv(os.path.join(args.out, "patient_balance.tsv"), sep="\t", index=False, float_format="%.4f")
    dom = (sp.div(sp.sum(axis=1), axis=0))
    dom.round(4).to_csv(os.path.join(args.out, "niche_patient_share.tsv"), sep="\t")
    claim("niches_with_one_patient_ge90pct", int((dom.max(axis=1) >= .9).sum()), str(dom.max(axis=1).round(2).to_dict()))

    # ---------------- TCR-blindness: refit the accepted K=10 niches from a copy with no TCR files
    if not args.skip_refit:
        tmp = os.path.join(args.out, "tcr_blind_input")
        for s in secs:
            os.makedirs(os.path.join(tmp, s), exist_ok=True)
            dst = os.path.join(tmp, s, "expression.h5ad")
            if not os.path.exists(dst):
                os.symlink(os.path.abspath(os.path.join(args.std, s, "expression.h5ad")), dst)
        cfg = json.load(open(os.path.join(args.niches, "config.json")))
        cmd = [args.python, "-W", "ignore", os.path.join(args.root, "scripts/xenium_niches.py"), "--standard", tmp,
               "--out", os.path.join(args.out, "tcr_blind_refit"), "--K", str(cfg["K"]), "--k-range", str(cfg["K"]),
               "--seeds", "1", "--n-init", str(cfg["n_init"]), "--subsample", str(cfg["subsample"]),
               "--radius", str(cfg["radius"]), "--robust-radii", ""]
        r = subprocess.run(cmd, capture_output=True, text=True)
        new = pd.read_csv(os.path.join(args.out, "tcr_blind_refit/niches.tsv.gz"), sep="\t", dtype={"unit_key": str})
        same_order = bool((new["unit_key"].to_numpy() == nic["unit_key"].to_numpy()).all())
        identical = same_order and bool((new["niche"].to_numpy() == nic["niche"].to_numpy()).all())
        from sklearn.metrics import adjusted_rand_score
        ari = adjusted_rand_score(nic["niche"], new.set_index("unit_key").loc[nic["unit_key"], "niche"])
        txt = (f"refit without any tcr_observations / shells files (symlinked expression.h5ad only)\n"
               f"command: {' '.join(cmd)}\nexit {r.returncode}\nsame cell order: {same_order}\n"
               f"identical labels: {identical}\nARI vs accepted: {ari:.6f}\n")
        open(os.path.join(args.out, "tcr_blind_check.txt"), "w").write(txt)
        claim("tcr_blind_refit_identical", identical, f"ARI {ari:.6f}")
        shutil.rmtree(tmp, ignore_errors=True)
    pd.DataFrame(claims).to_csv(os.path.join(args.out, "claims_observed.tsv"), sep="\t", index=False)
    print(f"done in {time.time() - t0:.0f} s -> {args.out}")


if __name__ == "__main__":
    main()
