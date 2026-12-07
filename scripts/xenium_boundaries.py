#!/usr/bin/env python3
"""Tumour-stroma and niche-niche boundaries per section (sources: metadata/NICHE_BOUNDARY_METHODS.md).

A. Tumour-stroma interface, SPIAT (Feng et al. 2023 Nat Commun) ported to Python:
   reference cells = --tumour-labels; their alpha hull is computed as the alpha shape (Delaunay
   triangles of the tumour cells with circumradius < alpha; the alpha shape has the same boundary
   points as SPIAT's alphahull::ahull for the same alpha), pieces with < --n-to-exclude tumour cells
   are dropped (SPIAT n_to_exclude = 10). Border cells = tumour cells on the shape's boundary
   (SPIAT "Border"); every cell is Inside or Outside (point in the kept triangles, SPIAT's
   point.in.polygon step). ts_distance_um = distance to the nearest border cell (SPIAT
   calculate_distance_to_margin); ts_signed_distance_um = + Inside, - Outside, 0 Border. Margins
   (SPIAT define_structure, n_margin_layers = 5): margin width = 5 x the average distance from a
   cell to its nearest cell; ts_structure = tumour_inside / internal_margin / border /
   external_margin / outside. Alpha: SPIAT's default rule (60 if < 200 tumour cells, 90 if > 5000,
   else (n - 300)/160 + 60), applied in um, plus --alpha-sensitivity values.
B. Niche-niche boundaries, CellCharter (Varrone et al. 2024) graph operations: Delaunay graph of the
   niche-labelled cells, edges above the --long-link-percentile of edge lengths removed
   (remove_long_links), inter-niche edges kept (remove_intra_cluster_links). niche_boundary = the
   cell has an inter-niche edge; niche_adjacent = niches across those edges; niche_region =
   connected component of same-niche edges with >= --min-region-cells cells (connected_components,
   min_cells = 250; smaller pieces -1). For every cell: distance (um) and Delaunay hops to the nearest
   niche-boundary cell, and the nearest cell of another niche (distance, niche).
C. Local tumour-stroma interface (tsi_*, with --groups): A traces the outline of the tumour mass
   (invasive margin); in tumour-dominated sections nearly every cell is Inside, so stroma inside the
   tumour is not resolved. C applies B's graph operations to two compartments, tumour niches vs
   non-tumour niches (column `compartment` of --groups; niches are TCR-blind). The tumour compartment
   is the connected tumour-niche pieces with >= --min-region-cells cells (CellCharter min_cells);
   smaller pieces are labelled tumour_fragment and count as outside; a section with no such piece is
   no_tumour_region and gets no tsi distances. tsi_interface = the
   cell has an edge (same Delaunay graph, long links removed) to the other compartment;
   tsi_signed_distance_um = distance to the nearest cell of the other compartment, + in the tumour
   compartment, - in the non-tumour compartment; tsi_signed_hops = the same in Delaunay hops.
Inputs: standardized sections (expression.h5ad obs: cell_type, x_um, y_um) and xenium_niches.py
niches.tsv.gz. Output: <out>/<section>/boundaries.parquet (+ .tsv.gz) and summary.tsv.
"""
import argparse
import json
import os
import time

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.sparse.csgraph import connected_components, dijkstra
from scipy.spatial import Delaunay, cKDTree


def spiat_alpha(n):
    if n < 200:
        return 60.0
    if n > 5000:
        return 90.0
    return (n - 300) / 160 + 60


def circumradius(P):
    a = np.linalg.norm(P[:, 0] - P[:, 1], axis=1)
    b = np.linalg.norm(P[:, 1] - P[:, 2], axis=1)
    c = np.linalg.norm(P[:, 2] - P[:, 0], axis=1)
    s = (a + b + c) / 2
    area = np.sqrt(np.maximum(s * (s - a) * (s - b) * (s - c), 0))
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(area > 0, a * b * c / (4 * area), np.inf)


def tumour_stroma(xy_all, is_tumour, alpha, n_to_exclude, margin_layers, avg_min_dist):
    out = dict(ts_region=np.full(len(xy_all), "Outside", dtype=object), ts_distance_um=np.full(len(xy_all), np.nan))
    T = np.where(is_tumour)[0]
    if len(T) < 3:
        return out, 0, 0
    tri = Delaunay(xy_all[T])
    keep = circumradius(xy_all[T][tri.simplices]) < alpha
    simp = tri.simplices[keep]
    if not len(simp):
        return out, 0, 0
    # pieces of the shape (triangles sharing an edge); drop pieces with < n_to_exclude tumour cells
    nt = len(simp)
    edges = np.vstack([simp[:, [0, 1]], simp[:, [1, 2]], simp[:, [0, 2]]])
    edges.sort(axis=1)
    tri_id = np.tile(np.arange(nt), 3)
    order = np.lexsort((edges[:, 1], edges[:, 0]))
    e_s, t_s = edges[order], tri_id[order]
    same = np.all(e_s[1:] == e_s[:-1], axis=1)
    A = sparse.coo_matrix((np.ones(same.sum()), (t_s[:-1][same], t_s[1:][same])), shape=(nt, nt))
    ncomp, comp = connected_components(A, directed=False)
    cells_per = np.array([len(np.unique(simp[comp == c])) for c in range(ncomp)])
    good = np.isin(comp, np.where(cells_per >= n_to_exclude)[0])
    simp = simp[good]
    if not len(simp):
        return out, 0, 0
    # boundary edges = edges of exactly one kept triangle; border cells = their vertices
    edges = np.vstack([simp[:, [0, 1]], simp[:, [1, 2]], simp[:, [0, 2]]])
    edges.sort(axis=1)
    uniq, cnt = np.unique(edges, axis=0, return_counts=True)
    border_local = np.unique(uniq[cnt == 1].ravel())
    border = T[border_local]
    # Inside = in a kept triangle of the tumour triangulation
    kept = np.zeros(len(tri.simplices), bool)
    kept_idx = np.where(keep)[0][good]
    kept[kept_idx] = True
    loc = tri.find_simplex(xy_all)
    inside = (loc >= 0) & kept[np.maximum(loc, 0)]
    region = np.where(inside, "Inside", "Outside").astype(object)
    region[border] = "Border"
    d, _ = cKDTree(xy_all[border]).query(xy_all)
    d[border] = 0.0
    out["ts_region"] = region
    out["ts_distance_um"] = d
    out["ts_signed_distance_um"] = np.where(region == "Inside", d, np.where(region == "Outside", -d, 0.0))
    m = margin_layers * avg_min_dist
    st = np.where(region == "Inside", np.where(d < m, "internal_margin", "tumour_inside"),
                  np.where(region == "Outside", np.where(d < m, "external_margin", "outside"), "border"))
    out["ts_structure"] = st.astype(object)
    return out, len(border), int(inside.sum())


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--standard", required=True)
    ap.add_argument("--niches", required=True, help="xenium_niches.py output folder (niches.tsv.gz)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--tumour-labels", default="Tumor 1,Tumor 2")
    ap.add_argument("--alpha", type=float, default=None, help="um; default SPIAT's rule from the number of tumour cells")
    ap.add_argument("--alpha-sensitivity", default="45,180", help="extra alphas (um): border cells / inside cells reported")
    ap.add_argument("--n-to-exclude", type=int, default=10)
    ap.add_argument("--margin-layers", type=int, default=5)
    ap.add_argument("--long-link-percentile", type=float, default=99.0)
    ap.add_argument("--min-region-cells", type=int, default=250)
    ap.add_argument("--samples", default=None)
    ap.add_argument("--groups", default=None, help="niche names file (niche, name, group, compartment) for tsi_*")
    args = ap.parse_args()
    import anndata as ad
    t0 = time.time()
    os.makedirs(args.out, exist_ok=True)
    tl = set(args.tumour_labels.split(","))
    nic = pd.read_csv(os.path.join(args.niches, "niches.tsv.gz"), sep="\t", dtype={"unit_key": str, "section": str})
    nic = nic.set_index("unit_key")["niche"]
    tumour_niches = None
    if args.groups:
        gr = pd.read_csv(args.groups, sep="\t", comment="#", dtype={"niche": int})
        assert set(gr["compartment"]) <= {"tumour", "non_tumour"}, "compartment must be tumour / non_tumour"
        assert set(nic.unique()) <= set(gr["niche"]), "every niche needs a row in --groups"
        tumour_niches = set(gr.loc[gr["compartment"] == "tumour", "niche"])
    secs = sorted(d for d in os.listdir(args.standard) if os.path.exists(os.path.join(args.standard, d, "expression.h5ad")))
    if args.samples:
        secs = [s for s in secs if s in set(args.samples.split(","))]
    summ = []
    for s in secs:
        o = ad.read_h5ad(os.path.join(args.standard, s, "expression.h5ad"), backed="r").obs
        o = o[o.index.isin(nic.index)]
        xy = o[["x_um", "y_um"]].to_numpy(float)
        ct = o["cell_type"].astype(str).to_numpy()
        lab = nic.loc[o.index].to_numpy()
        n = len(o)
        is_t = np.isin(ct, list(tl))
        nn = cKDTree(xy).query(xy, k=2)[0][:, 1]
        avg_min = float(nn.mean())
        alpha = args.alpha or spiat_alpha(int(is_t.sum()))
        ts, n_border, n_inside = tumour_stroma(xy, is_t, alpha, args.n_to_exclude, args.margin_layers, avg_min)
        sens = {}
        for a in [float(x) for x in args.alpha_sensitivity.split(",") if x]:
            t2, nb2, ni2 = tumour_stroma(xy, is_t, a, args.n_to_exclude, args.margin_layers, avg_min)
            sens[a] = (nb2, ni2)
            # agreement of the side (Inside / Outside / Border) with the primary alpha
            sens[a] += (float(np.mean(t2["ts_region"] == ts["ts_region"])),)

        # niche-niche: Delaunay graph, long links removed
        tri = Delaunay(xy, qhull_options="QJ")
        e = np.vstack([tri.simplices[:, [0, 1]], tri.simplices[:, [1, 2]], tri.simplices[:, [0, 2]]])
        e = np.unique(np.sort(e, axis=1), axis=0)
        L = np.linalg.norm(xy[e[:, 0]] - xy[e[:, 1]], axis=1)
        thr = float(np.percentile(L[L > 0], args.long_link_percentile))
        e = e[L <= thr]
        G = sparse.coo_matrix((np.ones(2 * len(e)), (np.r_[e[:, 0], e[:, 1]], np.r_[e[:, 1], e[:, 0]])), shape=(n, n)).tocsr()
        inter = lab[e[:, 0]] != lab[e[:, 1]]
        ei = e[inter]
        boundary = np.zeros(n, bool)
        boundary[ei.ravel()] = True
        adj = [set() for _ in range(n)]
        for a_, b_ in ei:
            adj[a_].add(int(lab[b_])); adj[b_].add(int(lab[a_]))
        n_inter = np.bincount(ei.ravel(), minlength=n)
        # connected niche regions (same-niche edges)
        es = e[~inter]
        Gs = sparse.coo_matrix((np.ones(len(es)), (es[:, 0], es[:, 1])), shape=(n, n))
        ncomp, comp = connected_components(Gs, directed=False)
        size = np.bincount(comp)
        region = np.where(size[comp] >= args.min_region_cells, comp, -1)
        # distance and hops to the nearest niche-boundary cell
        bidx = np.where(boundary)[0]
        dist_b = cKDTree(xy[bidx]).query(xy)[0] if len(bidx) else np.full(n, np.nan)
        hops = dijkstra(G, unweighted=True, indices=bidx, min_only=True) if len(bidx) else np.full(n, np.nan)
        # nearest cell of another niche
        d_other = np.full(n, np.nan); n_other = np.full(n, -1)
        for c in np.unique(lab):
            m = lab == c
            if m.all():
                continue
            tr = cKDTree(xy[~m])
            dd, ii = tr.query(xy[m])
            d_other[m] = dd
            n_other[m] = lab[~m][ii]
        # C. local tumour-stroma interface: tumour-niche vs non-tumour-niche compartments
        tsi = {}
        if tumour_niches is not None:
            tn = np.isin(lab, list(tumour_niches))
            # tumour compartment = connected tumour-niche pieces with >= --min-region-cells cells (same
            # rule as niche_region); smaller pieces are tumour_fragment and count as the outside
            et = e[tn[e[:, 0]] & tn[e[:, 1]]]
            _, tcomp = connected_components(sparse.coo_matrix((np.ones(len(et)), (et[:, 0], et[:, 1])), shape=(n, n)),
                                            directed=False)
            tsize = np.bincount(tcomp)
            tc = tn & (tsize[tcomp] >= args.min_region_cells)
            iface = np.zeros(n, bool)
            x_ = tc[e[:, 0]] != tc[e[:, 1]]
            iface[e[x_].ravel()] = True
            sd = np.full(n, np.nan); sh = np.full(n, np.nan)
            if tc.any() and (~tc).any():
                sd[tc] = cKDTree(xy[~tc]).query(xy[tc])[0]
                sd[~tc] = -cKDTree(xy[tc]).query(xy[~tc])[0]
                h_to_non = dijkstra(G, unweighted=True, indices=np.where(~tc)[0], min_only=True)
                h_to_tum = dijkstra(G, unweighted=True, indices=np.where(tc)[0], min_only=True)
                sh = np.where(tc, h_to_non, -h_to_tum)
                sh[~np.isfinite(sh)] = np.nan
            comp_lab = np.where(tc, "tumour", np.where(tn, "tumour_fragment", "non_tumour")).astype(object)
            if not tc.any():
                comp_lab[:] = "no_tumour_region"
            tsi = {"tsi_compartment": comp_lab, "tsi_interface": iface,
                   "tsi_signed_distance_um": sd, "tsi_signed_hops": sh}
        B = pd.DataFrame({
            "unit_key": o.index, "unit_id": o["unit_id"].to_numpy(), "section": s, "cell_type": ct, "niche": lab,
            "x_um": xy[:, 0], "y_um": xy[:, 1],
            "ts_region": ts["ts_region"], "ts_structure": ts.get("ts_structure", np.full(n, "no_tumour", dtype=object)),
            "ts_distance_um": ts["ts_distance_um"], "ts_signed_distance_um": ts.get("ts_signed_distance_um", np.full(n, np.nan)),
            "niche_boundary": boundary, "niche_n_inter_edges": n_inter,
            "niche_adjacent": [",".join(map(str, sorted(a_))) for a_ in adj],
            "niche_region": region, "niche_boundary_distance_um": dist_b, "niche_boundary_hops": hops,
            "nearest_other_niche": n_other, "nearest_other_niche_distance_um": d_other,
            **tsi,
        })
        d = os.path.join(args.out, s)
        os.makedirs(d, exist_ok=True)
        B.to_parquet(os.path.join(d, "boundaries.parquet"), index=False)
        B.to_csv(os.path.join(d, "boundaries.tsv.gz"), sep="\t", index=False, float_format="%.3f")
        row = dict(section=s, n_cells=n, n_tumour=int(is_t.sum()), alpha_um=alpha, avg_min_dist_um=avg_min,
                   margin_um=args.margin_layers * avg_min, ts_border_cells=n_border, ts_inside_cells=n_inside,
                   long_link_threshold_um=thr, niche_boundary_cells=int(boundary.sum()),
                   niche_regions=int(len(np.unique(region[region >= 0]))), cells_in_fragments=int((region < 0).sum()))
        if tsi:
            row.update(tsi_tumour_compartment_cells=int((tsi["tsi_compartment"] == "tumour").sum()),
                       tsi_interface_cells=int(tsi["tsi_interface"].sum()))
        for a, (nb2, ni2, agree) in sens.items():
            row[f"alpha{a:g}_border_cells"] = nb2; row[f"alpha{a:g}_inside_cells"] = ni2; row[f"alpha{a:g}_side_agreement"] = agree
        summ.append(row)
        print(f"{s}: {n} cells, tumour {is_t.sum()} (alpha {alpha:.0f} um): border {n_border}, inside {n_inside}; "
              f"niche boundary cells {boundary.sum()} ({boundary.mean():.1%}), regions {row['niche_regions']}, "
              f"long-link cut {thr:.1f} um"
              + (f"; tumour compartment {row['tsi_tumour_compartment_cells']}, interface {row['tsi_interface_cells']}" if tsi else "")
              + f" ({time.time() - t0:.0f} s)")
    S = pd.DataFrame(summ)
    S.to_csv(os.path.join(args.out, "summary.tsv"), sep="\t", index=False, float_format="%.4g")
    json.dump(vars(args), open(os.path.join(args.out, "config.json"), "w"), indent=1)
    print(f"done -> {args.out}")


if __name__ == "__main__":
    main()
