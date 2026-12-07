#!/usr/bin/env python3
"""Three kinds of boundary per section, with geometry QC (sources: METHODS.md, local, not in git).

None of the three is validated against histology (no registered H&E or pathology review exists).
Field prefixes (renamed 2026-12-07; legacy runs used ts_ / tsi_ / niche_):

tmo_*  TUMOUR-MASS OUTLINE (legacy ts_*). SPIAT (Feng et al. 2023 Nat Commun) alpha hull, ported to
   Python: reference cells = --tumour-labels (hand cell labels); alpha shape = Delaunay triangles of
   the tumour cells with circumradius < alpha (same boundary points as alphahull::ahull for that
   alpha); pieces with < --n-to-exclude tumour cells dropped (SPIAT n_to_exclude = 10). Border =
   tumour cells on the shape boundary; Inside / Outside = in / not in a kept triangle; Border
   overrides Inside (SPIAT). tmo_distance_um = distance to the nearest Border cell; signed + Inside,
   - Outside, 0 Border. Margins (SPIAT define_structure, 5 layers x mean nearest-cell distance).
   Alpha: SPIAT's rule (60 if < 200 tumour cells, 90 if > 5000, else (n - 300)/160 + 60), in um.
   Where the tumour reaches the tissue edge, the outline IS the tissue edge: tmo_border_on_tissue_edge
   flags Border cells within --edge-um of the tissue outline (an alpha shape of all cells,
   --tissue-alpha um); distance_to_tissue_edge_um is given for every cell.
tni_*  TUMOUR / NON-TUMOUR NICHE INTERFACE (legacy tsi_*), a derived surrogate (new method, ours): the
   niche atlas splits into tumour and non-tumour niches (column `compartment` of --groups); the
   tumour compartment = connected tumour-niche pieces of >= --min-region-cells cells on the filtered
   Delaunay graph (CellCharter connected_components min_cells; smaller pieces = tumour_fragment,
   counted outside). Sections without such a piece = no_tumour_region (no tni distances).
   tni_interface = graph edge to the other compartment (a flag, not a distance);
   tni_signed_distance_um = distance to the nearest cell of the other compartment (never 0; + tumour,
   - non-tumour); tni_signed_hops likewise in hops (NaN when unreachable). Sensitivity of the
   compartment to --min-region-cells is reported for --tni-cutoffs in summary.tsv.
nni_*  NICHE-NICHE INTERFACE (legacy niche_*): CellCharter graph operations on the niche labels.
   nni_boundary = the cell has an edge to another niche; nni_region = same-niche connected piece of
   >= --min-region-cells cells (else -1); distance (um) and hops (NaN when unreachable) to the
   nearest boundary cell; nearest cell of another niche.

Graph for nni / tni: Delaunay of the niche-labelled cells, long edges removed exactly as for the
graph shells (xenium_shells.delaunay_adjacency, --edge-filter, default cellcharter+gap = section p99
edge length + edges crossing empty space). Cells without a niche (excluded cell types) are not in the
graph; their share is reported.
Provenance: config.json records the niches folder and the sha256 of niches.tsv.gz; xenium_b2.py
refuses boundaries built from another niche run.
Output: <out>/<section>/boundaries.parquet (+ .tsv.gz), summary.tsv, config.json.
"""
import argparse
import hashlib
import json
import os
import sys
import time

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.sparse.csgraph import connected_components, dijkstra
from scipy.spatial import Delaunay, cKDTree

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from xenium_shells import delaunay_adjacency  # noqa: E402


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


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


def alpha_outline(xy_all, is_ref, alpha, n_to_exclude, margin_layers, avg_min_dist):
    """SPIAT-style alpha hull of the reference cells: region, distance to border, structure."""
    n = len(xy_all)
    out = dict(region=np.full(n, "Outside", dtype=object), distance=np.full(n, np.nan), signed=np.full(n, np.nan),
               structure=np.full(n, "no_outline", dtype=object), border=np.zeros(0, int))
    T = np.where(is_ref)[0]
    if len(T) < 3:
        return out
    tri = Delaunay(xy_all[T])
    keep = circumradius(xy_all[T][tri.simplices]) < alpha
    simp = tri.simplices[keep]
    if not len(simp):
        return out
    nt = len(simp)
    edges = np.vstack([simp[:, [0, 1]], simp[:, [1, 2]], simp[:, [0, 2]]])
    edges.sort(axis=1)
    tri_id = np.tile(np.arange(nt), 3)
    order = np.lexsort((edges[:, 1], edges[:, 0]))
    e_s, t_s = edges[order], tri_id[order]
    same = np.all(e_s[1:] == e_s[:-1], axis=1)
    A = sparse.coo_matrix((np.ones(same.sum()), (t_s[:-1][same], t_s[1:][same])), shape=(nt, nt))
    ncomp, comp = connected_components(A, directed=False)
    pairs = np.unique(np.c_[np.repeat(comp, 3), simp.ravel()], axis=0)  # (piece, cell) pairs
    cells_per = np.bincount(pairs[:, 0], minlength=ncomp)
    good = np.isin(comp, np.where(cells_per >= n_to_exclude)[0])
    simp = simp[good]
    if not len(simp):
        return out
    edges = np.vstack([simp[:, [0, 1]], simp[:, [1, 2]], simp[:, [0, 2]]])
    edges.sort(axis=1)
    uniq, cnt = np.unique(edges, axis=0, return_counts=True)
    border = T[np.unique(uniq[cnt == 1].ravel())]
    kept = np.zeros(len(tri.simplices), bool)
    kept[np.where(keep)[0][good]] = True
    loc = tri.find_simplex(xy_all)
    inside = (loc >= 0) & kept[np.maximum(loc, 0)]
    region = np.where(inside, "Inside", "Outside").astype(object)
    region[border] = "Border"
    d, _ = cKDTree(xy_all[border]).query(xy_all)
    d[border] = 0.0
    m = margin_layers * avg_min_dist
    st = np.where(region == "Inside", np.where(d < m, "internal_margin", "tumour_inside"),
                  np.where(region == "Outside", np.where(d < m, "external_margin", "outside"), "border"))
    out.update(region=region, distance=d, signed=np.where(region == "Inside", d, np.where(region == "Outside", -d, 0.0)),
               structure=st.astype(object), border=border)
    return out


def tumour_compartment(e, tn, n, min_cells):
    et = e[tn[e[:, 0]] & tn[e[:, 1]]]
    _, tcomp = connected_components(sparse.coo_matrix((np.ones(len(et)), (et[:, 0], et[:, 1])), shape=(n, n)), directed=False)
    tsize = np.bincount(tcomp)
    return tn & (tsize[tcomp] >= min_cells)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--standard", required=True)
    ap.add_argument("--niches", required=True, help="xenium_niches.py output folder (niches.tsv.gz)")
    ap.add_argument("--groups", required=True, help="niche names file (niche, name, group, compartment) for tni_*")
    ap.add_argument("--out", required=True)
    ap.add_argument("--tumour-labels", default="Tumor 1,Tumor 2")
    ap.add_argument("--alpha", type=float, default=None, help="um; default SPIAT's rule from the number of tumour cells")
    ap.add_argument("--alpha-sensitivity", default="45,180", help="extra alphas (um): border / inside cells reported")
    ap.add_argument("--n-to-exclude", type=int, default=10)
    ap.add_argument("--margin-layers", type=int, default=5)
    ap.add_argument("--edge-filter", default="cellcharter+gap", choices=["none", "cellcharter", "cellcharter+gap"])
    ap.add_argument("--long-link-percentile", type=float, default=99.0)
    ap.add_argument("--min-region-cells", type=int, default=250)
    ap.add_argument("--tni-cutoffs", default="1,50,100,250,500,1000", help="min tumour piece sizes reported (sensitivity)")
    ap.add_argument("--tissue-alpha", type=float, default=50.0, help="um, alpha shape of all cells = tissue outline")
    ap.add_argument("--edge-um", type=float, default=15.0, help="tumour-outline border cells this close to the tissue outline are flagged")
    ap.add_argument("--samples", default=None)
    args = ap.parse_args()
    import anndata as ad
    t0 = time.time()
    os.makedirs(args.out, exist_ok=True)
    tl = set(args.tumour_labels.split(","))
    npath = os.path.join(args.niches, "niches.tsv.gz")
    nic = pd.read_csv(npath, sep="\t", dtype={"unit_key": str, "section": str}).set_index("unit_key")["niche"]
    gr = pd.read_csv(args.groups, sep="\t", comment="#", dtype={"niche": int})
    assert set(gr["compartment"]) <= {"tumour", "non_tumour"}, "compartment must be tumour / non_tumour"
    assert set(nic.unique()) <= set(gr["niche"]), "every niche needs a row in --groups"
    tumour_niches = set(gr.loc[gr["compartment"] == "tumour", "niche"])
    cutoffs = [int(x) for x in args.tni_cutoffs.split(",") if x]
    secs = sorted(d for d in os.listdir(args.standard) if os.path.exists(os.path.join(args.standard, d, "expression.h5ad")))
    if args.samples:
        secs = [s for s in secs if s in set(args.samples.split(","))]
    summ = []
    for s in secs:
        o_all = ad.read_h5ad(os.path.join(args.standard, s, "expression.h5ad"), backed="r").obs
        xy_all = o_all[["x_um", "y_um"]].to_numpy(float)
        nn_all = cKDTree(xy_all).query(xy_all, k=2)[0][:, 1]
        # tissue outline from all cells (incl. cells without a niche)
        tis = alpha_outline(xy_all, np.ones(len(xy_all), bool), args.tissue_alpha, args.n_to_exclude, 1, float(nn_all.mean()))
        d_edge_all = pd.Series(tis["distance"], index=o_all.index)
        has = o_all.index.isin(nic.index)
        o = o_all[has]
        xy = o[["x_um", "y_um"]].to_numpy(float)
        ct = o["cell_type"].astype(str).to_numpy()
        lab = nic.loc[o.index].to_numpy()
        n = len(o)
        is_t = np.isin(ct, list(tl))
        tree = cKDTree(xy)
        nn = tree.query(xy, k=2)[0][:, 1]
        avg_min = float(nn.mean())
        d_edge = d_edge_all.loc[o.index].to_numpy()
        # A. tumour-mass outline
        alpha = args.alpha or spiat_alpha(int(is_t.sum()))
        tm = alpha_outline(xy, is_t, alpha, args.n_to_exclude, args.margin_layers, avg_min)
        on_edge = np.zeros(n, bool)
        on_edge[tm["border"]] = d_edge[tm["border"]] <= args.edge_um
        sens = {}
        for a in [float(x) for x in args.alpha_sensitivity.split(",") if x]:
            t2 = alpha_outline(xy, is_t, a, args.n_to_exclude, args.margin_layers, avg_min)
            sens[a] = (int((t2["region"] == "Border").sum()), int((t2["region"] == "Inside").sum()),
                       float(np.mean(t2["region"] == tm["region"])))
        # graph (same long-edge filter as the graph shells)
        occ = float(np.quantile(nn, 0.99))
        G, _, _, eqc = delaunay_adjacency(xy, None, args.edge_filter, args.long_link_percentile, occ, tree)
        Gu = sparse.triu(G, k=1).tocoo()
        e = np.c_[Gu.row, Gu.col]
        # C. niche-niche interface
        inter = lab[e[:, 0]] != lab[e[:, 1]]
        ei = e[inter]
        boundary = np.zeros(n, bool)
        boundary[ei.ravel()] = True
        adj = [set() for _ in range(n)]
        for a_, b_ in ei:
            adj[a_].add(int(lab[b_])); adj[b_].add(int(lab[a_]))
        n_inter = np.bincount(ei.ravel(), minlength=n)
        es = e[~inter]
        _, comp = connected_components(sparse.coo_matrix((np.ones(len(es)), (es[:, 0], es[:, 1])), shape=(n, n)), directed=False)
        size = np.bincount(comp)
        region = np.where(size[comp] >= args.min_region_cells, comp, -1)
        bidx = np.where(boundary)[0]
        dist_b = tree.query(xy)[0] * np.nan if not len(bidx) else cKDTree(xy[bidx]).query(xy)[0]
        hops = dijkstra(G, unweighted=True, indices=bidx, min_only=True) if len(bidx) else np.full(n, np.inf)
        hops = np.where(np.isfinite(hops), hops, np.nan)
        d_other = np.full(n, np.nan); n_other = np.full(n, -1)
        for c in np.unique(lab):
            m = lab == c
            if m.all():
                continue
            dd, ii = cKDTree(xy[~m]).query(xy[m])
            d_other[m] = dd; n_other[m] = lab[~m][ii]
        # B. tumour / non-tumour niche interface
        tn = np.isin(lab, list(tumour_niches))
        tc = tumour_compartment(e, tn, n, args.min_region_cells)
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
            iface[:] = False
        B = pd.DataFrame({
            "unit_key": o.index, "unit_id": o["unit_id"].to_numpy(), "section": s, "cell_type": ct, "niche": lab,
            "x_um": xy[:, 0], "y_um": xy[:, 1], "distance_to_tissue_edge_um": d_edge,
            "tmo_region": tm["region"], "tmo_structure": tm["structure"], "tmo_distance_um": tm["distance"],
            "tmo_signed_distance_um": tm["signed"], "tmo_border_on_tissue_edge": on_edge,
            "tni_compartment": comp_lab, "tni_interface": iface, "tni_signed_distance_um": sd, "tni_signed_hops": sh,
            "nni_boundary": boundary, "nni_n_inter_edges": n_inter, "nni_adjacent": [",".join(map(str, sorted(a_))) for a_ in adj],
            "nni_region": region, "nni_boundary_distance_um": dist_b, "nni_boundary_hops": hops,
            "nni_nearest_other_niche": n_other, "nni_nearest_other_niche_distance_um": d_other,
        })
        d = os.path.join(args.out, s)
        os.makedirs(d, exist_ok=True)
        B.to_parquet(os.path.join(d, "boundaries.parquet"), index=False)
        B.to_csv(os.path.join(d, "boundaries.tsv.gz"), sep="\t", index=False, float_format="%.3f")
        nb = len(tm["border"])
        row = dict(section=s, n_cells_all=len(o_all), n_cells_with_niche=n, frac_cells_without_niche=1 - n / len(o_all),
                   tissue_alpha_um=args.tissue_alpha, tissue_edge_cells=len(tis["border"]),
                   n_tumour_label=int(is_t.sum()), tmo_alpha_um=alpha, tmo_border_cells=nb,
                   tmo_inside_cells_excl_border=int((tm["region"] == "Inside").sum()),
                   tmo_border_on_tissue_edge=int(on_edge.sum()), tmo_border_on_tissue_edge_frac=on_edge.sum() / nb if nb else np.nan,
                   graph_edge_filter=args.edge_filter, graph_edges_total=eqc["edges_total"], graph_edges_kept=eqc["edges_kept"],
                   graph_p99_um=eqc["percentile_threshold_um"], graph_removed_gap=eqc["removed_gap"],
                   graph_components=eqc["components"], graph_isolated_cells=eqc["isolated_cells"],
                   nni_boundary_cells=int(boundary.sum()), nni_boundary_frac=float(boundary.mean()),
                   nni_regions=int(len(np.unique(region[region >= 0]))), nni_cells_in_fragments=int((region < 0).sum()),
                   nni_hops_unreachable=int(np.isnan(hops).sum()),
                   tni_status="available" if tc.any() else "no_tumour_region", tni_tumour_niche_cells=int(tn.sum()),
                   tni_tumour_compartment_cells=int(tc.sum()), tni_interface_cells=int(iface.sum()),
                   tni_zero_distance_cells=int((sd == 0).sum()), tni_hops_unreachable=int((np.isnan(sh) & ~np.isnan(sd)).sum()))
        for k in cutoffs:
            tk = tumour_compartment(e, tn, n, k)
            ik = np.zeros(n, bool); xk = tk[e[:, 0]] != tk[e[:, 1]]; ik[e[xk].ravel()] = tk.any()
            row[f"tni_min{k}_compartment_cells"] = int(tk.sum()); row[f"tni_min{k}_interface_cells"] = int(ik.sum())
        for a, (nb2, ni2, agree) in sens.items():
            row[f"tmo_alpha{a:g}_border_cells"] = nb2; row[f"tmo_alpha{a:g}_inside_cells"] = ni2; row[f"tmo_alpha{a:g}_side_agreement"] = agree
        summ.append(row)
        print(f"{s}: {n}/{len(o_all)} cells with a niche; tumour-mass outline: {int(is_t.sum())} tumour-label cells, alpha "
              f"{alpha:.0f} um, border {nb} ({row['tmo_border_on_tissue_edge_frac']:.0%} on the tissue edge); graph kept "
              f"{eqc['edges_kept']}/{eqc['edges_total']} edges, {eqc['components']} components; niche-niche boundary "
              f"{boundary.mean():.1%}; tni {row['tni_status']} (compartment {int(tc.sum())}, interface {int(iface.sum())}) "
              f"({time.time() - t0:.0f} s)")
    S = pd.DataFrame(summ)
    S.to_csv(os.path.join(args.out, "summary.tsv"), sep="\t", index=False, float_format="%.4g")
    cfg = dict(vars(args), niches_realpath=os.path.realpath(args.niches), niches_sha256=sha256(npath),
               groups_sha256=sha256(args.groups), prefixes=dict(tmo="tumour-mass outline (legacy ts_)",
               tni="tumour/non-tumour niche interface (legacy tsi_)", nni="niche-niche interface (legacy niche_)"),
               created=time.strftime("%Y-%m-%dT%H:%M:%S"))
    json.dump(cfg, open(os.path.join(args.out, "config.json"), "w"), indent=1)
    print(f"done -> {args.out}")


if __name__ == "__main__":
    main()
