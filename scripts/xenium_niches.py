#!/usr/bin/env python3
"""B1: tissue-wide spatial niche atlas from cell types and positions only (no TCR information).

Baseline agreed with the lab: cell annotation -> local neighbourhood cell-type composition ->
K-means -> niche labels. The method follows established "cellular neighbourhood" workflows (see
metadata/NICHE_BOUNDARY_METHODS.md for the sources and the reasons for each default):
  1. For every labelled cell, its neighbourhood is taken within its own section only: the
     --k nearest cells (--neighbors knn) or all cells within --radius um (--neighbors radius); the
     centre cell is included or not (--include-center).
  2. The neighbourhood vector is the count or the fraction (--composition) of each cell type.
  3. K-means on these vectors, jointly over all sections (one shared atlas); K is scanned over
     --k-range with several seeds; for each K: inertia, silhouette on a subsample, and stability =
     mean adjusted Rand index between seeds and between subsample fits.
  4. For the chosen --K: niche of every cell, niche composition (mean fraction per cell type),
     niche gene programme (mean log-normalised expression and the most enriched genes against all
     other cells), spatial coherence (fraction of a cell's neighbours in the same niche), niche
     share per section. Names are assigned afterwards by hand from these tables (labels file).
Inputs: the standardized sections (expression.h5ad: obs cell_type, x_um, y_um; X raw counts).
Cells whose cell_type is "exclude" or "not clustered" take no part and get no niche.
Outputs in --out: k_scan.tsv, niches.tsv.gz (unit_key, section, niche), niche_composition.tsv,
niche_genes.tsv, niche_by_section.tsv, coherence.tsv, config.json. TCR columns are never read.
"""
import argparse
import json
import os
import sys
import time

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

SKIP = {"exclude", "not clustered", ""}


def neighbourhoods(xy, codes, n_types, mode, k, radius, include_center):
    tree = cKDTree(xy)
    n = len(xy)
    M = np.zeros((n, n_types), dtype=np.float32)
    if mode == "knn":
        kk = k + (0 if include_center else 1)
        kk = min(kk, n)
        _, idx = tree.query(xy, k=kk)
        idx = np.atleast_2d(idx)
        if not include_center:
            idx = idx[:, 1:]
        for j in range(idx.shape[1]):
            np.add.at(M, (np.arange(n), codes[idx[:, j]]), 1)
    else:
        hits = tree.query_ball_point(xy, r=radius)
        for i, h in enumerate(hits):
            h = np.asarray(h)
            if not include_center:
                h = h[h != i]
            np.add.at(M[i], codes[h], 1)
    return M


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--standard", required=True, help="outputs/standard/GSE300147/<run>")
    ap.add_argument("--out", required=True)
    ap.add_argument("--neighbors", choices=("knn", "radius"), default="knn")
    ap.add_argument("--k", type=int, default=20, help="neighbours per cell (knn)")
    ap.add_argument("--radius", type=float, default=50.0, help="um (radius)")
    ap.add_argument("--include-center", action="store_true")
    ap.add_argument("--composition", choices=("fraction", "count"), default="fraction")
    ap.add_argument("--k-range", default="4,6,8,10,12,14,16")
    ap.add_argument("--K", type=int, default=None, help="number of niches to keep; default: report the scan only")
    ap.add_argument("--seeds", type=int, default=5)
    ap.add_argument("--subsample", type=int, default=200000, help="cells for silhouette / subsample stability")
    ap.add_argument("--n-init", type=int, default=10)
    ap.add_argument("--samples", default=None)
    args = ap.parse_args()
    import anndata as ad
    from sklearn.cluster import KMeans
    from sklearn.metrics import adjusted_rand_score, silhouette_score
    t0 = time.time()
    os.makedirs(args.out, exist_ok=True)
    secs = sorted(d for d in os.listdir(args.standard) if os.path.exists(os.path.join(args.standard, d, "expression.h5ad")))
    if args.samples:
        secs = [s for s in secs if s in set(args.samples.split(","))]

    # cell types present anywhere (fixed order)
    obs_all = {}
    for s in secs:
        o = ad.read_h5ad(os.path.join(args.standard, s, "expression.h5ad"), backed="r").obs
        obs_all[s] = o[["unit_id", "section", "patient", "x_um", "y_um", "cell_type"]].copy()
    types = sorted({t for o in obs_all.values() for t in o["cell_type"].unique() if t not in SKIP})
    tcode = {t: i for i, t in enumerate(types)}
    print(f"{len(secs)} sections; cell types: {', '.join(types)}")

    feats, keys, sec_of = [], [], []
    for s in secs:
        o = obs_all[s]
        o = o[~o["cell_type"].isin(SKIP)]
        xy = o[["x_um", "y_um"]].to_numpy(float)
        codes = np.array([tcode[t] for t in o["cell_type"].astype(str)], dtype=np.int64)
        M = neighbourhoods(xy, codes, len(types), args.neighbors, args.k, args.radius, args.include_center)
        if args.composition == "fraction":
            tot = M.sum(axis=1, keepdims=True)
            M = np.divide(M, tot, out=np.zeros_like(M), where=tot > 0)
        feats.append(M); keys += list(o.index); sec_of += [s] * len(o)
        print(f"  {s}: {len(o)} labelled cells")
    F = np.vstack(feats)
    sec_of = np.array(sec_of)
    print(f"neighbourhood matrix {F.shape} ({time.time() - t0:.0f} s)")

    rng = np.random.default_rng(0)
    sub = rng.choice(len(F), min(args.subsample, len(F)), replace=False)
    scan = []
    fits = {}
    for K in [int(x) for x in args.k_range.split(",")]:
        labs, inert = [], []
        for seed in range(args.seeds):
            km = KMeans(n_clusters=K, n_init=args.n_init, random_state=seed).fit(F)
            labs.append(km.labels_); inert.append(km.inertia_)
            if seed == 0:
                fits[K] = km
        ari_seed = np.mean([adjusted_rand_score(labs[0], l) for l in labs[1:]]) if len(labs) > 1 else np.nan
        # subsample stability: fit on two disjoint halves of the subsample, compare on the subsample
        h = rng.permutation(sub)
        a, b = h[: len(h) // 2], h[len(h) // 2:]
        ka = KMeans(n_clusters=K, n_init=args.n_init, random_state=11).fit(F[a])
        kb = KMeans(n_clusters=K, n_init=args.n_init, random_state=12).fit(F[b])
        ari_sub = adjusted_rand_score(ka.predict(F[sub]), kb.predict(F[sub]))
        sil = silhouette_score(F[sub[:50000]], labs[0][sub[:50000]])
        scan.append(dict(K=K, inertia=float(np.mean(inert)), silhouette=float(sil), ari_between_seeds=float(ari_seed),
                         ari_between_halves=float(ari_sub), min_niche_fraction=float(np.bincount(labs[0], minlength=K).min() / len(F))))
        print(f"  K={K:3d} inertia {np.mean(inert):.4g}  silhouette {sil:.3f}  ARI seeds {ari_seed:.3f}  ARI halves {ari_sub:.3f} "
              f"({time.time() - t0:.0f} s)")
    pd.DataFrame(scan).to_csv(os.path.join(args.out, "k_scan.tsv"), sep="\t", index=False)
    cfg = dict(vars(args), cell_types=types, n_cells=int(len(F)), sections=secs, scan=scan,
               created=time.strftime("%Y-%m-%dT%H:%M:%S"))
    if args.K is None:
        json.dump(cfg, open(os.path.join(args.out, "config.json"), "w"), indent=1)
        print("scan only (no --K); choose K from k_scan.tsv")
        return

    K = args.K
    km = fits.get(K) or KMeans(n_clusters=K, n_init=args.n_init, random_state=0).fit(F)
    lab = km.labels_
    niche = pd.DataFrame({"unit_key": keys, "section": sec_of, "niche": lab})
    niche.to_csv(os.path.join(args.out, "niches.tsv.gz"), sep="\t", index=False)
    comp = pd.DataFrame(F, columns=types).groupby(lab).mean()
    comp.insert(0, "n_cells", np.bincount(lab, minlength=K))
    comp.index.name = "niche"
    comp.to_csv(os.path.join(args.out, "niche_composition.tsv"), sep="\t", float_format="%.4f")
    pd.crosstab(niche["niche"], niche["section"]).to_csv(os.path.join(args.out, "niche_by_section.tsv"), sep="\t")

    # gene programmes and spatial coherence, section by section
    gsum, gcnt, coh = None, np.zeros(K), []
    pos = 0
    for s in secs:
        A = ad.read_h5ad(os.path.join(args.standard, s, "expression.h5ad"))
        A = A[~A.obs["cell_type"].isin(SKIP)]
        n = A.n_obs
        l = lab[pos:pos + n]; pos += n
        g = A.var["feature_class"].to_numpy() == "gene"
        Xg = A.X[:, g].astype(np.float64)
        tot = np.asarray(Xg.sum(axis=1)).ravel()
        Xn = Xg.multiply(1e4 / np.maximum(tot, 1)[:, None]).tocsr()
        Xn.data = np.log1p(Xn.data)
        if gsum is None:
            gsum = np.zeros((K, int(g.sum()))); gnames = list(A.var_names[g])
        for c in range(K):
            m = l == c
            if m.any():
                gsum[c] += np.asarray(Xn[m].sum(axis=0)).ravel(); gcnt[c] += m.sum()
        xy = A.obs[["x_um", "y_um"]].to_numpy(float)
        _, idx = cKDTree(xy).query(xy, k=min(args.k + 1, n))
        same = (l[idx[:, 1:]] == l[:, None]).mean(axis=1)
        for c in range(K):
            m = l == c
            if m.any():
                coh.append(dict(section=s, niche=c, n_cells=int(m.sum()), mean_same_niche_neighbours=float(same[m].mean())))
    mean = gsum / np.maximum(gcnt[:, None], 1)
    allmean = gsum.sum(axis=0) / gcnt.sum()
    rows = []
    for c in range(K):
        other = (gsum.sum(axis=0) - gsum[c]) / max(gcnt.sum() - gcnt[c], 1)
        d = mean[c] - other
        for i in np.argsort(-d)[:20]:
            rows.append(dict(niche=c, gene=gnames[i], mean_lognorm=float(mean[c, i]), mean_lognorm_rest=float(other[i]),
                             difference=float(d[i])))
    pd.DataFrame(rows).to_csv(os.path.join(args.out, "niche_genes.tsv"), sep="\t", index=False, float_format="%.4f")
    C = pd.DataFrame(coh)
    C.to_csv(os.path.join(args.out, "coherence.tsv"), sep="\t", index=False, float_format="%.4f")
    print("\n== niches (mean neighbourhood fraction per cell type; top genes)")
    top = pd.DataFrame(rows).groupby("niche")["gene"].apply(lambda x: ", ".join(list(x)[:8]))
    w = C.groupby("niche").apply(lambda d: np.average(d["mean_same_niche_neighbours"], weights=d["n_cells"]))
    with pd.option_context("display.width", 250, "display.max_columns", 30):
        print(comp.round(2).to_string())
    for c in range(K):
        print(f"   niche {c}: coherence {w.get(c, np.nan):.2f}; genes {top.get(c, '')}")
    cfg.update(K=K)
    json.dump(cfg, open(os.path.join(args.out, "config.json"), "w"), indent=1)
    print(f"done in {time.time() - t0:.0f} s -> {args.out}")


if __name__ == "__main__":
    main()
