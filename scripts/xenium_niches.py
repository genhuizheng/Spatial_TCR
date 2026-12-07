#!/usr/bin/env python3
"""B1: tissue-wide spatial niche atlas from cell types and positions only (no TCR information).

Baseline agreed with the lab: cell annotation -> local neighbourhood cell-type composition ->
K-means -> niche labels. Defaults follow Dai et al. 2025 Nat Genet (Linghua Wang's group); the
sources and every choice are in METHODS.md (local, not in git):
  1. For every labelled cell, its neighbourhood is taken within its own section only: all cells
     whose centroid is within --radius um (default 24 um, Dai) of its centroid (--neighbors radius,
     centre included), or its --k nearest cells (--neighbors knn: Schurch k = 10, Seurat k = 30).
     --exclude-center drops the centre cell.
  2. The neighbourhood vector is the count (default, Dai and Seurat) or the fraction (Schurch) of
     each cell type; --scale z-scores the columns before k-means (Seurat ScaleData).
  3. Radius robustness (Dai): Spearman correlation between the composition matrices at the radii
     in --robust-radii, per section.
  4. K-means jointly over all sections (one shared atlas); K is scanned over --k-range with
     several seeds; for each K: inertia, silhouette on a subsample, and stability between repeated
     runs (Fowlkes-Mallows index, CellCharter; adjusted Rand index; and between data halves).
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
from scipy import sparse
from scipy.spatial import cKDTree
from scipy.stats import spearmanr

SKIP = {"exclude", "not clustered", ""}


def neighbourhoods(xy, codes, n_types, mode, k, radius, include_center):
    """cells x cell types counts of each cell's neighbourhood (sparse adjacency @ one-hot)."""
    tree = cKDTree(xy)
    n = len(xy)
    if mode == "knn":
        kk = min(k + (0 if include_center else 1), n)
        _, idx = tree.query(xy, k=kk)
        idx = np.atleast_2d(idx)
        if not include_center:
            idx = idx[:, 1:]
        rows = np.repeat(np.arange(n), idx.shape[1]); cols = idx.ravel()
    else:
        hits = tree.query_ball_point(xy, r=radius, return_sorted=False)
        lens = np.fromiter((len(h) for h in hits), dtype=np.int64, count=n)
        rows = np.repeat(np.arange(n), lens)
        cols = np.fromiter((j for h in hits for j in h), dtype=np.int64, count=int(lens.sum()))
        if not include_center:
            keep = rows != cols
            rows, cols = rows[keep], cols[keep]
    A = sparse.csr_matrix((np.ones(len(rows), dtype=np.float32), (rows, cols)), shape=(n, n))
    onehot = sparse.csr_matrix((np.ones(n, dtype=np.float32), (np.arange(n), codes)), shape=(n, n_types))
    return np.asarray((A @ onehot).todense(), dtype=np.float32)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--standard", required=True, help="outputs/standard/GSE300147/<run>")
    ap.add_argument("--out", required=True)
    ap.add_argument("--neighbors", choices=("knn", "radius"), default="radius")
    ap.add_argument("--k", type=int, default=10, help="neighbours per cell (knn; Schurch 10, Seurat 30)")
    ap.add_argument("--radius", type=float, default=24.0, help="um (radius; Dai et al. 2025: 24 um)")
    ap.add_argument("--exclude-center", action="store_true", help="drop the centre cell (default: included)")
    ap.add_argument("--composition", choices=("fraction", "count"), default="count")
    ap.add_argument("--scale", action="store_true", help="z-score each cell-type column before k-means (Seurat)")
    ap.add_argument("--robust-radii", default="12,24,48", help="radii (um) compared by Spearman correlation (Dai)")
    ap.add_argument("--k-range", default="4,6,8,10,12,14,16")
    ap.add_argument("--K", type=int, default=None, help="number of niches to keep; default: report the scan only")
    ap.add_argument("--seeds", type=int, default=5)
    ap.add_argument("--subsample", type=int, default=200000, help="cells for silhouette / subsample stability")
    ap.add_argument("--n-init", type=int, default=10)
    ap.add_argument("--samples", default=None)
    ap.add_argument("--label-map", default=None, help="TSV cell_type -> coarse (e.g. metadata/celltype_coarse_map.tsv); "
                    "cell types mapped to exclude / unmapped take no part")
    ap.add_argument("--fit", choices=("all", "balanced"), default="all",
                    help="k-means fitted on all cells (Dai) or on an equal number of cells per patient (then all cells assigned)")
    ap.add_argument("--per-patient", type=int, default=20000, help="cells per patient for --fit balanced and the LOPO check")
    ap.add_argument("--lopo", action="store_true", help="leave-one-patient-out transfer ARI per K (patient generalisation)")
    args = ap.parse_args()
    import anndata as ad
    from sklearn.cluster import KMeans
    from sklearn.metrics import adjusted_rand_score, fowlkes_mallows_score, silhouette_score
    t0 = time.time()
    os.makedirs(args.out, exist_ok=True)
    secs = sorted(d for d in os.listdir(args.standard) if os.path.exists(os.path.join(args.standard, d, "expression.h5ad")))
    if args.samples:
        secs = [s for s in secs if s in set(args.samples.split(","))]

    # cell types present anywhere (fixed order)
    obs_all = {}
    for s in secs:
        o = ad.read_h5ad(os.path.join(args.standard, s, "expression.h5ad"), backed="r").obs
        obs_all[s] = o[["unit_id", "section", "patient", "x_um", "y_um", "cell_type", "cluster"]].copy()
        if args.label_map:
            # map by joint cluster (column `cluster`) or by fine label (column `cell_type`); unmapped -> exclude
            lm = pd.read_csv(args.label_map, sep="\t", comment="#", dtype=str)
            key = "cluster" if "cluster" in lm else "cell_type"
            mp = dict(zip(lm[key], lm["coarse"]))
            obs_all[s]["cell_type_fine"] = obs_all[s]["cell_type"].astype(str)
            kv = obs_all[s][key].astype(str).str.replace(r"\.0$", "", regex=True)
            obs_all[s]["cell_type"] = kv.map(lambda t: mp.get(t, "exclude"))
    types = sorted({t for o in obs_all.values() for t in o["cell_type"].unique() if t not in SKIP})
    tcode = {t: i for i, t in enumerate(types)}
    print(f"{len(secs)} sections; cell types: {', '.join(types)}")

    feats, keys, sec_of, pat_of, nb_sizes, robust, nbsz = [], [], [], [], [], [], []
    for s in secs:
        o = obs_all[s]
        o = o[~o["cell_type"].isin(SKIP)]
        xy = o[["x_um", "y_um"]].to_numpy(float)
        codes = np.array([tcode[t] for t in o["cell_type"].astype(str)], dtype=np.int64)
        M = neighbourhoods(xy, codes, len(types), args.neighbors, args.k, args.radius, not args.exclude_center)
        size = M.sum(axis=1)
        nbsz.append(np.asarray(size).ravel())  # cells within the radius incl. the centre (density)
        nb_sizes.append(dict(section=s, n_cells=len(o), median_neighbourhood=float(np.median(size)),
                             p10=float(np.percentile(size, 10)), p90=float(np.percentile(size, 90))))
        if args.robust_radii and args.neighbors == "radius":
            rr = [float(x) for x in args.robust_radii.split(",")]
            mats = {r: (M if r == args.radius else
                        neighbourhoods(xy, codes, len(types), "radius", 0, r, not args.exclude_center)) for r in rr}
            sub_ = np.random.default_rng(1).choice(len(o), min(20000, len(o)), replace=False)
            for i_, a in enumerate(rr):
                for b in rr[i_ + 1:]:
                    rho = spearmanr(mats[a][sub_].ravel(), mats[b][sub_].ravel()).correlation
                    robust.append(dict(section=s, radius_a=a, radius_b=b, spearman=float(rho)))
        if args.composition == "fraction":
            tot = M.sum(axis=1, keepdims=True)
            M = np.divide(M, tot, out=np.zeros_like(M), where=tot > 0)
        feats.append(M); keys += list(o.index); sec_of += [s] * len(o); pat_of += list(o["patient"].astype(str))
        print(f"  {s}: {len(o)} labelled cells")
    F = np.vstack(feats)
    sec_of = np.array(sec_of); pat_of = np.array(pat_of)
    pd.DataFrame(nb_sizes).to_csv(os.path.join(args.out, "neighbourhood_sizes.tsv"), sep="\t", index=False)
    if robust:
        R_ = pd.DataFrame(robust)
        R_.to_csv(os.path.join(args.out, "radius_robustness.tsv"), sep="\t", index=False)
        print("radius robustness (Spearman, mean over sections): " +
              ", ".join(f"{a:g}-{b:g} um {v:.3f}" for (a, b), v in R_.groupby(["radius_a", "radius_b"])["spearman"].mean().items()))
    print(f"neighbourhood size (cells): median {np.median([d['median_neighbourhood'] for d in nb_sizes]):.0f} over sections")
    Fc = F.copy()
    if args.scale:
        F = (F - F.mean(axis=0)) / np.maximum(F.std(axis=0), 1e-9)
        F = np.minimum(F, 10)
    print(f"neighbourhood matrix {F.shape} ({time.time() - t0:.0f} s)")

    rng = np.random.default_rng(0)
    sub = rng.choice(len(F), min(args.subsample, len(F)), replace=False)
    pats = sorted(set(pat_of), key=lambda x: int(x) if x.isdigit() else x)
    pidx = {p: np.where(pat_of == p)[0] for p in pats}
    bal = np.concatenate([rng.choice(pidx[p], min(args.per_patient, len(pidx[p])), replace=False) for p in pats])
    print(f"patients {len(pats)}; cells per patient " + ", ".join(f"{p}:{len(pidx[p])}" for p in pats) +
          ("; fit on all cells" if args.fit == "all" else f"; fit on {len(bal)} cells (<= {args.per_patient} per patient)"))
    scan = []
    fits = {}
    for K in [int(x) for x in args.k_range.split(",")]:
        labs, inert = [], []
        for seed in range(args.seeds):
            km = KMeans(n_clusters=K, n_init=args.n_init, random_state=seed).fit(F if args.fit == "all" else F[bal])
            labs.append(km.labels_ if args.fit == "all" else km.predict(F)); inert.append(km.inertia_)
            if seed == 0:
                fits[K] = km
        ari_seed = np.mean([adjusted_rand_score(labs[0], l) for l in labs[1:]]) if len(labs) > 1 else np.nan
        fmi_seed = np.mean([fowlkes_mallows_score(labs[0][sub], l[sub]) for l in labs[1:]]) if len(labs) > 1 else np.nan
        # subsample stability: fit on two disjoint halves of the subsample, compare on the subsample
        h = rng.permutation(sub)
        a, b = h[: len(h) // 2], h[len(h) // 2:]
        ka = KMeans(n_clusters=K, n_init=args.n_init, random_state=11).fit(F[a])
        kb = KMeans(n_clusters=K, n_init=args.n_init, random_state=12).fit(F[b])
        ari_sub = adjusted_rand_score(ka.predict(F[sub]), kb.predict(F[sub]))
        sil = silhouette_score(F[sub[:50000]], labs[0][sub[:50000]])
        # patient diagnostics: patient-specific niches, per-patient seed stability, leave-one-patient-out
        share = pd.crosstab(labs[0], pat_of, normalize="index")
        per_pat_ari = [adjusted_rand_score(labs[0][pidx[p]], labs[1][pidx[p]]) for p in pats] if len(labs) > 1 else [np.nan]
        lopo = []
        if args.lopo:
            for p in pats:
                tr = np.concatenate([rng.choice(pidx[q], min(args.per_patient, len(pidx[q])), replace=False) for q in pats if q != p])
                te = rng.choice(pidx[p], min(args.per_patient, len(pidx[p])), replace=False)
                kl = KMeans(n_clusters=K, n_init=args.n_init, random_state=21).fit(F[tr])
                lopo.append(adjusted_rand_score(labs[0][te], kl.predict(F[te])))
        scan.append(dict(K=K, inertia=float(np.mean(inert)), silhouette=float(sil), fmi_between_seeds=float(fmi_seed),
                         ari_between_seeds=float(ari_seed),
                         ari_between_halves=float(ari_sub), min_niche_fraction=float(np.bincount(labs[0], minlength=K).min() / len(F)),
                         niches_one_patient_ge90=int((share.max(axis=1) >= 0.9).sum()),
                         niches_ge3_patients_ge5pct=int(((share >= 0.05).sum(axis=1) >= 3).sum()),
                         per_patient_seed_ari_min=float(np.nanmin(per_pat_ari)),
                         lopo_ari_mean=float(np.mean(lopo)) if lopo else np.nan, lopo_ari_min=float(np.min(lopo)) if lopo else np.nan))
        r_ = scan[-1]
        print(f"  K={K:3d} inertia {np.mean(inert):.4g}  silhouette {sil:.3f}  FMI seeds {fmi_seed:.3f}  "
              f"ARI seeds {ari_seed:.3f}  ARI halves {ari_sub:.3f}  one-patient niches {r_['niches_one_patient_ge90']}  "
              f"per-patient seed ARI min {r_['per_patient_seed_ari_min']:.3f}  LOPO ARI mean {r_['lopo_ari_mean']:.3f} "
              f"min {r_['lopo_ari_min']:.3f} ({time.time() - t0:.0f} s)", flush=True)
    pd.DataFrame(scan).to_csv(os.path.join(args.out, "k_scan.tsv"), sep="\t", index=False)
    cfg = dict(vars(args), cell_types=types, n_cells=int(len(F)), sections=secs, scan=scan,
               created=time.strftime("%Y-%m-%dT%H:%M:%S"))
    if args.K is None:
        json.dump(cfg, open(os.path.join(args.out, "config.json"), "w"), indent=1)
        print("scan only (no --K); choose K from k_scan.tsv")
        return

    K = args.K
    km = fits.get(K) or KMeans(n_clusters=K, n_init=args.n_init, random_state=0).fit(F if args.fit == "all" else F[bal])
    lab = km.predict(F) if args.fit == "balanced" else km.labels_
    niche = pd.DataFrame({"unit_key": keys, "section": sec_of, "niche": lab})
    niche.to_csv(os.path.join(args.out, "niches.tsv.gz"), sep="\t", index=False)
    tot_ = Fc.sum(axis=1, keepdims=True)
    comp = pd.DataFrame(np.divide(Fc, tot_, out=np.zeros_like(Fc), where=tot_ > 0), columns=types).groupby(lab).mean()
    comp.insert(0, "n_cells", np.bincount(lab, minlength=K))
    comp.index.name = "niche"
    comp.to_csv(os.path.join(args.out, "niche_composition.tsv"), sep="\t", float_format="%.4f")
    pd.crosstab(niche["niche"], niche["section"]).to_csv(os.path.join(args.out, "niche_by_section.tsv"), sep="\t")
    pb = pd.crosstab(lab, pat_of)
    pb.index.name = "niche"
    pb.to_csv(os.path.join(args.out, "niche_by_patient.tsv"), sep="\t")
    dens = pd.DataFrame({"niche": lab, "nb": np.concatenate(nbsz)}).groupby("niche")["nb"].describe()[["mean", "25%", "50%", "75%"]]
    dens.columns = ["neighbourhood_cells_mean", "p25", "median", "p75"]
    dens.to_csv(os.path.join(args.out, "niche_density.tsv"), sep="\t", float_format="%.2f")

    # gene programmes and spatial coherence, section by section
    gsum, gcnt, coh, gnames, gidx, gsec = np.zeros((K, 0)), np.zeros((K, 0)), [], [], {}, {}
    pos = 0
    for s in secs:
        A = ad.read_h5ad(os.path.join(args.standard, s, "expression.h5ad"))
        A = A[A.obs_names.isin(set(obs_all[s].index[~obs_all[s]["cell_type"].isin(SKIP)]))]
        n = A.n_obs
        l = lab[pos:pos + n]; pos += n
        g = A.var["feature_class"].to_numpy() == "gene"
        Xg = A.X[:, g].astype(np.float64)
        tot = np.asarray(Xg.sum(axis=1)).ravel()
        Xn = Xg.multiply(1e4 / np.maximum(tot, 1)[:, None]).tocsr()
        Xn.data = np.log1p(Xn.data)
        # gene panels differ between runs (e.g. 399 vs 407 genes): accumulate on the union of gene
        # names, and count a cell towards a gene's mean only where that gene was measured
        names_s = list(A.var_names[g])
        for nm in names_s:
            if nm not in gidx:
                gidx[nm] = len(gnames); gnames.append(nm)
        cols = np.array([gidx[nm] for nm in names_s])
        for nm in names_s:
            gsec[nm] = gsec.get(nm, 0) + 1
        if gsum.shape[1] < len(gnames):
            pad = len(gnames) - gsum.shape[1]
            gsum = np.hstack([gsum, np.zeros((K, pad))]); gcnt = np.hstack([gcnt, np.zeros((K, pad))])
        for c in range(K):
            m = l == c
            if m.any():
                gsum[c, cols] += np.asarray(Xn[m].sum(axis=0)).ravel(); gcnt[c, cols] += m.sum()
        xy = A.obs[["x_um", "y_um"]].to_numpy(float)
        _, idx = cKDTree(xy).query(xy, k=min(11, n))
        same = (l[idx[:, 1:]] == l[:, None]).mean(axis=1)
        for c in range(K):
            m = l == c
            if m.any():
                coh.append(dict(section=s, niche=c, n_cells=int(m.sum()), mean_same_niche_neighbours=float(same[m].mean())))
    mean = gsum / np.maximum(gcnt, 1)
    # rank only genes measured in every section: a gene on one panel only would mark whichever niches
    # that panel's sections dominate (panel effect, not biology)
    shared = np.array([gsec[nm] == len(secs) for nm in gnames])
    print(f"genes: {len(gnames)} in the union of panels, {int(shared.sum())} measured in all {len(secs)} sections (ranked)")
    rows = []
    for c in range(K):
        other = (gsum.sum(axis=0) - gsum[c]) / np.maximum(gcnt.sum(axis=0) - gcnt[c], 1)
        d = np.where(shared, mean[c] - other, -np.inf)
        for i in np.argsort(-d)[:20]:
            rows.append(dict(niche=c, gene=gnames[i], mean_lognorm=float(mean[c, i]), mean_lognorm_rest=float(other[i]),
                             difference=float(d[i])))
    pd.DataFrame(rows).to_csv(os.path.join(args.out, "niche_genes.tsv"), sep="\t", index=False, float_format="%.4f")
    C = pd.DataFrame(coh)
    C.to_csv(os.path.join(args.out, "coherence.tsv"), sep="\t", index=False, float_format="%.4f")
    cnt = pd.DataFrame(Fc, columns=types).groupby(lab).mean()
    cnt.index.name = "niche"
    cnt.to_csv(os.path.join(args.out, "niche_counts.tsv"), sep="\t", float_format="%.3f")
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
