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


def neighbourhoods(xy, codes, n_types, mode, k, radius, include_center, weights=None):
    """cells x cell types counts of each cell's neighbourhood (sparse adjacency @ one-hot); with weights (cells x types,
    rows summing to 1, e.g. spot marker-score proportions or deconvolution fractions) the soft composition is summed."""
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
    onehot = (sparse.csr_matrix(weights.astype(np.float32)) if weights is not None else
              sparse.csr_matrix((np.ones(n, dtype=np.float32), (np.arange(n), codes)), shape=(n, n_types)))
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
    ap.add_argument("--soft-prefix", default=None,
                    help="obs columns <prefix><type> give each unit's own composition (rows sum to 1; e.g. comp_ for Visium "
                         "marker-score proportions) instead of the one-hot cell_type; units with cell_type exclude take no part")
    ap.add_argument("--fit", choices=("all", "balanced"), default="all",
                    help="k-means fitted on all cells (Dai) or on an equal number of cells per patient (then all cells assigned)")
    ap.add_argument("--per-patient", type=int, default=20000, help="cells per patient for --fit balanced and the LOPO check")
    ap.add_argument("--lopo", action="store_true", help="leave-one-patient-out transfer ARI per K (patient generalisation)")
    ap.add_argument("--group-by", choices=("patient", "section"), default="patient",
                    help="unit of the balanced fit and the leave-one-out check. section = leave-one-SECTION-out, for single-"
                         "patient specimens: between-section (repeated-measure) stability, NOT cross-patient generalisation; "
                         "lopo_by_patient.tsv then holds sections (k_scan lopo_unit says which)")
    ap.add_argument("--lopo-reps", type=int, default=1,
                    help="repeat the LOPO check with this many independent subsamples (seeded per repeat, independent of K; "
                         "before E2 the subsample depended on the K loop, so the same K gave different LOPO minima)")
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
        softc = [c for c in o.columns if args.soft_prefix and c.startswith(args.soft_prefix)]
        obs_all[s] = o[["unit_id", "section", "patient", "x_um", "y_um", "cell_type", "cluster"] + softc].copy()
        if args.label_map:
            # map by joint cluster (column `cluster`) or by fine label (column `cell_type`); unmapped -> exclude
            lm = pd.read_csv(args.label_map, sep="\t", comment="#", dtype=str)
            key = "cluster" if "cluster" in lm else "cell_type"
            mp = dict(zip(lm[key], lm["coarse"]))
            obs_all[s]["cell_type_fine"] = obs_all[s]["cell_type"].astype(str)
            kv = obs_all[s][key].astype(str).str.replace(r"\.0$", "", regex=True)
            obs_all[s]["cell_type"] = kv.map(lambda t: mp.get(t, "exclude"))
    if args.soft_prefix:
        softc = [c for c in next(iter(obs_all.values())).columns if c.startswith(args.soft_prefix)]
        types = [c[len(args.soft_prefix):] for c in softc]
    else:
        types = sorted({t for o in obs_all.values() for t in o["cell_type"].unique() if t not in SKIP})
    tcode = {t: i for i, t in enumerate(types)}
    print(f"{len(secs)} sections; cell types: {', '.join(types)}")

    feats, keys, sec_of, pat_of, nb_sizes, robust, nbsz = [], [], [], [], [], [], []
    for s in secs:
        o = obs_all[s]
        o = o[~o["cell_type"].isin(SKIP)]
        xy = o[["x_um", "y_um"]].to_numpy(float)
        Wt = o[softc].to_numpy(np.float32) if args.soft_prefix else None
        codes = (np.zeros(len(o), np.int64) if args.soft_prefix else
                 np.array([tcode[t] for t in o["cell_type"].astype(str)], dtype=np.int64))
        M = neighbourhoods(xy, codes, len(types), args.neighbors, args.k, args.radius, not args.exclude_center, Wt)
        size = M.sum(axis=1)
        nbsz.append(np.asarray(size).ravel())  # cells within the radius incl. the centre (density)
        nb_sizes.append(dict(section=s, n_cells=len(o), median_neighbourhood=float(np.median(size)),
                             p10=float(np.percentile(size, 10)), p90=float(np.percentile(size, 90))))
        if args.robust_radii and args.neighbors == "radius":
            rr = [float(x) for x in args.robust_radii.split(",")]
            mats = {r: (M if r == args.radius else
                        neighbourhoods(xy, codes, len(types), "radius", 0, r, not args.exclude_center, Wt)) for r in rr}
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
    if args.group_by == "section":
        pat_of = sec_of.copy()   # every "patient" below is a section (leave-one-section-out)
        print("group-by section: balanced fit and leave-one-out are over SECTIONS of the same specimen(s), not patients")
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
    lopo_rows = []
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
        lopo, lopo_min_reps = [], []
        if args.lopo:
            for rep_ in range(args.lopo_reps):
                rl = np.random.default_rng(1000 + rep_)   # independent of K and of the scan order
                cur = []
                for p in pats:
                    tr = np.concatenate([rl.choice(pidx[q], min(args.per_patient, len(pidx[q])), replace=False) for q in pats if q != p])
                    te = rl.choice(pidx[p], min(args.per_patient, len(pidx[p])), replace=False)
                    kl = KMeans(n_clusters=K, n_init=args.n_init, random_state=21 + rep_).fit(F[tr])
                    a_ = adjusted_rand_score(labs[0][te], kl.predict(F[te]))
                    cur.append(a_); lopo_rows.append(dict(K=K, rep=rep_, held_out_patient=p, ari=float(a_)))
                lopo += cur; lopo_min_reps.append(min(cur))
        scan.append(dict(K=K, inertia=float(np.mean(inert)), silhouette=float(sil), fmi_between_seeds=float(fmi_seed),
                         ari_between_seeds=float(ari_seed),
                         ari_between_halves=float(ari_sub), min_niche_fraction=float(np.bincount(labs[0], minlength=K).min() / len(F)),
                         niches_one_patient_ge90=int((share.max(axis=1) >= 0.9).sum()),
                         niches_ge3_patients_ge5pct=int(((share >= 0.05).sum(axis=1) >= 3).sum()),
                         per_patient_seed_ari_min=float(np.nanmin(per_pat_ari)),
                         lopo_ari_mean=float(np.mean(lopo)) if lopo else np.nan,
                         lopo_ari_min=float(np.median(lopo_min_reps)) if lopo else np.nan,
                         lopo_ari_min_lo=float(np.min(lopo_min_reps)) if lopo else np.nan,
                         lopo_ari_min_hi=float(np.max(lopo_min_reps)) if lopo else np.nan, lopo_reps=args.lopo_reps if lopo else 0,
                         lopo_unit=args.group_by))
        r_ = scan[-1]
        print(f"  K={K:3d} inertia {np.mean(inert):.4g}  silhouette {sil:.3f}  FMI seeds {fmi_seed:.3f}  "
              f"ARI seeds {ari_seed:.3f}  ARI halves {ari_sub:.3f}  one-patient niches {r_['niches_one_patient_ge90']}  "
              f"per-patient seed ARI min {r_['per_patient_seed_ari_min']:.3f}  LOPO ARI mean {r_['lopo_ari_mean']:.3f} "
              f"min {r_['lopo_ari_min']:.3f} ({time.time() - t0:.0f} s)", flush=True)
    pd.DataFrame(scan).to_csv(os.path.join(args.out, "k_scan.tsv"), sep="\t", index=False)
    if lopo_rows:
        pd.DataFrame(lopo_rows).to_csv(os.path.join(args.out, "lopo_by_patient.tsv"), sep="\t", index=False, float_format="%.4f")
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
    # per-cell features: composition fractions, neighbourhood size (density), assignment margin
    # (1 - d1/d2: 0 = equidistant from the two nearest centroids, i.e. an uncertain niche call)
    dist = km.transform(F)
    d2 = np.partition(dist, 1, axis=1)[:, :2]
    tot_c = Fc.sum(axis=1, keepdims=True)
    CF = pd.DataFrame(np.divide(Fc, tot_c, out=np.zeros_like(Fc), where=tot_c > 0), columns=[f"frac_{t}" for t in types])
    CF.insert(0, "unit_key", keys); CF.insert(1, "section", sec_of); CF.insert(2, "patient", pat_of)
    CF["niche"] = lab; CF["neighbourhood_cells"] = np.concatenate(nbsz)
    CF["second_niche"] = np.argsort(dist, axis=1)[:, 1]
    CF["assignment_margin"] = 1 - d2.min(axis=1) / np.maximum(d2.max(axis=1), 1e-12)
    CF.to_parquet(os.path.join(args.out, "cell_features.parquet"), index=False)
    cbp = CF.groupby(["niche", "patient"])[[f"frac_{t}" for t in types] + ["neighbourhood_cells", "assignment_margin"]].mean()
    cbp.insert(0, "n_cells", CF.groupby(["niche", "patient"]).size())
    cbp.reset_index().to_csv(os.path.join(args.out, "niche_composition_by_patient.tsv"), sep="\t", index=False, float_format="%.4f")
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
    pg = {}   # (niche, patient) -> [dict gene -> summed lognorm, cells]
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
        ps = obs_all[s].loc[A.obs_names, "patient"].astype(str).to_numpy()
        for c in range(K):
            m = l == c
            if m.any():
                gsum[c, cols] += np.asarray(Xn[m].sum(axis=0)).ravel(); gcnt[c, cols] += m.sum()
            for p_ in np.unique(ps):
                mp = m & (ps == p_)
                if mp.any():
                    key_ = (c, p_)
                    if key_ not in pg:
                        pg[key_] = [dict(), 0]
                    v = np.asarray(Xn[mp].sum(axis=0)).ravel()
                    for nm_, val in zip(names_s, v):
                        pg[key_][0][nm_] = pg[key_][0].get(nm_, 0.0) + float(val)
                    pg[key_][1] += int(mp.sum())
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
    # cross-patient reproducibility of niche gene programmes: for each niche and patient (>= 200 cells),
    # the niche-specific deviation (niche mean - the patient's mean over all its niche cells) is correlated
    # with the same deviation computed from all other patients pooled, on genes measured in every section
    sg = [nm for nm in gnames if gsec[nm] == len(secs)]
    pats_ = sorted({p_ for (_, p_) in pg})

    def vec(key_):
        return np.array([pg[key_][0].get(g, 0.0) for g in sg])
    tot_p = {}
    for p_ in pats_:
        ks = [(c, p_) for c in range(K) if (c, p_) in pg]
        tot_p[p_] = (sum(vec(k_) for k_ in ks), sum(pg[k_][1] for k_ in ks))
    rep_rows = []
    for c in range(K):
        for p_ in pats_:
            if (c, p_) not in pg or pg[(c, p_)][1] < 200:
                continue
            own_ = vec((c, p_)) / pg[(c, p_)][1] - tot_p[p_][0] / tot_p[p_][1]
            oq = [q for q in pats_ if q != p_ and (c, q) in pg]
            oth_n = sum(pg[(c, q)][1] for q in oq)
            if oth_n < 200:
                continue
            oth_ = sum(vec((c, q)) for q in oq) / oth_n - \
                sum(tot_p[q][0] for q in pats_ if q != p_) / sum(tot_p[q][1] for q in pats_ if q != p_)
            rep_rows.append(dict(niche=c, patient=p_, n_cells=pg[(c, p_)][1],
                                 pearson_vs_other_patients=float(np.corrcoef(own_, oth_)[0, 1])))
    pd.DataFrame(rep_rows).to_csv(os.path.join(args.out, "niche_gene_reproducibility.tsv"), sep="\t", index=False, float_format="%.4f")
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
