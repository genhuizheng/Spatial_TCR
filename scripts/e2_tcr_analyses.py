#!/usr/bin/env python3
"""E2: TRB detection bias, B2 by statistical unit with spatial / clone-aware nulls, TCR environment table.

Read-only on its inputs; writes --out only. TCR information is used here and in xenium_b2.py only;
the niche atlas (B1) never sees it.

Inputs
  --standard   standardized sections (expression.h5ad, manifest.json, tcr_observations.parquet)
  --b2run      an E1 B2 run folder: b2/b2_cells.parquet, b2/b2_observations.parquet, boundaries/<section>/
  --alt-boundaries  optional boundaries folder from the same niches with another compartment map
               (niche 2 counted epithelial); its tni_compartment becomes tni_tumour_alt
  --annot      cell_annotation_confidence.parquet from e2_annotation_audit.py (coarse labels, confidence)
  --cell-features   optional cell_features.parquet from xenium_niches.py (assignment margin, fractions)
  --legacy-niches   optional niches.tsv.gz of the legacy run (kept as a column, not analysed)

Per-cell covariates (all cells of sections in b2_cells)
  gene_counts, cell_area_um2, nucleus_present, nucleus_to_cell_area, counts_per_um2, control_counts
  TRBC (TRBC1+TRBC2), TRAC, CD3 (CD3D+CD3E): constant-region / lineage transcripts of the panel
  epi_spill (EPCAM+KRT7 counts in the cell): epithelial transcripts assigned to the cell
  own_valid_TRB / own_valid_TRA: counts of the patient's own valid CDR3 probes
  offpatient_TRA / offpatient_TRB: counts of other patients' CDR3 probes (should be ~0 in T cells)
  n_cells_r, n_T_r: segmented cells / T cells within --radius um (centre excluded)
  epi_frac_r: epithelial share of the labelled cells within --radius (annotation coarse labels)
  distance_to_tissue_edge_um, tile (--tile um grid id within the section)
  Not available: a per-cell segmentation method (the GEO cells table is the v1 layout without it).
  transcripts.parquet (per-transcript qv, overlaps_nucleus) exists in data/raw but is not used here.

A. Detection (detect_*.tsv). Unit: T-cluster cells of sections eligible for the TRB tier, outcome =
   TRB-tier TCR-bearing cell. Binomial GLM with section fixed effects; odds ratios per SD with
   cluster-robust SEs by 250 um tile (spatial dependence) and by section; sections with no detected
   cell are dropped from the GLM (separation) and listed. Models: intrinsic (cell-level transcript /
   segmentation covariates) and full (+ local density, neighbourhood, edge, location). Leave-p9-out
   refit. Deciles: detection rate by within-section decile of each covariate. Probe identity:
   per probe, cells with >= 1 count among T / non-T cells. Off-patient probes: the same GLM with
   off-patient TRA (or TRB) >= 1 as outcome in T cells; exploratory, no mechanism is assumed.
   Missed cells: own valid probe counts in cells outside the T cluster.
   The intrinsic model's predicted probability gives a detection-propensity quintile per section.

B. B2 by statistical unit (units_tests.tsv, units_bootstrap.tsv). TRB tier, patients with
   >= --min-tcr-cells TCR cells. Each TCR cell is given one TRB clonotype (most counts).
   delta_p  = mean feature of patient p's TCR cells - mean over all p's T cells (within patient)
   cell-weighted       sum_p n_p delta_p / sum_p n_p (each TCR cell counts once)
   clonotype-weighted  mean over clonotypes of (clonotype mean - its patient's T mean)
   patient-weighted    mean of delta_p over patients (each patient counts once)
   CIs: two-stage bootstrap (patients, then clonotypes within patients), --boot draws. With ~6
   patients the patient-level CI is coarse; that is reported, not hidden.
   Nulls (--perms each), TCR labels re-drawn among T cells, keeping clonotype membership counts:
     section       within section
     depth5        within section x total-count quintile
     propensity5   within section x detection-propensity quintile (model A, intrinsic)
     tile250       within section x 250 um tile (keeps large-scale spatial structure)
     clone_block   each clonotype's cells are moved as a block: a random T-cell anchor and its m
                   nearest T cells (keeps the spatial clumping of clonotypes)
   Two-sided permutation p around the null mean; BH within (family, unit, null, subset).
   Families: primary (tmo_inside, tni_tumour, nni_boundary); niche (K niche memberships);
   sensitivity (edge-excluded tmo, alternative compartment map, epithelial-fraction thresholds,
   continuous epithelial fraction, signed tni distance). Subsets: all patients; without p9.
   Every result is exploratory; the table carries flags, not claims.
   Within-clonotype variability (clonotype_dispersion.tsv): clonotypes with >= 10 cells in one
   section; median pairwise distance, SD of epi_frac_r, niche entropy vs size-matched random T sets.

C. TCR environment table (tcr_environment.parquet/.tsv + tcr_environment_dictionary.tsv): one row
   per TCR observation of b2_observations (all tiers flagged) with identity, coordinates, niche,
   boundary relations, neighbourhood, detection covariates and uncertainty columns.
"""
import argparse
import json
import os
import time

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.spatial import cKDTree
from scipy.spatial.distance import pdist

INTRINSIC = ["log_gene_counts", "log_cell_area", "nucleus_present", "log_TRBC", "log_TRAC", "log_CD3"]
CONTEXT = ["log_n_T_r", "log_n_cells_r", "epi_frac_r", "log_epi_spill", "log_dist_edge", "tmo_inside", "log_offpatient_any"]
NULLS = ("section", "depth5", "propensity5", "tile250", "clone_block")


def bh(p):
    p = np.asarray(p, float)
    q = np.full_like(p, np.nan)
    m = ~np.isnan(p)
    if m.sum() == 0:
        return q
    pv = p[m]; o = np.argsort(pv); r = pv[o] * len(pv) / np.arange(1, len(pv) + 1)
    r = np.minimum.accumulate(r[::-1])[::-1]; out = np.empty_like(r); out[o] = np.minimum(r, 1)
    q[m] = out
    return q


def nb_adj(xy, r):
    tree = cKDTree(xy)
    hits = tree.query_ball_point(xy, r=r, return_sorted=False)
    lens = np.fromiter((len(h) for h in hits), dtype=np.int64, count=len(hits))
    rr = np.repeat(np.arange(len(hits)), lens)
    cc = np.fromiter((j for h in hits for j in h), dtype=np.int64, count=int(lens.sum()))
    k = rr != cc
    return sparse.csr_matrix((np.ones(int(k.sum()), np.float32), (rr[k], cc[k])), shape=(len(xy), len(xy)))


def load_cells(a, C, annot):
    import anndata as ad
    rows = []
    for s, cs in C.groupby("section", sort=True):
        man = json.load(open(os.path.join(a.standard, s, "manifest.json")))
        own = str(man["tcr"].get("own_probe_group", ""))
        valid = set(man["tcr"].get("valid_probes") or [])
        A = ad.read_h5ad(os.path.join(a.standard, s, "expression.h5ad"))
        o = A.obs
        X = A.X.tocsc() if sparse.issparse(A.X) else sparse.csc_matrix(A.X)
        vn = np.array(A.var_names); fc = A.var["feature_class"].to_numpy()
        col = {g: i for i, g in enumerate(vn)}

        def cnt(idx):
            idx = list(idx)
            return np.asarray(X[:, idx].sum(axis=1)).ravel() if idx else np.zeros(A.n_obs)
        g = lambda genes: cnt([col[x] for x in genes if x in col])  # noqa: E731
        tp = np.where(fc == "tcr_probe")[0]
        pname = vn[tp]
        owner = np.array([p.split("_", 1)[0] == own for p in pname])
        chain = np.array([p.rsplit("_", 1)[-1] for p in pname])
        isvalid = np.array([p in valid for p in pname])
        D = pd.DataFrame(index=o.index)
        D["section"] = s
        D["gene_counts"] = o["gene_counts"].to_numpy(float)
        D["total_counts"] = o["total_counts"].to_numpy(float)
        D["cell_area_um2"] = o["cell_area_um2"].to_numpy(float)
        nuc = o["nucleus_area_um2"].to_numpy(float)
        D["nucleus_present"] = (np.nan_to_num(nuc) > 0).astype(float)
        D["nucleus_to_cell_area"] = np.where(D["nucleus_present"] > 0, np.nan_to_num(nuc) / np.maximum(D["cell_area_um2"], 1e-6), 0.0)
        D["counts_per_um2"] = D["gene_counts"] / np.maximum(D["cell_area_um2"], 1e-6)
        D["control_counts"] = cnt(np.where(fc == "control")[0])
        D["TRBC"] = g(["TRBC1", "TRBC2"]); D["TRAC"] = g(["TRAC"]); D["CD3"] = g(["CD3D", "CD3E"])
        D["CD2_CD247"] = g(["CD2", "CD247"])
        D["epi_spill"] = g(["EPCAM", "KRT7"])
        D["own_valid_TRB"] = cnt(tp[owner & isvalid & (chain == "TRB")])
        D["own_valid_TRA"] = cnt(tp[owner & isvalid & (chain == "TRA")])
        D["own_invalid"] = cnt(tp[owner & ~isvalid])
        D["offpatient_TRA"] = cnt(tp[~owner & (chain == "TRA")])
        D["offpatient_TRB"] = cnt(tp[~owner & (chain == "TRB")])
        xy = o[["x_um", "y_um"]].to_numpy(float)
        D["x_um"] = xy[:, 0]; D["y_um"] = xy[:, 1]
        Adj = nb_adj(xy, a.radius)
        isT = o.index.isin(cs.index[cs["cell_type"] == "T"])
        an = annot.reindex(o.index)
        lab = (an["group"] == "labelled").to_numpy()
        epi = (an["coarse"] == "Epithelial").to_numpy()
        D["n_cells_r"] = np.asarray(Adj.sum(axis=1)).ravel()
        D["n_T_r"] = Adj @ isT.astype(np.float32)
        nl = Adj @ lab.astype(np.float32)
        D["epi_frac_r"] = np.divide(Adj @ (lab & epi).astype(np.float32), nl, out=np.full(len(nl), np.nan, np.float32), where=nl > 0)
        D["tile"] = s + ":" + (xy[:, 0] // a.tile).astype(int).astype(str) + "_" + (xy[:, 1] // a.tile).astype(int).astype(str)
        # probe identity: cells with >= 1 count among T / non-T cells of this section
        Xp = (X[:, tp] > 0).tocsc()
        nT, nN = int(isT.sum()), int((~isT).sum())
        cT = np.asarray(Xp[isT].sum(axis=0)).ravel(); cN = np.asarray(Xp[~isT].sum(axis=0)).ravel()
        a.probe_rows += [dict(section=s, patient=str(o["patient"].iloc[0]), probe=p, chain=ch, owner="own" if ow else "other_patient",
                              valid=bool(v), T_cells=nT, nonT_cells=nN, T_ge1=int(t_), nonT_ge1=int(n_),
                              rate_T_per_1000=1000 * t_ / max(nT, 1), rate_nonT_per_1000=1000 * n_ / max(nN, 1))
                         for p, ch, ow, v, t_, n_ in zip(pname, chain, owner, isvalid, cT, cN)]
        rows.append(D.loc[D.index.isin(cs.index)])
        print(f"{s}: {A.n_obs} cells, {nT} T, own valid TRB>0 in T {(D['own_valid_TRB'][isT] > 0).sum()}", flush=True)
    return pd.concat(rows)


def glm_or(df, ycol, terms, groups_cols, label, rows):
    import statsmodels.api as sm
    import statsmodels.formula.api as smf
    d = df.dropna(subset=terms + [ycol]).copy()
    ev = d.groupby("section")[ycol].sum()
    keep = ev[ev > 0].index
    dropped = sorted(set(d["section"]) - set(keep))
    d = d[d["section"].isin(keep)]
    if d[ycol].sum() < 10:
        rows.append(dict(model=label, term="(insufficient events)", n=len(d), events=int(d[ycol].sum())))
        return None
    for t in terms:
        sd = d[t].std()
        d[t] = (d[t] - d[t].mean()) / sd if sd > 0 else 0.0
    f = f"{ycol} ~ " + " + ".join(terms) + (" + C(section)" if d["section"].nunique() > 1 else "")
    fit0 = None
    for gc in groups_cols:
        gcode = pd.factorize(d[gc])[0]
        try:
            fit = smf.glm(f, data=d, family=sm.families.Binomial()).fit(cov_type="cluster", cov_kwds={"groups": gcode})
        except Exception as e:  # noqa: BLE001
            rows.append(dict(model=label, term=f"(fit failed: {type(e).__name__})", cluster=gc, n=len(d), events=int(d[ycol].sum())))
            continue
        fit0 = fit if fit0 is None else fit0
        ci = fit.conf_int()
        for t in terms:
            rows.append(dict(model=label, term=t, cluster=gc, n_clusters=int(gcode.max() + 1), n=len(d), events=int(d[ycol].sum()),
                             sections=d["section"].nunique(), sections_dropped_no_events=",".join(dropped),
                             or_per_sd=float(np.exp(fit.params[t])), ci_lo=float(np.exp(ci.loc[t, 0])),
                             ci_hi=float(np.exp(ci.loc[t, 1])), p=float(fit.pvalues[t])))
    return fit0


def detection(a, D, out):
    rows = []
    T = D[D["is_T"] & D["eligible_TRB"]].copy()
    T["y"] = T["tcr_TRB"].astype(int)
    glm_or(T, "y", INTRINSIC, ["tile", "section"], "TRB_intrinsic", rows)
    glm_or(T, "y", INTRINSIC + CONTEXT, ["tile", "section"], "TRB_full", rows)
    glm_or(T[T["patient"] != "9"], "y", INTRINSIC + CONTEXT, ["tile"], "TRB_full_without_p9", rows)
    # propensity from the intrinsic model (fit on all eligible T cells, section FE)
    import statsmodels.api as sm
    import statsmodels.formula.api as smf
    d = T.dropna(subset=INTRINSIC).copy()
    ev = d.groupby("section")["y"].sum(); d = d[d["section"].isin(ev[ev > 0].index)]
    Z = d[INTRINSIC].copy()
    for t in INTRINSIC:
        Z[t] = (Z[t] - Z[t].mean()) / (Z[t].std() or 1)
    Z["y"] = d["y"].to_numpy(); Z["section"] = d["section"].to_numpy()
    fit = smf.glm("y ~ " + " + ".join(INTRINSIC) + " + C(section)", data=Z, family=sm.families.Binomial()).fit()
    D["propensity"] = np.nan
    D.loc[d.index, "propensity"] = fit.predict(Z).to_numpy()
    T["propensity"] = D["propensity"].reindex(T.index)
    # off-patient probes in T cells (exploratory)
    TT = D[D["is_T"]].copy()
    for ch in ("TRA", "TRB"):
        TT["y"] = (TT[f"offpatient_{ch}"] >= 1).astype(int)
        glm_or(TT, "y", ["log_gene_counts", "log_cell_area", "log_TRBC", "log_TRAC", "log_CD3", "log_n_T_r", "epi_frac_r", "log_epi_spill"],
               ["tile"], f"offpatient_{ch}_in_T_cells", rows)
    pd.DataFrame(rows).to_csv(os.path.join(out, "detect_glm.tsv"), sep="\t", index=False, float_format="%.4g")
    # deciles (within-section ranks, pooled)
    dec = []
    for v in ["gene_counts", "cell_area_um2", "nucleus_to_cell_area", "counts_per_um2", "TRBC", "TRAC", "CD3", "n_T_r", "n_cells_r",
              "epi_frac_r", "epi_spill", "distance_to_tissue_edge_um", "propensity"]:
        x = T[[v, "section", "y", "patient"]].dropna()
        if x.empty:
            continue
        x["dec"] = x.groupby("section")[v].transform(lambda z: np.floor(10 * z.rank(method="first") / (len(z) + 1)).astype(int))
        for (dcl), g in x.groupby("dec"):
            dec.append(dict(covariate=v, decile=int(dcl) + 1, cells=len(g), detected=int(g["y"].sum()), rate=float(g["y"].mean()),
                            median_value=float(g[v].median())))
    pd.DataFrame(dec).to_csv(os.path.join(out, "detect_by_decile.tsv"), sep="\t", index=False, float_format="%.4g")
    # per section summary
    T.groupby(["patient", "section"]).agg(T_cells=("y", "size"), detected=("y", "sum"), rate=("y", "mean"),
                                          median_gene_counts=("gene_counts", "median"), median_TRBC=("TRBC", "median"),
                                          median_n_T_r=("n_T_r", "median")).reset_index() \
        .to_csv(os.path.join(out, "detect_by_section.tsv"), sep="\t", index=False, float_format="%.4g")
    # probes
    P = pd.DataFrame(a.probe_rows)
    P["T_vs_nonT_rate_ratio"] = P["rate_T_per_1000"] / P["rate_nonT_per_1000"].replace(0, np.nan)
    P.to_csv(os.path.join(out, "probe_detection.tsv"), sep="\t", index=False, float_format="%.4g")
    P.groupby(["owner", "valid", "chain"]).agg(probes=("probe", "nunique"), T_ge1=("T_ge1", "sum"), T_cells=("T_cells", "sum"),
                                               nonT_ge1=("nonT_ge1", "sum"), nonT_cells=("nonT_cells", "sum")) \
        .assign(rate_T_per_1000=lambda x: 1000 * x["T_ge1"] / x["T_cells"], rate_nonT_per_1000=lambda x: 1000 * x["nonT_ge1"] / x["nonT_cells"]) \
        .reset_index().to_csv(os.path.join(out, "probe_detection_summary.tsv"), sep="\t", index=False, float_format="%.4g")
    # own valid probe counts outside the T cluster; T-like cells outside the T cluster
    D["own_valid_any"] = (D["own_valid_TRB"] + D["own_valid_TRA"]) >= 1
    D["T_like"] = ((D["CD3"] + D["CD2_CD247"]) >= 2) & ((D["TRAC"] + D["TRBC"]) >= 1)
    D.groupby(["patient", "section", "is_T"]).agg(cells=("own_valid_any", "size"), own_valid_probe_ge1=("own_valid_any", "sum"),
                                                  own_valid_TRB_ge1=("own_valid_TRB", lambda x: int((x >= 1).sum())),
                                                  T_like=("T_like", "sum"),
                                                  T_like_with_own_valid=("T_like", lambda x: int((x & D.loc[x.index, "own_valid_any"]).sum()))) \
        .reset_index().to_csv(os.path.join(out, "missed_tcr_cells.tsv"), sep="\t", index=False)
    return D


def feature_matrix(D, names_k, thr):
    F = {}
    F["tmo_inside"] = (D["tmo_region"] == "Inside").astype(float)
    F["tni_tumour"] = (D["tni_compartment"] == "tumour").astype(float)
    F["nni_boundary"] = D["nni_boundary"].astype(float)
    F["tmo_inside_edge_gt50um"] = np.where(D["distance_to_tissue_edge_um"] > 50, F["tmo_inside"], np.nan)
    if "tni_compartment_alt" in D:
        F["tni_tumour_alt_map"] = np.where(D["tni_compartment_alt"].notna(), (D["tni_compartment_alt"] == "tumour").astype(float), np.nan)
    F["epi_frac_r"] = D["epi_frac_r"].astype(float)
    for t in thr:
        F[f"epi_frac_ge_{t:.1f}"] = np.where(D["epi_frac_r"].notna(), (D["epi_frac_r"] >= t).astype(float), np.nan)
    F["tni_signed_distance_um_clip300"] = D["tni_signed_distance_um"].clip(-300, 300).astype(float)
    for k in names_k:
        F[f"niche_{k}"] = (D["niche"] == k).astype(float)
    fam = {f: ("primary" if f in ("tmo_inside", "tni_tumour", "nni_boundary") else "niche" if f.startswith("niche_") else "sensitivity")
           for f in F}
    return pd.DataFrame(F, index=D.index), fam


def units(a, D, O, out, names):
    rng = np.random.default_rng(a.seed)
    T = D[D["is_T"] & D["eligible_TRB"]].copy()
    o = O[O["tier_TRB"]].sort_values("count", ascending=False)
    clone_of = o.drop_duplicates("unit_key").set_index("unit_key")["clonotype_id"]
    multi = int((o.groupby("unit_key")["clonotype_id"].nunique() > 1).sum())
    T["clone"] = clone_of.reindex(T.index)
    T.loc[~T["tcr_TRB"], "clone"] = np.nan
    n_by_p = T.groupby("patient")["tcr_TRB"].sum()
    pats = sorted(n_by_p[n_by_p >= a.min_tcr_cells].index, key=int)
    support = pd.DataFrame(dict(patient=n_by_p.index, TRB_tcr_cells=n_by_p.values,
                                status=np.where(n_by_p.values >= a.min_tcr_cells, "analysed", "insufficient support (listed, not analysed)")))
    support.to_csv(os.path.join(out, "units_patient_support.tsv"), sep="\t", index=False)
    T = T[T["patient"].isin(pats)]
    names_k = sorted(int(x) for x in D["niche"].dropna().unique())
    F, fam = feature_matrix(T, names_k, a.thresholds)
    feats = list(F.columns)
    V = F.to_numpy(float)
    Vn = np.nan_to_num(V); Vc = (~np.isnan(V)).astype(float)
    pat_arr = T["patient"].to_numpy()
    bg = {p: np.nanmean(V[pat_arr == p], axis=0) for p in pats}
    clones = sorted(T["clone"].dropna().unique())
    cidx = {c: i for i, c in enumerate(clones)}
    cpat = np.array([T.loc[T["clone"] == c, "patient"].iat[0] for c in clones])
    BG = np.vstack([bg[p] for p in cpat])            # clones x F

    def stats(cs, cc, keep_p):
        """cs, cc: (..., nclones, F) sums / counts -> dict unit -> (..., F)."""
        with np.errstate(invalid="ignore", divide="ignore"):
            cm = cs / cc                               # clone means
            res = {}
            kc = np.isin(cpat, keep_p)
            res["clonotype_weighted"] = np.nanmean((cm - BG)[..., kc, :], axis=-2)
            ps, pc, dl = [], [], []
            for p in keep_p:
                m = cpat == p
                s_, c_ = cs[..., m, :].sum(-2), cc[..., m, :].sum(-2)
                dl.append(s_ / c_ - bg[p]); pc.append(c_)
            dl = np.stack(dl, -2); pc = np.stack(pc, -2)   # (..., P, F)
            res["patient_weighted"] = np.nanmean(dl, axis=-2)
            res["cell_weighted"] = np.nansum(np.nan_to_num(dl) * pc, axis=-2) / pc.sum(-2)
            res["_patient_deltas"] = dl
        return res
    subsets = {"all_patients": pats, "without_p9": [p for p in pats if p != "9"]}
    # observed
    ci_ = T["clone"].map(cidx).to_numpy()
    tc = ~np.isnan(ci_.astype(float))
    obs_s = np.zeros((len(clones), len(feats))); obs_c = np.zeros_like(obs_s)
    np.add.at(obs_s, ci_[tc].astype(int), Vn[tc]); np.add.at(obs_c, ci_[tc].astype(int), Vc[tc])
    OBS = {k: stats(obs_s, obs_c, v) for k, v in subsets.items()}
    # bootstrap: patients, then clones within patients
    cell_s = {c: (obs_s[i], obs_c[i]) for i, c in enumerate(clones)}
    boot = {k: {u: [] for u in ("cell_weighted", "clonotype_weighted", "patient_weighted")} for k in subsets}
    for _ in range(a.boot):
        for k, keep in subsets.items():
            dp = rng.choice(keep, len(keep), replace=True)
            cw, ps_, pcs, dls = [], [], [], []
            for p in dp:
                cl_p = [i for i in range(len(clones)) if cpat[i] == p]
                pick = rng.choice(cl_p, len(cl_p), replace=True)
                s_ = obs_s[pick]; c_ = obs_c[pick]
                with np.errstate(invalid="ignore", divide="ignore"):
                    cw.append(s_ / c_ - bg[p])
                    dls.append(s_.sum(0) / c_.sum(0) - bg[p]); pcs.append(c_.sum(0))
            with np.errstate(invalid="ignore", divide="ignore"):
                boot[k]["clonotype_weighted"].append(np.nanmean(np.vstack(cw), axis=0))
                dls = np.vstack(dls); pcs = np.vstack(pcs)
                boot[k]["patient_weighted"].append(np.nanmean(dls, axis=0))
                boot[k]["cell_weighted"].append(np.nansum(np.nan_to_num(dls) * pcs, axis=0) / pcs.sum(0))
    # nulls
    sec_arr = T["section"].to_numpy()
    depth_q = T.groupby("section")["total_counts"].transform(lambda z: pd.qcut(z.rank(method="first"), 5, labels=False)).to_numpy()
    prop_q = T.groupby("section")["propensity"].transform(
        lambda z: pd.qcut(z.rank(method="first"), 5, labels=False) if z.notna().all() else pd.Series(0, index=z.index)).to_numpy()
    strata = {"section": sec_arr.astype(str), "depth5": np.char.add(sec_arr.astype(str), depth_q.astype(int).astype(str)),
              "propensity5": np.char.add(sec_arr.astype(str), np.nan_to_num(prop_q).astype(int).astype(str)),
              "tile250": T["tile"].to_numpy().astype(str)}
    NULL = {}
    for nm in NULLS:
        ns = np.zeros((a.perms, len(clones), len(feats))); nc = np.zeros_like(ns)
        if nm == "clone_block":
            for s in np.unique(sec_arr):
                ms = np.where(sec_arr == s)[0]
                cl_s = ci_[ms]; has = ~np.isnan(cl_s.astype(float))
                if not has.any():
                    continue
                sizes = pd.Series(cl_s[has].astype(int)).value_counts()
                kmax = int(min(sizes.max(), len(ms)))
                xy = T[["x_um", "y_um"]].to_numpy()[ms]
                _, nbr = cKDTree(xy).query(xy, k=kmax)
                nbr = nbr.reshape(len(ms), -1)
                for c_, m_ in sizes.items():
                    m_ = int(min(m_, len(ms)))
                    anc = rng.integers(0, len(ms), a.perms)
                    pick = ms[nbr[anc, :m_]]                        # perms x m
                    ns[:, c_, :] += Vn[pick].sum(1); nc[:, c_, :] += Vc[pick].sum(1)
        else:
            st = strata[nm]
            for g in np.unique(st[tc]):
                mg = np.where(st == g)[0]
                lab_ = ci_[mg]; h = ~np.isnan(lab_.astype(float))
                k = int(h.sum())
                labs = lab_[h].astype(int)
                onehot = np.zeros((k, len(clones))); onehot[np.arange(k), labs] = 1
                for s0 in range(0, a.perms, 200):
                    b = min(200, a.perms - s0)
                    pick = mg[np.argpartition(rng.random((b, len(mg))), k - 1, axis=1)[:, :k]] if k < len(mg) else np.tile(mg, (b, 1))
                    ns[s0:s0 + b] += np.einsum("bkf,kc->bcf", Vn[pick], onehot)
                    nc[s0:s0 + b] += np.einsum("bkf,kc->bcf", Vc[pick], onehot)
        NULL[nm] = {k: stats(ns, nc, v) for k, v in subsets.items()}
        print(f"null {nm} done", flush=True)
    rows, brows = [], []
    for k in subsets:
        for u in ("cell_weighted", "clonotype_weighted", "patient_weighted"):
            ob = OBS[k][u]; bt = np.vstack(boot[k][u])
            lopo = []
            if u == "patient_weighted":
                dl = OBS[k]["_patient_deltas"]
                lopo = [np.nanmean(np.delete(dl, i, axis=0), axis=0) for i in range(dl.shape[0])] if dl.shape[0] > 1 else []
            for j, f in enumerate(feats):
                base = dict(subset=k, unit=u, feature=f, family=fam[f], n_patients=len(subsets[k]),
                            n_clonotypes=int(np.isin(cpat, subsets[k]).sum()),
                            n_tcr_cells=int(obs_c[np.isin(cpat, subsets[k]), j].sum()),
                            observed=float(ob[j]), boot_ci_lo=float(np.nanquantile(bt[:, j], 0.025)),
                            boot_ci_hi=float(np.nanquantile(bt[:, j], 0.975)),
                            lopo_min=float(min(x[j] for x in lopo)) if lopo else np.nan,
                            lopo_max=float(max(x[j] for x in lopo)) if lopo else np.nan,
                            patients_delta_gt0=int((OBS[k]["_patient_deltas"][:, j] > 0).sum()),
                            patients_delta_lt0=int((OBS[k]["_patient_deltas"][:, j] < 0).sum()))
                brows.append(base)
                for nm in NULLS:
                    nl = NULL[nm][k][u][:, j]
                    mu = float(np.nanmean(nl)); sd = float(np.nanstd(nl))
                    pv = float((1 + np.sum(np.abs(nl - mu) >= abs(ob[j] - mu) - 1e-12)) / (a.perms + 1)) if np.isfinite(ob[j]) else np.nan
                    rows.append(dict(base, null=nm, null_mean=mu, null_lo=float(np.nanquantile(nl, 0.025)),
                                     null_hi=float(np.nanquantile(nl, 0.975)), effect_vs_null=float(ob[j] - mu),
                                     z_vs_null=float((ob[j] - mu) / sd) if sd > 0 else np.nan, p_perm=pv))
    R = pd.DataFrame(rows)
    R["q_bh"] = np.nan
    for _, g in R.groupby(["family", "unit", "null", "subset"]):
        R.loc[g.index, "q_bh"] = bh(g["p_perm"].to_numpy())
    piv = R.pivot_table(index=["subset", "unit", "feature"], columns="null", values="p_perm").reset_index()
    piv["p_lt_0.05_all_nulls"] = (piv[list(NULLS)] < 0.05).all(axis=1)
    R = R.merge(piv[["subset", "unit", "feature", "p_lt_0.05_all_nulls"]], on=["subset", "unit", "feature"], how="left")
    R["status"] = "exploratory"
    R.to_csv(os.path.join(out, "units_tests.tsv"), sep="\t", index=False, float_format="%.4g")
    pd.DataFrame(brows).to_csv(os.path.join(out, "units_bootstrap.tsv"), sep="\t", index=False, float_format="%.4g")
    # per patient deltas
    dl = OBS["all_patients"]["_patient_deltas"]
    pd.DataFrame(dl, columns=feats).assign(patient=pats, TRB_tcr_cells=[int(n_by_p[p]) for p in pats]) \
        .to_csv(os.path.join(out, "units_patient_deltas.tsv"), sep="\t", index=False, float_format="%.4g")
    # within-clonotype dispersion
    disp = []
    for c in clones:
        mc = (T["clone"] == c).to_numpy()
        s_main = pd.Series(sec_arr[mc]).value_counts()
        s = s_main.index[0]; m = int(s_main.iloc[0])
        if m < 10:
            continue
        ms = np.where(sec_arr == s)[0]
        sel = np.where(mc & (sec_arr == s))[0]
        xy = T[["x_um", "y_um"]].to_numpy()
        ep = T["epi_frac_r"].to_numpy(float); ni = T["niche"].to_numpy()

        def metr(idx):
            h = np.bincount(ni[idx].astype(int), minlength=len(names_k)) / len(idx)
            h = h[h > 0]
            return (float(np.median(pdist(xy[idx]))), float(np.nanstd(ep[idx])), float(-(h * np.log(h)).sum()))
        ob = metr(sel)
        nl = np.array([metr(rng.choice(ms, m, replace=False)) for _ in range(min(a.perms, 1000))])
        disp.append(dict(clonotype_id=c, patient=T.loc[mc, "patient"].iat[0], section=s, cells_in_section=m,
                         cells_total=int(mc.sum()),
                         median_pairwise_um=ob[0], null_median_pairwise_um=float(np.median(nl[:, 0])),
                         q_pairwise=float((nl[:, 0] <= ob[0]).mean()),
                         sd_epi_frac=ob[1], null_sd_epi_frac=float(np.median(nl[:, 1])), q_sd_epi=float((nl[:, 1] <= ob[1]).mean()),
                         niche_entropy=ob[2], null_niche_entropy=float(np.median(nl[:, 2])),
                         q_entropy=float((nl[:, 2] <= ob[2]).mean())))
    pd.DataFrame(disp).to_csv(os.path.join(out, "clonotype_dispersion.tsv"), sep="\t", index=False, float_format="%.4g")
    json.dump(dict(cells_with_multiple_TRB_clonotypes=multi, patients=pats, clonotypes=len(clones),
                   features=feats, nulls=list(NULLS), perms=a.perms, boot=a.boot),
              open(os.path.join(out, "units_config.json"), "w"), indent=1)


DICT = {
    "identity": ["dataset", "patient", "section", "unit_id", "unit_key", "probe", "probe_group", "probe_owner", "chain", "cdr3_aa",
                 "clonotype_id", "count", "tier_all_chain", "tier_TRB", "tier_strict_TRB", "pairing_status", "clonotype_cells"],
    "coordinates": ["x_um", "y_um", "tile"],
    "niche (B1, TCR-blind)": ["niche", "niche_name", "assignment_margin", "second_niche", "legacy_niche"],
    "boundaries": ["distance_to_tissue_edge_um", "near_tissue_edge_50um", "tmo_region", "tmo_signed_distance_um", "tmo_border_on_tissue_edge",
                   "tni_compartment", "tni_compartment_alt", "tni_signed_distance_um", "nni_boundary", "nni_boundary_distance_um"],
    "neighbourhood": ["n_cells_r", "n_T_r", "epi_frac_r"],
    "shells": ["shell_physical", "shell_graph", "ring_width_um", "phys_shell1_cells", "phys_shell1_coverage", "graph_hop1_cells",
               "graph_hop1_dist_max_um", "graph_hop3_dist_max_um", "flag_phys_shell1_empty", "flag_graph_hop1_stretched"],
    "detection covariates": ["gene_counts", "cell_area_um2", "nucleus_present", "nucleus_to_cell_area", "TRBC", "TRAC", "CD3", "epi_spill",
                             "offpatient_TRA", "offpatient_TRB", "propensity"],
    "annotation uncertainty": ["annot_confidence", "annot_corr_agree", "annot_corr_margin", "annot_nb_excluded_frac"],
}


def environment(a, D, O, annot, out):
    E = O.copy()
    add = ["tile", "n_cells_r", "n_T_r", "epi_frac_r", "gene_counts", "cell_area_um2", "nucleus_present", "nucleus_to_cell_area", "TRBC", "TRAC",
           "CD3", "epi_spill", "offpatient_TRA", "offpatient_TRB", "propensity", "tni_compartment_alt", "legacy_niche",
           "assignment_margin", "second_niche"]
    add = [c for c in add if c in D.columns and c not in E.columns]
    E = E.merge(D[add], left_on="unit_key", right_index=True, how="left")
    an = annot.reindex(E["unit_key"])
    for c, nn in (("confidence", "annot_confidence"), ("corr_agree", "annot_corr_agree"), ("corr_margin", "annot_corr_margin"),
                  ("nb_excluded_frac", "annot_nb_excluded_frac")):
        if c in an.columns:
            E[nn] = an[c].to_numpy()
    E["near_tissue_edge_50um"] = E["distance_to_tissue_edge_um"] <= 50
    # shell geometry QC per focal cell (from the shell files; nothing is recomputed)
    import anndata as ad
    g_rows = []
    for s_ in sorted(E["section"].unique()):
        fp, fg = (os.path.join(a.standard, s_, f"shells_{x}.h5ad") for x in ("physical", "graph"))
        if not (os.path.exists(fp) and os.path.exists(fg)):
            continue
        ph = ad.read_h5ad(fp, backed="r").obs[["focal_key", "shell", "r_outer_um", "n_cells", "coverage"]]
        gr = ad.read_h5ad(fg, backed="r").obs[["focal_key", "shell", "n_cells", "dist_max_um"]]
        ph = ph.astype({"shell": int}); gr = gr.astype({"shell": int})
        w_ = float(ph.loc[ph["shell"] == 1, "r_outer_um"].median())
        q = pd.DataFrame(index=pd.Index(ph["focal_key"].unique(), name="unit_key"))
        q["ring_width_um"] = w_
        for k in (1, 2, 3):
            pk = ph[ph["shell"] == k].set_index("focal_key"); gk = gr[gr["shell"] == k].set_index("focal_key")
            q[f"phys_shell{k}_cells"] = pk["n_cells"].reindex(q.index).to_numpy()
            q[f"phys_shell{k}_coverage"] = pk["coverage"].reindex(q.index).to_numpy()
            q[f"graph_hop{k}_cells"] = gk["n_cells"].reindex(q.index).to_numpy()
            q[f"graph_hop{k}_dist_max_um"] = gk["dist_max_um"].reindex(q.index).to_numpy()
        g_rows.append(q)
    if g_rows:
        Q = pd.concat(g_rows)
        E = E.merge(Q, left_on="unit_key", right_index=True, how="left")
        E["flag_phys_shell1_empty"] = E["phys_shell1_cells"] == 0
        E["flag_graph_hop1_stretched"] = E["graph_hop1_dist_max_um"] > 3 * E["ring_width_um"]
    E["clonotype_cells"] = E.groupby("clonotype_id")["unit_key"].transform("nunique")
    E["flag_low_niche_margin"] = E["assignment_margin"] < 0.1 if "assignment_margin" in E else np.nan
    E["flag_near_tni_interface_20um"] = E["tni_signed_distance_um"].abs() <= 20
    E["flag_annotation_not_confident"] = E.get("annot_confidence", pd.Series("", index=E.index)) != "confident"
    E.to_parquet(os.path.join(out, "tcr_environment.parquet"), index=False)
    E.to_csv(os.path.join(out, "tcr_environment.tsv"), sep="\t", index=False, float_format="%.5g")
    rows = []
    for grp, cols in DICT.items():
        for c in cols:
            rows.append(dict(column=c, group=grp, present=c in E.columns))
    for c in E.columns:
        if not any(c in v for v in DICT.values()):
            rows.append(dict(column=c, group="other (from b2_observations / flags)", present=True))
    pd.DataFrame(rows).to_csv(os.path.join(out, "tcr_environment_dictionary.tsv"), sep="\t", index=False)
    U = []
    for t in ("tier_all_chain", "tier_TRB", "tier_strict_TRB"):
        e = E[E[t]]
        U.append(dict(tier=t, observations=len(e), cells=e["unit_key"].nunique(), clonotypes=e["clonotype_id"].nunique(),
                      annotation_not_confident=float(e["flag_annotation_not_confident"].mean()),
                      low_niche_margin=float(np.nanmean(e["flag_low_niche_margin"].astype(float))) if "assignment_margin" in e else np.nan,
                      near_tissue_edge_50um=float(e["near_tissue_edge_50um"].mean()),
                      near_tni_interface_20um=float(e["flag_near_tni_interface_20um"].mean()),
                      offpatient_any_in_cell=float(((e["offpatient_TRA"] + e["offpatient_TRB"]) > 0).mean()),
                      phys_shell1_empty=float(e["flag_phys_shell1_empty"].mean()) if "flag_phys_shell1_empty" in e else np.nan,
                      graph_hop1_stretched=float(e["flag_graph_hop1_stretched"].mean()) if "flag_graph_hop1_stretched" in e else np.nan,
                      complete_core=float(e["complete_core"].mean())))
    pd.DataFrame(U).to_csv(os.path.join(out, "tcr_environment_uncertainty.tsv"), sep="\t", index=False, float_format="%.4g")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--standard", required=True)
    ap.add_argument("--b2run", required=True)
    ap.add_argument("--alt-boundaries", default=None)
    ap.add_argument("--annot", required=True)
    ap.add_argument("--cell-features", default=None)
    ap.add_argument("--legacy-niches", default=None)
    ap.add_argument("--names", default=None)
    ap.add_argument("--out", required=True)
    ap.add_argument("--perms", type=int, default=1000)
    ap.add_argument("--boot", type=int, default=2000)
    ap.add_argument("--radius", type=float, default=30.0)
    ap.add_argument("--tile", type=float, default=250.0)
    ap.add_argument("--min-tcr-cells", type=int, default=20)
    ap.add_argument("--thresholds", default="0.3,0.4,0.5,0.6,0.7")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--sections", default=None, help="comma list (quick tests only)")
    a = ap.parse_args()
    a.thresholds = [float(x) for x in a.thresholds.split(",")]
    a.probe_rows = []
    t0 = time.time()
    os.makedirs(a.out, exist_ok=True)
    C = pd.read_parquet(os.path.join(a.b2run, "b2", "b2_cells.parquet")).set_index("unit_key")
    if a.sections:
        C = C[C["section"].isin(a.sections.split(","))]
    O = pd.read_parquet(os.path.join(a.b2run, "b2", "b2_observations.parquet"))
    annot = pd.read_parquet(a.annot).set_index("unit_key")
    D = load_cells(a, C, annot)
    D = D.join(C[["cell_type", "niche", "nni_boundary", "tmo_region", "tni_compartment", "tni_interface", "patient",
                  "tcr_TRB", "eligible_TRB", "tcr_all_chain", "eligible_all_chain"]])
    D["patient"] = D["patient"].astype(str)
    D["is_T"] = D["cell_type"] == "T"
    bcols = ["distance_to_tissue_edge_um", "tni_signed_distance_um", "tmo_signed_distance_um", "tmo_border_on_tissue_edge",
             "nni_boundary_distance_um"]
    B = pd.concat([pd.read_parquet(os.path.join(a.b2run, "boundaries", s, "boundaries.parquet"), columns=["unit_key"] + bcols)
                   for s in sorted(D["section"].unique())]).set_index("unit_key")
    D = D.join(B)
    if a.alt_boundaries:
        Balt = pd.concat([pd.read_parquet(os.path.join(a.alt_boundaries, s, "boundaries.parquet"), columns=["unit_key", "tni_compartment"])
                          for s in sorted(D["section"].unique())
                          if os.path.exists(os.path.join(a.alt_boundaries, s, "boundaries.parquet"))]).set_index("unit_key")
        D["tni_compartment_alt"] = Balt["tni_compartment"].reindex(D.index)
    if a.cell_features and os.path.exists(a.cell_features):
        cf = pd.read_parquet(a.cell_features, columns=["unit_key", "niche", "assignment_margin", "second_niche"]).set_index("unit_key")
        D["assignment_margin"] = cf["assignment_margin"].reindex(D.index)
        D["second_niche"] = cf["second_niche"].reindex(D.index)
        same = float((cf["niche"].reindex(D.index) == D["niche"]).mean())
        print(f"cell features: niche agreement with the B2 niches {same:.4f}", flush=True)
        a.cell_features_niche_agreement = same
        if same < 0.99:   # another labelling: the margin would describe different niches
            D["assignment_margin"] = np.nan; D["second_niche"] = np.nan
            print("cell features not attached (niche labels differ)", flush=True)
    if a.legacy_niches:
        ln = pd.read_csv(a.legacy_niches, sep="\t", dtype={"unit_key": str}).set_index("unit_key")["niche"]
        D["legacy_niche"] = ln.reindex(D.index)
    for v, src in (("log_gene_counts", "gene_counts"), ("log_TRBC", "TRBC"), ("log_TRAC", "TRAC"), ("log_CD3", "CD3"),
                   ("log_n_T_r", "n_T_r"), ("log_n_cells_r", "n_cells_r"), ("log_epi_spill", "epi_spill"),
                   ("log_dist_edge", "distance_to_tissue_edge_um")):
        D[v] = np.log1p(D[src].astype(float))
    D["log_cell_area"] = np.log(D["cell_area_um2"].clip(lower=1))
    D["log_offpatient_any"] = np.log1p(D["offpatient_TRA"] + D["offpatient_TRB"])
    D["tmo_inside"] = (D["tmo_region"] == "Inside").astype(float)
    D["epi_frac_r"] = D["epi_frac_r"].astype(float)
    out = a.out
    D = detection(a, D, out)
    print(f"detection done {time.time() - t0:.0f} s", flush=True)
    units(a, D, O, out, None)
    print(f"units done {time.time() - t0:.0f} s", flush=True)
    environment(a, D, O, annot, out)
    keep = [c for c in D.columns if not c.startswith("log_")]
    D.index.name = "unit_key"
    D[keep].reset_index().to_parquet(os.path.join(out, "cell_covariates.parquet"), index=False)
    json.dump({k: (v if isinstance(v, (int, float, str, list, type(None))) else str(v)) for k, v in vars(a).items() if k != "probe_rows"},
              open(os.path.join(out, "config.json"), "w"), indent=1)
    print(f"done in {time.time() - t0:.0f} s -> {out}")


if __name__ == "__main__":
    main()
