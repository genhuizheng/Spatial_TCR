#!/usr/bin/env python3
"""B2 for any standardized dataset with cell-like units (written for GSE328481 Stereo-XCR-seq; Xenium keeps xenium_b2.py
and e2_tcr_analyses.py). TCR information is joined only here; B1 niches and boundaries never see it.

Inputs
  --standard     standardized sections (expression.h5ad, tcr_observations.parquet, shells_*.h5ad, manifest.json)
  --niches       xenium_niches.py output (niches.tsv.gz, cell_features.parquet, niche_composition.tsv, niche_genes.tsv,
                 config.json: neighbourhood radius / k)
  --names        niche names file (niche, name, group, compartment)
  --boundaries   xenium_boundaries.py output (<section>/boundaries.parquet; provenance must name the same niches)

Per unit (every niche-labelled unit):
  unified   niche, second niche, assignment margin, neighbourhood composition (frac_<coarse>), neighbourhood size;
            neighbour niches = niche shares among the units within the B1 neighbourhood (centre excluded),
            n_neighbour_niches (niches with >= 1 neighbour); nni_* / tmo_* / tni_* / tissue edge from the boundaries
  author    author_structure class; author_tumour_signed_distance_um = distance to the nearest unit on the other side of
            the authors' Tumor / non-Tumor structural annotation (+ inside Tumor, - outside; NaN if a side is absent)

Outputs
  tcr_environment.parquet/.tsv   one row per TCR observation (every tier and origin flag kept), with the unit's unified
                 and author environment, the shell keys (physical / graph shell-0 and outer rows exist in the section's
                 shells_*.h5ad; checked here) and the expression row (expression.h5ad obs name = unit_key)
  tcr_environment_dictionary.tsv
  b2_units.tsv   tier x subset x unit weighting x feature: observed TCR - T difference, bootstrap CI (patients, then
                 clonotypes), per-patient signs, permutation p for each null, BH q within (family, tier, unit, null, subset)
                 Units: cell-weighted, clonotype-weighted, patient-weighted. Reference = the patient's author-T units.
                 Nulls: section (TCR labels among T units of the section), depth5 (within section x total-count
                 quintile), clone_block (each clonotype moved as a block: random T anchor + its nearest T units).
                 Every row is exploratory.
  b2_patient_deltas.tsv, b2_patient_support.tsv, b2_clonotypes.tsv, b2_config.json
Tiers tested: TRB_T (TRB, author T label; primary), TRA_T. Observations in non-T units are described (origin_evidence)
in the environment table and b2_nonT_summary.tsv, not tested against T units.
"""
import argparse
import hashlib
import json
import os
import time

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

NULLS = ("section", "depth5", "clone_block")


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def bh(p):
    p = np.asarray(p, float); q = np.full(len(p), np.nan); m = np.isfinite(p)
    if m.sum():
        pv = p[m]; o = np.argsort(pv); r = pv[o] * len(pv) / np.arange(1, len(pv) + 1)
        r = np.minimum.accumulate(r[::-1])[::-1]; qq = np.empty_like(r); qq[o] = np.minimum(r, 1); q[m] = qq
    return q


def signed_side_distance(xy, inside):
    """+ distance to the nearest outside unit for inside units, - distance to the nearest inside unit for outside units."""
    out = np.full(len(xy), np.nan)
    if inside.any() and (~inside).any():
        d_out, _ = cKDTree(xy[~inside]).query(xy[inside]); d_in, _ = cKDTree(xy[inside]).query(xy[~inside])
        out[inside] = d_out; out[~inside] = -d_in
    return out


def load(a):
    import anndata as ad
    npath = os.path.join(a.niches, "niches.tsv.gz")
    bcfg = json.load(open(os.path.join(a.boundaries, "config.json")))
    if bcfg.get("niches_sha256") != sha256(npath):
        raise SystemExit("boundaries were built from another niche run")
    ncfg = json.load(open(os.path.join(a.niches, "config.json")))
    CF = pd.read_parquet(os.path.join(a.niches, "cell_features.parquet")).set_index("unit_key")
    names = pd.read_csv(a.names, sep="\t", comment="#", dtype={"niche": int}).set_index("niche") if a.names else None
    secs = sorted(d for d in os.listdir(a.standard) if os.path.exists(os.path.join(a.standard, d, "manifest.json")))
    units, obs = [], []
    for s in secs:
        bp = os.path.join(a.boundaries, s, "boundaries.parquet")
        if not os.path.exists(bp):
            print(f"{s}: no boundaries, skipped"); continue
        B = pd.read_parquet(bp).set_index("unit_key")
        eo = ad.read_h5ad(os.path.join(a.standard, s, "expression.h5ad"), backed="r").obs
        keep = [c for c in ["patient", "total_counts", "cell_type_fine", "cell_type_coarse", "cell_type_coarse_l2", "author_structure",
                            "author_PCAcluster", "author_TLScluster", "unit_T_transcripts", "unit_TR_transcripts", "ref_T",
                            "primary_tumour"] if c in eo]
        U = B.join(eo[keep], how="left").join(CF.drop(columns=["section", "niche", "patient"], errors="ignore"), how="left")
        U["section"] = s
        xy = U[["x_um", "y_um"]].to_numpy(float)
        # neighbour niches within the B1 neighbourhood (centre excluded)
        tree = cKDTree(xy)
        if ncfg.get("neighbors") == "knn":
            _, idx = tree.query(xy, k=int(ncfg["k"]) + 1); hits = [list(r[1:]) for r in idx]
        else:
            hits = [[j for j in h if j != i] for i, h in enumerate(tree.query_ball_point(xy, r=float(ncfg["radius"])))]
        nic = U["niche"].to_numpy().astype(int)
        K = int(ncfg.get("K") or nic.max() + 1)
        cnt = np.zeros((len(U), K))
        for i, h in enumerate(hits):
            if h:
                np.add.at(cnt[i], nic[h], 1)
        tot = cnt.sum(1, keepdims=True)
        frac = np.divide(cnt, tot, out=np.zeros_like(cnt), where=tot > 0)
        for k in range(K):
            U[f"neighbour_niche_frac_{k}"] = frac[:, k]
        U["n_neighbour_niches"] = (cnt > 0).sum(1)
        U["neighbour_other_niche_frac"] = 1 - frac[np.arange(len(U)), nic]
        if "author_structure" in U:
            U["author_tumour_signed_distance_um"] = signed_side_distance(xy, (U["author_structure"] == "Tumor").to_numpy())
        if names is not None:
            U["niche_name"] = U["niche"].map(names["name"]); U["niche_group"] = U["niche"].map(names["group"])
            U["niche_compartment"] = U["niche"].map(names["compartment"])
        units.append(U)
        T = pd.read_parquet(os.path.join(a.standard, s, "tcr_observations.parquet"))
        for scheme in ("physical", "graph"):
            f = os.path.join(a.standard, s, f"shells_{scheme}.h5ad")
            so = ad.read_h5ad(f, backed="r").obs if os.path.exists(f) else pd.DataFrame(columns=["focal_key", "shell"])
            n_sh = so.groupby("focal_key")["shell"].max() if len(so) else pd.Series(dtype=float)
            T[f"shell_{scheme}_file"] = os.path.relpath(f, a.standard) if os.path.exists(f) else ""
            T[f"shell_{scheme}_max_shell"] = T["unit_key"].map(n_sh)
            T[f"shell_{scheme}_shell0_key"] = np.where(T["unit_key"].isin(n_sh.index), T["unit_key"] + f":{scheme}:0", "")
        T["expression_file"] = os.path.join(s, "expression.h5ad")
        T["has_expression"] = T["unit_key"].isin(eo.index)
        obs.append(T)
        print(f"{s}: {len(U)} units with a niche, {len(T)} TCR observations", flush=True)
    return pd.concat(units), pd.concat(obs, ignore_index=True), ncfg, names


def features(D, K, thr):
    F, fam = {}, {}
    F["tmo_inside"] = (D["tmo_region"] == "Inside").astype(float); fam["tmo_inside"] = "primary"
    F["tni_tumour"] = (D["tni_compartment"] == "tumour").astype(float).where(D["tni_compartment"] != "no_tumour_region")
    fam["tni_tumour"] = "primary"
    F["nni_boundary"] = D["nni_boundary"].astype(float); fam["nni_boundary"] = "primary"
    for k in range(K):
        F[f"niche_{k}"] = (D["niche"] == k).astype(float); fam[f"niche_{k}"] = "niche"
    if "author_structure" in D:
        for c in sorted(D["author_structure"].dropna().unique()):
            if c in ("", "nan"):
                continue
            F[f"author_{c}"] = (D["author_structure"] == c).astype(float); fam[f"author_{c}"] = "author_structure"
        dd = D["author_tumour_signed_distance_um"]
        iu = getattr(features, "interface_um", 25.0); nm = f"author_tumour_interface_{iu:g}um"
        F[nm] = (dd.abs() <= iu).astype(float).where(dd.notna()); fam[nm] = "author_structure"
    if "frac_Epithelial" in D:
        F["epi_frac"] = D["frac_Epithelial"]; fam["epi_frac"] = "sensitivity"
        for t in thr:
            F[f"epi_frac_ge_{t:g}"] = (D["frac_Epithelial"] >= t).astype(float); fam[f"epi_frac_ge_{t:g}"] = "sensitivity"
    if "frac_Tumour" in D:   # Visium marker-score proportion of the pooled tumour class
        F["tumour_frac"] = D["frac_Tumour"]; fam["tumour_frac"] = "sensitivity"
        for t in thr:
            F[f"tumour_frac_ge_{t:g}"] = (D["frac_Tumour"] >= t).astype(float); fam[f"tumour_frac_ge_{t:g}"] = "sensitivity"
    F["neighbour_other_niche_frac"] = D["neighbour_other_niche_frac"]; fam["neighbour_other_niche_frac"] = "sensitivity"
    return pd.DataFrame(F, index=D.index), fam


def units_test(a, D, O, tier, chain, rng, K):
    T = (D[D[a.ref_col].astype(bool)] if a.ref_col else D[D["cell_type"] == a.ref_label]).copy()
    o = O[(O["chain"] == chain) & O["tier_T"]]
    clone_of = o.drop_duplicates("unit_key").set_index("unit_key")["clonotype_id"]
    T["clone"] = clone_of.reindex(T.index)
    n_by_p = T.groupby("patient")["clone"].count()
    pats = sorted(n_by_p[n_by_p >= a.min_tcr_cells].index)
    support = pd.DataFrame(dict(tier=tier, patient=n_by_p.index, tcr_units=n_by_p.values,
                                status=np.where(n_by_p.values >= a.min_tcr_cells, "analysed", "insufficient support (listed, not analysed)")))
    T = T[T["patient"].isin(pats)]
    if not len(pats):
        return pd.DataFrame(), support, pd.DataFrame()
    Fm, fam = features(T, K, a.thresholds)
    feats = list(Fm.columns); V = Fm.to_numpy(float); Vn = np.nan_to_num(V); Vc = (~np.isnan(V)).astype(float)
    pat_arr = T["patient"].to_numpy()
    bg = {p: np.nanmean(V[pat_arr == p], axis=0) for p in pats}
    clones = sorted(T["clone"].dropna().unique()); cidx = {c: i for i, c in enumerate(clones)}
    cpat = np.array([T.loc[T["clone"] == c, "patient"].iat[0] for c in clones])
    BG = np.vstack([bg[p] for p in cpat])

    def stats(cs, cc, keep_p):
        with np.errstate(invalid="ignore", divide="ignore"):
            res = {}
            kc = np.isin(cpat, keep_p)
            res["clonotype_weighted"] = np.nanmean((cs / cc - BG)[..., kc, :], axis=-2)
            dl, pc = [], []
            for p in keep_p:
                m = cpat == p
                s_, c_ = cs[..., m, :].sum(-2), cc[..., m, :].sum(-2)
                dl.append(s_ / c_ - bg[p]); pc.append(c_)
            dl = np.stack(dl, -2); pc = np.stack(pc, -2)
            res["patient_weighted"] = np.nanmean(dl, axis=-2)
            res["cell_weighted"] = np.nansum(np.nan_to_num(dl) * pc, axis=-2) / pc.sum(-2)
            res["_patient_deltas"] = dl
        return res
    big = pd.Series(n_by_p[pats]).idxmax()
    subsets = {"all_patients": pats, f"without_{big}": [p for p in pats if p != big]}
    ci_ = T["clone"].map(cidx).to_numpy(); tc = ~pd.isna(ci_)
    ci_i = np.where(tc, np.nan_to_num(ci_.astype(float)), -1).astype(int)
    obs_s = np.zeros((len(clones), len(feats))); obs_c = np.zeros_like(obs_s)
    np.add.at(obs_s, ci_i[tc], Vn[tc]); np.add.at(obs_c, ci_i[tc], Vc[tc])
    OBS = {k: stats(obs_s, obs_c, v) for k, v in subsets.items() if v}
    boot = {k: {u: [] for u in ("cell_weighted", "clonotype_weighted", "patient_weighted")} for k in OBS}
    for _ in range(a.boot):
        for k in OBS:
            keep = subsets[k]
            dp = rng.choice(keep, len(keep), replace=True)
            cw, pcs, dls = [], [], []
            for p in dp:
                cl_p = np.where(cpat == p)[0]
                pick = rng.choice(cl_p, len(cl_p), replace=True)
                s_, c_ = obs_s[pick], obs_c[pick]
                with np.errstate(invalid="ignore", divide="ignore"):
                    cw.append(s_ / c_ - bg[p]); dls.append(s_.sum(0) / c_.sum(0) - bg[p]); pcs.append(c_.sum(0))
            with np.errstate(invalid="ignore", divide="ignore"):
                boot[k]["clonotype_weighted"].append(np.nanmean(np.vstack(cw), axis=0))
                dls, pcs = np.vstack(dls), np.vstack(pcs)
                boot[k]["patient_weighted"].append(np.nanmean(dls, axis=0))
                boot[k]["cell_weighted"].append(np.nansum(np.nan_to_num(dls) * pcs, axis=0) / pcs.sum(0))
    sec_arr = T["section"].to_numpy().astype(str)
    dq = T.groupby("section")["total_counts"].transform(lambda z: pd.qcut(z.rank(method="first"), 5, labels=False)).to_numpy()
    strata = {"section": sec_arr, "depth5": np.char.add(sec_arr, dq.astype(int).astype(str))}
    xy_all = T[["x_um", "y_um"]].to_numpy()
    NULL = {}
    for nm in NULLS:
        ns = np.zeros((a.perms, len(clones), len(feats))); nc = np.zeros_like(ns)
        if nm == "clone_block":
            for s in np.unique(sec_arr):
                ms = np.where(sec_arr == s)[0]
                has = tc[ms]
                if not has.any():
                    continue
                sizes = pd.Series(ci_i[ms][has]).value_counts()
                kmax = int(min(sizes.max(), len(ms)))
                _, nbr = cKDTree(xy_all[ms]).query(xy_all[ms], k=kmax)
                nbr = np.asarray(nbr).reshape(len(ms), -1)
                for c_, m_ in sizes.items():
                    m_ = int(min(m_, len(ms)))
                    pick = ms[nbr[rng.integers(0, len(ms), a.perms), :m_]]
                    ns[:, c_, :] += Vn[pick].sum(1); nc[:, c_, :] += Vc[pick].sum(1)
        else:
            st = strata[nm]
            for g in np.unique(st[tc]):
                mg = np.where(st == g)[0]
                h = tc[mg]; k = int(h.sum()); labs = ci_i[mg][h]
                onehot = np.zeros((k, len(clones))); onehot[np.arange(k), labs] = 1
                for s0 in range(0, a.perms, 100):
                    b = min(100, a.perms - s0)
                    pick = mg[np.argpartition(rng.random((b, len(mg))), k - 1, axis=1)[:, :k]] if k < len(mg) else np.tile(mg, (b, 1))
                    ns[s0:s0 + b] += np.einsum("bkf,kc->bcf", Vn[pick], onehot)
                    nc[s0:s0 + b] += np.einsum("bkf,kc->bcf", Vc[pick], onehot)
        NULL[nm] = {k: stats(ns, nc, subsets[k]) for k in OBS}
        print(f"  {tier}: null {nm} done", flush=True)
    rows, prow = [], []
    for k in OBS:
        dl = OBS[k]["_patient_deltas"]
        for i_, p in enumerate(subsets[k]):
            for j, f in enumerate(feats):
                prow.append(dict(tier=tier, subset=k, patient=p, feature=f, delta=float(dl[i_, j]),
                                 tcr_units=int(obs_c[cpat == p, j].sum()), clonotypes=int((cpat == p).sum())))
        for u in ("cell_weighted", "clonotype_weighted", "patient_weighted"):
            ob = OBS[k][u]; bt = np.vstack(boot[k][u])
            lopo = [np.nanmean(np.delete(dl, i, axis=0), axis=0) for i in range(dl.shape[0])] if (u == "patient_weighted" and dl.shape[0] > 1) else []
            for j, f in enumerate(feats):
                base = dict(tier=tier, subset=k, unit=u, feature=f, family=fam[f], n_patients=len(subsets[k]),
                            n_clonotypes=int(np.isin(cpat, subsets[k]).sum()), n_tcr_units=int(obs_c[np.isin(cpat, subsets[k]), j].sum()),
                            observed=float(ob[j]), boot_ci_lo=float(np.nanquantile(bt[:, j], 0.025)), boot_ci_hi=float(np.nanquantile(bt[:, j], 0.975)),
                            lopo_min=float(min(x[j] for x in lopo)) if lopo else np.nan, lopo_max=float(max(x[j] for x in lopo)) if lopo else np.nan,
                            patients_delta_gt0=int((dl[:, j] > 0).sum()), patients_delta_lt0=int((dl[:, j] < 0).sum()))
                for nm in NULLS:
                    nl = NULL[nm][k][u][:, j]; mu = float(np.nanmean(nl))
                    base[f"p_{nm}"] = float((1 + np.sum(np.abs(nl - mu) >= abs(ob[j] - mu) - 1e-12)) / (a.perms + 1)) if np.isfinite(ob[j]) else np.nan
                    base[f"null_{nm}_lo"] = float(np.nanquantile(nl, 0.025)); base[f"null_{nm}_hi"] = float(np.nanquantile(nl, 0.975))
                rows.append(base)
    R = pd.DataFrame(rows)
    for nm in NULLS:
        R[f"q_{nm}"] = np.nan
        for _, g in R.groupby(["family", "unit", "subset"]):
            R.loc[g.index, f"q_{nm}"] = bh(g[f"p_{nm}"].to_numpy())
    R["passes_all_nulls_p05"] = (R[[f"p_{n}" for n in NULLS]] < 0.05).all(axis=1)
    R["passes_all_nulls_q05"] = (R[[f"q_{n}" for n in NULLS]] < 0.05).all(axis=1)
    R["status"] = "exploratory"
    return R, support, pd.DataFrame(prow)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--standard", required=True); ap.add_argument("--niches", required=True)
    ap.add_argument("--names", default=None); ap.add_argument("--boundaries", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--ref-label", default="Tcell", help="author label of the reference T units (obs cell_type)")
    ap.add_argument("--ref-col", default=None, help="boolean obs column defining the reference T units instead of --ref-label "
                    "(Visium: ref_T = spot with T transcripts; must match the observations' tier_T rule)")
    ap.add_argument("--perms", type=int, default=1000); ap.add_argument("--boot", type=int, default=1000)
    ap.add_argument("--min-tcr-cells", type=int, default=20); ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--thresholds", default="0.3,0.5,0.7")
    ap.add_argument("--author-interface-um", type=float, default=25.0,
                    help="author Tumor interface feature: |signed distance| <= this (Stereo 25 um; Visium spots: 110 um = next spot)")
    a = ap.parse_args()
    a.thresholds = [float(x) for x in a.thresholds.split(",")]
    features.interface_um = a.author_interface_um
    t0 = time.time()
    os.makedirs(a.out, exist_ok=True)
    rng = np.random.default_rng(a.seed)
    D, O, ncfg, names = load(a)
    K = int(ncfg.get("K") or D["niche"].max() + 1)
    # environment table: every observation, unit environment joined
    envcols = [c for c in D.columns if c not in ("unit_id", "section", "x_um", "y_um", "cell_type", "patient")]
    E = O.merge(D[envcols], left_on="unit_key", right_index=True, how="left")
    E["has_niche"] = E["niche"].notna()
    E["has_shells"] = (E["shell_physical_shell0_key"] != "") & (E["shell_graph_shell0_key"] != "")
    E["complete_A_B1_B2"] = E["has_niche"] & E["has_shells"] & E["nni_boundary_distance_um"].notna()
    # per-component availability (complete_A_B1_B2 is bookkeeping only; use these for eligibility)
    E["has_tcr_assignment"] = E["cdr3_aa"].fillna("").astype(str).ne("")
    E["has_shell_physical"] = E["shell_physical_shell0_key"] != ""; E["has_shell_graph"] = E["shell_graph_shell0_key"] != ""
    frc = [c for c in E.columns if c.startswith("frac_")]
    E["has_composition"] = E[frc].notna().any(axis=1) if frc else False
    for b in ("nni", "tmo", "tni"):
        bc_ = [c for c in E.columns if c.startswith(b + "_") and ("distance" in c or "region" in c or "compartment" in c)]
        E[f"has_boundary_{b}"] = E[bc_].notna().any(axis=1) if bc_ else False
    flg = ["has_tcr_assignment", "has_expression", "has_shell_physical", "has_shell_graph", "has_composition", "has_niche",
           "has_boundary_nni", "has_boundary_tmo", "has_boundary_tni", "complete_A_B1_B2"]
    cov = [dict(section=sname, chain=ch, n=len(g), **{f: float(g[f].mean()) for f in flg})
           for (sname, ch), g in E.groupby(["section", "chain"])]
    cov.append(dict(section="ALL", chain="ALL", n=len(E), **{f: float(E[f].mean()) for f in flg}))
    pd.DataFrame(cov).to_csv(os.path.join(a.out, "coverage_by_component.tsv"), sep="	", index=False, float_format="%.4f")
    E.to_parquet(os.path.join(a.out, "tcr_environment.parquet"), index=False)
    E.to_csv(os.path.join(a.out, "tcr_environment.tsv"), sep="\t", index=False, float_format="%.5g")
    dic = []
    for c in E.columns:
        grp = ("identity" if c in O.columns[:30] else "shell link" if c.startswith(("shell_", "expression_file")) else
               "author" if c.startswith(("author_", "structural")) else "unified niche" if ("niche" in c or c.startswith("frac_") or c in ("assignment_margin", "neighbourhood_cells")) else
               "boundary" if c.startswith(("tmo_", "tni_", "nni_", "distance_to")) else "flag/QC")
        dic.append(dict(column=c, group=grp, dtype=str(E[c].dtype), non_missing=int(E[c].notna().sum())))
    pd.DataFrame(dic).to_csv(os.path.join(a.out, "tcr_environment_dictionary.tsv"), sep="\t", index=False)
    # summary columns that only exist on some platforms (Stereo: same-clone distance, author structure) are skipped when absent
    tum = lambda v: float((v == "Tumor").mean())
    opt = {k: v for k, v in dict(median_dist_same_clone_T_um=("dist_nearest_same_clone_T_um", "median"),
                                 frac_author_Tumor=("author_structure", tum)).items() if v[0] in E}
    if "niche_compartment" in E:
        opt["frac_tumour_niche"] = ("niche_compartment", lambda v: float((v == "tumour").mean()))
    nonT = E[~E["tier_T"]].groupby(["patient", "chain", "origin_evidence"]).agg(
        observations=("unit_key", "size"), units=("unit_key", "nunique"), clonotypes=("clonotype_id", "nunique"), **opt).reset_index()
    nonT.to_csv(os.path.join(a.out, "b2_nonT_summary.tsv"), sep="\t", index=False, float_format="%.4g")
    clo = E[E["tier_T"]].groupby("clonotype_id").agg(patient=("patient", "first"), chain=("chain", "first"), cdr3_aa=("cdr3_aa", "first"),
                                                     T_units=("unit_key", "nunique"),
                                                     niche_counts=("niche", lambda v: ";".join(f"{int(k)}:{n}" for k, n in v.value_counts().items())),
                                                     **{k: v for k, v in opt.items() if k != "median_dist_same_clone_T_um"}).reset_index()
    clo.to_csv(os.path.join(a.out, "b2_clonotypes.tsv"), sep="\t", index=False, float_format="%.4g")
    allR, allS, allP = [], [], []
    for tier, chain in (("TRB_T", "TRB"), ("TRA_T", "TRA")):
        R, S, P = units_test(a, D, O, tier, chain, rng, K)
        allR.append(R); allS.append(S); allP.append(P)
    pd.concat(allR).to_csv(os.path.join(a.out, "b2_units.tsv"), sep="\t", index=False, float_format="%.4g")
    pd.concat(allS).to_csv(os.path.join(a.out, "b2_patient_support.tsv"), sep="\t", index=False)
    pd.concat(allP).to_csv(os.path.join(a.out, "b2_patient_deltas.tsv"), sep="\t", index=False, float_format="%.4g")
    json.dump(dict(vars(a), niches_config=dict(neighbors=ncfg.get("neighbors"), radius=ncfg.get("radius"), k=ncfg.get("k"), K=K),
                   niches_sha256=sha256(os.path.join(a.niches, "niches.tsv.gz")), created=time.strftime("%Y-%m-%dT%H:%M:%S")),
              open(os.path.join(a.out, "b2_config.json"), "w"), indent=1, default=str)
    R = pd.concat(allR)
    with pd.option_context("display.width", 250, "display.max_columns", 30):
        print(pd.concat(allS).to_string(index=False))
        cols = ["tier", "subset", "unit", "feature", "observed", "boot_ci_lo", "boot_ci_hi", "patients_delta_gt0", "patients_delta_lt0",
                "p_section", "p_depth5", "p_clone_block", "q_clone_block"]
        print(R[(R["tier"] == "TRB_T") & (R["subset"] == "all_patients") & (R["family"] != "sensitivity")][cols].round(4).to_string(index=False))
        print(E.groupby(["chain", "origin_evidence"]).size().to_string())
        print("complete_A_B1_B2:", int(E["complete_A_B1_B2"].sum()), "of", len(E))
    print(f"done in {time.time() - t0:.0f} s -> {a.out}")


if __name__ == "__main__":
    main()
