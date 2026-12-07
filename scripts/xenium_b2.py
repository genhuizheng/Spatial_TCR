#!/usr/bin/env python3
"""B2: TCR-bearing cells on the niche atlas and the three boundaries, within patients.

TCR information is joined only here; the niche atlas is built without it.

Analysis universe (b2_universe.tsv). Every standardized section is listed with its patient.
  * A section is ELIGIBLE for a tier when its patient has >= 1 own probe valid for that tier:
    - all_chain: McCord rule (>= 5 T-cluster cells and RE = 1, patient sections pooled);
    - TRB: the same rule, TRB probes only;
    - strict_TRB: TRB probes that also pass within the run.
  * Eligible sections with zero detected TCR-bearing cells stay in the universe, and their T cells
    stay in the denominators. That is missingness (no detection), not ineligibility.
  * Ineligible sections are kept in the table with a reason, and are left out of every rate.

Tiers. All tiers are cell level: a cell counts if it has >= 1 observation of the tier.
  * all_chain   TRA + TRB.
  * TRB         TRB only. Provisional primary tier: off-patient TRA probes peak in T cells far more
                often than TRB probes (audit C21).
  * strict_TRB  TRB, strict probes.
  A cell with TRA and TRB observations is co-detection, not a verified pair: Xenium probes measure
  one chain each.

Within-patient control. TCR-bearing cells are T-cluster cells, so the reference population is the
patient's T-cluster cells in the eligible sections.
  * Per patient, tier and niche (or binary boundary feature):
    - frac_TCR = share of TCR-bearing cells in the niche;
    - frac_T = share of all T cells in the niche;
    - delta = frac_TCR - frac_T.
  * Null model: TCR labels are permuted among the T cells of each section, keeping the per-section
    TCR-cell count. With --depth-strata k, the permutation is within section x k total-count bins
    of the T cells, so TCR-bearing cells are compared with T cells of the same transcript depth. --perms draws give a null mean, a 95% interval and a two-sided permutation p.
  * Patient-balanced summary:
    - the equal-weight mean of patient deltas over patients with >= --min-tcr-cells TCR cells;
    - its null comes from the same permutation index averaged over patients;
    - plus a leave-one-patient-out range and the pooled value. The pooled value is labelled as
      weighted by patient size (p9 dominates) and is not used for claims.

Provenance. The boundaries' config.json must name the same niches folder (realpath and sha256
of niches.tsv.gz) as --niches, and the niche column must match niches.tsv.gz cell by cell.
Otherwise the run stops.

Outputs in --out:
  b2_universe.tsv, b2_tiers.tsv, b2_observations.parquet/.tsv, b2_cells.parquet (all niche-labelled
  cells of eligible sections, with tier flags), b2_clonotypes.tsv, b2_niche_by_patient.tsv,
  b2_feature_by_patient.tsv, b2_balanced.tsv, b2_section_summary.tsv, provenance.json
"""
import argparse
import hashlib
import json
import os
import time

import numpy as np
import pandas as pd

TIERS = ("all_chain", "TRB", "strict_TRB")
FEATURES = {  # binary boundary features of a cell: name -> (column, function, applicable)
    "nni_boundary": ("nni_boundary", lambda c: c.astype(bool)),
    "tmo_inside": ("tmo_region", lambda c: c == "Inside"),
    "tmo_inside_or_border": ("tmo_region", lambda c: c.isin(["Inside", "Border"])),
    "tni_tumour_compartment": ("tni_compartment", lambda c: c == "tumour"),
    "tni_interface_flag": ("tni_interface", lambda c: c.astype(bool)),
}


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def perm_counts(codes, k, n_codes, perms, rng, chunk=200):
    """Null counts per code when k of the cells (codes) are drawn without replacement, perms times."""
    out = np.zeros((perms, n_codes), np.int32)
    if k == 0 or len(codes) == 0:
        return out
    for s in range(0, perms, chunk):
        b = min(chunk, perms - s)
        pick = np.argpartition(rng.random((b, len(codes))), k - 1, axis=1)[:, :k]
        cc = codes[pick]
        for i in range(b):
            out[s + i] = np.bincount(cc[i], minlength=n_codes)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--standard", required=True)
    ap.add_argument("--niches", required=True)
    ap.add_argument("--names", default=None)
    ap.add_argument("--boundaries", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--perms", type=int, default=1000)
    ap.add_argument("--min-tcr-cells", type=int, default=20, help="patients with fewer TCR cells (per tier) are listed, not summarised")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--depth-strata", type=int, default=0,
                    help="> 0: permute TCR labels within section x quantile bin (this many) of the T cells' total counts, "
                         "so the null keeps the detection-depth distribution of TCR-bearing cells")
    args = ap.parse_args()
    import anndata as ad
    t0 = time.time()
    rng = np.random.default_rng(args.seed)
    os.makedirs(args.out, exist_ok=True)

    # provenance
    npath = os.path.join(args.niches, "niches.tsv.gz")
    bcfg = json.load(open(os.path.join(args.boundaries, "config.json")))
    nsha = sha256(npath)
    prov = dict(niches=os.path.realpath(args.niches), niches_sha256=nsha, boundaries=os.path.realpath(args.boundaries),
                boundaries_niches=bcfg.get("niches_realpath"), boundaries_niches_sha256=bcfg.get("niches_sha256"),
                standard=os.path.realpath(args.standard))
    if bcfg.get("niches_sha256") != nsha:
        raise SystemExit(f"boundaries were built from another niche run: {bcfg.get('niches_realpath')} vs {prov['niches']}")
    nic = pd.read_csv(npath, sep="\t", dtype={"unit_key": str}).set_index("unit_key")["niche"]
    comp = pd.read_csv(os.path.join(args.niches, "niche_composition.tsv"), sep="\t").set_index("niche")
    genes = pd.read_csv(os.path.join(args.niches, "niche_genes.tsv"), sep="\t")
    top = genes.groupby("niche")["gene"].apply(lambda g: ",".join(list(g)[:10]))
    names = {}
    if args.names:
        nm = pd.read_csv(args.names, sep="\t", comment="#", dtype={"niche": int})
        names = dict(zip(nm["niche"], nm["name"]))
    niches = sorted(int(x) for x in nic.unique())

    secs = sorted(d for d in os.listdir(args.standard) if os.path.exists(os.path.join(args.standard, d, "manifest.json")))
    uni, obs_rows, cell_rows = [], [], []
    for s in secs:
        man = json.load(open(os.path.join(args.standard, s, "manifest.json")))
        pat = str(man["patient"])
        valid = man["tcr"].get("valid_probes") or []
        strict = man["tcr"].get("strict_probes") or []
        vchain = [v.rsplit("_", 1)[-1] for v in valid]
        elig = dict(all_chain=len(valid) > 0, TRB=("TRB" in vchain),
                    strict_TRB=any(v.endswith("_TRB") for v in strict))
        bpath = os.path.join(args.boundaries, s, "boundaries.parquet")
        B = pd.read_parquet(bpath) if os.path.exists(bpath) else None
        T = pd.read_parquet(os.path.join(args.standard, s, "tcr_observations.parquet"))
        u = dict(section=s, patient=pat, valid_probes=len(valid), valid_TRA=vchain.count("TRA"), valid_TRB=vchain.count("TRB"),
                 strict_TRB_probes=sum(v.endswith("_TRB") for v in strict), has_boundaries=B is not None)
        if B is None:
            for t in TIERS:
                u[f"{t}_status"] = "ineligible: no boundaries/niches"
            uni.append(u); continue
        mism = (B.set_index("unit_key")["niche"] != nic.reindex(B["unit_key"]).to_numpy()).sum()
        if mism:
            raise SystemExit(f"{s}: {mism} cells have a different niche in boundaries and niches.tsv.gz")
        V = T[T["tcr_bearing_cell"]].copy() if len(T) else T
        V["tier_all_chain"] = True if len(V) else []
        if len(V):
            V["tier_TRB"] = V["chain"] == "TRB"
            V["tier_strict_TRB"] = (V["chain"] == "TRB") & V["strict_cell"]
        isT = (B["cell_type"] == "T").to_numpy()
        u["n_cells_with_niche"] = len(B); u["n_T_cells"] = int(isT.sum())
        cflag = {}
        for t in TIERS:
            keys = set(V.loc[V[f"tier_{t}"], "unit_key"]) if len(V) else set()
            cflag[t] = B["unit_key"].isin(keys).to_numpy()
            n_t = int(cflag[t].sum())
            u[f"{t}_tcr_cells"] = n_t
            u[f"{t}_status"] = ("eligible_detected" if n_t else "eligible_zero_detected") if elig[t] else \
                "ineligible: no own probe valid for this tier"
            u[f"{t}_eligible"] = elig[t]
            if (cflag[t] & ~isT).any():
                raise SystemExit(f"{s}: TCR-bearing cells outside the T cluster")
        uni.append(u)
        Cc = B[["unit_key", "section", "cell_type", "niche", "nni_boundary", "tmo_region", "tni_compartment", "tni_interface"]].copy()
        Cc["patient"] = pat
        eo = ad.read_h5ad(os.path.join(args.standard, s, "expression.h5ad"), backed="r").obs
        Cc["total_counts"] = eo["total_counts"].reindex(B["unit_key"]).to_numpy() if "total_counts" in eo else np.nan
        Cc["stratum"] = 0
        if args.depth_strata > 0 and isT.sum() >= args.depth_strata:
            Cc.loc[isT, "stratum"] = pd.qcut(Cc.loc[isT, "total_counts"].rank(method="first"), args.depth_strata, labels=False).to_numpy()
        for t in TIERS:
            Cc[f"tcr_{t}"] = cflag[t]; Cc[f"eligible_{t}"] = elig[t]
        cell_rows.append(Cc)
        if not len(V):
            continue
        shells = {}
        for scheme in ("physical", "graph"):
            f = os.path.join(args.standard, s, f"shells_{scheme}.h5ad")
            shells[scheme] = set(ad.read_h5ad(f, backed="r").obs["focal_key"]) if os.path.exists(f) else set()
        V = V.merge(B.drop(columns=["unit_id", "section", "x_um", "y_um", "cell_type"]), on="unit_key", how="left")
        V["niche_name"] = V["niche"].map(lambda c: names.get(int(c), f"niche {int(c)}") if pd.notna(c) else "")
        V["niche_top_genes"] = V["niche"].map(lambda c: top.get(int(c), "") if pd.notna(c) else "")
        for ct in [c for c in comp.columns if c != "n_cells"]:
            V[f"niche_mean_count_{ct}"] = V["niche"].map(lambda c: comp.loc[int(c), ct] if pd.notna(c) else np.nan)
        V["shell_physical"] = V["unit_key"].isin(shells["physical"])
        V["shell_graph"] = V["unit_key"].isin(shells["graph"])
        V["has_niche"] = V["niche"].notna()
        V["has_nni_distance"] = V["nni_boundary_distance_um"].notna()
        V["has_tmo_outline"] = V["tmo_region"].notna() & (V["tmo_structure"] != "no_outline")
        V["has_tni"] = V["tni_signed_distance_um"].notna()
        V["complete_core"] = V["shell_physical"] & V["shell_graph"] & V["has_niche"] & V["has_nni_distance"]
        V["pairing_status"] = "unpaired: one chain per probe; TRA+TRB in one cell = co-detection"
        obs_rows.append(V)
    U = pd.DataFrame(uni)
    U.to_csv(os.path.join(args.out, "b2_universe.tsv"), sep="\t", index=False)
    O = pd.concat(obs_rows, ignore_index=True)
    O.to_parquet(os.path.join(args.out, "b2_observations.parquet"), index=False)
    O.to_csv(os.path.join(args.out, "b2_observations.tsv"), sep="\t", index=False, float_format="%.4g")
    C = pd.concat(cell_rows, ignore_index=True)
    C.to_parquet(os.path.join(args.out, "b2_cells.parquet"), index=False)

    # tier summaries with coverage
    tiers = []
    for t in TIERS:
        o = O[O[f"tier_{t}"]]
        cells = o.drop_duplicates("unit_key")
        both = o.groupby("unit_key")["chain"].nunique()
        el = U[U.get(f"{t}_eligible", False) == True]  # noqa: E712
        tiers.append(dict(
            tier=t, observations=len(o), tcr_cells=len(cells), clonotype_labels=o["clonotype_id"].nunique(),
            labels_TRA=o.loc[o["chain"] == "TRA", "clonotype_id"].nunique(), labels_TRB=o.loc[o["chain"] == "TRB", "clonotype_id"].nunique(),
            cells_TRA_and_TRB_codetected=int((both > 1).sum()),
            patients_with_cells=cells["patient"].nunique(), patients_eligible=el["patient"].nunique(),
            sections_with_cells=cells["section"].nunique(), sections_eligible=len(el),
            sections_eligible_zero_detected=int((el[f"{t}_status"] == "eligible_zero_detected").sum()),
            sections_ineligible=int((~U.get(f"{t}_eligible", pd.Series(False, index=U.index)).fillna(False).astype(bool)).sum()),
            patients=",".join(sorted(cells["patient"].astype(str).unique(), key=int)),
            sections=",".join(sorted(cells["section"].unique())),
            largest_patient_share=float(cells["patient"].value_counts(normalize=True).max()) if len(cells) else np.nan,
            largest_patient=str(cells["patient"].value_counts().idxmax()) if len(cells) else ""))
    TT = pd.DataFrame(tiers)
    TT.to_csv(os.path.join(args.out, "b2_tiers.tsv"), sep="\t", index=False, float_format="%.4f")

    # clonotypes (patient-scoped, chain-level), per tier membership
    def clo(g):
        return pd.Series(dict(
            patient=g["patient"].iat[0], chain=g["chain"].iat[0], cdr3_aa=g["cdr3_aa"].iat[0],
            in_TRB=bool(g["tier_TRB"].any()), in_strict_TRB=bool(g["tier_strict_TRB"].any()),
            n_observations=len(g), n_cells=g["unit_key"].nunique(), n_sections=g["section"].nunique(),
            sections=",".join(sorted(g["section"].unique())),
            niche_counts=";".join(f"{k}:{v}" for k, v in g["niche_name"].value_counts().items()),
            frac_nni_boundary=float(g["nni_boundary"].mean()),
            tmo_region_counts=";".join(f"{k}:{v}" for k, v in g["tmo_region"].value_counts().items()),
            frac_tni_tumour=float((g["tni_compartment"] == "tumour").mean()),
            frac_tni_interface_flag=float(g["tni_interface"].mean())))
    O.groupby("clonotype_id").apply(clo).reset_index().to_csv(os.path.join(args.out, "b2_clonotypes.tsv"), sep="\t",
                                                               index=False, float_format="%.4g")

    # within-patient enrichment with a within-section permutation null
    code = {k: i for i, k in enumerate(niches)}
    feats = list(FEATURES)
    nrows, frows, null_store = [], [], {}
    for t in TIERS:
        Ct = C[C[f"eligible_{t}"] & (C["cell_type"] == "T")]
        for p, cp in Ct.groupby("patient"):
            k_tot = int(cp[f"tcr_{t}"].sum())
            # per section: draw k_s of the section's T cells
            nullN = np.zeros((args.perms, len(niches)))
            nullF = np.zeros((args.perms, len(feats)))
            fmat = np.c_[[FEATURES[f][1](cp[FEATURES[f][0]]).to_numpy() for f in feats]].T.astype(np.int8)
            for (s, _st), cs in cp.groupby(["section", "stratum"]):
                ks = int(cs[f"tcr_{t}"].sum())
                if not ks:
                    continue
                cod = cs["niche"].map(code).to_numpy()
                nullN += perm_counts(cod, ks, len(niches), args.perms, rng)
                # features: draw again on the same RNG with row indices, then sum the binary columns
                idx = np.arange(len(cs))
                fm = fmat[cp.index.get_indexer(cs.index)]
                for f_i in range(len(feats)):
                    nullF[:, f_i] += perm_counts(np.where(fm[:, f_i] == 1, 1, 0).astype(int), ks, 2, args.perms, rng)[:, 1]
                del idx
            obsN = np.bincount(cp.loc[cp[f"tcr_{t}"], "niche"].map(code).to_numpy(), minlength=len(niches))
            allN = np.bincount(cp["niche"].map(code).to_numpy(), minlength=len(niches))
            obsF = fmat[cp[f"tcr_{t}"].to_numpy()].sum(0)
            allF = fmat.sum(0)
            null_store[(t, p)] = (k_tot, nullN / max(k_tot, 1), nullF / max(k_tot, 1))
            for j, k in enumerate(niches):
                fr_tcr, fr_T = obsN[j] / k_tot if k_tot else np.nan, allN[j] / len(cp)
                nl = nullN[:, j] / k_tot if k_tot else np.full(args.perms, np.nan)
                mu = float(np.mean(nl)) if k_tot else np.nan
                pv = float((1 + np.sum(np.abs(nl - mu) >= abs(fr_tcr - mu) - 1e-12)) / (args.perms + 1)) if k_tot else np.nan
                nrows.append(dict(tier=t, patient=p, niche=k, name=names.get(k, f"niche {k}"), n_T_cells=int(allN[j]),
                                  T_cells_patient=len(cp), n_TCR_cells=int(obsN[j]), tcr_cells_patient=k_tot,
                                  frac_T=fr_T, frac_TCR=fr_tcr, delta=fr_tcr - fr_T if k_tot else np.nan,
                                  ratio=fr_tcr / fr_T if (k_tot and fr_T > 0) else np.nan,
                                  null_mean=mu, null_lo=float(np.quantile(nl, 0.025)) if k_tot else np.nan,
                                  null_hi=float(np.quantile(nl, 0.975)) if k_tot else np.nan, p_perm=pv,
                                  reportable=k_tot >= args.min_tcr_cells))
            for j, f in enumerate(feats):
                fr_tcr, fr_T = obsF[j] / k_tot if k_tot else np.nan, allF[j] / len(cp)
                nl = nullF[:, j] / k_tot if k_tot else np.full(args.perms, np.nan)
                mu = float(np.mean(nl)) if k_tot else np.nan
                pv = float((1 + np.sum(np.abs(nl - mu) >= abs(fr_tcr - mu) - 1e-12)) / (args.perms + 1)) if k_tot else np.nan
                frows.append(dict(tier=t, patient=p, feature=f, T_cells_patient=len(cp), tcr_cells_patient=k_tot,
                                  frac_T=fr_T, frac_TCR=fr_tcr, delta=fr_tcr - fr_T if k_tot else np.nan,
                                  null_mean=mu, null_lo=float(np.quantile(nl, 0.025)) if k_tot else np.nan,
                                  null_hi=float(np.quantile(nl, 0.975)) if k_tot else np.nan, p_perm=pv,
                                  reportable=k_tot >= args.min_tcr_cells))
    NP, FP = pd.DataFrame(nrows), pd.DataFrame(frows)
    for D in (NP, FP):
        D["q_bh_within_tier"] = np.nan
        for t in TIERS:
            m = (D["tier"] == t) & D["reportable"] & D["p_perm"].notna()
            pv = D.loc[m, "p_perm"].to_numpy()
            if len(pv):
                o_ = np.argsort(pv); q = pv[o_] * len(pv) / np.arange(1, len(pv) + 1)
                q = np.minimum.accumulate(q[::-1])[::-1]; qq = np.empty_like(q); qq[o_] = np.minimum(q, 1)
                D.loc[m, "q_bh_within_tier"] = qq
    NP.to_csv(os.path.join(args.out, "b2_niche_by_patient.tsv"), sep="\t", index=False, float_format="%.4g")
    FP.to_csv(os.path.join(args.out, "b2_feature_by_patient.tsv"), sep="\t", index=False, float_format="%.4g")

    # patient-balanced summary: equal-weight mean of patient deltas, joint permutation null, LOPO
    bal = []
    for t in TIERS:
        pats = sorted({p for (tt, p), v in null_store.items() if tt == t and v[0] >= args.min_tcr_cells}, key=int)
        for kind, D, items, col in (("niche", NP, niches, "niche"), ("feature", FP, feats, "feature")):
            for j, it in enumerate(items):
                d = D[(D["tier"] == t) & (D[col] == it) & D["patient"].isin(pats)].set_index("patient").reindex(pats)
                if not len(pats):
                    continue
                deltas = d["delta"].to_numpy()
                nulls = np.stack([(null_store[(t, p)][1 if kind == "niche" else 2][:, j] - d.loc[p, "frac_T"]) for p in pats])
                obs_b = float(np.nanmean(deltas))
                nb = np.nanmean(nulls, axis=0)
                mu = float(nb.mean())
                pv = float((1 + np.sum(np.abs(nb - mu) >= abs(obs_b - mu) - 1e-12)) / (args.perms + 1))
                lopo = [float(np.nanmean(np.delete(deltas, i))) for i in range(len(pats))] if len(pats) > 1 else [np.nan]
                pooled = D[(D["tier"] == t) & (D[col] == it)]
                pool_tcr = (pooled["frac_TCR"] * pooled["tcr_cells_patient"]).sum() / max(pooled["tcr_cells_patient"].sum(), 1)
                pool_T = (pooled["frac_T"] * pooled["T_cells_patient"]).sum() / max(pooled["T_cells_patient"].sum(), 1)
                bal.append(dict(tier=t, kind=kind, item=it, name=names.get(it, str(it)) if kind == "niche" else it,
                                patients=",".join(pats), n_patients=len(pats),
                                patients_delta_gt0=int((deltas > 0).sum()), patients_delta_lt0=int((deltas < 0).sum()),
                                patients_p_lt_0_05=int((d["p_perm"] < 0.05).sum()),
                                balanced_mean_delta=obs_b, balanced_null_lo=float(np.quantile(nb, 0.025)),
                                balanced_null_hi=float(np.quantile(nb, 0.975)), balanced_p_perm=pv,
                                lopo_min=float(np.nanmin(lopo)), lopo_max=float(np.nanmax(lopo)),
                                pooled_delta_size_weighted=float(pool_tcr - pool_T),
                                note="pooled = weighted by patient size (p9-dominated); not for claims"))
    BAL = pd.DataFrame(bal)
    BAL.to_csv(os.path.join(args.out, "b2_balanced.tsv"), sep="\t", index=False, float_format="%.4g")

    # per-section descriptive summary (TCR-bearing cells)
    cells = O.drop_duplicates("unit_key")
    SS = cells.groupby("section").agg(patient=("patient", "first"), tcr_cells=("unit_key", "size"),
                                      TRB_cells=("tier_TRB", "sum"), strict_TRB_cells=("tier_strict_TRB", "sum"),
                                      complete_core=("complete_core", "sum"), nni_boundary=("nni_boundary", "sum"),
                                      tmo_inside_excl_border=("tmo_region", lambda r: int((r == "Inside").sum())),
                                      tmo_border=("tmo_region", lambda r: int((r == "Border").sum())),
                                      tni_tumour=("tni_compartment", lambda r: int((r == "tumour").sum())),
                                      tni_interface_flag=("tni_interface", "sum"), has_tni=("has_tni", "sum"),
                                      tni_distance_zero=("tni_signed_distance_um", lambda r: int((r == 0).sum()))).reset_index()
    SS.to_csv(os.path.join(args.out, "b2_section_summary.tsv"), sep="\t", index=False)
    prov.update(perms=args.perms, seed=args.seed, depth_strata=args.depth_strata, min_tcr_cells=args.min_tcr_cells, created=time.strftime("%Y-%m-%dT%H:%M:%S"))
    json.dump(prov, open(os.path.join(args.out, "provenance.json"), "w"), indent=1)
    with pd.option_context("display.width", 250, "display.max_columns", 30, "display.max_colwidth", 60):
        print(U.to_string(index=False)); print(); print(TT.drop(columns=["sections"]).to_string(index=False)); print()
        print(BAL[BAL["tier"] == "TRB"].drop(columns=["patients", "note"]).round(4).to_string(index=False))
    print(f"done in {time.time() - t0:.0f} s -> {args.out}")


if __name__ == "__main__":
    main()
