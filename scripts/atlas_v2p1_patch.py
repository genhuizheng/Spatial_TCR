#!/usr/bin/env python3
"""Atlas v2.1 patch release: metadata, provenance and coverage corrections on top of the validated v2 release.

No observation is added or removed; no TCR call, expression matrix, shell file, niche or boundary value is recomputed.
The base release (--base, default outputs/atlas_v2/20261208_202033_1204959) is read, never changed. Every base column keeps
its values, except the v2 annotation / display columns that this patch corrects (listed in config.json
"columns_changed"; checked by atlas_v2p1_validate.py Y08).

What the patch adds or corrects (each item -> table / columns):
  legacy tier       atlas_legacy_tiers.tsv; tier_primary_scope, tier_primary_estimand, tier_primary_purpose; the
                    compatibility row "primary evidence tier" -> not_comparable (legacy v1 analysis flag)
  evidence fields   atlas_evidence_fields.tsv: per group x evidence kind: columns, rows with a value, provenance, meaning of
                    missing (no score, no cutoff)
  normalisation     atlas_normalisation_manifest.tsv: per section x scheme, the denominator identified numerically from the
                    stored layers (sampled shell rows: lognorm recomputed with each candidate denominator), zero-total rows,
                    and the corrected text for the v1 metadata that misstated it (v1 atlas_platforms "normalisation",
                    compatibility row "shell lognorm expression"); the source h5ad files are not rewritten
  shell coverage    atlas_shell_coverage.tsv (group x scheme x shell: rows, empty, partial, n_units, theoretical area,
                    coverage, gene total), atlas_shell_coverage_summary.tsv (group x v1/v2 rows: A availability, reasons)
  author-first B1   author_niche (+ _status), author_spatial_domain (+ _source), author_histology (+ _source),
                    author_cell_type_label (v1 column author_cell_type keeps the SCP RCTD type, unchanged), author_cell_state,
                    author_deconvolution (+ _weight), author_specimen_annotation,
                    derived_niche (+ _uid), project_histology_group, project_cell_type; display rule without author_niche
                    fill-in; GSE238071 Tumor / Infiltrating / LeadingEdge / Necrosis is our grouping of the authors' IVY
                    labels (sptcr_to_standard.IVY_GROUP), so it is project_histology_group, not an author domain
  niche provenance  atlas_niche_provenance.tsv (group x niche: K, method, K-rule status, LOPO / LOSO ARI, patients supporting,
                    one-patient flag, coherence, gene reproducibility, provisional + reason, author-label support over all
                    units of the niche); index niche_provisional, niche_provisional_reason, niche_patients_supporting
  B2                atlas_boundary_definitions.tsv (type, source, method, resolution, author / inferred, region exists,
                    distance computable, limits), atlas_b2_coverage.tsv (observation and unit level, missing by reason),
                    atlas_b2_historical.tsv (inferential B2 runs: reference population, eligibility, status)
  SPTCR             sptcr_* reconciliation tables (scripts/sptcr_reconcile.py, --sptcr-qc) copied in; index
                    composition_missing_reason, count_definition_note; visium_* duplicated-marker tables copied in,
                    corrected composition in atlas_composition_corrections.tsv.gz, index composition_known_issue (stored
                    composition kept: it is the input of the niches / B2 runs, and B1 is not re-run here)
"""
import argparse
import glob
import json
import os
import shutil
import subprocess
import sys
import time

import anndata as ad
import h5py
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import atlas_build as AB  # noqa: E402

BASE = "outputs/atlas_v2/20261208_202033_1204959"
DISPLAY_ORDER = ["author_niche", "author_spatial_domain", "author_histology", "author_cell_type_label", "author_deconvolution",
                 "derived_niche", "project_cell_type"]
ALLOWED_CHANGES = ["atlas_version", "author_domain", "author_domain_type", "author_cell_type_track", "author_niche_status",
                   "display_annotation", "display_annotation_track", "display_annotation_rule"]

# K-rule outcome per dataset (METHODS §6.2 table; the rule was fixed before the GSE328481 scan, job 1199167)
K_RULE = {"GSE300147": ("passes (E2 re-estimate, LOPO-min 0.805 for K = 8)", "leave-one-patient-out"),
          "GSE328481": ("passes", "leave-one-patient-out"),
          "GSE179572": ("fallback: no K passed; highest LOPO mean", "leave-one-patient-out"),
          "GSE238071": ("fallback: no K passed; highest LOPO mean", "leave-one-patient-out"),
          "SCP1348:DAB-RCC": ("passes (leave-one-section-out)", "leave-one-section-out (pucks of one patient)"),
          "SCP1348:CHY-MEL": ("passes (leave-one-section-out)", "leave-one-section-out (pucks of one patient)")}

TIER_PURPOSE = {
    "GSE300147": ("TRB in our T cluster (own-patient valid TRB probe on a T-cluster cell)", "E2 B2 primary tested tier (tier_TRB)"),
    "GSE328481": ("TRB call on an author Tcell bin (TACCO anno = Tcell)", "Stereo B2 primary tested tier (TRB_T)"),
    "GSE179572": ("productive TRB on a spot with >= 1 CD3/CD2/CD247 UMI (our 1-UMI marker gate, ref_T)", "Visium B2 primary tested tier (TRB_T)"),
    "GSE238071": ("productive TRB, UMI >= 2, on a spot with >= 1 CD3/CD2/CD247 UMI (our 1-UMI marker gate, ref_T)", "SPTCR B2 primary tested tier (TRB_T)"),
    "SCP1348": ("productive TRB on a bead whose author RCTD top type is a T class (E1)", "Slide-TCR B2 descriptive primary tier"),
}


def txt(s):
    return AB.txt(s)


def find_key(d, keys):
    if isinstance(d, dict):
        for k, v in d.items():
            if k in keys:
                return v
            r = find_key(v, keys)
            if r is not None:
                return r
    elif isinstance(d, list):
        for v in d:
            r = find_key(v, keys)
            if r is not None:
                return r
    return None


def git(root):
    return subprocess.run(["git", "-C", root, "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()


def h5obs(path, cols):
    with h5py.File(path, "r") as h:
        o = h["obs"]; idx = o.attrs.get("_index", "_index")
        def col(c):
            x = o[c]
            if isinstance(x, h5py.Group):
                cats = np.array([v.decode() if isinstance(v, bytes) else str(v) for v in x["categories"][()]], dtype=object)
                codes = x["codes"][()]
                return np.where(codes >= 0, cats[np.clip(codes, 0, None)], None)
            v = x[()]
            return np.array([y.decode() if isinstance(y, bytes) else y for y in v], dtype=object) if v.dtype.kind in "SO" else v
        D = pd.DataFrame({c: col(c) for c in cols if c in o})
        D.index = [v.decode() if isinstance(v, bytes) else str(v) for v in o[idx][()]]
    return D


def csr_rows(h, key, rows):
    X = h[key]
    if isinstance(X, h5py.Dataset):
        return np.asarray(X[np.sort(rows)], dtype=float)
    ip = X["indptr"]; n = int(X.attrs["shape"][1]); out = np.zeros((len(rows), n))
    for k, r in enumerate(rows):
        a, b = int(ip[r]), int(ip[r + 1])
        out[k, X["indices"][a:b]] = X["data"][a:b]
    return out


# ------------------------------------------------------------------ normalisation manifest
def normalisation(root, groups_sections, rng, n_rows=40):
    rows = []
    for grp, ds, std, secs, extdir in groups_sections:
        for sec in secs:
            for scheme in ("physical", "graph"):
                files = [os.path.join(root, std, sec, f"shells_{scheme}.h5ad")]
                if extdir and os.path.exists(os.path.join(root, extdir, sec, f"shells_{scheme}.h5ad")):
                    files.append(os.path.join(root, extdir, sec, f"shells_{scheme}.h5ad"))
                for f in files:
                    if not os.path.exists(f):
                        continue
                    with h5py.File(f, "r") as h:
                        v = h["var"]
                        fc = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in (v["feature_class"][()] if "feature_class" in v and isinstance(v["feature_class"], h5py.Dataset) else [])], dtype=object)
                        if "feature_class" in v and isinstance(v["feature_class"], h5py.Group):
                            cats = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in v["feature_class"]["categories"][()]], dtype=object)
                            fc = cats[v["feature_class"]["codes"][()]]
                        nf = int(h["X"].attrs["shape"][1]) if "shape" in h["X"].attrs else int(h["X"].shape[1])
                        if len(fc) == 0:
                            fc = np.array(["gene"] * nf, dtype=object)
                        names = v["feature_name"] if "feature_name" in v else v[v.attrs.get("_index", "_index")]
                        if isinstance(names, h5py.Group):
                            cats = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in names["categories"][()]], dtype=object)
                            nm = cats[names["codes"][()]]
                        else:
                            nm = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in names[()]], dtype=object)
                        tr = pd.Series(nm).astype(str).str.match(r"^TR[ABDG][VDJC]").to_numpy()
                        nrow = int(h["X"].attrs["shape"][0]) if "shape" in h["X"].attrs else int(h["X"].shape[0])
                        gc = h["obs"]["gene_counts"][()]
                        zero = np.where(gc == 0)[0]
                        pick = np.unique(np.r_[rng.choice(nrow, size=min(n_rows, nrow), replace=False), zero[:2]]).astype(int)
                        R = csr_rows(h, "X", pick); L = csr_rows(h, "layers/lognorm", pick)
                        zero = zero[np.isin(zero, pick)]
                    cands = {"gene_class_features": fc == "gene", "all_features": np.ones(nf, bool),
                             "all_features_without_TR": ~tr, "gene_class_without_TR": (fc == "gene") & ~tr}
                    diffs = {}
                    for k, m in cands.items():
                        tot = R[:, m].sum(axis=1)
                        sc = np.divide(1e4, tot, out=np.zeros_like(tot, dtype=float), where=tot > 0)
                        diffs[k] = float(np.max(np.abs(np.log1p(R * sc[:, None]) - L))) if len(pick) else np.nan
                    best = min(diffs, key=lambda k: diffs[k])
                    match = [k for k in cands if diffs[k] < 1e-3]
                    gc_ok = float(np.max(np.abs(R[:, cands[best]].sum(axis=1) - gc[np.sort(pick)]))) if len(pick) else np.nan
                    zl = L[np.isin(np.sort(pick), zero)]
                    rows.append(dict(atlas_group=grp, dataset=ds, section=sec, scheme=scheme, file=os.path.relpath(f, root),
                                     n_features=nf, n_gene_class=int((fc == "gene").sum()), n_TR_features=int(tr.sum()),
                                     n_TR_in_gene_class=int((tr & (fc == "gene")).sum()), rows_checked=len(pick),
                                     TR_counts_in_checked_rows=float(R[:, tr].sum()),
                                     **{f"maxdiff_{k}": v for k, v in diffs.items()}, denominator_identified=best,
                                     candidates_matching="|".join(match),
                                     TR_inclusion_proven=("all_features" in match and "all_features_without_TR" not in match) or
                                                         ("gene_class_features" in match and "gene_class_without_TR" not in match and (tr & (fc == "gene")).any()),
                                     denominator_matches=bool(diffs[best] < 1e-3), gene_counts_equal_denominator_total=bool(gc_ok < 0.5),
                                     zero_total_rows=int((gc == 0).sum()), zero_total_rows_stored_lognorm_all_zero=bool((zl == 0).all()) if len(zl) else None))
        print("normalisation", grp, flush=True)
    return pd.DataFrame(rows)


# ------------------------------------------------------------------ shell coverage
def shell_coverage(root, I, U):
    rows = []
    cols = ["focal_key", "shell", "n_cells", "coverage", "area_um2", "gene_counts", "r_outer_um"]
    for grp, scheme in [(g, s) for g in sorted(U["atlas_group"].unique()) for s in ("physical", "graph")]:
        D = U[U["atlas_group"] == grp]
        parts = []
        for f, Df in D.groupby(f"shell_{scheme}_file"):
            if not isinstance(f, str) or not f:
                continue
            o = h5obs(os.path.join(root, f), cols)
            o = o[o["focal_key"].astype(str).isin(set(Df["unit_key"].astype(str)))]
            o["in_atlas_v1"] = o["focal_key"].map(Df.set_index("unit_key")["in_atlas_v1"]).to_numpy()
            parts.append(o)
        if not parts:
            continue
        O = pd.concat(parts)
        O["shell"] = O["shell"].astype(int)
        for (sh, v1), g in O.groupby(["shell", "in_atlas_v1"]):
            rows.append(dict(atlas_group=grp, scheme=scheme, shell=sh, rows_from=("v1 units" if v1 else "v2-added units"), rows=len(g),
                             empty_shells=int((g["n_cells"] == 0).sum()),
                             partial_shells=int((g["coverage"].astype(float) < 1).sum()) if scheme == "physical" else None,
                             n_units_median=float(g["n_cells"].median()),
                             theoretical_area_um2_median=float(g["area_um2"].median()) if scheme == "physical" else None,
                             coverage_median=float(g["coverage"].astype(float).median()) if scheme == "physical" else None,
                             gene_total_median=float(g["gene_counts"].median()),
                             zero_gene_total_rows=int((g["gene_counts"] == 0).sum()),
                             r_outer_um_median=float(g["r_outer_um"].median()) if scheme == "physical" else None))
        print("shell coverage", grp, scheme, flush=True)
    S = pd.DataFrame(rows)
    summ = []
    for (grp, v1), D in U.groupby(["atlas_group", "in_atlas_v1"]):
        Io = I[(I["atlas_group"] == grp) & (I["in_atlas_v1"] == v1)]
        summ.append(dict(atlas_group=grp, rows_from=("v1" if v1 else "v2-added"), units=len(D), observations=len(Io),
                         units_with_expression=int(D["has_expression"].sum()), units_with_shell_physical=int(D["has_shell_physical"].sum()),
                         units_with_shell_graph=int(D["has_shell_graph"].sum()),
                         units_without_any_shell=int((~D["has_shell_physical"].astype(bool) & ~D["has_shell_graph"].astype(bool)).sum()),
                         physical_max_shell_min=float(D["shell_physical_max_shell"].min()), physical_max_shell_max=float(D["shell_physical_max_shell"].max()),
                         graph_max_shell_min=float(D["shell_graph_max_shell"].min()), graph_max_shell_max=float(D["shell_graph_max_shell"].max()),
                         missing_reason=("none: every unit has Shell 0 and outer shells" if D["has_shell_physical"].all() and D["has_shell_graph"].all()
                                         else "see units without shells")))
    return S, pd.DataFrame(summ)


# ------------------------------------------------------------------ niche provenance
def read_tsv(path, cols):
    if os.path.getsize(path) < 5:
        return pd.DataFrame(columns=cols)
    return pd.read_csv(path, sep="\t")


def niche_provenance(root, I, srcs, std_of, author_cols):
    rows = []
    for grp, D in I.groupby("atlas_group"):
        nd = os.path.join(root, srcs[(grp, "niches")])
        K = int(D["niche_K"].dropna().iloc[0])
        ks = pd.read_csv(os.path.join(nd, "k_scan.tsv"), sep="\t")
        kr = ks[ks["K"] == K].iloc[0] if (ks["K"] == K).any() else None
        nbp = pd.read_csv(os.path.join(nd, "niche_by_patient.tsv"), sep="\t").set_index("niche")
        coh = read_tsv(os.path.join(nd, "coherence.tsv"), ["niche", "mean_same_niche_neighbours"])
        rep = read_tsv(os.path.join(nd, "niche_gene_reproducibility.tsv"), ["niche", "pearson_vs_other_patients"])  # empty with one patient
        NI = pd.read_csv(os.path.join(nd, "niches.tsv.gz"), sep="\t")
        # author labels over all units of the niche (not only TCR units)
        lab = {}
        for c in author_cols.get(D["dataset"].iat[0], []):
            parts = []
            for s in NI["section"].astype(str).unique():
                o = h5obs(os.path.join(root, std_of[grp], s, "expression.h5ad"), [c])
                o.index = [f"{D['dataset'].iat[0]}:{s}:{u}" if not str(u).startswith(D["dataset"].iat[0]) else str(u) for u in o.index]
                parts.append(o[c])
            lab[c] = pd.concat(parts)
        patients = int(D["patients_in_group"].iat[0])
        rule, lopo_unit = K_RULE[grp]
        Dn = D[D["niche"].notna()].copy(); Dn["niche"] = pd.to_numeric(Dn["niche"]).astype(int)
        meta = Dn.drop_duplicates("niche").set_index("niche")
        for n in sorted(nbp.index):
            cnt = nbp.loc[n].astype(float); tot = cnt.sum()
            share = cnt / tot if tot else cnt
            sup = int((share >= 0.05).sum())
            m = meta.loc[n] if n in meta.index else None
            prov, why = False, []
            if rule.startswith("fallback"):
                prov = True; why.append("K rule not met (fallback K)")
            if share.max() >= 0.9:
                prov = True; why.append(f"one-patient niche ({share.idxmax()} {share.max():.2f})" if patients > 1 else "")
            if patients == 1:
                prov = True; why.append("single patient: stability is between pucks of one tumour, not across patients")
            d = dict(atlas_group=grp, dataset=D["dataset"].iat[0], niche=n, niche_uid=f"{grp}:K{K}:{n}", K=K,
                     niches_run=srcs[(grp, "niches")], method="KMeans on per-unit neighbourhood composition (scripts/xenium_niches.py; METHODS §6.2)",
                     composition_source=str(m["composition_source"]) if m is not None else "", k_rule=rule, stability_unit=lopo_unit,
                     lopo_ari_mean=float(kr["lopo_ari_mean"]) if kr is not None and "lopo_ari_mean" in kr else np.nan,
                     lopo_ari_min=float(kr["lopo_ari_min"]) if kr is not None and "lopo_ari_min" in kr else np.nan,
                     seed_ari=float(kr["ari_between_seeds"]) if kr is not None and "ari_between_seeds" in kr else np.nan,
                     units=int(tot), patients_in_group=patients, patients_supporting_ge5pct=sup,
                     top_patient=str(share.idxmax()), top_patient_share=float(share.max()), one_patient_niche=bool(share.max() >= 0.9),
                     coherence_median=float(coh.loc[coh["niche"] == n, "mean_same_niche_neighbours"].median()) if (coh["niche"] == n).any() else np.nan,
                     gene_reproducibility_median=float(rep.loc[rep["niche"] == n, "pearson_vs_other_patients"].median()) if (rep["niche"] == n).any() else np.nan,
                     niche_name=str(m["niche_name"]) if m is not None else "", niche_group=str(m["niche_group"]) if m is not None else "",
                     niche_compartment=str(m["niche_compartment"]) if m is not None else "",
                     name_source=("draft from the composition centroid (niche_names_carry.py); not reviewed" if "draft" in str(m["niche_name"] if m is not None else "")
                                  else "hand-assigned from composition centroid, top genes and author regions (names file; carried by unit overlap after a re-run where noted); no pathology review"),
                     provisional=prov, provisional_reason="; ".join([w for w in why if w]))
            for c, L in lab.items():
                u = NI.loc[NI["niche"] == n, "unit_key"].astype(str)
                v = L.reindex(u).astype(str)
                v = v[~v.isin(["", "nan", "None", "unassigned"])]
                if len(v):
                    vc = v.value_counts(normalize=True)
                    d[f"author_support_{c}"] = f"{vc.index[0]} {vc.iat[0]:.2f}" + (f"; {vc.index[1]} {vc.iat[1]:.2f}" if len(vc) > 1 else "")
            rows.append(d)
        print("niche provenance", grp, flush=True)
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", default="."); ap.add_argument("--base", default=BASE)
    ap.add_argument("--sptcr-qc", required=True, help="folder written by scripts/sptcr_reconcile.py")
    ap.add_argument("--out", required=True); ap.add_argument("--seed", type=int, default=11)
    ap.add_argument("--version", default="v2.1")
    ap.add_argument("--k-rule", action="append", help="<atlas_group>=<rule text> (overrides K_RULE, e.g. after a re-run)")
    a = ap.parse_args()
    root = os.path.abspath(a.root); base = os.path.join(root, a.base); out = os.path.join(root, a.out) if not os.path.isabs(a.out) else a.out
    os.makedirs(out, exist_ok=True); t0 = time.time(); rng = np.random.default_rng(a.seed); log = []
    for m in ("INVALID.txt", "SUPERSEDED.txt"):
        if os.path.exists(os.path.join(base, m)):
            raise SystemExit(f"{a.base} carries {m}")
    cfg = json.load(open(os.path.join(base, "config.json")))
    I = pd.read_parquet(os.path.join(base, "atlas_index.parquet"))
    U0 = pd.read_parquet(os.path.join(base, "atlas_units.parquet"))
    T = pd.read_parquet(os.path.join(base, "atlas_annotation_tracks.parquet"))
    n0, c0 = len(I), list(I.columns)
    src = pd.read_csv(os.path.join(base, "atlas_sources.tsv"), sep="\t")
    srcs = {(r.atlas_group, r.component): r.run for r in src.itertuples() if r.atlas_group != "ALL"}
    std_of = {g: srcs[(g, "standard")] for g in I["atlas_group"].unique()}
    ds = I["dataset"].astype(str)
    I["atlas_version"] = a.version
    for kv in (a.k_rule or []):
        g_, txt_ = kv.split("=", 1); K_RULE[g_] = (txt_, K_RULE[g_][1])

    # ---------------- legacy tier
    LT = []
    for grp, D in I.groupby("atlas_group"):
        d0 = D["dataset"].iat[0]
        est, purpose = TIER_PURPOSE["SCP1348" if d0 == "SCP1348" else d0]
        LT.append(dict(atlas_group=grp, dataset=d0, tier_primary_rule=";".join(sorted(txt(D["tier_primary_rule"]).unique())),
                       estimand=est, original_purpose=purpose, b2_run=srcs[(grp, "b2")], observations=len(D),
                       tier_primary_true=int(D["tier_primary"].astype(bool).sum()), tier_primary_true_v1_rows=int((D["tier_primary"].astype(bool) & D["in_atlas_v1"].astype(bool)).sum()),
                       tier_primary_true_v2_added_rows=int((D["tier_primary"].astype(bool) & ~D["in_atlas_v1"].astype(bool)).sum()),
                       included_with_tier_primary_false=int((~D["tier_primary"].astype(bool)).sum()),
                       used_for_v2_inclusion=False, comparable_across_groups=False,
                       status="Atlas v1 legacy analysis flag; values kept unchanged; not a confidence metric; never used for inclusion"))
    LT = pd.DataFrame(LT)
    est_map = LT.set_index("atlas_group")["estimand"]; pur_map = LT.set_index("atlas_group")["original_purpose"]
    I["tier_primary_scope"] = "atlas v1 legacy analysis flag (the B2 primary tier of that group's v1 analysis); not a confidence metric; not used for v2 inclusion"
    I["tier_primary_estimand"] = I["atlas_group"].map(est_map)
    I["tier_primary_purpose"] = I["atlas_group"].map(pur_map)

    # ---------------- SPTCR reconciliation -> composition_missing_reason, count note
    qc = os.path.join(root, a.sptcr_qc)
    SPm = pd.read_csv(os.path.join(qc, "sptcr_composition_missing_spots.tsv"), sep="\t")
    reason = SPm.set_index("unit_key")["classification"]
    I["composition_missing_reason"] = None
    nocomp = ~I["has_composition"].astype(bool)
    sp = nocomp & (ds == "GSE238071")
    I.loc[sp, "composition_missing_reason"] = I.loc[sp, "unit_key"].map(reason).fillna("unexplained: spot not in the reconciliation table").to_numpy()
    xe = nocomp & (ds == "GSE300147")
    I.loc[xe, "composition_missing_reason"] = ("measured but unavailable after processing: project cell label '" + txt(I.loc[xe, "cell_type"]) +
                                               "' is not in the B1 class map, so the unit has no B1 features")
    other = nocomp & I["composition_missing_reason"].isna()
    I.loc[other, "composition_missing_reason"] = "unit has no B1 features in the niches run"
    # duplicated marker symbol (RGS5): stored composition kept (input of the niches / B2 runs); corrected values as a table
    DI = pd.read_csv(os.path.join(qc, "visium_composition_dupfix_impact.tsv"), sep="\t")
    dfp = os.path.join(qc, "visium_composition_dupfix_spots.tsv.gz")
    DF = pd.read_csv(dfp, sep="\t") if os.path.getsize(dfp) > 30 else pd.DataFrame(columns=["unit_key", "max_abs_comp_diff", "dominant_stored", "dominant_fixed"])
    I["composition_known_issue"] = None
    for dsn, g in DI.groupby("dataset"):
        if g["spots_comp_changed"].sum() == 0:
            continue
        m = ds == dsn
        dmax = I.loc[m, "unit_key"].map(DF.set_index("unit_key")["max_abs_comp_diff"]).fillna(0.0)
        dfix = I.loc[m, "unit_key"].map(DF.set_index("unit_key")["dominant_fixed"])
        sym = ",".join(sorted(set(",".join(g["duplicated_marker_symbols"].dropna()).split(",")) - {""}))
        note = ("stored marker scores use the second of two 10x features named " + sym + " (symbol -> last feature); "
                "stored composition kept because the niches / B2 runs used it; corrected values in atlas_composition_corrections.tsv.gz; "
                "this unit: max |comp change| = " + dmax.map(lambda v: f"{v:.4f}") +
                np.where(dfix.notna() & (dfix.astype(str) != I.loc[m, "cell_type"].astype(str)), "; dominant class changes to " + dfix.astype(str), ""))
        hit = ((dmax > 1e-6) | (dfix.notna() & (dfix.astype(str) != I.loc[m, "cell_type"].astype(str)))).to_numpy()
        I.loc[m[m].index[hit], "composition_known_issue"] = note.to_numpy()[hit]
        log.append(("composition_known_issue", dsn, "", f"{int(hit.sum())} observations flagged"))
    UR = pd.read_csv(os.path.join(qc, "sptcr_umi_reconciliation.tsv"), sep="\t")
    I["count_definition_note"] = None
    I.loc[ds == "GSE238071", "count_definition_note"] = (
        "count = max of the authors' processed spot_TCR expression over repeated rows of one (spot, CDR3 aa); processed rows are "
        "preprocessLD neighbourhood sums (CDR3s within OSA distance <= 3; port reproduces every processed row of UKF334_T), so "
        "one raw UMI can enter several rows and several CDR3 labels; see sptcr_umi_reconciliation.tsv. Not a raw UMI count; "
        "sums over CDR3s of a spot count raw UMIs more than once")

    # ---------------- author-first annotation fields
    aS = txt(I["author_structure"]) if "author_structure" in I else pd.Series("", index=I.index)
    I["author_niche"] = None
    I["author_niche_status"] = "not deposited: no author niche / cellular-neighbourhood labels in this dataset"
    I["author_spatial_domain"] = np.where(ds.isin(["GSE328481", "SCP1348"]) & (aS != ""), aS, None)
    I["author_spatial_domain_source"] = ds.map({
        "GSE328481": "authors' raw h5ad obs 'bin50 structural annotation' (verbatim)",
        "SCP1348": "authors' Puck_<puck>_cell_clones.csv column 'spot' (verbatim region)",
        "GSE238071": "not deposited (the authors deposit IVY histology per spot; see author_histology)",
        "GSE300147": "not deposited (GEO holds the standard Xenium outputs only)",
        "GSE179572": "not deposited (GEO holds matrices + spatial folders only)"}).to_numpy()
    I["author_histology"] = np.where(ds == "GSE238071", txt(I["author_ivy"]) if "author_ivy" in I else "", None)
    I.loc[txt(I["author_histology"]) == "", "author_histology"] = None
    I["author_histology_source"] = np.where(ds == "GSE238071", "authors' OSF Processed_SPTCR_seq_Histology.rds Histology_IVY (verbatim)", "not deposited")
    I["project_histology_group"] = np.where(ds == "GSE238071", aS, None)
    I.loc[txt(I["project_histology_group"]) == "", "project_histology_group"] = None
    I["project_histology_group_source"] = np.where(ds == "GSE238071", "project grouping of the author IVY labels (sptcr_to_standard.py IVY_GROUP: CT* -> Tumor, IT -> Infiltrating, LE -> LeadingEdge, Necrosis)", None)
    ct = txt(I["cell_type"])
    I["author_cell_type_label"] = np.where(ds == "GSE328481", ct, None)
    I["author_cell_type_label_source"] = np.where(ds == "GSE328481", "authors' TACCO label transfer 'anno' (verbatim)", "not deposited")
    I["author_cell_state"] = np.where(ds == "GSE328481", txt(I["cell_type_fine"]), None)
    scp = (ds == "SCP1348").to_numpy()
    I["author_deconvolution"] = None
    sc_ct = txt(I.loc[scp, "author_cell_type"])
    I.loc[scp, "author_deconvolution"] = np.where(sc_ct != "", sc_ct, None)
    I["author_deconvolution_weight"] = np.where(scp, pd.to_numeric(I["author_maxw"], errors="coerce"), np.nan) if "author_maxw" in I else np.nan
    I["author_deconvolution_source"] = np.where(scp, "authors' RCTD top type and its weight (cell_clones.csv type / maxw); reference has no fibroblast or endothelial class", None)
    SPEC = pd.read_csv(os.path.join(root, "metadata/specimens.tsv"), sep="\t", comment="#", dtype=str).fillna("")
    spec_cols = ["cancer_type", "tissue_role", "anatomical_site", "treatment_status"]
    SPEC["_txt"] = SPEC.apply(lambda r: "; ".join(f"{c}={r[c]}" for c in spec_cols if r[c]), axis=1)
    sm = SPEC.drop_duplicates(["dataset", "section"]).set_index(["dataset", "section"])["_txt"]
    I["author_specimen_annotation"] = pd.Series(list(zip(ds, I["section"].astype(str)))).map(sm).to_numpy()
    I["author_specimen_annotation_source"] = "metadata/specimens.tsv (GEO / SCP / Dryad sample metadata; specimen level, not per unit)"
    I["derived_niche"] = I["niche_name"]; I["derived_niche_uid"] = I["niche_uid"]
    I["derived_niche_source"] = "project B1 niche (dataset-specific K; see atlas_niche_provenance.tsv); not an author annotation"
    # v2 columns kept for backward compatibility, corrected
    I["author_domain"] = I["author_spatial_domain"]
    I["author_domain_type"] = np.where(I["author_domain"].notna(), I["author_spatial_domain_source"], None)
    I["author_cell_type_track"] = np.where(ds == "GSE328481", I["author_cell_type_label"], np.where(scp, I["author_deconvolution"], None))
    disp = pd.Series([None] * len(I), dtype=object); dtr = pd.Series([None] * len(I), dtype=object)
    for c in DISPLAY_ORDER:
        v = I[c]
        fill = disp.isna().to_numpy() & v.notna().to_numpy() & (txt(v) != "").to_numpy()
        disp[fill] = v[fill].astype(str).to_numpy(); dtr[fill] = c
    I["display_annotation"] = disp.to_numpy(); I["display_annotation_track"] = dtr.to_numpy()
    I["display_annotation_rule"] = "first available of: " + " > ".join(DISPLAY_ORDER) + " (author_niche is never filled from another track)"
    # tracks: GSE238071 author_structure is a project grouping of author IVY labels
    m = (T["atlas_group"] == "GSE238071") & (T["track"] == "author_structure")
    T.loc[m, "track"] = "project_histology_group"; T.loc[m, "annotation_type"] = "project_histology_group"
    T.loc[m, "annotation_source"] = "project"; T.loc[m, "annotation_method"] = "grouping of the author IVY labels (sptcr_to_standard.py IVY_GROUP)"
    log.append(("tracks", "GSE238071", "", f"{int(m.sum())} unit rows: author_structure -> project_histology_group (source project)"))

    # ---------------- niche provenance
    NP = niche_provenance(root, I, srcs, std_of, {"GSE328481": ["author_structure", "cell_type"], "GSE238071": ["author_ivy"],
                                                    "SCP1348": ["author_structure", "author_cell_type"]})
    key = NP.set_index("niche_uid")
    I["niche_provisional"] = I["niche_uid"].map(key["provisional"])
    I["niche_provisional_reason"] = I["niche_uid"].map(key["provisional_reason"])
    I["niche_patients_supporting"] = I["niche_uid"].map(key["patients_supporting_ge5pct"])
    I["niche_k_rule"] = I["atlas_group"].map({g: K_RULE[g][0] for g in K_RULE})

    # ---------------- boundaries + B2 coverage + historical B2
    BD = []
    pitch = pd.read_csv(os.path.join(base, "atlas_platforms.tsv"), sep="\t", comment="#").set_index("atlas_group")
    for grp, D in I.groupby("atlas_group"):
        d0 = D["dataset"].iat[0]; res = str(pitch.loc[grp, "graph_hop1_median_distance_um"]) if grp in pitch.index else ""
        b2cfg = {}
        for p in (os.path.join(root, srcs[(grp, "b2")], "b2", "b2_config.json"), os.path.join(root, srcs[(grp, "b2")], "config.json")):
            if os.path.exists(p):
                b2cfg = json.load(open(p)); break
        tl = find_key(b2cfg, ("tumour_labels", "tumour-labels", "tumor_labels"))
        defs = [
            ("tissue_edge", "distance_to_tissue_edge_um", "tissue edge", "this project", "alpha shape of all units of the section (xenium_boundaries.py)", "inferred"),
            ("tmo", "tmo_signed_distance_um", "inferred tumour / non-tumour interface", "this project",
             f"alpha-shape outline of tumour-labelled units (labels: {tl or 'dataset tumour class'}); signed distance", "inferred"),
            ("tni", "tni_signed_distance_um", "derived niche interface (tumour vs non-tumour niche compartments)", "this project",
             "edges between B1 niches of opposite compartment; signed distance", "inferred"),
            ("nni", "nni_boundary_distance_um", "derived niche interface (any two niches)", "this project", "edges between different B1 niches; distance", "inferred"),
        ]
        if "author_tumour_signed_distance_um" in D and D["author_tumour_signed_distance_um"].notna().any():
            defs.append(("author_tumour", "author_tumour_signed_distance_um", "histological boundary (author IVY Tumor vs non-Tumor)",
                         "author labels, distance by this project", "signed distance to the line between author IVY tumour and non-tumour spots", "author labels; distance inferred"))
        for bid, col, typ, source, meth, prov in defs:
            if col not in D:
                continue
            v = pd.to_numeric(D[col], errors="coerce")
            secs_with = D.loc[v.notna(), "section"].nunique()
            lim = []
            if bid == "tmo":
                if "tmo_border_on_tissue_edge" in D:
                    e = pd.to_numeric(D.drop_duplicates("section")["tmo_border_on_tissue_edge"], errors="coerce")
                    lim.append(f"share of the outline on the tissue edge per section {e.min():.2f}-{e.max():.2f}" if e.notna().any() else "")
                if d0 in ("GSE328481", "GSE179572", "GSE238071"):
                    lim.append("edge-dominated on spot / bin data: mostly the tissue edge (METHODS §7)")
            if bid in ("tni", "nni"):
                lim.append("depends on the dataset's own K and niche compartments; not comparable across datasets")
            lim.append("not histology-verified")
            BD.append(dict(atlas_group=grp, dataset=d0, boundary=bid, column=col, boundary_type=typ, data_source=source, construction=meth,
                           provenance=prov, spatial_resolution_um=res, sections=D["section"].nunique(), sections_with_region=int(secs_with),
                           observations=len(D), observations_with_distance=int(v.notna().sum()),
                           units_with_distance=int(D.loc[v.notna(), "unit_key"].nunique()), units=int(D["unit_key"].nunique()),
                           histology_verified=False, limits="; ".join([x for x in lim if x])))
    BD = pd.DataFrame(BD)
    CV = []
    for grp, D in I.groupby("atlas_group"):
        for level, X in (("observation", D), ("unit", D.drop_duplicates("unit_key"))):
            A_ok = X["has_expression"].astype(bool) & X["has_shell_physical"].astype(bool) & X["has_shell_graph"].astype(bool)
            b2ctx = X[[c for c in ("tmo_region", "tni_compartment", "nni_boundary") if c in X]].notna().any(axis=1)
            d = dict(atlas_group=grp, level=level, total=len(X), with_A=int(A_ok.sum()), with_derived_niche=int(X["has_niche"].astype(bool).sum()),
                     with_composition=int(X["has_composition"].astype(bool).sum()),
                     with_author_spatial_domain=int(X["author_spatial_domain"].notna().sum()), with_author_histology=int(X["author_histology"].notna().sum()),
                     with_author_deconvolution=int(X["author_deconvolution"].notna().sum()),
                     with_b2_context=int(b2ctx.sum()))
            for b in ("tmo", "tni", "nni"):
                d[f"with_{b}_distance"] = int(X[f"has_boundary_{b}"].astype(bool).sum())
            d["with_tissue_edge_distance"] = int(pd.to_numeric(X["distance_to_tissue_edge_um"], errors="coerce").notna().sum())
            mr = X.loc[~X["has_composition"].astype(bool), "composition_missing_reason"].value_counts()
            d["missing_composition_by_reason"] = json.dumps({k: int(v) for k, v in mr.items()})
            nb = X.loc[~X["has_boundary_tni"].astype(bool)]
            d["missing_tni_by_reason"] = json.dumps({k: int(v) for k, v in nb["tni_compartment"].fillna("no niche (B1 missing)").astype(str).value_counts().items()})
            d["with_author_cell_type"] = int(X["author_cell_type_label"].notna().sum())
            CV.append(d)
    CV = pd.DataFrame(CV)
    HB = []
    for grp, D in I.groupby("atlas_group"):
        r = srcs[(grp, "b2")]
        HB.append(dict(atlas_group=grp, b2_run=r, reference_population=TIER_PURPOSE["SCP1348" if D["dataset"].iat[0] == "SCP1348" else D["dataset"].iat[0]][0],
                       tested_tier="tier_primary (v1 analysis rows)", eligible_v2_observations=int(D["tier_primary"].astype(bool).sum()),
                       v2_added_rows_eligible=int((D["tier_primary"].astype(bool) & ~D["in_atlas_v1"].astype(bool)).sum()),
                       status="historical analysis: valid only for its stated reference population and v1 rows; not re-run for v2; its "
                              "p-values / CIs do not describe the v2 population"))
    HB = pd.DataFrame(HB)

    # ---------------- normalisation manifest
    gs = []
    for g in cfg["groups"]:
        if "role" in g:
            continue
        grp = I.loc[I["b2_run"] == g["b2"], "atlas_group"]
        grp = grp.iat[0] if len(grp) else I.loc[I["standard_run"] == g["standard"], "atlas_group"].iat[0]
        secs = sorted(I.loc[I["atlas_group"] == grp, "section"].astype(str).unique())
        gs.append((grp, g["dataset"], g["standard"], secs, cfg["xenium_ext"] if g["dataset"] == "GSE300147" else None))
    NM = normalisation(root, gs, rng)
    v1_text = pd.read_csv(os.path.join(root, cfg["v1"], "atlas_platforms.tsv"), sep="\t", comment="#").set_index("atlas_group")["normalisation"]
    summ = NM.groupby("atlas_group").agg(denominators=("denominator_identified", lambda v: ";".join(sorted(set(v)))),
                                         all_match=("denominator_matches", "all"), rows=("rows_checked", "sum"),
                                         features_min=("n_features", "min"), features_max=("n_features", "max"),
                                         TR_min=("n_TR_features", "min"), TR_max=("n_TR_features", "max"),
                                         zero_total_rows=("zero_total_rows", "sum")).reset_index()
    summ["v1_atlas_platforms_text"] = summ["atlas_group"].map(v1_text)
    pan = NM.groupby("atlas_group").apply(lambda d: bool(((d["n_gene_class"] < d["n_features"]) & d["candidates_matching"].str.contains("gene_class_features") & ~d["candidates_matching"].str.split("|").apply(lambda v: "all_features" in v)).all())).rename("panel")
    summ = summ.merge(pan, left_on="atlas_group", right_index=True)
    summ["TR_inclusion_proven_sections"] = summ["atlas_group"].map(NM.groupby("atlas_group")["TR_inclusion_proven"].sum())
    summ["corrected_definition"] = np.where(summ["panel"],
                                            "lognorm = log1p(raw / T x 1e4), T = summed counts of the gene-class panel features (CDR3 probes and control probes excluded; TR genes of the panel included)",
                                            "lognorm = log1p(raw / T x 1e4), T = summed counts of all features of the matrix (TR genes included)")
    summ["zero_total_behaviour"] = "rows with T = 0 (empty shells) are stored as all-zero lognorm; the API returns NaN for them (undefined, not zero)"
    summ["v1_text_correct"] = [("non-TCR, non-control" in str(t)) == bool(pn) for t, pn in zip(summ["v1_atlas_platforms_text"], summ["panel"])]

    # ---------------- evidence fields
    EVK = [("author TCR call", ["author_call_status", "author_call_method", "call_rule"]),
           ("sequence / productive", ["cdr3_aa", "cdr3_nt", "v_gene", "j_gene", "seq_productive", "seq_productive_assessed"]),
           ("UMI / read / probe support", ["count", "seq_support_value", "seq_support_unit", "probe", "probe_valid", "count_definition_note"]),
           ("T-cell marker expression (measured)", ["t_marker_umis", "t_marker_genes", "tr_transcripts_umis"]),
           ("author T-cell annotation", ["t_label_author", "t_label_author_is_T"]),
           ("our inferred T-cell annotation", ["t_label_ours", "t_label_ours_is_T", "in_t_cluster"]),
           ("spatial assignment", ["spatial_assignment_method", "x_um", "y_um", "unit_type"]),
           ("mixed-unit limitation", ["spatial_unit_mixed", "expression_level"]),
           ("background / negative control", ["background_control", "section_background_value"]),
           ("legacy tier (not evidence)", ["tier_primary", "tier_primary_scope"])]
    EV = []
    for grp, D in I.groupby("atlas_group"):
        for kind, cols_ in EVK:
            for c in cols_:
                if c not in D:
                    EV.append(dict(atlas_group=grp, evidence=kind, column=c, present=False, rows_with_value=0, rows=len(D), example=""))
                    continue
                v = D[c]; has = v.notna() & (txt(v) != "")
                ex = txt(v[has]).iloc[0] if has.any() else ""
                EV.append(dict(atlas_group=grp, evidence=kind, column=c, present=True, rows_with_value=int(has.sum()), rows=len(D),
                               example=str(ex)[:80]))
    EV = pd.DataFrame(EV)
    EV["missing_means"] = "not measured / not deposited for this platform or unit; never a negative result"
    EV["note"] = "separate fields; no combined score; no cutoff applied"

    # ---------------- compatibility table
    comp = open(os.path.join(base, "atlas_feature_compatibility.tsv"), encoding="utf-8").read().splitlines()
    head = [l for l in comp if l.startswith("#")]; body = [l for l in comp if not l.startswith("#")]
    C = pd.DataFrame([l.split("\t") for l in body[1:]], columns=body[0].split("\t"))
    C.loc[C["feature"] == "primary evidence tier", "comparability"] = "not_comparable"
    C.loc[C["feature"] == "primary evidence tier", "condition_or_reason"] = (
        "Atlas v1 legacy analysis flag: each group's v1 B2 primary tier, with five different definitions (our T cluster, author Tcell "
        "bin, a 1-UMI marker gate on Visium and SPTCR, author RCTD T bead); not a confidence metric; not used for v2 inclusion "
        "(atlas_legacy_tiers.tsv)")
    C.loc[C["feature"] == "shell lognorm expression", "condition_or_reason"] = (
        "log1p(raw / T x 1e4) everywhere, but T differs: Xenium = gene-class panel features (CDR3 probes and controls excluded), every "
        "other platform = all features including TR genes (verified numerically: atlas_normalisation_manifest.tsv); compare within a "
        "dataset, across datasets only as within-dataset ranks or signs on shared genes")
    add = pd.DataFrame([
        dict(feature="T-cell marker counts", family="TCR evidence", atlas_columns="t_marker_umis", comparability="not_comparable",
             condition_or_reason="measured counts of the marker genes in one unit; unit size, panel and depth differ (cell vs bin vs spot vs bead)"),
        dict(feature="author / project annotation tracks", family="B1", atlas_columns="author_* , derived_niche, project_*",
             comparability="not_comparable", condition_or_reason="author vocabularies per dataset; the common concepts in atlas_annotation_mapping.tsv are a project interpretation"),
        dict(feature="niche provisional flag", family="B1", atlas_columns="niche_provisional, niche_provisional_reason", comparability="conditional",
             condition_or_reason="same rule on every group (fallback K, one-patient niche, single-patient group); stability is LOPO or leave-one-section-out (SCP), not patient-level validation"),
    ])
    C = pd.concat([C, add], ignore_index=True)
    with open(os.path.join(out, "atlas_feature_compatibility.tsv"), "w", encoding="utf-8") as f:
        f.write("\n".join(h.replace("Atlas v1", "Atlas v2.1 (v1 text corrected where noted)") if i == 0 else h for i, h in enumerate(head)) + "\n")
        C.to_csv(f, sep="\t", index=False)

    # ---------------- platforms: corrected normalisation text
    PL = pd.read_csv(os.path.join(base, "atlas_platforms.tsv"), sep="\t", comment="#")
    cd = summ.set_index("atlas_group")["corrected_definition"]
    PL["normalisation_v1_text"] = PL["normalisation"]
    PL["normalisation"] = PL["atlas_group"].map(cd).fillna(PL["normalisation"])
    PL["normalisation_verified"] = PL["atlas_group"].map(summ.set_index("atlas_group")["all_match"])
    PL.to_csv(os.path.join(out, "atlas_platforms.tsv"), sep="\t", index=False)

    # ---------------- shell coverage
    U = I.drop_duplicates("unit_key")
    SC, SCS = shell_coverage(root, I, U)

    # ---------------- units table: rebuild from the index (environment once per unit)
    ucols = [c for c in U0.columns if c in I.columns] + [c for c in I.columns if c not in U0.columns and c in (
        "tier_primary_scope", "composition_missing_reason", "composition_known_issue", "author_niche_status", "author_spatial_domain", "author_spatial_domain_source",
        "author_histology", "author_histology_source", "project_histology_group", "project_histology_group_source", "author_cell_type_label",
        "author_cell_type_label_source", "author_deconvolution", "author_deconvolution_weight", "author_deconvolution_source",
        "author_specimen_annotation", "derived_niche", "derived_niche_uid", "derived_niche_source", "niche_provisional",
        "niche_provisional_reason", "niche_patients_supporting", "niche_k_rule")]
    Un = I.drop_duplicates("unit_key").set_index("unit_key", drop=False)[ucols]
    for c in U0.columns:
        if c not in Un.columns:
            Un[c] = U0.set_index("unit_key")[c].reindex(Un.index).to_numpy()
    Un = Un.loc[U0["unit_key"].to_numpy()]
    Un = Un[[c for c in U0.columns] + [c for c in Un.columns if c not in U0.columns]]

    # ---------------- write
    if len(I) != n0 or list(I.columns[:len(c0)]) != c0:
        raise SystemExit("row count or base column order changed")
    I.to_parquet(os.path.join(out, "atlas_index.parquet"), index=False)
    Un.reset_index(drop=True).to_parquet(os.path.join(out, "atlas_units.parquet"), index=False)
    T.to_parquet(os.path.join(out, "atlas_annotation_tracks.parquet"), index=False)
    for name, D in (("atlas_legacy_tiers", LT), ("atlas_evidence_fields", EV), ("atlas_normalisation_manifest", NM),
                    ("atlas_normalisation_summary", summ), ("atlas_shell_coverage", SC), ("atlas_shell_coverage_summary", SCS),
                    ("atlas_niche_provenance", NP), ("atlas_boundary_definitions", BD), ("atlas_b2_coverage", CV),
                    ("atlas_b2_historical", HB)):
        D.to_csv(os.path.join(out, f"{name}.tsv"), sep="\t", index=False)
    for f in sorted(glob.glob(os.path.join(qc, "sptcr_*.tsv")) + glob.glob(os.path.join(qc, "visium_*.tsv"))):
        shutil.copy(f, os.path.join(out, os.path.basename(f)))
    DF.to_csv(os.path.join(out, "atlas_composition_corrections.tsv.gz"), sep="\t", index=False)
    skip = {"atlas_index.parquet", "atlas_units.parquet", "atlas_annotation_tracks.parquet", "atlas_feature_compatibility.tsv",
            "atlas_platforms.tsv", "config.json", "build_log.tsv", "atlas_columns.tsv", "git_commit.txt"}
    for f in os.listdir(base):
        p = os.path.join(base, f)
        if os.path.isfile(p) and f not in skip:
            shutil.copy(p, os.path.join(out, f))
    # annotation sources / mapping: GSE238071 author_structure track renamed
    for f in ("atlas_annotation_sources.tsv", "atlas_annotation_mapping.tsv"):
        D = pd.read_csv(os.path.join(out, f), sep="\t")
        m = (D["atlas_group"] == "GSE238071") & (D["track"] == "author_structure")
        D.loc[m, "track"] = "project_histology_group"; D.loc[m, "annotation_type"] = "project_histology_group"
        if "annotation_source" in D:
            D.loc[m, "annotation_source"] = "project"
        if "annotation_method" in D:
            D.loc[m, "annotation_method"] = "grouping of the author IVY labels (sptcr_to_standard.py IVY_GROUP)"
        D.to_csv(os.path.join(out, f), sep="\t", index=False)
    colsT = pd.read_csv(os.path.join(base, "atlas_columns.tsv"), sep="\t")
    fam = dict(zip(colsT["column"], colsT["family"]))
    newc = [c for c in I.columns if c not in fam]
    rows = []
    for c in I.columns:
        v = I[c]
        rows.append(dict(column=c, family=fam.get(c, "v2_1_patch"), dtype=str(v.dtype), non_missing=int(v.notna().sum()),
                         groups_with_values=",".join(sorted(I.loc[v.notna(), "atlas_group"].astype(str).unique()))))
    pd.DataFrame(rows).to_csv(os.path.join(out, "atlas_columns.tsv"), sep="\t", index=False)
    pd.DataFrame(log, columns=["step", "group", "run", "detail"]).to_csv(os.path.join(out, "build_log.tsv"), sep="\t", index=False)
    B0 = pd.read_parquet(os.path.join(base, "atlas_index.parquet"))
    changed = []
    for c in c0:
        a_, b_ = B0[c], I[c]
        eq = (a_.isna() & b_.isna()) | (a_.astype(str) == b_.astype(str))
        if not eq.all():
            changed.append(c)
    bad = sorted(set(changed) - set(ALLOWED_CHANGES))
    if bad:
        raise SystemExit(f"base columns changed outside the allowed list: {bad}")
    cfg2 = dict(cfg); cfg2.update(atlas_version=a.version, k_rule=K_RULE, base_release=a.base, sptcr_qc=a.sptcr_qc, script="scripts/atlas_v2p1_patch.py",
                                  git_commit=git(root), display_annotation_order=DISPLAY_ORDER, columns_changed=changed, columns_changed_allowed=ALLOWED_CHANGES, columns_added=newc,
                                  created=time.strftime("%Y-%m-%dT%H:%M:%S"), seconds=round(time.time() - t0, 1))
    json.dump(cfg2, open(os.path.join(out, "config.json"), "w"), indent=1, default=str)
    print(f"done: {len(I)} observations, {len(newc)} columns added, {time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    main()
