#!/usr/bin/env python3
"""Write the E1-E3 evaluator tables (audit/e1/*.tsv) from run outputs downloaded to tacc_reports/e1/.

The E0 tables in audit/*.tsv are the E0 record and are not rewritten. Every table here is derived from files
(no hand-typed numbers) except CLAIM_AUDIT_E1 / RUN_MANIFEST_E1 / BOUNDARY_DEFINITIONS_E1, whose rows cite
the file each value comes from.

  TCR_TIERS.tsv               all_chain / TRB / strict_TRB counts and coverage (b2_tiers.tsv)
  TCR_UNIVERSE.tsv            per section: eligibility and detection status per tier (b2_universe.tsv)
  GRAPH_SHELL_REPAIR.tsv      per section: edge-filter QC + legacy vs repaired graph-shell reach and feature change
  GRAPH_FILTER_TESTS.tsv      synthetic layouts (two islands, speck, sparse stroma, hole)
  B1_K_SCAN.tsv               coarse-ontology K scans (count/all-cell, count/balanced, fraction/balanced) + final K=8
  NICHES_E1.tsv               unified K=8 niches: composition, patient spread, density, legacy niche overlap
  NICHE_LEGACY_VS_UNIFIED.tsv crosstab legacy K=10 x unified K=8 (row fractions) + ARI
  B2_BEFORE_AFTER.tsv         patient-balanced B2 per feature/niche: legacy K=10 niches vs unified K=8 vs K=8 with
                              niche 2 moved to the epithelial compartment; section null and depth-stratified null
  TRA_SPECIFICITY.tsv         off-patient probe detection summary by chain (+ depth trend)
  CELLTYPE_ONTOLOGY_E1.tsv    coarse ontology v1 (metadata/celltype_coarse_map.tsv) + immune fraction vs author
  BOUNDARY_SUMMARY_E1.tsv     per section boundary QC (K=8 run)
  CLAIM_AUDIT_E1.tsv, RUN_MANIFEST_E1.tsv, BOUNDARY_DEFINITIONS_E1.tsv  curated, with before/after values
"""
import argparse
import json
import os

import numpy as np
import pandas as pd

R = "tacc_reports/e1"


def rd(*p, **kw):
    return pd.read_csv(os.path.join(R, *p), sep="\t", **kw)


def w(df, out, name):
    df.to_csv(os.path.join(out, name), sep="\t", index=False, float_format="%.4g")
    print(f"{name}: {len(df)} rows")


def graph_repair():
    E = rd("shells_1198733", "edge_filter_by_section.tsv")
    H = rd("shells_1198733", "graph_shell_compare_by_hop.tsv")
    F = rd("shells_1198733", "graph_shell_feature_compare.tsv")
    P = rd("shells_1198733", "physical_identity.tsv")
    rows = []
    for sec, e in E.set_index("section").iterrows():
        h = H[H["section"] == sec].set_index("hop")
        f = F[F["section"] == sec]
        r = dict(section=sec, edges_total=e["edges_total"], edges_kept=e["edges_kept"],
                 frac_removed=1 - e["edges_kept"] / e["edges_total"], p99_threshold_um=e["percentile_threshold_um"],
                 gap_occupancy_um=e["gap_occupancy_um"], removed_gap_not_p99=e["removed_gap_not_percentile"],
                 max_edge_legacy_um=e["length_max_all_um"], max_edge_kept_um=e["length_max_kept_um"],
                 components=e["components"], largest_component_frac=e["largest_component_frac"],
                 components_ge250=e["components_ge250"], isolated_cells=e["isolated_cells"])
        for k in (5, 10, 25):
            if k in h.index:
                r[f"hop{k}_p95_legacy_um"] = h.loc[k, "old_dist_max_p95"]
                r[f"hop{k}_p95_repaired_um"] = h.loc[k, "new_dist_max_p95"]
        r["rows_gt1mm_legacy"] = int(h["old_rows_gt1mm"].sum()); r["rows_gt1mm_repaired"] = int(h["new_rows_gt1mm"].sum())
        r["unreachable_rows_repaired"] = int(h["new_empty_rows"].sum())
        ff = f[f["hop"] > 0]
        r["graph_rows_changed_frac"] = float(ff["rows_changed"].sum() / max(ff["rows"].sum(), 1))
        r["lognorm_r_median_min_over_hops"] = float(ff["lognorm_r_median"].min()) if len(ff) else np.nan
        p = P[P["section"] == sec]
        r["physical_rings_identical"] = bool(p.iloc[0, 1:].astype(bool).all()) if len(p) else None
        rows.append(r)
    return pd.DataFrame(rows)


def kscan():
    out = []
    for run, lab in (("20261206_203828_1198758", "count, fit all cells"), ("20261206_203829_1198759", "count, fit balanced"),
                     ("20261206_203828_1198760", "fraction, fit balanced")):
        k = rd("kscans", run, "niches", "k_scan.tsv"); k.insert(0, "features", lab); k.insert(0, "run", run); out.append(k)
    k = rd("b1_1198766", "k_scan.tsv"); k.insert(0, "features", "fraction, fit balanced (FINAL)"); k.insert(0, "run", "20261206_204507_1198766")
    out.append(k)
    return pd.concat(out, ignore_index=True)


def niches(names):
    nm = pd.read_csv(names, sep="\t", comment="#").set_index("niche")
    comp = rd("b1_1198766", "niche_composition.tsv").set_index("niche")
    bp = rd("b1_1198766", "niche_by_patient.tsv").set_index("niche")
    dens = rd("b1_1198766", "niche_density.tsv").set_index("niche")
    share = bp.div(bp.sum(1), axis=0)
    of_pat = bp.div(bp.sum(0), axis=1)
    rows = []
    for k in nm.index:
        s = share.loc[k]
        r = dict(niche=k, name=nm.loc[k, "name"], group=nm.loc[k, "group"], compartment_value=nm.loc[k, "compartment"],
                 compartment_meaning="epithelial-dominant" if nm.loc[k, "compartment"] == "tumour" else "non-epithelial",
                 n_cells=int(bp.loc[k].sum()), patients_ge5pct_of_niche=int((s >= 0.05).sum()),
                 patients_with_ge1pct_of_their_cells=int((of_pat.loc[k] >= 0.01).sum()),
                 top_patient=s.idxmax(), top_patient_share=float(s.max()), one_patient_niche=bool(s.max() >= 0.9),
                 neighbourhood_cells_median=dens.loc[k, "median"])
        for c in comp.columns:
            if c not in ("n_cells",):
                r[f"frac_{c}"] = comp.loc[k, c]
        rows.append(r)
    return pd.DataFrame(rows)


def legacy_vs_unified():
    from sklearn.metrics import adjusted_rand_score
    a = pd.read_csv(os.path.join(R, "niches_legacy_1198545.tsv.gz"), sep="\t")
    b = pd.read_csv(os.path.join(R, "b1_1198766", "niches.tsv.gz"), sep="\t")
    m = a.merge(b, on="unit_key", suffixes=("_legacy", "_unified"))
    ct = pd.crosstab(m["niche_legacy"], m["niche_unified"], normalize="index").round(4)
    ct.columns = [f"to_unified_{c}" for c in ct.columns]
    ct = ct.reset_index().rename(columns={"niche_legacy": "legacy_niche"})
    ct["ari_all_cells"] = adjusted_rand_score(m["niche_legacy"], m["niche_unified"])
    return ct


def balanced(run, sub, label):
    p = os.path.join(R, run, sub, "b2_balanced.tsv")
    if not os.path.exists(p):
        return None
    b = pd.read_csv(p, sep="\t")
    b = b[["tier", "kind", "item", "name", "n_patients", "patients_delta_gt0", "patients_delta_lt0", "balanced_mean_delta",
           "balanced_p_perm", "lopo_min", "lopo_max", "pooled_delta_size_weighted"]].copy()
    b.insert(0, "run", f"{label}{'' if sub == 'b2' else ' depth5'}")
    return b


def b2_before_after():
    runs = (("b2_1198750", "legacy K=10 niches (1198750)"), ("b2_1198769", "unified K=8 (1198769)"),
            ("b2_1198773", "unified K=8, niche 2 epithelial (1198773)"))
    parts = []
    for run, lab in runs:
        for sub in ("b2", "b2_depth5"):
            b = balanced(run, sub, lab)
            if b is not None:
                parts.append(b)
    A = pd.concat(parts, ignore_index=True)
    sec = A[~A["run"].str.endswith("depth5")].copy()
    dep = A[A["run"].str.endswith("depth5")].copy()
    dep["run"] = dep["run"].str.replace(" depth5", "", regex=False)
    M = sec.merge(dep[["run", "tier", "kind", "item", "balanced_p_perm"]], on=["run", "tier", "kind", "item"], how="left",
                  suffixes=("_section_null", "_depth_null"))
    M["robust"] = (M["balanced_p_perm_section_null"] < 0.05) & (M["balanced_p_perm_depth_null"] < 0.05) & \
                  (np.sign(M["lopo_min"]) == np.sign(M["lopo_max"]))
    return M.sort_values(["tier", "kind", "item", "run"])


def tra_specificity():
    S = rd("annot_1198749", "offpatient_probe_summary.tsv")
    D = rd("annot_1198749", "offpatient_depth.tsv")
    rows = []
    for (ch, own), g in S.groupby(["chain", "own"]):
        rows.append(dict(chain=ch, probes="own" if own else "off_patient", section_probe_rows=len(g),
                         rows_peak_in_T=float(g["peak_is_T"].mean()), median_rate_T=float(g["rate_T"].median()),
                         median_T_vs_nonT=float(g["T_vs_nonT"].median()),
                         median_T_rate_vs_negctrl=float(g["rate_T_vs_negctrl_T"].median()),
                         rows_T_rate_ge10x_negctrl=float((g["rate_T_vs_negctrl_T"] >= 10).mean()),
                         peak_in_T_if_shares_last4=float(g.loc[g["shares_last4_with_own"] == True, "peak_is_T"].mean())
                         if (g["shares_last4_with_own"] == True).any() else np.nan,
                         peak_in_T_if_not_last4=float(g.loc[g["shares_last4_with_own"] == False, "peak_is_T"].mean())
                         if (g["shares_last4_with_own"] == False).any() else np.nan))
    T = pd.DataFrame(rows)
    q = D.groupby(["chain", "probes", "count_quartile"])["frac_detecting_any"].median().unstack()
    q.columns = [f"T_cells_detecting_any_q{c}" for c in q.columns]
    q = q.reset_index().replace({"probes": {"off_patient": "off_patient"}})
    return T.merge(q, on=["chain", "probes"], how="left")


def ontology():
    m = pd.read_csv("metadata/celltype_coarse_map.tsv", sep="\t", comment="#")
    iv = rd("annot_1198749", "immune_vs_author.tsv")
    return m, iv


CLAIMS = [
    # id, claim, E0 status, E1 status, before, after, evidence
    ("C04", "Standard-format validator", "PARTIAL", "PASS",
     "438/438 checks; missing shells file not a failure; lognorm not recomputed",
     "648/648 on repaired standard; legacy standard 631/648 (17 FAIL: graph without edge filter); missing shells FAIL when TCR cells exist; lognorm recomputed (1e-4); physical rings re-summed; manifest re-hashed",
     "validate_standard.py; logs/xenium_standardize (job 1198733)"),
    ("C09", "Graph shells describe the local neighbourhood", "FAIL", "PASS (CONDITIONAL on unreachable rows being reported)",
     "max edge 1.7-4.3 mm; hop 10 p95 1,646 um; hop 25 p95 4,022 um; up to 1,479 rows/hop > 1 mm",
     "max kept edge 29-96 um; hop 10 p95 250 um; hop 25 p95 591 um; 0 rows > 1 mm; 31-77% of graph rows changed; physical rings identical in 17/17",
     "GRAPH_SHELL_REPAIR.tsv; GRAPH_FILTER_TESTS.tsv"),
    ("C12", "Niches describe shared tissue architecture across patients", "FAIL", "CONDITIONAL",
     "legacy K=10 (9 classes): 5 one-patient niches; patient identity drives tumour niches",
     "unified K=8 (coarse, fractions, balanced fit): 0 one-patient niches; LOPO ARI mean 0.90 (min 0.54); B/plasma niche 70% p1 (tonsil); ARI vs legacy 0.048",
     "NICHES_E1.tsv; B1_K_SCAN.tsv; NICHE_LEGACY_VS_UNIFIED.tsv"),
    ("C15", "ts_* = SPIAT tumour-stroma boundary", "PARTIAL", "CONDITIONAL (renamed tmo_*)",
     "named tumour-stroma boundary", "renamed tumour-mass outline; border on tissue edge 0.09-0.88 (p9 0.86-0.88) flagged per cell; R-SPIAT comparison not run",
     "BOUNDARY_SUMMARY_E1.tsv"),
    ("C16", "tsi_* = tumour-stroma interface", "PARTIAL", "CONDITIONAL (renamed tni_*)",
     "tumour niche set from hand labels; zero distances reported as 18%",
     "epithelial/non-epithelial niche interface; zero-distance cells 0 everywhere; compartment varies < 3% for min-region 1..250 in tumour-rich sections; depends on niche 2 assignment (see C19)",
     "BOUNDARY_SUMMARY_E1.tsv; B2_BEFORE_AFTER.tsv"),
    ("C17", "B2 counts (5,121 / 4,676 / 65)", "PASS", "PASS (clarified)",
     "counts mixed TRA and TRB", "all_chain 5,121 obs / 4,676 cells / 65 labels (32 TRA, 33 TRB), 10 patients, 17 sections; TRB 2,257 / 2,228 / 33, 9 patients, 15 sections; strict_TRB 2,002 / 1,986 / 31; 380 cells TRA+TRB co-detected (not paired)",
     "TCR_TIERS.tsv; TCR_UNIVERSE.tsv"),
    ("C19", "TCR cells sit on the tumour side", "FAIL", "FAIL (not robust to niche definition)",
     "73% tumour side, 18% exactly on interface (pooled, p9-dominated)",
     "TRB balanced delta: legacy niches +0.051 (p 0.001, depth p 0.002); unified K=8 +0.013 (p 0.53); tmo_inside +0.045 (p 0.017) independent of niches; zero-distance claim withdrawn",
     "B2_BEFORE_AFTER.tsv"),
    ("C20", "B-rich niche enriched for TCR cells", "UNVERIFIED", "FAIL",
     "5/9 patients, median 1.06, wrong denominators", "unified B/plasma niche: balanced +0.022 (p 0.12), 2/7 patients > 0; strongest unified signal is niche 2 epithelial-stroma admixed +0.052 (p 0.004, 6/7 patients) and fibroblast stroma -0.036 (p 0.006)",
     "B2_BEFORE_AFTER.tsv"),
    ("C21", "TRA probe calls identify patient clonotypes", "FAIL", "FAIL (mechanism UNVERIFIED)",
     "TRA and TRB pooled", "off-patient probes peak in T cells: TRA 31% vs TRB 9.5% of rows; off-patient TRA detection rises 3.3% -> 17.7% with depth, above own TRA (7.9%) in the top quartile; TRB-only stays primary",
     "TRA_SPECIFICITY.tsv"),
    ("C22", "Strict TRB example p9 CASTTGATNEKLFF", "UNVERIFIED", "PASS (visual)",
     "no plot", "Fig3: zoom with rings, hops 1-3, same-CDR3 cells, boundaries; ring composition to 250 um",
     "outputs/figures/<run>/Fig3_TCR_centred_zoom"),
    ("C08", "Cell types correspond to McCord lineages", "UNVERIFIED", "CONDITIONAL",
     "9 hand labels incl. Tumor/Epithelial split", "coarse ontology v1 (6 classes); tumour vs epithelium merged (not separable); cluster 10 moved to Epithelial; immune % vs author CD45% Spearman 0.73, PTPRC+ 0.98; p12 immune undercount",
     "CELLTYPE_ONTOLOGY_E1.tsv"),
]

RUNS = [
    ("xenium_shells/20261206_202004_1198733", "1198733", "abd0484", "xenium_shells.py --edge-filter cellcharter+gap",
     "repaired graph + physical shells", "current", "calls: xenium_validation/20261203_121610_login_calls/calls; sheet metadata/xenium_all_samples.tsv"),
    ("standard/GSE300147/20261206_202240_1198733", "1198733", "abd0484", "standardize_xenium + validate_standard.py",
     "standard with repaired shells", "current", "shells 20261206_202004_1198733; legacy standard 20261203_123629_1191412 kept"),
    ("xenium_b2/20261206_203424_1198750", "1198750", "368cd0a", "xenium_boundaries.py + xenium_b2.py (+depth5)",
     "B2 on legacy K=10 niches", "baseline", "niches 20261206_190724_1198545 (sha checked); names metadata/xenium_niches_K10_names.tsv"),
    ("audit/20261206_203409_e1_tcr_annot", "1198749", "117d5d5", "audit_e1_tcr_annot.py", "TRA specificity + annotation audit", "current", "standard 1198733"),
    ("xenium_niches/20261206_203828_1198758", "1198758", "46db977", "xenium_niches.py --label-map coarse", "K scan count / all cells", "scan", "standard 1198733"),
    ("xenium_niches/20261206_203829_1198759", "1198759", "46db977", "xenium_niches.py --fit balanced", "K scan count / balanced", "scan", "standard 1198733"),
    ("xenium_niches/20261206_203828_1198760", "1198760", "46db977", "xenium_niches.py --composition fraction --fit balanced",
     "K scan fraction / balanced", "scan (chosen settings)", "standard 1198733"),
    ("xenium_niches/20261206_204507_1198766", "1198766", "1410f21", "xenium_niches.py K=8 coarse fraction balanced --lopo",
     "unified B1", "current", "standard 1198733; metadata/celltype_coarse_map.tsv"),
    ("xenium_b2/20261206_204839_1198769", "1198769", "names commit", "xenium_boundaries.py + xenium_b2.py (+depth5)",
     "B2 on unified K=8", "current", "niches 1198766 sha 8de8b5bc...; names metadata/xenium_niches_coarseK8_names.tsv"),
    ("xenium_b2/20261206_205417_1198773", "1198773", "names commit", "xenium_boundaries.py + xenium_b2.py (+depth5)",
     "B2 sensitivity: niche 2 epithelial", "sensitivity", "niches 1198766; names metadata/xenium_niches_coarseK8_names_niche2epi.tsv"),
    ("figures/<latest>", "1198780", "be903f3", "e1_figures.py", "Fig1-4 review figures", "current", "B2 1198750 (TRB cells), B2 1198769 (boundaries), niches 1198545 + 1198766"),
]

BOUND = [
    ("tmo_*", "tumour-mass outline", "SPIAT alpha-shape port on Epithelial (coarse) / Tumor (fine) label cells; Border / Inside / Outside; signed distance to nearest Border cell",
     "SPIAT (Python port, not compared to R)", "independent of niches", "border cells within 15 um of the tissue outline flagged tmo_border_on_tissue_edge",
     "where the tumour-cell mass is", "invasive front, histological margin"),
    ("tni_*", "epithelial / non-epithelial niche interface", "compartment = connected epithelial-dominant niche regions (>= 250 cells, filtered graph); interface = graph edge to the other compartment (flag); signed distance to nearest cell of the other compartment (never 0); signed hops",
     "ours (CellCharter component primitive)", "depends on niche run + compartment column; niche 2 sits at the 0.5 cut", "6 sections no epithelial region; min-region sensitivity in summary",
     "position relative to a niche-derived epithelial compartment", "tumour-stroma boundary (tumour vs normal epithelium not separable)"),
    ("nni_*", "niche-niche interface", "boundary cell = filtered-graph neighbour with another niche; distance and hops to nearest other-niche cell; hops NaN when unreachable (never inf)",
     "ours (CellCharter remove_long_links + gap filter)", "depends on niche run", "fraction of boundary cells 30-60%: a texture measure, not a margin",
     "contact between niche types", "tissue compartment boundary"),
    ("distance_to_tissue_edge_um", "tissue outline", "alpha shape (50 um) of all cells", "ours", "independent of labels", "-",
     "edge-effect covariate", "-"),
]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--names", default="metadata/xenium_niches_coarseK8_names.tsv")
    ap.add_argument("--out", default="audit/e1")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    w(rd("b2_1198769", "b2", "b2_tiers.tsv"), a.out, "TCR_TIERS.tsv")
    w(rd("b2_1198769", "b2", "b2_universe.tsv"), a.out, "TCR_UNIVERSE.tsv")
    w(graph_repair(), a.out, "GRAPH_SHELL_REPAIR.tsv")
    w(rd("shells_1198733", "graph_filter_tests.tsv"), a.out, "GRAPH_FILTER_TESTS.tsv")
    w(kscan(), a.out, "B1_K_SCAN.tsv")
    w(niches(a.names), a.out, "NICHES_E1.tsv")
    w(legacy_vs_unified(), a.out, "NICHE_LEGACY_VS_UNIFIED.tsv")
    w(b2_before_after(), a.out, "B2_BEFORE_AFTER.tsv")
    w(tra_specificity(), a.out, "TRA_SPECIFICITY.tsv")
    m, iv = ontology()
    w(m, a.out, "CELLTYPE_ONTOLOGY_E1.tsv")
    w(iv, a.out, "IMMUNE_VS_AUTHOR.tsv")
    w(rd("b2_1198769", "boundaries", "summary.tsv"), a.out, "BOUNDARY_SUMMARY_E1.tsv")
    w(pd.DataFrame(CLAIMS, columns=["claim_id", "claim", "E0_status", "E1_status", "before", "after", "evidence"]), a.out, "CLAIM_AUDIT_E1.tsv")
    w(pd.DataFrame(RUNS, columns=["output", "job", "commit", "code", "purpose", "status", "depends_on"]), a.out, "RUN_MANIFEST_E1.tsv")
    w(pd.DataFrame(BOUND, columns=["field_prefix", "name", "definition", "source_method", "dependence", "qc",
                                   "allowed_claim", "forbidden_claim"]), a.out, "BOUNDARY_DEFINITIONS_E1.tsv")


if __name__ == "__main__":
    main()
