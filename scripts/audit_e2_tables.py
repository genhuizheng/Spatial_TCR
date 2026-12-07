#!/usr/bin/env python3
"""E2 audit tables (audit/e2/*.tsv) from the local copies of the E2 runs in tacc_reports/e2/.

Read-only on tacc_reports/; writes audit/e2/ only. Every table is a selection / reshaping of a run
output; nothing is recomputed except summaries stated in the column names.
"""
import os

import numpy as np
import pandas as pd

R = "tacc_reports/e2"
OUT = "audit/e2"
RUNS = dict(annot="annot_1198852", tcr="tcr_1198908", b1="b1cmp_1198882", pilot="pilot_1198911", fig="fig_1198994")
NULLS = ["section", "depth5", "propensity5", "tile250", "clone_block"]


def rd(run, f, **kw):
    return pd.read_csv(os.path.join(R, RUNS[run], f), sep="\t", **kw)


def w(df, name):
    df.to_csv(os.path.join(OUT, name), sep="\t", index=False, float_format="%.4g")
    print(f"{name}: {len(df)} rows")


def main():
    os.makedirs(OUT, exist_ok=True)
    # annotation
    A = rd("annot", "ambiguity_by_cluster.tsv", dtype={"cluster": str}).merge(
        rd("annot", "centroid_consistency_by_cluster.tsv", dtype={"cluster": str}).drop(columns=["cells"]), on=["cluster", "coarse"])
    A = A.rename(columns={"confident": "marker_confident", "ambiguous": "marker_ambiguous", "weak": "marker_weak",
                          "agree": "profile_agrees_own_class", "median_margin": "profile_median_margin"})
    A["note"] = np.where(A["cluster"] == "10", "DC markers intrinsic (FCER1A/CD1A/CD1C/CD1E); kept ambiguous", "")
    w(A, "ANNOTATION_BY_CLUSTER_E2.tsv")
    w(rd("annot", "denominators_vs_author.tsv"), "DENOMINATORS_VS_AUTHOR_E2.tsv")
    w(rd("annot", "lowcount_summary.tsv"), "LOWCOUNT_E2.tsv")
    H = rd("annot", "hpv16_by_section_class.tsv", dtype={"patient": str})
    Hp = H[H["cls"].isin(["Epithelial", "T", "Fibroblast", "Myeloid"])].pivot_table(index="patient", columns="cls", values="hpv16_ge2", aggfunc="mean")
    Hp.columns = [f"hpv16_ge2_{c}" for c in Hp.columns]
    Hp = Hp.reset_index().merge(H.drop_duplicates("patient")[["patient", "p16_status", "site"]], on="patient", how="left")
    Hp["epithelial_over_T"] = Hp["hpv16_ge2_Epithelial"] / Hp["hpv16_ge2_T"].replace(0, np.nan)
    Hp["usable_as_tumour_marker"] = np.where((Hp["hpv16_ge2_Epithelial"] >= 0.5) & (Hp["epithelial_over_T"] >= 3), "yes (epithelium-specific)",
                                             np.where(Hp["hpv16_ge2_Epithelial"] >= 0.5, "present but not epithelium-specific", "no"))
    w(Hp.sort_values("patient", key=lambda s: s.astype(int)), "HPV16_BY_PATIENT_E2.tsv")
    S = rd("annot", "spillover.tsv")
    w(S, "SPILLOVER_E2.tsv")
    # detection
    G = rd("tcr", "detect_glm.tsv")
    w(G[G["cluster"] == "tile"].drop(columns=["cluster"]), "DETECTION_GLM_E2.tsv")
    w(rd("tcr", "detect_by_section.tsv"), "DETECTION_BY_SECTION_E2.tsv")
    w(rd("tcr", "probe_detection_summary.tsv"), "PROBE_SPECIFICITY_E2.tsv")
    M = rd("tcr", "missed_tcr_cells.tsv")
    w(M.groupby("is_T")[["cells", "own_valid_probe_ge1", "own_valid_TRB_ge1", "T_like", "T_like_with_own_valid"]].sum().reset_index(),
      "MISSED_TCR_CELLS_E2.tsv")
    # B2 units
    U = rd("tcr", "units_tests.tsv")
    base = U[U["null"] == "section"][["subset", "unit", "feature", "family", "n_patients", "n_clonotypes", "n_tcr_cells", "observed",
                                      "boot_ci_lo", "boot_ci_hi", "lopo_min", "lopo_max", "patients_delta_gt0", "patients_delta_lt0"]]
    P = U.pivot_table(index=["subset", "unit", "feature"], columns="null", values="p_perm").add_prefix("p_").reset_index()
    Q = U.pivot_table(index=["subset", "unit", "feature"], columns="null", values="q_bh").add_prefix("q_").reset_index()
    B = base.merge(P, on=["subset", "unit", "feature"]).merge(Q, on=["subset", "unit", "feature"])
    B["passes_all_nulls_p05"] = (B[[f"p_{n}" for n in NULLS]] < 0.05).all(axis=1)
    B["passes_section_depth_propensity_p05"] = (B[["p_section", "p_depth5", "p_propensity5"]] < 0.05).all(axis=1)
    B["status"] = "exploratory"
    w(B, "B2_UNITS_E2.tsv")
    w(rd("tcr", "clonotype_dispersion.tsv"), "CLONOTYPE_DISPERSION_E2.tsv")
    w(rd("tcr", "units_patient_support.tsv"), "B2_PATIENT_SUPPORT_E2.tsv")
    w(rd("tcr", "tcr_environment_uncertainty.tsv"), "TCR_ENVIRONMENT_UNCERTAINTY_E2.tsv")
    w(rd("tcr", "tcr_environment_dictionary.tsv"), "TCR_ENVIRONMENT_DICTIONARY_E2.tsv")
    # B1
    w(rd("b1", "b1_variant_summary.tsv").drop(columns=["folder"]), "B1_VARIANTS_E2.tsv")
    ps = rd("b1", "b1_patient_share.tsv"); gr = rd("b1", "b1_gene_reproducibility.tsv"); de = rd("b1", "b1_density_edge.tsv")
    N = ps[ps["run"] == "reference"].merge(gr[gr["run"] == "reference"].drop(columns=["run"]), on="niche", how="left") \
        .merge(de[de["run"] == "reference"].drop(columns=["run", "cells"]), on="niche", how="left")
    nm = pd.read_csv("metadata/xenium_niches_coarseK8_names.tsv", sep="\t", comment="#")[["niche", "name"]]
    w(nm.merge(N, on="niche"), "B1_NICHES_REFERENCE_E2.tsv")
    w(rd("b1", "b1_margin_edge.tsv"), "B1_MARGIN_EDGE_DENSITY_E2.tsv")
    w(rd("b1", "b1_lopo_by_patient.tsv"), "B1_LOPO_BY_PATIENT_E2.tsv")
    # geometry
    w(rd("fig", "geometry_examples.tsv"), "GEOMETRY_EXAMPLES_E2.tsv")
    # pilot
    w(rd("pilot", "pilot_sections.tsv"), "PILOT_GSE328481_SECTIONS_E2.tsv")
    w(rd("pilot", "pilot_structure_balanced.tsv"), "PILOT_GSE328481_STRUCTURE_E2.tsv")
    # manifest
    man = []
    for k, d in RUNS.items():
        gc = os.path.join(R, d, "git_commit.txt")
        man.append(dict(step=k, local=os.path.join(R, d), job=d.split("_")[-1], commit=open(gc).read().strip()[:7] if os.path.exists(gc) else ""))
    w(pd.DataFrame(man), "RUN_MANIFEST_E2.tsv")


if __name__ == "__main__":
    main()
