#!/usr/bin/env python3
"""Write the E0 evaluator audit tables (audit/*.tsv) from audit outputs already on disk.

Derived tables (recomputed here from files):
  SAMPLE_QC.tsv               per-section QC from audit_e0.py sample_qc.tsv + flags
  TCR_PROBE_DISCREPANCIES.tsv per (patient, probe) from xenium_probe_validation.py probe_table.tsv +
                              audit_mccord_probes.py value pairing with the published Fig. S10E
  NICHES_COMPARISON.tsv       per legacy K=10 niche: size, patient share, composition, coherence
  CELLTYPE_ONTOLOGY.tsv       per joint cluster: marker-score proposal vs hand label vs coarse class
Curated tables (evidence written in this file, each row cites the file or source checked):
  CLAIM_AUDIT.tsv, METHOD_PROVENANCE.tsv, BOUNDARY_DEFINITIONS.tsv, RUN_MANIFEST.tsv

Nothing is recomputed from raw data. Inputs are the downloaded copies in tacc_reports/audit/.
"""
import argparse
import os

import numpy as np
import pandas as pd


def w(df, out, name):
    p = os.path.join(out, name)
    df.to_csv(p, sep="\t", index=False, float_format="%.4g")
    print(f"{name}: {len(df)} rows")


def sample_qc(e0):
    q = pd.read_csv(os.path.join(e0, "sample_qc.tsv"), sep="\t")
    bal = pd.read_csv(os.path.join(e0, "patient_balance.tsv"), sep="\t")
    q = q.merge(bal[["patient", "tcr_cell_share"]].rename(columns={"tcr_cell_share": "patient_tcr_cell_share"}),
                on="patient", how="left")
    tra = q["tcr_cells_TRA_only"] / q["tcr_cells"].replace(0, np.nan)
    q["tcr_TRA_only_frac"] = tra
    flags = []
    for _, r in q.iterrows():
        f = []
        if r["graph_rows_gt_1mm"] > 0 if pd.notna(r["graph_rows_gt_1mm"]) else False:
            f.append("graph_shell_cross_gap")
        if r["tsi_status"] != "available":
            f.append("tsi_" + r["tsi_status"])
        if r["ts_border_on_tissue_edge_frac"] > 0.5:
            f.append("ts_border_mostly_tissue_edge")
        if r["tcr_cells"] == 0:
            f.append("no_tcr_calls")
        elif r["tcr_cells"] >= 20 and r["tcr_TRA_only_frac"] > 0.6:
            f.append("tcr_TRA_dominant")
        if r["tcr_cells"] < 20:
            f.append("tcr_cells_lt20")
        if r["n_T"] < 300:
            f.append("T_cells_lt300")
        if r["n_excluded"] / r["n_cells"] > 0.2:
            f.append("excluded_cells_gt20pct")
        if r["patient_tcr_cell_share"] > 0.5:
            f.append("patient_dominates_B2")
        flags.append(";".join(f) if f else "none")
    q["flags"] = flags
    return q


def probe_discrepancies(probe_table, compare):
    t = pd.read_csv(probe_table, sep="\t")
    c = pd.read_csv(compare, sep="\t")
    c = c[c["probe"].notna() & (c["probe"] != "")]
    t = t.merge(c[["patient", "probe", "paper_RE", "abs_diff", "paper_panelF", "status"]],
                on=["patient", "probe"], how="left")
    t = t.rename(columns={"status": "value_pairing_status", "relative_enrichment": "ours_RE"})
    paper_patients = set(c["patient"])
    cls = []
    for _, r in t.iterrows():
        if r["count"] == 0:
            cls.append("not_detected")
        elif r["patient"] not in paper_patients:
            cls.append("patient_not_in_paper_FigS10E")
        elif r["kind"] == "matched":
            cls.append({"exact_RE": "value_pair_exact", "paired_RE_differs": "value_pair_differs",
                        "ours_only": "ours_only_not_plotted_by_paper"}.get(r["value_pairing_status"], "unpaired"))
        else:
            cls.append("offpatient_detected_T_peak" if r["ours_RE"] == 1 else "offpatient_detected")
    t["discrepancy_class"] = cls
    t["rule_count_gt5_vs_ge5T_disagree"] = np.where(t["selected"] != t["selected_ge5_T"], "yes", "no")
    t["identity_check"] = "BLOCKED: paper gives values without probe names; pairing is by value only"
    keep = ["patient", "probe", "chain", "kind", "owner_patient", "count", "T_count", "ours_RE", "T_vs_nonT_fold",
            "selected", "selected_ge5_T", "rule_count_gt5_vs_ge5T_disagree", "paper_RE", "abs_diff",
            "paper_panelF", "value_pairing_status", "discrepancy_class", "identity_check"]
    return t[keep]


def niches_comparison(inp, names, e0):
    nb = pd.read_csv(os.path.join(inp, "niche_by_section.tsv"), sep="\t").set_index("niche")
    nc = pd.read_csv(os.path.join(inp, "niche_counts.tsv"), sep="\t").set_index("niche")
    coh = pd.read_csv(os.path.join(inp, "coherence.tsv"), sep="\t")
    nm = pd.read_csv(names, sep="\t", comment="#").set_index("niche")
    share = pd.read_csv(os.path.join(e0, "niche_patient_share.tsv"), sep="\t").set_index("niche")
    rows = []
    for k in nb.index:
        n = nb.loc[k]
        tot = int(n.sum())
        s = share.loc[k]
        top = s.idxmax()
        c = coh[coh["niche"] == k]
        comp = nc.loc[k]
        rows.append(dict(
            niche=k, legacy_name=nm.loc[k, "name"], group=nm.loc[k, "group"], compartment=nm.loc[k, "compartment"],
            n_cells=tot, sections_ge100_cells=int((n >= 100).sum()), patients_ge5pct=int((s >= 0.05).sum()),
            top_patient=top, top_patient_share=float(s.max()),
            patient_specific="yes" if s.max() >= 0.9 else "no",
            dominant_celltype=comp.idxmax(), dominant_mean_count=float(comp.max()), T_mean_count=float(comp["T"]),
            total_mean_count=float(comp.sum()),
            coherence_weighted=float((c["n_cells"] * c["mean_same_niche_neighbours"]).sum() / c["n_cells"].sum()),
            legacy_run="xenium_niches/20261206_190724_1198545 (K=10, commit 69ffb61)",
            unified_B1="PENDING (E2): coarse-ontology refit not run",
            note=("tumour/epithelial expression state of one patient; niche = patient identity" if s.max() >= 0.9
                  else "shared across patients")))
    return pd.DataFrame(rows)


def ontology(cluster_summary, labels):
    cs = pd.read_csv(cluster_summary, sep="\t")
    lab = pd.read_csv(labels, sep="\t", comment="#")
    cs = cs.merge(lab, on="cluster", how="left")
    coarse = {"T": "Lymphoid_T", "B": "Lymphoid_B_plasma", "Myeloid": "Myeloid", "Fibroblast": "Stromal",
              "Endothelial": "Stromal", "Tumor 1": "Malignant_putative", "Tumor 2": "Malignant_putative",
              "Epithelial 1": "Epithelial_putative_nonmalignant", "Epithelial 2": "Epithelial_putative_nonmalignant",
              "exclude": "Excluded"}
    fig4k = {"T": "T cell", "B": "B cell", "Myeloid": "Myeloid cell", "Fibroblast": "Fibroblast",
             "Endothelial": "Endothelial", "Tumor 1": "Tumor 1", "Tumor 2": "Tumor 2",
             "Epithelial 1": "Epithelial 1", "Epithelial 2": "Epithelial 2", "exclude": ""}
    prop2 = {"T": "T", "B": "B", "plasma": "B", "myeloid": "Myeloid", "mast": "Myeloid",
             "endothelial": "Endothelial", "fibroblast": "Fibroblast", "epithelial": "Epithelial",
             "unassigned": "exclude"}
    concern = {
        0: "B markers plus stromal genes (PTGDS, LYVE1, SFRP2/4): B-rich area or segmentation mixing",
        1: "113k cells, median 19 counts, no lineage: excluded; these cells leave holes in neighbourhoods/graphs",
        5: "plasma (TNFRSF17, MZB1) with mast genes (CPA3, MS4A2): mixed; merged into B",
        7: "GPC3 + proliferation; 13 sections but tumour niches built on it are p9-only",
        9: "marker score said myeloid; top genes CLCA2/MYC/EGFR/LY6D are epithelial-tumour; IL7R/S100A12 also present",
        10: "DC genes (FCER1A, CD1C, CD1A, CD1E) plus Tumor 1 genes (GPC3, TOP2A, CENPF): DC/tumour doublets or spillover",
        11: "marker score said myeloid; top genes MFAP5/SERPINB2/KLK11/MYC: tumour assignment by hand",
        12: "marker score said plasma; top genes CXCL10/GDF15/TNFRSF9/ESR1: inflamed tumour state by hand",
        13: "PIGR/SOX2/CYP4B1: epithelium; the niche built on it is p12-only",
        14: "KRT7/PROX1/AR/ESR1/TCF7; 12 sections",
        15: "marker score said endothelial; top genes FGFBP2/ASCL1/SOX2/MYC: tumour by hand",
        16: "marker score said plasma; top genes UPK3B/KLK11/EGFR: tumour by hand",
        17: "marker score said plasma; top genes CSF3/CXCL6/CXCL2/SERPINB3: tumour by hand",
    }
    rows = []
    for _, r in cs.iterrows():
        k = int(r["cluster"])
        hand = r["label"]
        p = prop2.get(r["proposed_label"], r["proposed_label"])
        agree = ("yes" if (p == hand or (p == "Epithelial" and hand.startswith(("Epithelial", "Tumor")))) else "no")
        if hand == "exclude" and k >= 18:
            note = "median 1 count debris: excluded"
        else:
            note = concern.get(k, "")
        rows.append(dict(cluster=k, n_cells=int(r["n_cells"]), median_gene_counts=r["median_gene_counts"],
                         n_sections=int(r["n_sections"]), marker_score_proposal=r["proposed_label"],
                         hand_label=hand, coarse_class=coarse[hand], mccord_fig4k_target=fig4k[hand],
                         proposal_agrees_with_hand=agree, top_genes=r["top_genes"],
                         evidence_level="derived (ours): joint Leiden r0.5 + hand labels; author Xenium labels not released",
                         mapping_to_author_labels="UNVERIFIED", concern=note))
    return pd.DataFrame(rows)


RUNS = [
    ("standard/GSE300147/20261203_123629_1191412", "1191412", "unknown (no git_commit.txt)", "standardize_*.py",
     "standard format, 18 sections", "current", "", "input to every later run"),
    ("xenium_validation/20261201_191026_1187034", "1187034", "cd4de99", "xenium_validation", "first validation", "superseded", "20261201_202434_1187208", ""),
    ("xenium_validation/20261201_202434_1187208", "1187208", "0012da6", "xenium_cluster_all.py",
     "joint Leiden clusters r0.5 (cell labels)", "current", "", "hand labels: metadata/xenium_joint_labels_r0.5.tsv"),
    ("xenium_validation/20261201_213449_1187336", "1187336", "cebafc2", "xenium_probe_validation.py", "probe validation", "superseded", "20261203_114510_login_main", ""),
    ("xenium_validation/20261201_213453_1187337", "1187337", "cebafc2", "xenium_probe_validation.py", "probe validation", "superseded", "20261203_114510_login_main", ""),
    ("xenium_validation/20261203_114149_login_keep_low", "login", "c373876", "xenium_probe_validation.py", "sensitivity: keep cluster 1", "sensitivity", "", ""),
    ("xenium_validation/20261203_114149_login_main", "login", "c373876", "xenium_probe_validation.py", "probe validation", "superseded", "20261203_114510_login_main", ""),
    ("xenium_validation/20261203_114510_login_main", "login", "dc50b7d", "xenium_probe_validation.py",
     "McCord Fig. S10 reproduction (180/85/62)", "current", "", "probe_table.tsv used by audit"),
    ("xenium_validation/20261203_121610_login_calls", "login", "0df68f3", "xenium_probe_validation.py --calls",
     "per-section TCR calls (>=5 T, RE=1, patient pooled)", "current", "", ""),
    ("xenium_shells/20261108_151023_1130524", "1130524", "f69eae1", "xenium_shells.py", "early shells", "superseded", "20261203_121712_1191358", ""),
    ("xenium_shells/20261108_153659_1130551", "1130551", "d1d6848", "xenium_shells.py", "early shells", "superseded", "20261203_121712_1191358", ""),
    ("xenium_shells/20261203_121712_1191358", "1191358", "0df68f3", "xenium_shells.py",
     "A shells: physical rings + Delaunay graph shells", "current_FLAGGED", "",
     "graph shells have no long-edge filter (FAIL beyond ~5 hops); physical rings OK"),
    ("xenium_niches/20261203_200450_1191539", "1191539", "f76015f", "xenium_niches.py", "K scan", "failed", "", "OpenBLAS segfault >64 threads"),
    ("xenium_niches/20261206_185334_1198489", "1198489", "6da78fd", "xenium_niches.py", "K scan 4..16", "current", "", "k_scan.tsv, radius_robustness.tsv"),
    ("xenium_niches/20261206_185858_1198518", "1198518", "6da78fd", "xenium_niches.py", "K=8", "failed", "", "gene panel mismatch 407 vs 399"),
    ("xenium_niches/20261206_185901_1198519", "1198519", "6da78fd", "xenium_niches.py", "K=10", "failed", "", "gene panel mismatch 407 vs 399"),
    ("xenium_niches/20261206_190722_1198544", "1198544", "69ffb61", "xenium_niches.py + xenium_boundaries.py", "K=8", "alternative", "", ""),
    ("xenium_niches/20261206_190724_1198545", "1198545", "69ffb61", "xenium_niches.py + xenium_boundaries.py",
     "K=10 niches + boundaries (legacy B1 baseline)", "current_LEGACY", "", "boundaries built before tsi; see b2 runs"),
    ("xenium_b2/20261206_192718_1198588", "1198588", "77bed32", "xenium_b2.py", "B2", "superseded", "20261206_193102_1198605", ""),
    ("xenium_b2/20261206_193102_1198605", "1198605", "330b7d1", "xenium_b2.py + xenium_boundaries.py (tsi)",
     "B2 TCR-niche relations", "current_FLAGGED", "", "per-patient denominator bug (sections without TCR cells dropped)"),
    ("audit/20261206_195331_1198680", "1198680", "d90210b", "audit_e0.py", "E0 audit", "failed", "20261206_195744_1198691", "crashed on p15 (no shells)"),
    ("audit/20261206_195744_1198691", "1198691", "e37f167", "audit_e0.py", "E0 audit: claims, QC, TCR-blind refit", "current", "",
     "downloaded to tacc_reports/audit/e0_1198691"),
]


def run_manifest():
    return pd.DataFrame(RUNS, columns=["run_folder", "job", "git_commit", "script", "purpose", "status",
                                       "superseded_by", "note"]).assign(
        root="/scratch/10119/ghzheng/spatial_TCR/outputs")


CLAIMS = [
    # id, claim, required_evidence, code, source_input, output, independent_check, observed, status, severity, remedy
    ("C01", "16 raw GSE300147 datasets archived", "corral MANIFEST + raw dirs", "audit_e0.py",
     "data/raw GSE300147; corral MANIFEST.tsv", "claims_observed.tsv", "count dirs; MANIFEST read on login node",
     "16 dirs; MANIFEST 16 rows (compute node cannot read corral)", "PASS", "none", ""),
    ("C02", "18 Xenium sections, 1,186,916 cells", "standard h5ad", "audit_e0.py", "standard/.../1191412",
     "claims_observed.tsv", "recount cells per section", "18; 1186916", "PASS", "none", ""),
    ("C03", "1,069,398 labelled cells; 56,317 T cells", "joint clusters + hand labels", "xenium_cluster_all.py; labels tsv",
     "validation/1187208", "claims_observed.tsv", "recount", "1069398; 56317", "PASS", "none",
     "count reproduces; identity of labels is a separate claim (C08)"),
    ("C04", "438/438 standard-format checks pass", "validator log", "validate_standard.py", "standard run",
     "claims_observed.tsv", "re-read log; code review", "438 passed, 0 failed; validator skips shell checks when files missing, no lognorm check, one self-comparison",
     "PARTIAL", "Minor", "fail loudly on missing files; add lognorm and independent shell checks"),
    ("C05", "McCord Fig. S10E reproduced: 180/85/62 vs paper 173/88/61", "per-probe identities and values",
     "xenium_probe_validation.py; audit_mccord_probes.py", "Supp Table 3 sheet Fig. S10; probe_table.tsv",
     "audit/TCR_PROBE_DISCREPANCIES.tsv", "per-patient counts + Hungarian value pairing",
     "totals close but per patient RE=1 differs (p12 12 vs 6, p9 15 vs 11, p1 7 vs 11); 87/173 exact value pairs, 0/68 non-trivial RE values match; panel F vs fold Spearman 0.315; 7 matched probes we detect are not plotted",
     "PARTIAL", "Major", "call it count-level near-reproduction only; never 'exact'; per-probe identity BLOCKED (paper gives no names)"),
    ("C06", "Selection rule '>=5 T cells' (62) vs 'count > 5' (83)", "paper text vs legend", "xenium_probe_validation.py",
     "paper main text and Fig. S10G legend", "probe_table.tsv", "both rules computed", "over the 9 paper patients: 62 under >=5 T cells, 83 under count > 5 (p10 would add 3 / 9)",
     "PARTIAL", "Minor", "paper's own text and legend disagree; keep both tiers, state which"),
    ("C07", "p10 and p15 analysed like the paper patients", "paper patient list", "xenium_probe_validation.py", "Fig. S10E",
     "probe_table.tsv", "paper columns", "paper Fig. S10E has patients 1,9,12,13,17,19,20,23,28; p10 (3 selected probes, 38 TRA-only cells) is ours only; p15 no calls",
     "PARTIAL", "Minor", "flag p10 calls as not author-validated"),
    ("C08", "Cell types correspond to McCord Fig. 4K lineages", "author Xenium annotation", "metadata/xenium_joint_labels_r0.5.tsv",
     "cluster_summary.tsv", "audit/CELLTYPE_ONTOLOGY.tsv", "marker-score proposal vs hand label; author labels searched (not released)",
     "marker-score proposal disagrees with the hand label for clusters 9,11,12,15,16,17 (all made Tumor 2 by hand); cluster 10 mixes DC and Tumor 1 genes; 113k cells (cluster 1) excluded; Tumor 1 niches are p9-only",
     "UNVERIFIED", "Major", "use a coarse ontology; label tumour states as putative; keep raw clusters"),
    ("C09", "Graph shells (Delaunay hops) describe the local neighbourhood", "edge-length QC per section",
     "xenium_shells.py (no max_edge)", "shells_graph.h5ad", "graph_shell_qc.tsv; SAMPLE_QC.tsv",
     "edge length distribution; dist_max per hop",
     "edge max 1.7-4.3 mm; 259-1445 edges >100 um per section; shell rows >1 mm 22-5315 per section; median p95 dist_max hop 6 = 402 um, hop 10 = 1646 um",
     "FAIL", "Critical", "rebuild graph with long-edge filter, test two-island layout, recompute graph shells only"),
    ("C10", "Physical rings are valid", "ring coverage QC", "xenium_shells.py", "shells_physical", "SAMPLE_QC.tsv",
     "empty-ring fraction; outer coverage", "empty <1%; outer coverage median 0.68-1.0", "PASS", "Minor",
     "report edge coverage with every ring result"),
    ("C11", "K=10 niches are stable (largest K with seed ARI >= 0.9)", "K scan", "xenium_niches.py", "niches/1198489",
     "k_scan.tsv", "re-read scan", "K=10 seed ARI 0.909, halves 0.914, silhouette 0.400; K=12 seed ARI 0.718",
     "PASS", "Minor", "rule is ours, not Dai's; report as a choice"),
    ("C12", "Niches describe shared tissue architecture across patients", "patient share per niche",
     "audit_e0.py", "niches.tsv.gz", "NICHES_COMPARISON.tsv", "patient share",
     "5/10 niches have >=90% of cells from one patient (0,7,9 = p9; 2 = p12; 4 = p13); tumour niches carry patient expression states",
     "FAIL", "Major", "coarse-ontology refit (E2), per-patient ARI and leave-one-patient-out"),
    ("C13", "Niches are TCR-blind", "refit without TCR files", "audit_e0.py tcr_blind refit", "expression.h5ad only",
     "tcr_blind_check.txt", "refit, compare labels", "identical labels, ARI 1.000000", "PASS", "none",
     "T-cell counts remain an input by design; say so"),
    ("C14", "Niche method follows Dai et al. 2025", "paper methods", "xenium_niches.py", "dai.xml (Methods)",
     "METHOD_PROVENANCE.tsv", "read methods text", "24 um radius, centre-cell neighbourhoods, k-means on composition: same; Dai used cell states and merged similar clusters, we use 9 coarse labels and a stability rule for K",
     "PARTIAL", "Minor", "call it 'adapted from Dai'"),
    ("C15", "ts_* = SPIAT tumour-stroma boundary", "SPIAT source + geometry tests", "xenium_boundaries.py tumour_stroma",
     "spiat.xml; SPIAT R source", "BOUNDARY_DEFINITIONS.tsv; SAMPLE_QC.tsv", "border cells within 15 um of tissue edge",
     "alpha rule matches SPIAT source; border on tissue edge 0.37-0.88 in tumour-rich sections (p9 0.88/0.86); no comparison with R SPIAT on test layouts",
     "PARTIAL", "Major", "rename tumour_mass_outline; flag tissue-edge border cells; R vs Python test"),
    ("C16", "tsi_* = tumour-stroma interface", "independent tumour annotation or pathology", "xenium_boundaries.py tsi block",
     "niches K=10", "tsi_components.tsv", "component sizes at 1/10/50/100/250/1000",
     "available in 12/18 sections; tumour-niche vs tumour-label cells differ (p12 8 vs 209; p13_run2 121 vs 877; p1 347 vs 1071; p23 258 vs 1566); depends on K=10 niche choice",
     "PARTIAL", "Major", "call it niche-derived compartment interface (new method); report cutoff sensitivity"),
    ("C17", "B2: 5,121 observations, 4,676 TCR cells, 17 sections, 10 patients, 65 clonotype labels", "B2 tables",
     "xenium_b2.py", "b2/1198605", "claims_observed.tsv", "recount", "5121; 4676; 17; 10; 65 (TRB 33, TRA 32); 430 cells with >1 observation, 380 with TRA+TRB",
     "PASS", "Minor", "TRA+TRB in one cell is not a paired TCR; say so"),
    ("C18", "B2 field completeness 100%", "per-field completeness", "xenium_b2.py", "b2 summary", "claims_observed.tsv",
     "recompute", "1.0, but ts_region is filled for every cell, so 'complete' is nearly vacuous", "PARTIAL", "Minor",
     "define completeness on fields that can be missing"),
    ("C19", "73% of TCR cells tumour side, 18% exactly on the interface, 89% inside ts", "per-patient fractions",
     "xenium_b2.py", "b2 obs", "claims_observed.tsv", "recompute; distance == 0",
     "0.729 / 0.178 / 0.893 reproduce, but 0.178 is the interface flag, zero-distance fraction is 0.0; ts inside includes Border; p9 holds 65.5% of TCR cells",
     "FAIL", "Major", "reword (flag, not distance); report per patient; no pooled claim"),
    ("C20", "B-rich niche enriched for TCR cells in 5/9 patients (median 1.06)", "per-patient denominators",
     "xenium_b2.py per-patient block", "b2_niche_enrichment_by_patient.tsv", "code review", "read code",
     "sec2pat built from observations: sections without TCR cells drop from the denominator",
     "UNVERIFIED", "Major", "fix denominator, add null model, rerun (E3)"),
    ("C21", "TRA probe calls identify patient clonotypes", "off-patient detection by chain",
     "xenium_probe_validation.py", "probe_table.tsv", "TCR_PROBE_DISCREPANCIES.tsv", "off-patient probes with RE=1 by chain",
     "off-patient TRA probes peak in T cells far more than TRB (p15 19/50 vs 2/27; p19 14/36 vs 1/18; p23 13/37 vs 1/19; p10 10/29 vs 1/21); TRA-only cells: p1 203/233, p10 38/38",
     "FAIL", "Major", "TRB-only primary tier; TRA as exploratory; off-patient matrices per section and cell type (E1)"),
    ("C22", "Strict TRB example p9 CASTTGATNEKLFF", "whole-section and zoom plots", "-", "-", "-", "not checked in E0",
     "", "UNVERIFIED", "Minor", "E4 visual"),
    ("C23", "Brain-met Visium spatial TRB matched to scTCR TRA", "barcode/patient linkage", "-", "-", "-", "not audited in E0",
     "", "UNVERIFIED", "Minor", "audit before any second-platform use"),
    ("C24", "Boundaries are histological tumour-stroma margins", "registered H&E / pathology review", "-", "-", "-",
     "searched for registered H&E", "none available", "UNVERIFIED", "Major", "no histology wording anywhere"),
]


def claim_audit():
    return pd.DataFrame(CLAIMS, columns=["claim_id", "claim", "required_evidence", "code_function", "source_input",
                                         "output_path", "independent_check", "observed_value", "status", "severity",
                                         "remedy"])


PROV = [
    # parameter, author, reference, source_snippet_function, version, original, ours, difference, reason, validation, class
    ("Neighbourhood radius", "Dai et al. 2025", "doi:10.1038/s41588-025-02353-5",
     "Methods: 'cells whose centroid lies within 200 pixels (24 um) of the centroid of the center cell'", "published",
     "24 um, centre included", "24 um, centre included (--radius 24)", "none", "", "radius robustness 12/24/48 um: Spearman 0.65-0.93 per section",
     "faithful reproduction"),
    ("Neighbourhood features", "Dai et al. 2025", "doi:10.1038/s41588-025-02353-5",
     "Methods: k-means 'based on the cell-by-cell state composition matrix'", "published",
     "cell-state composition (fine states)", "counts of 9 coarse labels (hand labels)", "coarser labels; our labels",
     "author Xenium labels unavailable", "TCR-blind refit identical", "documented adaptation"),
    ("Niche clustering", "Dai et al. 2025", "doi:10.1038/s41588-025-02353-5",
     "Methods: 'Multiple resolutions were tested ... clusters with similar structures were combined'", "published",
     "k-means, several K, merge similar clusters", "k-means fit on 200k-cell subsample, n_init 10, all cells assigned; K by stability",
     "subsample fit; no merge step yet", "1.07M cells", "seed and half-split ARI", "documented adaptation"),
    ("K selection", "ours", "METHODS.md (local)", "xenium_niches.py --k-range", "69ffb61", "not specified by Dai",
     "largest K with seed ARI >= 0.9 -> K=10", "new rule", "stability", "K scan 4-16 (1198489)", "new method"),
    ("10-NN windows", "Schurch et al. 2020", "doi:10.1016/j.cell.2020.07.005",
     "'window ... consisting of the 10 nearest neighboring cells (including the center cell)'", "published",
     "10 NN incl. centre, frequencies, k-means", "available as --neighbors knn --k 10 --composition fraction; not in accepted run",
     "not run", "", "none", "documented adaptation (option only)"),
    ("BuildNicheAssay", "Satija lab (Seurat)", "https://satijalab.org/seurat/reference/buildnicheassay",
     "utilities.R BuildNicheAssay: FindNeighbors(coords, k=neighbors.k=20); ScaleData; kmeans(nstart=30, centers=niches.k=4)",
     "Seurat v5 source read", "20 NN, scaled, kmeans nstart 30", "not used", "not equivalent (radius vs kNN, unscaled counts)",
     "", "source read", "unsupported claim if called equivalent"),
    ("Long-edge removal", "CellCharter", "cellcharter gr.remove_long_links",
     "remove_long_links(distance_percentile=99.0)", "source read (cc_build.py)", "drop edges above the global 99th percentile",
     "reimplemented for niche_* boundaries; NOT applied to graph shells", "graph shells unfiltered",
     "", "edge QC shows mm-long edges remain in shells", "documented adaptation (boundaries); missing (shells)"),
    ("Component filter", "CellCharter", "cellcharter gr.connected_components",
     "connected_components(min_cells=250)", "source read (cc_build.py)", "configurable component filter",
     "tumour-niche components >= 250 cells define the tsi tumour compartment", "used as a compartment rule",
     "remove speckle", "cutoff table 1/10/50/100/250/1000 (tsi_components.tsv)",
     "documented adaptation; smaller components are not biologically absent"),
    ("Alpha hull", "SPIAT (Feng et al.)", "SPIAT R package identify_bordering_cells / get_polygon",
     "alpha <- 60 if n<200; 90 if n>5000; else (n-300)/160+60 (input units)", "source read (spiat.xml + R)",
     "alphahull::ahull, border = hull vertices", "Python alpha shape (Delaunay triangles circumradius < alpha, um)",
     "independent port; same boundary points in theory", "no R in env", "not compared with R SPIAT on test layouts",
     "documented adaptation (unvalidated)"),
    ("Border vs inside", "SPIAT", "SPIAT define_structure / point.in.polygon", "Border overrides Inside", "source read",
     "Border, Inside, Outside", "same; ts_inside count includes Border cells", "count definition", "", "code review",
     "documented adaptation"),
    ("R_BC quality check", "SPIAT", "R_BC", "bordering / total reference cells; no cutoff", "source read",
     "reported per sample", "not computed", "missing", "", "none", "missing"),
    ("tsi interface", "ours", "METHODS.md (local)", "xenium_boundaries.py tsi block", "330b7d1",
     "none (no published method)", "tumour niches {0,1,3,7,9} vs rest; components >= 250; signed distance and hops",
     "new", "no independent tumour annotation", "cutoff table only", "new method"),
    ("niche_* boundaries", "ours with CellCharter primitives", "cellcharter graph utilities",
     "Delaunay + remove_long_links p99; boundary = cell with a neighbour in another niche", "69ffb61",
     "-", "as stated", "new composition", "", "none", "new method"),
    ("T cell identity", "McCord et al. 2026", "Sci Immunol (PMC13138865)",
     "single T cell cluster from author clustering", "author clustering not released", "author cluster",
     "joint Leiden r0.5 cluster 6", "different clustering", "author labels unavailable",
     "per-probe RE values not reproduced (0/68 non-trivial)", "documented adaptation"),
    ("Relative enrichment", "McCord et al. 2026", "Fig. S10 legend",
     "'TCR frequency across gene expression clusters was normalized to the maximum value for that probe'",
     "published", "freq per cluster / max", "freq per merged hand label / max; sections pooled per patient",
     "clusters merged by label", "", "87/173 exact value pairs", "documented adaptation"),
    ("Probe selection", "McCord et al. 2026", "main text vs Fig. S10G legend",
     "'detected in at least five T cells' vs 'count > 5 and relative enrichment = 1'", "published",
     "ambiguous", ">=5 T cells (62) primary; count>5 (83) reported", "rule ambiguity in source", "",
     "both computed", "documented adaptation"),
    ("Graph shells", "ours", "METHODS.md (local)", "xenium_shells.py graph shells", "0df68f3",
     "-", "Delaunay hops 1..25 with no edge filter", "-", "", "FAIL: cross-gap edges", "new method (defective)"),
    ("Physical rings", "ours", "METHODS.md (local)", "xenium_shells.py physical rings", "0df68f3", "-",
     "annuli in um", "-", "", "empty <1%", "new method"),
    ("Segmentation, transcripts", "10x Xenium Onboard Analysis (authors' runs)", "GSE300147", "cell_boundaries, transcripts",
     "as deposited", "as deposited", "as deposited", "none", "", "cell counts reproduce", "faithful reproduction"),
]


def provenance():
    return pd.DataFrame(PROV, columns=["method_parameter", "author", "reference", "source_snippet_function", "version",
                                       "original_parameter", "ours", "difference", "reason", "validation",
                                       "classification"])


BOUND = [
    ("ts_*", "tumour_mass_outline", "Alpha shape of tumour-label cells (SPIAT rule for alpha, um); Border = shape boundary vertices; Inside/Outside by triangle membership; signed distance to nearest Border cell",
     "SPIAT (Python port)", "documented adaptation (unvalidated vs R)", "hand-labelled Tumor 1/2 cells",
     "alpha SPIAT rule; n_to_exclude 10; sensitivity alpha 45, 180", "um",
     "computed in every section with tumour cells", "outline follows the tissue edge where tumour reaches it (0.37-0.88 of border cells within 15 um of tissue edge in tumour-rich sections); depends on hand labels",
     "distance to the tumour-cell mass outline", "tumour-stroma margin, invasive front, histology",
     "SAMPLE_QC ts_border_on_tissue_edge_frac"),
    ("tsi_*", "niche_compartment_interface", "Tumour compartment = connected tumour-niche regions (niches 0,1,3,7,9) of >= 250 cells; signed distance to the nearest cell on the other side; signed graph hops",
     "ours (CellCharter component primitive)", "new method", "K=10 niche labels", "min_region_cells 250; tumour niche set from metadata/xenium_niches_K10_names.tsv",
     "um, hops", "12/18 sections; other 6 = no_tumour_region", "depends on K and niche naming; small tumour regions become tumour_fragment; no distance is ever 0 (flag != distance)",
     "position relative to a niche-derived tumour compartment", "tumour-stroma boundary, pathology",
     "tsi_components.tsv; SAMPLE_QC tsi_status"),
    ("niche_*", "niche_niche_contact", "Cell is a boundary cell if a Delaunay neighbour (edges above section p99 removed) has another niche; distance/hops to nearest other-niche cell",
     "ours (CellCharter remove_long_links primitive)", "new method", "K=10 niche labels", "Delaunay; p99 long-edge removal",
     "um, hops", "all sections", "hops contain inf for unreachable cells; long edges below p99 can remain", "contact between niches",
     "tissue compartments", "SAMPLE_QC; code review"),
]


def boundaries():
    return pd.DataFrame(BOUND, columns=["field_prefix", "proposed_name", "definition", "source_method", "classification",
                                        "reference_cells", "parameters", "units", "availability", "failure_modes",
                                        "allowed_claim", "forbidden_claim", "evidence"])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--audit", default="tacc_reports/audit", help="downloaded audit folder")
    ap.add_argument("--names", default="metadata/xenium_niches_K10_names.tsv")
    ap.add_argument("--labels", default="metadata/xenium_joint_labels_r0.5.tsv")
    ap.add_argument("--out", default="audit")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    e0 = os.path.join(a.audit, "e0_1198691")
    inp = os.path.join(a.audit, "inputs")
    w(sample_qc(e0), a.out, "SAMPLE_QC.tsv")
    w(probe_discrepancies(os.path.join(a.audit, "probe_table_20261203.tsv"),
                          os.path.join(a.audit, "mccord_probe_compare_probes.tsv")), a.out, "TCR_PROBE_DISCREPANCIES.tsv")
    w(niches_comparison(inp, a.names, e0), a.out, "NICHES_COMPARISON.tsv")
    w(ontology(os.path.join(inp, "cluster_summary_r0.5.tsv"), a.labels), a.out, "CELLTYPE_ONTOLOGY.tsv")
    w(claim_audit(), a.out, "CLAIM_AUDIT.tsv")
    w(provenance(), a.out, "METHOD_PROVENANCE.tsv")
    w(boundaries(), a.out, "BOUNDARY_DEFINITIONS.tsv")
    w(run_manifest(), a.out, "RUN_MANIFEST.tsv")


if __name__ == "__main__":
    main()
