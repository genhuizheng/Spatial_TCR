"""Atlas v2 methodological audit: build the five evidence TSVs (local, read-only on inputs).

Inputs : tacc_reports/audit_v2/*.tsv  (local copy of TACC outputs/audit_v2/20261208_login_r1/, written by
         scripts/audit_v2.py on the login node, read-only over the canonical runs of atlas v1
         outputs/atlas/20261208_161453_1204264); patient/section counts from logs/adhoc/audit_v2_counts.py.
Outputs: metadata/audit_v2/{TCR_FILTER_LINEAGE, AUTHOR_VS_OURS_METHODS, SHELL_PROCESSING_AUDIT,
         NICHE_COMPARABILITY, ATLAS_COUNTS_RECONCILIATION}.tsv

Every number below is either read from an audit table here or copied from a line of a canonical run log/table that is
cited in the row. Nothing is recomputed from expression data in this script.
"""
import os
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
AUD = os.path.join(ROOT, "tacc_reports", "audit_v2")
OUT = os.path.join(ROOT, "metadata", "audit_v2")
os.makedirs(OUT, exist_ok=True)
AUDIT_RUN = "outputs/audit_v2/20261208_login_r1"
ATLAS = "outputs/atlas/20261208_161453_1204264"
SCRIPT = "scripts/audit_v2.py"


def rd(name):
    return pd.read_csv(os.path.join(AUD, name), sep="\t")


L = rd("obs_lineage.tsv")
LA = L[L["section"] == "ALL"].set_index("atlas_group")
XL = rd("xenium_lineage.tsv")
SP = rd("spot_tcr_specificity.tsv")
BE = rd("bead_trb_evidence.tsv")
CI = rd("clonotype_identity.tsv").set_index("atlas_group")
SH = rd("shell_profile.tsv")
B1 = rd("b1_composition.tsv").set_index("atlas_group")
B2 = rd("b2_reference.tsv").set_index("atlas_group")
GC = rd("gene_coverage.tsv").set_index("atlas_group")
LN = rd("lognorm_check.tsv").set_index("atlas_group")
INT = rd("atlas_integrity.tsv")

RUNS = {  # standard / B1 / B2 run ids (metadata/run_registry.tsv, all canonical in atlas v1)
    "GSE300147": ("1198733", "1198804", "1198908"),
    "GSE328481": ("1199136", "1199186", "1199201"),
    "GSE179572": ("1200156", "1200161", "1200164"),
    "GSE238071": ("1200320", "1200501", "1200507"),
    "SCP1348:DAB-RCC": ("1200949", "1201096", "1201150"),
    "SCP1348:CHY-MEL": ("1201341", "1201505", "1201924"),
}
PATIENTS = {"GSE300147": (10, 17), "GSE328481": (11, 11), "GSE179572": (6, 6), "GSE238071": (9, 9),
            "SCP1348:DAB-RCC": (1, 4), "SCP1348:CHY-MEL": (1, 7)}  # (patients, sections) in atlas_index.parquet


def i(v):
    return int(round(float(v)))


def pct(a, b):
    return "" if not b else f"{100.0 * a / b:.1f}%"


def write(df, name, header):
    p = os.path.join(OUT, name)
    with open(p, "w", encoding="utf-8", newline="\n") as fh:
        for h in header:
            fh.write("# " + h + "\n")
        df.to_csv(fh, sep="\t", index=False, lineterminator="\n")
    print(p, len(df))


# ---------------------------------------------------------------- 1. TCR_FILTER_LINEAGE
rows = []


def lin(ds, grp, layer, step, cls, crit, n_in, n_out, units, in_atlas, just, src, script, run):
    rows.append(dict(dataset=ds, atlas_group=grp, layer=layer, step=step, filter_class=cls, criterion=crit,
                     observations_in=n_in, observations_retained=n_out,
                     retained_pct_of_previous=pct(n_out, n_in) if isinstance(n_in, int) and isinstance(n_out, int) else "",
                     units_retained=units, atlas_role=in_atlas, justification=just, evidence_source=src,
                     script=script, run_id=run))


# Xenium (GSE300147)
x = XL.copy()
own = x[x.probe_owner == "own_patient"]
x_tot = i(x.detections.sum())
x_own = i(own.detections.sum())
x_valid = i(own[own.probe_valid].detections.sum())
x_T = i(own[own.probe_valid & own.in_t_cluster].detections.sum())
x_T_trb = i(own[own.probe_valid & own.in_t_cluster & (own.chain == "TRB")].detections.sum())
x_nonT = x_valid - x_T
xs = "outputs/standard/GSE300147/20261206_202240_1198733/<section>/tcr_observations.parquet; " + AUDIT_RUN + "/xenium_lineage.tsv"
g = "GSE300147"
lin(g, g, "source evidence", "X0", "technology", "Xenium Onboard Analysis decodes the patient-specific CDR3 probes and assigns transcripts to segmented cells (vendor quality filter; cell_feature_matrix)",
    "", x_tot, i(LA.loc[g, "std_units"]), "not in atlas (standard table only)",
    "Every probe detection in a cell, 17 sections with TCR-bearing cells (p15_run1 has none and is absent from the atlas)", xs, "scripts/xenium_to_standard.py", RUNS[g][0])
lin(g, g, "author-processed call", "X1", "author calling", "probe owner = the section's patient (probes were designed per patient; other-patient probes are a negative control)",
    x_tot, x_own, "", "not in atlas; other-patient detections kept in the standard table as off-target control",
    f"{x_tot - x_own} other-patient detections (TRA {i(x[(x.probe_owner=='other_patient')&(x.chain=='TRA')].detections.sum())}, TRB {i(x[(x.probe_owner=='other_patient')&(x.chain=='TRB')].detections.sum())}); per-1000-cell rate in T cells 1.3-6.0 vs 1.5-2.9 in non-T (e2 probe_detection_summary.tsv) = off-target background", xs + "; outputs/e2_tcr/20261206_213638_1198908/probe_detection_summary.tsv", "scripts/xenium_to_standard.py", RUNS[g][0])
lin(g, g, "author-processed call", "X2", "author calling (reproduced)", "probe validity: detected in >= 5 T-cluster cells and RE(T) = 1, per patient, runs pooled (McCord 2026 rule, mccord2026_ge5T_RE1_patient_pooled)",
    x_own, x_valid, "", "not in atlas unless X3 also holds",
    f"{x_own - x_valid} own-patient detections of probes that fail the rule; reproduced from the paper legend (the legend's 'count > 5' variant gives 83 probes and is not used)", xs, "scripts/xenium_to_standard.py", RUNS[g][0])
lin(g, g, "atlas-derived", "X3", "our added (T-cell gate on our clustering)", "valid own probe in a cell of the joint-Leiden T cluster (cluster 6 of 34, resolution 0.5, 399 shared genes) = tcr_bearing_cell",
    x_valid, x_T, i(LA.loc[g, "atlas_units"]), "atlas rows (all 5,121); tier_TRB = 2,257 is tier_primary",
    f"{x_nonT} valid own-probe detections in non-T cells are excluded from the atlas (TRA {i(own[own.probe_valid & ~own.in_t_cluster & (own.chain=='TRA')].detections.sum())}, TRB {i(own[own.probe_valid & ~own.in_t_cluster & (own.chain=='TRB')].detections.sum())}). This is the only platform where a T gate removes rows rather than flagging them; the T cluster is ours, not the authors'", xs, "scripts/xenium_to_standard.py; scripts/xenium_b2.py (T[T.tcr_bearing_cell])", RUNS[g][0] + "; " + RUNS[g][2])
lin(g, g, "atlas-derived", "X4", "our added (flag)", "tier_TRB (TRB probes) = tier_primary; tier_strict_TRB (probe T excess above every same-chain other-patient probe)",
    x_T, x_T_trb, i(LA.loc[g, "atlas_tier_primary_units"]), "flag only",
    f"strict TRB {i(LA.loc[g,'atlas_tier_strict_TRB'])}; TRA rows ({x_T - x_T_trb}) are kept and flagged", ATLAS + "/atlas_index.parquet", "scripts/atlas_build.py", "1204264")

# Stereo (GSE328481)
g = "GSE328481"
s = LA.loc[g]
ss = "outputs/standard/GSE328481/20261206_233204_stereo_std/<section>/tcr_observations.parquet; " + AUDIT_RUN + "/obs_lineage.tsv"
lin(g, g, "source evidence", "S0", "technology", "XCR reads placed in CellBin2 nucleus polygons dilated 10 px (point-in-polygon); reads not deposited", "", "", "", "not available", "Read-level XCR evidence is not in GEO; only the authors' per-bin CDR3 is", "GEO GSE328481 per-patient h5ad (TRAcdr3aa / TRBcdr3aa)", "", "")
lin(g, g, "author-processed call", "S1", "author calling", "MiXCR read vote per cell bin, best-supported CDR3 per chain (TRAcdr3aa / TRBcdr3aa); no radius", "", i(s.std_obs), i(s.std_units),
    "atlas rows (all)", f"TRB {i(s.std_TRB)}, TRA {i(s.std_TRA)}; count is NaN (not deposited)", ss, "scripts/stereo_xcr_to_standard.py", RUNS[g][0])
lin(g, g, "author-processed call", "S2", "author downstream", "authors analyse TRA/TRB only in bins labelled Tcell (TACCO transfer from GSE148071) = tier_T",
    i(s.std_obs), i(s.std_tier_T), "", "flag only (rows outside tier_T stay)", "Authors report 25-50% of XCR signal in non-T/B bins; we keep those rows with origin_evidence", ss, "scripts/stereo_xcr_to_standard.py", RUNS[g][0])
lin(g, g, "atlas-derived", "S3", "our added (flag)", "tier_T_supported = tier_T or T transcripts in the bin", i(s.std_obs), i(s.std_tier_T_supported), "", "flag only", "", ss, "scripts/stereo_xcr_to_standard.py", RUNS[g][0])
lin(g, g, "atlas-derived", "S4", "our added (flag)", "tier_primary = tier_T and chain TRB", i(s.std_tier_T), i(s.atlas_tier_primary), i(s.atlas_tier_primary_units), "flag only (B2 primary rows)",
    f"non-T TRB origin: clone seen in T {i(s.atlas_TRB_origin_nonT_label_clone_seen_in_T)}, T transcripts {i(s.atlas_TRB_origin_nonT_label_T_transcripts)}, same clone T <= 20 um {i(s.atlas_TRB_origin_nonT_label_near_same_clone_T)}, unexplained {i(s.atlas_TRB_origin_nonT_label_unexplained)}", ATLAS + "/atlas_index.parquet", "scripts/atlas_build.py", "1204264")

# Visium (GSE179572)
g = "GSE179572"
s = LA.loc[g]
v = SP[SP.atlas_group == g]
v_rows = i(v.raw_TRB_rows.sum())
v_in = i(v.raw_TRB_umis_in_tissue.sum())
v_off = i(v.raw_TRB_umis_off_tissue.sum())
vs = "outputs/visium_tcr/<pt>/spot_clone_long.tsv; " + AUDIT_RUN + "/spot_tcr_specificity.tsv"
lin(g, g, "source evidence", "V0", "technology (reproduced)", "MiXCR 3.0.13 analyze shotgun on R2; spot barcode + UMI from R1; each exact (barcode, UMI) counted once (Hudson spatialTCR combine_counts.py port, matches the authors' test set 357 clones / 2,822 UMIs)",
    "", v_rows, "", "not in atlas", f"TRB UMIs in tissue {v_in}, off tissue {v_off}; no UMI threshold, no productive filter, no T gate in the authors' pipeline", vs, "scripts/visium_tcr_counts.py", "")
lin(g, g, "author-processed call", "V1", "technical integrity (ours)", "in-tissue spots only (tissue_positions in_tissue = 1); TRB; group by (barcode, CDR3 nt)",
    "", i(s.std_obs), i(s.std_units), "atlas rows (all)",
    f"Hudson code reads tissue_positions without in_tissue, so the authors' table also counts off-tissue barcodes; off-tissue TRB UMI per barcode 0.0007-0.031 vs 0.001-1.16 per in-tissue spot (3-37x)", vs, "scripts/visium_to_standard.py", RUNS[g][0])
lin(g, g, "atlas-derived", "V2", "our added (marker gate, flag)", "ref_T = CD3D+CD3E+CD3G+CD2+CD247 UMIs >= 1 in the spot = tier_T = tier_primary", i(s.std_obs), i(s.std_tier_T), i(s.atlas_tier_primary_units), "flag only (B2 primary rows)",
    "Not an author rule; a 55 um spot holds ~1-10 cells and T-marker capture is depth-limited, so absence is not evidence against a call", vs, "scripts/visium_to_standard.py", RUNS[g][0])
lin(g, g, "atlas-derived", "V3", "our added (flag)", "tier_T_supported = ref_T or TR transcripts in the spot; tier_sc_linked = exact TRB CDR3 nt in the patient's scTCR (MiXCR 4.7.0)",
    i(s.std_obs), i(s.std_tier_T_supported), "", "flag only", f"sc_linked {i(s.std_tier_sc_linked)} ({pct(i(s.std_tier_sc_linked), i(s.std_obs))}); patient-mismatched nt matches 0 in all 18 pairs", vs + "; outputs/sctcr_link/spot_links.tsv", "scripts/visium_to_standard.py", RUNS[g][0])

# SPTCR (GSE238071)
g = "GSE238071"
s = LA.loc[g]
sp = SP[SP.atlas_group == g]
raw_in = i(sp.raw_TRB_umis_in_tissue.sum(skipna=True))
raw_ge2 = i(sp.raw_TRB_rows_expr_ge2_in_tissue.sum(skipna=True))
sps = "outputs/standard/GSE238071/20261207_111706_1200320/<section>/tcr_observations.parquet, tcr_source_raw.parquet; " + AUDIT_RUN + "/spot_tcr_specificity.tsv"
lin(g, g, "source evidence", "P0", "technology", "long-read SPTCR-seq: scTagger barcode (ED <= 2), RATTLE/SPOA consensus, IgBLAST, UMI-tools directional; per-sample GEO CSV (TRA/TRB/TRD/TRG rows)",
    "", "", "", "not in atlas (tcr_source_raw.parquet kept)", f"8 of 9 samples (UKF260 GEO file is 0 bytes); raw TRB UMIs in tissue {raw_in}; raw TRB rows with expression >= 2 {raw_ge2}; raw table holds tissue barcodes only, so off-tissue background cannot be estimated", sps, "scripts/sptcr_to_standard.py", RUNS[g][0])
lin(g, g, "author-processed call", "P1", "author calling", "preprocessTCR(minTCRsize=5, maxTCRsize=50, min_UMI=2; Locus == TRB) then preprocessLD(min_dist=3, stringdist default); OSF Processed_SPTCR_seq.rds spot_TCR",
    "", i(s.std_obs), i(s.std_units), "atlas rows (all)",
    "Spots with a call = author TCR_UMI > 0 spots in every section (exact). preprocessLD merges overlapping neighbourhoods; processed TRB UMIs exceed raw in UKF259 (188,028 vs 121,038) and UKF296 (188,276 vs 155,406): consistent with double counting, not proven", sps, "scripts/sptcr_to_standard.py; scripts/rds_read.py", RUNS[g][0])
lin(g, g, "atlas-derived", "P2", "our added (flag)", "productive = CDR3 aa without * or _", i(s.std_obs), i(s.std_productive), "", "flag only", "productive is our derived field (not an author column)", sps, "scripts/sptcr_to_standard.py", RUNS[g][0])
lin(g, g, "atlas-derived", "P3", "our added (marker gate, flag)", "ref_T = CD3D+CD3E+CD3G+CD2+CD247 UMIs >= 1 and productive = tier_T = tier_primary",
    i(s.std_productive), i(s.std_tier_T), i(s.atlas_tier_primary_units), "flag only (B2 primary rows)",
    "Keeps 623 of 19,935 call spots (3.1%). ref_T covers 0.3-4.5% of spots while author calls cover 19-91%; call rate rises with depth (decile 1 -> 10, e.g. UKF269 0.087 -> 0.966); Spearman TRB UMI vs T markers 0.006-0.128. The gate measures T-transcript capture depth, not call validity", sps, "scripts/sptcr_to_standard.py", RUNS[g][0])
lin(g, g, "atlas-derived", "P4", "our added (flag)", "tier_T_supported = ref_T or TR transcripts; tier_author_tcell = authors' TCR class (TCR_prams)", i(s.std_obs), i(s.std_tier_T_supported), "", "flag only",
    f"tier_author_tcell {i(s.std_tier_author_tcell)}; E0 nonproductive {i(s.std_obs) - i(s.std_productive)}", sps, "scripts/sptcr_to_standard.py", RUNS[g][0])

# Slide-TCR-seq (SCP1348)
for g, raw in [("SCP1348:DAB-RCC", True), ("SCP1348:CHY-MEL", False)]:
    s = LA.loc[g]
    b = BE[BE.atlas_group == g]
    bs = f"{os.path.dirname(b.source.iloc[0]).rsplit('/', 1)[0]}/<puck>/bead_trb_evidence.parquet; " + AUDIT_RUN + "/bead_trb_evidence.tsv"
    if raw:
        nb = i(pd.to_numeric(b.beads_with_any_TRB_umi).sum())
        lin("SCP1348", g, "source evidence", "B0", "technology", "Slide-TCR-seq TRB amplicon reads per bead (clone_bcumi.csv: bead barcode x UMI x CDR3, no read counts)",
            "", "", nb, "not in atlas (bead_trb_evidence.parquet kept)", f"{nb} beads carry any TRB UMI vs {i(s.std_units)} author-called beads", bs, "scripts/slidetcr_to_standard.py", RUNS[g][0])
    else:
        lin("SCP1348", g, "source evidence", "B0", "technology", "per-UMI TRB table not deposited for the melanoma pucks (CELLxGENE + SCP clonotype tables only)",
            "", "", "", "not available", "Bead-level sequencing evidence cannot be audited for CHY-MEL", bs, "scripts/slidetcr_to_standard.py", RUNS[g][0])
    lin("SCP1348", g, "author-processed call", "B1", "author calling", "read-count knee per bead, >= 2 UMIs or >= 2 reads/UMI, >= 95% read share for one clonotype, TRAC/TRBC2 RNA rescue, barcode Hamming <= 1, CDR3 aa Hamming-1 collapse (STAR Methods; not reproducible from deposited files)",
        "", i(s.std_obs), i(s.std_units), "atlas rows (all)", "We keep the author calls and do not re-call", bs, "scripts/slidetcr_to_standard.py", RUNS[g][0])
    lin("SCP1348", g, "atlas-derived", "B2", "our added (flag)", "productive (E0 = nonproductive)", i(s.std_obs), i(s.std_productive), "", "flag only", "", bs, "scripts/slidetcr_to_standard.py", RUNS[g][0])
    lin("SCP1348", g, "atlas-derived", "B3", "author label used as gate (flag)", "ref_T = author RCTD T type (CD4, Tfh, Treg, CD8_*) and productive = E1 = tier_T = tier_primary",
        i(s.std_productive), i(s.std_tier_T), i(s.atlas_tier_primary_units), "flag only (B2 primary rows)",
        f"called beads on ref_T {b.frac_called_beads_ref_T.min():.0%}-{b.frac_called_beads_ref_T.max():.0%}; E2 {i(s.atlas_evidence_E2_called_T_or_TR_transcripts)}, E3 {i(s.atlas_evidence_E3_called_no_T_evidence)}; a 10 um bead mixes cells and RCTD labels the dominant one", bs, "scripts/slidetcr_to_standard.py", RUNS[g][0])
    lin("SCP1348", g, "atlas-derived", "B4", "our added (flag)", "tier_T_supported = E1 + E2 (T-marker or TR transcripts on the bead)", i(s.std_obs), i(s.std_tier_T_supported), "", "flag only", "", bs, "scripts/slidetcr_to_standard.py", RUNS[g][0])

write(pd.DataFrame(rows), "TCR_FILTER_LINEAGE.tsv", [
    "Atlas v2 audit: TCR filter lineage per dataset (source evidence -> author-processed call -> atlas-derived flag).",
    "filter_class: technology | author calling | author downstream | our added | technical integrity. atlas_role says whether a step removes rows or only flags them.",
    f"Counts are observations (one chain/probe in one unit), not units, clonotypes or patients. Source: {AUDIT_RUN} ({SCRIPT}, login node, read-only), atlas {ATLAS}.",
])

# ---------------------------------------------------------------- 2. AUTHOR_VS_OURS_METHODS
A = []


def am(ds, comp, published, ours, same, consequence, src):
    A.append(dict(dataset=ds, component=comp, published_method=published, atlas_v1_method=ours, relation=same,
                  consequence=consequence, evidence=src))


am("GSE300147", "TCR call", "patient-specific CDR3 probes; valid if detected in >= 5 T cells and enriched in T (RE(T) = 1)", "same rule reproduced on our joint Leiden T cluster", "reproduced", "validity depends on our T cluster (cluster 6); a different clustering changes the probe set", "METHODS §3.1; scripts/xenium_to_standard.py")
am("GSE300147", "TCR-bearing unit", "T cell with a valid own probe", "same; valid probes in non-T cells (13,901 detections) are excluded from atlas rows", "reproduced + our T gate", "Xenium is the only platform where a T gate removes rows", AUDIT_RUN + "/xenium_lineage.tsv")
am("GSE300147", "cell type", "author clusters (paper)", "our joint Leiden r0.5, 34 clusters, hand labels", "ours", "labels not identical to the paper", "metadata/xenium_joint_labels_r0.5.tsv")
am("GSE300147", "niche", "not the atlas B1 (paper niches not deposited)", "unified B1: 6-class fractions, r = 24 um, balanced k-means K = 8", "ours", "atlas niche names are ours", "METHODS §6.4")
am("GSE328481", "TCR call", "MiXCR read vote per CellBin2 bin", "kept as deposited", "same", "", "METHODS §9.2")
am("GSE328481", "T restriction", "analysis restricted to Tcell bins", "all bins kept, tier_T = Tcell flag", "author rule as flag", "atlas includes 7,018 non-T-bin rows the authors drop", AUDIT_RUN + "/obs_lineage.tsv")
am("GSE328481", "cell type", "TACCO transfer from GSE148071 (anno / anno2)", "kept; coarse map to 6 classes", "same + coarse map", "", "metadata/celltype_coarse_map_GSE328481.tsv")
am("GSE328481", "niche", "bin50 25 um structural annotation (Tumor, Stroma, Alveolar, LA-TLS, LA-PCA, LA-myeloid)", "unified B1 K = 8 on 6-class fractions r = 24 um; author_structure kept as a separate column", "ours + author kept", "", "METHODS §9.2")
am("GSE179572", "TCR call", "Hudson spatialTCR: MiXCR 3.0.13, exact (barcode, UMI) once, off-tissue barcodes included", "reproduced; in-tissue only", "reproduced + integrity filter", "off-tissue TRB exists at 3-37x lower density than in tissue", AUDIT_RUN + "/spot_tcr_specificity.tsv")
am("GSE179572", "clonotype", "nucleotide CDR3 per patient", "clonotype_id at nt level", "same", "only dataset with nt-level ids; 3 aa map to >= 2 nt ids (10 observations)", AUDIT_RUN + "/clonotype_identity.tsv")
am("GSE179572", "composition", "none deposited", "marker-score track comp_* (7 classes), not a deconvolution", "ours", "marker scores are not cell fractions", "metadata/visium_marker_classes_GSE179572.tsv")
am("GSE238071", "TCR call", "preprocessTCR (TRB, min_UMI 2, CDR3 length 6-49) + preprocessLD (min_dist 3)", "kept as processed", "same", "positive spot = TCR_UMI > 0; no T gate in the paper", "METHODS §9.4; /tmp research dns-answer-tcrcall-spatialtcr.md")
am("GSE238071", "T restriction", "none", "ref_T marker gate as tier_T / tier_primary (14,697 of 228,755)", "ours added", "tier_primary keeps 3.1% of call spots; depth-dependent", AUDIT_RUN + "/spot_tcr_specificity.tsv")
am("GSE238071", "composition", "GBMap reference with RCTD, CytoSPACE, cell2location (deconvolution, not deposited per spot)", "marker-score track comp_* (8 classes)", "different", "atlas niches are not the authors' deconvolution", "METHODS §9.4")
am("GSE238071", "histology", "IVY GAP histology (Histology_IVY)", "kept as author_ivy; tumour reference for tmo", "same", "", "METHODS §9.4")
am("SCP1348", "TCR call", "knee + read-share + rescue rules (STAR Methods)", "author calls kept; not re-callable (no read counts deposited)", "same", "source evidence only for RCC", AUDIT_RUN + "/bead_trb_evidence.tsv")
am("SCP1348", "cell type", "RCTD on matched scRNA reference", "author RCTD type and weights; comp_* = weights by class / row sum", "same", "the 8 comp_ classes have no fibroblast or endothelial class; comp_* is an RCTD weight, not a count fraction", "METHODS §9.5")
am("SCP1348", "clonotype", "CDR3 aa Hamming-1 collapse", "clonotype_id by CDR3 aa (nt kept in cdr3_nt)", "same level, no Hamming collapse by us", "RCC: 2 aa ids carry >= 2 nt (32 observations)", AUDIT_RUN + "/clonotype_identity.tsv")
am("published niche methods", "Dai et al. 2025 (PMC12597830; Linghua Wang group)", "DLBCL, CosMx 1K + CODEX; cutoff 200 px = 24 um, centre included, 19 cell-state counts, k-means loaded from rds, merged to 7 CNs; Spearman over radii 100-2000 px", "fractions of 6-8 coarse classes, balanced k-means, centre included, K by stability", "adapted (radius only)", "the audit brief calls it the HNSCC work: it is DLBCL (METHODS §6.1 now says so); only the 24 um radius is taken from it", "github.com/coolgenome code check (research answer /tmp/dns-answer-audit-spatialtcr.md)")
am("published niche methods", "Schürch 2020 CODEX CN", "10 nearest neighbours, cell-type counts, MiniBatchKMeans", "radius fractions", "related", "", "METHODS §6.1")
am("published niche methods", "Seurat BuildNicheAssay", "k nearest neighbours, cell-type counts, k-means", "radius fractions", "related", "", "METHODS §6.1")
am("published niche methods", "CellCharter", "graph neighbourhood aggregation of embeddings, GMM, stability over K", "stability rule for K (seed ARI, LOPO)", "related", "", "METHODS §6.1")
write(pd.DataFrame(A), "AUTHOR_VS_OURS_METHODS.tsv", [
    "Atlas v2 audit: published / author method vs atlas v1 method per dataset component.",
    f"relation: same | reproduced | ours | adapted | different. Evidence paths are relative to the project; research answers were checked against the cited code.",
])

# ---------------------------------------------------------------- 3. SHELL_PROCESSING_AUDIT
DEF = {
    "GSE300147": ("cell", "rings of per-section width (median Delaunay edge, ~9.7 um) to 250 um; graph = Delaunay + CellCharter gap filter, 25 hops", "feature_class == gene (407; TCR probes and controls excluded)", "no"),
    "GSE328481": ("cell bin", "rings of per-chip width (median Delaunay edge) to 100 um; last ring partial at the cap; graph 12 hops", "all features (33,281)", "yes (194 TR genes)"),
    "GSE179572": ("55 um spot", "rings of 110 um to 660 um on a 100 um hex lattice; graph 6 hops", "all features (36,601)", "yes (198 TR genes)"),
    "GSE238071": ("55 um spot", "rings of 110 um to 660 um on a 100 um hex lattice; graph 6 hops", "all features (33,538)", "yes (198 TR genes)"),
    "SCP1348:DAB-RCC": ("10 um bead", "rings of 10 um to 100 um; graph 6 hops", "all features (29,759)", "yes (38 TR genes)"),
    "SCP1348:CHY-MEL": ("10 um bead", "rings of 10 um to 100 um; graph 6 hops", "all features (27,933)", "yes (64 TR genes)"),
}
S = SH.copy()
S["unit"] = S.atlas_group.map(lambda g: DEF[g][0])
S["definition"] = S.atlas_group.map(lambda g: DEF[g][1])
S["lognorm_denominator"] = S.atlas_group.map(lambda g: DEF[g][2])
S["denominator_includes_TR_genes"] = S.atlas_group.map(lambda g: DEF[g][3])
S["lognorm_formula"] = "log1p(1e4 * shell raw sum / shell denominator sum), natural log; raw = summed integer counts of member units"
S["lognorm_verified_maxdiff"] = S.atlas_group.map(lambda g: f"{LN.loc[g, 'maxdiff_den_feature_class_gene'] if g == 'GSE300147' else LN.loc[g, 'maxdiff_den_all_features']:.1e}")
S["area_type"] = S.scheme.map({"physical": "theoretical pi*(ro^2-ri^2); coverage = QC only", "graph": "none (hop shells have no area)"})
flags = []
for _, r in S.iterrows():
    f = []
    if r.scheme == "physical" and r.shell == 1 and r.frac_empty > 0.1:
        f.append(f"ring 1 empty in {r.frac_empty:.0%} of focal units (ring width ~ unit pitch)")
    if r.atlas_group in ("GSE179572", "GSE238071") and r.scheme == "physical" and r.shell in (4, 5):
        f.append("hex-lattice pickup: ring 4 holds 36 spots vs 18 in ring 3, ring 5 fewer than ring 4; physical rings are not lattice rings (graph hops are 6k exactly)")
    if r.atlas_group == "GSE328481" and r.scheme == "physical" and r.shell >= 9:
        f.append("per-chip width: the last ring is truncated at 100 um and ring index means different radii on different chips")
    if r.scheme == "graph" and r.atlas_group in ("GSE179572", "GSE238071"):
        f.append("hop k = k-th hex ring (6k spots) with ~100 um per hop")
    if r.shell == 0:
        f.append("shell 0 = focal unit only (single cell only for Xenium / Stereo; mixture for spots and beads)")
    flags.append("; ".join(f))
S["audit_flag"] = flags
S["run_id"] = S.atlas_group.map(lambda g: RUNS[g][0])
S["script"] = "scripts/xenium_shells.py (build, physical_members, graph_members, coverage); audit " + SCRIPT
cols = ["atlas_group", "unit", "scheme", "shell", "definition", "r_outer_um", "dist_median_um", "rows", "focal_units",
        "units_median", "units_p10", "units_p90", "frac_empty", "frac_zero_umi", "umi_median", "umi_per_unit_median",
        "coverage_median", "frac_coverage_lt_0_5", "theoretical_area_um2", "units_per_1000um2_median", "area_type",
        "lognorm_formula", "lognorm_denominator", "denominator_includes_TR_genes", "lognorm_verified_maxdiff",
        "audit_flag", "source", "script", "run_id"]
write(S[cols].round(4), "SHELL_PROCESSING_AUDIT.tsv", [
    "Atlas v2 audit: A shells per group x scheme x shell (median over the focal TCR-bearing units of the atlas).",
    "raw layer = summed counts (scales with units); lognorm = log1p CP10k of the shell sum, verified on 60 rows per group against X (lognorm_check.tsv).",
    f"Source: {AUDIT_RUN}/shell_profile.tsv, lognorm_check.tsv; nothing is zero-imputed and no batch correction is applied.",
])

# ---------------------------------------------------------------- 4. NICHE_COMPARABILITY
COMP = {
    "GSE300147": ("cell-type fractions of our joint Leiden labels (one label per cell)", "cell", "single cell", "yes (6 classes)"),
    "GSE328481": ("author TACCO label fractions, coarse map", "cell bin", "single cell bin", "yes (6 classes)"),
    "GSE179572": ("marker-score track comp_* (rescaled module scores; not a deconvolution)", "spot", "spot mixture", "yes (7 classes incl. Tumour, Brain)"),
    "GSE238071": ("marker-score track comp_* (not a deconvolution)", "spot", "spot mixture", "yes (8 classes incl. Glial_tumour, Neuron)"),
    "SCP1348:DAB-RCC": ("author RCTD weights by class / row sum", "bead", "bead mixture", "no: 8 classes (CD4, Treg, CD8_Exh, CD8_NonExh, B, Plasma, Myeloid, Tumor); no fibroblast or endothelial class"),
    "SCP1348:CHY-MEL": ("author RCTD weights by class / row sum", "bead", "bead mixture", "no: 8 classes (CD4, Treg, CD8_Exh, CD8_NonExh, B, Plasma, Myeloid, Tumor); no fibroblast or endothelial class"),
}
N = []
for g in RUNS:
    b = B1.loc[g]
    N.append(dict(
        atlas_group=g, niche_run=b.niches_run, run_id=RUNS[g][1], composition_input=COMP[g][0], composition_unit=COMP[g][1],
        focal_resolution=COMP[g][2], classes=b.classes, n_classes=len(str(b.classes).split(",")), class_coverage=COMP[g][3],
        radius_um=b.radius_um, neighbourhood="radius, centre included, no scaling", fit=b.fit, K=int(b.K),
        K_rule="largest K with seed ARI >= 0.9 and LOPO ARI >= 0.9, else highest LOPO (fallback)",
        spatial_units=int(b.spatial_units), units_without_features=int(b.units_without_features),
        lopo_ari_mean=round(b.lopo_ari_mean, 3), lopo_ari_min=round(b.lopo_ari_min, 3), seed_ari=round(b.seed_ari, 3),
        assignment_margin_median=round(b.assignment_margin_median, 3), frac_margin_lt_0_1=round(b.frac_margin_lt_0_1, 3),
        niches_ge90pct_one_patient=int(b.niches_ge90pct_one_patient),
        generalization_level_1_schema="yes (same columns: niche, niche_uid, niche_group, comp_*, assignment_margin)",
        generalization_level_2_biological="partial: niche_group / compartment names only; niches are fit per dataset, input classes differ" if g in ("GSE300147", "GSE328481") else "no: input is a marker score or RCTD weight, not a cell fraction; fit per dataset",
        generalization_level_3_quantitative="no: niche ids, K and comp_* values are not comparable across datasets",
        within_dataset_note=("LOPO = leave-one-section-out within one patient (not cross-patient)" if g.startswith("SCP") else
                             f"LOPO minimum {b.lopo_ari_min:.2f}; {int(b.niches_ge90pct_one_patient)} niche(s) >= 90% from one patient" if b.lopo_ari_min < 0.8 or b.niches_ge90pct_one_patient else "stable within dataset"),
        source=AUDIT_RUN + "/b1_composition.tsv", script="scripts/xenium_niches.py; audit " + SCRIPT))
write(pd.DataFrame(N), "NICHE_COMPARABILITY.tsv", [
    "Atlas v2 audit: B1 niche inputs and stability per group; generalization levels 1 (schema), 2 (biological), 3 (quantitative).",
    "LOPO = leave-one-patient-out ARI within the dataset (SCP: leave-one-section-out within one patient). Stability is not biological equivalence.",
    f"Source: {AUDIT_RUN}/b1_composition.tsv (niche run metrics.json / assignments read-only).",
])

# ---------------------------------------------------------------- 5. ATLAS_COUNTS_RECONCILIATION
R = []
for g in RUNS:
    s = LA.loc[g]
    c = CI.loc[g]
    b2 = B2.loc[g]
    p, sec = PATIENTS[g]
    R.append(dict(
        atlas_group=g, standard_run=s.standard_run, b2_run=s.b2_run, runs=" / ".join(RUNS[g]),
        patients=p, sections=sec, std_observations=i(s.std_obs), std_units=i(s.std_units),
        b2_env_rows=i(s.env_obs), atlas_rows=i(s.atlas_obs), atlas_eq_env=i(s.atlas_obs) == i(s.env_obs),
        atlas_units=i(s.atlas_units), atlas_TRB=i(s.atlas_TRB), atlas_TRA=i(s.atlas_obs) - i(s.atlas_TRB),
        clonotype_ids=int(c.clonotype_ids), clonotype_level=c.clonotype_level, patient_chain_aa=int(c.patient_chain_aa),
        aa_with_ge2_nt=int(c.aa_with_ge2_nt), obs_per_unit_mean=c.obs_per_unit_mean, max_obs_per_unit=int(c.max_obs_per_unit),
        units_ge2_obs=int(c.units_ge2_obs), obs_in_units_ge2=int(c.obs_in_units_ge2), units_with_TRA_and_TRB=int(c.units_with_TRA_and_TRB),
        clonotypes_in_ge2_sections=int(c.clonotypes_in_ge2_sections),
        tier_primary=i(s.atlas_tier_primary), tier_primary_units=i(s.atlas_tier_primary_units),
        tier_primary_pct_rows=pct(i(s.atlas_tier_primary), i(s.atlas_obs)),
        has_composition=i(s.atlas_has_composition), has_niche=i(s.atlas_has_niche), has_tmo=i(s.atlas_has_boundary_tmo),
        has_tni=i(s.atlas_has_boundary_tni), has_nni=i(s.atlas_has_boundary_nni),
        b2_support=b2.support_status, b2_tests_file=b2.tests_file,
        source=AUDIT_RUN + "/obs_lineage.tsv, clonotype_identity.tsv, b2_reference.tsv; patients/sections: logs/adhoc/audit_v2_counts.py on " + ATLAS + "/atlas_index.parquet"))
tot = pd.DataFrame(R)
num = [c for c in tot.columns if c in ("patients", "sections", "std_observations", "std_units", "b2_env_rows", "atlas_rows", "atlas_units",
                                       "atlas_TRB", "atlas_TRA", "clonotype_ids", "tier_primary", "tier_primary_units", "has_composition",
                                       "has_niche", "has_tmo", "has_tni", "has_nni")]
allrow = {c: int(tot[c].sum()) for c in num}
allrow.update(atlas_group="ALL", tier_primary_pct_rows=pct(allrow["tier_primary"], allrow["atlas_rows"]),
              atlas_eq_env=bool(tot.atlas_eq_env.all()), source="sum of the rows above; integrity checks " + AUDIT_RUN + "/atlas_integrity.tsv (" + f"{int(INT.ok.astype(str).eq('True').sum())}/{len(INT)} True)")
tot = pd.concat([tot, pd.DataFrame([allrow])], ignore_index=True)
write(tot, "ATLAS_COUNTS_RECONCILIATION.tsv", [
    "Atlas v2 audit: observations / units / clonotypes / patients per atlas group, from standard to B2 to atlas v1.",
    "Observations != units != clonotypes != patients. clonotype ids are patient-scoped; sums of clonotype ids across groups are counts of ids, not of distinct receptors.",
    f"Source: {AUDIT_RUN} ({SCRIPT}); atlas {ATLAS} (validation 1204424 65/65).",
])
