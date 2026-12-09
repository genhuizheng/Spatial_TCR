#!/usr/bin/env python3
"""Build the Spatial TCR Environment Atlas v2 from the validated v1 release plus the Xenium v2 extension (no reprocessing).

Atlas v1 (--v1, default outputs/atlas/20261208_161453_1204264) is read, never changed. v2 = every v1 row, unchanged in every
v1 column except atlas_version, plus the GSE300147 own-patient McCord-valid probe detections in cells outside our T cluster
(xenium_v2_extend.py output, --xenium-ext). The new rows go through the same atlas_build.load_group() as v1 rows.

What v2 adds per observation (all derived from columns or files already in the canonical runs; nothing is filtered):
  inclusion      in_atlas_v1, obs_id_v1, v2_inclusion_rule; tier_primary kept as the v1 legacy flag (tier_primary_v1,
                 tier_primary_status) and never used for inclusion
  sequence       seq_productive, seq_productive_assessed, seq_support_value / _unit, author_call_status / _method
  T evidence     t_marker_umis (measured), t_marker_genes, tr_constant_umis, t_label_author / _is_T, t_label_ours / _is_T,
                 t_label_source, t_label_uncertainty (labels are inferred, markers are measured; missing != negative)
  spatial        spatial_assignment_method, spatial_unit_mixed, background_control, section_background_value
  clonotypes     clonotype_id_v1 (= clonotype_id), clonotype_id_aa, clonotype_id_nt, clonotype_definition_author,
                 clonotype_author_differs, aa_with_multiple_nt, clonotype_units_v2
  weights        obs_weight_unit, unit_weight_patient, obs_weight_patient (optional; nothing uses them)
  shells         lognorm_formula, lognorm_denominator, lognorm_denominator_includes_TR, n_TR_features_in_denominator,
                 gene_panel_size, shell_unit_resolution, expression_source_run
  annotation     author_niche (+ status), author_domain (+ type), author_histology, author_cell_type, author_cell_state,
                 project_cell_type, project_niche, display_annotation (+ track, rule)

Outputs (--out, a new folder): atlas_index.parquet, atlas_units.parquet, atlas_annotation_tracks.parquet (unit x track, long),
atlas_coverage.tsv, atlas_sources.tsv, atlas_platforms.tsv, atlas_feature_compatibility.tsv, atlas_shared_genes.tsv,
atlas_annotation_sources.tsv, atlas_annotation_mapping.tsv, atlas_scale_availability.tsv, atlas_v1_v2_reconciliation.tsv,
atlas_tcr_inclusion.tsv (per section: author-valid calls -> included, excluded by reason), atlas_columns.tsv, build_log.tsv,
config.json. Missing values stay missing.
"""
import argparse
import json
import os
import re
import subprocess
import sys
import time

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import atlas_build as AB  # noqa: E402

ATLAS_VERSION = "v2"
V1_DEFAULT = "outputs/atlas/20261208_161453_1204264"
T_GENES = ["CD3D", "CD3E", "CD3G", "CD2", "CD247"]
TR_RE = re.compile(r"^TR[ABGD][VDJC]")
SCP_T_TYPES = {"CD4", "Tfh", "Treg", "CD8 Exh.", "CD8 NonExh."}
SCALES_UM = [10, 25, 50, 100, 150, 200, 250, 500]

GM = {  # per dataset: how the TCR observation was called, supported and placed (from METHODS.md §1-§3 and the converters)
    "GSE300147": dict(
        v2_inclusion_rule="every own-patient CDR3-probe detection whose probe passes the McCord et al. 2026 rule (probe_valid), "
                          "whatever our annotation of the cell",
        author_call_status="author rule reproduced", author_call_method="McCord et al. 2026: own-patient probe detected in >= 5 "
        "T-cluster cells with relative enrichment 1 in the T cluster, patient sections pooled",
        seq_productive_assessed="not applicable: probes target known productive CDR3s",
        seq_support_unit="CDR3-probe transcript counts in the segmented cell",
        spatial_assignment_method="Xenium onboard transcript-to-cell assignment (segmented cell); probe counts of that cell",
        spatial_unit_mixed="no: one segmented cell (segmentation spill-over possible)",
        background_control="other-patient CDR3 probes on the same panel (negative controls, never observations)",
        clonotype_definition_author="probe = one chain, one CDR3 aa, one patient (McCord et al.)",
        shell_unit_resolution="segmented cell (Xenium)",
        t_label_source="ours: joint Leiden of 18 sections + hand labels (metadata/xenium_joint_labels_r0.5.tsv); "
                       "uncertainty = E2 annotation confidence"),
    "GSE328481": dict(
        v2_inclusion_rule="every author cell-bin CDR3 call (TRAcdr3aa / TRBcdr3aa); all kept in v1 and v2",
        author_call_status="author call", author_call_method="authors' Stereo-XCR-seq CDR3 per cell bin (sscirPCR enrichment)",
        seq_productive_assessed="not assessed: CDR3 aa only, no nucleotide / frame call deposited",
        seq_support_unit="not deposited (count missing)",
        spatial_assignment_method="authors' cell-bin assignment of XCR reads (Stereo-seq DNB barcodes, cell-bin polygons)",
        spatial_unit_mixed="possible: cell bin from segmentation (~cell size), may include neighbouring cells' RNA",
        background_control="none deposited",
        clonotype_definition_author="CDR3 aa per chain (authors' bin-level calls)",
        shell_unit_resolution="cell bin (Stereo-seq, segmentation-derived)",
        t_label_source="author: TACCO annotation anno (Tcell) / anno2 states"),
    "GSE179572": dict(
        v2_inclusion_rule="every in-tissue spot TRB call of the reproduced Hudson spatial TRB-seq pipeline; all kept in v1 and v2",
        author_call_status="author pipeline reproduced", author_call_method="Sudmeier/Hudson 2022 spatial TRB-seq: MiXCR 3.0.13 "
        "analyze shotgun on read 2, spot barcode + UMI from read 1 (visium_tcr_counts.py; matches the authors' test set)",
        seq_productive_assessed="not assessed in the standard run (CDR3 nt available)",
        seq_support_unit="UMIs per (spot, CDR3 nt) (MiXCR, reproduced)",
        spatial_assignment_method="Visium spot barcode in read 1 (55 um spot, 100 um centre spacing)",
        spatial_unit_mixed="yes: 55 um spot holds several cells",
        background_control="none deposited",
        clonotype_definition_author="CDR3 nt per spot (one aa can carry several nt)",
        shell_unit_resolution="55 um Visium spot",
        t_label_source="ours: ref_T marker rule CD3D/E/G + CD2 + CD247 UMIs >= 1 in the spot"),
    "GSE238071": dict(
        v2_inclusion_rule="every authors' processed TRB call on an in-tissue spot (authors' preprocessTCR: min UMI 2, CDR3 6-49 aa); "
                          "all kept in v1 and v2",
        author_call_status="author call", author_call_method="Kada Benotmane 2023 SPTCR-seq processed TRB (OSF Processed_SPTCR_seq.rds)",
        seq_productive_assessed="assessed: productive = CDR3 aa without * or _",
        seq_support_unit="UMIs per (spot, CDR3 aa), authors' rule (max over repeated rows)",
        spatial_assignment_method="Visium spot barcode (SPTCR-seq long reads from the same cDNA; authors' UMI correction)",
        spatial_unit_mixed="yes: 55 um spot holds several cells",
        background_control="none deposited",
        clonotype_definition_author="CDR3 aa (authors define clones by CDR3 aa)",
        shell_unit_resolution="55 um Visium spot",
        t_label_source="ours: ref_T marker rule CD3D/E/G + CD2 + CD247 UMIs >= 1 in the spot (author TCR class is TCR-derived)"),
    "SCP1348": dict(
        v2_inclusion_rule="every author bead TRB (cell_clones.csv TRBs); all kept in v1 and v2",
        author_call_status="author call", author_call_method="Liu, Iorgulescu et al. 2022 Slide-TCR-seq bead TRB (cell_clones.csv)",
        seq_productive_assessed="assessed: productive = CDR3 aa without * or _",
        seq_support_unit="distinct UMIs from clone_bcumi (RCC); not deposited for melanoma pucks",
        spatial_assignment_method="Slide-seq bead barcode (10 um bead)",
        spatial_unit_mixed="possible: 10 um bead can span parts of more than one cell",
        background_control="none deposited",
        clonotype_definition_author="CDR3 aa per bead TRB (author table; MiXCR clone ids in mixcr_clone_ids)",
        shell_unit_resolution="10 um Slide-seq bead",
        t_label_source="author: RCTD top type (author_cell_type), weight author_maxw"),
}

# minimal common vocabulary (original labels are always kept; this only adds a coarse concept)
CELL_VOCAB = {
    "T cell": ["Tcell", "T", "CD4", "CD8 Exh.", "CD8 NonExh.", "Tfh", "Treg", "CD8_Exh", "CD8_NonExh", "gdT"],
    "B cell": ["b_cell", "B", "B-cell", "B cell"], "plasma cell": ["plasma_cell", "Plasma"], "B/plasma cell": ["B_plasma"],
    "myeloid": ["myeloid_cell", "Myeloid", "macrophage", "monocytes", "neutrophil", "cDC2", "DC_LAMP3", "mast_cell"],
    "malignant / tumour": ["cancer_cell", "Tumor", "Tumour", "Tumor 1", "Tumor 2", "Glial_tumour"],
    "epithelial": ["epi", "AT1", "AT2", "ciliated_cells"], "fibroblast": ["fibroblast", "Fibroblast"],
    "mural / smooth muscle": ["Mural", "smooth_muscle"], "endothelial": ["endothelial_cell", "Endothelial"],
    "neural / glial (non-tumour)": ["Neuron", "Oligodendrocyte", "Brain"]}
CELL_AMBIG = {"Epithelial 1": "epithelial (malignant status not resolved)", "Epithelial 2": "epithelial (malignant status not resolved)",
              "Epithelial": "epithelial (project coarse class merges the authors' malignant and non-malignant bins)"}
CELL_NA = {"exclude", "not clustered", ""}
DOMAIN_VOCAB = {"Tumor": "tumour region", "LA-TLS": "lymphoid aggregate (TLS)", "TLS": "lymphoid aggregate (TLS)",
                "LA-PCA": "plasma-cell aggregate", "LA-myloid-aggregate": "myeloid aggregate", "Alveolar": "non-tumour parenchyma",
                "Stroma": "stroma", "Fibrostromal": "stroma", "Ciliated": "non-tumour epithelium", "Infiltrating": "tumour infiltration zone",
                "LeadingEdge": "tumour leading edge", "Necrosis": "necrosis", "IVY_IT": "tumour infiltration zone",
                "IVY_LE": "tumour leading edge", "IVY_Necrosis": "necrosis", "IVY_CT": "tumour core", "IVY_CTpan": "tumour core",
                "IVY_CTpnz": "tumour core", "IVY_CTmvp": "tumour core", "IVY_CThbv": "tumour core"}
DOMAIN_AMBIG = {"Lobe1": "tumour-bearing lobe (puck-specific author region)", "Lobe2": "tumour-bearing lobe (puck-specific author region)"}
NICHE_GROUP_VOCAB = {"Tumour": "tumour-rich niche", "Glia_tumour": "tumour-rich niche", "Epithelial": "epithelial-rich niche",
                     "Lymphoid": "lymphoid / immune-rich niche", "Immune": "lymphoid / immune-rich niche", "T": "lymphoid / immune-rich niche",
                     "B_plasma": "B / plasma-rich niche", "Myeloid": "myeloid-rich niche", "Stroma": "stromal niche",
                     "Interface": "mixed / interface niche", "Brain": "non-tumour brain niche"}


def tidy_na(df):
    """pd.NA inside object columns (v1 string columns after concat) -> None, so AB.tidy keeps them missing, not '<NA>'."""
    for c in df.columns:
        if df[c].dtype == object:
            df[c] = df[c].where(pd.notna(df[c]), None)
    return AB.tidy(df)


def txt(s):
    return s.astype(object).where(s.notna(), "").astype(str)


def map_label(track_type, lab):
    if lab is None or pd.isna(lab):
        return None, "not_available"
    lab = str(lab)
    if not lab.strip():  # the author left the label empty: no label for this unit, not an unmapped label
        return None, "not_available"
    if track_type in ("author_cell_type", "author_deconvolution", "project_cell_type", "author_cell_state"):
        if lab in CELL_NA:
            return None, "not_available"
        if lab in CELL_AMBIG:
            return CELL_AMBIG[lab], "ambiguous"
        for k, v in CELL_VOCAB.items():
            if lab in v or lab.startswith("CD4_") or lab.startswith("CD8_"):
                return ("T cell" if (lab.startswith("CD4_") or lab.startswith("CD8_")) else k), "mapped"
        if lab.startswith("fibro_"):
            return "fibroblast", "mapped"
        return None, "unmapped"
    if track_type in ("author_domain", "author_histology"):
        if lab in DOMAIN_VOCAB:
            return DOMAIN_VOCAB[lab], "mapped"
        if lab in DOMAIN_AMBIG:
            return DOMAIN_AMBIG[lab], "ambiguous"
        return None, "unmapped"
    if track_type == "project_niche":
        g = lab.split("||")[-1]
        return (NICHE_GROUP_VOCAB[g], "mapped") if g in NICHE_GROUP_VOCAB else (None, "unmapped")
    return None, "unmapped"


def var_info(path):
    fc = AB.h5_col(path, "feature_class", "var")
    names = AB.h5_index(path, "var")
    try:
        fn = np.array([str(x) for x in AB.h5_col(path, "feature_name", "var")])
    except KeyError:
        fn = names
    try:
        tg = np.asarray(AB.h5_col(path, "tcr_gene", "var")).astype(bool)
    except KeyError:
        tg = np.array([bool(TR_RE.match(x)) or x in ("TRAC", "TRBC1", "TRBC2", "TRDC", "TRGC1", "TRGC2") for x in fn])
    return np.asarray(fc).astype(str), fn, tg


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", default=".")
    ap.add_argument("--v1", default=V1_DEFAULT)
    ap.add_argument("--xenium-ext", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--smoke", action="store_true", help="debug only: accept a partial extension run whose reproduction checks "
                    "cannot pass (sections missing); never for a release")
    a = ap.parse_args()
    root = os.path.abspath(a.root); out = a.out; os.makedirs(out, exist_ok=True)
    t0 = time.time(); log = []
    R = AB.read_registry(os.path.join(root, "metadata/run_registry.tsv"))
    r1 = R[(R["component"] == "atlas_v1") & (R["run"] == a.v1)]
    if not len(r1) or r1["status"].iat[0] != "valid":
        raise SystemExit(f"{a.v1} is not a valid atlas_v1 registry row")
    AB.check_markers(root, a.v1)
    ext = a.xenium_ext.rstrip("/")
    ecfg = json.load(open(os.path.join(root, ext, "config.json")))
    if (ecfg.get("env_columns_mismatching") or ecfg.get("shell_check_items_mismatching")) and not a.smoke:
        raise SystemExit(f"{ext}: reproduction checks failed ({ecfg.get('env_columns_mismatching')} env columns, "
                         f"{ecfg.get('shell_check_items_mismatching')} shell items); not used")
    cfg1 = json.load(open(os.path.join(root, a.v1, "config.json")))
    I1 = pd.read_parquet(os.path.join(root, a.v1, "atlas_index.parquet"))
    U1 = pd.read_parquet(os.path.join(root, a.v1, "atlas_units.parquet"))
    log.append(("v1", "ALL", a.v1, f"{len(I1)} observations, {len(U1)} units"))
    plat = pd.read_csv(os.path.join(root, "metadata/atlas_platforms.tsv"), sep="\t", comment="#").set_index("atlas_group")
    spec = pd.read_csv(os.path.join(root, "metadata/specimens.tsv"), sep="\t", comment="#", dtype=str)
    flags = pd.read_csv(os.path.join(root, "metadata/specimen_review_flags.tsv"), sep="\t", comment="#", dtype=str)
    comp = pd.read_csv(os.path.join(root, "metadata/composition_sources.tsv"), sep="\t", comment="#").set_index("dataset")
    groups = cfg1["groups"]
    gx = [g for g in groups if g["dataset"] == "GSE300147"][0]
    if os.path.realpath(os.path.join(root, ecfg["standard"])) != os.path.realpath(os.path.join(root, gx["standard"])):
        raise SystemExit(f"{ext} extends {ecfg['standard']}, but atlas v1 uses {gx['standard']}")
    # ---- new Xenium rows through the v1 loader
    g2 = dict(gx, standard=ext, b2=ext)
    En, _ = AB.load_group(root, g2, plat, spec, flags, comp, log)
    En["expression_file"] = gx["standard"] + "/" + En["section"].astype(str) + "/expression.h5ad"
    En["standard_job"] = AB.job_id(ext + "/") or re.search(r"_(\d{7})_", ext).group(1)
    En["b2_job"] = En["standard_job"]
    En["tier_primary"] = False
    clash = set(En["obs_id"]) & set(I1["obs_id"])
    if clash:
        raise SystemExit(f"{len(clash)} new obs_id equal v1 obs_id")
    log.append(("xenium_ext", "GSE300147", ext, f"{len(En)} new observations, {En['unit_key'].nunique()} new units"))
    print(f"new Xenium rows {len(En)} ({time.time() - t0:.0f} s)", flush=True)
    I1 = I1.copy()
    I1["expression_source_run"] = I1["standard_run"]
    En["expression_source_run"] = gx["standard"]
    En["env_built_from"] = ecfg["e2"]
    I = pd.concat([I1, En[[c for c in En.columns if c in I1.columns or c in ("env_built_from", "v2_inclusion")]]],
                  ignore_index=True, sort=False)
    I = I[list(I1.columns) + [c for c in I.columns if c not in I1.columns]]
    for c in I.columns:
        if isinstance(I[c].dtype, pd.StringDtype):
            I[c] = I[c].astype(object).where(I[c].notna(), None)
    I["atlas_version"] = ATLAS_VERSION
    I["in_atlas_v1"] = np.r_[np.ones(len(I1), bool), np.zeros(len(I) - len(I1), bool)]
    I["obs_id_v1"] = np.where(I["in_atlas_v1"], I["obs_id"], None)
    ds = I["dataset"].astype(str)
    gm = pd.DataFrame(GM).T
    for c in ("v2_inclusion_rule", "author_call_status", "author_call_method", "seq_productive_assessed", "seq_support_unit",
              "spatial_assignment_method", "spatial_unit_mixed", "background_control", "clonotype_definition_author",
              "shell_unit_resolution", "t_label_source"):
        I[c] = ds.map(gm[c]).to_numpy()
    # legacy tier
    I["tier_primary_v1"] = I["tier_primary"].astype("boolean")
    I["tier_primary_status"] = "legacy v1 analysis flag (B2 primary tier); not an inclusion criterion in v2"
    # sequence evidence
    I["seq_productive"] = I["productive"].astype("boolean") if "productive" in I else pd.NA
    I["seq_support_value"] = pd.to_numeric(I["count"], errors="coerce")
    # T evidence: markers measured, labels inferred
    xm = pd.read_parquet(os.path.join(root, ext, "unit_t_markers.parquet")).set_index("unit_key")
    isx = (ds == "GSE300147").to_numpy()
    tm = pd.to_numeric(I["unit_T_transcripts"], errors="coerce").to_numpy(float).copy()   # copy: never write into the v1 column
    tm[isx] = xm["t_marker_umis"].reindex(I.loc[isx, "unit_key"].astype(str)).to_numpy(float)
    I["t_marker_umis"] = tm
    trc = pd.to_numeric(I["unit_TR_transcripts"], errors="coerce").to_numpy(float).copy()
    trc[isx] = xm[["TRAC", "TRBC1", "TRBC2"]].sum(axis=1, min_count=1).reindex(I.loc[isx, "unit_key"].astype(str)).to_numpy(float)
    I["tr_transcripts_umis"] = trc
    I["tr_transcripts_definition"] = np.where(isx, "TRAC + TRBC1 + TRBC2 counts (Xenium panel genes)",
                                              "TRAC + TRBC1/2 + TR[AB][VJ] gene counts in the unit (converter unit_TR_transcripts)")
    tg = {}
    for g in groups:
        sec = sorted(I1.loc[I1["b2_run"] == g["b2"], "section"].astype(str).unique())[0]
        _, fn, _ = var_info(os.path.join(root, g["standard"], sec, "expression.h5ad"))
        tg[g["b2"]] = ",".join(x for x in T_GENES if x in set(fn))
    I["t_marker_genes"] = I["b2_run"].map(tg).where(~pd.Series(isx), tg[gx["b2"]]).to_numpy()
    I["t_marker_measured"] = pd.notna(I["t_marker_umis"])
    ct = txt(I["cell_type"]); act = txt(I["author_cell_type"]) if "author_cell_type" in I else pd.Series("", index=I.index)
    la = np.full(len(I), None, dtype=object); laT = pd.array([pd.NA] * len(I), dtype="boolean")
    lo = np.full(len(I), None, dtype=object); loT = pd.array([pd.NA] * len(I), dtype="boolean")
    unc = np.full(len(I), None, dtype=object)
    m = (ds == "GSE328481").to_numpy(); la[m] = ct[m]; laT[m] = (ct[m] == "Tcell").to_numpy()
    m = (ds == "SCP1348").to_numpy(); la[m] = act[m]; laT[m] = act[m].isin(SCP_T_TYPES).to_numpy()
    unc[m] = ["RCTD max weight " + (f"{v:.3f}" if pd.notna(v) else "NA") for v in I.loc[m, "author_maxw"]]
    m = isx; lo[m] = ct[m]; loT[m] = (ct[m] == "T").to_numpy()
    unc[m] = ["E2 annotation " + (str(v) if pd.notna(v) else "not assessed") for v in I.loc[m, "annot_confidence"]]
    m = ds.isin(["GSE179572", "GSE238071"]).to_numpy()
    lo[m] = ct[m]; loT[m] = I.loc[m, "ref_T"].astype("boolean").to_numpy()
    unc[m] = "marker rule on a mixed spot"
    I["t_label_author"] = la; I["t_label_author_is_T"] = laT; I["t_label_ours"] = lo; I["t_label_ours_is_T"] = loT
    I["t_label_uncertainty"] = unc
    # Xenium background metric per section
    bg = pd.read_csv(os.path.join(root, ext, "section_background.tsv"), sep="\t").set_index("section")
    I["section_background_metric"] = np.where(isx, "fraction of the section's cells with >= 1 other-patient probe count", None)
    I["section_background_value"] = np.where(isx, I["section"].astype(str).map(bg["frac_cells_with_other_patient_probe"]), np.nan)
    # clonotypes
    I["clonotype_id_v1"] = I["clonotype_id"]
    pat = I["dataset"].astype(str) + ":" + I["patient"].astype(str) + ":" + txt(I["chain"])
    I["clonotype_id_aa"] = np.where(txt(I["cdr3_aa"]) != "", pat + ":aa:" + txt(I["cdr3_aa"]), None)
    I["clonotype_id_nt"] = np.where(txt(I["cdr3_nt"]) != "", pat + ":nt:" + txt(I["cdr3_nt"]), None)
    # which sequence the v1 clonotype_id carries, measured per group (not assumed)
    lev = {}
    for grp, D in I.groupby("atlas_group"):
        base = D["dataset"].astype(str) + ":" + D["patient"].astype(str) + ":" + txt(D["chain"]) + ":"
        aa = float((txt(D["clonotype_id"]) == base + txt(D["cdr3_aa"])).mean())
        nt = float((txt(D["clonotype_id"]) == base + txt(D["cdr3_nt"])).mean()) if (txt(D["cdr3_nt"]) != "").any() else 0.0
        lev[grp] = "CDR3 aa" if aa == 1.0 else ("CDR3 nt" if nt == 1.0 else f"mixed (aa match {aa:.3f}, nt match {nt:.3f})")
        log.append(("clonotype_level", grp, "", f"clonotype_id = patient:chain:CDR3 aa for {aa:.4f}, CDR3 nt for {nt:.4f} of rows"))
    I["clonotype_level_v1"] = I["atlas_group"].map(lev)
    nnt = I[txt(I["cdr3_nt"]) != ""].groupby("clonotype_id_aa")["cdr3_nt"].nunique()
    I["aa_with_multiple_nt"] = I["clonotype_id_aa"].map(nnt).fillna(0).astype(int) > 1
    I.loc[txt(I["cdr3_nt"]) == "", "aa_with_multiple_nt"] = pd.NA
    I["clonotype_author_differs"] = (ds == "GSE179572").to_numpy() & I["aa_with_multiple_nt"].fillna(False).to_numpy().astype(bool)
    I["clonotype_units_v2"] = I.groupby("clonotype_id")["unit_key"].transform("nunique")
    # weights (optional; for pooled summaries that must not be dominated by one unit, patient or group)
    I["obs_weight_unit"] = 1.0 / I["n_obs_in_unit"].astype(float)
    nu = I.groupby(["atlas_group", "patient"])["unit_key"].transform("nunique")
    I["unit_weight_patient"] = 1.0 / nu.astype(float)
    I["obs_weight_patient"] = I["obs_weight_unit"] * I["unit_weight_patient"]
    I["patients_in_group"] = I.groupby("atlas_group")["patient"].transform("nunique")
    I["weight_note"] = np.where(I["patients_in_group"] == 1, "one patient in this group: patient weights do not create replication",
                                "obs_weight_patient sums to 1 per patient; obs_weight_unit sums to 1 per unit")
    # shell normalisation metadata (measured from the expression var)
    shellmeta = {}
    for g in groups:
        grp = I1.loc[I1["b2_run"] == g["b2"], "atlas_group"].iat[0]
        secs = sorted(I1.loc[I1["atlas_group"] == grp, "section"].astype(str).unique())
        fc, fn, tgv = var_info(os.path.join(root, g["standard"], secs[0], "expression.h5ad"))
        if g["dataset"] == "GSE300147":
            den = fc == "gene"
            desc = "gene-class features of the panel (CDR3 probes and control probes excluded)"
        else:
            den = np.ones(len(fc), bool)
            desc = "all features of the expression matrix (whole transcriptome, TR genes included)"
        shellmeta[grp] = dict(lognorm_denominator=desc, n_features_in_denominator=int(den.sum()),
                              n_TR_features_in_denominator=int((den & tgv).sum()),
                              lognorm_denominator_includes_TR=bool((den & tgv).any()), gene_panel_size=int((fc == "gene").sum()),
                              denominator_example_section=secs[0])
    SM = pd.DataFrame(shellmeta).T
    for c in ("lognorm_denominator", "n_features_in_denominator", "n_TR_features_in_denominator", "lognorm_denominator_includes_TR",
              "gene_panel_size"):
        I[c] = I["atlas_group"].map(SM[c]).to_numpy()
    I["lognorm_formula"] = "log1p(raw / denominator total x 1e4), per shell row; raw = summed integer counts"
    # annotation tracks (author first)
    aS = txt(I["author_structure"]) if "author_structure" in I else pd.Series("", index=I.index)
    I["author_niche"] = None
    I["author_niche_status"] = "not deposited by the authors (no author niche or neighbourhood labels in any dataset)"
    I["author_domain"] = np.where(aS != "", aS, None)
    I["author_domain_type"] = ds.map({"GSE328481": "author bin50 structural annotation (tissue domain)",
                                      "GSE238071": "author histology region (Tumor / Infiltrating / LeadingEdge / Necrosis, from IVY)",
                                      "SCP1348": "author puck region (Tumor or Lobe / Fibrostromal / TLS)"}).to_numpy()
    I.loc[I["author_domain"].isna(), "author_domain_type"] = None
    I["author_histology"] = I["author_ivy"] if "author_ivy" in I else None
    I["author_cell_type_track"] = np.where(ds == "GSE328481", ct, np.where(ds == "SCP1348", act, None))
    I.loc[txt(I["author_cell_type_track"]) == "", "author_cell_type_track"] = None
    I["author_cell_state"] = np.where(ds == "GSE328481", txt(I["cell_type_fine"]), None)
    I["project_cell_type"] = np.where(ds.isin(["GSE300147", "GSE179572", "GSE238071"]), ct,
                                      np.where(ds == "GSE328481", txt(I["cell_type_coarse"]), None))
    I.loc[txt(I["project_cell_type"]) == "", "project_cell_type"] = None
    I["project_niche"] = I["niche_name"]
    order = [("author_niche", "author niche"), ("author_domain", "author domain"), ("author_cell_type_track", "author cell type"),
             ("project_niche", "project niche"), ("project_cell_type", "project marker / cluster label")]
    disp = pd.Series([None] * len(I), dtype=object); dtr = pd.Series([None] * len(I), dtype=object)
    for c, name in order:
        v = I[c]
        fill = disp.isna().to_numpy() & v.notna().to_numpy() & (txt(v) != "").to_numpy()
        disp[fill] = v[fill].astype(str).to_numpy(); dtr[fill] = name
    I["display_annotation"] = disp.to_numpy(); I["display_annotation_track"] = dtr.to_numpy()
    I["display_annotation_rule"] = "first available of: author niche > author domain > author cell type > project niche > project label"
    I = tidy_na(I)
    I.to_parquet(os.path.join(out, "atlas_index.parquet"), index=False)
    print(f"atlas_index {I.shape} ({time.time() - t0:.0f} s)", flush=True)
    # ---- units: v1 unit columns + v2 unit-level columns
    v2_unit = ["in_atlas_v1", "t_marker_umis", "t_marker_genes", "t_marker_measured", "tr_transcripts_umis", "t_label_author",
               "t_label_author_is_T", "t_label_ours", "t_label_ours_is_T", "t_label_uncertainty", "spatial_assignment_method",
               "spatial_unit_mixed", "background_control", "section_background_value", "unit_weight_patient", "patients_in_group",
               "lognorm_denominator", "n_TR_features_in_denominator", "lognorm_denominator_includes_TR", "gene_panel_size",
               "shell_unit_resolution", "expression_source_run", "author_niche", "author_niche_status", "author_domain",
               "author_domain_type", "author_histology", "author_cell_type_track", "author_cell_state", "project_cell_type",
               "project_niche", "display_annotation", "display_annotation_track"]
    ucols = [c for c in U1.columns if c in I.columns and c not in ("n_observations", "n_clonotypes", "chains", "any_tier_primary")]
    U = I.drop_duplicates("unit_key")[ucols + [c for c in v2_unit if c not in ucols]].reset_index(drop=True)
    agg = I.groupby("unit_key", sort=False).agg(n_observations=("obs_id", "size"), n_clonotypes=("clonotype_id", "nunique"),
                                                chains=("chain", lambda v: ",".join(sorted(set(map(str, v))))),
                                                any_tier_primary=("tier_primary", lambda v: bool(v.fillna(False).any())))
    U = U.merge(agg, left_on="unit_key", right_index=True)
    U = tidy_na(U)
    U.to_parquet(os.path.join(out, "atlas_units.parquet"), index=False)
    # ---- annotation tracks (long, unit x track)
    TRK = [  # column, track, annotation_type, source, method, reference, tcr_independent
        ("author_structure", "author_structure", "author_domain", "author", "author structural / region annotation", "", "yes"),
        ("author_ivy", "author_ivy", "author_histology", "author", "IVY-GAP histology classes (authors)", "IVY GAP", "yes"),
        ("author_PCAcluster", "author_PCAcluster", "author_subcluster", "author", "author PCA cluster id (meaning not documented)", "", "unknown"),
        ("author_TLScluster", "author_TLScluster", "author_subcluster", "author", "author TLS cluster id (meaning not documented)", "", "unknown"),
        ("author_tcr_class", "author_tcr_class", "author_tcr_derived", "author", "spot TCR class from TCR clone counts", "", "no"),
        ("author_tcrbert_leiden", "author_tcrbert_leiden", "author_tcr_derived", "author", "TCR-BERT embedding clusters", "", "no"),
        ("author_bert_cluster", "author_bert_cluster", "author_tcr_derived", "author", "TCR-BERT cluster ids", "", "no"),
        ("author_tcr_label_filt_tumor", "author_tcr_label_filt_tumor", "author_tcr_derived", "author", "author TCR labels (tumour)", "", "no"),
        ("author_tcr_label_exclusive", "author_tcr_label_exclusive", "author_tcr_derived", "author", "author TCR labels (exclusive)", "", "no"),
        ("niche_name", "project_niche", "project_niche", "project", "B1 niches (KMeans on neighbourhood composition; this project)", "", "yes"),
    ]
    tr_rows = []
    UU = I.drop_duplicates("unit_key")
    for grp, D in UU.groupby("atlas_group"):
        d0 = D["dataset"].iat[0]
        tracks = list(TRK)
        if d0 == "GSE328481":
            tracks += [("cell_type", "author_anno", "author_cell_type", "author", "TACCO annotation anno (authors)", "authors' scRNA reference", "yes"),
                       ("cell_type_fine", "author_anno2", "author_cell_state", "author", "anno2 states (authors)", "authors' scRNA reference", "yes"),
                       ("cell_type_coarse", "project_coarse_map", "project_cell_type", "project", "coarse map of anno (metadata/celltype_coarse_map_GSE328481.tsv)", "", "yes")]
        elif d0 == "SCP1348":
            tracks += [("author_cell_type", "author_rctd_top_type", "author_deconvolution", "author", "RCTD top type per bead (authors)", "authors' scRNA reference (8 classes, no fibroblast / endothelial class)", "yes")]
        elif d0 == "GSE300147":
            tracks += [("cell_type", "project_joint_leiden", "project_cell_type", "project", "joint Leiden + hand labels", "", "yes")]
        else:
            tracks += [("cell_type", "project_marker_class", "project_cell_type", "project", "marker-score dominant class (metadata/visium_marker_classes_*.tsv)", "", "yes")]
        for col, trk, typ, src, meth, ref, indep in tracks:
            if col not in D or not D[col].notna().any():
                continue
            lab = D[col]
            if col == "niche_name":
                lab_std_in = lab.astype(object).where(lab.isna(), lab.astype(str) + "||" + txt(D["niche_group"]))
            else:
                lab_std_in = lab
            mp = [map_label(typ, v) for v in lab_std_in]
            conf = (D["author_maxw"] if (col == "author_cell_type" and "author_maxw" in D) else
                    D["assignment_margin"] if col == "niche_name" else
                    D["annot_confidence"] if (d0 == "GSE300147" and col == "cell_type") else pd.Series([None] * len(D), index=D.index))
            tr_rows.append(pd.DataFrame(dict(
                unit_key=D["unit_key"].to_numpy(), atlas_group=grp, track=trk, annotation_type=typ, annotation_source=src,
                annotation_method=meth, annotation_reference=ref, annotation_unit=D["unit_type"].astype(str).to_numpy(),
                annotation_label_original=lab.astype(object).where(lab.notna(), None).to_numpy(),
                annotation_label_standardized=[x[0] for x in mp], annotation_mapping_status=[x[1] for x in mp],
                annotation_confidence=[None if pd.isna(v) else str(v) for v in conf],
                annotation_availability=np.where(lab.notna() & (txt(lab) != ""), "available", np.where(lab.notna(), "empty_label", "missing")),
                annotation_tcr_independent=indep)))
    TR = tidy_na(pd.concat(tr_rows, ignore_index=True))
    TR.to_parquet(os.path.join(out, "atlas_annotation_tracks.parquet"), index=False)
    # mapping table + sources table
    mp = (TR.groupby(["atlas_group", "track", "annotation_type", "annotation_label_original"], dropna=False)
          .agg(label_standardized=("annotation_label_standardized", "first"), mapping_status=("annotation_mapping_status", "first"),
               tcr_independent=("annotation_tcr_independent", "first"), tcr_units=("unit_key", "size")).reset_index())
    mp["concept_type"] = mp["annotation_type"].map({"author_domain": "tissue domain", "author_histology": "tissue domain (histology)",
                                                    "author_cell_type": "cell type", "author_cell_state": "cell state",
                                                    "author_deconvolution": "cell type (deconvolution top type)",
                                                    "project_cell_type": "cell type (project)", "project_niche": "niche (project)",
                                                    "author_subcluster": "author sub-cluster (undocumented)",
                                                    "author_tcr_derived": "TCR-derived label (not an environment annotation)"})
    mp.to_csv(os.path.join(out, "atlas_annotation_mapping.tsv"), sep="\t", index=False)
    case = {"GSE300147": "D", "GSE328481": "B", "GSE179572": "D", "GSE238071": "B", "SCP1348": "B+C"}
    case_txt = {"A": "author niches deposited", "B": "author domains / regions deposited", "C": "author cell types / deconvolution only",
                "D": "no author spatial annotation: project niches and labels only"}
    note = {"SCP1348": "RCTD reference has 8 classes and no fibroblast or endothelial class; stroma is absorbed into the nearest "
                       "class. The top RCTD type of a bead is a cell-type call, not a niche.",
            "GSE238071": "author_tcr_class / tcrbert / bert clusters are TCR-derived and must not be used as environment labels.",
            "GSE328481": "author_PCAcluster / author_TLScluster ids are deposited without documentation; tcr_independent unknown.",
            "GSE300147": "no per-cell author labels deposited; author validation targets are only aggregate (supp. table 2).",
            "GSE179572": "no author spot annotation deposited."}
    src = (TR.groupby(["atlas_group", "track", "annotation_type", "annotation_source", "annotation_method", "annotation_reference",
                       "annotation_unit", "annotation_tcr_independent"], dropna=False)
           .agg(tcr_units=("unit_key", "size"), available=("annotation_availability", lambda v: int((v == "available").sum())),
                empty_label=("annotation_availability", lambda v: int((v == "empty_label").sum())),
                missing=("annotation_availability", lambda v: int((v == "missing").sum())),
                mapped=("annotation_mapping_status", lambda v: int((v == "mapped").sum())),
                ambiguous=("annotation_mapping_status", lambda v: int((v == "ambiguous").sum())),
                unmapped=("annotation_mapping_status", lambda v: int((v == "unmapped").sum())),
                distinct_labels=("annotation_label_original", "nunique")).reset_index())
    src["dataset"] = src["atlas_group"].str.split(":").str[0]
    src["case"] = src["dataset"].map(case); src["case_meaning"] = src["case"].map(lambda c: "; ".join(case_txt[x] for x in c.split("+")))
    src["alignment_rule"] = "unit_key = dataset:section:unit_id from the standard converter (author ids carried verbatim); re-checked against raw author files in validation"
    src["dataset_note"] = src["dataset"].map(note)
    src.to_csv(os.path.join(out, "atlas_annotation_sources.tsv"), sep="\t", index=False)
    # ---- shared genes and feature compatibility
    gene_sets, dups, gene_union = {}, {}, {}
    for g in groups:
        grp = I1.loc[I1["b2_run"] == g["b2"], "atlas_group"].iat[0]
        s_all = None; dd = set(); s_any = set()
        for s in sorted(I1.loc[I1["atlas_group"] == grp, "section"].astype(str).unique()):
            fc, fn, _ = var_info(os.path.join(root, g["standard"], s, "expression.h5ad"))
            gs = pd.Series(fn[fc == "gene"])
            dd |= set(gs[gs.duplicated()])
            s_all = set(gs) if s_all is None else s_all & set(gs)
            s_any |= set(gs)
        gene_sets[grp] = s_all; dups[grp] = dd; gene_union[grp] = s_any
    shared = sorted(set.intersection(*gene_sets.values()))          # in every section of every group (the fixed list)
    shared_any = sorted(set.intersection(*gene_union.values()))     # in >= 1 section of every group (looser; listed, flagged)
    pd.DataFrame(dict(gene=shared_any, in_every_section_of_every_group=[x in set(shared) for x in shared_any],
                      groups_with_sections_missing=[";".join(k for k, v in gene_sets.items() if x not in v) for x in shared_any],
                      duplicated_symbol_in=[",".join(k for k, v in dups.items() if x in v) for x in shared_any],
                      groups=len(gene_sets))).to_csv(os.path.join(out, "atlas_shared_genes.tsv"), sep="\t", index=False)
    log.append(("shared_genes_any_section", "ALL", "", f"{len(shared_any)} gene names in >= 1 section of every group"))
    log.append(("shared_genes", "ALL", "", f"{len(shared)} gene names in every section of all {len(gene_sets)} groups; per group "
                + "; ".join(f"{k} {len(v)}" for k, v in gene_sets.items())))
    with open(os.path.join(root, "metadata/atlas_feature_compatibility.tsv"), encoding="utf-8") as f:
        fc_txt = f.read()
    open(os.path.join(out, "atlas_feature_compatibility.tsv"), "w", encoding="utf-8").write(
        fc_txt.rstrip("\n") + f"\n# v2: {len(shared)} gene names shared by every section of all six groups: atlas_shared_genes.tsv "
        "(no batch correction; values stay platform-specific)\n")
    # ---- scale availability (from the shell files; no interpolation)
    sc_rows = []
    for g in groups:
        grp = I1.loc[I1["b2_run"] == g["b2"], "atlas_group"].iat[0]
        for s in sorted(I1.loc[I1["atlas_group"] == grp, "section"].astype(str).unique()):
            for sch in ("physical", "graph"):
                f = os.path.join(root, g["standard"], s, f"shells_{sch}.h5ad")
                if not os.path.exists(f):
                    continue
                sh = pd.Series(AB.h5_col(f, "shell")).astype(int)
                if sch == "physical":
                    ro = pd.Series(AB.h5_col(f, "r_outer_um")).astype(float)
                    radii = np.sort(ro[sh > 0].unique())
                    for S in SCALES_UM:
                        ok = radii[radii <= S + 1e-6]
                        sc_rows.append(dict(atlas_group=grp, section=s, scheme=sch, scale_um=S, ring_width_um=radii[0] if len(radii) else np.nan,
                                            max_radius_um=radii[-1] if len(radii) else np.nan, rings_within_scale=len(ok),
                                            radius_used_um=ok[-1] if len(ok) else np.nan,
                                            exact=bool(len(ok) and abs(ok[-1] - S) <= 0.01 * S), available=bool(len(ok))))
                else:
                    dm = pd.Series(AB.h5_col(f, "dist_median_um")).astype(float)
                    med = dm.groupby(sh).median()
                    for h, v in med.items():
                        if h == 0:
                            continue
                        sc_rows.append(dict(atlas_group=grp, section=s, scheme=sch, scale_um=np.nan, hop=int(h), hop_median_distance_um=v,
                                            available=True))
    SC = pd.DataFrame(sc_rows)
    ph = SC[SC["scheme"] == "physical"].groupby(["atlas_group", "scale_um"]).agg(
        sections=("section", "nunique"), sections_available=("available", "sum"), sections_exact=("exact", "sum"),
        ring_width_um_min=("ring_width_um", "min"), ring_width_um_max=("ring_width_um", "max"),
        radius_used_um_min=("radius_used_um", "min"), radius_used_um_max=("radius_used_um", "max"),
        max_radius_um=("max_radius_um", "max")).reset_index()
    ph["scheme"] = "physical"
    ph["note"] = ph["atlas_group"].map(lambda g_: "rings are 110 um steps on a 100 um spot lattice; graph hops = lattice neighbours, "
                                       "not physical rings" if g_ in ("GSE179572", "GSE238071") else "")
    gr = SC[SC["scheme"] == "graph"].groupby(["atlas_group", "hop"]).agg(sections=("section", "nunique"),
                                                                         hop_median_distance_um_min=("hop_median_distance_um", "min"),
                                                                         hop_median_distance_um_max=("hop_median_distance_um", "max")).reset_index()
    gr["scheme"] = "graph"
    pd.concat([ph, gr], ignore_index=True, sort=False).to_csv(os.path.join(out, "atlas_scale_availability.tsv"), sep="\t",
                                                               index=False, float_format="%.4g")
    SC.to_csv(os.path.join(out, "atlas_scale_availability_by_section.tsv"), sep="\t", index=False, float_format="%.4g")
    print(f"scale availability done ({time.time() - t0:.0f} s)", flush=True)
    # ---- TCR inclusion per section (author-valid calls -> included / excluded with reason)
    inc = []
    for g in groups:
        grp = I1.loc[I1["b2_run"] == g["b2"], "atlas_group"].iat[0]
        for s in sorted(I1.loc[I1["atlas_group"] == grp, "section"].astype(str).unique()):
            man = json.load(open(os.path.join(root, g["standard"], s, "manifest.json")))
            tc = man.get("tcr", {})
            n_inc = int(((I["atlas_group"] == grp) & (I["section"].astype(str) == s)).sum())
            n_v1 = int(((I1["atlas_group"] == grp) & (I1["section"].astype(str) == s)).sum())
            r = dict(atlas_group=grp, section=s, included_v2=n_inc, included_v1=n_v1, added_v2=n_inc - n_v1,
                     manifest_observations=tc.get("n_observations"))
            if g["dataset"] == "GSE300147":
                T = pd.read_parquet(os.path.join(root, g["standard"], s, "tcr_observations.parquet"),
                                    columns=["probe_owner", "probe_valid"])
                own = T["probe_owner"] == "own_patient"
                r.update(author_valid_calls=int((own & T["probe_valid"]).sum()),
                         excluded_other_patient_probe=int((~own).sum()),
                         excluded_own_probe_fails_author_rule=int((own & ~T["probe_valid"]).sum()))
            else:
                r["author_valid_calls"] = tc.get("n_observations")
                if "trb_rows_outside_tissue" in tc:
                    r["unlinkable_outside_tissue"] = tc["trb_rows_outside_tissue"]
                if "rows_outside_tissue" in tc:
                    r["unlinkable_outside_tissue"] = tc["rows_outside_tissue"]
                if "raw_geo_rows" in tc:
                    r["raw_geo_rows"] = int(tc["raw_geo_rows"])   # GEO per-UMI rows (all loci); not comparable row-for-row
                    r["author_processed_rows"] = int(tc.get("source_rows", 0))  # OSF processed TRB table rows (repeats per spot)
                    r["raw_geo_TRA_TRG_TRD_rows"] = sum(int(v) for k, v in (tc.get("raw_geo_loci") or {}).items() if k != "TRB")
                if g["dataset"] == "SCP1348":
                    D = I[(I["atlas_group"] == grp) & (I["section"].astype(str) == s)]
                    r["TRA_kept_as_attribute_co_captured_TRA"] = int((txt(D["co_captured_TRA"]) != "").sum())
            r["difference_author_valid_minus_included"] = (None if r.get("author_valid_calls") is None
                                                           else int(r["author_valid_calls"]) - n_inc)
            inc.append(r)
    INC = pd.DataFrame(inc)
    INC["note"] = INC["atlas_group"].map({
        "GSE300147": "other-patient probes = negative controls; own probes failing the McCord rule are not author-valid",
        "GSE179572": "TRB-only assay; rows on out-of-tissue barcodes cannot be placed on a spot",
        "GSE238071": "authors' processed object holds TRB; raw GEO rows outside it (incl. TRA/TRG/TRD) are pre-filter or other loci "
                     "and are not author-valid calls",
        "SCP1348:DAB-RCC": "TRA calls are carried on the TRB row (co_captured_TRA), not as separate observations (v1 converter)",
        "SCP1348:CHY-MEL": "TRA calls are carried on the TRB row (co_captured_TRA), not as separate observations (v1 converter)",
        "GSE328481": "every author bin call on an author cell bin"})
    INC.to_csv(os.path.join(out, "atlas_tcr_inclusion.tsv"), sep="\t", index=False)
    # ---- coverage, platforms, reconciliation, sources, columns
    C1 = pd.read_csv(os.path.join(root, a.v1, "atlas_coverage.tsv"), sep="\t")
    ubs = {(r_.atlas_group, r_.section): r_.spatial_units for r_ in C1[(C1["level"] == "section") & (C1["chain"] == "ALL")].itertuples()}
    C = AB.coverage(I, ubs)
    add = []
    for (lv, grp, sec, ch), D in [(("section", g_, s_, "ALL"), D_) for (g_, s_), D_ in I.groupby(["atlas_group", "section"])] + \
                                 [(("atlas_group", g_, "ALL", "ALL"), D_) for g_, D_ in I.groupby("atlas_group")]:
        add.append(dict(level=lv, atlas_group=grp, section=sec, chain=ch, v1_observations=int(D["in_atlas_v1"].sum()),
                        v2_added_observations=int((~D["in_atlas_v1"]).sum()),
                        v2_added_units=D.loc[~D["in_atlas_v1"], "unit_key"].nunique(), patients_in_group=int(D["patients_in_group"].iat[0])))
    C = C.merge(pd.DataFrame(add), on=["level", "atlas_group", "section", "chain"], how="left")
    C.to_csv(os.path.join(out, "atlas_coverage.tsv"), sep="\t", index=False)
    P1 = pd.read_csv(os.path.join(root, a.v1, "atlas_platforms.tsv"), sep="\t")
    P1 = P1.merge(SM.reset_index().rename(columns={"index": "atlas_group"}), on="atlas_group", how="left")
    P1["shell_unit_resolution"] = P1["atlas_group"].str.split(":").str[0].map(gm["shell_unit_resolution"])
    P1["annotation_case"] = P1["atlas_group"].str.split(":").str[0].map(case)
    P1.to_csv(os.path.join(out, "atlas_platforms.tsv"), sep="\t", index=False)
    rec = []
    for grp in sorted(I["atlas_group"].astype(str).unique()):
        a1 = I1[I1["atlas_group"] == grp]; a2 = I[I["atlas_group"] == grp]
        rec.append(dict(atlas_group=grp, v1_observations=len(a1), v2_observations=len(a2),
                        v1_obs_in_v2=int(a1["obs_id"].isin(a2["obs_id"]).sum()), removed=int((~a1["obs_id"].isin(a2["obs_id"])).sum()),
                        added=int((~a2["in_atlas_v1"]).sum()), v1_units=a1["unit_key"].nunique(), v2_units=a2["unit_key"].nunique(),
                        added_units=a2.loc[~a2["in_atlas_v1"], "unit_key"].nunique(), v1_clonotypes=a1["clonotype_id"].nunique(),
                        v2_clonotypes=a2["clonotype_id"].nunique(),
                        reason=("own-patient McCord-valid probe detections in cells outside our T cluster (v1 required the T cluster)"
                                if grp == "GSE300147" else "no change in rows; v2 adds columns only")))
    REC = pd.DataFrame(rec)
    REC = pd.concat([REC, pd.DataFrame([dict(atlas_group="ALL", **{c: REC[c].sum() for c in REC.columns if c not in ("atlas_group", "reason")},
                                             reason="sum of disjoint groups")])], ignore_index=True)
    REC.to_csv(os.path.join(out, "atlas_v1_v2_reconciliation.tsv"), sep="\t", index=False)
    S1 = pd.read_csv(os.path.join(root, a.v1, "atlas_sources.tsv"), sep="\t")
    S2 = pd.DataFrame([dict(atlas_group="ALL", component="atlas_v1", run=a.v1, job=AB.job_id(a.v1), registry_status="valid",
                            git_commit=open(os.path.join(root, a.v1, "git_commit_1204264.txt")).read().strip()
                            if os.path.exists(os.path.join(root, a.v1, "git_commit_1204264.txt")) else "",
                            detail="v1 index / units read; every v1 row kept"),
                       dict(atlas_group="GSE300147", component="xenium_v2_extension", run=ext, job=En["standard_job"].iat[0],
                            registry_status="pending (added after validation)", git_commit=AB.git_commit(root, ext),
                            detail=f"{len(En)} observations; shells + env rows; reproduce checks: env columns mismatching "
                                   f"{ecfg.get('env_columns_mismatching')}, shell items mismatching {ecfg.get('shell_check_items_mismatching')}, "
                                   f"lognorm max abs diff {ecfg.get('lognorm_max_abs_diff')}")])
    pd.concat([S1, S2], ignore_index=True).to_csv(os.path.join(out, "atlas_sources.tsv"), sep="\t", index=False)
    fam = {c: f for f, cs in AB.FAMILY for c in cs}
    v2fam = {c: "v2_inclusion" for c in ("in_atlas_v1", "obs_id_v1", "v2_inclusion_rule", "tier_primary_v1", "tier_primary_status", "env_built_from", "v2_inclusion")}
    v2fam.update({c: "v2_sequence_evidence" for c in ("seq_productive", "seq_productive_assessed", "seq_support_value", "seq_support_unit",
                                                      "author_call_status", "author_call_method")})
    v2fam.update({c: "v2_T_evidence" for c in ("t_marker_umis", "t_marker_genes", "t_marker_measured", "tr_transcripts_umis",
                                               "tr_transcripts_definition", "t_label_author", "t_label_author_is_T", "t_label_ours",
                                               "t_label_ours_is_T", "t_label_source", "t_label_uncertainty")})
    v2fam.update({c: "v2_spatial_assignment" for c in ("spatial_assignment_method", "spatial_unit_mixed", "background_control",
                                                       "section_background_metric", "section_background_value", "shell_unit_resolution")})
    v2fam.update({c: "v2_clonotype" for c in ("clonotype_id_v1", "clonotype_id_aa", "clonotype_id_nt", "clonotype_level_v1",
                                              "clonotype_definition_author", "clonotype_author_differs", "aa_with_multiple_nt", "clonotype_units_v2")})
    v2fam.update({c: "v2_weights" for c in ("obs_weight_unit", "unit_weight_patient", "obs_weight_patient", "patients_in_group", "weight_note")})
    v2fam.update({c: "v2_shell_normalisation" for c in ("lognorm_formula", "lognorm_denominator", "n_features_in_denominator",
                                                        "n_TR_features_in_denominator", "lognorm_denominator_includes_TR",
                                                        "gene_panel_size", "expression_source_run")})
    v2fam.update({c: "v2_annotation" for c in ("author_niche", "author_niche_status", "author_domain", "author_domain_type",
                                               "author_histology", "author_cell_type_track", "author_cell_state", "project_cell_type",
                                               "project_niche", "display_annotation", "display_annotation_track", "display_annotation_rule")})
    pd.DataFrame([dict(column=c, family=v2fam.get(c, fam.get(c, "B1_composition" if c.startswith("comp_") else "source_specific")),
                       dtype=str(I[c].dtype), non_missing=int(I[c].notna().sum()),
                       groups_with_values=",".join(sorted(I.loc[I[c].notna(), "atlas_group"].astype(str).unique())))
                  for c in I.columns]).to_csv(os.path.join(out, "atlas_columns.tsv"), sep="\t", index=False)
    pd.DataFrame(log, columns=["step", "group", "run", "detail"]).to_csv(os.path.join(out, "build_log.tsv"), sep="\t", index=False)
    commit = subprocess.run(["git", "-C", root, "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
    groups_v2 = groups + [dict(gx, standard=ext, b2=ext, atlas_group="GSE300147", role="v2 extension rows (shell files + env)")]
    json.dump(dict(atlas_version=ATLAS_VERSION, git_commit=commit, created=time.strftime("%Y-%m-%dT%H:%M:%S"), root=root, v1=a.v1,
                   xenium_ext=ext, groups=groups_v2, n_observations=len(I), n_units=int(U.shape[0]), n_v1_observations=len(I1),
                   n_added_observations=int(len(En)), shared_genes=len(shared), shared_genes_any_section=len(shared_any), markers_checked=AB.MARKERS,
                   v1_index_sha256=AB.sha256(os.path.join(root, a.v1, "atlas_index.parquet"))),
              open(os.path.join(out, "config.json"), "w"), indent=1)
    print(f"atlas v2: index {I.shape}, units {U.shape}, tracks {TR.shape}, shared genes {len(shared)} -> {out} ({time.time() - t0:.0f} s)")


if __name__ == "__main__":
    main()
