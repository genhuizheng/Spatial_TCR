#!/usr/bin/env python3
"""Build the Spatial TCR Environment Atlas v1 from the canonical runs in metadata/run_registry.tsv (no reprocessing).

Inputs (read only):
  metadata/run_registry.tsv            canonical runs: rows with use_in_atlas = yes and status valid / valid_with_review_flags
  each canonical B2 run                tcr_environment.parquet (one row per TCR observation, joined A / B1 / B2 keys) and its
                                       config (standard + niches runs it was built from; must be canonical too)
  each canonical standard run          <section>/expression.h5ad, shells_physical.h5ad, shells_graph.h5ad (obs only here)
  each canonical niches run            niches.tsv.gz, cell_features.parquet (B1 niche + neighbourhood composition per unit)
  metadata/specimens.tsv, specimen_review_flags.tsv, composition_sources.tsv, atlas_platforms.tsv,
  atlas_feature_compatibility.tsv

Atlas groups = one canonical B2 run each: GSE300147, GSE328481, GSE179572, GSE238071, SCP1348:DAB-RCC, SCP1348:CHY-MEL.
Sections are the B2 run's sections (so SCP1348 Mel_220408_09, present in the RCC standard run 1200949, is taken only from the
melanoma runs). Invalid / superseded runs are never read: a run path is accepted only if its registry row is canonical, and
a folder carrying INVALID.txt / SUPERSEDED.txt / LABEL_ERROR.txt stops the build.

Outputs (--out, a new folder):
  atlas_index.parquet      one row per TCR observation: identity, provenance, coordinates, TCR + tiers, A references
                           (expression / shell files and row keys; matrices are not copied), B1 niche + composition, B2
                           boundary attributes, availability flags, review flags, source runs + git commits
  atlas_units.parquet      one row per TCR-bearing spatial unit (the environment shared by its observations)
  atlas_coverage.tsv       counts per section / group / dataset / atlas, by chain; observations, units and clonotypes kept apart
  atlas_platforms.tsv      metadata/atlas_platforms.tsv + measured A definitions (genes, ring width, radius, hop distance)
  atlas_feature_compatibility.tsv  copy of the metadata table
  atlas_columns.tsv        column dictionary (family, source, dtype, non-missing count)
  atlas_sources.tsv        canonical runs used, with registry status, git commit and sha256 of the files read
  build_log.tsv / config.json
Missing values stay missing (NaN / <NA>); nothing is filled with 0.
"""
import argparse
import hashlib
import json
import os
import re
import subprocess
import time

import h5py
import numpy as np
import pandas as pd

ATLAS_VERSION = "v1"
CANON = ("valid", "valid_with_review_flags")
MARKERS = ["PTPRC", "CD3D", "CD3E", "CD2", "CD247", "CD8A", "CD4", "FOXP3", "GZMB", "PDCD1", "CD79A", "MS4A1", "JCHAIN",
           "CD68", "CD163", "LYZ", "COL1A1", "PECAM1", "EPCAM", "KRT5", "MKI67", "CXCL9", "CXCL13", "HLA-DRA", "TRAC", "TRBC1",
           "TRBC2"]
XENIUM_NAMES = "metadata/xenium_niches_coarseK8_names.tsv"
BOUND = ["distance_to_tissue_edge_um", "tmo_region", "tmo_structure", "tmo_distance_um", "tmo_signed_distance_um",
         "tmo_border_on_tissue_edge", "tni_compartment", "tni_interface", "tni_signed_distance_um", "tni_signed_hops",
         "nni_boundary", "nni_n_inter_edges", "nni_adjacent", "nni_region", "nni_boundary_distance_um", "nni_boundary_hops",
         "nni_nearest_other_niche", "nni_nearest_other_niche_distance_um", "author_structure", "author_tumour_signed_distance_um"]
TCR = ["chain", "cdr3_aa", "cdr3_nt", "v_gene", "d_gene", "j_gene", "c_gene", "clonotype_id", "count", "productive", "probe",
       "probe_group", "probe_owner", "probe_valid", "probe_strict", "pairing_status", "paired_chain", "paired_cdr3_aa",
       "n_cdr3_in_unit", "co_captured_TRA", "author_clone_size", "author_tcr_class", "sc_linked", "tier_sc_linked"]
TIERS = ["tier_all", "tier_productive", "tier_T", "tier_T_supported", "tier_author_tcell", "tier_all_chain", "tier_TRB",
         "tier_strict_TRB", "evidence_tier", "evidence_tier_rule", "t_evidence", "origin_evidence", "in_t_cluster",
         "tcr_bearing_cell", "strict_cell", "annot_confidence", "unit_T_transcripts", "unit_TR_transcripts", "unit_total_counts",
         "clonotype_units", "clonotype_T_units", "dist_nearest_T_um", "dist_nearest_same_clone_T_um", "same_clone_units_within_r",
         "clone_radius_um", "count_rule", "rank_on_bead", "n_trb_clones_on_bead", "bead_trb_umis", "v_identity_min",
         "j_identity_min", "valid_min"]
UNIT_ENV_EXCLUDE = None  # set in main: everything that is not per-observation


def sha256(p, block=1 << 20):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(block), b""):
            h.update(b)
    return h.hexdigest()


def read_registry(path):
    R = pd.read_csv(path, sep="\t", comment="#", dtype=str).fillna("")
    R["canonical"] = R["use_in_atlas"].eq("yes") & R["status"].isin(CANON)
    return R


def run_dir(p):
    """registry paths of niches runs end in /niches; markers live in the run folder above."""
    return os.path.dirname(p) if os.path.basename(p) == "niches" else p


def check_markers(root, p):
    bad = [m for m in ("INVALID.txt", "SUPERSEDED.txt", "LABEL_ERROR.txt") if os.path.exists(os.path.join(root, run_dir(p), m))]
    if bad:
        raise SystemExit(f"canonical run {p} carries {bad}: registry and folder disagree; fix the registry first")


def git_commit(root, p):
    for c in (os.path.join(root, run_dir(p), "git_commit.txt"), os.path.join(root, p, "git_commit.txt"),
              os.path.join(root, p, "b2", "git_commit.txt")):
        if os.path.exists(c):
            return open(c).read().strip()
    return ""


def job_id(p):
    m = re.search(r"_(\d{7})(?:/|$)", p)
    return m.group(1) if m else ""


def h5_index(path, group="obs"):
    """obs (or var) index of an h5ad as str array, read with h5py only."""
    with h5py.File(path, "r") as h:
        g = h[group]
        key = g.attrs.get("_index", "_index")
        v = g[key][()]
    return np.array([x.decode() if isinstance(x, bytes) else str(x) for x in v])


def h5_col(path, col, group="obs"):
    with h5py.File(path, "r") as h:
        g = h[group][col]
        if isinstance(g, h5py.Group):  # categorical
            cats = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in g["categories"][()]])
            codes = g["codes"][()]
            out = np.where(codes >= 0, cats[np.clip(codes, 0, None)], None)
            return out
        v = g[()]
        if v.dtype.kind in "SO":
            return np.array([x.decode() if isinstance(x, bytes) else x for x in v], dtype=object)
        return v


def h5_shape(path):
    with h5py.File(path, "r") as h:
        X = h["X"]
        return tuple(int(x) for x in (X.attrs["shape"] if isinstance(X, h5py.Group) else X.shape))


def txt(s):
    return s.astype(object).where(s.notna(), "").astype(str)


def tidy(df):
    """parquet-safe dtypes without filling missing values: object columns that hold only bools -> boolean, else string."""
    for c in df.columns:
        s = df[c]
        if isinstance(s.dtype, pd.CategoricalDtype):
            s = s.astype(object).where(s.notna(), None)
        if s.dtype == object:
            nn = s.dropna()
            if len(nn) and nn.map(lambda v: isinstance(v, (bool, np.bool_))).all():
                df[c] = s.astype("boolean")
            elif len(nn) and nn.map(lambda v: isinstance(v, (int, float, np.integer, np.floating)) and not isinstance(v, bool)).all():
                df[c] = pd.to_numeric(s)
            else:
                df[c] = s.map(lambda v: None if v is None or (isinstance(v, float) and np.isnan(v)) else str(v)).astype("string")
        elif s.dtype == bool:
            df[c] = s.astype("boolean")
    return df


def b2_config(root, b2):
    for c in ("b2/b2_config.json", "config.json"):
        p = os.path.join(root, b2, c)
        if os.path.exists(p):
            return p, json.load(open(p))
    raise SystemExit(f"no config in {b2}")


def env_path(root, b2):
    for c in ("b2/tcr_environment.parquet", "tcr_environment.parquet"):
        if os.path.exists(os.path.join(root, b2, c)):
            return os.path.join(b2, c)
    raise SystemExit(f"no tcr_environment.parquet in {b2}")


def groups_from_registry(root, R, log):
    C = R[R["canonical"]]
    out = []
    for _, r in C[C["component"] == "environment_B2"].iterrows():
        ds, b2 = r["dataset"], r["run"]
        cfgp, cfg = b2_config(root, b2)
        std = cfg.get("standard", "").rstrip("/")
        nic = cfg.get("niches", "").rstrip("/")
        cand_std = C[(C["dataset"] == ds) & (C["component"] == "standard_A")]["run"].tolist()
        cand_nic = C[(C["dataset"] == ds) & (C["component"] == "niches_B1")]["run"].tolist()
        if not nic:  # Xenium E2 config has no niches key: the dataset must have exactly one canonical niches run
            if len(cand_nic) != 1:
                raise SystemExit(f"{b2}: config names no niches run and {ds} has {len(cand_nic)} canonical niches runs")
            nic = cand_nic[0]; log.append(("pairing", ds, b2, f"niches run taken from the registry (config has none): {nic}"))
        if std not in cand_std:
            raise SystemExit(f"{b2}: standard run {std} from its config is not a canonical registry row")
        if nic not in cand_nic:
            raise SystemExit(f"{b2}: niches run {nic} from its config is not a canonical registry row")
        status = sorted({C[(C["run"] == p)]["status"].iat[0] for p in (std, nic, b2)})
        out.append(dict(dataset=ds, standard=std, niches=nic, b2=b2, b2_config=os.path.relpath(cfgp, root),
                        names=cfg.get("names") or (XENIUM_NAMES if ds == "GSE300147" else ""),
                        registry_status="valid_with_review_flags" if "valid_with_review_flags" in status else "valid",
                        scope=r["specimen_scope"], niches_sha256_config=cfg.get("niches_sha256", "")))
    return out


def load_group(root, g, plat, spec, flags, comp, log):
    E = pd.read_parquet(os.path.join(root, env_path(root, g["b2"])))
    ds = g["dataset"]
    pats = sorted(E["patient"].astype(str).unique())
    g["atlas_group"] = ds if ds != "SCP1348" else f"SCP1348:{pats[0]}"
    if ds == "SCP1348" and len(pats) != 1:
        raise SystemExit(f"SCP1348 B2 {g['b2']} holds {pats}: one specimen per group expected")
    P = plat.loc[g["atlas_group"]]
    secs = sorted(E["section"].astype(str).unique())
    log.append(("group", g["atlas_group"], g["b2"], f"{len(E)} observations, {len(secs)} sections"))
    # canonical column names: drop the B2 join's right-hand duplicates (obs copies), keep left values
    for c in list(E.columns):
        if c.endswith("_x") and c[:-2] + "_y" in E.columns:
            E = E.rename(columns={c: c[:-2]}).drop(columns=[c[:-2] + "_y"])
    E = E.copy()
    E["atlas_group"] = g["atlas_group"]; E["atlas_version"] = ATLAS_VERSION
    E["platform"] = P["platform"]; E["measurement_unit"] = P["measurement_unit"]; E["expression_level"] = P["expression_level"]
    E["shell0_single_cell"] = P["shell0_single_cell"] == "yes"
    E["coordinate_unit"] = "um"; E["coordinate_calibration"] = P["coordinates"]
    # A references (paths relative to the project root; matrices are not copied)
    std = g["standard"]
    if "shell_physical_shell0_key" not in E:  # Xenium E2 table: booleans only
        for sch in ("physical", "graph"):
            has = E[f"shell_{sch}"].astype("boolean").fillna(False).to_numpy()
            E[f"shell_{sch}_file"] = np.where(has, E["section"].astype(str) + f"/shells_{sch}.h5ad", None)
            E[f"shell_{sch}_shell0_key"] = np.where(has, E["unit_key"].astype(str) + f":{sch}:0", None)
        E["expression_file"] = E["section"].astype(str) + "/expression.h5ad"
        E = E.drop(columns=["shell_physical", "shell_graph"])
    for c in ("expression_file", "shell_physical_file", "shell_graph_file"):
        v = txt(E[c])
        E[c] = np.where(v != "", std + "/" + v, None)
    # availability, recomputed from the files (never taken from a flag column)
    has_expr = np.zeros(len(E), bool); has_sp = np.zeros(len(E), bool); has_sg = np.zeros(len(E), bool)
    max_sp = np.full(len(E), np.nan); max_sg = np.full(len(E), np.nan)
    ann_src = np.full(len(E), None, dtype=object)
    for s in secs:
        m = (E["section"].astype(str) == s).to_numpy()
        ef = os.path.join(root, std, s, "expression.h5ad")
        idx = pd.Index(h5_index(ef))
        has_expr[m] = idx.get_indexer(E.loc[m, "unit_key"].astype(str)) >= 0
        try:
            src = pd.Series(h5_col(ef, "cell_type_source"), index=idx)
            ann_src[m] = src.reindex(E.loc[m, "unit_key"].astype(str)).to_numpy()
        except KeyError:
            pass
        for sch, hv, mx in (("physical", has_sp, max_sp), ("graph", has_sg, max_sg)):
            sf = os.path.join(root, std, s, f"shells_{sch}.h5ad")
            if not os.path.exists(sf):
                continue
            fk = pd.Series(h5_col(sf, "focal_key")).astype(str); sh = pd.Series(h5_col(sf, "shell")).astype(float)
            mxs = sh.groupby(fk).max()
            keys = E.loc[m, "unit_key"].astype(str)
            sk = pd.Index(h5_index(sf))
            want = txt(E.loc[m, f"shell_{sch}_shell0_key"])
            hv[m] = (want != "").to_numpy() & (sk.get_indexer(want) >= 0)
            mx[m] = mxs.reindex(keys).to_numpy()
    E["has_expression"] = has_expr; E["has_shell_physical"] = has_sp; E["has_shell_graph"] = has_sg
    E["shell_physical_max_shell"] = max_sp; E["shell_graph_max_shell"] = max_sg
    E["annotation_source"] = ann_src
    E["has_tcr_assignment"] = (txt(E["chain"]) != "") & (txt(E["cdr3_aa"]) != "")
    # B1 from the niches run itself (source of truth), env niche kept for the integrity check
    NF = pd.read_parquet(os.path.join(root, g["niches"], "cell_features.parquet"))
    NF = NF[NF["section"].astype(str).isin(secs)].set_index("unit_key")
    fr = [c for c in NF.columns if c.startswith("frac_")]
    E = E.drop(columns=[c for c in E.columns if c.startswith("frac_") or c in ("niche_mean_count_B_plasma",)], errors="ignore")
    J = NF.reindex(E["unit_key"].astype(str))
    E["niche_env"] = E["niche"]
    E["niche"] = J["niche"].to_numpy()
    for c in ("neighbourhood_cells", "second_niche", "assignment_margin"):
        E[c] = J[c].to_numpy()
    for c in fr:
        E["comp_" + c[5:]] = J[c].to_numpy()
    E["has_niche"] = pd.notna(E["niche"]).to_numpy()
    E["has_composition"] = J[fr].notna().any(axis=1).to_numpy() if fr else False
    cfg_n = json.load(open(os.path.join(root, g["niches"], "config.json")))
    K = int(cfg_n.get("K") or np.nanmax(NF["niche"]) + 1)
    E["niche_K"] = K
    E["niche_namespace"] = f"{g['atlas_group']}:K{K}"
    E["niche_uid"] = np.where(E["has_niche"], E["niche_namespace"] + ":" + E["niche"].astype("Int64").astype(str), None)
    names = pd.read_csv(os.path.join(root, g["names"]), sep="\t", comment="#").set_index("niche") if g["names"] else None
    for c in ("niche_name", "niche_group", "niche_compartment"):
        if c in E:
            E = E.rename(columns={c: c + "_env"})
    if names is not None:
        nk = E["niche"].astype("Int64")
        for src, dst in (("name", "niche_name"), ("group", "niche_group"), ("compartment", "niche_compartment")):
            if src in names:
                E[dst] = nk.map(names[src]).astype(object).where(nk.notna(), None)
    E["niche_names_file"] = g["names"]
    cs = comp.loc[ds]
    for c in ("composition_source", "composition_method", "composition_unit", "composition_reference", "composition_confidence",
              "niche_interpretation"):
        E[c] = cs[c]
    # boundaries: available = a distance to that boundary was computed for the unit. The category columns (tni_compartment,
    # tmo_region, nni_region) are filled even where the section has no such boundary (e.g. "no_tumour_region", "Outside"
    # without a tumour outline), so they do not count as availability.
    for b, dcol in (("nni", "nni_boundary_distance_um"), ("tmo", "tmo_signed_distance_um"), ("tni", "tni_signed_distance_um")):
        E[f"has_boundary_{b}"] = E[dcol].notna().to_numpy() if dcol in E else False
    E["has_unit_label"] = (txt(E["cell_type"]) != "").to_numpy()  # a cell / bin / spot / bead label exists (source: annotation_source)
    # tiers
    rule = P["primary_tier_rule"]
    if ds == "GSE300147":
        E["tier_primary"] = E["tier_TRB"].astype("boolean")
    else:
        E["tier_primary"] = E["tier_T"].astype("boolean") & (txt(E["chain"]) == "TRB")
    E["tier_primary_rule"] = rule
    # specimen provenance + review flags (per section)
    S = spec[spec["dataset"] == ds].set_index("section")
    for c in ("specimen_id", "cancer_type", "tissue_role", "anatomical_site", "treatment_status", "patient_id_source"):
        v = S[c].reindex(E["section"].astype(str)).to_numpy() if c in S else None
        if c in E and c in ("specimen_id", "cancer_type"):
            E[c] = np.where(pd.isna(E[c]) | (txt(E[c]) == ""), v, E[c])
        else:
            E[c] = v
    F = flags[(flags["dataset"] == ds) & (flags["status"] == "open")].set_index("section")
    E["review_flag"] = E["section"].astype(str).map(F["check"]).astype(object)
    E["review_detail"] = E["section"].astype(str).map(F["evidence"]).astype(object)
    # source runs
    E["registry_status"] = g["registry_status"]
    for k in ("standard", "niches", "b2"):
        E[f"{k}_run"] = g[k]; E[f"{k}_job"] = job_id(g[k]); E[f"{k}_git_commit"] = git_commit(root, g[k])
    E["env_source"] = env_path(root, g["b2"])
    E["env_source_row"] = np.arange(len(E))
    # identity
    pr = txt(E["probe"]) if "probe" in E else ""
    E["obs_id"] = E["unit_key"].astype(str) + "|" + txt(E["chain"]) + "|" + txt(E["cdr3_aa"]) + "|" + pr
    # nucleotide-defined clonotypes (e.g. Visium): two CDR3 nt with one CDR3 aa on one unit are two observations
    dup = E["obs_id"].duplicated(keep=False)
    if dup.any() and "cdr3_nt" in E:
        E.loc[dup, "obs_id"] = E.loc[dup, "obs_id"] + "|nt:" + txt(E.loc[dup, "cdr3_nt"])
        log.append(("obs_id", g["atlas_group"], g["b2"], f"{int(dup.sum())} rows share unit+chain+CDR3 aa; cdr3_nt appended"))
    if E["obs_id"].duplicated().any():
        raise SystemExit(f"{g['atlas_group']}: obs_id not unique ({E['obs_id'].duplicated().sum()})")
    E["env_unit_key"] = E["unit_key"]
    E["n_obs_in_unit"] = E.groupby("unit_key")["obs_id"].transform("size")
    return E, secs


def measure_platform(root, g, secs):
    """measured A definitions per group (from the files; nothing assumed)."""
    std = g["standard"]
    gene_n, feat_n, units, missing = [], [], [], set()
    widths, rmax, hops, hop1d, hopmaxd = [], [], [], [], []
    for s in secs:
        ef = os.path.join(root, std, s, "expression.h5ad")
        fc = h5_col(ef, "feature_class", "var"); names = h5_index(ef, "var")
        try:
            fn = h5_col(ef, "feature_name", "var")
        except KeyError:
            fn = names
        gene_n.append(int((fc == "gene").sum())); feat_n.append(len(fc)); units.append(h5_shape(ef)[0])
        present = set(map(str, fn)) | set(map(str, names))
        missing |= {m for m in MARKERS if m not in present}
        sp = os.path.join(root, std, s, "shells_physical.h5ad")
        if os.path.exists(sp):
            with h5py.File(sp, "r") as h:
                d = json.loads(h["uns"]["shell_definition"][()])
            widths.append(float(d.get("width_um", np.nan)))
            ro = pd.Series(h5_col(sp, "r_outer_um")).astype(float); rmax.append(float(ro.max()))
        sg = os.path.join(root, std, s, "shells_graph.h5ad")
        if os.path.exists(sg):
            sh = pd.Series(h5_col(sg, "shell")).astype(int); dm = pd.Series(h5_col(sg, "dist_median_um")).astype(float)
            hops.append(int(sh.max())); hop1d.append(float(dm[sh == 1].median()))
            hopmaxd.append(float(dm[sh == sh.max()].median()))
    f = lambda v, d=2: "" if not v else (f"{min(v):.{d}f}" if min(v) == max(v) else f"{min(v):.{d}f}–{max(v):.{d}f}")
    return dict(sections=len(secs), spatial_units_total=int(sum(units)), gene_features=f(gene_n, 0), all_features=f(feat_n, 0),
                marker_genes_missing=",".join(sorted(missing)) or "none", marker_genes_checked=len(MARKERS),
                physical_ring_width_um=f(widths), physical_max_radius_um=f(rmax, 1), graph_max_hop=f(hops, 0),
                graph_hop1_median_distance_um=f(hop1d, 1), graph_last_hop_median_distance_um=f(hopmaxd, 1))


def coverage(I, units_by_section):
    rows = []

    def summ(D, level, key):
        prod = D["productive"].astype("boolean") if "productive" in D else pd.Series(pd.NA, index=D.index, dtype="boolean")
        r = dict(level=level, **key, patients=D["patient"].nunique(), sections=D["section"].nunique(),
                 tcr_observations=len(D), distinct_clonotypes=D["clonotype_id"].nunique(), tcr_bearing_units=D["unit_key"].nunique(),
                 obs_per_tcr_unit_mean=round(len(D) / max(D["unit_key"].nunique(), 1), 3), obs_per_tcr_unit_max=int(D["n_obs_in_unit"].max()) if len(D) else 0,
                 productive_obs=int((prod == True).sum()), nonproductive_obs=int((prod == False).sum()),  # noqa: E712
                 productive_not_assessed_obs=int(prod.isna().sum()),
                 tier_primary_obs=int(D["tier_primary"].fillna(False).sum()),
                 tier_T_obs=int(D["tier_T"].astype("boolean").fillna(False).sum()) if "tier_T" in D and D["tier_T"].notna().any() else pd.NA,
                 tier_T_supported_obs=int(D["tier_T_supported"].astype("boolean").fillna(False).sum()) if "tier_T_supported" in D and D["tier_T_supported"].notna().any() else pd.NA,
                 tier_primary_clonotypes=D.loc[D["tier_primary"].fillna(False), "clonotype_id"].nunique(),
                 tier_primary_units=D.loc[D["tier_primary"].fillna(False), "unit_key"].nunique())
        for f in ("has_expression", "has_shell_physical", "has_shell_graph", "has_composition", "has_niche", "has_boundary_nni",
                  "has_boundary_tmo", "has_boundary_tni", "has_unit_label"):
            r[f"frac_{f}"] = round(float(D[f].astype(float).mean()), 4) if len(D) else np.nan
        r["missing_niche_obs"] = int((~D["has_niche"].astype(bool)).sum())
        r["missing_composition_obs"] = int((~D["has_composition"].astype(bool)).sum())
        r["review_flag_sections"] = ";".join(sorted(D.loc[D["review_flag"].notna(), "section"].astype(str).unique()))
        return r
    for ch in ("ALL", "TRA", "TRB"):
        J = I if ch == "ALL" else I[I["chain"].astype(str) == ch]
        if not len(J):
            continue
        for (grp, sec), D in J.groupby(["atlas_group", "section"]):
            r = summ(D, "section", dict(dataset=D["dataset"].iat[0], atlas_group=grp, section=sec, chain=ch))
            r["spatial_units"] = units_by_section.get((grp, sec), np.nan); rows.append(r)
        for grp, D in J.groupby("atlas_group"):
            r = summ(D, "atlas_group", dict(dataset=D["dataset"].iat[0], atlas_group=grp, section="ALL", chain=ch))
            r["spatial_units"] = sum(v for (g_, _), v in units_by_section.items() if g_ == grp); rows.append(r)
        for ds, D in J.groupby("dataset"):
            r = summ(D, "dataset", dict(dataset=ds, atlas_group="ALL", section="ALL", chain=ch))
            r["spatial_units"] = sum(v for (g_, _), v in units_by_section.items() if g_.split(":")[0] == ds); rows.append(r)
        # atlas level: counts are sums of disjoint groups; rates are NOT pooled (left empty) because calling depth and
        # confidence differ by platform; read them per dataset
        r = summ(J, "atlas", dict(dataset="ALL", atlas_group="ALL", section="ALL", chain=ch))
        for k in list(r):
            if k.startswith("frac_") or k.startswith("obs_per"):
                r[k] = np.nan
        r["spatial_units"] = sum(units_by_section.values()); r["note"] = "counts summed over disjoint groups; rates not pooled"
        rows.append(r)
    C = pd.DataFrame(rows)
    C["unit_type_mix"] = ""
    lead = ["level", "dataset", "atlas_group", "section", "chain", "patients", "sections", "spatial_units", "tcr_bearing_units",
            "tcr_observations", "distinct_clonotypes"]
    return C[lead + [c for c in C.columns if c not in lead and c != "unit_type_mix"]]


FAMILY = [("identity", ["obs_id", "atlas_version", "atlas_group", "dataset", "platform", "assay", "specimen_id", "cancer_type",
                        "tissue_role", "anatomical_site", "treatment_status", "patient_id_source", "patient", "section", "unit_id",
                        "unit_key", "env_unit_key", "unit_type", "measurement_unit", "expression_level", "shell0_single_cell",
                        "n_obs_in_unit"]),
          ("coordinates", ["x_um", "y_um", "x_raw", "y_raw", "coordinate_unit", "coordinate_calibration"]),
          ("tcr", TCR), ("tcr_confidence", ["tier_primary", "tier_primary_rule"] + TIERS + ["review_flag", "review_detail"]),
          ("A_references", ["expression_file", "shell_physical_file", "shell_physical_shell0_key", "shell_physical_max_shell",
                            "shell_graph_file", "shell_graph_shell0_key", "shell_graph_max_shell"]),
          ("B1", ["niche", "niche_uid", "niche_namespace", "niche_K", "niche_name", "niche_group", "niche_compartment",
                  "assignment_margin", "second_niche", "neighbourhood_cells", "niche_names_file", "composition_source",
                  "composition_method", "composition_unit", "composition_reference", "composition_confidence",
                  "niche_interpretation"]),
          ("B2", BOUND),
          ("annotation", ["cell_type", "cell_type_fine", "cell_type_coarse", "cell_type_coarse_l2", "annotation_source",
                          "structural_annotation"]),
          ("availability", ["has_tcr_assignment", "has_expression", "has_shell_physical", "has_shell_graph", "has_composition",
                            "has_niche", "has_boundary_nni", "has_boundary_tmo", "has_boundary_tni", "has_unit_label"]),
          ("provenance", ["registry_status", "standard_run", "standard_job", "standard_git_commit", "niches_run", "niches_job",
                          "niches_git_commit", "b2_run", "b2_job", "b2_git_commit", "env_source", "env_source_row", "niche_env",
                          "niche_name_env", "niche_group_env", "niche_compartment_env"])]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", default=".")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    root = os.path.abspath(a.root); out = a.out; os.makedirs(out, exist_ok=True)
    t0 = time.time(); log = []
    R = read_registry(os.path.join(root, "metadata/run_registry.tsv"))
    plat = pd.read_csv(os.path.join(root, "metadata/atlas_platforms.tsv"), sep="\t", comment="#").set_index("atlas_group")
    spec = pd.read_csv(os.path.join(root, "metadata/specimens.tsv"), sep="\t", comment="#", dtype=str)
    flags = pd.read_csv(os.path.join(root, "metadata/specimen_review_flags.tsv"), sep="\t", comment="#", dtype=str)
    comp = pd.read_csv(os.path.join(root, "metadata/composition_sources.tsv"), sep="\t", comment="#").set_index("dataset")
    groups = groups_from_registry(root, R, log)
    for g in groups:
        for k in ("standard", "niches", "b2"):
            check_markers(root, g[k])
    parts, platrows, units_by_section, sources = [], [], {}, []
    seen_sections = {}
    for g in groups:
        E, secs = load_group(root, g, plat, spec, flags, comp, log)
        for s in secs:
            if (g["dataset"], s) in seen_sections:
                raise SystemExit(f"section {s} in two atlas groups ({seen_sections[(g['dataset'], s)]}, {g['atlas_group']})")
            seen_sections[(g["dataset"], s)] = g["atlas_group"]
            units_by_section[(g["atlas_group"], s)] = h5_shape(os.path.join(root, g["standard"], s, "expression.h5ad"))[0]
        parts.append(E)
        m = measure_platform(root, g, secs)
        platrows.append(dict(atlas_group=g["atlas_group"], **plat.loc[g["atlas_group"]].to_dict(), **m))
        nsha = sha256(os.path.join(root, g["niches"], "niches.tsv.gz"))
        for k in ("standard", "niches", "b2"):
            sources.append(dict(atlas_group=g["atlas_group"], component=k, run=g[k], job=job_id(g[k]), registry_status=R.loc[R["run"] == g[k], "status"].iat[0],
                                git_commit=git_commit(root, g[k]), detail=(f"niches.tsv.gz sha256 {nsha}; B2 config records {g['niches_sha256_config'] or 'none'}" if k == "niches" else
                                                                          f"env {env_path(root, g['b2'])} sha256 {sha256(os.path.join(root, env_path(root, g['b2'])))}" if k == "b2" else
                                                                          f"{len(secs)} sections: {','.join(secs)}")))
        print(f"{g['atlas_group']}: {len(E)} observations, {E['unit_key'].nunique()} units, {len(secs)} sections ({time.time() - t0:.0f} s)", flush=True)
    I = pd.concat(parts, ignore_index=True, sort=False)
    order = [c for _, cs in FAMILY for c in cs if c in I.columns]
    extra = [c for c in I.columns if c not in order]
    comp_cols = sorted(c for c in extra if c.startswith("comp_"))
    other = [c for c in extra if c not in comp_cols]
    I = tidy(I[order + comp_cols + other])
    I.to_parquet(os.path.join(out, "atlas_index.parquet"), index=False)
    # unit table: environment columns (everything that is not per-observation)
    # environment columns only (declared families + comp_*); TCR, tier and source-specific columns stay per observation
    env_fam = {"identity", "coordinates", "A_references", "B1", "B2", "annotation", "availability", "provenance"}
    unit_level = {"n_cdr3_in_unit", "unit_T_transcripts", "unit_TR_transcripts", "unit_total_counts", "bead_trb_umis",
                  "n_trb_clones_on_bead"}
    env = {c for f, cs in FAMILY if f in env_fam for c in cs} | unit_level
    ucols = [c for c in I.columns if (c in env or c.startswith("comp_")) and c not in ("obs_id", "env_source_row", "n_obs_in_unit")]
    U = I.drop_duplicates("unit_key")[ucols].reset_index(drop=True)  # whole first row per unit (check 6 verifies identity)
    agg = I.groupby("unit_key", sort=False).agg(n_observations=("obs_id", "size"), n_clonotypes=("clonotype_id", "nunique"),
                                                chains=("chain", lambda v: ",".join(sorted(set(map(str, v))))),
                                                any_tier_primary=("tier_primary", lambda v: bool(v.fillna(False).any())))
    U = U.merge(agg, left_on="unit_key", right_index=True)
    tidy(U).to_parquet(os.path.join(out, "atlas_units.parquet"), index=False)
    C = coverage(I, units_by_section)
    C.to_csv(os.path.join(out, "atlas_coverage.tsv"), sep="\t", index=False)
    pd.DataFrame(platrows).to_csv(os.path.join(out, "atlas_platforms.tsv"), sep="\t", index=False)
    with open(os.path.join(root, "metadata/atlas_feature_compatibility.tsv"), encoding="utf-8") as f:
        open(os.path.join(out, "atlas_feature_compatibility.tsv"), "w", encoding="utf-8").write(f.read())
    fam = {c: f for f, cs in FAMILY for c in cs}
    pd.DataFrame([dict(column=c, family=fam.get(c, "B1_composition" if c.startswith("comp_") else "source_specific"),
                       dtype=str(I[c].dtype), non_missing=int(I[c].notna().sum()),
                       groups_with_values=",".join(sorted(I.loc[I[c].notna(), "atlas_group"].astype(str).unique())))
                  for c in I.columns]).to_csv(os.path.join(out, "atlas_columns.tsv"), sep="\t", index=False)
    pd.DataFrame(sources).to_csv(os.path.join(out, "atlas_sources.tsv"), sep="\t", index=False)
    pd.DataFrame(log, columns=["step", "group", "run", "detail"]).to_csv(os.path.join(out, "build_log.tsv"), sep="\t", index=False)
    try:
        commit = subprocess.run(["git", "-C", root, "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
    except Exception:
        commit = ""
    json.dump(dict(atlas_version=ATLAS_VERSION, git_commit=commit, created=time.strftime("%Y-%m-%dT%H:%M:%S"), root=root,
                   groups=groups, n_observations=len(I), n_units=int(U.shape[0]), markers_checked=MARKERS),
              open(os.path.join(out, "config.json"), "w"), indent=1)
    print(f"atlas_index {I.shape}, units {U.shape}, coverage {C.shape} -> {out} ({time.time() - t0:.0f} s)")


if __name__ == "__main__":
    main()
