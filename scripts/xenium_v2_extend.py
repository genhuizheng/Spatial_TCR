#!/usr/bin/env python3
"""Atlas v2, GSE300147 (Xenium): add the own-patient valid-probe detections that v1 left out.

v1 kept a Xenium TCR observation only when the probe passed the McCord et al. 2026 rule (own-patient probe, >= 5 T-cluster
cells, relative enrichment 1, patient sections pooled; `probe_valid`) AND the cell was in our T cluster (`tcr_bearing_cell`).
The second condition is our cell-type annotation, not an author rule. v2 keeps every detection with probe_owner ==
own_patient and probe_valid == True, whatever the cell's annotation; the T-cluster label stays as metadata
(in_t_cluster). Other-patient probes stay negative controls only; own-patient probes that fail the McCord rule stay out
(both are counted in excluded_detections.tsv).

Nothing upstream is recomputed. Per section, read only:
  v1 standard   <standard>/<section>/expression.h5ad, tcr_observations.parquet, shells_{physical,graph}.h5ad
  v1 B2 / E2    boundaries/<section>/boundaries.parquet of the B2 run, b2/provenance.json (niches run), E2
                cell_covariates.parquet, the E2 annotation-confidence table, the E2 tcr_environment.parquet (check only)
and write, in --out (a new folder):
  <section>/shells_physical.h5ad, shells_graph.h5ad   shells of the NEW focal cells only, built with the v1 functions and
                the v1 parameters of that section (xenium_shells.py: width, rings, hops, edge filter, occupancy radius
                from the v1 shell_definition). n_tcr_cells / n_same_probe_cells count v1 TCR-bearing cells (the v1
                definition), so v1 and v2 rows are comparable; obs adds focal_inclusion.
  <section>/expression.h5ad -> symlink to the v1 file (unchanged)
  <section>/reproduce_check.tsv   the same code run on --check-cells v1 focal cells, compared with the v1 shell files
                (raw counts exactly, lognorm, every obs column)
  tcr_environment.parquet          one row per NEW observation, the v1 E2 columns built the same way as v1
                (xenium_b2.py + e2_tcr_analyses.environment); v1 analysis tiers (tier_all_chain / tier_TRB /
                tier_strict_TRB) are False and clonotype_cells is missing for these rows (both are v1 analysis
                definitions on TCR-bearing T-cluster cells)
  env_reproduce_check.tsv          the same construction applied to the v1 observations, compared with the canonical v1
                tcr_environment.parquet column by column
  unit_t_markers.parquet           T-cell marker counts (CD3D, CD3E, CD3G if present, CD2, CD247; TRAC, TRBC1, TRBC2) of
                every unit with an included observation (v1 and new): measured evidence, not a filter
  section_background.tsv           other-patient probe detections per section (negative-control background)
  excluded_detections.tsv          detections not included, by section and reason
  trace_check.tsv                  every new observation's probe count re-read from the expression matrix
  config.json, git_commit.txt
"""
import argparse
import json
import os
import subprocess
import sys
import time

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from xenium_shells import build, coverage, delaunay_adjacency, graph_members, physical_members, write_tsv  # noqa: E402

MARKERS = ["CD3D", "CD3E", "CD3G", "CD2", "CD247"]
TR_CONST = ["TRAC", "TRBC1", "TRBC2"]
ROW_HDR = ["sample", "focal_cell_id", "focal_strict", "shell", "scheme", "r_inner_um", "r_outer_um", "area_um2", "coverage",
           "n_cells", "n_cells_with_counts", "gene_counts", "dist_median_um", "dist_max_um", "n_tcr_cells", "n_same_probe_cells"]
E2_ADD = ["tile", "n_cells_r", "n_T_r", "epi_frac_r", "gene_counts", "cell_area_um2", "nucleus_present", "nucleus_to_cell_area",
          "TRBC", "TRAC", "CD3", "epi_spill", "offpatient_TRA", "offpatient_TRB", "propensity", "tni_compartment_alt",
          "legacy_niche", "assignment_margin", "second_niche"]


def shells_for(focal, X, xy, gene_cols, tree, adj, cfg, tcr_cell, P_all, P_v1):
    """physical + graph shells of `focal` (cell indices), exactly as xenium_shells.main, v1 parameters."""
    width, K, H, occ = float(cfg["width_um"]), int(cfg["n_physical_rings"]), int(cfg["max_hops"]), float(cfg["coverage_occupancy_um"])
    S = (P_v1 @ P_all[focal].T).tocsc()

    def share(fidx, c):
        out = np.zeros(len(c))
        order = np.argsort(fidx, kind="stable")
        fs = fidx[order]
        b = np.searchsorted(fs, np.arange(len(focal) + 1))
        for i in range(len(focal)):
            sel = order[b[i]:b[i + 1]]
            col = S.indices[S.indptr[i]:S.indptr[i + 1]]
            out[sel] = np.isin(c[sel], col)
        return out

    cov = coverage(tree, xy, focal, width, K, occ)
    res = {}
    for scheme, n_shell, members in (("physical", K + 1, physical_members(tree, xy, focal, width, K)),
                                     ("graph", H + 1, graph_members(adj, xy, focal, H))):
        raw, ln, st = build(focal, n_shell, members, X, gene_cols, tcr_cell.astype(float), share)
        res[scheme] = (n_shell, raw, ln, st)
    return res, cov, width


def rows_table(path, section, bc, focal, strict, scheme, n_shell, st, cov, width, tcr_cell):
    """shell row table written and read back exactly as v1 (%.4g floats via write_tsv)."""
    rows = []
    for i in range(len(focal) * n_shell):
        f, s = divmod(i, n_shell)
        ci = focal[f]
        if scheme == "physical":
            ri, ro = (0.0, 0.0) if s == 0 else ((s - 1) * width, s * width)
            area = None if s == 0 else float(np.pi * (ro ** 2 - ri ** 2))
            geo = [ri, ro, area, float(cov[f, s])]
        else:
            geo = [None, None, None, None]
        self_tcr = int(tcr_cell[ci]) if s == 0 else 0   # v1 subtracted the focal cell itself (always TCR-bearing there)
        rows.append([section, bc[ci], "yes" if strict[ci] else "no", s, scheme] + geo +
                    [int(st["n_cells"][i]), int(st["n_nonzero"][i]), int(st["gene_total"][i]),
                     None if np.isnan(st["dmed"][i]) else float(st["dmed"][i]),
                     None if np.isnan(st["dmax"][i]) else float(st["dmax"][i]),
                     int(st["n_tcr"][i]) - self_tcr, int(st["same"][i]) - self_tcr])
    write_tsv(path, ROW_HDR, rows)
    so = pd.read_csv(path, sep="\t", dtype={"focal_cell_id": str})
    return so


def compare_obs(new, old, cols):
    out = []
    for c in cols:
        a, b = new[c], old[c]
        if pd.api.types.is_numeric_dtype(a) and pd.api.types.is_numeric_dtype(b):
            av, bv = a.to_numpy(float), b.to_numpy(float)
            bad = ~((np.isnan(av) & np.isnan(bv)) | np.isclose(av, bv, rtol=1e-6, atol=1e-9))
        else:
            bad = a.astype(str).to_numpy() != b.astype(str).to_numpy()
        out.append((c, int(bad.sum())))
    return out


def env_rows(V, B, shell_keys, names, top, comp, tiers_v1):
    """xenium_b2.py b2_observations construction for observation rows V of one section."""
    V = V.copy()
    if tiers_v1:
        V["tier_all_chain"] = True
        V["tier_TRB"] = V["chain"] == "TRB"
        V["tier_strict_TRB"] = (V["chain"] == "TRB") & V["strict_cell"]
    else:  # v1 analysis tiers are defined on TCR-bearing T-cluster cells only
        V["tier_all_chain"] = False; V["tier_TRB"] = False; V["tier_strict_TRB"] = False
    V = V.merge(B.drop(columns=["unit_id", "section", "x_um", "y_um", "cell_type"]), on="unit_key", how="left")
    V["niche_name"] = V["niche"].map(lambda c: names.get(int(c), f"niche {int(c)}") if pd.notna(c) else "")
    V["niche_top_genes"] = V["niche"].map(lambda c: top.get(int(c), "") if pd.notna(c) else "")
    for ct in [c for c in comp.columns if c != "n_cells"]:
        V[f"niche_mean_count_{ct}"] = V["niche"].map(lambda c: comp.loc[int(c), ct] if pd.notna(c) else np.nan)
    V["shell_physical"] = V["unit_key"].isin(shell_keys["physical"])
    V["shell_graph"] = V["unit_key"].isin(shell_keys["graph"])
    V["has_niche"] = V["niche"].notna()
    V["has_nni_distance"] = V["nni_boundary_distance_um"].notna()
    V["has_tmo_outline"] = V["tmo_region"].notna() & (V["tmo_structure"] != "no_outline")
    V["has_tni"] = V["tni_signed_distance_um"].notna()
    V["complete_core"] = V["shell_physical"] & V["shell_graph"] & V["has_niche"] & V["has_nni_distance"]
    V["pairing_status"] = "unpaired: one chain per probe; TRA+TRB in one cell = co-detection"
    return V


def e2_columns(E, D, annot, shell_obs, clonotype_cells):
    """e2_tcr_analyses.environment() columns."""
    add = [c for c in E2_ADD if c in D.columns and c not in E.columns]
    E = E.merge(D[add], left_on="unit_key", right_index=True, how="left")
    an = annot.reindex(E["unit_key"])
    for c, nn in (("confidence", "annot_confidence"), ("corr_agree", "annot_corr_agree"), ("corr_margin", "annot_corr_margin"),
                  ("nb_excluded_frac", "annot_nb_excluded_frac")):
        if c in an.columns:
            E[nn] = an[c].to_numpy()
    E["near_tissue_edge_50um"] = E["distance_to_tissue_edge_um"] <= 50
    g_rows = []
    for s_, (ph, gr) in shell_obs.items():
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
    Q = pd.concat(g_rows)
    E = E.merge(Q, left_on="unit_key", right_index=True, how="left")
    E["flag_phys_shell1_empty"] = E["phys_shell1_cells"] == 0
    E["flag_graph_hop1_stretched"] = E["graph_hop1_dist_max_um"] > 3 * E["ring_width_um"]
    E["clonotype_cells"] = E.groupby("clonotype_id")["unit_key"].transform("nunique") if clonotype_cells else np.nan
    E["flag_low_niche_margin"] = E["assignment_margin"] < 0.1
    E["flag_near_tni_interface_20um"] = E["tni_signed_distance_um"].abs() <= 20
    E["flag_annotation_not_confident"] = E.get("annot_confidence", pd.Series("", index=E.index)) != "confident"
    return E


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--standard", default="outputs/standard/GSE300147/20261206_202240_1198733")
    ap.add_argument("--e2", default="outputs/e2_tcr/20261206_213638_1198908", help="canonical v1 environment_B2 run")
    ap.add_argument("--out", required=True)
    ap.add_argument("--check-cells", type=int, default=25, help="v1 focal cells per section rebuilt and compared with v1")
    ap.add_argument("--sections", default=None)
    ap.add_argument("--seed", type=int, default=0)
    a = ap.parse_args()
    import anndata as ad
    t0 = time.time()
    os.makedirs(a.out, exist_ok=True)
    root = os.getcwd()
    commit = subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
    open(os.path.join(a.out, "git_commit.txt"), "w").write(commit + "\n")
    e2cfg = json.load(open(os.path.join(a.e2, "config.json")))
    if os.path.realpath(e2cfg["standard"]) != os.path.realpath(a.standard):
        raise SystemExit(f"E2 run {a.e2} was built from {e2cfg['standard']}, not {a.standard}")
    b2run = e2cfg["b2run"]
    prov = json.load(open(os.path.join(b2run, "b2", "provenance.json")))
    nich = prov.get("niches") or ""
    if not os.path.isabs(nich):
        nich = os.path.join(root, nich)
    comp = pd.read_csv(os.path.join(nich, "niche_composition.tsv"), sep="\t").set_index("niche")
    genes = pd.read_csv(os.path.join(nich, "niche_genes.tsv"), sep="\t")
    top = genes.groupby("niche")["gene"].apply(lambda g: ",".join(list(g)[:10]))
    names_file = prov.get("names") or "metadata/xenium_niches_coarseK8_names.tsv"
    nm = pd.read_csv(names_file, sep="\t", comment="#", dtype={"niche": int})
    names = dict(zip(nm["niche"], nm["name"]))
    print(f"B2 {b2run}: niches {nich}, names {names_file}", flush=True)
    rng = np.random.default_rng(a.seed)
    secs = sorted(d for d in os.listdir(a.standard) if os.path.exists(os.path.join(a.standard, d, "manifest.json")))
    if a.sections:
        secs = [s for s in secs if s in a.sections.split(",")]
    new_obs, v1_obs, shell_obs_new, shell_obs_v1 = [], [], {}, {}
    rep, trace, marker_rows, bg, excl, sec_rows = [], [], [], [], [], []
    for s in secs:
        ts = time.time()
        d = os.path.join(a.out, s); os.makedirs(d, exist_ok=True)
        ef = os.path.join(a.standard, s, "expression.h5ad")
        A = ad.read_h5ad(ef)
        X = sparse.csr_matrix(A.X).astype(np.int64)
        obs, var = A.obs, A.var
        bc = obs["unit_id"].astype(str).to_numpy()
        keys = obs.index.astype(str).to_numpy()
        kpos = pd.Series(np.arange(len(keys)), index=keys)
        xy = obs[["x_um", "y_um"]].to_numpy(float)
        gene_cols = np.where(var["feature_class"].astype(str).to_numpy() == "gene")[0]
        T = pd.read_parquet(os.path.join(a.standard, s, "tcr_observations.parquet"))
        own = T["probe_owner"] == "own_patient"
        newm = own & T["probe_valid"].astype(bool) & ~T["tcr_bearing_cell"].astype(bool)
        oldm = T["tcr_bearing_cell"].astype(bool)
        # background and exclusions (descriptive)
        isT = obs["cell_type"].astype(str).to_numpy() == "T"
        oth = T[~own]
        oth_units = oth["unit_key"].unique()
        oth_T = int(np.isin(oth_units, keys[isT]).sum())
        bg.append(dict(section=s, patient=str(obs["patient"].iat[0]), cells=len(keys), T_cluster_cells=int(isT.sum()),
                       other_patient_detections=len(oth), cells_with_other_patient_probe=len(oth_units),
                       frac_cells_with_other_patient_probe=len(oth_units) / len(keys),
                       frac_T_cluster_cells_with_other_patient_probe=oth_T / max(int(isT.sum()), 1),
                       frac_nonT_cells_with_other_patient_probe=(len(oth_units) - oth_T) / max(len(keys) - int(isT.sum()), 1),
                       own_valid_detections=int((own & T["probe_valid"].astype(bool)).sum()),
                       cells_with_own_valid_probe=T.loc[own & T["probe_valid"].astype(bool), "unit_key"].nunique()))
        for reason, m in (("other_patient_probe: negative control (McCord et al. 2026)", ~own),
                          ("own_patient_probe_fails_mccord_rule (probe_valid False)", own & ~T["probe_valid"].astype(bool))):
            excl.append(dict(dataset="GSE300147", section=s, reason=reason, detections=int(m.sum()),
                             units=T.loc[m, "unit_key"].nunique(), in_T_cluster=int(T.loc[m, "in_t_cluster"].astype(bool).sum())))
        # v1 shell files and parameters
        v1sh = {sch: ad.read_h5ad(os.path.join(a.standard, s, f"shells_{sch}.h5ad")) for sch in ("physical", "graph")
                if os.path.exists(os.path.join(a.standard, s, f"shells_{sch}.h5ad"))}
        if not v1sh:
            sec_rows.append(dict(section=s, new_observations=int(newm.sum()), note="no v1 shell files"))
            continue
        cfg = json.loads(v1sh["physical"].uns["shell_definition"])
        v1_focal_keys = pd.unique(v1sh["physical"].obs["focal_key"].astype(str))
        tcr_cell = np.zeros(len(keys), bool); tcr_cell[kpos.reindex(v1_focal_keys).to_numpy()] = True
        pass_names = list(cfg["passing_probes"])
        valid_names = sorted(T.loc[own & T["probe_valid"].astype(bool), "probe"].unique())
        vidx = pd.Index(var.index.astype(str))
        pcols = vidx.get_indexer(pass_names)
        P_all = (X[:, pcols] > 0).astype(np.int8).tocsr()
        P_v1 = sparse.csr_matrix(P_all.multiply(tcr_cell[:, None])); P_v1.eliminate_zeros()
        tb_units = set(T.loc[oldm, "unit_key"])
        new_units = sorted(T.loc[newm, "unit_key"].unique(), key=lambda k: kpos[k])
        focal_new = kpos.reindex(new_units).to_numpy()
        # trace every new observation to the matrix
        tr = T.loc[newm, ["unit_key", "probe", "count"]]
        mc = np.asarray(X[kpos.reindex(tr["unit_key"]).to_numpy(), vidx.get_indexer(tr["probe"])]).ravel()
        trace.append(dict(section=s, new_observations=len(tr), matrix_count_equal=int((mc == tr["count"].to_numpy()).sum()),
                          matrix_count_ge1=int((mc >= 1).sum()), probes_in_v1_passing_set=int(tr["probe"].isin(pass_names).sum()),
                          units_in_T_cluster=int(np.isin(new_units, keys[isT]).sum()), units_in_v1_focal=int(np.isin(new_units, v1_focal_keys).sum()),
                          valid_probe_set_equals_v1_passing=sorted(valid_names) == sorted(pass_names),
                          v1_focal_equals_tcr_bearing_units=set(v1_focal_keys) == tb_units))
        tree = cKDTree(xy)
        adj, elen, n_all, eqc = delaunay_adjacency(xy, cfg.get("max_edge_um"), cfg.get("edge_filter", "cellcharter+gap"),
                                                   float(cfg.get("edge_percentile", 99.0)), float(cfg["coverage_occupancy_um"]), tree)
        vq = cfg.get("edge_filter_qc", {})
        strict = np.zeros(len(keys), bool)
        strict[kpos.reindex(T.loc[T["strict_cell"].astype(bool), "unit_key"].unique()).to_numpy()] = True
        chk_keys = rng.choice(v1_focal_keys, size=min(a.check_cells, len(v1_focal_keys)), replace=False)
        focal_chk = np.sort(kpos.reindex(chk_keys).to_numpy())
        out_obs = {}
        for tag, focal in (("check", focal_chk), ("new", focal_new)):
            if not len(focal):
                continue
            res, cov, width = shells_for(focal, X, xy, gene_cols, tree, adj, cfg, tcr_cell, P_all, P_v1)
            for sch, (n_shell, raw, ln, st) in res.items():
                tsvp = os.path.join(d, f"shells_{sch}_rows{'_check' if tag == 'check' else ''}.tsv")
                so = rows_table(tsvp, s, bc, focal, strict, sch, n_shell, st, cov, width, tcr_cell)
                so.insert(1, "focal_key", [f"GSE300147:{s}:{b}" for b in so["focal_cell_id"]])
                so.index = pd.Index([f"{k}:{sch}:{x}" for k, x in zip(so["focal_key"], so["shell"])], name="shell_key")
                if tag == "check":
                    V1 = v1sh[sch]
                    ri = V1.obs_names.get_indexer(so.index)
                    raw1 = sparse.csr_matrix(V1.X[ri]).astype(np.int64); ln1 = sparse.csr_matrix(V1.layers["lognorm"][ri])
                    draw = abs(raw1 - raw); dln = abs(ln1.astype(np.float64) - ln.astype(np.float64))
                    rep.append(dict(section=s, scheme=sch, item="rows_found", n=len(ri), mismatch=int((ri < 0).sum())))
                    rep.append(dict(section=s, scheme=sch, item="raw_counts", n=int(raw.nnz), mismatch=int(draw.nnz)))
                    rep.append(dict(section=s, scheme=sch, item="lognorm_max_abs_diff", n=int(ln.nnz),
                                    mismatch=float(dln.max()) if dln.nnz else 0.0))
                    for c, nb in compare_obs(so, V1.obs.iloc[ri], [c for c in ROW_HDR if c in V1.obs.columns] + ["focal_key"]):
                        rep.append(dict(section=s, scheme=sch, item=f"obs:{c}", n=len(so), mismatch=nb))
                    continue
                so["focal_inclusion"] = "v2: own-patient McCord-valid probe; cell outside our T cluster (v1 excluded it)"
                S_ = ad.AnnData(X=raw, obs=so, var=v1sh[sch].var.copy())
                S_.layers["lognorm"] = ln
                c2 = dict(cfg)
                c2["v2_extension"] = dict(script="scripts/xenium_v2_extend.py", git_commit=commit, v1_standard=a.standard,
                                          focal_set="own-patient McCord-valid probe detected, cell not a v1 TCR-bearing cell",
                                          n_focal=int(len(focal)), n_tcr_cells_definition="v1 TCR-bearing (T-cluster) cells",
                                          edge_filter_qc_recomputed=eqc)
                S_.uns["shell_definition"] = json.dumps(c2)
                S_.write_h5ad(os.path.join(d, f"shells_{sch}.h5ad"), compression="gzip")
                out_obs[sch] = so
        for k in ("edges_total", "edges_kept", "removed_percentile", "removed_gap"):
            rep.append(dict(section=s, scheme="graph", item=f"edge_qc:{k}", n=int(eqc[k]), mismatch=int(eqc[k] - vq.get(k, -1))))
        lnk = os.path.join(d, "expression.h5ad")
        if not os.path.lexists(lnk):
            os.symlink(os.path.realpath(ef), lnk)
        # environment rows (new and, for the reproduction check, v1)
        B = pd.read_parquet(os.path.join(b2run, "boundaries", s, "boundaries.parquet"))
        nk = {sch: set(out_obs[sch]["focal_key"]) if sch in out_obs else set() for sch in ("physical", "graph")}
        ok = {sch: set(v1sh[sch].obs["focal_key"].astype(str)) for sch in v1sh}
        if newm.any():
            new_obs.append(env_rows(T[newm], B, nk, names, top, comp, tiers_v1=False))
            shell_obs_new[s] = (out_obs["physical"][["focal_key", "shell", "r_outer_um", "n_cells", "coverage"]],
                                out_obs["graph"][["focal_key", "shell", "n_cells", "dist_max_um"]])
        if oldm.any():
            v1_obs.append(env_rows(T[oldm], B, ok, names, top, comp, tiers_v1=True))
            shell_obs_v1[s] = (v1sh["physical"].obs[["focal_key", "shell", "r_outer_um", "n_cells", "coverage"]],
                               v1sh["graph"].obs[["focal_key", "shell", "n_cells", "dist_max_um"]])
        # T-marker evidence for every included unit
        inc_units = sorted(set(T.loc[newm | oldm, "unit_key"]), key=lambda k: kpos[k])
        ii = kpos.reindex(inc_units).to_numpy()
        M = pd.DataFrame({"unit_key": inc_units, "section": s})
        for g in MARKERS + TR_CONST:
            j = vidx.get_indexer([g])[0]
            M[g] = np.asarray(X[ii, j].todense()).ravel() if j >= 0 else np.nan
        present = [g for g in MARKERS if vidx.get_indexer([g])[0] >= 0]
        M["t_marker_umis"] = M[present].sum(axis=1)
        M["t_marker_genes"] = ",".join(present)
        M["gene_counts"] = np.asarray(X[ii][:, gene_cols].sum(axis=1)).ravel()
        M["in_t_cluster"] = isT[ii]
        M["in_v1"] = np.isin(inc_units, list(tb_units))
        marker_rows.append(M)
        sec_rows.append(dict(section=s, cells=len(keys), v1_observations=int(oldm.sum()), v1_units=len(tb_units),
                             new_observations=int(newm.sum()), new_units=len(new_units), check_cells=len(focal_chk),
                             seconds=round(time.time() - ts)))
        print(f"{s}: v1 {int(oldm.sum())} obs / {len(tb_units)} units; new {int(newm.sum())} obs / {len(new_units)} units; "
              f"{time.time() - ts:.0f} s", flush=True)
    pd.DataFrame(rep).to_csv(os.path.join(a.out, "reproduce_check.tsv"), sep="\t", index=False)
    pd.DataFrame(trace).to_csv(os.path.join(a.out, "trace_check.tsv"), sep="\t", index=False)
    pd.DataFrame(bg).to_csv(os.path.join(a.out, "section_background.tsv"), sep="\t", index=False, float_format="%.6g")
    pd.DataFrame(excl).to_csv(os.path.join(a.out, "excluded_detections.tsv"), sep="\t", index=False)
    pd.DataFrame(sec_rows).to_csv(os.path.join(a.out, "sections.tsv"), sep="\t", index=False)
    pd.concat(marker_rows, ignore_index=True).to_parquet(os.path.join(a.out, "unit_t_markers.parquet"), index=False)
    # E2 columns
    D = pd.read_parquet(os.path.join(a.e2, "cell_covariates.parquet"), columns=["unit_key"] + E2_ADD).set_index("unit_key")
    annot = pd.read_parquet(e2cfg["annot"], columns=["unit_key", "confidence", "corr_agree", "corr_margin", "nb_excluded_frac"]).set_index("unit_key")
    En = e2_columns(pd.concat(new_obs, ignore_index=True), D, annot, shell_obs_new, clonotype_cells=False)
    Eo = e2_columns(pd.concat(v1_obs, ignore_index=True), D, annot, shell_obs_v1, clonotype_cells=True)
    V1E = pd.read_parquet(os.path.join(a.e2, "tcr_environment.parquet"))
    En = En[[c for c in V1E.columns if c in En.columns] + [c for c in En.columns if c not in V1E.columns]]
    En["v2_inclusion"] = "own-patient McCord-valid probe; cell outside our T cluster"
    En.to_parquet(os.path.join(a.out, "tcr_environment.parquet"), index=False)
    # reproduction of the v1 environment
    key = ["unit_key", "probe"]
    if V1E.duplicated(key).any() or Eo.duplicated(key).any():
        raise SystemExit("unit_key + probe not unique in the v1 environment")
    R1 = V1E.set_index(key).sort_index(); R2 = Eo.set_index(key).reindex(R1.index)
    er = [dict(column="__rows__", n=len(R1), mismatch=int(R2.isna().all(axis=1).sum()), note=f"rebuilt {len(Eo)} rows")]
    for c in R1.columns:
        if c not in R2.columns:
            er.append(dict(column=c, n=len(R1), mismatch=-1, note="not rebuilt")); continue
        x, y = R1[c], R2[c]
        if pd.api.types.is_numeric_dtype(x) and not pd.api.types.is_bool_dtype(x):
            xv, yv = x.to_numpy(float), pd.to_numeric(y, errors="coerce").to_numpy(float)
            bad = ~((np.isnan(xv) & np.isnan(yv)) | np.isclose(xv, yv, rtol=1e-6, atol=1e-9))
        else:
            bad = (x.astype(str).str.replace("<NA>", "nan").str.replace("None", "nan").to_numpy()
                   != y.astype(str).str.replace("<NA>", "nan").str.replace("None", "nan").to_numpy())
        er.append(dict(column=c, n=len(R1), mismatch=int(bad.sum()), note=""))
    pd.DataFrame(er).to_csv(os.path.join(a.out, "env_reproduce_check.tsv"), sep="\t", index=False)
    nbad = sum(r["mismatch"] != 0 for r in er)
    rp = pd.DataFrame(rep)
    shell_bad = rp[(rp["mismatch"] != 0) & ~rp["item"].str.startswith("lognorm") & ~rp["item"].str.startswith("edge_qc")]
    json.dump(dict(script="scripts/xenium_v2_extend.py", git_commit=commit, standard=a.standard, e2=a.e2, b2=b2run, b2_niches=nich,
                   names=names_file, sections=secs, new_observations=int(len(En)), new_units=int(En["unit_key"].nunique()),
                   env_columns_mismatching=int(nbad), shell_check_items_mismatching=int(len(shell_bad)),
                   lognorm_max_abs_diff=float(rp.loc[rp["item"].str.startswith("lognorm"), "mismatch"].max()),
                   check_cells=a.check_cells, seed=a.seed, created=time.strftime("%Y-%m-%dT%H:%M:%S"),
                   versions=dict(anndata=ad.__version__, pandas=pd.__version__, numpy=np.__version__)),
              open(os.path.join(a.out, "config.json"), "w"), indent=1)
    print(f"new observations {len(En)} in {En['unit_key'].nunique()} units; env columns mismatching v1: {nbad}; "
          f"shell check items mismatching: {len(shell_bad)}; done in {time.time() - t0:.0f} s -> {a.out}", flush=True)


if __name__ == "__main__":
    main()
