#!/usr/bin/env python3
"""Atlas v2 methods audit: read-only recount of the canonical Atlas v1 inputs and outputs.

Nothing is changed or re-analysed. Every number is recomputed from the canonical files named in
metadata/run_registry.tsv and the atlas release folder; the output tables carry the paths they come from.

Outputs (<out>/):
  obs_lineage.tsv        per atlas group and section: source / standard / B2 / atlas observation counts and every tier
  xenium_lineage.tsv     GSE300147: probe detections by owner x validity x T cluster, and what reaches the atlas
  clonotype_identity.tsv per group: clonotype definition, aa vs nt multiplicity, per-unit multiplicity
  unit_multiplicity.tsv  per group: distribution of observations per spatial unit
  atlas_integrity.tsv    checks of the release folder (traceability, shared environments, missingness, registry)
  shell_profile.tsv      per group x scheme x shell index: units, empty shells, coverage, area, UMI, density
  lognorm_check.tsv      per group: stored lognorm vs log1p(1e4 * raw / denominator) for two denominators
  gene_coverage.tsv      per group: features, gene features, unique symbols, duplicates, marker presence
  gene_overlap.tsv       pairwise shared gene symbols between groups
  spot_tcr_specificity.tsv  GSE238071 and GSE179572: in-tissue vs off-tissue TRB, T-marker support, depth deciles
  bead_trb_evidence.tsv  SCP1348: beads with any TRB UMI vs author-called beads vs T evidence
  b2_reference.tsv       per group: B2 reference population, tested tier, analysed patients
  b1_composition.tsv     per group: composition source, missing composition, row sums, K, one-patient niches
"""
import argparse
import glob
import io
import json
import os
import tarfile

import h5py
import numpy as np
import pandas as pd

MARKERS = ["CD3D", "CD3E", "CD3G", "CD2", "CD247", "TRAC", "TRBC1", "TRBC2", "CD8A", "CD4", "FOXP3", "PTPRC", "MS4A1",
           "CD79A", "JCHAIN", "MZB1", "CD68", "CD163", "LYZ", "CD14", "PECAM1", "VWF", "COL1A1", "COL1A2", "DCN", "ACTA2",
           "EPCAM", "KRT8", "KRT18", "KRT5", "MKI67", "GFAP", "MBP", "PDGFRB", "CXCL13", "GZMB", "PDCD1", "HAVCR2"]


def txt(s):
    return s.astype(object).where(s.notna(), "").astype(str)


def h5_index(path, group="obs"):
    with h5py.File(path, "r") as h:
        g = h[group]
        v = g[g.attrs.get("_index", "_index")][()]
    return np.array([x.decode() if isinstance(x, bytes) else str(x) for x in v])


def h5_col(path, col, group="obs"):
    with h5py.File(path, "r") as h:
        if col not in h[group]:
            return None
        g = h[group][col]
        if isinstance(g, h5py.Group):
            cats = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in g["categories"][()]])
            codes = g["codes"][()]
            return np.where(codes >= 0, cats[np.clip(codes, 0, None)], None)
        v = g[()]
        if v.dtype.kind in "SO":
            return np.array([x.decode() if isinstance(x, bytes) else x for x in v], dtype=object)
        return v


def h5_rows(path, name, rows):
    """dense rows of a CSR matrix stored as an anndata group (X or layers/<name>)."""
    with h5py.File(path, "r") as h:
        g = h[name]
        ip = g["indptr"][()]
        shape = tuple(int(x) for x in g.attrs["shape"])
        out = np.zeros((len(rows), shape[1]))
        for i, r in enumerate(rows):
            a, b = ip[r], ip[r + 1]
            out[i, g["indices"][a:b]] = g["data"][a:b]
    return out


def groups(root, reg):
    R = pd.read_csv(os.path.join(root, reg), sep="\t", comment="#", dtype=str).fillna("")
    C = R[(R["use_in_atlas"] == "yes") & R["status"].isin(["valid", "valid_with_review_flags"])]
    out = []
    for _, r in C[C["component"] == "environment_B2"].iterrows():
        b2 = r["run"]
        envp = next(p for p in (f"{b2}/b2/tcr_environment.parquet", f"{b2}/tcr_environment.parquet") if os.path.exists(os.path.join(root, p)))
        cfgp = next(p for p in (f"{b2}/b2/b2_config.json", f"{b2}/config.json") if os.path.exists(os.path.join(root, p)))
        cfg = json.load(open(os.path.join(root, cfgp)))
        std = cfg["standard"].rstrip("/")
        nic = (cfg.get("niches") or C[(C["dataset"] == r["dataset"]) & (C["component"] == "niches_B1")]["run"].iat[0]).rstrip("/")
        E = pd.read_parquet(os.path.join(root, envp))
        pats = sorted(E["patient"].astype(str).unique())
        ag = r["dataset"] if r["dataset"] != "SCP1348" else f"SCP1348:{pats[0]}"
        out.append(dict(group=ag, dataset=r["dataset"], standard=std, niches=nic, b2=b2, env=envp, b2_config=cfgp, cfg=cfg,
                        sections=sorted(E["section"].astype(str).unique()), E=E))
    return R, out


def read_std_obs(root, g):
    T = []
    for s in g["sections"]:
        p = os.path.join(root, g["standard"], s, "tcr_observations.parquet")
        T.append(pd.read_parquet(p))
    return pd.concat(T, ignore_index=True)


def b(s):
    return s.astype("boolean").fillna(False).astype(bool)


def obs_lineage(root, gs, A, out):
    rows, xen = [], []
    for g in gs:
        T = read_std_obs(root, g)
        E = g["E"]
        Ag = A[A["atlas_group"] == g["group"]]
        for s in g["sections"] + ["ALL"]:
            t = T if s == "ALL" else T[T["section"].astype(str) == s]
            e = E if s == "ALL" else E[E["section"].astype(str) == s]
            a = Ag if s == "ALL" else Ag[Ag["section"].astype(str) == s]
            r = dict(atlas_group=g["group"], section=s, standard_run=g["standard"], b2_run=g["b2"],
                     std_obs=len(t), std_units=t["unit_key"].nunique(),
                     std_TRB=int((txt(t["chain"]) == "TRB").sum()), std_TRA=int((txt(t["chain"]) == "TRA").sum()),
                     env_obs=len(e), atlas_obs=len(a), atlas_units=a["unit_key"].nunique(),
                     atlas_TRB=int((txt(a["chain"]) == "TRB").sum()))
            for c in ("tcr_bearing_cell", "probe_valid", "probe_strict", "productive", "tier_all", "tier_productive", "tier_T",
                      "tier_T_supported", "tier_sc_linked", "tier_author_tcell"):
                r[f"std_{c}"] = int(b(t[c]).sum()) if c in t else ""
            for c in ("tier_primary", "tier_T", "tier_T_supported", "tier_productive", "tier_TRB", "tier_strict_TRB", "has_expression",
                      "has_shell_physical", "has_shell_graph", "has_composition", "has_niche", "has_boundary_nni", "has_boundary_tmo",
                      "has_boundary_tni"):
                r[f"atlas_{c}"] = int(b(a[c]).sum()) if c in a else ""
            r["atlas_tier_primary_units"] = a.loc[b(a["tier_primary"]), "unit_key"].nunique()
            r["atlas_TRB_units"] = a.loc[txt(a["chain"]) == "TRB", "unit_key"].nunique()
            if "evidence_tier" in a:
                for k, v in txt(a["evidence_tier"]).value_counts().items():
                    r[f"atlas_evidence_{k or 'none'}"] = int(v)
            if "origin_evidence" in a:
                for k, v in txt(a.loc[txt(a["chain"]) == "TRB", "origin_evidence"]).value_counts().items():
                    r[f"atlas_TRB_origin_{k or 'none'}"] = int(v)
            rows.append(r)
        if g["dataset"] == "GSE300147":
            t = T.copy()
            t["owner"] = txt(t["probe_owner"]); t["valid"] = b(t["probe_valid"]); t["inT"] = b(t["in_t_cluster"])
            t["bearing"] = b(t["tcr_bearing_cell"])
            key = t["unit_key"].astype(str) + "|" + txt(t["probe"])
            ekey = set(E["unit_key"].astype(str) + "|" + txt(E["probe"]))
            t["in_atlas"] = key.isin(ekey)
            for (o, v, i, br, ch), d in t.groupby(["owner", "valid", "inT", "bearing", "chain"], dropna=False):
                xen.append(dict(probe_owner=o, probe_valid=v, in_t_cluster=i, tcr_bearing_cell=br, chain=ch, detections=len(d),
                                cells=d["unit_key"].nunique(), probes=d["probe"].nunique(), umis=float(pd.to_numeric(d["count"]).sum()),
                                in_atlas=int(d["in_atlas"].sum()), source=g["standard"] + "/<section>/tcr_observations.parquet"))
    pd.DataFrame(rows).to_csv(os.path.join(out, "obs_lineage.tsv"), sep="\t", index=False)
    pd.DataFrame(xen).to_csv(os.path.join(out, "xenium_lineage.tsv"), sep="\t", index=False)


def clonotypes(gs, A, out):
    rows, mult = [], []
    for g in gs:
        a = A[A["atlas_group"] == g["group"]].copy()
        a["chain"] = txt(a["chain"]); a["aa"] = txt(a["cdr3_aa"]); a["nt"] = txt(a["cdr3_nt"])
        cid = txt(a["clonotype_id"])
        ex = cid.iloc[0] if len(cid) else ""
        aa_key = a["patient"].astype(str) + "|" + a["chain"] + "|" + a["aa"]
        has_nt = a["nt"] != ""
        nt_per_aa = a[has_nt].groupby(aa_key[has_nt])["nt"].nunique()
        cid_per_aa = pd.Series(cid.values, index=a.index).groupby(aa_key).nunique()
        aa_across_pat = a.groupby(a["chain"] + "|" + a["aa"])["patient"].nunique()
        u = a.groupby("unit_key")
        trb = a[a["chain"] == "TRB"].groupby("unit_key")["clonotype_id"].nunique()
        rows.append(dict(atlas_group=g["group"], example_clonotype_id=ex,
                         clonotype_level="cdr3_nt" if ex and set(ex.split(":")[-1]) <= set("ACGTN") else "cdr3_aa",
                         observations=len(a), clonotype_ids=cid.nunique(), patient_chain_aa=aa_key.nunique(),
                         obs_with_nt=int(has_nt.sum()), patient_chain_nt=(a.loc[has_nt, "patient"].astype(str) + "|" + a.loc[has_nt, "chain"] + "|" + a.loc[has_nt, "nt"]).nunique(),
                         aa_with_ge2_nt=int((nt_per_aa >= 2).sum()), aa_with_ge2_clonotype_ids=int((cid_per_aa >= 2).sum()),
                         obs_in_aa_with_ge2_nt=int(aa_key[has_nt].isin(nt_per_aa[nt_per_aa >= 2].index).sum()),
                         chain_aa_in_ge2_patients=int((aa_across_pat >= 2).sum()),
                         units=a["unit_key"].nunique(), obs_per_unit_mean=round(len(a) / max(a["unit_key"].nunique(), 1), 3),
                         units_ge2_obs=int((u.size() >= 2).sum()), obs_in_units_ge2=int(u["unit_key"].transform("size").ge(2).sum()),
                         units_ge2_TRB_clonotypes=int((trb >= 2).sum()), max_obs_per_unit=int(u.size().max()),
                         units_with_TRA_and_TRB=int((a.groupby("unit_key")["chain"].agg(lambda v: {"TRA", "TRB"} <= set(v))).sum()),
                         clonotype_units_max=int(a.groupby(cid)["unit_key"].nunique().max()),
                         clonotypes_in_ge2_sections=int((a.groupby(cid)["section"].nunique() >= 2).sum())))
        sz = u.size()
        for lo, hi, lab in ((1, 1, "1"), (2, 2, "2"), (3, 5, "3-5"), (6, 10, "6-10"), (11, 50, "11-50"), (51, 10 ** 9, ">50")):
            m = (sz >= lo) & (sz <= hi)
            mult.append(dict(atlas_group=g["group"], obs_per_unit=lab, units=int(m.sum()), observations=int(sz[m].sum())))
    pd.DataFrame(rows).to_csv(os.path.join(out, "clonotype_identity.tsv"), sep="\t", index=False)
    pd.DataFrame(mult).to_csv(os.path.join(out, "unit_multiplicity.tsv"), sep="\t", index=False)


def integrity(root, R, gs, A, U, atlas, out):
    rows = []

    def add(check, group, ok, detail):
        rows.append(dict(check=check, atlas_group=group, ok=bool(ok), detail=detail, source=atlas))
    add("obs_id unique", "ALL", not A["obs_id"].duplicated().any(), f"{A['obs_id'].duplicated().sum()} duplicates of {len(A)}")
    add("units unique", "ALL", not U.duplicated(["atlas_group", "unit_key"]).any(), f"{len(U)} unit rows")
    src = pd.read_csv(os.path.join(root, atlas, "atlas_sources.tsv"), sep="\t", comment="#", dtype=str)
    canon = set(R.loc[(R["use_in_atlas"] == "yes") & R["status"].isin(["valid", "valid_with_review_flags"]), "run"])
    bad = sorted(set(src["run"].dropna()) - canon - {""})
    add("sources are canonical registry runs", "ALL", not bad, "non-canonical: " + ";".join(bad) if bad else f"{src['run'].nunique()} runs")
    for g in gs:
        a = A[A["atlas_group"] == g["group"]]; u = U[U["atlas_group"] == g["group"]]
        add("atlas rows = B2 environment rows", g["group"], len(a) == len(g["E"]), f"atlas {len(a)}, env {len(g['E'])} ({g['env']})")
        add("unit table = units of the index", g["group"], set(u["unit_key"]) == set(a["unit_key"]), f"index {a['unit_key'].nunique()}, units {len(u)}")
        for c in ("env_unit_key", "niche", "shell_physical_shell0_key", "shell_graph_shell0_key", "expression_file", "x_um", "y_um",
                  "tmo_signed_distance_um", "nni_boundary_distance_um", "comp_T", "niche_uid"):
            if c in a:
                n = a.groupby("unit_key")[c].nunique(dropna=False)
                add(f"one value per unit: {c}", g["group"], (n <= 1).all(), f"{int((n > 1).sum())} units with >1 value")
        comp = [c for c in a.columns if c.startswith("comp_")]
        hc = b(a["has_composition"])
        vals = a[comp].notna().any(axis=1) if comp else pd.Series(False, index=a.index)
        filled = [c for c in comp if a.loc[hc, c].notna().any()]
        add("has_composition <=> some comp_* value", g["group"], (hc == vals).all(), f"{int((hc != vals).sum())} disagree; comp columns with values: {','.join(filled)}")
        if comp and hc.any():
            z = (a.loc[hc, filled] == 0).sum().sum(); na = a.loc[hc, filled].isna().sum().sum()
            add("composition zeros vs missing (rows with composition)", g["group"], True, f"{int(z)} zero cells, {int(na)} NaN cells in {len(filled)} own columns")
        other = [c for c in comp if c not in filled]
        add("other groups' comp_* columns are NaN (not 0)", g["group"], (a[other].isna().all().all() if other else True), f"{len(other)} columns")
        for f, dcol in (("has_niche", "niche"), ("has_boundary_tmo", "tmo_signed_distance_um"), ("has_boundary_tni", "tni_signed_distance_um"),
                        ("has_boundary_nni", "nni_boundary_distance_um")):
            if f in a and dcol in a:
                add(f"{f} <=> {dcol} present", g["group"], (b(a[f]) == a[dcol].notna()).all(), f"{int(b(a[f]).sum())} flagged")
        # traceability back to the standard observations
        T = read_std_obs(root, g)
        kt = set(T["unit_key"].astype(str) + "|" + txt(T["chain"]) + "|" + txt(T["cdr3_aa"]))
        ka = a["unit_key"].astype(str) + "|" + txt(a["chain"]) + "|" + txt(a["cdr3_aa"])
        add("every atlas row matches a standard observation (unit, chain, CDR3 aa)", g["group"], ka.isin(kt).all(), f"{int((~ka.isin(kt)).sum())} unmatched")
        hx = b(a["has_expression"]); hs = b(a["has_shell_physical"])
        add("A available (expression, physical shell)", g["group"], True, f"expression {hx.mean():.4f}, physical {hs.mean():.4f}, graph {b(a['has_shell_graph']).mean():.4f}")
    pd.DataFrame(rows).to_csv(os.path.join(out, "atlas_integrity.tsv"), sep="\t", index=False)


def shells(root, gs, out, n_check=60):
    prof, ln = [], []
    for g in gs:
        acc = {}
        for s in g["sections"]:
            for sch in ("physical", "graph"):
                p = os.path.join(root, g["standard"], s, f"shells_{sch}.h5ad")
                if not os.path.exists(p):
                    continue
                O = pd.DataFrame({c: h5_col(p, c) for c in ("shell", "n_cells", "n_cells_with_counts", "gene_counts", "coverage", "area_um2",
                                                              "r_outer_um", "dist_median_um", "dist_max_um", "focal_key")})
                O["section"] = s
                acc.setdefault(sch, []).append(O)
                if sch == "physical" and s == g["sections"][0]:
                    # normalisation check on the first rows
                    rows = list(range(min(n_check, len(O))))
                    raw = h5_rows(p, "X", rows); lg = h5_rows(p, "layers/lognorm", rows)
                    fc = h5_col(p, "feature_class", "var"); tg = h5_col(p, "tcr_gene", "var")
                    gene = np.array([c == "gene" for c in fc]) if fc is not None else np.ones(raw.shape[1], bool)
                    nontr = gene & (~np.asarray(tg, bool) if tg is not None else True)
                    res = {}
                    for nm, cols in (("feature_class_gene", gene), ("gene_excluding_tcr_gene", nontr), ("all_features", np.ones(raw.shape[1], bool))):
                        den = raw[:, cols].sum(axis=1)
                        exp = np.log1p(np.divide(1e4 * raw, den[:, None], out=np.zeros_like(raw), where=den[:, None] > 0))
                        res[nm] = float(np.abs(exp - lg).max())
                    gc = O["gene_counts"].to_numpy()[rows]
                    ln.append(dict(atlas_group=g["group"], section=s, file=p.replace(root + "/", ""), rows_checked=len(rows),
                                   features=raw.shape[1], gene_features=int(gene.sum()), tcr_gene_features=int((gene & ~nontr).sum()),
                                   maxdiff_den_feature_class_gene=res["feature_class_gene"], maxdiff_den_gene_excl_tcr=res["gene_excluding_tcr_gene"],
                                   maxdiff_den_all_features=res["all_features"],
                                   gene_counts_equals_gene_sum=bool(np.allclose(gc, raw[:, gene].sum(axis=1))),
                                   log_base="natural (np.log1p)"))
        for sch, L in acc.items():
            O = pd.concat(L, ignore_index=True)
            nf = O["focal_key"].nunique()
            for k, d in O.groupby("shell"):
                area = pd.to_numeric(d["area_um2"], errors="coerce")
                nc = d["n_cells"].astype(float); gcnt = d["gene_counts"].astype(float)
                prof.append(dict(atlas_group=g["group"], scheme=sch, shell=int(k), rows=len(d), focal_units=nf,
                                 r_outer_um=float(pd.to_numeric(d["r_outer_um"], errors="coerce").median()),
                                 dist_median_um=float(pd.to_numeric(d["dist_median_um"], errors="coerce").median()),
                                 units_median=float(nc.median()), units_p10=float(nc.quantile(.1)), units_p90=float(nc.quantile(.9)),
                                 frac_empty=float((nc == 0).mean()), frac_zero_umi=float((gcnt == 0).mean()),
                                 umi_median=float(gcnt.median()), umi_per_unit_median=float((gcnt / nc.where(nc > 0)).median()),
                                 coverage_median=float(pd.to_numeric(d["coverage"], errors="coerce").median()),
                                 frac_coverage_lt_0_5=float((pd.to_numeric(d["coverage"], errors="coerce") < 0.5).mean()) if d["coverage"].notna().any() else np.nan,
                                 theoretical_area_um2=float(area.median()) if area.notna().any() else np.nan,
                                 units_per_1000um2_median=float((1000 * nc / area).median()) if area.notna().any() else np.nan,
                                 source=g["standard"] + f"/<section>/shells_{sch}.h5ad"))
    pd.DataFrame(prof).to_csv(os.path.join(out, "shell_profile.tsv"), sep="\t", index=False)
    pd.DataFrame(ln).to_csv(os.path.join(out, "lognorm_check.tsv"), sep="\t", index=False)


def genes(root, gs, out):
    rows, sym = [], {}
    for g in gs:
        p = os.path.join(root, g["standard"], g["sections"][0], "expression.h5ad")
        fn = h5_col(p, "feature_name", "var"); fn = fn if fn is not None else h5_index(p, "var")
        fc = h5_col(p, "feature_class", "var"); fid = h5_col(p, "feature_id", "var")
        gene = np.array([c == "gene" for c in fc]) if fc is not None else np.ones(len(fn), bool)
        names = pd.Series([str(x) for x in fn])[gene]
        tg = h5_col(p, "tcr_gene", "var")
        sec_genes = [set(pd.Series(h5_col(os.path.join(root, g["standard"], s, "expression.h5ad"), "feature_name", "var") if h5_col(os.path.join(root, g["standard"], s, "expression.h5ad"), "feature_name", "var") is not None else h5_index(os.path.join(root, g["standard"], s, "expression.h5ad"), "var")).astype(str)) for s in g["sections"]]
        common = set.intersection(*sec_genes)
        sym[g["group"]] = set(names)
        r = dict(atlas_group=g["group"], file=p.replace(root + "/", ""), features=len(fn), gene_features=int(gene.sum()),
                 unique_gene_symbols=names.nunique(), duplicated_symbols=int(names.duplicated(keep=False).sum()),
                 ensembl_ids=int(sum(str(x).startswith("ENSG") for x in fid)) if fid is not None else 0,
                 tcr_gene_features=int(np.asarray(tg, bool).sum()) if tg is not None else "",
                 features_in_every_section=len(common), sections=len(g["sections"]))
        missing = [m for m in MARKERS if m not in sym[g["group"]]]
        r["markers_checked"] = len(MARKERS); r["markers_missing"] = ",".join(missing)
        rows.append(r)
    allg = set.intersection(*sym.values())
    for r in rows:
        r["symbols_shared_by_all_groups"] = len(allg)
    pd.DataFrame(rows).to_csv(os.path.join(out, "gene_coverage.tsv"), sep="\t", index=False)
    ov = []
    ks = list(sym)
    for i in ks:
        for j in ks:
            ov.append(dict(group_a=i, group_b=j, shared_symbols=len(sym[i] & sym[j])))
    pd.DataFrame(ov).to_csv(os.path.join(out, "gene_overlap.tsv"), sep="\t", index=False)
    with open(os.path.join(out, "genes_shared_by_all_groups.txt"), "w") as fh:
        fh.write("\n".join(sorted(allg)) + "\n")


def spot_specificity(root, gs, out):
    rows = []
    for g in gs:
        if g["dataset"] not in ("GSE238071", "GSE179572"):
            continue
        T = read_std_obs(root, g)
        for s in g["sections"]:
            ep = os.path.join(root, g["standard"], s, "expression.h5ad")
            keys = h5_index(ep)
            ob = pd.DataFrame({c: h5_col(ep, c) for c in ("total_counts", "unit_T_transcripts", "unit_TR_transcripts", "unit_TR_constant", "ref_T", "author_tcr_umi")
                               if h5_col(ep, c) is not None}, index=keys)
            t = T[T["section"].astype(str) == s]
            trb = t[txt(t["chain"]) == "TRB"]
            umi = pd.to_numeric(trb["count"], errors="coerce").groupby(trb["unit_key"].astype(str)).sum().reindex(keys).fillna(0)
            call = umi > 0
            refT = ob["ref_T"].astype(bool)
            dec = pd.qcut(ob["total_counts"].rank(method="first"), 10, labels=False)
            r = dict(atlas_group=g["group"], section=s, in_tissue_spots=len(keys), spots_with_TRB_call=int(call.sum()),
                     frac_spots_with_TRB_call=round(call.mean(), 4), ref_T_spots=int(refT.sum()), frac_ref_T=round(refT.mean(), 4),
                     frac_call_spots_ref_T=round(refT[call].mean(), 4) if call.any() else np.nan,
                     frac_ref_T_spots_with_call=round(call[refT].mean(), 4) if refT.any() else np.nan,
                     frac_spots_TR_constant_ge1=round((ob["unit_TR_constant"] > 0).mean(), 4) if "unit_TR_constant" in ob else np.nan,
                     frac_call_spots_TR_constant_ge1=round((ob.loc[call, "unit_TR_constant"] > 0).mean(), 4) if "unit_TR_constant" in ob and call.any() else np.nan,
                     TRB_obs=len(trb), TRB_umis_in_tissue=float(umi.sum()),
                     spearman_trb_umi_vs_total_counts=round(pd.Series(umi.values).corr(pd.Series(ob["total_counts"].values), method="spearman"), 3),
                     spearman_trb_umi_vs_T_markers=round(pd.Series(umi.values).corr(pd.Series(ob["unit_T_transcripts"].values), method="spearman"), 3),
                     call_rate_depth_decile_1=round(call[dec == 0].mean(), 3), call_rate_depth_decile_10=round(call[dec == 9].mean(), 3),
                     refT_rate_depth_decile_1=round(refT[dec == 0].mean(), 3), refT_rate_depth_decile_10=round(refT[dec == 9].mean(), 3))
            if "author_tcr_umi" in ob:
                au = pd.to_numeric(ob["author_tcr_umi"], errors="coerce")
                r["author_TCR_UMI_gt0_spots"] = int((au > 0).sum()); r["frac_author_TCR_UMI_gt0"] = round((au > 0).mean(), 4)
            # off-tissue background
            if g["dataset"] == "GSE238071":
                rp = os.path.join(root, g["standard"], s, "tcr_source_raw.parquet")
                Rw = pd.read_parquet(rp, columns=["barcode", "in_tissue_spot", "Locus", "expression"]) if os.path.exists(rp) else pd.DataFrame()
                if not len(Rw):
                    r["raw_source"] = "no raw table (GEO file empty)"
                if len(Rw):
                    tr = Rw[Rw["Locus"] == "TRB"]
                    it = tr["in_tissue_spot"].astype(bool)
                    r.update(raw_rows=len(Rw), raw_TRB_rows=len(tr), raw_TRB_umis_in_tissue=float(tr.loc[it, "expression"].sum()),
                             raw_TRB_umis_off_tissue=float(tr.loc[~it, "expression"].sum()),
                             raw_TRB_barcodes_in_tissue=tr.loc[it, "barcode"].nunique(), raw_TRB_barcodes_off_tissue=tr.loc[~it, "barcode"].nunique(),
                             raw_TRB_rows_expr_ge2_in_tissue=int(((tr["expression"] >= 2) & it).sum()),
                             raw_TRB_rows_expr_ge2_off_tissue=int(((tr["expression"] >= 2) & ~it).sum()),
                             raw_loci=";".join(f"{k}:{v}" for k, v in Rw["Locus"].value_counts().items()),
                             raw_source=rp.replace(root + "/", ""))
            else:
                man = json.load(open(os.path.join(root, g["standard"], s, "manifest.json")))
                lp = man.get("source_tcr_long")
                L = pd.read_csv(lp if os.path.isabs(lp) else os.path.join(root, lp), sep="\t", dtype={"barcode": str})
                L = L[L["chain"] == "TRB"]
                bc = set(h5_col(ep, "unit_id"))
                it = L["barcode"].isin(bc)
                r.update(raw_TRB_rows=len(L), raw_TRB_umis_in_tissue=float(L.loc[it, "umi_count"].sum()), raw_TRB_umis_off_tissue=float(L.loc[~it, "umi_count"].sum()),
                         raw_TRB_barcodes_in_tissue=L.loc[it, "barcode"].nunique(), raw_TRB_barcodes_off_tissue=L.loc[~it, "barcode"].nunique(),
                         raw_source=lp)
            r["visium_v1_barcodes"] = 4992
            off = 4992 - len(keys)
            r["off_tissue_barcodes"] = off
            if "raw_TRB_umis_off_tissue" in r and off > 0:
                r["umi_per_off_tissue_barcode"] = round(r["raw_TRB_umis_off_tissue"] / off, 4)
                r["umi_per_in_tissue_spot"] = round(r["raw_TRB_umis_in_tissue"] / len(keys), 4)
                r["frac_off_tissue_barcodes_with_TRB"] = round(r["raw_TRB_barcodes_off_tissue"] / off, 4)
                r["frac_in_tissue_spots_with_raw_TRB"] = round(r["raw_TRB_barcodes_in_tissue"] / len(keys), 4)
            rows.append(r)
    pd.DataFrame(rows).to_csv(os.path.join(out, "spot_tcr_specificity.tsv"), sep="\t", index=False)


def bead_evidence(root, gs, out):
    rows = []
    for g in gs:
        if g["dataset"] != "SCP1348":
            continue
        for s in g["sections"]:
            p = os.path.join(root, g["standard"], s, "bead_trb_evidence.parquet")
            if not os.path.exists(p):
                continue
            Bt = pd.read_parquet(p)
            ep = os.path.join(root, g["standard"], s, "expression.h5ad")
            n = len(h5_index(ep))
            hu = Bt["has_trb_umi"].astype("boolean"); ac = Bt["author_called"].astype(bool); te = Bt["t_cell_evidence"].astype(bool)
            rT = Bt["ref_T"].astype(bool)
            rows.append(dict(atlas_group=g["group"], section=s, beads=n, beads_in_evidence_table=len(Bt),
                             beads_with_any_TRB_umi=int(hu.fillna(False).sum()) if hu.notna().any() else "not_deposited",
                             author_called=int(ac.sum()), author_called_on_ref_T=int((ac & rT).sum()),
                             author_called_with_T_evidence=int((ac & te).sum()), ref_T_beads=int(rT.sum()),
                             frac_called_beads_ref_T=round((ac & rT).sum() / max(ac.sum(), 1), 4),
                             trb_umi_layer=";".join(sorted(set(txt(Bt["trb_umi_layer"])))), source=p.replace(root + "/", "")))
    pd.DataFrame(rows).to_csv(os.path.join(out, "bead_trb_evidence.tsv"), sep="\t", index=False)


def b2_ref(root, gs, out):
    rows = []
    for g in gs:
        cfg = g["cfg"]
        d = os.path.join(root, g["b2"])
        sp = next((p for p in (f"{d}/b2/b2_patient_support.tsv", f"{d}/units_patient_support.tsv") if os.path.exists(p)), None)
        S = pd.read_csv(sp, sep="\t") if sp else pd.DataFrame()
        up = next((p for p in (f"{d}/b2/b2_units.tsv", f"{d}/units_tests.tsv") if os.path.exists(p)), None)
        Ut = pd.read_csv(up, sep="\t") if up else pd.DataFrame()
        r = dict(atlas_group=g["group"], b2_run=g["b2"], ref_col=cfg.get("ref_col", ""), ref_label=cfg.get("ref_label", ""),
                 min_tcr_cells=cfg.get("min_tcr_cells", ""), perms=cfg.get("perms", ""), boot=cfg.get("boot", ""),
                 support_file=(sp or "").replace(root + "/", ""), tests_file=(up or "").replace(root + "/", ""), test_rows=len(Ut))
        if len(S):
            r["support_columns"] = ",".join(S.columns)
            if "status" in S:
                r["support_status"] = ";".join(f"{k}:{v}" for k, v in S["status"].astype(str).value_counts().items())
        if len(Ut):
            for c in ("passes_all_nulls_p05", "passes_all_nulls_q"):
                if c in Ut:
                    r[c] = int(Ut[c].astype("boolean").fillna(False).sum())
            if "tier" in Ut:
                r["tiers_tested"] = ",".join(sorted(Ut["tier"].astype(str).unique()))
            if "unit" in Ut:
                r["weightings"] = ",".join(sorted(Ut["unit"].astype(str).unique()))
            if "feature" in Ut:
                r["features"] = Ut["feature"].nunique()
        rows.append(r)
    pd.DataFrame(rows).to_csv(os.path.join(out, "b2_reference.tsv"), sep="\t", index=False)


def b1(root, gs, out):
    rows = []
    for g in gs:
        nd = os.path.join(root, g["niches"])
        cfg = json.load(open(os.path.join(nd, "config.json")))
        NF = pd.read_parquet(os.path.join(nd, "cell_features.parquet"))
        NF = NF[NF["section"].astype(str).isin(g["sections"])]
        fr = [c for c in NF.columns if c.startswith("frac_")]
        rs = NF[fr].sum(axis=1)
        nbp = pd.read_csv(os.path.join(nd, "niche_by_patient.tsv"), sep="\t") if os.path.exists(os.path.join(nd, "niche_by_patient.tsv")) else None
        one = ""
        if nbp is not None and nbp.shape[1] > 2:
            M = nbp.set_index("niche").astype(float)
            share = M.div(M.sum(axis=1), axis=0).max(axis=1)
            one = int((share >= 0.9).sum())
        n_units = sum(len(h5_index(os.path.join(root, g["standard"], s, "expression.h5ad"))) for s in g["sections"])
        ks = pd.read_csv(os.path.join(nd, "k_scan.tsv"), sep="\t") if os.path.exists(os.path.join(nd, "k_scan.tsv")) else None
        Krow = ks[ks["K"] == cfg.get("K")] if ks is not None and "K" in ks else None
        rows.append(dict(atlas_group=g["group"], niches_run=g["niches"], K=cfg.get("K"), radius_um=cfg.get("radius"), neighbors=cfg.get("neighbors"),
                         composition=cfg.get("composition"), soft_prefix=cfg.get("soft_prefix"), fit=cfg.get("fit"), per_patient=cfg.get("per_patient"),
                         exclude_center=cfg.get("exclude_center"), scale=cfg.get("scale"), classes=",".join(c[5:] for c in fr),
                         spatial_units=n_units, units_with_features=len(NF), units_with_niche=int(NF["niche"].notna().sum()),
                         units_without_features=n_units - len(NF), frac_row_sum_median=float(rs.median()), frac_row_sum_min=float(rs.min()),
                         niches_ge90pct_one_patient=one,
                         lopo_ari_mean=float(Krow["lopo_ari_mean"].iat[0]) if Krow is not None and len(Krow) and "lopo_ari_mean" in Krow else np.nan,
                         lopo_ari_min=float(Krow["lopo_ari_min"].iat[0]) if Krow is not None and len(Krow) and "lopo_ari_min" in Krow else np.nan,
                         seed_ari=float(Krow["ari_between_seeds"].iat[0]) if Krow is not None and len(Krow) and "ari_between_seeds" in Krow else np.nan,
                         assignment_margin_median=float(NF["assignment_margin"].median()),
                         frac_margin_lt_0_1=float((NF["assignment_margin"] < 0.1).mean())))
    pd.DataFrame(rows).to_csv(os.path.join(out, "b1_composition.tsv"), sep="\t", index=False)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", default=".")
    ap.add_argument("--registry", default="metadata/run_registry.tsv")
    ap.add_argument("--atlas", default="outputs/atlas/20261208_161453_1204264")
    ap.add_argument("--out", required=True)
    ap.add_argument("--parts", default="lineage,clonotypes,integrity,shells,genes,spots,beads,b2,b1")
    a = ap.parse_args()
    root = os.path.abspath(a.root)
    os.makedirs(a.out, exist_ok=True)
    R, gs = groups(root, a.registry)
    A = pd.read_parquet(os.path.join(root, a.atlas, "atlas_index.parquet"))
    U = pd.read_parquet(os.path.join(root, a.atlas, "atlas_units.parquet"))
    parts = a.parts.split(",")
    print("groups:", [(g["group"], len(g["E"])) for g in gs], "atlas rows", len(A), flush=True)
    if "lineage" in parts: obs_lineage(root, gs, A, a.out); print("lineage done", flush=True)
    if "clonotypes" in parts: clonotypes(gs, A, a.out); print("clonotypes done", flush=True)
    if "integrity" in parts: integrity(root, R, gs, A, U, a.atlas, a.out); print("integrity done", flush=True)
    if "genes" in parts: genes(root, gs, a.out); print("genes done", flush=True)
    if "spots" in parts: spot_specificity(root, gs, a.out); print("spots done", flush=True)
    if "beads" in parts: bead_evidence(root, gs, a.out); print("beads done", flush=True)
    if "b2" in parts: b2_ref(root, gs, a.out); print("b2 done", flush=True)
    if "b1" in parts: b1(root, gs, a.out); print("b1 done", flush=True)
    if "shells" in parts: shells(root, gs, a.out); print("shells done", flush=True)
    json.dump(dict(atlas=a.atlas, registry=a.registry, groups=[{k: v for k, v in g.items() if k not in ("E", "cfg")} for g in gs]),
              open(os.path.join(a.out, "audit_config.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
