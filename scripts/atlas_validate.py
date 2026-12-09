#!/usr/bin/env python3
"""Integration checks for a Spatial TCR Environment Atlas run (scripts/atlas_build.py), on the real source files.

Checks (scope: all = every atlas row; sample = stratified sample per atlas group, seed fixed):
 V01 all     every row maps to a canonical registry run; each group's standard / niches / B2 triple is the one its B2 config names
 V02 sample  the observation resolves to its source unit: unit_key in the section's expression.h5ad; section, unit_id, x_um,
             y_um equal the expression obs
 V03 sample  Shell 0 raw counts (physical and graph files) equal the unit's expression.h5ad row on every feature; Shell 0 lognorm
             equals log1p(raw / gene total x 1e4) recomputed from that row
 V04 sample  outer shells: physical rings 1 and 2 re-summed from expression.h5ad + coordinates (ring k = units with
             ceil(d / width) = k) equal the stored rows (units and every count); ring radii = ((k-1) w, k w]; graph rows carry
             the unit's focal key, scheme graph and consecutive hop indices
 V05 all     B1 / B2 provenance: niche = the niches run's niches.tsv.gz; the B2 table's own niche agrees; comp_* = the niches run's
             cell_features; B2 config niches_sha256 = sha256 of that niches.tsv.gz; every TCR, tier and boundary value equals
             the source tcr_environment row
 V06 all     observations of one unit share one environment (every unit-level column identical)
 V07 all     missing values are not turned into 0: per copied column, missing count in the atlas = missing count in the source;
             retrieval on missing-data cases returns None / empty with a reason
 V08 all     clonotypes are patient-scoped: id prefix = dataset:patient, one patient / group per id; cross-patient CDR3 sharing is
             counted and left unmerged
 V09 all     invalid / superseded runs excluded: no registry invalid / superseded path is used; used folders carry no
             INVALID / SUPERSEDED / LABEL_ERROR marker; row counts per group = source rows; sections = the B2 run's sections
 V10 all     review flags and uncertainty kept: review_flag set exactly on open-flag sections; tier / evidence columns equal the
             source; registry status kept
 V11 sample  retrieval API: shells(which=shell0) = unit_expression row; which=outer has no shell 0; raw is integer, lognorm
             labelled; non-Xenium profiles carry the "not single-cell" note
Outputs (--out): validation_checks.tsv, failures.tsv (one row per failing item), sample.tsv, validation_report.md.
Exit 1 if any check fails.
"""
import argparse
import hashlib
import json
import os
import sys

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from spatial_tcr_atlas import Atlas, _H5  # noqa: E402

def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def same(a, b, tol=1e-6):
    """elementwise equality with NaN == NaN; numbers within tol; everything else as lower-case strings (vectorised)."""
    a = pd.Series(a).reset_index(drop=True); b = pd.Series(b).reset_index(drop=True)
    na, nb = a.isna().to_numpy(), b.isna().to_numpy()
    out = na & nb
    both = ~na & ~nb
    isb = lambda x: x.dtype == bool or str(x.dtype) == "boolean"
    if not (isb(a) or isb(b)):
        an = pd.to_numeric(a, errors="coerce").to_numpy(float); bn = pd.to_numeric(b, errors="coerce").to_numpy(float)
        num = both & ~np.isnan(an) & ~np.isnan(bn)
        out[num] = np.abs(an[num] - bn[num]) <= tol
    else:
        num = np.zeros(len(a), bool)
    rest = both & ~num
    if rest.any():
        out[rest] = (a[rest].astype(str).str.lower().to_numpy() == b[rest].astype(str).str.lower().to_numpy())
    return out


class Report:
    def __init__(self):
        self.rows, self.fail = [], []

    def add(self, cid, name, group, scope, n, bad, detail="", examples=()):
        self.rows.append(dict(check_id=cid, check=name, atlas_group=group, scope=scope, n_tested=int(n), n_failed=int(len(bad) if
                         not isinstance(bad, (int, np.integer)) else bad), status="PASS" if (bad if isinstance(bad, (int, np.integer)) else len(bad)) == 0 else "FAIL",
                              detail=detail))
        for e in (list(bad)[:50] if not isinstance(bad, (int, np.integer)) else list(examples)[:50]):
            self.fail.append(dict(check_id=cid, atlas_group=group, item=str(e)))


def pick(I, rng, n=6):
    """stratified sample per atlas group: primary tier, non-primary (low confidence), multi-observation units,
    missing-data cases, nonproductive."""
    out = []
    for g, D in I.groupby("vgroup" if "vgroup" in I else "atlas_group"):
        strata = {"tier_primary": D[D["tier_primary"].fillna(False)],
                  "not_primary": D[~D["tier_primary"].fillna(False)],
                  "multi_obs_unit": D[D["n_obs_in_unit"] > 1],
                  "missing_niche": D[~D["has_niche"].astype(bool)],
                  "missing_tni": D[~D["has_boundary_tni"].astype(bool)],
                  "nonproductive": D[D["productive"].astype("boolean").eq(False).fillna(False)] if "productive" in D else D.iloc[:0],
                  "review_flag": D[D["review_flag"].notna()]}
        for s, S in strata.items():
            if len(S):
                k = min(n if s in ("tier_primary", "not_primary") else 3, len(S))
                out.append(S.iloc[rng.choice(len(S), size=k, replace=False)].assign(stratum=s))
    return pd.concat(out).drop_duplicates("obs_id")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--atlas", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--root", default="."); ap.add_argument("--seed", type=int, default=7)
    ap.add_argument("--no-matrix", action="store_true", help="dry test without the h5ad files: V02-V04 and V11 not run (never for a release)")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    root = os.path.abspath(a.root)
    A = Atlas(a.atlas, root=root); I = A.index.reset_index(drop=True)
    I["vgroup"] = I["atlas_group"]
    rep = Report(); rng = np.random.default_rng(a.seed)
    S = checks(A, I, root, rep, rng, a.no_matrix, a.out)
    write(A, root, a, rep, S)


def checks(A, I, root, rep, rng, no_matrix, out, extra_runs=()):
    """V01-V11 per validation group I["vgroup"] (= atlas_group in v1; v2 splits a group by source partition).
    extra_runs: runs accepted although not yet canonical registry rows (the v2 extension, before its registry row is added);
    their B2 config names the standard run the expression rows come from (expression_source_run)."""
    reg = pd.read_csv(os.path.join(root, "metadata/run_registry.tsv"), sep="\t", comment="#", dtype=str).fillna("")
    canon = reg[(reg["use_in_atlas"] == "yes") & reg["status"].isin(["valid", "valid_with_review_flags"])]
    extra_runs = set(extra_runs)
    # ---------- V01
    for grp, D in I.groupby("vgroup"):
        bad = []
        for k, comp in (("standard_run", "standard_A"), ("niches_run", "niches_B1"), ("b2_run", "environment_B2")):
            runs = set(D[k].astype(str))
            ok = set(canon.loc[canon["component"] == comp, "run"]) | extra_runs
            bad += [f"{k}={r}" for r in runs - ok]
            if len(runs) != 1:
                bad.append(f"{k} has {len(runs)} values")
        b2 = D["b2_run"].iat[0]
        cfgp = next(p for p in (os.path.join(root, b2, "b2/b2_config.json"), os.path.join(root, b2, "config.json")) if os.path.exists(p))
        cfg = json.load(open(cfgp))
        exp_std = D["expression_source_run"].iat[0] if D["standard_run"].iat[0] in extra_runs else D["standard_run"].iat[0]
        if cfg.get("standard", "").rstrip("/") != exp_std:
            bad.append(f"B2 config standard {cfg.get('standard')} != {exp_std}")
        if cfg.get("niches") and b2 not in extra_runs and cfg["niches"].rstrip("/") != D["niches_run"].iat[0]:
            bad.append(f"B2 config niches {cfg['niches']} != {D['niches_run'].iat[0]}")
        rep.add("V01", "rows map to canonical runs", grp, "all", len(D), bad,
                f"standard {D['standard_run'].iat[0]}; niches {D['niches_run'].iat[0]}; B2 {b2}" + ("" if cfg.get("niches") else
                                                                                                    "; B2 config names no niches run (taken from registry)"))
    # ---------- sample
    S = pick(I, rng)
    S[["obs_id", "atlas_group", "vgroup", "stratum", "tier_primary", "has_niche", "has_boundary_tni", "n_obs_in_unit"]].to_csv(
        os.path.join(out, "sample.tsv"), sep="\t", index=False)
    # ---------- V02, V03, V04, V11 on the sample
    cache = {}

    def H(rel):
        if rel not in cache:
            cache[rel] = _H5(os.path.join(root, rel))
        return cache[rel]
    v2 = {}; v3 = {}; v4 = {}; v11 = {}; n2 = {}; n3 = {}; n4 = {}; n11 = {}
    xy_cache = {}
    for _, o in S.iterrows():
        g = o["vgroup"]
        for d_ in (v2, v3, v4, v11):
            d_.setdefault(g, [])
        for d_ in (n2, n3, n4, n11):
            d_[g] = d_.get(g, 0)
        if no_matrix or not bool(o["has_expression"]):
            continue
        E = H(o["expression_file"]); r = E.obs_index.get_indexer([o["unit_key"]])[0]
        n2[g] += 1
        if r < 0:
            v2[g].append(f"{o['obs_id']}: unit not in expression"); continue
        ob = E.obs_cols(np.array([r]), ["section", "unit_id", "x_um", "y_um"]).iloc[0]
        for c in ("section", "unit_id", "x_um", "y_um"):
            if c in ob.index and not same([ob[c]], [o[c]])[0]:
                v2[g].append(f"{o['obs_id']}: {c} expr {ob[c]} vs atlas {o[c]}")
        ex = E.rows(np.array([r])).toarray().ravel()
        gene = E.feature_class == "gene"
        for sch in ("physical", "graph"):
            if not bool(o[f"has_shell_{sch}"]):
                continue
            Sh = H(o[f"shell_{sch}_file"]); n3[g] += 1
            k0 = Sh.obs_index.get_indexer([o[f"shell_{sch}_shell0_key"]])[0]
            raw0 = Sh.rows(np.array([k0])).toarray().ravel(); ln0 = Sh.rows(np.array([k0]), "lognorm").toarray().ravel()
            pos = pd.Index(E.var_index).get_indexer(Sh.var_index)
            if (pos < 0).any():
                v3[g].append(f"{o['obs_id']} {sch}: {int((pos < 0).sum())} shell features not in expression"); continue
            if not np.array_equal(raw0, ex[pos]):
                v3[g].append(f"{o['obs_id']} {sch}: shell 0 raw differs on {int((raw0 != ex[pos]).sum())} features")
            gt = ex[pos][Sh.feature_class == "gene"].sum()
            exp_ln = np.log1p(ex[pos] * (1e4 / gt)) if gt > 0 else np.zeros_like(raw0, float)
            if not np.allclose(ln0, exp_ln, rtol=1e-4, atol=1e-4):
                v3[g].append(f"{o['obs_id']} {sch}: shell 0 lognorm max diff {np.abs(ln0 - exp_ln).max():.3g}")
        # V04 physical rings 1, 2 re-summed
        if bool(o["has_shell_physical"]):
            Sh = H(o["shell_physical_file"]); sd = json.loads(Sh.uns["shell_definition"]); w = float(sd["width_um"])
            key = o["expression_file"]
            if key not in xy_cache:
                xy = E.obs_cols(np.arange(len(E.obs_index)), ["x_um", "y_um"]).to_numpy(float)
                xy_cache[key] = (xy, cKDTree(xy))
            xy, tree = xy_cache[key]
            hits = np.array(tree.query_ball_point(xy[r], r=2 * w + 1e-6), dtype=np.int64)
            hits = hits[hits != r]
            d = np.linalg.norm(xy[hits] - xy[r], axis=1)
            sh = np.maximum(np.ceil(d / w - 1e-9).astype(int), 1)
            pos = pd.Index(E.var_index).get_indexer(Sh.var_index)
            for k in (1, 2):
                if k > int(o["shell_physical_max_shell"]):
                    continue
                n4[g] += 1
                ki = Sh.obs_index.get_indexer([f"{o['unit_key']}:physical:{k}"])[0]
                if ki < 0:
                    v4[g].append(f"{o['obs_id']}: ring {k} row missing"); continue
                meta = Sh.obs_cols(np.array([ki]), ["shell", "scheme", "r_inner_um", "r_outer_um", "n_cells", "focal_key"]).iloc[0]
                mem = hits[sh == k]
                got = Sh.rows(np.array([ki])).toarray().ravel()
                expv = np.asarray(E.rows(mem).sum(axis=0)).ravel()[pos] if len(mem) else np.zeros_like(got)
                if int(meta["n_cells"]) != len(mem):
                    v4[g].append(f"{o['obs_id']} ring {k}: n_cells {meta['n_cells']} vs re-summed {len(mem)}")
                elif not np.array_equal(got, expv):
                    v4[g].append(f"{o['obs_id']} ring {k}: counts differ on {int((got != expv).sum())} features")
                # obs radii are rounded to 4 significant digits in the Xenium standard (membership uses the exact width in uns)
                tol = lambda v: 5e-4 * max(abs(v), 1.0)
                if not (abs(float(meta["r_inner_um"]) - (k - 1) * w) <= tol((k - 1) * w)
                        and abs(float(meta["r_outer_um"]) - k * w) <= tol(k * w)):
                    v4[g].append(f"{o['obs_id']} ring {k}: radii {meta['r_inner_um']}–{meta['r_outer_um']} vs width {w}")
                if str(meta["focal_key"]) != o["unit_key"] or int(meta["shell"]) != k or str(meta["scheme"]) != "physical":
                    v4[g].append(f"{o['obs_id']} ring {k}: key / shell / scheme mismatch")
        if bool(o["has_shell_graph"]):
            Sg = H(o["shell_graph_file"]); n4[g] += 1
            mx = int(o["shell_graph_max_shell"])
            ks = Sg.obs_index.get_indexer([f"{o['unit_key']}:graph:{h}" for h in range(mx + 1)])
            if (ks < 0).any():
                v4[g].append(f"{o['obs_id']}: graph hops missing {list(np.where(ks < 0)[0])}")
            else:
                mt = Sg.obs_cols(ks, ["shell", "scheme", "focal_key"])
                if not ((mt["shell"].astype(int).to_numpy() == np.arange(mx + 1)).all() and (mt["scheme"].astype(str) == "graph").all()
                        and (mt["focal_key"].astype(str) == o["unit_key"]).all()):
                    v4[g].append(f"{o['obs_id']}: graph rows inconsistent")
        # V11 API
        n11[g] += 1
        try:
            ue = A.unit_expression(o["obs_id"], gene_only=False)
            if bool(o["has_shell_physical"]):
                p0 = A.shells(o["obs_id"], which="shell0", layer="raw", gene_only=False)
                if not np.array_equal(p0.matrix.to_numpy().ravel(), ue.matrix[p0.matrix.columns].to_numpy().ravel()):
                    v11[g].append(f"{o['obs_id']}: API shell0 != unit_expression")
                po = A.shells(o["obs_id"], which="outer", layer="lognorm", max_radius_um=3 * float(json.loads(H(o['shell_physical_file']).uns['shell_definition'])['width_um']))
                if (po.meta["shell"].astype(int) == 0).any() or po.layer != "lognorm":
                    v11[g].append(f"{o['obs_id']}: API outer contains shell 0 or wrong layer")
                if not all(np.issubdtype(t, np.integer) for t in p0.matrix.dtypes):
                    v11[g].append(f"{o['obs_id']}: raw not integer")
            if not bool(o["shell0_single_cell"]) and not any("not single-cell" in n for n in ue.notes):
                v11[g].append(f"{o['obs_id']}: multicellular unit without the not-single-cell note")
        except Exception as ex_:  # noqa: BLE001
            v11[g].append(f"{o['obs_id']}: API error {type(ex_).__name__}: {ex_}")
    for g in sorted(n2):
        rep.add("V02", "observation resolves to its source unit", g, "sample", n2[g], v2[g])
        rep.add("V03", "Shell 0 = source expression row (raw; lognorm recomputed)", g, "sample", n3[g], v3[g])
        rep.add("V04", "outer shells: rings 1-2 re-summed; radii; graph rows", g, "sample", n4[g], v4[g])
        rep.add("V11", "retrieval API consistency", g, "sample", n11[g], v11[g])
    # ---------- V05 / V07 / V10 against the source tables (all rows)
    reg_bad = set(reg.loc[reg["status"].isin(["invalid", "superseded"]), "run"])
    for grp, D in I.groupby("vgroup"):
        src = pd.read_parquet(os.path.join(root, D["env_source"].iat[0]))
        for c in list(src.columns):
            if c.endswith("_x") and c[:-2] + "_y" in src.columns:
                src = src.rename(columns={c: c[:-2]})
        src = src.iloc[D["env_source_row"].astype(int).to_numpy()].reset_index(drop=True)
        Dr = D.reset_index(drop=True)
        # V05 niche from the niches run (niches.tsv.gz, read independently of cell_features)
        nrun = D["niches_run"].iat[0]
        NT = pd.read_csv(os.path.join(root, nrun, "niches.tsv.gz"), sep="\t").set_index("unit_key")["niche"]
        nn = NT.reindex(Dr["unit_key"].astype(str)).to_numpy()
        bad = list(Dr.loc[~same(nn, Dr["niche"]), "obs_id"])
        env_dis = int((~same(Dr["niche_env"], Dr["niche"])).sum())
        CF = pd.read_parquet(os.path.join(root, nrun, "cell_features.parquet")).set_index("unit_key")
        CFr = CF.reindex(Dr["unit_key"].astype(str))
        for c in [c for c in Dr.columns if c.startswith("comp_")]:
            fc = "frac_" + c[5:]
            if fc in CFr:
                bad += [f"{oid}: {c}" for oid in Dr.loc[~same(CFr[fc].to_numpy(), Dr[c]), "obs_id"]]
            elif Dr[c].notna().any():
                bad.append(f"{c} has values but the niches run has no {fc}")
        cfgs = [p for p in (os.path.join(root, D["b2_run"].iat[0], "b2/b2_config.json"), os.path.join(root, D["b2_run"].iat[0], "config.json")) if os.path.exists(p)]
        cfg = json.load(open(cfgs[0]))
        shaok = "not recorded"
        if cfg.get("niches_sha256"):
            sh = sha256(os.path.join(root, nrun, "niches.tsv.gz"))
            shaok = "equal" if sh == cfg["niches_sha256"] else "DIFFERENT"
            if sh != cfg["niches_sha256"]:
                bad.append(f"niches sha256 {sh[:12]} != B2 config {cfg['niches_sha256'][:12]}")
        copy_cols = [c for c in src.columns if c in Dr.columns and c not in ("niche", "niche_name", "niche_group", "niche_compartment",
                                                                            "specimen_id", "cancer_type")
                     and not c.startswith(("frac_", "has_", "shell_", "expression_file"))]
        mism = {c: int((~same(src[c], Dr[c])).sum()) for c in copy_cols}
        badc = {c: n for c, n in mism.items() if n}
        bad += [f"column {c}: {n} rows differ from source" for c, n in badc.items()]
        rep.add("V05", "B1/B2 values = source runs (niches.tsv.gz, cell_features, env rows, sha256)", grp, "all", len(D), bad,
                f"{len(copy_cols)} columns compared with the source env; B2-table niche vs niches run: {env_dis} disagree; niches sha256 vs B2 config: {shaok}")
        # V07 missing preserved
        miss_bad = [f"{c}: source missing {int(src[c].isna().sum())}, atlas missing {int(Dr[c].isna().sum())}" for c in copy_cols
                    if int(src[c].isna().sum()) != int(Dr[c].isna().sum())]
        for c in [c for c in Dr.columns if c.startswith("comp_")]:
            fc = "frac_" + c[5:]
            if fc in CFr and int(CFr[fc].isna().sum()) != int(Dr[c].isna().sum()):
                miss_bad.append(f"{c}: niches run missing {int(CFr[fc].isna().sum())}, atlas missing {int(Dr[c].isna().sum())}")
        zero_from_missing = int(((Dr["niche"].isna()) != (pd.isna(nn))).sum())
        if zero_from_missing:
            miss_bad.append(f"niche missing mismatch {zero_from_missing}")
        for b, dcol in (("nni", "nni_boundary_distance_um"), ("tmo", "tmo_signed_distance_um"), ("tni", "tni_signed_distance_um")):
            if dcol in Dr and (Dr[f"has_boundary_{b}"].astype(bool).to_numpy() != Dr[dcol].notna().to_numpy()).any():
                miss_bad.append(f"has_boundary_{b} disagrees with {dcol} availability")
        for oid in Dr.loc[~Dr["has_boundary_tni"].astype(bool), "obs_id"].head(3):
            if A.b2(oid).get("tni_signed_distance_um") is not None:
                miss_bad.append(f"{oid}: b2() returned a tni distance for a unit without one")
        # retrieval on missing-data cases
        for oid in Dr.loc[~Dr["has_niche"].astype(bool), "obs_id"].head(3):
            nd = A.niche(oid)
            if nd["available"] or nd.get("niche") is not None or nd["composition"]:
                miss_bad.append(f"{oid}: niche() on a unit without niche returned values")
        for oid in Dr.loc[~Dr["has_shell_physical"].astype(bool), "obs_id"].head(3):
            p = A.shells(oid)
            if len(p.matrix) or not p.notes:
                miss_bad.append(f"{oid}: shells() without shells returned rows")
        rep.add("V07", "missing values stay missing (no zero fill)", grp, "all", len(D), miss_bad,
                f"{len(copy_cols)} source columns + {sum(c.startswith('comp_') for c in Dr.columns)} comp_ columns; "
                f"{int((~Dr['has_niche'].astype(bool)).sum())} obs without niche, {int((~Dr['has_shell_physical'].astype(bool)).sum())} without physical shells")
        # V09 exclusion (per group)
        used = set(D["standard_run"]) | set(D["niches_run"]) | set(D["b2_run"])
        b9 = [f"uses {u} (registry invalid/superseded)" for u in used & reg_bad]
        for u in used:
            rd = os.path.dirname(u) if os.path.basename(u) == "niches" else u
            b9 += [f"{u} carries {m}" for m in ("INVALID.txt", "SUPERSEDED.txt", "LABEL_ERROR.txt") if os.path.exists(os.path.join(root, rd, m))]
        nsrc = len(pd.read_parquet(os.path.join(root, D["env_source"].iat[0]), columns=["unit_key"]))
        if nsrc != len(D):
            b9.append(f"{len(D)} atlas rows vs {nsrc} source rows")
        secs_src = set(pd.read_parquet(os.path.join(root, D["env_source"].iat[0]), columns=["section"])["section"].astype(str))
        if set(D["section"].astype(str)) != secs_src:
            b9.append(f"sections differ from the B2 run: {sorted(set(D['section'].astype(str)) ^ secs_src)}")
        rep.add("V09", "invalid / superseded excluded; rows and sections = canonical B2 run", grp, "all", len(D), b9,
                f"{len(D)} rows = source; {len(secs_src)} sections")
        # V10 flags + tiers
        fl = pd.read_csv(os.path.join(root, "metadata/specimen_review_flags.tsv"), sep="\t", comment="#", dtype=str)
        fl = set(fl.loc[(fl["status"] == "open") & (fl["dataset"] == D["dataset"].iat[0]), "section"])
        b10 = []
        got = set(D.loc[D["review_flag"].notna(), "section"].astype(str)); exp = fl & set(D["section"].astype(str))
        if got != exp:
            b10.append(f"review_flag sections {sorted(got)} vs open flags {sorted(exp)}")
        tiers = [c for c in ("tier_all", "tier_productive", "tier_T", "tier_T_supported", "tier_TRB", "tier_strict_TRB", "tier_all_chain",
                             "evidence_tier", "origin_evidence", "annot_confidence", "productive") if c in src.columns]
        b10 += [f"{c} differs from source" for c in tiers if mism.get(c)]
        stat = canon.loc[canon["run"].isin(used), "status"]
        if ("valid_with_review_flags" in set(stat)) != (D["registry_status"].iat[0] == "valid_with_review_flags"):
            b10.append("registry_status not carried")
        rep.add("V10", "review flags, tiers and registry status preserved", grp, "all", len(D), b10,
                f"flagged sections {sorted(exp) or 'none'}; tier columns {tiers}")
    # ---------- V06 shared environment: every atlas_units column is identical across a unit's observations
    U = A.units.reset_index(drop=True)
    env_cols = [c for c in U.columns if c in I.columns]
    M = I[I["n_obs_in_unit"] > 1]
    for grp, D in M.groupby("vgroup"):
        badc = []
        for c in env_cols:
            k = D[c].astype(str).groupby(D["unit_key"]).nunique()
            if (k > 1).any():
                badc.append(f"{c}: {int((k > 1).sum())} units with >1 value")
        Ug = U[U["unit_key"].isin(D["unit_key"])].set_index("unit_key", drop=False)
        first = D.drop_duplicates("unit_key").set_index("unit_key", drop=False)
        for c in env_cols:
            if (~same(Ug.loc[first.index, c], first[c])).any():
                badc.append(f"atlas_units.{c} differs from the index")
        rep.add("V06", "observations of one unit share one environment", grp, "all", D["unit_key"].nunique(), badc,
                f"{D['unit_key'].nunique()} units with >1 observation; {len(env_cols)} environment columns")
    # ---------- V08 clonotype scoping
    for grp, D in I.groupby("vgroup"):
        pre = D["dataset"].astype(str) + ":" + D["patient"].astype(str) + ":"
        bad = list(D.loc[~pd.Series([c.startswith(p) for c, p in zip(D["clonotype_id"].astype(str), pre)], index=D.index), "obs_id"])
        rep.add("V08", "clonotype id = dataset:patient scoped", grp, "all", len(D), bad)
    per = I.groupby("clonotype_id").agg(p=("patient", "nunique"), g=("atlas_group", "nunique"))
    multi = list(per.index[(per["p"] > 1) | (per["g"] > 1)])
    share = I.groupby(["chain", "cdr3_aa"])["patient"].nunique()
    rep.add("V08", "each clonotype id in one patient and one group", "ALL", "all", len(per), multi,
            f"{int((share > 1).sum())} (chain, CDR3) pairs occur in >1 patient: kept as separate clonotypes, not merged")
    return S


def write(A, root, a, rep, S, title="# Atlas integration validation"):
    R = pd.DataFrame(rep.rows)
    R.to_csv(os.path.join(a.out, "validation_checks.tsv"), sep="\t", index=False)
    pd.DataFrame(rep.fail, columns=["check_id", "atlas_group", "item"]).to_csv(os.path.join(a.out, "failures.tsv"), sep="\t", index=False)
    nf = int((R["status"] == "FAIL").sum())
    lines = [title, "", f"Atlas: `{os.path.relpath(A.dir, root)}`; seed {a.seed}; sample {len(S)} observations "
             f"({', '.join(f'{g} {n}' for g, n in S.groupby('vgroup').size().items())}).", "",
             f"{len(R)} check rows, {nf} FAIL.", "", "| check | group | scope | tested | failed | status | detail |", "|---|---|---|---|---|---|---|"]
    lines += [f"| {r.check_id} {r.check} | {r.atlas_group} | {r.scope} | {r.n_tested} | {r.n_failed} | {r.status} | {r.detail} |" for r in R.itertuples()]
    if rep.fail:
        lines += ["", "## Failures (first 50 per check)", ""] + [f"- {f['check_id']} {f['atlas_group']}: {f['item']}" for f in rep.fail[:300]]
    open(os.path.join(a.out, "validation_report.md"), "w", encoding="utf-8").write("\n".join(lines) + "\n")
    print(R.groupby(["check_id", "status"]).size().unstack(fill_value=0).to_string())
    print(f"{nf} FAIL rows -> {a.out}")
    if getattr(a, "no_exit", False):
        return nf
    sys.exit(1 if nf else 0)


if __name__ == "__main__":
    main()
