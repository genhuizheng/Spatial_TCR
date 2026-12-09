#!/usr/bin/env python3
"""Validation of a Spatial TCR Environment Atlas v2 release (scripts/atlas_v2_build.py) on the real source files.

Technical validation only: it shows that the atlas reproduces its sources and keeps its rules; it is not biological validation.

Part 1 = the v1 checks V01-V11 (atlas_validate.checks), run per validation group: each atlas group, with the GSE300147 v2
extension rows as their own group (their env source and shell files are the extension run; expression rows are v1's).
Part 2 = v2 checks:
 X01 all     TCR inclusion: Xenium rows = every own-patient McCord-valid detection of the standard tcr_observations (set
             equality on unit + probe); no other-patient or failing own probe included; non-Xenium rows per section = the
             standard tcr_observations rows (unit, chain, CDR3 aa, CDR3 nt multiset) and the manifest count
 X02 all     new Xenium rows traced to the expression matrix: count = X[cell, probe]; own probe group; probe_valid; cell outside
             the T cluster; not a v1 TCR-bearing cell
 X03 all     v1 compatibility: every v1 obs_id present once; every v1 column equal for v1 rows (atlas_version excepted); v1
             index file unchanged (sha256 = the value the build read); obs_id and observation keys unique
 X04 all     author annotation alignment against the raw author files: GSE328481 raw h5ad obs (anno, anno2, bin50 structure),
             GSE238071 OSF Histology rds (IVY, TCR class), SCP1348 cell_clones.csv (type, maxw, region); matched / mismatched /
             unit not found / unavailable counted; patient identity per section = manifest; track values = index values;
             semantic types and TCR-dependence flags as declared
 X05 all     new Xenium shells: every new unit has physical + graph shells to the section's K / H; shell 0 = expression row
             (raw) for every new unit; lognorm of shell 0 recomputed; empty / partial shells counted; normalisation fields set
 X06 all     scale table: radius used <= scale, widths = shell definitions; graph hop distances present
 X07 all     B2 for new rows: boundary columns = the B2 run's boundaries.parquet; display annotation = first available track
 X08 sample  API on v1 and v2: same shell matrices for v1 observations; v1 Atlas still works; v2 environment() returns
             evidence / annotations / limits; new rows retrievable
 X09 all     weights: obs_weight_unit sums to 1 per unit, obs_weight_patient to 1 per patient
 X10 all     reconciliation + coverage tables agree with the index
Outputs (--out): validation_checks.tsv, failures.tsv, sample.tsv, validation_report.md. Exit 1 on any FAIL.
"""
import argparse
import hashlib
import json
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import atlas_build as AB  # noqa: E402
from atlas_validate import Report, checks, same, write  # noqa: E402
from spatial_tcr_atlas import Atlas, _H5  # noqa: E402


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def h5obs(path, cols):
    """obs index + columns of a (raw) h5ad via h5py."""
    out = {"_index": AB.h5_index(path)}
    for c in cols:
        try:
            out[c] = AB.h5_col(path, c)
        except KeyError:
            out[c] = None
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--atlas", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--root", default="."); ap.add_argument("--seed", type=int, default=7)
    a = ap.parse_args()
    a.no_matrix = False; a.no_exit = True
    os.makedirs(a.out, exist_ok=True)
    root = os.path.abspath(a.root)
    A = Atlas(a.atlas, root=root); I = A.index.reset_index(drop=True)
    cfg = A.config
    ext = cfg["xenium_ext"]; v1dir = cfg["v1"]
    I["vgroup"] = np.where(I["in_atlas_v1"].astype(bool), I["atlas_group"].astype(str), I["atlas_group"].astype(str) + "+v2ext")
    rep = Report(); rng = np.random.default_rng(a.seed)
    S = checks(A, I, root, rep, rng, False, a.out, extra_runs={ext})
    print("part 1 (V01-V11) done", flush=True)
    A1 = Atlas(os.path.join(root, v1dir), root=root); I1 = A1.index.reset_index(drop=True)
    groups = [g for g in cfg["groups"] if "role" not in g]
    grp_of = {g["b2"]: I1.loc[I1["b2_run"] == g["b2"], "atlas_group"].iat[0] for g in groups}
    # ---------- X01 inclusion
    for g in groups:
        grp = grp_of[g["b2"]]
        D = I[I["atlas_group"] == grp]
        bad = []; n = 0
        for s in sorted(D["section"].astype(str).unique()):
            T = pd.read_parquet(os.path.join(root, g["standard"], s, "tcr_observations.parquet"))
            Ds = D[D["section"].astype(str) == s]
            n += len(Ds)
            if g["dataset"] == "GSE300147":
                own = T["probe_owner"] == "own_patient"
                exp = set(zip(T.loc[own & T["probe_valid"], "unit_key"], T.loc[own & T["probe_valid"], "probe"]))
                got = set(zip(Ds["unit_key"].astype(str), Ds["probe"].astype(str)))
                if exp != got:
                    bad.append(f"{s}: expected {len(exp)} own valid detections, atlas {len(got)}; missing {len(exp - got)}, extra {len(got - exp)}")
                oth = set(zip(T.loc[~own, "unit_key"], T.loc[~own, "probe"])) | set(zip(T.loc[own & ~T["probe_valid"], "unit_key"], T.loc[own & ~T["probe_valid"], "probe"]))
                if got & oth:
                    bad.append(f"{s}: {len(got & oth)} other-patient / failing probes included")
                if len(Ds) != len(got):
                    bad.append(f"{s}: duplicated unit+probe rows")
            else:
                key = lambda X: pd.Series(list(zip(X["unit_key"].astype(str), AB.txt(X["chain"]), AB.txt(X["cdr3_aa"]), AB.txt(X["cdr3_nt"])))).value_counts()
                ke, kg = key(T), key(Ds)
                if not ke.sort_index().equals(kg.sort_index()):
                    diff = ke.subtract(kg, fill_value=0)
                    bad.append(f"{s}: {int((diff != 0).sum())} observation keys differ from tcr_observations")
                man = json.load(open(os.path.join(root, g["standard"], s, "manifest.json")))
                if int(man["tcr"]["n_observations"]) != len(Ds):
                    bad.append(f"{s}: manifest n_observations {man['tcr']['n_observations']} vs atlas {len(Ds)}")
        rep.add("X01", "TCR inclusion = every author-valid, spatially linked call", grp, "all", n, bad,
                "Xenium: own-patient probe_valid detections, any cell annotation" if g["dataset"] == "GSE300147" else
                "unit + chain + CDR3 aa + CDR3 nt multiset = standard tcr_observations; count = manifest")
    print("X01 done", flush=True)
    # ---------- X02 new Xenium rows traced to the matrix
    gx = [g for g in groups if g["dataset"] == "GSE300147"][0]
    N = I[~I["in_atlas_v1"].astype(bool)]
    bad = []
    for s, Ds in N.groupby("section"):
        E = _H5(os.path.join(root, gx["standard"], s, "expression.h5ad"))
        r = E.obs_index.get_indexer(Ds["unit_key"].astype(str))
        if (r < 0).any():
            bad.append(f"{s}: {int((r < 0).sum())} units not in expression"); continue
        col = pd.Index(E.var_index).get_indexer(Ds["probe"].astype(str))
        M = E.rows(r)
        got = np.asarray(M[np.arange(len(r)), col]).ravel()
        bad += [f"{s} {o}: count {c} vs matrix {m}" for o, c, m in zip(Ds["obs_id"], Ds["count"].astype(float), got) if c != m][:20]
        man = json.load(open(os.path.join(root, gx["standard"], s, "manifest.json")))
        og = str(man["tcr"]["own_probe_group"])
        if (Ds["probe_group"].astype(str) != og).any():
            bad.append(f"{s}: probe_group not the own group {og}")
        for c, v in (("probe_owner", "own_patient"),):
            if (Ds[c].astype(str) != v).any():
                bad.append(f"{s}: {c} != {v}")
        if not Ds["probe_valid"].astype(bool).all():
            bad.append(f"{s}: probe_valid False rows")
        if Ds["in_t_cluster"].astype(bool).any() or Ds["tcr_bearing_cell"].astype(bool).any():
            bad.append(f"{s}: rows in the T cluster / v1 TCR-bearing cells")
        if Ds["unit_key"].isin(I1["unit_key"]).any():
            bad.append(f"{s}: new rows on v1 units")
    rep.add("X02", "new Xenium rows traced to the expression matrix; no negative control promoted", "GSE300147+v2ext", "all", len(N), bad,
            f"{len(N)} new observations in {N['unit_key'].nunique()} units, {N['section'].nunique()} sections")
    print("X02 done", flush=True)
    # ---------- X03 v1 compatibility
    bad = []
    if I["obs_id"].duplicated().any():
        bad.append(f"obs_id duplicated {int(I['obs_id'].duplicated().sum())}")
    k = ["unit_key", "chain", "cdr3_aa", "probe", "cdr3_nt"]
    if I[k].astype(str).duplicated().any():
        bad.append(f"observation keys duplicated {int(I[k].astype(str).duplicated().sum())}")
    miss = set(I1["obs_id"]) - set(I["obs_id"])
    if miss:
        bad.append(f"{len(miss)} v1 obs_id missing")
    J = I.set_index("obs_id").loc[I1["obs_id"]].reset_index()
    ncol = 0
    for c in I1.columns:
        if c in ("atlas_version",):
            continue
        ncol += 1
        if c not in J:
            bad.append(f"v1 column {c} missing in v2"); continue
        nb = int((~same(I1[c], J[c])).sum())
        if nb:
            bad.append(f"v1 column {c}: {nb} v1 rows differ")
    sh = sha256(os.path.join(root, v1dir, "atlas_index.parquet"))
    if cfg.get("v1_index_sha256") and sh != cfg["v1_index_sha256"]:
        bad.append("v1 atlas_index.parquet changed after the build read it")
    if not (I1["obs_id"].to_numpy() == I.loc[I["in_atlas_v1"].astype(bool), "obs_id"].to_numpy()).all():
        bad.append("v1 row order not kept")
    rep.add("X03", "v1 rows, ids and values unchanged; ids unique", "ALL", "all", len(I1), bad,
            f"{ncol} v1 columns compared on {len(I1)} v1 rows; v1 index sha256 {sh[:12]}")
    print("X03 done", flush=True)
    # ---------- X04 author annotation alignment vs raw author files
    T = A.tracks
    for g in groups:
        grp = grp_of[g["b2"]]
        UU = I[I["atlas_group"] == grp].drop_duplicates("unit_key")
        bad = []; cnt = dict(matched=0, mismatched=0, unit_not_found=0, unavailable=0)
        for s, Us in UU.groupby("section"):
            man = json.load(open(os.path.join(root, g["standard"], s, "manifest.json")))
            if set(Us["patient"].astype(str)) != {str(man["patient"])}:
                bad.append(f"{s}: patient {set(Us['patient'])} vs manifest {man['patient']}")
            pairs = []
            if g["dataset"] == "GSE328481":
                import anndata as ad
                ro = ad.read_h5ad(os.path.join(root, man["source_h5ad"]), backed="r").obs
                ref = pd.DataFrame({c: ro[c].astype(str).to_numpy() for c in ("anno", "anno2", "bin50 structural annotation") if c in ro},
                                   index=ro["cellID"].astype(str).to_numpy())   # converter rule: astype(str)
                pairs = [("cell_type", "anno"), ("cell_type_fine", "anno2"), ("author_structure", "bin50 structural annotation")]
            elif g["dataset"] == "SCP1348":
                ref = pd.read_csv(os.path.join(root, "data/raw/SCP1348/SCP1348/other", f"Puck_{man['puck']}_cell_clones.csv"), index_col=0)
                ref.index = ref.index.astype(str)
                pairs = [("author_cell_type", "type"), ("author_maxw", "maxw"), ("author_structure", "spot")]
            elif g["dataset"] == "GSE238071":  # noqa: SIM114
                if not hasattr(main, "_hist"):
                    from rds_read import read_rds, to_py
                    main._hist = to_py(read_rds(os.path.join(root, "data/raw/osf_65y3t/Processed_SPTCR_seq_Histology.rds")))
                    main._hist["barcodes"] = main._hist["barcodes"].astype(str)
                    main._sheet = pd.read_csv(os.path.join(root, "metadata/gse238071_samples.tsv"), sep="\t", comment="#", dtype=str).set_index("sample")
                hs = main._sheet.loc[s, "histology_sample"]
                ref = main._hist[main._hist["sample"] == hs].set_index("barcodes")
                pairs = [("author_ivy", "Histology_IVY"), ("author_tcr_class", "TCR_prams")]
            else:
                cnt["unavailable"] += len(Us); continue
            rr = ref.reindex(Us["unit_id"].astype(str))
            found = rr.notna().any(axis=1).to_numpy()
            cnt["unit_not_found"] += int((~found).sum())
            ok_all = np.ones(len(Us), bool)
            for ac, rc in pairs:
                if ac not in Us or rc not in rr:
                    continue
                av = Us[ac].reset_index(drop=True); rv = rr[rc].reset_index(drop=True)
                if g["dataset"] == "GSE238071":
                    rv = rv.astype(object).where(rv.isna(), rv.astype(str))
                eq = same(av, rv)
                ok_all &= eq | ~found
                nbad = int((~eq & found).sum())
                if nbad:
                    bad.append(f"{s}: {ac} differs from raw {rc} on {nbad} units")
            cnt["matched"] += int((ok_all & found).sum()); cnt["mismatched"] += int((~ok_all & found).sum())
        if cnt["unit_not_found"] and g["dataset"] in ("GSE328481", "SCP1348", "GSE238071"):
            bad.append(f"{cnt['unit_not_found']} TCR units not found in the raw author file")
        # tracks = index values, declared types
        Tg = T[T["atlas_group"] == grp]
        colmap = {"author_structure": "author_structure", "author_ivy": "author_ivy", "project_niche": "niche_name",
                  "author_anno": "cell_type", "author_anno2": "cell_type_fine", "author_rctd_top_type": "author_cell_type",
                  "author_tcr_class": "author_tcr_class", "project_histology_group": "author_structure"}
        Ui = UU.set_index("unit_key")
        for trk, c in colmap.items():
            t = Tg[Tg["track"] == trk]
            if not len(t):
                continue
            nb = int((~same(t["annotation_label_original"], Ui.loc[t["unit_key"], c])).sum())
            if nb:
                bad.append(f"track {trk}: {nb} labels differ from index column {c}")
        dep = Tg[Tg["annotation_type"] == "author_tcr_derived"]
        if len(dep) and (dep["annotation_tcr_independent"] != "no").any():
            bad.append("TCR-derived track not flagged tcr_independent = no")
        if set(Tg["unit_key"]) - set(UU["unit_key"]):
            bad.append("tracks on units outside the group")
        rep.add("X04", "author annotation alignment vs raw author files; tracks = index", grp, "all", len(UU), bad,
                f"units matched {cnt['matched']}, mismatched {cnt['mismatched']}, not found {cnt['unit_not_found']}, "
                f"no author per-unit file {cnt['unavailable']}; tracks {Tg['track'].nunique()}")
    print("X04 done", flush=True)
    # ---------- X05 new Xenium shells (all new units)
    bad = []; n_empty = 0; n_partial = 0; n_rows = 0
    UN = N.drop_duplicates("unit_key")
    for s, Us in UN.groupby("section"):
        E = _H5(os.path.join(root, gx["standard"], s, "expression.h5ad"))
        for sch in ("physical", "graph"):
            f = os.path.join(root, ext, s, f"shells_{sch}.h5ad")
            Sh = _H5(f); sd = json.loads(Sh.uns["shell_definition"])
            K = int(sd["n_physical_rings"]) if sch == "physical" else int(sd["max_hops"])
            if not (Us[f"has_shell_{sch}"].astype(bool)).all():
                bad.append(f"{s} {sch}: {int((~Us[f'has_shell_{sch}'].astype(bool)).sum())} new units without shells")
            if (Us[f"shell_{sch}_max_shell"].astype(float) != K).any() and sch == "physical":
                bad.append(f"{s} {sch}: max shell != {K}")
            k0 = Sh.obs_index.get_indexer((Us["unit_key"].astype(str) + f":{sch}:0").tolist())
            if (k0 < 0).any():
                bad.append(f"{s} {sch}: {int((k0 < 0).sum())} shell-0 rows missing"); continue
            r = E.obs_index.get_indexer(Us["unit_key"].astype(str))
            pos = pd.Index(E.var_index).get_indexer(Sh.var_index)
            X0 = Sh.rows(k0).toarray(); Xe = E.rows(r).toarray()[:, pos]
            if not np.array_equal(X0, Xe):
                bad.append(f"{s} {sch}: shell 0 differs from expression on {int((X0 != Xe).any(axis=1).sum())} units")
            L0 = Sh.rows(k0, "lognorm").toarray()
            gt = Xe[:, Sh.feature_class == "gene"].sum(axis=1, keepdims=True)
            expl = np.log1p(Xe * np.divide(1e4, gt, out=np.zeros_like(gt, dtype=float), where=gt > 0))
            if not np.allclose(L0, expl, rtol=1e-4, atol=1e-4):
                bad.append(f"{s} {sch}: shell-0 lognorm max diff {np.abs(L0 - expl).max():.3g}")
            ob = Sh.obs_cols(np.arange(len(Sh.obs_index)), ["shell", "n_cells", "coverage"])
            n_rows += len(ob)
            n_empty += int(((ob["shell"].astype(int) > 0) & (ob["n_cells"].astype(int) == 0)).sum())
            if sch == "physical":
                n_partial += int(((ob["shell"].astype(int) > 0) & (ob["coverage"].astype(float) < 1)).sum())
    for c in ("lognorm_denominator", "lognorm_formula", "n_TR_features_in_denominator", "gene_panel_size", "shell_unit_resolution"):
        if I[c].isna().any():
            bad.append(f"{c} missing on {int(I[c].isna().sum())} rows")
    rep.add("X05", "new Xenium shells complete; shell 0 = expression for every new unit; normalisation fields", "GSE300147+v2ext",
            "all", len(UN), bad, f"{n_rows} shell rows; empty outer shells {n_empty}; partial physical rings (coverage < 1) {n_partial}")
    print("X05 done", flush=True)
    # ---------- X06 scale table
    SC = pd.read_csv(os.path.join(A.dir, "atlas_scale_availability_by_section.tsv"), sep="\t")
    P = SC[SC["scheme"] == "physical"]
    bad = [f"{r.atlas_group} {r.section} {r.scale_um}: radius {r.radius_used_um}" for r in P.itertuples()
           if pd.notna(r.radius_used_um) and r.radius_used_um > r.scale_um * (1 + 1e-6)]
    for g in groups:
        grp = grp_of[g["b2"]]
        for s in sorted(P.loc[P["atlas_group"] == grp, "section"].unique()):
            Sh = _H5(os.path.join(root, g["standard"], s, "shells_physical.h5ad"))
            w = float(json.loads(Sh.uns["shell_definition"])["width_um"])
            wt = P.loc[(P["atlas_group"] == grp) & (P["section"] == s), "ring_width_um"].iat[0]
            if abs(wt - w) > 5e-4 * max(w, 1):
                bad.append(f"{grp} {s}: table width {wt} vs shell definition {w}")
    if not (SC["scheme"] == "graph").any():
        bad.append("no graph hop distances")
    rep.add("X06", "scale availability = shell definitions; no interpolation", "ALL", "all", len(SC), bad,
            f"{P['section'].nunique()} sections x {P['scale_um'].nunique()} scales")
    # ---------- X07 B2 for new rows + display rule
    bad = []
    B2 = json.load(open(os.path.join(root, ext, "config.json")))["b2"]
    bcols = ["distance_to_tissue_edge_um", "tmo_region", "tmo_signed_distance_um", "tni_compartment", "tni_signed_distance_um",
             "nni_boundary", "nni_boundary_distance_um", "nni_nearest_other_niche"]
    for s, Ds in N.groupby("section"):
        B = pd.read_parquet(os.path.join(root, B2, "boundaries", s, "boundaries.parquet")).set_index("unit_key")
        Br = B.reindex(Ds["unit_key"].astype(str))
        for c in bcols:
            nb = int((~same(Br[c], Ds[c])).sum())
            if nb:
                bad.append(f"{s} {c}: {nb} new rows differ from boundaries.parquet")
    order = cfg.get("display_annotation_order") or ["author_niche", "author_domain", "author_cell_type_track", "project_niche", "project_cell_type"]
    first = pd.Series([None] * len(I), dtype=object)
    for c in order:
        v = I[c]; m_ = first.isna() & v.notna() & (AB.txt(v) != "")
        first[m_] = v[m_].astype(str)
    nb = int((~same(first, I["display_annotation"])).sum())
    if nb:
        bad.append(f"display_annotation differs from the rule on {nb} rows")
    rep.add("X07", "B2 boundaries of new rows = source; display annotation follows its rule", "ALL", "all", len(N), bad,
            f"new rows without a tni distance {int(N['tni_signed_distance_um'].isna().sum())} (kept missing), without niche "
            f"{int((~N['has_niche'].astype(bool)).sum())}")
    # ---------- X08 API on v1 and v2
    bad = []; n8 = 0
    samp = I1.groupby("atlas_group", group_keys=False).apply(lambda d: d.sample(min(4, len(d)), random_state=a.seed))
    for oid in samp["obs_id"]:
        n8 += 1
        try:
            p1 = A1.shells(oid, which="both", layer="raw"); p2 = A.shells(oid, which="both", layer="raw")
            if not (p1.matrix.shape == p2.matrix.shape and np.array_equal(p1.matrix.to_numpy(), p2.matrix.to_numpy())):
                bad.append(f"{oid}: shell matrices differ between v1 and v2")
            e1 = A1.environment(oid); e2 = A.environment(oid)
            if e2["evidence"] is None or e2["annotations"]["tracks"] is None or not isinstance(e2["limits"], list):
                bad.append(f"{oid}: v2 environment incomplete")
            if "v1 atlas" not in " ".join(e1["evidence"]["notes"]):
                bad.append(f"{oid}: v1 evidence() lacks the v1 note")
            if "total over" not in e2["shell_source"].get("normalisation", ""):
                bad.append(f"{oid}: normalisation note missing")
        except Exception as ex_:  # noqa: BLE001
            bad.append(f"{oid}: API error {type(ex_).__name__}: {ex_}")
    for oid in N.sample(min(10, len(N)), random_state=a.seed)["obs_id"]:
        n8 += 1
        try:
            e = A.environment(oid)
            if e["shell0"] is None or not len(e["shell0"]):
                bad.append(f"{oid}: new row without shell 0")
            if not any("added in v2" in x for x in e["limits"]):
                bad.append(f"{oid}: limits lack the v2-addition note")
        except Exception as ex_:  # noqa: BLE001
            bad.append(f"{oid}: API error {type(ex_).__name__}: {ex_}")
    rep.add("X08", "retrieval API on v1 and v2 (backward compatible)", "ALL", "sample", n8, bad)
    print("X08 done", flush=True)
    # ---------- X09 weights
    bad = []
    su = I.groupby("unit_key")["obs_weight_unit"].sum()
    if not np.allclose(su, 1):
        bad.append(f"obs_weight_unit sum != 1 on {int((~np.isclose(su, 1)).sum())} units")
    sp = I.groupby(["atlas_group", "patient"])["obs_weight_patient"].sum()
    if not np.allclose(sp, 1):
        bad.append(f"obs_weight_patient sum != 1 on {int((~np.isclose(sp, 1)).sum())} patients")
    rep.add("X09", "weights sum to 1 per unit / patient", "ALL", "all", len(I), bad,
            f"{len(su)} units, {len(sp)} patient x group; largest group share of observations "
            f"{I['atlas_group'].value_counts(normalize=True).max():.3f} ({I['atlas_group'].value_counts().idxmax()})")
    # ---------- X10 tables agree
    bad = []
    REC = pd.read_csv(os.path.join(A.dir, "atlas_v1_v2_reconciliation.tsv"), sep="\t").set_index("atlas_group")
    for grp, D in I.groupby("atlas_group"):
        if REC.loc[grp, "v2_observations"] != len(D) or REC.loc[grp, "v1_observations"] != int(D["in_atlas_v1"].sum()):
            bad.append(f"{grp}: reconciliation counts differ from the index")
    if REC.loc["ALL", "removed"] != 0:
        bad.append("v1 observations removed")
    C = pd.read_csv(os.path.join(A.dir, "atlas_coverage.tsv"), sep="\t")
    ca = C[(C["level"] == "atlas") & (C["chain"] == "ALL")]
    if int(ca["tcr_observations"].iat[0]) != len(I):
        bad.append("coverage atlas total != index rows")
    INC = pd.read_csv(os.path.join(A.dir, "atlas_tcr_inclusion.tsv"), sep="\t")
    nz = INC[INC["difference_author_valid_minus_included"].fillna(0) != 0]
    if len(nz):
        bad += [f"{r.atlas_group} {r.section}: author-valid minus included = {r.difference_author_valid_minus_included}" for r in nz.itertuples()]
    rep.add("X10", "reconciliation, coverage and inclusion tables agree with the index", "ALL", "all", len(I), bad,
            f"added {int(REC.loc['ALL', 'added'])}, removed {int(REC.loc['ALL', 'removed'])}")
    nf = write(A, root, a, rep, S, title="# Atlas v2 validation (technical: reproduces sources and rules; not biological validation)")
    sys.exit(1 if nf else 0)


if __name__ == "__main__":
    main()
