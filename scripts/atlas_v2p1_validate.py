#!/usr/bin/env python3
"""Checks for the Atlas v2.1 patch release (scripts/atlas_v2p1_patch.py); run after atlas_v2_validate.py on the same folder.

Technical validation only. "all" = every row / unit; "sample" = a seeded sample through the API.
 Y01 all     legacy tier: tier_primary unchanged vs base; scope / estimand set on every row; atlas_legacy_tiers.tsv = index;
             compatibility row not_comparable; every group includes rows with tier_primary False (no inclusion role)
 Y02 all     evidence fields: atlas_evidence_fields.tsv counts = index; author_call_status on every row; no combined score column
 Y03 all     normalisation: every sampled shell row reproduces its stored lognorm with the identified denominator; platform text =
             the identified definition; empty shells -> NaN through the API (sample)
 Y04 all     annotation separation: author_niche empty everywhere with a status; author_spatial_domain only where deposited
             (Stereo bin50, SCP region) and = author_structure; author_histology only GSE238071 and = author_ivy;
             project_histology_group = GSE238071 author_structure; author_cell_type_label = Stereo anno; author_deconvolution =
             SCP RCTD type; derived_niche = niche_name; display never writes author_niche; API fields match columns (sample)
 Y05 all     niche provenance: one row per niche of every group; units = niche_by_patient; K = niche_K; provisional rule
             (fallback K, one-patient niche, single-patient group) reproduced; index provisional flags = table
 Y06 all     B2: boundary table counts = index; no boundary marked histology-verified; coverage table = index recount at observation
             and unit level; observations of one unit share boundary values
 Y07 all     SPTCR: every GSE238071 unit without composition is in the spot table with a classification; observation count
             reconciles; port of preprocessLD compared on every section
 Y08 all     base -> v2.1: same obs_id order; base columns unchanged except the allowed list; v2-added rows still present
 Y09 all     shell coverage summary = index availability; shell table covers every group x scheme
 Y10 all     historical B2: v2-added rows are not eligible; runs = atlas_sources
Outputs (--out): validation_checks.tsv, failures.tsv, validation_report.md. Exit 1 on any FAIL.
"""
import argparse
import json
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from spatial_tcr_atlas import Atlas  # noqa: E402


def txt(s):
    return s.astype(object).where(s.notna(), "").astype(str)


def same(a, b):
    a = pd.Series(a).reset_index(drop=True); b = pd.Series(b).reset_index(drop=True)
    return ((a.isna() & b.isna()) | (txt(a) == txt(b))).to_numpy()


class Rep:
    def __init__(self):
        self.rows, self.fail = [], []

    def add(self, cid, desc, grp, scope, n, bad, detail=""):
        self.rows.append(dict(check_id=cid, description=desc, group=grp, scope=scope, items=n, failures=len(bad),
                              status="PASS" if not bad else "FAIL", detail=detail))
        self.fail += [dict(check_id=cid, group=grp, item=b) for b in bad[:200]]


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--atlas", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--root", default="."); ap.add_argument("--seed", type=int, default=5)
    a = ap.parse_args(); os.makedirs(a.out, exist_ok=True); root = os.path.abspath(a.root)
    A = Atlas(a.atlas, root=root); I = A.index.reset_index(drop=True); cfg = A.config
    B = pd.read_parquet(os.path.join(root, cfg["base_release"], "atlas_index.parquet"))
    R = Rep(); rng = np.random.default_rng(a.seed); ds = I["dataset"].astype(str)
    T = lambda n: pd.read_csv(os.path.join(A.dir, f"{n}.tsv"), sep="\t", comment="#")

    # Y01
    bad = []
    if not same(B["tier_primary"], I["tier_primary"]).all():
        bad.append("tier_primary changed")
    for c in ("tier_primary_scope", "tier_primary_estimand", "tier_primary_purpose"):
        if I[c].isna().any():
            bad.append(f"{c} missing on {int(I[c].isna().sum())} rows")
    LT = T("atlas_legacy_tiers").set_index("atlas_group")
    for g, D in I.groupby("atlas_group"):
        if LT.loc[g, "tier_primary_true"] != int(D["tier_primary"].astype(bool).sum()) or LT.loc[g, "observations"] != len(D):
            bad.append(f"{g}: legacy tier table counts differ")
        if int((~D["tier_primary"].astype(bool)).sum()) == 0:
            bad.append(f"{g}: no row with tier_primary False (inclusion role cannot be excluded)")
        if bool(LT.loc[g, "used_for_v2_inclusion"]):
            bad.append(f"{g}: table says used for inclusion")
    C = T("atlas_feature_compatibility")
    if C.loc[C["feature"] == "primary evidence tier", "comparability"].iat[0] != "not_comparable":
        bad.append("compatibility row for tier_primary not not_comparable")
    R.add("Y01", "tier_primary = legacy v1 analysis flag (values unchanged, metadata complete, no inclusion role)", "ALL", "all", len(I), bad)

    # Y02
    bad = []
    EV = T("atlas_evidence_fields")
    for r in EV.itertuples():
        if not r.present:
            continue
        D = I[I["atlas_group"] == r.atlas_group]; v = D[r.column]
        n = int((v.notna() & (txt(v) != "")).sum())
        if n != r.rows_with_value:
            bad.append(f"{r.atlas_group} {r.column}: table {r.rows_with_value} vs index {n}")
    if I["author_call_status"].isna().any():
        bad.append("author_call_status missing")
    sc = [c for c in I.columns if "confidence_score" in c or c in ("tcr_score", "tcr_confidence")]
    if sc:
        bad.append(f"combined score columns present: {sc}")
    R.add("Y02", "separate evidence fields, counts = index, no combined score", "ALL", "all", len(EV), bad)

    # Y03
    bad = []
    NM = T("atlas_normalisation_manifest"); NS = T("atlas_normalisation_summary").set_index("atlas_group")
    nb = NM[~NM["denominator_matches"].astype(bool)]
    bad += [f"{r.section} {r.scheme}: stored lognorm not reproduced (best {r.denominator_identified}, diff {getattr(r, 'maxdiff_' + r.denominator_identified):.3g})" for r in nb.itertuples()]
    PL = T("atlas_platforms").set_index("atlas_group")
    for g in NS.index:
        if PL.loc[g, "normalisation"] != NS.loc[g, "corrected_definition"]:
            bad.append(f"{g}: atlas_platforms normalisation != verified definition")
    xe = NS.loc[[g for g in NS.index if g.startswith("GSE300147")], "panel"]
    if not xe.all() or NS.loc[[g for g in NS.index if not g.startswith("GSE300147")], "panel"].any():
        bad.append("panel denominator not exactly the Xenium groups")
    nz = 0
    import h5py
    for g, D in I.groupby("atlas_group"):
        s = list(D.sample(min(3, len(D)), random_state=a.seed)["obs_id"])
        # plus up to 3 units with an empty physical shell (targeted, so the NaN rule is exercised)
        Uk = D.drop_duplicates("unit_key")
        for f, Df in Uk.groupby("shell_physical_file"):
            if not isinstance(f, str) or not f:
                continue
            with h5py.File(os.path.join(root, f), "r") as h:
                gc = h["obs"]["gene_counts"][()]; fk = h["obs"]["focal_key"]
                if isinstance(fk, h5py.Group):
                    cats = np.array([v.decode() if isinstance(v, bytes) else str(v) for v in fk["categories"][()]], dtype=object)
                    fk = cats[fk["codes"][()]]
                else:
                    fk = np.array([v.decode() if isinstance(v, bytes) else str(v) for v in fk[()]], dtype=object)
            zk = sorted(set(fk[gc == 0]) & set(Df["unit_key"].astype(str)))[:3]
            s += list(Df.set_index("unit_key").loc[zk, "obs_id"])
            if len(zk) >= 3:
                break
        for oid in s:
            p = A.shells(oid, which="both", layer="lognorm")
            if not len(p.meta):
                continue
            z = pd.to_numeric(p.meta["gene_counts"]).to_numpy() == 0
            if z.any():
                nz += 1
                if not np.isnan(p.matrix.to_numpy()[z]).all():
                    bad.append(f"{oid}: empty shell lognorm not NaN")
            if p.source.get("normalisation_verified") is None:
                bad.append(f"{oid}: no normalisation_verified in the profile")
    R.add("Y03", "normalisation definition verified numerically on stored layers; platform text corrected; empty shell -> NaN",
          "ALL", "all", len(NM), bad, f"{int(NM['rows_checked'].sum())} shell rows recomputed; API sample units with an empty shell: {nz}")

    # Y04
    bad = []
    if I["author_niche"].notna().any():
        bad.append("author_niche filled")
    if I["author_niche_status"].isna().any():
        bad.append("author_niche_status missing")
    dom_ok = ds.isin(["GSE328481", "SCP1348"])
    if I.loc[~dom_ok, "author_spatial_domain"].notna().any():
        bad.append("author_spatial_domain filled outside Stereo / SCP")
    m = dom_ok & I["author_spatial_domain"].notna()
    if not same(I.loc[m, "author_spatial_domain"], I.loc[m, "author_structure"]).all():
        bad.append("author_spatial_domain != author_structure (verbatim) for Stereo / SCP")
    if I.loc[ds != "GSE238071", "author_histology"].notna().any():
        bad.append("author_histology outside GSE238071")
    g8 = ds == "GSE238071"
    if not same(I.loc[g8, "author_histology"], I.loc[g8, "author_ivy"].where(txt(I.loc[g8, "author_ivy"]) != "")).all():
        bad.append("author_histology != author_ivy")
    if not same(I.loc[g8, "project_histology_group"], I.loc[g8, "author_structure"].where(txt(I.loc[g8, "author_structure"]) != "")).all():
        bad.append("project_histology_group != GSE238071 author_structure")
    st = ds == "GSE328481"
    if not same(I.loc[st, "author_cell_type_label"], I.loc[st, "cell_type"]).all() or I.loc[~st, "author_cell_type_label"].notna().any():
        bad.append("author_cell_type_label != Stereo anno or filled elsewhere")
    scp = ds == "SCP1348"
    if not same(I.loc[scp, "author_deconvolution"], I.loc[scp, "author_cell_type"].where(txt(I.loc[scp, "author_cell_type"]) != "")).all() or I.loc[~scp, "author_deconvolution"].notna().any():
        bad.append("author_deconvolution != SCP RCTD type or filled elsewhere")
    if not same(I["derived_niche"], I["niche_name"]).all():
        bad.append("derived_niche != niche_name")
    if (I["display_annotation_track"] == "author_niche").any():
        bad.append("display annotation taken from author_niche")
    Tk = A.tracks
    if ((Tk["atlas_group"] == "GSE238071") & (Tk["track"] == "author_structure")).any():
        bad.append("GSE238071 author_structure still an author track")
    n4 = 0
    for g, D in I.groupby("atlas_group"):
        for oid in D.sample(min(5, len(D)), random_state=a.seed)["obs_id"]:
            f = A.annotations(oid)["fields"]; o = A.observation(oid); n4 += 1
            for k, c in (("author_niche", "author_niche"), ("author_spatial_domain", "author_spatial_domain"), ("author_histology", "author_histology"),
                         ("author_cell_type", "author_cell_type_label"), ("author_deconvolution", "author_deconvolution"), ("derived_niche", "derived_niche")):
                if not same([f[k]["value"]], [o[c]]).all():
                    bad.append(f"{oid}: API {k} != column {c}")
    R.add("Y04", "author niche / spatial domain / histology / cell type / deconvolution / derived niche kept apart", "ALL", "all", len(I), bad,
          f"API sample {n4}")

    # Y05
    bad = []
    NP = T("atlas_niche_provenance")
    for g, D in I.groupby("atlas_group"):
        P = NP[NP["atlas_group"] == g]
        nd = os.path.join(root, P["niches_run"].iat[0])
        nbp = pd.read_csv(os.path.join(nd, "niche_by_patient.tsv"), sep="\t").set_index("niche")
        if set(P["niche"]) != set(nbp.index):
            bad.append(f"{g}: niches {sorted(P['niche'])} vs niche_by_patient {sorted(nbp.index)}")
        for r in P.itertuples():
            if int(nbp.loc[r.niche].sum()) != r.units:
                bad.append(f"{g} niche {r.niche}: units differ")
            exp = r.k_rule.startswith("fallback") or r.top_patient_share >= 0.9 or r.patients_in_group == 1
            if bool(r.provisional) != exp:
                bad.append(f"{g} niche {r.niche}: provisional {r.provisional} vs rule {exp}")
        if set(D["niche_K"].dropna().astype(int)) != set(P["K"]):
            bad.append(f"{g}: K differs")
        m = D["niche_uid"].notna()
        if not same(D.loc[m, "niche_provisional"], D.loc[m, "niche_uid"].map(NP.set_index("niche_uid")["provisional"])).all():
            bad.append(f"{g}: index provisional flags != table")
    R.add("Y05", "niche provenance / stability table = niches runs; provisional rule reproduced", "ALL", "all", len(NP), bad)

    # Y06
    bad = []
    BD = T("atlas_boundary_definitions")
    for r in BD.itertuples():
        D = I[I["atlas_group"] == r.atlas_group]
        if int(pd.to_numeric(D[r.column], errors="coerce").notna().sum()) != r.observations_with_distance:
            bad.append(f"{r.atlas_group} {r.boundary}: distance count differs")
    if BD["histology_verified"].astype(str).str.lower().eq("true").any():
        bad.append("a boundary is marked histology-verified")
    CV = T("atlas_b2_coverage")
    for r in CV.itertuples():
        D = I[I["atlas_group"] == r.atlas_group]
        X = D if r.level == "observation" else D.drop_duplicates("unit_key")
        if r.total != len(X) or r.with_derived_niche != int(X["has_niche"].astype(bool).sum()) or r.with_tni_distance != int(X["has_boundary_tni"].astype(bool).sum()):
            bad.append(f"{r.atlas_group} {r.level}: coverage counts differ")
    bcols = ["tmo_signed_distance_um", "tni_signed_distance_um", "nni_boundary_distance_um", "distance_to_tissue_edge_um", "niche"]
    multi = I[I.duplicated("unit_key", keep=False)]
    nun = multi.groupby("unit_key")[bcols].nunique(dropna=False)
    if (nun > 1).any(axis=1).any():
        bad.append(f"{int((nun > 1).any(axis=1).sum())} multi-observation units with differing environment values")
    R.add("Y06", "B2 boundary definitions and coverage = index; shared environment per unit", "ALL", "all", len(I), bad,
          f"{multi['unit_key'].nunique()} multi-observation units checked")

    # Y07
    bad = []
    SP = T("sptcr_composition_missing_spots")
    g8u = I[g8 & ~I["has_composition"].astype(bool)]
    miss = set(g8u["unit_key"]) - set(SP["unit_key"])
    if miss:
        bad.append(f"{len(miss)} GSE238071 TCR units without composition not in the spot table")
    if SP["classification"].isna().any():
        bad.append("unclassified spots")
    if int(SP.loc[SP["tcr_positive"].astype(bool), "n_tcr_obs"].sum()) != len(g8u):
        bad.append(f"spot table TCR observations {int(SP.loc[SP['tcr_positive'].astype(bool), 'n_tcr_obs'].sum())} vs index {len(g8u)}")
    if I.loc[g8 & ~I["has_composition"].astype(bool), "composition_missing_reason"].isna().any():
        bad.append("composition_missing_reason missing")
    PC = T("sptcr_preprocessLD_port_check")
    secs = set(I.loc[g8, "section"]) - {"UKF260_T"}
    if set(PC["section"]) != secs:
        bad.append(f"port check sections {sorted(set(PC['section']))} vs {sorted(secs)} (UKF260 has no GEO file)")
    R.add("Y07", "SPTCR missing composition classified per spot; UMI reconciliation per section", "GSE238071", "all", len(SP), bad,
          json.dumps(SP["classification"].value_counts().to_dict()))

    # Y08
    bad = []
    if list(B["obs_id"]) != list(I["obs_id"]):
        bad.append("obs_id order / set differs from the base release")
    changed = []
    for c in B.columns:
        if not same(B[c], I[c]).all():
            changed.append(c)
    extra = sorted(set(changed) - set(cfg["columns_changed_allowed"]))
    if extra:
        bad.append(f"base columns changed outside the allowed list: {extra}")
    if int((~I["in_atlas_v1"].astype(bool)).sum()) != 13901:
        bad.append("v2-added row count != 13,901")
    R.add("Y08", "base -> v2.1: same observations; only the listed v2 annotation columns changed", "ALL", "all", len(I), bad,
          f"changed: {changed}")

    # Y09
    bad = []
    SS = T("atlas_shell_coverage_summary"); SC = T("atlas_shell_coverage")
    U = I.drop_duplicates("unit_key")
    for r in SS.itertuples():
        D = U[(U["atlas_group"] == r.atlas_group) & (U["in_atlas_v1"].astype(bool) == (r.rows_from == "v1"))]
        if r.units != len(D) or r.units_with_shell_physical != int(D["has_shell_physical"].sum()) or r.units_with_shell_graph != int(D["has_shell_graph"].sum()):
            bad.append(f"{r.atlas_group} {r.rows_from}: shell availability differs")
    need = {(g, s) for g in I["atlas_group"].unique() for s in ("physical", "graph")}
    have = set(zip(SC["atlas_group"], SC["scheme"]))
    if need - have:
        bad.append(f"shell coverage missing for {sorted(need - have)}")
    R.add("Y09", "shell coverage tables = index availability; every group x scheme", "ALL", "all", len(SS), bad,
          f"units without any shell: {int(SS['units_without_any_shell'].sum())}; empty shell rows {int(SC['empty_shells'].sum())}")

    # Y10
    bad = []
    HB = T("atlas_b2_historical"); S = T("atlas_sources")
    for r in HB.itertuples():
        if r.v2_added_rows_eligible != 0:
            bad.append(f"{r.atlas_group}: v2-added rows eligible for historical B2")
        if r.b2_run not in set(S.loc[(S["atlas_group"] == r.atlas_group) & (S["component"] == "b2"), "run"]):
            bad.append(f"{r.atlas_group}: B2 run differs from atlas_sources")
    R.add("Y10", "historical inferential B2 kept with its reference population; v2-added rows not eligible", "ALL", "all", len(HB), bad)

    C = pd.DataFrame(R.rows); F = pd.DataFrame(R.fail, columns=["check_id", "group", "item"])
    C.to_csv(os.path.join(a.out, "validation_checks.tsv"), sep="\t", index=False)
    F.to_csv(os.path.join(a.out, "failures.tsv"), sep="\t", index=False)
    with open(os.path.join(a.out, "validation_report.md"), "w") as f:
        f.write("# Atlas v2.1 patch checks (technical, not biological)\n\n| " + " | ".join(C.columns) + " |\n|" + "---|" * len(C.columns) + "\n")
        for r in C.itertuples(index=False):
            f.write("| " + " | ".join(str(v).replace("|", "/") for v in r) + " |\n")
    print(C[["check_id", "group", "items", "failures", "status"]].to_string(index=False))
    sys.exit(1 if (C["status"] == "FAIL").any() else 0)


if __name__ == "__main__":
    main()
