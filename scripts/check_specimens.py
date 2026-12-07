#!/usr/bin/env python3
"""Specimen identity and pooling check, required before B1 and B2 (dataset_b1.slurm / dataset_b2.slurm stop if it fails).

Written after the SCP1348 first run, where four renal-cell-carcinoma pucks were labelled as a second melanoma patient
(identity inferred from TRB sharing) and pooled with melanoma in B1 / B2. Numerical validators passed; nothing checked the
biological identity. This check does, for every section of a standardized run that the analysis will use:

  provenance   C1 a row in metadata/specimens.tsv (dataset, section); C2 required fields filled ("not_reported" is allowed,
               blank is not); C3 patient_id_source is author / repository metadata, not inferred
  consistency  C4 obs `patient` and manifest patient == specimens patient_id; C5 obs specimen_id / cancer_type (when present)
               == specimens
  pooling      C6 at most one cancer_type among the sections, unless --allow-pool "<reason>" (the reason is recorded);
               pooled specimens / patients are listed
  plausibility C7 marker panels (metadata/specimen_marker_panels.tsv), CP10k over all units of each section:
               FAIL if a section's declared panel scores < --min-ratio x the highest score of that panel among the sections
               declared the same cancer (would have flagged the RCC pucks: melanoma panel 0.5-0.8 vs 82.6 on Tumor beads);
               WARN if another cancer panel scores higher than the declared one (normal tissue can cause this)

Open flags (--review, metadata/specimen_review_flags.tsv) turn a listed C7 FAIL into REVIEW: reported, not blocking,
never a relabel. C1-C6 failures cannot be waived this way.

Outputs (--out): specimen_check.tsv (section, check, status, detail), marker_scores.tsv, specimen_check.json (PASS / FAIL).
Exit 1 on FAIL.
"""
import argparse
import json
import os
import sys
import time

import numpy as np
import pandas as pd

REQ = ["accession", "author_sample_id", "section_or_puck", "patient_id", "patient_id_source", "specimen_id", "cancer_type",
       "tissue_role", "anatomical_site", "treatment_status", "metadata_source", "evidence"]


def panel_scores(path, panels):
    import anndata as ad
    A = ad.read_h5ad(path)
    names = pd.Index(A.var["feature_name"].astype(str) if "feature_name" in A.var else A.var_names.astype(str))
    X = A.X.tocsc() if hasattr(A.X, "tocsc") else A.X
    tot = float(X.sum())
    out = {}
    for p, genes in panels.items():
        idx = [i for i, g in enumerate(names) if g in genes]
        out[p] = (float(X[:, idx].sum()) / tot * 1e4 if len(idx) >= 2 and tot > 0 else np.nan, len(idx))
    return out, A.obs


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--standard", required=True); ap.add_argument("--dataset", required=True)
    ap.add_argument("--samples", default=None, help="comma list of sections the analysis will use (default: all in --standard)")
    ap.add_argument("--specimens", default="metadata/specimens.tsv")
    ap.add_argument("--panels", default="metadata/specimen_marker_panels.tsv")
    ap.add_argument("--allow-pool", default="", help="reason for pooling more than one cancer_type (recorded); empty = refuse")
    ap.add_argument("--min-ratio", type=float, default=0.1)
    ap.add_argument("--review", default="metadata/specimen_review_flags.tsv",
                    help="open plausibility flags; a listed (dataset, section, check) FAIL becomes REVIEW (non-blocking, reported)")
    ap.add_argument("--no-markers", action="store_true", help="skip C7 (recorded as SKIP)")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    SP = pd.read_csv(a.specimens, sep="\t", comment="#", dtype=str).fillna("")
    SP = SP[SP["dataset"] == a.dataset].set_index("section")
    PN = pd.read_csv(a.panels, sep="\t", comment="#", dtype=str)
    panels = {r["panel"]: set(r["genes"].split(",")) for _, r in PN.iterrows()}
    secs = sorted(d for d in os.listdir(a.standard) if os.path.exists(os.path.join(a.standard, d, "expression.h5ad")))
    if a.samples:
        want = a.samples.split(","); miss = sorted(set(want) - set(secs))
        if miss:
            sys.exit(f"requested sections not in {a.standard}: {miss}")
        secs = [s for s in secs if s in want]
    R, M = [], []
    add = lambda s, c, st, d: R.append(dict(section=s, check=c, status=st, detail=d))
    for s in secs:
        if s not in SP.index:
            add(s, "C1_row", "FAIL", f"no ({a.dataset}, {s}) row in {a.specimens}"); continue
        add(s, "C1_row", "PASS", "")
        sp = SP.loc[s]
        blank = [c for c in REQ if not str(sp.get(c, "")).strip()]
        add(s, "C2_required_fields", "FAIL" if blank else "PASS", ",".join(blank))
        inf = "infer" in sp["patient_id_source"].lower()
        add(s, "C3_patient_source", "FAIL" if inf else "PASS", sp["patient_id_source"])
        man = json.load(open(os.path.join(a.standard, s, "manifest.json")))
        if a.no_markers:
            import anndata as ad
            obs = ad.read_h5ad(os.path.join(a.standard, s, "expression.h5ad"), backed="r").obs; sc = {}
        else:
            sc, obs = panel_scores(os.path.join(a.standard, s, "expression.h5ad"), panels)
        op = sorted(set(obs["patient"].astype(str))) if "patient" in obs else []
        mp = str(man.get("patient", ""))
        ok = op == [sp["patient_id"]] and mp == sp["patient_id"]
        add(s, "C4_patient_match", "PASS" if ok else "FAIL", f"obs {op}, manifest {mp}, specimens {sp['patient_id']}")
        bad = [c for c in ("specimen_id", "cancer_type") if c in obs and sorted(set(obs[c].astype(str))) != [sp[c]]]
        if not any(c in obs for c in ("specimen_id", "cancer_type")):
            add(s, "C5_obs_specimen_fields", "SKIP", "obs has no specimen columns (converter predates the check)")
        else:
            add(s, "C5_obs_specimen_fields", "FAIL" if bad else "PASS", ",".join(bad))
        for p, (v, n) in sc.items():
            M.append(dict(section=s, declared_panel=sp["marker_panel"], cancer_type=sp["cancer_type"], panel=p, genes_present=n, cp10k=v))
    have = [s for s in secs if s in SP.index]
    ct = sorted(set(SP.loc[have, "cancer_type"])) if have else []
    pool_detail = (f"cancer types {ct}; specimens {sorted(set(SP.loc[have, 'specimen_id']))}; "
                   f"patients {sorted(set(SP.loc[have, 'patient_id']))}")
    if len(ct) > 1:
        add("*", "C6_pooling", "WARN" if a.allow_pool else "FAIL",
            (f"pooled by declaration: {a.allow_pool}; " if a.allow_pool else "more than one cancer_type; refuse (use --samples or --allow-pool)") + "; " + pool_detail)
    else:
        add("*", "C6_pooling", "PASS", pool_detail)
    MS = pd.DataFrame(M)
    MS.to_csv(os.path.join(a.out, "marker_scores.tsv"), sep="\t", index=False, float_format="%.4g")
    if a.no_markers or MS.empty:
        add("*", "C7_markers", "SKIP", "--no-markers" if a.no_markers else "no panel scores")
    else:
        own = MS[MS["panel"] == MS["declared_panel"]].copy()
        for s in secs:
            if s not in SP.index:
                continue
            o = own[own["section"] == s]
            if o.empty or not np.isfinite(o["cp10k"].iloc[0]):
                add(s, "C7_markers", "SKIP", f"declared panel {SP.at[s, 'marker_panel']} has < 2 genes in the feature set"); continue
            v = float(o["cp10k"].iloc[0])
            same = own[(own["cancer_type"] == SP.at[s, "cancer_type"])]["cp10k"]
            mx = float(np.nanmax(same))
            st = "FAIL" if v < a.min_ratio * mx else "PASS"
            add(s, "C7_markers_consistency", st, f"{SP.at[s, 'marker_panel']} {v:.3g} vs max {mx:.3g} among sections declared "
                                                 f"'{SP.at[s, 'cancer_type']}' (min ratio {a.min_ratio})")
            oth = MS[(MS["section"] == s) & (MS["panel"] != MS["declared_panel"])].dropna(subset=["cp10k"])
            hi = oth[oth["cp10k"] > v]
            add(s, "C7_markers_dominance", "WARN" if len(hi) else "PASS",
                ";".join(f"{r.panel} {r.cp10k:.3g}" for r in hi.itertuples()) + (f" > declared {v:.3g}" if len(hi) else ""))
    RT = pd.DataFrame(R)
    if a.review and os.path.exists(a.review):
        RV = pd.read_csv(a.review, sep="	", comment="#", dtype=str).fillna("")
        RV = RV[RV["dataset"] == a.dataset]
        key = set(zip(RV["section"], RV["check"]))
        hit = RT.apply(lambda r: r["status"] == "FAIL" and r["check"].startswith("C7") and (r["section"], r["check"]) in key, axis=1)
        RT.loc[hit, "status"] = "REVIEW"
        RT.loc[hit, "detail"] = RT.loc[hit, "detail"] + " [open flag in " + a.review + "]"
    RT.to_csv(os.path.join(a.out, "specimen_check.tsv"), sep="\t", index=False)
    verdict = "FAIL" if (RT["status"] == "FAIL").any() else "PASS"
    json.dump(dict(verdict=verdict, dataset=a.dataset, standard=a.standard, sections=secs, allow_pool=a.allow_pool,
                   review_flags=RT.loc[RT["status"] == "REVIEW", "section"].tolist(),
                   min_ratio=a.min_ratio, counts=RT["status"].value_counts().to_dict(), created=time.strftime("%Y-%m-%dT%H:%M:%S")),
              open(os.path.join(a.out, "specimen_check.json"), "w"), indent=1)
    with pd.option_context("display.width", 250, "display.max_colwidth", 140):
        print(RT[RT["status"] != "PASS"].to_string(index=False) if (RT["status"] != "PASS").any() else "all checks PASS")
        if not MS.empty:
            print(MS.pivot_table(index="section", columns="panel", values="cp10k").round(3).to_string())
    print(f"specimen check {verdict}: {a.dataset} {len(secs)} sections -> {a.out}")
    sys.exit(1 if verdict == "FAIL" else 0)


if __name__ == "__main__":
    main()
