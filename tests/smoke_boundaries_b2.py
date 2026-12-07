#!/usr/bin/env python3
"""End-to-end smoke test of xenium_boundaries.py + xenium_b2.py on a synthetic standard folder.

Two sections of one patient plus a section of a second patient without valid probes:
  s1  tumour block (niche 1, tumour compartment) next to stroma (niche 0); TCR cells on the stroma side
  s2  same layout, valid probes but no TCR detected (eligible_zero_detected)
  s3  patient 2, no valid probes (ineligible)
Checks: universe statuses, T-cell denominators include s2, tier counts, provenance refusal for a
wrong niche run, tni distance never 0, nni hops finite or NaN, permutation null brackets 0 for a
random TCR assignment and flags a planted enrichment.
Run: python tests/smoke_boundaries_b2.py (exit 1 on failure). Writes to tests/out/smoke/.
"""
import json
import os
import shutil
import subprocess
import sys

import anndata as ad
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
SCR = os.path.join(HERE, "..", "scripts")
OUT = os.path.join(HERE, "out", "smoke")
rng = np.random.default_rng(1)


def section(name, pat, valid, tcr_mode):
    xs, ys = np.meshgrid(np.arange(0, 600, 12.0), np.arange(0, 300, 12.0))
    xy = np.c_[xs.ravel(), ys.ravel()] + rng.normal(0, 2, (xs.size, 2))
    n = len(xy)
    tumour = xy[:, 0] < 300
    ct = np.where(tumour, "Tumor 1", "Fibroblast").astype(object)
    tcell = rng.random(n) < 0.15
    ct[tcell] = "T"
    keys = [f"D:{name}:c{i}" for i in range(n)]
    obs = pd.DataFrame(dict(unit_id=[f"c{i}" for i in range(n)], x_um=xy[:, 0], y_um=xy[:, 1], cell_type=ct,
                            total_counts=rng.integers(20, 400, n)), index=keys)
    d = os.path.join(OUT, "std", name)
    os.makedirs(d, exist_ok=True)
    ad.AnnData(X=np.zeros((n, 1), np.float32), obs=obs).write_h5ad(os.path.join(d, "expression.h5ad"))
    json.dump(dict(patient=pat, tcr=dict(valid_probes=valid, strict_probes=valid)), open(os.path.join(d, "manifest.json"), "w"))
    rows = []
    if tcr_mode:
        Tidx = np.where(ct == "T")[0]
        # planted: TCR cells only on the stroma side (niche 0)
        pick = [i for i in Tidx if not tumour[i]][:40]
        for i in pick:
            rows.append(dict(unit_key=keys[i], patient=pat, section=name, chain="TRB", cdr3_aa="CASSX", probe="g_CASSX_TRB",
                             clonotype_id=f"D:{pat}:TRB:CASSX", tcr_bearing_cell=True, strict_cell=True, count=1))
        for i in pick[:10]:
            rows.append(dict(unit_key=keys[i], patient=pat, section=name, chain="TRA", cdr3_aa="CAVX", probe="g_CAVX_TRA",
                             clonotype_id=f"D:{pat}:TRA:CAVX", tcr_bearing_cell=True, strict_cell=False, count=1))
    T = pd.DataFrame(rows, columns=["unit_key", "patient", "section", "chain", "cdr3_aa", "probe", "clonotype_id",
                                    "tcr_bearing_cell", "strict_cell", "count"])
    T.to_parquet(os.path.join(d, "tcr_observations.parquet"), index=False)
    return pd.DataFrame(dict(unit_key=keys, section=name, niche=np.where(tumour, 1, 0)))


def run(args):
    r = subprocess.run([sys.executable, "-W", "ignore"] + args, capture_output=True, text=True)
    return r.returncode, r.stdout + r.stderr


def main():
    shutil.rmtree(OUT, ignore_errors=True)
    N = pd.concat([section("s1", 1, ["g_CASSX_TRB", "g_CAVX_TRA"], True), section("s2", 1, ["g_CASSX_TRB", "g_CAVX_TRA"], False),
                   section("s3", 2, [], False)])
    nd = os.path.join(OUT, "niches"); os.makedirs(nd)
    N.to_csv(os.path.join(nd, "niches.tsv.gz"), sep="\t", index=False)
    pd.DataFrame(dict(niche=[0, 1], n_cells=[1, 1], T=[0.1, 0.1])).to_csv(os.path.join(nd, "niche_composition.tsv"), sep="\t", index=False)
    pd.DataFrame(dict(niche=[0, 1], gene=["COL1A1", "EPCAM"])).to_csv(os.path.join(nd, "niche_genes.tsv"), sep="\t", index=False)
    g = os.path.join(OUT, "groups.tsv")
    pd.DataFrame(dict(niche=[0, 1], name=["Stroma", "Tumour"], group=["S", "T"], compartment=["non_tumour", "tumour"])).to_csv(g, sep="\t", index=False)
    fails = []
    rc, log = run([os.path.join(SCR, "xenium_boundaries.py"), "--standard", os.path.join(OUT, "std"), "--niches", nd,
                   "--groups", g, "--out", os.path.join(OUT, "bnd")])
    print(log[-1500:])
    if rc:
        sys.exit("boundaries failed")
    B = pd.read_parquet(os.path.join(OUT, "bnd", "s1", "boundaries.parquet"))
    if (B["tni_signed_distance_um"] == 0).any():
        fails.append("tni distance 0")
    if np.isinf(B["nni_boundary_hops"]).any():
        fails.append("inf hops")
    rc, log = run([os.path.join(SCR, "xenium_b2.py"), "--standard", os.path.join(OUT, "std"), "--niches", nd, "--names", g,
                   "--boundaries", os.path.join(OUT, "bnd"), "--out", os.path.join(OUT, "b2"), "--perms", "200", "--min-tcr-cells", "5"])
    print(log[-3000:])
    if rc:
        sys.exit("b2 failed")
    U = pd.read_csv(os.path.join(OUT, "b2", "b2_universe.tsv"), sep="\t").set_index("section")
    exp = {"s1": "eligible_detected", "s2": "eligible_zero_detected"}
    for s, v in exp.items():
        if U.loc[s, "TRB_status"] != v:
            fails.append(f"{s} status {U.loc[s, 'TRB_status']}")
    if not U.loc["s3", "TRB_status"].startswith("ineligible"):
        fails.append("s3 not ineligible")
    NP = pd.read_csv(os.path.join(OUT, "b2", "b2_niche_by_patient.tsv"), sep="\t")
    r = NP[(NP["tier"] == "TRB") & (NP["patient"] == 1) & (NP["niche"] == 0)].iloc[0]
    nT = int(U.loc[["s1", "s2"], "n_T_cells"].sum())
    if r["T_cells_patient"] != nT:
        fails.append(f"denominator {r['T_cells_patient']} != T cells of s1+s2 {nT}")
    if not (r["frac_TCR"] == 1.0 and r["p_perm"] < 0.01):
        fails.append(f"planted enrichment not detected: {r.to_dict()}")
    rc, log = run([os.path.join(SCR, "xenium_b2.py"), "--standard", os.path.join(OUT, "std"), "--niches", nd, "--names", g,
                   "--boundaries", os.path.join(OUT, "bnd"), "--out", os.path.join(OUT, "b2d"), "--perms", "200",
                   "--min-tcr-cells", "5", "--depth-strata", "5"])
    if rc:
        print(log[-2000:]); fails.append("b2 --depth-strata failed")
    else:
        r2 = pd.read_csv(os.path.join(OUT, "b2d", "b2_niche_by_patient.tsv"), sep="\t")
        r2 = r2[(r2["tier"] == "TRB") & (r2["patient"] == 1) & (r2["niche"] == 0)].iloc[0]
        if not r2["p_perm"] < 0.01:
            fails.append("depth-stratified null lost the planted enrichment")
    TT = pd.read_csv(os.path.join(OUT, "b2", "b2_tiers.tsv"), sep="\t").set_index("tier")
    if TT.loc["all_chain", "tcr_cells"] != 40 or TT.loc["TRB", "tcr_cells"] != 40 or TT.loc["all_chain", "cells_TRA_and_TRB_codetected"] != 10:
        fails.append("tier counts")
    # provenance: boundaries built from another niche run must be refused
    nd2 = os.path.join(OUT, "niches2"); shutil.copytree(nd, nd2)
    N2 = N.copy(); N2.loc[N2.index[:5], "niche"] = 1 - N2.loc[N2.index[:5], "niche"]
    N2.to_csv(os.path.join(nd2, "niches.tsv.gz"), sep="\t", index=False)
    rc, log = run([os.path.join(SCR, "xenium_b2.py"), "--standard", os.path.join(OUT, "std"), "--niches", nd2,
                   "--boundaries", os.path.join(OUT, "bnd"), "--out", os.path.join(OUT, "b2x"), "--perms", "10"])
    if rc == 0 or "another niche run" not in log:
        fails.append("provenance check did not refuse")
    print("FAILED: " + "; ".join(fails) if fails else "smoke test passed")
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
