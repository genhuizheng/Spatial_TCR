#!/usr/bin/env python3
"""Per-observation, per-component availability for a TCR environment table (A / B1 / B2), so downstream use does not rest
on the single complete_A_B1_B2 flag. Reads an existing tcr_environment.parquet (spatial_b2.py or e2_tcr_analyses.py) and the
standardized run it was built from; writes a new folder, never touches the input.

Flags per TCR observation (True / False; the source column used is recorded in availability_rules.tsv):
  has_tcr_assignment   a CDR3 is assigned (chain + cdr3_aa non-empty)
  has_expression       the unit is a row of its section's expression.h5ad
  has_shell_physical   shell-0 key exists in shells_physical.h5ad (A, rings)
  has_shell_graph      shell-0 key exists in shells_graph.h5ad (A, graph hops)
  has_composition      B1 neighbourhood composition present (frac_* not all missing)
  has_niche            B1 niche label present
  has_boundary_nni / has_boundary_tmo / has_boundary_tni   boundary distance present (column family absent -> False)
  has_author_annotation  author cell / spot label present
Composition metadata (metadata/composition_sources.tsv) is stamped on every row.

Outputs: tcr_environment_availability.parquet (identity + tiers + flags + composition metadata), coverage_by_component.tsv
(section x chain x tier: n and fraction per flag), availability_rules.tsv, config.json.
"""
import argparse
import json
import os
import re
import time

import numpy as np
import pandas as pd


def txt(x):
    """str values with missing -> '' (works for categorical / object / string columns)."""
    return x.astype(object).where(x.notna(), "").astype(str)


ID = ["dataset", "patient", "section", "unit_key", "chain", "cdr3_aa", "clonotype_id", "productive", "count", "evidence_tier",
      "specimen_id", "cancer_type", "origin_evidence"]


def obs_names(path):
    import anndata as ad
    return set(ad.read_h5ad(path, backed="r").obs_names)


def shell_keys(path):
    import anndata as ad
    if not os.path.exists(path):
        return None
    o = ad.read_h5ad(path, backed="r").obs
    return set(o.loc[o["shell"] == 0, "focal_key"].astype(str)) if "shell" in o else None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--env", required=True); ap.add_argument("--standard", required=True); ap.add_argument("--dataset", required=True)
    ap.add_argument("--composition", default="metadata/composition_sources.tsv"); ap.add_argument("--out", required=True)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    E = pd.read_parquet(a.env)
    if "dataset" not in E:
        E["dataset"] = a.dataset
    rules = []
    F = pd.DataFrame(index=E.index)
    F["has_tcr_assignment"] = txt(E["cdr3_aa"]).ne("") & txt(E["chain"]).ne("")
    rules.append(dict(flag="has_tcr_assignment", rule="chain and cdr3_aa non-empty"))
    he, hp, hg = np.zeros(len(E), bool), np.zeros(len(E), bool), np.zeros(len(E), bool)
    for s, idx in E.groupby("section").groups.items():
        d = os.path.join(a.standard, str(s))
        uk = E.loc[idx, "unit_key"].astype(str)
        pos = E.index.get_indexer(idx)
        he[pos] = uk.isin(obs_names(os.path.join(d, "expression.h5ad"))).to_numpy()
        for arr, sch in ((hp, "physical"), (hg, "graph")):
            ks = shell_keys(os.path.join(d, f"shells_{sch}.h5ad"))
            arr[pos] = uk.isin(ks).to_numpy() if ks is not None else False
    F["has_expression"] = he; F["has_shell_physical"] = hp; F["has_shell_graph"] = hg
    rules += [dict(flag="has_expression", rule="unit_key in <section>/expression.h5ad obs_names"),
              dict(flag="has_shell_physical", rule="unit_key is a shell-0 focal_key in shells_physical.h5ad"),
              dict(flag="has_shell_graph", rule="unit_key is a shell-0 focal_key in shells_graph.h5ad")]
    fr = [c for c in E.columns if c.startswith("frac_")]
    if not fr:   # Xenium E2 environment tables carry neighbourhood counts (n_cells_r, n_T_r, epi_frac_r) instead of frac_*
        fr = [c for c in ("n_cells_r", "n_T_r", "epi_frac_r") if c in E]
    F["has_composition"] = E[fr].notna().any(axis=1) if fr else False
    rules.append(dict(flag="has_composition", rule=f"any of {fr} non-missing" if fr else "no composition column"))
    F["has_niche"] = E["niche"].notna() if "niche" in E else False
    rules.append(dict(flag="has_niche", rule="niche non-missing" if "niche" in E else "no niche column"))
    for b in ("nni", "tmo", "tni"):
        cols = [c for c in E.columns if re.match(rf"^{b}_.*(distance|region|compartment)", c)]
        F[f"has_boundary_{b}"] = E[cols].notna().any(axis=1) if cols else False
        rules.append(dict(flag=f"has_boundary_{b}", rule=f"any of {cols} non-missing" if cols else f"no {b}_* column"))
    ac = [c for c in ("author_cell_type", "author_structure", "cell_type") if c in E]
    F["has_author_annotation"] = pd.concat([txt(E[c]).ne("") for c in ac], axis=1).any(axis=1) if ac else False
    rules.append(dict(flag="has_author_annotation", rule=f"any of {ac} non-empty"))
    if "complete_A_B1_B2" in E:
        F["complete_A_B1_B2_original"] = E["complete_A_B1_B2"].astype(bool)
    flags = [c for c in F.columns if c.startswith("has_")]
    CM = pd.read_csv(a.composition, sep="\t", comment="#", dtype=str).set_index("dataset")
    meta = CM.loc[a.dataset].to_dict() if a.dataset in CM.index else {}
    tiers = [c for c in E.columns if c.startswith("tier_")]
    O = pd.concat([E[[c for c in ID if c in E]], E[tiers], F], axis=1)
    for k, v in meta.items():
        O[k] = v
    O.to_parquet(os.path.join(a.out, "tcr_environment_availability.parquet"), index=False)
    rows = []
    tlist = ["tier_all"] + [t for t in ("tier_productive", "tier_T", "tier_T_supported") if t in E]
    for t in tlist:
        sel = E[t].astype(bool) if t in E else pd.Series(True, index=E.index)
        for (s, ch), g in O[sel.to_numpy()].groupby(["section", "chain"]):
            r = dict(dataset=a.dataset, section=s, chain=ch, tier=t, n=len(g))
            r.update({f: float(g[f].mean()) for f in flags})
            rows.append(r)
        g = O[sel.to_numpy()]
        r = dict(dataset=a.dataset, section="ALL", chain="ALL", tier=t, n=len(g)); r.update({f: float(g[f].mean()) for f in flags})
        rows.append(r)
    C = pd.DataFrame(rows)
    C.to_csv(os.path.join(a.out, "coverage_by_component.tsv"), sep="\t", index=False, float_format="%.4f")
    pd.DataFrame(rules).to_csv(os.path.join(a.out, "availability_rules.tsv"), sep="\t", index=False)
    json.dump(dict(vars(a), n=len(E), composition=meta, created=time.strftime("%Y-%m-%dT%H:%M:%S")),
              open(os.path.join(a.out, "config.json"), "w"), indent=1)
    with pd.option_context("display.width", 250, "display.max_columns", 30):
        print(C[C["section"] == "ALL"].round(4).to_string(index=False))
    print(f"{a.dataset}: {len(E)} observations -> {a.out}")


if __name__ == "__main__":
    main()
