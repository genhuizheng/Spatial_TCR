#!/usr/bin/env python3
"""Runnable retrieval examples on real atlas observations, one block per atlas group (platform / specimen).

For each group: a primary-tier observation (full chain: unit -> Shell 0 -> outer shells -> niche -> B2 -> provenance),
a low-confidence (non-primary) observation, a missing-data case (no niche or no boundary), a unit with several TCR
observations (shared environment), a clonotype query and a section query. Picks are deterministic (seed) and written to
examples/examples_picked.tsv; every printed profile states its layer and expression level.

    python scripts/atlas_examples.py --atlas outputs/atlas/<run> --out outputs/atlas/<run>/examples
"""
import argparse
import json
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from spatial_tcr_atlas import Atlas  # noqa: E402

MARK = ["CD3E", "CD8A", "CD4", "GZMB", "PDCD1", "CXCL13", "MS4A1", "CD68", "EPCAM", "KRT5", "COL1A1", "PTPRC"]


def show(title, obj, fh):
    s = obj.to_string() if isinstance(obj, (pd.DataFrame, pd.Series)) else json.dumps(obj, indent=1, default=str)
    txt = f"\n### {title}\n{s}\n"
    print(txt); fh.write(txt)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--atlas", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--root", default="."); ap.add_argument("--seed", type=int, default=11)
    a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
    A = Atlas(a.atlas, root=os.path.abspath(a.root)); I = A.index; rng = np.random.default_rng(a.seed)
    picks = []
    fh = open(os.path.join(a.out, "examples.txt"), "w", encoding="utf-8")
    for g, D in I.groupby("atlas_group"):
        fh.write(f"\n\n======== {g} ({D['platform'].iat[0]}; unit = {D['measurement_unit'].iat[0]}; {D['expression_level'].iat[0]}) ========\n")
        print(f"\n======== {g} ========")
        full = D[D["tier_primary"].fillna(False) & D["has_niche"].astype(bool) & D["has_shell_physical"].astype(bool)]
        cases = {"primary_full": full, "low_confidence": D[~D["tier_primary"].fillna(False) & D["has_shell_physical"].astype(bool)],
                 "missing_niche": D[~D["has_niche"].astype(bool)], "missing_tni": D[~D["has_boundary_tni"].astype(bool)],
                 "multi_obs_unit": D[D["n_obs_in_unit"] > 1]}
        for case, S in cases.items():
            if not len(S):
                fh.write(f"\n[{case}] none in this group\n"); continue
            o = S.iloc[int(rng.integers(len(S)))]; oid = o["obs_id"]; picks.append(dict(atlas_group=g, case=case, obs_id=oid))
            fh.write(f"\n[{case}] {oid}\n")
            if case == "primary_full":
                env = A.environment(oid, scheme="physical", layer="lognorm", genes=MARK)
                show("observation", env["observation"], fh); show("unit", env["unit"], fh)
                show("Shell 0 (lognorm, unit itself)", env["shell0"], fh)
                show("outer physical shells (lognorm)", env["outer_shells"], fh)
                show("shell meta", env["shell_meta"][["shell", "r_inner_um", "r_outer_um", "n_cells", "coverage", "gene_counts"]], fh)
                show("shell notes / source", dict(notes=env["shell_notes"], source=env["shell_source"]), fh)
                pg = A.shells(oid, scheme="graph", which="outer", max_hop=3, layer="raw", genes=MARK[:4])
                show(f"graph hops 1-3, raw ({pg.expression_level})", pg.matrix, fh)
                show("niche", env["niche"], fh); show("B2", env["b2"], fh); show("provenance", env["provenance"], fh)
                cl = A.clonotype(o["clonotype_id"])
                show(f"clonotype {o['clonotype_id']}: {len(cl)} observations, {cl['unit_key'].nunique()} units",
                     cl[["obs_id", "section", "tier_primary", "niche", "x_um", "y_um"]].head(10), fh)
                sec = A.find(section=o["section"])
                show(f"section {o['section']}: {len(sec)} observations, {sec['unit_key'].nunique()} units, "
                     f"{sec['clonotype_id'].nunique()} clonotypes", sec.groupby("tier_primary", dropna=False).size(), fh)
            elif case == "low_confidence":
                show("tiers", A.provenance(oid), fh)
                p = A.shells(oid, which="shell0", layer="raw", genes=MARK[:6]); show(f"Shell 0 raw: {p.notes}", p.matrix, fh)
            elif case in ("missing_niche", "missing_tni"):
                show("niche()", A.niche(oid), fh); show("b2()", A.b2(oid), fh)
            else:
                u = A.unit_observations(oid)
                show(f"{len(u)} observations on unit {o['unit_key']} (one environment)",
                     u[["obs_id", "chain", "cdr3_aa", "tier_primary", "niche", "shell_physical_shell0_key"]], fh)
    fh.close()
    pd.DataFrame(picks).to_csv(os.path.join(a.out, "examples_picked.tsv"), sep="\t", index=False)
    print(f"{len(picks)} examples -> {a.out}")


if __name__ == "__main__":
    main()
