#!/usr/bin/env python3
"""B2: map TCR observations onto the niche atlas and the boundaries (observation level first).

Inputs
  --standard    standardized sections (tcr_observations.parquet, shells_*.h5ad)
  --niches      xenium_niches.py output (niches.tsv.gz, niche_composition.tsv, niche_genes.tsv)
  --names       hand-checked niche names (niche<TAB>name), optional
  --boundaries  xenium_boundaries.py output (<section>/boundaries.parquet)
Outputs in --out
  b2_observations.parquet/.tsv  one row per valid TCR observation (McCord rule: probe valid for the
                                patient, cell in the T cluster). TCR identity and tier, position,
                                niche (id, name, composition, top genes), niche-niche boundary
                                fields (niche_*), tumour-stroma fields (ts_*), shell keys, and
                                completeness flags has_A / has_B1 / has_B2 / complete.
  b2_clonotypes.tsv             per patient-scoped chain clonotype: observations, sections, cells,
                                niche counts, boundary and tumour-stroma summaries (never merging
                                patients; each observation stays in b2_observations).
  b2_summary.tsv, b2_niche_enrichment.tsv, b2_sensitivity.tsv  (primary vs TRB-only vs strict)
TCR information is joined only here, after the niche atlas was built without it.
"""
import argparse
import os
import time

import numpy as np
import pandas as pd


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--standard", required=True)
    ap.add_argument("--niches", required=True)
    ap.add_argument("--names", default=None)
    ap.add_argument("--boundaries", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    import anndata as ad
    t0 = time.time()
    os.makedirs(args.out, exist_ok=True)
    nic = pd.read_csv(os.path.join(args.niches, "niches.tsv.gz"), sep="\t", dtype={"unit_key": str})
    comp = pd.read_csv(os.path.join(args.niches, "niche_composition.tsv"), sep="\t").set_index("niche")
    genes = pd.read_csv(os.path.join(args.niches, "niche_genes.tsv"), sep="\t")
    top = genes.groupby("niche")["gene"].apply(lambda g: ",".join(list(g)[:10]))
    names = {}
    if args.names:
        nm = pd.read_csv(args.names, sep="\t", comment="#", dtype={"niche": int})
        names = dict(zip(nm["niche"], nm["name"]))
    ctypes = [c for c in comp.columns if c != "n_cells"]
    secs = sorted(d for d in os.listdir(args.standard) if os.path.exists(os.path.join(args.standard, d, "tcr_observations.parquet")))
    obs_rows, all_cells = [], []
    for s in secs:
        T = pd.read_parquet(os.path.join(args.standard, s, "tcr_observations.parquet"))
        bpath = os.path.join(args.boundaries, s, "boundaries.parquet")
        B = pd.read_parquet(bpath) if os.path.exists(bpath) else pd.DataFrame(columns=["unit_key"])
        all_cells.append(B[["unit_key", "section", "niche", "cell_type", "ts_structure", "niche_boundary"]] if len(B) else B)
        if not len(T):
            continue
        V = T[T["tcr_bearing_cell"]].copy()
        if not len(V):
            continue
        shells = {}
        for scheme in ("physical", "graph"):
            f = os.path.join(args.standard, s, f"shells_{scheme}.h5ad")
            shells[scheme] = set(ad.read_h5ad(f, backed="r").obs["focal_key"]) if os.path.exists(f) else set()
        V = V.merge(B.drop(columns=["unit_id", "section", "x_um", "y_um", "cell_type"], errors="ignore"), on="unit_key", how="left")
        V["niche_name"] = V["niche"].map(lambda c: names.get(int(c), f"niche {int(c)}") if pd.notna(c) else "")
        V["nearest_other_niche_name"] = V["nearest_other_niche"].map(
            lambda c: names.get(int(c), f"niche {int(c)}") if pd.notna(c) and c >= 0 else "")
        V["niche_top_genes"] = V["niche"].map(lambda c: top.get(int(c), "") if pd.notna(c) else "")
        for t in ctypes:
            V[f"niche_frac_{t}"] = V["niche"].map(lambda c: comp.loc[int(c), t] if pd.notna(c) else np.nan)
        V["shell_physical_focal_key"] = np.where(V["unit_key"].isin(shells["physical"]), V["unit_key"], "")
        V["shell_graph_focal_key"] = np.where(V["unit_key"].isin(shells["graph"]), V["unit_key"], "")
        V["has_A"] = (V["shell_physical_focal_key"] != "") & (V["shell_graph_focal_key"] != "")
        V["has_B1"] = V["niche"].notna()
        V["has_B2"] = V["niche_boundary_distance_um"].notna() & V["ts_region"].notna()
        V["complete"] = V["has_A"] & V["has_B1"] & V["has_B2"]
        obs_rows.append(V)
    O = pd.concat(obs_rows, ignore_index=True)
    O.to_parquet(os.path.join(args.out, "b2_observations.parquet"), index=False)
    O.to_csv(os.path.join(args.out, "b2_observations.tsv"), sep="\t", index=False, float_format="%.4g")
    C = pd.concat([c for c in all_cells if len(c)], ignore_index=True)

    # clonotype level: patient-scoped chain clonotypes; heterogeneity kept as counts per niche
    def clo(g):
        return pd.Series(dict(
            patient=g["patient"].iat[0], chain=g["chain"].iat[0], cdr3_aa=g["cdr3_aa"].iat[0],
            n_observations=len(g), n_cells=g["unit_key"].nunique(), n_sections=g["section"].nunique(),
            sections=",".join(sorted(g["section"].unique())),
            niche_counts=";".join(f"{k}:{v}" for k, v in g["niche_name"].value_counts().items()),
            n_niches=g["niche"].nunique(), frac_at_niche_boundary=float(g["niche_boundary"].mean()),
            ts_structure_counts=";".join(f"{k}:{v}" for k, v in g["ts_structure"].value_counts().items()),
            median_ts_signed_distance_um=float(g["ts_signed_distance_um"].median()),
            strict=bool(g["probe_strict"].any())))
    CL = O.groupby("clonotype_id").apply(clo).reset_index()
    CL.to_csv(os.path.join(args.out, "b2_clonotypes.tsv"), sep="\t", index=False, float_format="%.4g")

    # summary per section
    cells = O.drop_duplicates("unit_key")
    S = cells.groupby("section").agg(patient=("patient", "first"), tcr_cells=("unit_key", "size"),
                                     complete=("complete", "sum"), at_niche_boundary=("niche_boundary", "sum"),
                                     inside_tumour=("ts_region", lambda r: int((r == "Inside").sum()))).reset_index()
    S.loc[len(S)] = ["ALL", "", S["tcr_cells"].sum(), S["complete"].sum(), S["at_niche_boundary"].sum(), S["inside_tumour"].sum()]
    S["frac_complete"] = S["complete"] / S["tcr_cells"]
    S.to_csv(os.path.join(args.out, "b2_summary.tsv"), sep="\t", index=False, float_format="%.4f")

    # niche distribution of TCR-bearing cells vs all cells and vs all T-cluster cells
    allc = C["niche"].value_counts(normalize=True)
    tcl = C.loc[C["cell_type"] == "T", "niche"].value_counts(normalize=True)
    tcr = cells["niche"].value_counts(normalize=True)
    E = pd.DataFrame({"frac_all_cells": allc, "frac_T_cells": tcl, "frac_TCR_cells": tcr}).fillna(0)
    E["name"] = [names.get(int(i), f"niche {int(i)}") for i in E.index]
    E["TCR_vs_T_ratio"] = E["frac_TCR_cells"] / E["frac_T_cells"].replace(0, np.nan)
    E.index.name = "niche"
    E.to_csv(os.path.join(args.out, "b2_niche_enrichment.tsv"), sep="\t", float_format="%.4f")

    # sensitivity: primary (all valid) vs TRB-only vs strict
    def tier(df, label):
        c = df.drop_duplicates("unit_key")
        d = c["niche"].value_counts(normalize=True)
        return dict(tier=label, observations=len(df), tcr_cells=c["unit_key"].nunique(), patients=c["patient"].nunique(),
                    sections=c["section"].nunique(), clonotypes=df["clonotype_id"].nunique(),
                    frac_at_niche_boundary=float(c["niche_boundary"].mean()),
                    frac_inside_tumour=float((c["ts_region"] == "Inside").mean()),
                    median_ts_signed_distance_um=float(c["ts_signed_distance_um"].median()),
                    niche_distribution=";".join(f"{names.get(int(k), k)}:{v:.3f}" for k, v in d.sort_index().items()))
    Sen = pd.DataFrame([tier(O, "primary (McCord rule)"), tier(O[O["chain"] == "TRB"], "TRB only"),
                        tier(O[O["strict_cell"]], "strict (probe passes within the run)")])
    Sen.to_csv(os.path.join(args.out, "b2_sensitivity.tsv"), sep="\t", index=False, float_format="%.4f")
    with pd.option_context("display.width", 220, "display.max_columns", 20, "display.max_colwidth", 120):
        print(S.to_string(index=False)); print(); print(E.round(3).to_string()); print(); print(Sen.drop(columns=["niche_distribution"]).to_string(index=False))
    print(f"done in {time.time() - t0:.0f} s -> {args.out}")


if __name__ == "__main__":
    main()
