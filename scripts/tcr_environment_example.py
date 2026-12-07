#!/usr/bin/env python3
"""End-to-end retrieval for TCR observations: TCR observation -> spatial unit -> shell-0 expression -> outer-shell
expression -> niche features -> B2 spatial attributes, with checks that every link points at real matrices.

Read-only. For --n observations (one per patient where possible, TRB in an author-T unit first, plus one non-T
observation if present), or for the --obs row numbers of tcr_environment.parquet:
  1. the observation row (identity, tier, origin evidence)
  2. expression.h5ad row of the unit (obs name = unit_key): total counts, top genes
  3. shells_physical.h5ad shell 0 = the expression row (checked, exact), shells 1..3: cells, distance, gene counts, top genes;
     ring 1 re-summed from expression + centroids (checked, exact)
  4. shells_graph.h5ad shell 0 and hop 1
  5. niche, margin, neighbour niches (env table) = niches.tsv.gz / cell_features.parquet (checked)
  6. boundary attributes (env table) = boundaries.parquet (checked)
Writes example_<i>.txt per observation and examples_checks.tsv; exit 1 if any check fails.
"""
import argparse
import json
import os
import sys

import numpy as np
import pandas as pd


def top_genes(row, names, n=8):
    row = np.asarray(row).ravel()
    o = np.argsort(-row)[:n]
    return ", ".join(f"{names[i]}:{row[i]:.0f}" if row[i] >= 1 else f"{names[i]}:{row[i]:.2f}" for i in o if row[i] > 0)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--standard", required=True); ap.add_argument("--b2", required=True, help="spatial_b2.py output folder")
    ap.add_argument("--niches", required=True); ap.add_argument("--boundaries", required=True)
    ap.add_argument("--out", required=True); ap.add_argument("--n", type=int, default=3); ap.add_argument("--obs", default=None)
    a = ap.parse_args()
    import anndata as ad
    os.makedirs(a.out, exist_ok=True)
    E = pd.read_parquet(os.path.join(a.b2, "tcr_environment.parquet"))
    if a.obs:
        pick = [int(x) for x in a.obs.split(",")]
    else:
        main_ = E[(E["chain"] == "TRB") & E["tier_T"] & E["complete_A_B1_B2"]]
        pick = list(main_.groupby("patient").head(1).index[:a.n])
        nt = E[(~E["tier_T"]) & E["complete_A_B1_B2"]]
        if len(nt):
            pick.append(int(nt.index[0]))
    NI = pd.read_csv(os.path.join(a.niches, "niches.tsv.gz"), sep="\t").set_index("unit_key")["niche"]
    CF = pd.read_parquet(os.path.join(a.niches, "cell_features.parquet")).set_index("unit_key")
    checks = []
    for n_, i in enumerate(pick):
        r = E.loc[i]
        sec, key = r["section"], r["unit_key"]
        lines = [f"== example {n_ + 1}: tcr_environment row {i}",
                 f"1. TCR observation: {r['clonotype_id']} chain {r['chain']} CDR3 {r['cdr3_aa']}; assay {r['assay']}; "
                 f"tier_T {r['tier_T']}; origin {r.get('origin_evidence', '')}; pairing: {r['pairing_status']}; "
                 f"co-captured {r.get('paired_chain', '')} {r.get('paired_cdr3_aa', '')}"]
        A = ad.read_h5ad(os.path.join(a.standard, r["expression_file"]), backed="r")
        vi = A.obs_names.get_loc(key)
        ex = np.asarray(A.X[vi].todense()).ravel()
        o = A.obs.iloc[vi]
        names = np.array(A.var_names)
        lines.append(f"2. spatial unit {key} ({o['unit_type']}): x {o['x_um']:.1f} um, y {o['y_um']:.1f} um; {'dominant marker class' if 'comp_T' in o.index else 'author label'} {o['cell_type']} "
                     f"/ {o.get('cell_type_fine', '')}; coarse {o.get('cell_type_coarse', '')}; total counts {int(ex.sum())}; "
                     f"top genes {top_genes(ex, names)}")
        Sp = ad.read_h5ad(os.path.join(a.standard, r["shell_physical_file"]), backed="r")
        so = Sp.obs
        rows = np.where(so["focal_key"].to_numpy() == key)[0]
        sh = so["shell"].to_numpy()[rows]
        s0 = rows[sh == 0][0]
        x0 = np.asarray(Sp.X[s0].todense()).ravel()
        ok0 = np.array_equal(x0.astype(np.int64), ex.astype(np.int64))
        checks.append(dict(example=n_ + 1, row=i, check="physical shell 0 = expression row", ok=ok0))
        lines.append(f"3. physical shells: {len(rows)} rows (shell_key {so.index[s0]}); shell 0 == expression row: {ok0}")
        cfg = json.loads(Sp.uns["shell_definition"]); w = float(cfg["width_um"])
        xy = A.obs[["x_um", "y_um"]].to_numpy(float)
        d = np.linalg.norm(xy - xy[vi], axis=1)
        for s in (1, 2, 3):
            rr = rows[sh == s]
            if not len(rr):
                continue
            xs = np.asarray(Sp.X[rr[0]].todense()).ravel()
            ln = np.asarray(Sp.layers["lognorm"][rr[0]].todense()).ravel() if "lognorm" in Sp.layers else xs
            lines.append(f"   shell {s} ({(s - 1) * w:.1f}-{s * w:.1f} um): {int(so['n_cells'].iat[rr[0]])} units, gene counts "
                         f"{int(xs.sum())}, coverage {so['coverage'].iat[rr[0]]:.2f}; top lognorm {top_genes(ln, names)}")
            if s == 1:
                mem = np.where((np.maximum(np.ceil(d / w - 1e-9), 1) == 1) & (np.arange(len(d)) != vi))[0]
                re = np.asarray(A.X[np.sort(mem)].sum(axis=0)).ravel() if len(mem) else np.zeros_like(xs)
                ok1 = np.array_equal(re.astype(np.int64), xs.astype(np.int64))
                checks.append(dict(example=n_ + 1, row=i, check="ring 1 re-summed from expression", ok=ok1))
                lines.append(f"   ring 1 re-summed from expression + centroids: {ok1}")
        Sg = ad.read_h5ad(os.path.join(a.standard, r["shell_graph_file"]), backed="r")
        go = Sg.obs
        grows = np.where(go["focal_key"].to_numpy() == key)[0]
        g0 = grows[go["shell"].to_numpy()[grows] == 0][0]
        okg = np.array_equal(np.asarray(Sg.X[g0].todense()).ravel().astype(np.int64), ex.astype(np.int64))
        checks.append(dict(example=n_ + 1, row=i, check="graph shell 0 = expression row", ok=okg))
        g1 = grows[go["shell"].to_numpy()[grows] == 1]
        lines.append(f"4. graph shells: {len(grows)} rows; shell 0 == expression: {okg}; hop 1: "
                     f"{int(go['n_cells'].iat[g1[0]]) if len(g1) else 0} units, max distance "
                     f"{go['dist_max_um'].iat[g1[0]] if len(g1) else float('nan'):.1f} um")
        okn = int(NI.get(key, -1)) == int(r["niche"]) if pd.notna(r["niche"]) else False
        okm = np.isclose(CF.loc[key, "assignment_margin"], r["assignment_margin"]) if key in CF.index else False
        checks += [dict(example=n_ + 1, row=i, check="niche = niches.tsv.gz", ok=okn),
                   dict(example=n_ + 1, row=i, check="margin = cell_features", ok=bool(okm))]
        nb = {c.replace("neighbour_niche_frac_", ""): r[c] for c in E.columns if c.startswith("neighbour_niche_frac_") and r[c] > 0}
        fr = {c.replace("frac_", ""): round(float(r[c]), 2) for c in E.columns if c.startswith("frac_") and r[c] > 0}
        lines.append(f"5. niche {int(r['niche'])} {r.get('niche_name', '')} (group {r.get('niche_group', '')}, compartment "
                     f"{r.get('niche_compartment', '')}); margin {r['assignment_margin']:.2f}, second niche {r.get('second_niche', '')}; "
                     f"neighbourhood composition {fr}; neighbour niches {{{', '.join(f'{k}: {v:.2f}' for k, v in nb.items())}}}; "
                     f"checks niche {okn}, margin {bool(okm)}")
        B = pd.read_parquet(os.path.join(a.boundaries, sec, "boundaries.parquet")).set_index("unit_key").loc[key]
        okb = all((pd.isna(B[c]) and pd.isna(r[c])) or B[c] == r[c] for c in ("tmo_region", "tni_compartment", "nni_boundary"))
        checks.append(dict(example=n_ + 1, row=i, check="boundaries = boundaries.parquet", ok=okb))
        lines.append(f"6. B2 attributes: nni boundary {r['nni_boundary']} (distance {r['nni_boundary_distance_um']:.1f} um, "
                     f"adjacent niches {r.get('nni_adjacent', '')}); tumour-mass outline {r['tmo_region']} ({r['tmo_signed_distance_um']:.1f} um); "
                     f"tni {r['tni_compartment']} ({r['tni_signed_distance_um']:.1f} um); tissue edge {r['distance_to_tissue_edge_um']:.1f} um; "
                     f"author structure {r.get('author_structure', '')} (signed distance to author Tumor {r.get('author_tumour_signed_distance_um', np.nan):.1f} um); "
                     f"checks {okb}")
        txt = "\n".join(lines)
        open(os.path.join(a.out, f"example_{n_ + 1}.txt"), "w").write(txt + "\n")
        print(txt, flush=True)
    C = pd.DataFrame(checks)
    C.to_csv(os.path.join(a.out, "examples_checks.tsv"), sep="\t", index=False)
    print(f"checks: {int(C['ok'].sum())}/{len(C)} passed")
    sys.exit(0 if C["ok"].all() else 1)


if __name__ == "__main__":
    main()
