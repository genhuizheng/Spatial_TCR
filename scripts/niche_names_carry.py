#!/usr/bin/env python3
"""Names file for a re-run of a niche atlas (same dataset, same parameters, corrected input), carried from the previous
reviewed names file by unit overlap. Written for the GSE238071 RGS5 re-run (METHODS §14.10); dataset-agnostic otherwise.

Per new niche n: overlap with every old niche o over the units present in both runs; Jaccard(n, o) = |n & o| / |n | o|.
  carried   if o* = argmax_o Jaccard(n, o) and n = argmax_n' Jaccard(n', o*) (mutual best) and Jaccard >= --min-jaccard:
            name and group of o*; the name keeps its text, the header records the Jaccard
  draft     otherwise: name = "<top class>-rich" (top class >= 0.6) or "<A>/<B> mixed" from niche_composition.tsv, suffix
            " (draft, not reviewed)"; group from --group-map (top class -> group)
compartment, tumour_fraction, top_genes, main_patients are recomputed on the new run with the old file's rule:
  compartment = tumour if the fraction of the niche's units whose obs[--tumour-col] is in --tumour-values exceeds 0.5.
Outputs: --out (names file, same columns as the old one) and --out with .overlap.tsv (new x old Jaccard and shares).
"""
import argparse
import glob
import os

import anndata as ad
import numpy as np
import pandas as pd


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--old-niches", required=True); ap.add_argument("--old-names", required=True)
    ap.add_argument("--new-niches", required=True); ap.add_argument("--standard", required=True)
    ap.add_argument("--out", required=True); ap.add_argument("--min-jaccard", type=float, default=0.8)
    ap.add_argument("--tumour-col", default="author_structure"); ap.add_argument("--tumour-values", default="Tumor")
    ap.add_argument("--group-map", default="Glial_tumour:Glia_tumour,Oligodendrocyte:Brain,Neuron:Brain,Mural:Stroma,"
                                           "Endothelial:Stroma,Myeloid:Immune,T:Immune,B_plasma:Immune")
    ap.add_argument("--header", default="")
    a = ap.parse_args()
    O = pd.read_csv(os.path.join(a.old_niches, "niches.tsv.gz"), sep="\t")
    N = pd.read_csv(os.path.join(a.new_niches, "niches.tsv.gz"), sep="\t")
    key = "unit_key" if "unit_key" in N.columns else N.columns[0]
    on = pd.read_csv(a.old_names, sep="\t", comment="#").set_index("niche")
    J = O[[key, "niche"]].merge(N[[key, "niche"]], on=key, suffixes=("_old", "_new"), how="outer")
    rows = []
    for n in sorted(N["niche"].unique()):
        for o in sorted(O["niche"].unique()):
            a_ = set(N.loc[N["niche"] == n, key]); b_ = set(O.loc[O["niche"] == o, key])
            inter = len(a_ & b_); uni = len(a_ | b_)
            rows.append(dict(new_niche=n, old_niche=o, new_units=len(a_), old_units=len(b_), shared=inter,
                             jaccard=inter / uni if uni else 0.0, share_of_new=inter / len(a_) if a_ else 0.0,
                             share_of_old=inter / len(b_) if b_ else 0.0))
    OV = pd.DataFrame(rows)
    best_old = OV.loc[OV.groupby("new_niche")["jaccard"].idxmax()].set_index("new_niche")
    best_new = OV.loc[OV.groupby("old_niche")["jaccard"].idxmax()].set_index("old_niche")["new_niche"]
    # per-unit tumour label from the standard obs
    lab = []
    for f in sorted(glob.glob(os.path.join(a.standard, "*", "expression.h5ad"))):
        A = ad.read_h5ad(f, backed="r")
        lab.append(pd.Series(A.obs[a.tumour_col].astype(str).to_numpy(), index=A.obs_names.astype(str)))
        A.file.close()
    lab = pd.concat(lab)
    tv = set(a.tumour_values.split(","))
    C = pd.read_csv(os.path.join(a.new_niches, "niche_composition.tsv"), sep="\t").set_index("niche")
    G = pd.read_csv(os.path.join(a.new_niches, "niche_genes.tsv"), sep="\t")
    P = pd.read_csv(os.path.join(a.new_niches, "niche_by_patient.tsv"), sep="\t").set_index("niche")
    gmap = dict(x.split(":") for x in a.group_map.split(","))
    types = [c for c in C.columns if c not in ("n_cells", "n_units")]
    out, notes = [], []
    for n in sorted(N["niche"].unique()):
        b = best_old.loc[n]
        units = N.loc[N["niche"] == n, key].astype(str)
        tf = float(lab.reindex(units).isin(tv).mean())
        fr = C.loc[n, types].astype(float).sort_values(ascending=False)
        pp = (P.loc[n] / P.loc[n].sum()).sort_values(ascending=False)
        mp = ", ".join(f"{k} {v:.0%}" for k, v in pp[pp >= 0.1].items())
        if b["jaccard"] >= a.min_jaccard and best_new.get(b["old_niche"]) == n:
            o = int(b["old_niche"]); name = on.loc[o, "name"]; group = on.loc[o, "group"]
            how = f"carried from old niche {o} (Jaccard {b['jaccard']:.3f}, mutual best)"
        else:
            main_ = fr[fr >= 0.15]
            name = (f"{fr.index[0]}-rich" if fr.iloc[0] >= 0.6 else "/".join(main_.index[:3]) + " mixed") + " (draft, not reviewed)"
            group = gmap.get(fr.index[0], "Other")
            how = f"draft (best old niche {int(b['old_niche'])}, Jaccard {b['jaccard']:.3f})"
        out.append(dict(niche=n, name=name, group=group, compartment="tumour" if tf > 0.5 else "non_tumour",
                        tumour_fraction=round(tf, 2), top_genes=",".join(G[G["niche"] == n]["gene"].head(7)), main_patients=mp))
        notes.append(f"#   niche {n}: {how}; tumour fraction {tf:.2f}")
    with open(a.out, "w") as f:
        f.write(f"# {a.header}\n" if a.header else "")
        f.write(f"# Names carried by scripts/niche_names_carry.py from {a.old_names} (old run {a.old_niches}) to {a.new_niches}:\n")
        f.write("\n".join(notes) + "\n")
        f.write(f"# compartment rule: tumour if > 50% of the niche's units have {a.tumour_col} in {sorted(tv)}\n")
        pd.DataFrame(out).to_csv(f, sep="\t", index=False)
    OV.to_csv(a.out.replace(".tsv", "") + ".overlap.tsv", sep="\t", index=False)
    print(pd.DataFrame(out).to_string(index=False)); print("\n".join(notes))


if __name__ == "__main__":
    main()
