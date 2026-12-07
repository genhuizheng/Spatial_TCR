#!/usr/bin/env python3
"""Draft a niche names file (niche, name, group, compartment, evidence) from a xenium_niches.py output, for review.

Rule (the same as the Xenium unified atlas, METHODS 5b): compartment = tumour if the niche's mean Epithelial neighbourhood
fraction > --epi-cut, else non_tumour. Name = the cell types with mean fraction >= 0.15, largest first ("<A>-rich" for one
type >= 0.6, "<A>/<B> mixed" otherwise), plus the top 3 programme genes as evidence. Patients with >= 50% of the niche are
noted. The draft is a starting point: names are checked by hand against composition, genes and the author structural
annotation before use, and the checked file is committed under metadata/.
"""
import argparse

import pandas as pd


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--niches", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--epi-cut", type=float, default=0.5); ap.add_argument("--header", default="")
    ap.add_argument("--tumour-class", default="Epithelial", help="composition column for the compartment rule (Visium: Tumour)")
    a = ap.parse_args()
    C = pd.read_csv(f"{a.niches}/niche_composition.tsv", sep="\t").set_index("niche")
    G = pd.read_csv(f"{a.niches}/niche_genes.tsv", sep="\t")
    P = pd.read_csv(f"{a.niches}/niche_by_patient.tsv", sep="\t").set_index("niche")
    types = [c for c in C.columns if c != "n_cells"]
    rows = []
    for k, r in C.iterrows():
        fr = r[types].sort_values(ascending=False)
        main_ = fr[fr >= 0.15]
        name = f"{fr.index[0]}-rich" if fr.iloc[0] >= 0.6 else "/".join(main_.index[:3]) + " mixed"
        genes = ",".join(G[G["niche"] == k]["gene"].head(3))
        share = P.loc[k] / P.loc[k].sum()
        dom = f"; {share.idxmax()} {share.max():.0%}" if share.max() >= 0.5 else ""
        rows.append(dict(niche=k, name=name, group=fr.index[0], compartment="tumour" if r.get(a.tumour_class, 0) > a.epi_cut else "non_tumour",
                         evidence=", ".join(f"{t} {v:.2f}" for t, v in main_.items()) + f"; genes {genes}{dom}; n {int(r['n_cells'])}"))
    with open(a.out, "w") as fh:
        if a.header:
            fh.write("".join(f"# {l}\n" for l in a.header.split("\\n")))
        fh.write("# DRAFT from niche_names_draft.py (compartment: mean %s fraction > %.2f); review before use\n" % (a.tumour_class, a.epi_cut))
        pd.DataFrame(rows).to_csv(fh, sep="\t", index=False)
    print(pd.DataFrame(rows).to_string(index=False))


if __name__ == "__main__":
    main()
