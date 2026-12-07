#!/usr/bin/env python3
"""E2: B1 robustness across niche settings (read-only; writes --out only). TCR-blind.

Compares niche runs of xenium_niches.py (all on the same cells) with a reference run. Nothing is
tuned to ARI: the tables describe what changes when one setting changes.

--ref        reference niches folder (unified K=8: radius 24 um, fractions, balanced fit)
--variant    name=folder, repeatable (K6, unbalanced, kNN-10, counts, legacy K10, re-run of the reference)
--boundaries a boundaries folder (any run on the same cells) for distance_to_tissue_edge_um

Outputs
  b1_variant_summary.tsv      per variant: K, ARI / NMI vs the reference (all cells; per patient median and
                              min), share of cells in a one-to-one matched niche, LOPO transfer ARI of the
                              variant's own K (median of per-repeat minima and its range when --lopo-reps > 1)
  b1_variant_matching.tsv     per reference niche: best-overlap variant niche, Jaccard, cosine similarity of the
                              mean composition (fractions)
  b1_patient_share.tsv        per run and niche: cells, largest patient share, patients with >= 1% of their cells
                              in the niche, normalised entropy over patients (1 = spread evenly)
  b1_density_edge.tsv         per run and niche: median neighbourhood size (local density), share of cells within
                              50 um of the tissue edge, median distance to the edge
  b1_margin_edge.tsv          reference run: assignment margin by distance-to-edge bin and density quintile
  b1_gene_reproducibility.tsv per run, niche: median / min cross-patient correlation of niche gene deviations
  b1_lopo_by_patient.tsv      per run, K, held-out patient: median and min transfer ARI over repeats
"""
import argparse
import json
import os

import numpy as np
import pandas as pd
from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score


def load(folder):
    n = pd.read_csv(os.path.join(folder, "niches.tsv.gz"), sep="\t", dtype={"unit_key": str}).set_index("unit_key")
    cfg = json.load(open(os.path.join(folder, "config.json")))
    comp = pd.read_csv(os.path.join(folder, "niche_composition.tsv"), sep="\t").set_index("niche")
    return n, cfg, comp


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--variant", action="append", default=[])
    ap.add_argument("--boundaries", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    runs = {"reference": a.ref}
    for v in a.variant:
        k, p = v.split("=", 1)
        runs[k] = p
    N, CFG, COMP = {}, {}, {}
    for k, p in runs.items():
        N[k], CFG[k], COMP[k] = load(p)
    ref = N["reference"]
    keys = ref.index
    sec = ref["section"].to_numpy()
    pat = pd.Series(sec).str.extract(r"^p(\d+)_")[0].to_numpy()
    secs = sorted(set(sec))
    B = pd.concat([pd.read_parquet(os.path.join(a.boundaries, s, "boundaries.parquet"), columns=["unit_key", "distance_to_tissue_edge_um"])
                   for s in secs if os.path.exists(os.path.join(a.boundaries, s, "boundaries.parquet"))]).set_index("unit_key")
    edge = B["distance_to_tissue_edge_um"].reindex(keys).to_numpy(float)
    cf_ref = os.path.join(a.ref, "cell_features.parquet")
    CF = pd.read_parquet(cf_ref).set_index("unit_key").reindex(keys) if os.path.exists(cf_ref) else None

    def frac(comp):
        c = comp.drop(columns=[x for x in ("n_cells",) if x in comp.columns])
        return c.div(c.sum(axis=1), axis=0)
    summ, match, share, dens, rep, lopo = [], [], [], [], [], []
    r = ref["niche"].to_numpy()
    for k in runs:
        v = N[k]["niche"].reindex(keys).to_numpy()
        ok = ~pd.isna(v)
        v = v[ok].astype(int); rr = r[ok]
        K = int(CFG[k].get("K") or len(np.unique(v)))
        ct = pd.crosstab(rr, v)
        # one-to-one matching by overlap (Hungarian on the contingency table)
        from scipy.optimize import linear_sum_assignment
        ri, ci = linear_sum_assignment(-ct.to_numpy())
        matched = ct.to_numpy()[ri, ci].sum() / ct.to_numpy().sum()
        per_p = [adjusted_rand_score(rr[pat[ok] == p], v[pat[ok] == p]) for p in np.unique(pat[ok])]
        ks = pd.read_csv(os.path.join(runs[k], "k_scan.tsv"), sep="\t")
        ksr = ks[ks["K"] == K].iloc[0] if (ks["K"] == K).any() else pd.Series(dtype=float)
        summ.append(dict(run=k, folder=runs[k], K=K, neighbors=CFG[k].get("neighbors"), radius=CFG[k].get("radius"),
                         k_nn=CFG[k].get("k"), composition=CFG[k].get("composition"), fit=CFG[k].get("fit"),
                         label_map=CFG[k].get("label_map"), ari_vs_ref=adjusted_rand_score(rr, v), nmi_vs_ref=normalized_mutual_info_score(rr, v),
                         ari_vs_ref_patient_median=float(np.median(per_p)), ari_vs_ref_patient_min=float(np.min(per_p)),
                         matched_one_to_one_share=float(matched),
                         lopo_ari_mean=ksr.get("lopo_ari_mean", np.nan), lopo_ari_min=ksr.get("lopo_ari_min", np.nan),
                         lopo_ari_min_lo=ksr.get("lopo_ari_min_lo", np.nan), lopo_ari_min_hi=ksr.get("lopo_ari_min_hi", np.nan),
                         lopo_reps=ksr.get("lopo_reps", 1)))
        fr_ref, fr_v = frac(COMP["reference"]), frac(COMP[k])
        cols = [c for c in fr_ref.columns if c in fr_v.columns]
        for i in ct.index:
            j = ct.loc[i].idxmax()
            inter = ct.loc[i, j]
            jac = inter / (ct.loc[i].sum() + ct[j].sum() - inter)
            x, y = fr_ref.loc[i, cols].to_numpy(float), fr_v.loc[j, cols].to_numpy(float) if j in fr_v.index else np.full(len(cols), np.nan)
            match.append(dict(run=k, ref_niche=int(i), best_variant_niche=int(j), jaccard=float(jac),
                              share_of_ref_niche=float(inter / ct.loc[i].sum()),
                              composition_cosine=float(x @ y / (np.linalg.norm(x) * np.linalg.norm(y)))))
        df = pd.DataFrame(dict(niche=v, patient=pat[ok], edge=edge[ok]))
        if k == "reference" and CF is not None:
            df["nb"] = CF["neighbourhood_cells"].to_numpy()[ok]
        else:
            cfk = os.path.join(runs[k], "cell_features.parquet")
            df["nb"] = pd.read_parquet(cfk, columns=["unit_key", "neighbourhood_cells"]).set_index("unit_key")["neighbourhood_cells"] \
                .reindex(keys).to_numpy()[ok] if os.path.exists(cfk) else np.nan
        tot_p = df.groupby("patient").size()
        for n_, g in df.groupby("niche"):
            sp = g.groupby("patient").size()
            prop = (sp / tot_p.reindex(sp.index)).reindex(tot_p.index).fillna(0)
            q = sp / sp.sum()
            share.append(dict(run=k, niche=int(n_), cells=len(g), largest_patient=str(sp.idxmax()), largest_patient_share=float(q.max()),
                              patients_ge1pct=int((prop >= 0.01).sum()), patients=len(tot_p),
                              entropy_norm=float(-(q * np.log(q)).sum() / np.log(len(tot_p)))))
            dens.append(dict(run=k, niche=int(n_), cells=len(g), median_neighbourhood_cells=float(g["nb"].median()),
                             within_50um_of_edge=float((g["edge"] <= 50).mean()), median_edge_distance_um=float(g["edge"].median())))
        gr = os.path.join(runs[k], "niche_gene_reproducibility.tsv")
        if os.path.exists(gr):
            G = pd.read_csv(gr, sep="\t")
            for n_, g in G.groupby("niche"):
                rep.append(dict(run=k, niche=int(n_), patients=len(g), median_r=float(g["pearson_vs_other_patients"].median()),
                                min_r=float(g["pearson_vs_other_patients"].min()),
                                min_patient=str(g.loc[g["pearson_vs_other_patients"].idxmin(), "patient"])))
        lp = os.path.join(runs[k], "lopo_by_patient.tsv")
        if os.path.exists(lp):
            L = pd.read_csv(lp, sep="\t")
            for (K_, p_), g in L.groupby(["K", "held_out_patient"]):
                lopo.append(dict(run=k, K=int(K_), held_out_patient=str(p_), reps=len(g), ari_median=float(g["ari"].median()),
                                 ari_min=float(g["ari"].min()), ari_max=float(g["ari"].max())))
    pd.DataFrame(summ).to_csv(os.path.join(a.out, "b1_variant_summary.tsv"), sep="\t", index=False, float_format="%.4f")
    pd.DataFrame(match).to_csv(os.path.join(a.out, "b1_variant_matching.tsv"), sep="\t", index=False, float_format="%.4f")
    pd.DataFrame(share).to_csv(os.path.join(a.out, "b1_patient_share.tsv"), sep="\t", index=False, float_format="%.4f")
    pd.DataFrame(dens).to_csv(os.path.join(a.out, "b1_density_edge.tsv"), sep="\t", index=False, float_format="%.4f")
    pd.DataFrame(rep).to_csv(os.path.join(a.out, "b1_gene_reproducibility.tsv"), sep="\t", index=False, float_format="%.4f")
    pd.DataFrame(lopo).to_csv(os.path.join(a.out, "b1_lopo_by_patient.tsv"), sep="\t", index=False, float_format="%.4f")
    if CF is not None:
        M = pd.DataFrame(dict(margin=CF["assignment_margin"].to_numpy(), nb=CF["neighbourhood_cells"].to_numpy(), edge=edge, niche=r))
        M["edge_bin"] = pd.cut(M["edge"], [-1, 25, 50, 100, 200, 1e9], labels=["0-25", "25-50", "50-100", "100-200", ">200"])
        M["density_q"] = pd.qcut(M["nb"].rank(method="first"), 5, labels=False) + 1
        rows = []
        for by in ("edge_bin", "density_q"):
            for b, g in M.groupby(by, observed=True):
                rows.append(dict(by=by, bin=str(b), cells=len(g), median_margin=float(g["margin"].median()),
                                 low_margin_lt_0_1=float((g["margin"] < 0.1).mean()), median_neighbourhood_cells=float(g["nb"].median())))
        pd.DataFrame(rows).to_csv(os.path.join(a.out, "b1_margin_edge.tsv"), sep="\t", index=False, float_format="%.4f")
    print(pd.DataFrame(summ).drop(columns=["folder", "label_map"]).round(3).to_string(index=False))
    print("done ->", a.out)


if __name__ == "__main__":
    main()
