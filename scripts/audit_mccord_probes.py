#!/usr/bin/env python3
"""Probe-level comparison of our McCord Fig. S10 reproduction with the published source data.

The published source data (McCord et al. 2026, Supplementary Table 3, sheet "Fig. S10") list, per
patient and for matched / mismatched probes, one value per probe: panel E = relative enrichment in
the T cell cluster (RE), panel F = a second per-probe value (compared here with our T-vs-non-T fold).
Probe names are not given, so probes are matched by value: each published (patient, kind) column
is paired with our probes of the same patient and kind by optimal assignment on |RE difference|
(Hungarian), and a pair counts as an exact match when |dRE| < --tol. Unpaired published values =
probes the paper plots that we do not detect (or vice versa).

Output: a per-probe table (our probe, our RE, matched published RE, difference, status) and a
per-patient summary. Nothing is recomputed from raw data here.
"""
import argparse

import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment


def published(xlsx):
    d = pd.read_excel(xlsx, "Fig. S10", header=None)
    out = []
    for panel, row_hdr, row_kind in (("E", 3, 2), ("F", 56, 55)):
        kind_row = d.iloc[row_kind]
        kinds, k = [], None
        for j in range(d.shape[1]):
            v = kind_row.iloc[j]
            if isinstance(v, str) and v.strip() in ("Match", "Mismatch"):
                k = "matched" if v.strip() == "Match" else "mismatched"
            kinds.append(k)
        end = 52 if panel == "E" else 106
        for j in range(d.shape[1]):
            h = d.iloc[row_hdr, j]
            if not (isinstance(h, str) and h.startswith("Patient")):
                continue
            vals = pd.to_numeric(d.iloc[row_hdr + 1:end, j], errors="coerce").dropna().to_numpy()
            for i, v in enumerate(vals):
                out.append(dict(panel=panel, patient=int(h.split()[1]), kind=kinds[j], idx=i, value=float(v)))
    return pd.DataFrame(out)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ours", required=True, help="probe_table.tsv of xenium_probe_validation.py")
    ap.add_argument("--xlsx", required=True, help="McCord Supplementary Table 3")
    ap.add_argument("--out", required=True, help="output prefix")
    ap.add_argument("--tol", type=float, default=1e-3)
    args = ap.parse_args()
    P = published(args.xlsx)
    O = pd.read_csv(args.ours, sep="\t")
    O = O[O["count"] > 0]  # only detected probes have an RE (a plotted point)
    rows, summ = [], []
    for (p, kind), pub in P[P["panel"] == "E"].groupby(["patient", "kind"]):
        pubF = P[(P["panel"] == "F") & (P["patient"] == p) & (P["kind"] == kind)]["value"].to_numpy()
        ours = O[(O["patient"] == p) & (O["kind"] == kind)].reset_index(drop=True)
        a, b = pub["value"].to_numpy(), ours["relative_enrichment"].to_numpy()
        C = np.abs(a[:, None] - b[None, :]) if len(a) and len(b) else np.zeros((len(a), len(b)))
        ri, ci = linear_sum_assignment(C) if C.size else (np.array([], int), np.array([], int))
        used_o = set(ci)
        exact = 0
        for i, j in zip(ri, ci):
            d = abs(a[i] - b[j]); ok = d < args.tol; exact += ok
            rows.append(dict(patient=p, kind=kind, probe=ours.loc[j, "probe"], ours_count=ours.loc[j, "count"],
                             ours_T_count=ours.loc[j, "T_count"], ours_RE=b[j], paper_RE=a[i], abs_diff=d,
                             ours_fold=ours.loc[j, "T_vs_nonT_fold"],
                             paper_panelF=pubF[pub["idx"].to_numpy()[i]] if pub["idx"].to_numpy()[i] < len(pubF) else np.nan,
                             status="exact_RE" if ok else "paired_RE_differs"))
        for j in range(len(b)):
            if j not in used_o:
                rows.append(dict(patient=p, kind=kind, probe=ours.loc[j, "probe"], ours_count=ours.loc[j, "count"],
                                 ours_T_count=ours.loc[j, "T_count"], ours_RE=b[j], paper_RE=np.nan, abs_diff=np.nan,
                                 ours_fold=ours.loc[j, "T_vs_nonT_fold"], paper_panelF=np.nan, status="ours_only"))
        n_pub_unpaired = len(a) - len(ri)
        for i in sorted(set(range(len(a))) - set(ri)):
            rows.append(dict(patient=p, kind=kind, probe="", ours_count=np.nan, ours_T_count=np.nan, ours_RE=np.nan,
                             paper_RE=a[i], abs_diff=np.nan, ours_fold=np.nan, paper_panelF=np.nan, status="paper_only"))
        summ.append(dict(patient=p, kind=kind, paper_probes=len(a), our_probes=len(b), paired=len(ri),
                         exact_RE=int(exact), paper_only=n_pub_unpaired, ours_only=len(b) - len(ri),
                         paper_RE1=int((a == 1).sum()), ours_RE1=int((b == 1).sum())))
    R = pd.DataFrame(rows); S = pd.DataFrame(summ)
    S.loc[len(S)] = ["ALL_matched", "matched"] + [S.loc[S["kind"] == "matched", c].sum() for c in S.columns[2:]]
    R.to_csv(args.out + "_probes.tsv", sep="\t", index=False, float_format="%.6g")
    S.to_csv(args.out + "_summary.tsv", sep="\t", index=False)
    with pd.option_context("display.width", 200):
        print(S.to_string(index=False))
    m = R[(R["kind"] == "matched") & R["paper_panelF"].notna() & R["ours_fold"].notna()]
    if len(m):
        print(f"\npanel F vs our T-vs-non-T fold over paired matched probes: Spearman "
              f"{m['paper_panelF'].corr(m['ours_fold'], method='spearman'):.3f}, median |diff| "
              f"{np.median(np.abs(m['paper_panelF'] - m['ours_fold'])):.3f}")


if __name__ == "__main__":
    main()
