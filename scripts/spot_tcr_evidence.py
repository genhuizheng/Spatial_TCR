#!/usr/bin/env python3
"""TCR evidence tiers and coverage for spot-level spatial TCR (written for GSE238071 SPTCR-seq; reads a standardized run,
writes a new folder, changes nothing in the run). The authors' processed TRB calls stay the source layer; tiers only add
quality metadata. Thresholds are fixed here before any B2 use and are not tuned on B2 results.

Per TRB observation (one per spot x CDR3 aa, from the authors' processed spot_TCR):
  productive          no * / _ in the CDR3 aa (string criterion, ours; not an author flag)
  umi_ge2             count >= 2 = the authors' own preprocessTCR default (min_UMI = 2, heilandd/SPTCR_seq_code Functions.R)
  t_marker_support    the spot has >= 1 UMI of CD3D / CD3E / CD3G / CD2 / CD247 in Visium expression (obs ref_T)
  tr_transcripts      the spot has >= 1 TR transcript in Visium expression (unit_TR_transcripts); reported, not a tier
  v_identity bin      v_identity_min of the source rows (<60, 60-80, 80-90, >=90 %)
  ed1_neighbours, ed1_max_ratio, minor_ed1_variant
                      clonotypes of the same section at edit distance 1 (Levenshtein, CDR3 aa); minor variant = a neighbour
                      with >= 5x the section UMIs (sensitivity flag only; the published clonotype = CDR3 aa stays primary)
  raw_support         the same (spot, CDR3 aa) has a TRB row in the GEO table before the authors' filtering
evidence_tier: E0 nonproductive; E1 productive + UMI>=2 + T-marker spot; E2 productive + UMI>=2, no T marker;
               E3 productive + UMI 1 + T marker; E4 productive + UMI 1, no T marker.
Nested coverage: H0 all -> H1 productive -> H2 + UMI>=2 -> H3 + T-marker spot -> H4 + not a minor ed1 variant.

Outputs: tcr_evidence.parquet (identity + flags + tier), coverage_by_tier.tsv, coverage_nested.tsv, spot_depth_bins.tsv
(spots by total-count decile: fraction with a call / with T markers), spot_correlations.tsv, near_variants_by_count.tsv,
section_quality.tsv (productive, V identity, top V share), raw_vs_processed.tsv, config.json.
"""
import argparse
import json
import os
import time
from collections import defaultdict

import numpy as np
import pandas as pd

RATIO = 5.0


def lev(a, b):
    if abs(len(a) - len(b)) > 1:
        return 2
    prev = list(range(len(b) + 1))
    for i, ca in enumerate(a, 1):
        cur = [i]
        for j, cb in enumerate(b, 1):
            cur.append(min(prev[j] + 1, cur[j - 1] + 1, prev[j - 1] + (ca != cb)))
        prev = cur
    return prev[-1]


def ed1_pairs(seqs):
    """All pairs at Levenshtein distance 1 via shared one-deletion keys (candidates verified exactly)."""
    keys = defaultdict(set)
    for s in seqs:
        keys[s].add(s)
        for i in range(len(s)):
            keys[s[:i] + s[i + 1:]].add(s)
    pairs = set()
    for grp in keys.values():
        if len(grp) > 1:
            g = sorted(grp)
            for i in range(len(g)):
                for j in range(i + 1, len(g)):
                    if (g[i], g[j]) not in pairs and lev(g[i], g[j]) == 1:
                        pairs.add((g[i], g[j]))
    return pairs


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--standard", required=True); ap.add_argument("--dataset", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--samples", default=None)
    a = ap.parse_args()
    import anndata as ad
    os.makedirs(a.out, exist_ok=True)
    secs = sorted(d for d in os.listdir(a.standard) if os.path.exists(os.path.join(a.standard, d, "tcr_observations.parquet")))
    if a.samples:
        secs = [s for s in secs if s in a.samples.split(",")]
    allO, depth, corr, rawv, qual = [], [], [], [], []
    for s in secs:
        d = os.path.join(a.standard, s)
        O = pd.read_parquet(os.path.join(d, "tcr_observations.parquet"))
        O = O[O["chain"] == "TRB"].copy()
        obs = ad.read_h5ad(os.path.join(d, "expression.h5ad"), backed="r").obs
        O["productive"] = O["productive"].astype(bool)
        O["umi_ge2"] = O["count"] >= 2
        O["t_marker_support"] = O["unit_key"].map(obs["ref_T"]).astype(bool)
        O["tr_transcripts"] = O["unit_TR_transcripts"] > 0
        O["v_identity_bin"] = pd.cut(O["v_identity_min"], [-1, 60, 80, 90, 101], right=False,
                                     labels=["<60", "60-80", "80-90", ">=90"]).astype(str)
        cu = O.groupby("cdr3_aa")["count"].sum()
        pairs = ed1_pairs(list(cu.index))
        nb = defaultdict(list)
        for x, y in pairs:
            nb[x].append(y); nb[y].append(x)
        n_nb = {c: len(v) for c, v in nb.items()}
        ratio = {c: max(cu[v] for v in nb[c]) / cu[c] for c in nb}
        O["ed1_neighbours"] = O["cdr3_aa"].map(n_nb).fillna(0).astype(int)
        O["ed1_max_ratio"] = O["cdr3_aa"].map(ratio)
        O["minor_ed1_variant"] = O["ed1_max_ratio"] >= RATIO
        O["section_clonotype_umis"] = O["cdr3_aa"].map(cu)
        rp = os.path.join(d, "tcr_source_raw.parquet")
        if os.path.exists(rp):
            R = pd.read_parquet(rp)
            R = R[(R["Locus"] == "TRB") & R["in_tissue_spot"].astype(bool)]
            cdr = "CDR3_aa" if "CDR3_aa" in R else "cdr3_aa"
            rk = set(zip(R["barcode"].astype(str), R[cdr].astype(str)))
            O["raw_support"] = [(u, c) in rk for u, c in zip(O["unit_id"].astype(str), O["cdr3_aa"].astype(str))]
            Rg = R.groupby(["barcode", cdr])["expression"].max().reset_index()
            ok_ = set(zip(O["unit_id"].astype(str), O["cdr3_aa"].astype(str)))
            Rg["called"] = [(u, c) in ok_ for u, c in zip(Rg["barcode"].astype(str), Rg[cdr].astype(str))]
            Rg["expr_bin"] = pd.cut(Rg["expression"], [0, 1, 2, 4, 9, np.inf], labels=["1", "2", "3-4", "5-9", ">=10"]).astype(str)
            for b, g in Rg.groupby("expr_bin"):
                rawv.append(dict(section=s, raw_expression_bin=b, raw_spot_cdr3_pairs=len(g), called_frac=float(g["called"].mean())))
            rawv.append(dict(section=s, raw_expression_bin="ALL", raw_spot_cdr3_pairs=len(Rg), called_frac=float(Rg["called"].mean())))
            raw_spots = R.groupby("barcode")["expression"].sum()
        else:
            O["raw_support"] = pd.NA; raw_spots = pd.Series(dtype=float)
        p = O["productive"]
        O["evidence_tier"] = np.select([~p, p & O["umi_ge2"] & O["t_marker_support"], p & O["umi_ge2"], p & O["t_marker_support"]],
                                       ["E0_nonproductive", "E1_umi2_Tmarker", "E2_umi2_noTmarker", "E3_umi1_Tmarker"], "E4_umi1_noTmarker")
        allO.append(O)
        # spots: depth, T markers, TRB
        sp = obs[["total_counts", "unit_T_transcripts", "unit_TR_transcripts", "ref_T"]].copy()
        sp["trb_calls"] = O.groupby("unit_key").size().reindex(sp.index).fillna(0)
        sp["trb_umis"] = O.groupby("unit_key")["count"].sum().reindex(sp.index).fillna(0)
        sp["has_call"] = sp["trb_calls"] > 0
        sp["has_call_umi2"] = O[O["umi_ge2"] & p].groupby("unit_key").size().reindex(sp.index).fillna(0) > 0
        sp["depth_decile"] = pd.qcut(sp["total_counts"].rank(method="first"), 10, labels=False) + 1
        for dec, g in sp.groupby("depth_decile"):
            depth.append(dict(section=s, depth_decile=int(dec), spots=len(g), median_total_counts=float(g["total_counts"].median()),
                              frac_trb_call=float(g["has_call"].mean()), frac_trb_call_umi2=float(g["has_call_umi2"].mean()),
                              frac_T_marker=float(g["ref_T"].astype(bool).mean()), frac_TR_transcripts=float((g["unit_TR_transcripts"] > 0).mean()),
                              mean_trb_umis=float(g["trb_umis"].mean())))
        c = sp[["total_counts", "unit_T_transcripts", "unit_TR_transcripts", "trb_umis", "trb_calls"]].corr(method="spearman")
        corr.append(dict(section=s, spots=len(sp), frac_spots_trb_call=float(sp["has_call"].mean()),
                         frac_spots_T_marker=float(sp["ref_T"].astype(bool).mean()),
                         frac_call_spots_with_T_marker=float(sp.loc[sp["has_call"], "ref_T"].astype(bool).mean()),
                         frac_T_marker_spots_with_call=float(sp.loc[sp["ref_T"].astype(bool), "has_call"].mean()) if sp["ref_T"].any() else np.nan,
                         rho_trbumis_totalcounts=c.at["trb_umis", "total_counts"], rho_trbumis_Tmarkers=c.at["trb_umis", "unit_T_transcripts"],
                         rho_trbumis_TRtx=c.at["trb_umis", "unit_TR_transcripts"], rho_Tmarkers_totalcounts=c.at["unit_T_transcripts", "total_counts"]))
        vtop = O["v_gene"].value_counts(normalize=True)
        qual.append(dict(section=s, observations=len(O), productive_frac=float(p.mean()), umi1_frac=float((O["count"] < 2).mean()),
                         median_count=float(O["count"].median()), v_identity_median=float(O["v_identity_min"].median()),
                         v_identity_lt80_frac=float((O["v_identity_min"] < 80).mean()), top_v_gene=vtop.index[0] if len(vtop) else "",
                         top_v_share=float(vtop.iloc[0]) if len(vtop) else np.nan, clonotypes=int(O["cdr3_aa"].nunique()),
                         ed1_pairs=len(pairs), minor_ed1_variant_obs_frac=float(O["minor_ed1_variant"].mean()),
                         raw_support_frac=float(pd.Series(O["raw_support"]).astype(float).mean()) if O["raw_support"].notna().any() else np.nan))
        print(f"{s}: {len(O)} TRB obs; productive {p.mean():.3f}; UMI1 {(O['count'] < 2).mean():.3f}; spots with call "
              f"{sp['has_call'].mean():.3f}, with T marker {sp['ref_T'].astype(bool).mean():.3f}; ed1 pairs {len(pairs)}", flush=True)
    E = pd.concat(allO, ignore_index=True)
    keep = ["dataset", "patient", "section", "unit_id", "unit_key", "chain", "cdr3_aa", "clonotype_id", "count", "source_rows",
            "v_gene", "v_identity_min", "j_identity_min", "valid_min", "productive", "umi_ge2", "t_marker_support", "tr_transcripts",
            "v_identity_bin", "ed1_neighbours", "ed1_max_ratio", "minor_ed1_variant", "section_clonotype_umis", "raw_support",
            "evidence_tier", "author_tcr_class", "unit_T_transcripts", "unit_TR_transcripts", "unit_total_counts"]
    E[[c for c in keep if c in E]].to_parquet(os.path.join(a.out, "tcr_evidence.parquet"), index=False)
    rows = []
    for (s, t), g in list(E.groupby(["section", "evidence_tier"])) + [(("ALL", t), g) for t, g in E.groupby("evidence_tier")]:
        rows.append(dict(section=s, evidence_tier=t, observations=len(g), spots=g["unit_key"].nunique(), clonotypes=g["cdr3_aa"].nunique(),
                         umis=float(g["count"].sum()), frac_of_section_obs=len(g) / (len(E) if s == "ALL" else (E["section"] == s).sum())))
    pd.DataFrame(rows).to_csv(os.path.join(a.out, "coverage_by_tier.tsv"), sep="\t", index=False, float_format="%.4f")
    nested = [("H0_all", pd.Series(True, index=E.index)), ("H1_productive", E["productive"])]
    nested.append(("H2_umi_ge2", nested[-1][1] & E["umi_ge2"]))
    nested.append(("H3_T_marker_spot", nested[-1][1] & E["t_marker_support"]))
    nested.append(("H4_not_minor_ed1_variant", nested[-1][1] & ~E["minor_ed1_variant"]))
    nr = []
    for s, g in list(E.groupby("section")) + [("ALL", E)]:
        for name, m in nested:
            mm = m.loc[g.index]
            gg = g[mm.to_numpy()]
            nr.append(dict(section=s, level=name, observations=len(gg), frac_obs=len(gg) / len(g), spots=gg["unit_key"].nunique(),
                           clonotypes=gg["cdr3_aa"].nunique(), umis=float(gg["count"].sum())))
    pd.DataFrame(nr).to_csv(os.path.join(a.out, "coverage_nested.tsv"), sep="\t", index=False, float_format="%.4f")
    pd.DataFrame(depth).to_csv(os.path.join(a.out, "spot_depth_bins.tsv"), sep="\t", index=False, float_format="%.4f")
    pd.DataFrame(corr).to_csv(os.path.join(a.out, "spot_correlations.tsv"), sep="\t", index=False, float_format="%.4f")
    pd.DataFrame(qual).to_csv(os.path.join(a.out, "section_quality.tsv"), sep="\t", index=False, float_format="%.4f")
    pd.DataFrame(rawv).to_csv(os.path.join(a.out, "raw_vs_processed.tsv"), sep="\t", index=False, float_format="%.4f")
    E["count_bin"] = pd.cut(E["count"], [0, 1, 2, 4, 9, np.inf], labels=["1", "2", "3-4", "5-9", ">=10"]).astype(str)
    nv = E.groupby("count_bin").agg(observations=("cdr3_aa", "size"), with_ed1_neighbour=("ed1_neighbours", lambda v: float((v > 0).mean())),
                                    minor_ed1_variant=("minor_ed1_variant", "mean"), productive=("productive", "mean"),
                                    T_marker_spot=("t_marker_support", "mean")).reset_index()
    nv.to_csv(os.path.join(a.out, "near_variants_by_count.tsv"), sep="\t", index=False, float_format="%.4f")
    json.dump(dict(vars(a), sections=secs, minor_variant_ratio=RATIO, umi_rule="count >= 2 (authors' preprocessTCR min_UMI)",
                   t_marker_rule="obs ref_T (CD3D/E/G + CD2 + CD247 UMIs >= 1)", created=time.strftime("%Y-%m-%dT%H:%M:%S")),
              open(os.path.join(a.out, "config.json"), "w"), indent=1)
    with pd.option_context("display.width", 250, "display.max_columns", 30):
        print(pd.DataFrame(nr).query("section == 'ALL'").round(4).to_string(index=False))
        print(pd.DataFrame(qual).round(3).to_string(index=False))
        print(pd.DataFrame(corr).round(3).to_string(index=False))
        print(nv.round(3).to_string(index=False))
    print(f"done -> {a.out}")


if __name__ == "__main__":
    main()
