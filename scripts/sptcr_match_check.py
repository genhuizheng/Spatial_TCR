#!/usr/bin/env python3
"""GSE238071 SPTCR-seq: inspect the TCR tables and verify which Dryad Visium section each one belongs to.

All Visium v1 slides share one barcode whitelist, so barcode overlap alone cannot match a TCR table to a section.
The check therefore uses the biology the two libraries share. SPTCR is amplified from the Visium cDNA, so in the
right section the spots carrying TCR molecules should (1) lie inside the tissue mask and (2) carry more T-cell /
TR-constant transcripts in the gene-expression matrix than other spots. Every SPTCR sample is scored against EVERY
Dryad section (not only the one with the same name), so a wrong or ambiguous match is visible.

Inputs (read only): data/raw/GSE238071/*.csv.gz, data/raw/dryad_h70rxwdmj/10XVisium_2.zip.
Per-section files needed later are extracted once to --extract (filtered h5, spatial positions, scale factors and the
authors' per-spot CSVs); the zip is not modified.
Outputs (--out): sptcr_summary.tsv (per sample x locus), match_matrix.tsv (sample x section scores), sections.tsv.
"""
import argparse
import glob
import gzip
import json
import os
import re
import zipfile

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, spearmanr

T_GENES = ["TRAC", "TRBC1", "TRBC2", "CD3E", "CD3D", "CD3G", "CD2", "CD247"]


def extract(zpath, dest):
    os.makedirs(dest, exist_ok=True)
    z = zipfile.ZipFile(zpath)
    secs = {}
    for m in z.infolist():
        n = m.filename
        if n.startswith("__MACOSX") or m.is_dir():
            continue
        g = re.match(r"10XVisium 2/(#UKF[^/]+_ST)/outs/(.+)$", n)
        if not g:
            continue
        sec, rel = g.group(1).lstrip("#"), g.group(2)
        if not (rel == "filtered_feature_bc_matrix.h5" or rel == "metrics_summary.csv" or
                (rel.startswith("spatial/") and rel.endswith((".csv", ".json")))):
            continue
        out = os.path.join(dest, sec, rel)
        secs.setdefault(sec, []).append(rel)
        if os.path.exists(out) and os.path.getsize(out) == m.file_size:
            continue
        os.makedirs(os.path.dirname(out), exist_ok=True)
        with z.open(m) as src, open(out, "wb") as dst:
            while True:
                b = src.read(1 << 22)
                if not b:
                    break
                dst.write(b)
    return secs


def read_positions(d):
    for f, hdr in (("spatial/tissue_positions_list.csv", None), ("spatial/tissue_positions.csv", 0)):
        p = os.path.join(d, f)
        if os.path.exists(p):
            P = pd.read_csv(p, header=hdr)
            if hdr is None:
                P.columns = ["barcode", "in_tissue", "array_row", "array_col", "pxl_row", "pxl_col"]
            else:
                P = P.rename(columns={"barcode": "barcode", "pxl_row_in_fullres": "pxl_row", "pxl_col_in_fullres": "pxl_col"})
            return P.set_index("barcode"), f
    raise FileNotFoundError(d)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sptcr", default="data/raw/GSE238071")
    ap.add_argument("--zip", default="data/raw/dryad_h70rxwdmj/10XVisium_2.zip")
    ap.add_argument("--extract", default="data/extracted/dryad_h70rxwdmj_visium")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    import scanpy as sc
    os.makedirs(a.out, exist_ok=True)
    secs = extract(a.zip, a.extract)
    print(f"{len(secs)} Visium sections in the Dryad zip")
    # gene-expression side: per section, in-tissue spots and the T-transcript score
    G, rows = {}, []
    for sec in sorted(secs):
        d = os.path.join(a.extract, sec)
        h5 = os.path.join(d, "filtered_feature_bc_matrix.h5")
        if not os.path.exists(h5):
            rows.append(dict(section=sec, status="no filtered h5")); continue
        A = sc.read_10x_h5(h5); A.var_names_make_unique()
        P, pf = read_positions(d)
        tg = [g for g in T_GENES if g in A.var_names]
        t = np.asarray(A[:, tg].X.sum(1)).ravel()
        tot = np.asarray(A.X.sum(1)).ravel()
        s = pd.DataFrame({"T_counts": t, "total": tot}, index=A.obs_names)
        s["in_tissue"] = P.reindex(s.index)["in_tissue"].fillna(0).astype(int)
        G[sec] = (s, P)
        rows.append(dict(section=sec, status="ok", positions_file=pf, spots_matrix=A.n_obs, spots_in_tissue_positions=int(P["in_tissue"].sum()),
                         matrix_spots_in_tissue=int(s["in_tissue"].sum()), genes=A.n_vars, T_genes_found=",".join(tg),
                         spots_T_ge1=int((t >= 1).sum()), median_counts=float(np.median(tot)),
                         author_csvs=";".join(r for r in secs[sec] if r.endswith(".csv") and "tissue_positions" not in r)))
    S = pd.DataFrame(rows); S.to_csv(os.path.join(a.out, "sections.tsv"), sep="\t", index=False)
    print(S[["section", "status", "spots_matrix", "matrix_spots_in_tissue", "spots_T_ge1"]].to_string(index=False))
    # TCR side
    summ, M = [], []
    for f in sorted(glob.glob(os.path.join(a.sptcr, "*.csv.gz"))):
        name = os.path.basename(f).split("_")[1]
        gsm = os.path.basename(f).split("_")[0]
        if os.path.getsize(f) == 0:
            summ.append(dict(sample=name, gsm=gsm, status="empty file on GEO (0 bytes)")); continue
        with gzip.open(f, "rt") as fh:
            T = pd.read_csv(fh, low_memory=False)
        T["has_cdr3"] = T["CDR3_aa"].notna()
        for loc, g in T.groupby("Locus"):
            summ.append(dict(sample=name, gsm=gsm, status="ok", locus=loc, rows=len(g), rows_with_cdr3=int(g["has_cdr3"].sum()),
                             barcodes=g["barcode"].nunique(), expression_sum=float(g["expression"].sum()),
                             expression_median=float(g["expression"].median()), cdr3_aa_unique=g["CDR3_aa"].nunique(),
                             v_identity_median=float(pd.to_numeric(g["v_identity"], errors="coerce").median())))
        tr = T[T["Locus"].isin(["TRA", "TRB"]) & T["has_cdr3"]]
        per = tr.groupby("barcode")["expression"].sum()
        name_sec = f"{name}_T_ST"
        for sec, (s, P) in G.items():
            inP = per.index.isin(P.index)
            it = s.index[s["in_tissue"] == 1]
            v = per.reindex(it).fillna(0)
            pos = v > 0
            rho = spearmanr(v, s.loc[it, "T_counts"])[0] if pos.sum() > 2 else np.nan
            tp, tn = s.loc[it[pos.to_numpy()], "T_counts"], s.loc[it[~pos.to_numpy()], "T_counts"]
            auc = (mannwhitneyu(tp, tn).statistic / (len(tp) * len(tn))) if len(tp) and len(tn) else np.nan
            M.append(dict(sample=name, section=sec, same_name=sec == name_sec, tcr_barcodes=len(per),
                          frac_barcodes_on_slide=float(inP.mean()),
                          frac_tcr_umi_in_tissue=float(per[per.index.isin(it)].sum() / per.sum()),
                          tcr_spots_in_tissue=int(pos.sum()), spearman_tcr_vs_T_counts=rho, auc_T_counts_tcr_vs_other=auc))
    pd.DataFrame(summ).to_csv(os.path.join(a.out, "sptcr_summary.tsv"), sep="\t", index=False)
    M = pd.DataFrame(M); M.to_csv(os.path.join(a.out, "match_matrix.tsv"), sep="\t", index=False)
    print(pd.DataFrame(summ).to_string(index=False))
    with pd.option_context("display.width", 220):
        for s_, g in M.groupby("sample"):
            g = g.sort_values("auc_T_counts_tcr_vs_other", ascending=False)
            print(f"== {s_}: top sections by AUC (T transcripts in TCR spots vs other in-tissue spots)")
            print(g.head(4).to_string(index=False))
            same = g[g["same_name"]]
            print("   same-name section rank:", (list(g["section"]).index(same["section"].iat[0]) + 1) if len(same) else "none")
    json.dump(dict(vars(a), t_genes=T_GENES), open(os.path.join(a.out, "config.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
