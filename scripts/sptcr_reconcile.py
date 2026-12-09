#!/usr/bin/env python3
"""GSE238071 (SPTCR-seq) reconciliation for Atlas v2: (A) spots without composition, (B) processed vs raw TRB UMIs.

Read-only on canonical inputs; writes TSVs to --out (a new folder). No atlas value is changed here.

(A) Composition. The standard converter (sptcr_to_standard.py) sets score_c = mean log1p(CP10k) of the class markers
(metadata/visium_marker_classes_GSE238071.tsv), weight_c = min(score_c / q99_c, 1), comp_c = weight_c / sum(weight). A
spot whose weights sum to 0 gets cell_type "exclude" and comp_c = 0 in the standard obs (0/0 written as 0). B1 assigns no
niche to such spots. Per spot this script reads the expression row and checks: barcode in expression / tissue
positions, raw total counts, counts of every marker gene, scores, B1 niche membership, shells, B2 boundaries, TCR
observations; and classifies the missing composition.

(B) UMIs. Exact port of the authors' code (github.com/heilandd/SPTCR_seq_code, Functions.R; read 2026-12-08):
  preprocessTCR(object, TCRs, minTCRsize=5, maxTCRsize=50, min_UMI=2): barcodes of the SPATA object (= the authors'
      in-tissue spot set), expression >= 2, minTCRsize < nchar(CDR3_aa) < maxTCRsize, no "nan" in V / D / J / CDR3_aa,
      Locus == "TRB"
  preprocessLD(TCRs, min_dist=3): for each unique CDR3_aa c, N(c) = unique CDR3s with stringdist(c, .) (default OSA)
      <= min_dist (and < min_dist as a variant); label = the first longest member of N(c); per barcode, expression =
      sum over the rows whose CDR3 is in N(c). Neighbourhoods overlap, so one raw UMI can be counted in several rows.
The port, applied to the GEO CSV, is compared row by row with the OSF spot_TCR (barcode, CDR3_aa, expression).

(C) Duplicated marker symbols. Both Visium marker converters (sptcr_to_standard.py, visium_to_standard.py) map a marker
symbol to a feature with {symbol: index} over the 10x feature names, so a symbol that names two features (GRCh38-2020-A:
RGS5 = ENSG00000143248 and ENSG00000232995) uses the LAST one. The scores are recomputed with that rule (must reproduce the
stored score_ / comp_ columns) and with the canonical feature (CANONICAL), and the change in composition is reported.
Outputs: sptcr_composition_missing_spots.tsv, sptcr_composition_missing_summary.tsv, sptcr_umi_reconciliation.tsv,
sptcr_umi_examples.tsv, sptcr_preprocessLD_port_check.tsv, visium_duplicate_marker_features.tsv,
visium_composition_dupfix_impact.tsv, visium_composition_dupfix_spots.tsv.gz, config.json.
"""
import argparse
import json
import os
import subprocess
import sys
import time
from collections import Counter, defaultdict

import anndata as ad
import numba
import numpy as np
import pandas as pd
from scipy import sparse

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rds_read import read_rds, to_py  # noqa: E402

STD = "outputs/standard/GSE238071/20261207_111706_1200320"
MARKERS = "metadata/visium_marker_classes_GSE238071.tsv"
SAMPLES = "metadata/gse238071_samples.tsv"
PROC = "data/raw/osf_65y3t/Processed_SPTCR_seq.rds"
HIST = "data/raw/osf_65y3t/Processed_SPTCR_seq_Histology.rds"


# ---------------------------------------------------------------- OSA distance (stringdist default "osa")
@numba.njit(cache=True)
def osa(a, la, b, lb, cut):
    if abs(la - lb) > cut:
        return cut + 1
    d = np.empty((la + 1, lb + 1), np.int32)
    for i in range(la + 1):
        d[i, 0] = i
    for j in range(lb + 1):
        d[0, j] = j
    for i in range(1, la + 1):
        rowmin = 1 << 20
        for j in range(1, lb + 1):
            c = 0 if a[i - 1] == b[j - 1] else 1
            v = min(d[i - 1, j] + 1, d[i, j - 1] + 1, d[i - 1, j - 1] + c)
            if i > 1 and j > 1 and a[i - 1] == b[j - 2] and a[i - 2] == b[j - 1]:
                v = min(v, d[i - 2, j - 2] + 1)
            d[i, j] = v
            if v < rowmin:
                rowmin = v
        if rowmin > cut:
            return cut + 1
    return d[la, lb]


@numba.njit(parallel=True, cache=True)
def neighbours(codes, lens, cut):
    n = len(lens)
    cnt = np.zeros(n, np.int64)
    for i in numba.prange(n):
        k = 0
        for j in range(n):
            if osa(codes[i], lens[i], codes[j], lens[j], cut) <= cut:
                k += 1
        cnt[i] = k
    off = np.zeros(n + 1, np.int64)
    for i in range(n):
        off[i + 1] = off[i] + cnt[i]
    out = np.empty(off[n], np.int32)
    dist = np.empty(off[n], np.int8)
    for i in numba.prange(n):
        k = off[i]
        for j in range(n):
            v = osa(codes[i], lens[i], codes[j], lens[j], cut)
            if v <= cut:
                out[k] = j; dist[k] = v; k += 1
    return off, out, dist


def encode(seqs):
    L = max(len(s) for s in seqs)
    codes = np.zeros((len(seqs), L), np.int32)
    for i, s in enumerate(seqs):
        codes[i, :len(s)] = [ord(ch) for ch in s]
    return codes, np.array([len(s) for s in seqs], np.int64)


def preprocess_tcr(R, spots, min_size=5, max_size=50, min_umi=2):
    """returns the filtered table and the stepwise row / UMI counts"""
    steps = []
    def note(name, D):
        steps.append((name, len(D), float(D["expression"].sum())))
    D = R.copy(); D["barcode"] = D["barcode"].astype(str); note("raw_geo_all_loci", D)
    D = D[D["barcode"].isin(spots)]; note("in_object_spots", D)
    D = D[D["expression"] >= min_umi]; note("expression_ge_2", D)
    nch = D["CDR3_aa"].astype(str).str.len()
    D = D[(nch > min_size) & (nch < max_size)]; note("cdr3_length_6_49", D)
    for c in ("V", "D", "J", "CDR3_aa"):
        D = D[~D[c].astype(str).str.contains("nan")]
    note("no_nan_VDJ_CDR3", D)
    D = D[D["Locus"] == "TRB"]; note("locus_TRB", D)
    return D, steps


def preprocess_ld(D, cut, strict=False):
    """port of preprocessLD; returns DataFrame barcode, CDR3_aa (label), expression, n_members, source c"""
    U = list(dict.fromkeys(D["CDR3_aa"].astype(str)))           # unique(), first-appearance order
    codes, lens = encode(U)
    off, nb, dist = neighbours(codes, lens, cut)
    by = defaultdict(list)
    for b, c, e in zip(D["barcode"], D["CDR3_aa"].astype(str), D["expression"]):
        by[c].append((b, e))
    rows = []
    for i, c in enumerate(U):
        mem = nb[off[i]:off[i + 1]]
        if strict:
            mem = mem[dist[off[i]:off[i + 1]] < cut]
        mem = np.sort(mem)                                        # stringdist order = order of unique()
        lab = U[mem[np.argmax(lens[mem])]]                         # first longest
        acc = defaultdict(float)
        for j in mem:
            for b, e in by[U[j]]:
                acc[b] += e
        for b, e in acc.items():
            rows.append((b, lab, e, len(mem), c))
    return pd.DataFrame(rows, columns=["barcode", "CDR3_aa", "expression", "n_members", "source_cdr3"])


# ---------------------------------------------------------------- (C) duplicated marker symbols (both Visium marker datasets)
VISIUM_MARKER_RUNS = {"GSE238071": (STD, MARKERS),
                      "GSE179572": ("outputs/standard/GSE179572/20261207_102458_1200156", "metadata/visium_marker_classes_GSE179572.tsv")}
CANONICAL = {"RGS5": "ENSG00000143248"}   # HGNC RGS5; the other 10x GRCh38-2020-A feature named RGS5 is ENSG00000232995


def _scores(X, tot, cols_per_class):
    Xc = X.tocsc()
    S = np.zeros((X.shape[0], len(cols_per_class)))
    f = 1e4 / np.maximum(tot, 1)
    for j, idx in enumerate(cols_per_class):
        if len(idx):
            M = Xc[:, idx].toarray().astype(np.float64) * f[:, None]
            S[:, j] = np.log1p(M).mean(axis=1)
    return S


def _comp(S, q99):
    W = np.minimum(S / q99, 1.0); ws = W.sum(axis=1, keepdims=True)
    return np.divide(W, ws, out=np.zeros_like(W), where=ws > 0), ws.ravel()


def dup_marker_impact(out):
    """Re-derive the marker scores with the converter's rule (symbol -> last feature of that name) and with the canonical
    feature for duplicated symbols; report reproduction of the stored scores and the change in composition."""
    feats, impact, spots = [], [], []
    for dsn, (run, mfile) in VISIUM_MARKER_RUNS.items():
        mk = pd.read_csv(mfile, sep="\t", comment="#", dtype=str)
        classes = list(mk["class"])
        secs = sorted(d for d in os.listdir(run) if os.path.exists(os.path.join(run, d, "expression.h5ad")))
        per = {}
        for sec in secs:
            A = ad.read_h5ad(os.path.join(run, sec, "expression.h5ad"))
            X = sparse.csr_matrix(A.X); sym = A.var["feature_name"].astype(str).to_numpy(); fid = A.var["feature_id"].astype(str).to_numpy()
            tot = A.obs["total_counts"].to_numpy(float)
            last = {g: i for i, g in enumerate(sym)}
            dups = sorted(set(pd.Series(sym)[pd.Series(sym).duplicated()]))
            fixed = dict(last); unresolved = []
            for g in dups:
                if g in CANONICAL and CANONICAL[g] in set(fid):
                    fixed[g] = int(np.where(fid == CANONICAL[g])[0][0])
                elif any(g in m.split(",") for m in mk["markers"]):
                    unresolved.append(g)
            cl_last = [[last[g] for g in m.split(",") if g in last] for m in mk["markers"]]
            cl_fix = [[fixed[g] for g in m.split(",") if g in fixed] for m in mk["markers"]]
            per[sec] = dict(S_last=_scores(X, tot, cl_last), S_fix=_scores(X, tot, cl_fix), obs=A.obs, X=X, sym=sym, fid=fid, unresolved=unresolved)
            for g in dups:
                if any(g in m.split(",") for m in mk["markers"]):
                    for i in np.where(sym == g)[0]:
                        col = X[:, i]
                        feats.append(dict(dataset=dsn, section=sec, symbol=g, feature_id=fid[i], feature_index=int(i), counts=float(col.sum()),
                                          spots_with_counts=int(col.getnnz()), used_by_converter=bool(last[g] == i),
                                          canonical=bool(fixed[g] == i), resolved=g not in unresolved))
        q_last = np.quantile(np.vstack([v["S_last"] for v in per.values()]), 0.99, axis=0); q_last = np.where(q_last > 0, q_last, 1.0)
        q_fix = np.quantile(np.vstack([v["S_fix"] for v in per.values()]), 0.99, axis=0); q_fix = np.where(q_fix > 0, q_fix, 1.0)
        for sec, v in per.items():
            o = v["obs"]
            stored_S = o[[f"score_{c}" for c in classes]].to_numpy(float)
            stored_C = o[[f"comp_{c}" for c in classes]].to_numpy(float)
            C_last, ws_last = _comp(v["S_last"], q_last); C_fix, ws_fix = _comp(v["S_fix"], q_fix)
            dom_s = o["cell_type"].astype(str).to_numpy()
            dom_f = np.where(ws_fix > 0, np.array(classes)[C_fix.argmax(axis=1)], "exclude")
            d = np.abs(C_fix - stored_C).max(axis=1)
            impact.append(dict(dataset=dsn, section=sec, spots=len(o), duplicated_marker_symbols=",".join(sorted({f["symbol"] for f in feats if f["dataset"] == dsn})),
                               unresolved=",".join(v["unresolved"]),
                               stored_scores_reproduced_maxdiff=float(np.abs(v["S_last"] - stored_S).max()),
                               stored_comp_reproduced_maxdiff=float(np.abs(C_last - stored_C).max()),
                               spots_comp_changed=int((d > 1e-6).sum()), max_abs_comp_diff=float(d.max()), mean_abs_comp_diff=float(d.mean()),
                               spots_dominant_changed=int((dom_s != dom_f).sum()),
                               spots_gain_composition=int(((dom_s == "exclude") & (dom_f != "exclude")).sum()),
                               spots_lose_composition=int(((dom_s != "exclude") & (dom_f == "exclude")).sum()),
                               q99_last=json.dumps(dict(zip(classes, map(float, q_last)))), q99_fixed=json.dumps(dict(zip(classes, map(float, q_fix))))))
            sel = (d > 1e-6) | (dom_s != dom_f)
            if sel.any():
                Sx = pd.DataFrame(C_fix[sel], columns=[f"comp_fixed_{c}" for c in classes])
                Sx.insert(0, "max_abs_comp_diff", d[sel]); Sx.insert(0, "dominant_fixed", dom_f[sel]); Sx.insert(0, "dominant_stored", dom_s[sel])
                Sx.insert(0, "unit_key", o.index[sel].astype(str)); Sx.insert(0, "section", sec); Sx.insert(0, "dataset", dsn)
                spots.append(Sx)
        print(dsn, "duplicate-marker check done", flush=True)
    pd.DataFrame(feats).to_csv(os.path.join(out, "visium_duplicate_marker_features.tsv"), sep="\t", index=False)
    pd.DataFrame(impact).to_csv(os.path.join(out, "visium_composition_dupfix_impact.tsv"), sep="\t", index=False)
    (pd.concat(spots) if spots else pd.DataFrame()).to_csv(os.path.join(out, "visium_composition_dupfix_spots.tsv.gz"), sep="\t", index=False)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default=".")
    ap.add_argument("--atlas", default="outputs/atlas_v2/20261208_202033_1204959")
    ap.add_argument("--out", required=True)
    ap.add_argument("--sections", default="")
    ap.add_argument("--skip-dupfix", action="store_true")
    ap.add_argument("--standard", default=STD, help="GSE238071 standard run (default: the v1 / v2 canonical run)")
    a = ap.parse_args()
    globals()["STD"] = a.standard
    VISIUM_MARKER_RUNS["GSE238071"] = (a.standard, MARKERS)
    os.chdir(a.root); os.makedirs(a.out, exist_ok=True); t0 = time.time()
    S = pd.read_csv(SAMPLES, sep="\t", comment="#", dtype=str).fillna("")
    if a.sections:
        S = S[S["sample"].isin(a.sections.split(","))]
    mk = pd.read_csv(MARKERS, sep="\t", comment="#", dtype=str)
    marker_genes = sorted({g for m in mk["markers"] for g in m.split(",")})
    src = pd.read_csv(os.path.join(a.atlas, "atlas_sources.tsv"), sep="\t")
    src = src[src["atlas_group"] == "GSE238071"].set_index("component")["run"]
    niches_run, b2_run = src["niches"], src["b2"]
    cols = ["unit_key", "section", "obs_id", "has_composition", "has_niche", "has_expression", "has_shell_physical", "has_shell_graph",
            "has_boundary_nni", "has_boundary_tmo", "has_boundary_tni", "niche", "count", "cdr3_aa"]
    I = pd.read_parquet(os.path.join(a.atlas, "atlas_index.parquet"), columns=None)
    I = I[I["dataset"] == "GSE238071"]
    comp_cols = [c for c in I.columns if c.startswith("comp_")]
    I = I[cols + comp_cols]
    NI = pd.read_csv(os.path.join(niches_run, "niches.tsv.gz"), sep="\t")
    nkey = "unit_key" if "unit_key" in NI.columns else NI.columns[0]
    niche_units = set(NI[nkey].astype(str))

    # ------------------------------------------------------------------ (A) composition
    spots, summ = [], []
    for _, r in S.iterrows():
        sec = r["sample"]
        A = ad.read_h5ad(os.path.join(STD, sec, "expression.h5ad"), backed="r")
        obs = A.obs
        sym = A.var["feature_name"].astype(str).to_numpy() if "feature_name" in A.var else A.var_names.astype(str).to_numpy()
        miss = obs.index[obs["cell_type"].astype(str) == "exclude"]
        pos = np.where(obs["cell_type"].astype(str).to_numpy() == "exclude")[0]
        mj = np.where(np.isin(sym, marker_genes))[0]
        DUP_MARKERS = sorted(set(pd.Series(sym)[pd.Series(sym).duplicated()]) & set(marker_genes))
        Xm = A.X[pos, :] if len(pos) else None
        if Xm is not None:
            Xm = Xm.toarray() if hasattr(Xm, "toarray") else np.asarray(Xm)
        tcr_units = I[I["section"] == sec]
        tu = tcr_units.groupby("unit_key").agg(n_obs=("obs_id", "size"), umis=("count", "sum"), has_composition=("has_composition", "first"),
                                               has_niche=("has_niche", "first"), has_shell_physical=("has_shell_physical", "first"),
                                               has_shell_graph=("has_shell_graph", "first"), has_boundary_nni=("has_boundary_nni", "first"),
                                               has_boundary_tmo=("has_boundary_tmo", "first"), has_boundary_tni=("has_boundary_tni", "first"),
                                               atlas_comp_nonmissing=(comp_cols[0], lambda v: int(v.notna().sum())))
        for k, (uk, p) in enumerate(zip(miss, pos)):
            row = Xm[k] if Xm is not None else np.zeros(0)
            mc = float(row[mj].sum())
            tot = float(obs["total_counts"].iat[p])
            score_sum = float(sum(obs[c].iat[p] for c in obs.columns if c.startswith("score_")))
            comp_sum = float(sum(obs[c].iat[p] for c in obs.columns if c.startswith("comp_")))
            if tot == 0:
                cls = "not measured: no RNA counts on the spot"
            elif mc == 0:
                cls = "measured but unavailable after processing: all marker genes 0, so the marker-score proportion is 0/0 (undefined)"
            elif set(sym[mj[row[mj] > 0]]) <= set(DUP_MARKERS):
                cls = ("processing error: the only marker counts are on a duplicated gene symbol (" + ",".join(sorted(set(sym[mj[row[mj] > 0]])))
                       + ") whose other feature the converter used (symbol -> last feature)")
            else:
                cls = "processing error: marker counts > 0 but no weight"
            t = tu.loc[uk] if uk in tu.index else None
            spots.append(dict(section=sec, patient=r["patient"], unit_key=uk, barcode=str(obs["unit_id"].iat[p]),
                              in_expression=True, in_tissue=int(obs["in_tissue"].iat[p]), author_ivy=str(obs["author_ivy"].iat[p]),
                              total_counts=tot, n_genes=int(obs["n_genes"].iat[p]), marker_gene_counts=mc,
                              marker_genes_present=int(len(mj)), score_sum=score_sum, standard_comp_sum=comp_sum,
                              unit_T_transcripts=float(obs["unit_T_transcripts"].iat[p]), in_b1_niches=uk in niche_units,
                              tcr_positive=t is not None, n_tcr_obs=int(t["n_obs"]) if t is not None else 0,
                              tcr_umis=float(t["umis"]) if t is not None else 0.0,
                              atlas_has_composition=bool(t["has_composition"]) if t is not None else None,
                              atlas_comp_nonmissing=int(t["atlas_comp_nonmissing"]) if t is not None else None,
                              atlas_has_niche=bool(t["has_niche"]) if t is not None else None,
                              atlas_has_shell_physical=bool(t["has_shell_physical"]) if t is not None else None,
                              atlas_has_shell_graph=bool(t["has_shell_graph"]) if t is not None else None,
                              atlas_has_boundary_nni=bool(t["has_boundary_nni"]) if t is not None else None,
                              atlas_has_boundary_tmo=bool(t["has_boundary_tmo"]) if t is not None else None,
                              atlas_has_boundary_tni=bool(t["has_boundary_tni"]) if t is not None else None,
                              classification=cls))
        nz = obs[obs["cell_type"].astype(str) != "exclude"]
        summ.append(dict(section=sec, patient=r["patient"], spots=len(obs), spots_without_composition=len(miss),
                         tcr_units_without_composition=int(tcr_units.loc[~tcr_units["has_composition"].astype(bool), "unit_key"].nunique()),
                         tcr_obs_without_composition=int((~tcr_units["has_composition"].astype(bool)).sum()),
                         median_total_counts_without=float(obs.loc[miss, "total_counts"].median()) if len(miss) else np.nan,
                         median_total_counts_with=float(nz["total_counts"].median()),
                         p05_total_counts_with=float(nz["total_counts"].quantile(0.05))))
        A.file.close()
        print(sec, len(miss), "spots without composition", flush=True)
    SP = pd.DataFrame(spots); SM = pd.DataFrame(summ)
    SP.to_csv(os.path.join(a.out, "sptcr_composition_missing_spots.tsv"), sep="\t", index=False)
    tot_row = dict(section="ALL", patient="", **{c: SM[c].sum() for c in ("spots", "spots_without_composition", "tcr_units_without_composition", "tcr_obs_without_composition")})
    SM = pd.concat([SM, pd.DataFrame([tot_row])], ignore_index=True)
    if len(SP):
        cl = SP.groupby("classification").size().to_dict()
        SM["classification_counts_ALL"] = ""; SM.loc[SM.index[-1], "classification_counts_ALL"] = json.dumps(cl)
    SM.to_csv(os.path.join(a.out, "sptcr_composition_missing_summary.tsv"), sep="\t", index=False)

    # ------------------------------------------------------------------ (B) UMIs
    hist = to_py(read_rds(HIST))
    hist = hist if isinstance(hist, pd.DataFrame) else pd.concat(hist.values()) if isinstance(hist, dict) else hist
    proc_list = to_py(read_rds(PROC))
    hs = {k: set(g["barcodes"].astype(str)) for k, g in hist.groupby("sample")}
    proc = {}
    for i, x in enumerate(proc_list):
        s = set(x["Clonality_Index"]["barcodes"].astype(str))
        m = [k for k, v in hs.items() if v == s]
        proc[m[0]] = x
    rec, ex, port = [], [], []
    for _, r in S.iterrows():
        sec, hsmp = r["sample"], r["histology_sample"]
        P = proc[hsmp]["spot_TCR"].copy(); P["barcodes"] = P["barcodes"].astype(str)
        CI = proc[hsmp]["Clonality_Index"]
        O = pd.read_parquet(os.path.join(STD, sec, "tcr_observations.parquet"), columns=["unit_id", "cdr3_aa", "count", "source_rows"])
        d = dict(section=sec, patient=r["patient"], processed_rows=len(P), processed_umis_sum=float(P["expression"].sum()),
                 processed_distinct_spot_cdr3=int(P.drop_duplicates(["barcodes", "CDR3_aa"]).shape[0]),
                 processed_repeated_rows=int(P.duplicated(["barcodes", "CDR3_aa"]).sum()),
                 processed_rows_exact_duplicate=int(P.duplicated(["barcodes", "CDR3_aa", "expression"]).sum()),
                 author_TCR_UMI_sum=float(pd.to_numeric(CI["TCR_UMI"], errors="coerce").sum()) if "TCR_UMI" in CI else np.nan,
                 ours_observations=len(O), ours_umis_sum_of_max=float(O["count"].sum()), ours_source_rows=int(O["source_rows"].sum()))
        if r["geo_csv"]:
            R = pd.read_csv(os.path.join("data/raw", r["geo_csv"]), low_memory=False)
            F, steps = preprocess_tcr(R, hs[hsmp])
            for name, n, u in steps:
                d[f"raw_{name}_rows"] = n; d[f"raw_{name}_umis"] = u
            d["raw_TRB_in_tissue_umis_all_expression"] = float(R.loc[(R["Locus"] == "TRB") & R["barcode"].astype(str).isin(hs[hsmp]), "expression"].sum())
            d["raw_filtered_unique_cdr3"] = int(F["CDR3_aa"].nunique())
            for cut, strict, tag in ((3, False, "le3"), (3, True, "lt3")):
                t1 = time.time()
                L = preprocess_ld(F, cut, strict)
                key = lambda D_, bc, cc: Counter(zip(D_[bc].astype(str), D_[cc].astype(str), D_["expression"].round(6)))
                cp, cq = key(L, "barcode", "CDR3_aa"), key(P, "barcodes", "CDR3_aa")
                inter = sum((cp & cq).values())
                port.append(dict(section=sec, variant=f"OSA {'<' if strict else '<='} 3", port_rows=len(L), processed_rows=len(P),
                                 rows_matched_exactly=inter, frac_processed_matched=inter / max(len(P), 1),
                                 frac_port_matched=inter / max(len(L), 1), port_umis_sum=float(L["expression"].sum()),
                                 processed_umis_sum=float(P["expression"].sum()), seconds=round(time.time() - t1, 1)))
                d[f"port_{tag}_rows"] = len(L); d[f"port_{tag}_umis_sum"] = float(L["expression"].sum())
                d[f"port_{tag}_frac_processed_rows_matched"] = inter / max(len(P), 1)
                if tag == "le3":
                    Lb = L
            # inflation: each raw UMI counted in how many processed rows (port, <= 3)
            mult = Lb.groupby("source_cdr3").size()
            d["inflation_processed_over_filtered_raw"] = d["processed_umis_sum"] / max(d["raw_locus_TRB_umis"], 1)
            d["port_le3_over_filtered_raw"] = d["port_le3_umis_sum"] / max(d["raw_locus_TRB_umis"], 1)
            # examples: spots where the processed sum exceeds the filtered raw sum most
            rs = F.groupby("barcode")["expression"].sum()
            ps = P.groupby("barcodes")["expression"].sum()
            om = O.groupby("unit_id")["count"].sum()
            j = pd.DataFrame(dict(raw_filtered=rs, processed=ps, ours=om)).fillna(0)
            j["excess"] = j["processed"] - j["raw_filtered"]
            for bc in j.sort_values("excess", ascending=False).index[:3]:
                rawb = F[F["barcode"] == bc][["CDR3_aa", "expression"]]
                pb = P[P["barcodes"] == bc][["CDR3_aa", "expression"]]
                lb = Lb[Lb["barcode"] == bc]
                ex.append(dict(section=sec, barcode=bc, raw_filtered_umis=j.at[bc, "raw_filtered"], processed_umis=j.at[bc, "processed"],
                               ours_umis=j.at[bc, "ours"], port_umis=float(lb["expression"].sum()),
                               raw_rows=";".join(f"{c}:{e:g}" for c, e in rawb.itertuples(index=False)),
                               processed_rows=";".join(f"{c}:{e:g}" for c, e in pb.sort_values("CDR3_aa").itertuples(index=False)),
                               port_rows=";".join(f"{c}<-{s}:{e:g}" for c, s, e in lb.sort_values("CDR3_aa")[["CDR3_aa", "source_cdr3", "expression"]].itertuples(index=False))))
        rec.append(d)
        print(sec, "UMI reconciliation done", flush=True)
    pd.DataFrame(rec).to_csv(os.path.join(a.out, "sptcr_umi_reconciliation.tsv"), sep="\t", index=False)
    pd.DataFrame(ex).to_csv(os.path.join(a.out, "sptcr_umi_examples.tsv"), sep="\t", index=False)
    pd.DataFrame(port).to_csv(os.path.join(a.out, "sptcr_preprocessLD_port_check.tsv"), sep="\t", index=False)
    if not a.skip_dupfix:
        dup_marker_impact(a.out)
    git = subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
    json.dump(dict(script="scripts/sptcr_reconcile.py", git_commit=git, atlas=a.atlas, standard=STD, niches_run=niches_run, b2_run=b2_run,
                   marker_genes=marker_genes, authors_code="github.com/heilandd/SPTCR_seq_code Functions.R preprocessTCR / preprocessLD (read 2026-12-08)",
                   seconds=round(time.time() - t0, 1)), open(os.path.join(a.out, "config.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
