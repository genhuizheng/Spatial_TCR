#!/usr/bin/env python3
"""E2 pilot on an independent platform: GSE328481 (Stereo-XCR-seq, 11 LUAD patients, one section each).

Read-only; obs only (expression is not loaded). Writes --out only.

Structure (checked on the files): one cell-bin AnnData per patient (GSM9684206..216 = LUAD_P1..P11 in
GEO order). obs carries the authors' labels (anno, anno2), TRAcdr3aa / TRBcdr3aa (TCR sequences captured
in the same cell bin by sscirPCR enrichment), IG chains, cell-bin centroid x / y in DNB units and the
authors' 'bin50 structural annotation' (Tumor, Stroma, Alveolar, LA-TLS, LA-PCA, LA-myloid-aggregate).
Assumption: x_um = 0.5 * x (Stereo-seq DNB pitch 500 nm; bin50 = 25 um).

TCR-to-cell linkage is direct (CDR3 in the cell bin's obs). TRA and TRB in one bin are co-capture, not a
verified pair. Tiers: TRB (any TRB CDR3); the TCR-bearing cells outside anno == 'Tcell' are counted and
reported, not used in the T-cell analysis.

Outputs
  pilot_sections.tsv           per patient: cells, T cells, TRA+/TRB+/both, TRB+ by cell type, TRB+ rate in T vs non-T
  pilot_clonotypes.tsv         per patient TRB clonotype: cells, T cells, structural annotation counts
  pilot_structure_by_patient.tsv  TRB+ T cells vs all T cells of the patient per structural class: delta and a
                               within-section permutation p (labels permuted among T cells, --perms)
  pilot_structure_balanced.tsv patient-balanced mean delta, patients >0 / <0, joint permutation p, LOPO range;
                               plus the clone-block null (each clonotype moved as a block to a random T-cell anchor)
  tcr_observations_GSE328481.parquet/.tsv  one row per (cell bin, chain) in the Xenium tcr_observations schema
"""
import argparse
import glob
import os

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--raw", default="data/raw/GSE328481")
    ap.add_argument("--out", required=True)
    ap.add_argument("--perms", type=int, default=1000)
    ap.add_argument("--min-tcr-cells", type=int, default=20)
    ap.add_argument("--seed", type=int, default=0)
    a = ap.parse_args()
    import anndata as ad
    rng = np.random.default_rng(a.seed)
    os.makedirs(a.out, exist_ok=True)
    files = sorted(glob.glob(os.path.join(a.raw, "GSM*.h5ad")))
    secs, clos, obs_rows, struct_rows, store = [], [], [], [], {}
    for i, f in enumerate(files):
        gsm, chip = os.path.basename(f).replace(".h5ad", "").split("_", 1)
        pat = f"LUAD_P{i + 1}"
        o = ad.read_h5ad(f, backed="r").obs
        st_col = "bin50 structural annotation"
        d = pd.DataFrame(dict(cellID=o["cellID"].astype(str).to_numpy(), anno=o["anno"].astype(str).to_numpy(),
                              anno2=o["anno2"].astype(str).to_numpy(), x=o["x"].to_numpy(float), y=o["y"].to_numpy(float),
                              area=o["area"].to_numpy(float), dnb=o["dnbCount"].to_numpy(float),
                              struct=o[st_col].astype(str).to_numpy() if st_col in o else "",
                              TRA=o["TRAcdr3aa"].astype(str).replace("nan", "").to_numpy(),
                              TRB=o["TRBcdr3aa"].astype(str).replace("nan", "").to_numpy()))
        isT = d["anno"] == "Tcell"
        tra, trb = d["TRA"] != "", d["TRB"] != ""
        row = dict(patient=pat, gsm=gsm, chip=chip, cells=len(d), T_cells=int(isT.sum()), TRA_cells=int(tra.sum()), TRB_cells=int(trb.sum()),
                   TRA_and_TRB=int((tra & trb).sum()), TRB_in_T=int((trb & isT).sum()),
                   TRB_rate_T_per_1000=1000 * (trb & isT).sum() / max(isT.sum(), 1),
                   TRB_rate_nonT_per_1000=1000 * (trb & ~isT).sum() / max((~isT).sum(), 1),
                   TRB_clonotypes=d.loc[trb, "TRB"].nunique(),
                   TRB_by_anno=";".join(f"{k}:{v}" for k, v in d.loc[trb, "anno"].value_counts().items()),
                   median_dnb_T=float(d.loc[isT, "dnb"].median()), median_dnb_TRB_T=float(d.loc[trb & isT, "dnb"].median()))
        secs.append(row)
        for chain, m in (("TRA", tra), ("TRB", trb)):
            e = d[m]
            obs_rows.append(pd.DataFrame(dict(
                dataset="GSE328481", patient=pat, section=f"{pat}_{chip}", unit_id=e["cellID"], unit_key="GSE328481:" + pat + "_" + chip + ":" + e["cellID"],
                unit_type="cell_bin", x_um=0.5 * e["x"], y_um=0.5 * e["y"], x_raw=e["x"], y_raw=e["y"], assay="stereo_xcr_seq_sscirpcr",
                probe="", probe_group="", probe_owner="own_patient", chain=chain, cdr3_aa=e[chain], cdr3_nt="", v_gene="", j_gene="",
                clonotype_id="GSE328481:" + pat + ":" + chain + ":" + e[chain], count=np.nan, cell_type=e["anno"], cell_type_fine=e["anno2"],
                in_t_cluster=e["anno"] == "Tcell", call_rule="authors' CDR3 assignment to the cell bin", probe_valid=True, probe_strict=True,
                tcr_bearing_cell=True, strict_cell=e["anno"] == "Tcell",
                pairing_status="unpaired: TRA and TRB in one cell bin = co-capture", paired_chain="", paired_cdr3_aa="",
                structural_annotation=e["struct"])))
        for c, g in d[trb].groupby("TRB"):
            clos.append(dict(patient=pat, cdr3_aa=c, cells=len(g), T_cells=int((g["anno"] == "Tcell").sum()),
                             structure=";".join(f"{k}:{v}" for k, v in g["struct"].value_counts().items())))
        # structural enrichment among T cells
        T = d[isT].reset_index(drop=True)
        k = int((T["TRB"] != "").sum())
        cats = sorted(d["struct"].unique())
        X = np.stack([(T["struct"] == c).to_numpy(float) for c in cats], 1)
        if k == 0:
            continue
        lab = (T["TRB"] != "").to_numpy()
        obs = X[lab].mean(0); bg = X.mean(0)
        pick = np.argpartition(rng.random((a.perms, len(T))), k - 1, axis=1)[:, :k]
        null = X[pick].mean(1)
        # clone-block null
        xy = T[["x", "y"]].to_numpy() * 0.5
        sizes = T.loc[lab, "TRB"].value_counts()
        kmax = int(min(sizes.max(), len(T)))
        _, nbr = cKDTree(xy).query(xy, k=kmax)
        nbr = nbr.reshape(len(T), -1)
        cb = np.zeros((a.perms, len(cats)))
        for m_ in sizes.to_numpy():
            m_ = int(min(m_, len(T)))
            anc = rng.integers(0, len(T), a.perms)
            cb += X[nbr[anc, :m_]].sum(1)
        cb /= k
        store[pat] = (k, cats, obs - bg, null - bg, cb - bg)
        for j, c in enumerate(cats):
            mu = null[:, j].mean()
            struct_rows.append(dict(patient=pat, structure=c, T_cells=len(T), TRB_T_cells=k, frac_T=bg[j], frac_TRB=obs[j], delta=obs[j] - bg[j],
                                    null_lo=np.quantile(null[:, j] - bg[j], 0.025), null_hi=np.quantile(null[:, j] - bg[j], 0.975),
                                    p_perm=(1 + np.sum(np.abs(null[:, j] - mu) >= abs(obs[j] - mu) - 1e-12)) / (a.perms + 1),
                                    p_clone_block=(1 + np.sum(np.abs(cb[:, j] - cb[:, j].mean()) >= abs(obs[j] - cb[:, j].mean()) - 1e-12)) / (a.perms + 1),
                                    reportable=k >= a.min_tcr_cells))
        print(f"{pat} {chip}: {len(d)} cells, {isT.sum()} T, TRB+ {trb.sum()} (in T {k})", flush=True)
    S = pd.DataFrame(secs); S.to_csv(os.path.join(a.out, "pilot_sections.tsv"), sep="\t", index=False, float_format="%.4g")
    pd.DataFrame(clos).sort_values(["patient", "cells"], ascending=[True, False]).to_csv(os.path.join(a.out, "pilot_clonotypes.tsv"), sep="\t", index=False)
    SP = pd.DataFrame(struct_rows); SP.to_csv(os.path.join(a.out, "pilot_structure_by_patient.tsv"), sep="\t", index=False, float_format="%.4g")
    O = pd.concat(obs_rows, ignore_index=True)
    O.to_parquet(os.path.join(a.out, "tcr_observations_GSE328481.parquet"), index=False)
    O.to_csv(os.path.join(a.out, "tcr_observations_GSE328481.tsv"), sep="\t", index=False, float_format="%.5g")
    pats = [p for p, v in store.items() if v[0] >= a.min_tcr_cells]
    allc = sorted({c for p in pats for c in store[p][1]})
    bal = []
    for c in allc:
        dl, nl, cbl = [], [], []
        for p in pats:
            k, cats, ob, nu, cb = store[p]
            if c in cats:
                j = cats.index(c); dl.append(ob[j]); nl.append(nu[:, j]); cbl.append(cb[:, j])
        dl = np.array(dl); nb = np.mean(nl, 0); cbb = np.mean(cbl, 0); o_ = dl.mean()
        bal.append(dict(structure=c, n_patients=len(dl), patients_delta_gt0=int((dl > 0).sum()), patients_delta_lt0=int((dl < 0).sum()),
                        balanced_mean_delta=o_, null_lo=np.quantile(nb, 0.025), null_hi=np.quantile(nb, 0.975),
                        p_perm=(1 + np.sum(np.abs(nb - nb.mean()) >= abs(o_ - nb.mean()) - 1e-12)) / (a.perms + 1),
                        clone_block_lo=np.quantile(cbb, 0.025), clone_block_hi=np.quantile(cbb, 0.975),
                        p_clone_block=(1 + np.sum(np.abs(cbb - cbb.mean()) >= abs(o_ - cbb.mean()) - 1e-12)) / (a.perms + 1),
                        lopo_min=min(np.delete(dl, i).mean() for i in range(len(dl))) if len(dl) > 1 else np.nan,
                        lopo_max=max(np.delete(dl, i).mean() for i in range(len(dl))) if len(dl) > 1 else np.nan,
                        status="exploratory (pilot)"))
    B = pd.DataFrame(bal); B.to_csv(os.path.join(a.out, "pilot_structure_balanced.tsv"), sep="\t", index=False, float_format="%.4g")
    with pd.option_context("display.width", 250, "display.max_columns", 30):
        print(S.drop(columns=["TRB_by_anno"]).to_string(index=False)); print(B.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
