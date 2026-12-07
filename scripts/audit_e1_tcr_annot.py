#!/usr/bin/env python3
"""E1 audits on the standardized Xenium sections: off-patient TCR probe detection and cell annotation.

A. TCR probe specificity. Nothing is assumed about the mechanism.
   offpatient_detection.tsv: section x probe x cell type (the hand label; "exclude" kept as its own
     group). Columns: cells of that type, cells detecting the probe (count >= 1), counts.
     Covers own-patient probes, other-patient probes and the panel's negative controls
     (NegControlProbe / NegControlCodeword / UnassignedCodeword...).
   offpatient_probe_summary.tsv, one row per section x TCR probe:
     - own or off-patient, owner patient, chain;
     - detection rate in T and in labelled non-T cells, and the T/non-T ratio;
     - the T-cell rate relative to the section's mean negative-control-probe rate in T cells;
     - peak label (McCord-style RE = 1);
     - CDR3 similarity: the highest normalised Levenshtein similarity to the section patient's own
       probes of the same chain, and whether the last 4 aa (J-region end) are shared with any own probe.
   offpatient_matrix.tsv: section patient x probe owner patient x chain, giving probes, mean T and
     non-T detection rates, T-peak probes, and the summed counts.
   offpatient_depth.tsv: within T cells, the detection rate of own vs off-patient probes per chain,
     by total-count quartile of the T cells.
B. Annotation evidence.
   annot_cluster_markers.tsv: joint cluster x canonical marker detection rate, per cluster median
     counts / area, patient share and number of patients with >= 5% of the cluster.
   annot_cluster_patient.tsv: cluster x patient cell counts.
   annot_neighbours.tsv: per cluster, the hand-label mix of the 10 nearest labelled cells. This shows
     what the excluded low-count cells sit among, and whether cluster 10 sits in Tumor 1 regions.
   annot_coexpression.tsv: per cluster, the fraction of cells detecting a DC marker and a Tumor 1
     marker together, against the product of the two marginal rates (a doublet / spillover check).
   annot_patient_immune.tsv: per patient, the share of T + B + Myeloid labels among all cells and
     among labelled cells, and the share of PTPRC-detecting cells. Compare with the authors'
     "% CD45+ cells in tissue (Xenium)" (Supplementary Table 2).
"""
import argparse
import json
import os
import re

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

MARKERS = {
    "epithelial": ["EPCAM", "KRT5", "KRT7", "KRT8", "KRT14", "KRT17", "KRT19", "SFN", "TP63", "SOX2"],
    "proliferation": ["MKI67", "TOP2A", "CENPF", "PCNA", "CDK1"],
    "immune": ["PTPRC"],
    "T": ["CD3D", "CD3E", "CD2", "CD247", "TRAC", "TRBC1", "TRBC2"],
    "B_plasma": ["MS4A1", "CD19", "CD79A", "MZB1", "TNFRSF17", "JCHAIN"],
    "myeloid": ["CD14", "CD68", "CD163", "LYZ", "FCGR3A", "MRC1"],
    "DC": ["FCER1A", "CD1C", "CD1A", "CD1E", "CLEC10A", "LAMP3", "CCR7"],
    "mast": ["CPA3", "TPSAB1", "MS4A2", "KIT"],
    "endothelial": ["PECAM1", "VWF", "CLEC14A", "CD34"],
    "fibroblast": ["COL1A1", "DCN", "PDGFRB", "PDGFRA", "LUM"],
    "smooth_muscle": ["ACTA2", "ACTG2", "MYH11"],
    "tumour1_cluster7": ["GPC3", "MCF2L", "C6orf118"],
}
DC = ["FCER1A", "CD1C", "CD1A", "CD1E"]
TUM1 = ["GPC3", "MCF2L", "C6orf118"]


def lev(a, b):
    if a == b:
        return 0
    prev = list(range(len(b) + 1))
    for i, ca in enumerate(a, 1):
        cur = [i]
        for j, cb in enumerate(b, 1):
            cur.append(min(prev[j] + 1, cur[j - 1] + 1, prev[j - 1] + (ca != cb)))
        prev = cur
    return prev[-1]


def sim(a, b):
    return 1 - lev(a, b) / max(len(a), len(b))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--standard", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    import anndata as ad
    os.makedirs(a.out, exist_ok=True)
    secs = sorted(d for d in os.listdir(a.standard) if os.path.exists(os.path.join(a.standard, d, "manifest.json")))
    group2pat = {}
    for s in secs:
        m = json.load(open(os.path.join(a.standard, s, "manifest.json")))
        group2pat[str(m["tcr"]["own_probe_group"])] = str(m["patient"])
    det_rows, sum_rows, depth_rows = [], [], []
    clus_cnt, clus_det, clus_n, clus_meta = {}, {}, {}, []
    neigh_rows, coexp_rows, imm_rows = [], [], []
    for s in secs:
        man = json.load(open(os.path.join(a.standard, s, "manifest.json")))
        pat = str(man["patient"])
        valid = set(man["tcr"].get("valid_probes") or [])
        A = ad.read_h5ad(os.path.join(a.standard, s, "expression.h5ad"))
        X = A.X.tocsc() if hasattr(A.X, "tocsc") else A.X
        X.eliminate_zeros()
        v = A.var
        names = list(v["feature_name"]) if "feature_name" in v else list(v.index)
        ct = A.obs["cell_type"].astype(str).to_numpy()
        labels = sorted(set(ct))
        lab_idx = {l: np.where(ct == l)[0] for l in labels}
        isT = ct == "T"
        nonT = (ct != "T") & (ct != "exclude")
        tcr = [i for i, n in enumerate(names) if re.match(r"^[0-9A-Za-z]+_[A-Z]+_TR[AB]$", n)]
        ctrl = [i for i, n in enumerate(names) if re.match(r"^(NegControl|Unassigned|Deprecated|Intergenic|Genomic)", n)]
        kind = {i: re.match(r"^([A-Za-z]+)", names[i]).group(1) for i in ctrl}
        detc = {}
        for i in tcr + ctrl:
            col = X[:, i]
            rows = col.indices
            detc[i] = rows
            cnt = np.bincount(rows, weights=col.data, minlength=X.shape[0]) if len(rows) else np.zeros(X.shape[0])
            for l in labels:
                idx = lab_idx[l]
                hit = np.isin(idx, rows)
                det_rows.append(dict(section=s, patient=pat, feature=names[i], feature_kind=kind.get(i, "tcr_probe"),
                                     cell_type=l, n_cells=len(idx), det_cells=int(hit.sum()), counts=int(cnt[idx].sum())))
        # negative-control probe background per cell (mean over NegControlProbe features)
        ncp = [i for i in ctrl if kind[i] == "NegControlProbe"]
        def rate(rows, mask):
            return np.isin(np.where(mask)[0], rows).mean() if mask.any() else np.nan
        bgT = np.mean([rate(detc[i], isT) for i in ncp]) if ncp else np.nan
        bgN = np.mean([rate(detc[i], nonT) for i in ncp]) if ncp else np.nan
        own_names = [names[i] for i in tcr if names[i].split("_")[0] == str(man["tcr"]["own_probe_group"])]
        for i in tcr:
            n = names[i]
            g, cdr3, ch = n.split("_")
            own = g == str(man["tcr"]["own_probe_group"])
            rT, rN = rate(detc[i], isT), rate(detc[i], nonT)
            freq = {l: np.isin(lab_idx[l], detc[i]).mean() for l in labels if l != "exclude" and len(lab_idx[l])}
            peak = max(freq, key=freq.get) if any(freq.values()) else ""
            ref = [o for o in own_names if o.endswith("_" + ch) and o != n]
            ref_valid = [o for o in ref if o in valid] or ref
            sims = [sim(cdr3, o.split("_")[1]) for o in ref_valid]
            sum_rows.append(dict(
                section=s, patient=pat, probe=n, chain=ch, owner_patient=group2pat.get(g, "unknown"), own=own,
                valid_for_patient=n in valid, det_T=int(np.isin(np.where(isT)[0], detc[i]).sum()), rate_T=rT, rate_nonT=rN,
                T_vs_nonT=rT / rN if rN > 0 else np.nan, rate_T_vs_negctrl_T=rT / bgT if bgT > 0 else np.nan,
                negctrl_rate_T=bgT, negctrl_rate_nonT=bgN, peak_label=peak, peak_is_T=peak == "T" and freq.get("T", 0) > 0,
                cdr3_len=len(cdr3), max_sim_to_own_same_chain=max(sims) if sims else np.nan,
                shares_last4_with_own=any(cdr3[-4:] == o.split("_")[1][-4:] for o in ref_valid)))
        # depth: detection in T cells by total-count quartile
        tc = A.obs["total_counts"].to_numpy()
        Ti = np.where(isT)[0]
        if len(Ti) >= 40:
            q = pd.qcut(tc[Ti], 4, labels=False, duplicates="drop")
            for ch in ("TRA", "TRB"):
                for own in (True, False):
                    cols = [i for i in tcr if names[i].endswith("_" + ch) and ((names[i].split("_")[0] == str(man["tcr"]["own_probe_group"])) == own)]
                    if not cols:
                        continue
                    anyhit = np.zeros(X.shape[0], bool)
                    for i in cols:
                        anyhit[detc[i]] = True
                    for k in np.unique(q):
                        m = Ti[q == k]
                        depth_rows.append(dict(section=s, patient=pat, chain=ch, probes="own" if own else "off_patient",
                                               n_probes=len(cols), count_quartile=int(k) + 1,
                                               median_total_counts=float(np.median(tc[m])), T_cells=len(m),
                                               frac_detecting_any=float(anyhit[m].mean())))
        # B. annotation evidence
        cl = A.obs["cluster"].astype(str).to_numpy()
        mk = [(grp, g) for grp, gs in MARKERS.items() for g in gs if g in names]
        Xr = X.tocsr()
        for c in np.unique(cl):
            m = cl == c
            clus_n[c] = clus_n.get(c, 0) + int(m.sum())
            clus_cnt.setdefault(c, {}); clus_cnt[c][pat] = clus_cnt[c].get(pat, 0) + int(m.sum())
            sub = Xr[m]
            for grp, g in mk:
                j = names.index(g)
                clus_det.setdefault(c, {}); clus_det[c][g] = clus_det[c].get(g, 0) + int((sub[:, j] > 0).sum())
            clus_meta.append(dict(cluster=c, section=s, n=int(m.sum()), counts_sum=float(tc[m].sum()),
                                  area_sum=float(A.obs["cell_area_um2"].to_numpy()[m].sum()),
                                  median_counts=float(np.median(tc[m]))))
            # co-detection DC x Tumor 1 markers
            dcj = [names.index(g) for g in DC if g in names]; tj = [names.index(g) for g in TUM1 if g in names]
            if dcj and tj:
                d_ = np.asarray((sub[:, dcj] > 0).sum(1)).ravel() > 0
                t_ = np.asarray((sub[:, tj] > 0).sum(1)).ravel() > 0
                coexp_rows.append(dict(cluster=c, section=s, n=int(m.sum()), dc_cells=int(d_.sum()), tum1_cells=int(t_.sum()),
                                       both=int((d_ & t_).sum())))
        # neighbours: hand-label mix of the 10 nearest labelled cells
        xy = A.obs[["x_um", "y_um"]].to_numpy(float)
        labd = ct != "exclude"
        tree = cKDTree(xy[labd])
        _, nb = tree.query(xy, k=11)
        lab_l = ct[labd]
        for c in np.unique(cl):
            m = np.where(cl == c)[0]
            if not len(m):
                continue
            nbl = lab_l[nb[m][:, 1:]].ravel()
            vc = pd.Series(nbl).value_counts(normalize=True)
            neigh_rows.append(dict(cluster=c, section=s, n=len(m), **{f"nb_{k}": float(vv) for k, vv in vc.items()}))
        # immune share
        pj = names.index("PTPRC") if "PTPRC" in names else None
        imm_rows.append(dict(section=s, patient=pat, n_cells=len(ct), n_labelled=int(labd.sum()),
                             immune_labels=int(np.isin(ct, ["T", "B", "Myeloid"]).sum()),
                             ptprc_cells=int((Xr[:, pj] > 0).sum()) if pj is not None else -1))
        print(f"{s}: {len(tcr)} TCR probes, {len(ctrl)} controls ({len(ncp)} NegControlProbe; bg rate T {bgT:.4f}, non-T {bgN:.4f})", flush=True)

    D = pd.DataFrame(det_rows); D.to_csv(os.path.join(a.out, "offpatient_detection.tsv"), sep="\t", index=False)
    S = pd.DataFrame(sum_rows); S.to_csv(os.path.join(a.out, "offpatient_probe_summary.tsv"), sep="\t", index=False, float_format="%.5g")
    Sd = S[S["rate_T"].notna()]
    M = Sd.groupby(["patient", "owner_patient", "chain"]).agg(
        probes=("probe", "nunique"), section_probe_rows=("probe", "size"), probes_detected_in_T=("det_T", lambda x: int((x > 0).sum())),
        mean_rate_T=("rate_T", "mean"), mean_rate_nonT=("rate_nonT", "mean"), T_peak_rows=("peak_is_T", "sum"),
        median_T_vs_negctrl=("rate_T_vs_negctrl_T", "median")).reset_index()
    M.to_csv(os.path.join(a.out, "offpatient_matrix.tsv"), sep="\t", index=False, float_format="%.5g")
    pd.DataFrame(depth_rows).to_csv(os.path.join(a.out, "offpatient_depth.tsv"), sep="\t", index=False, float_format="%.5g")
    # annotation tables
    meta = pd.DataFrame(clus_meta).groupby("cluster").agg(n=("n", "sum"), counts_sum=("counts_sum", "sum"), area_sum=("area_sum", "sum"))
    CM = pd.DataFrame(clus_det).T.fillna(0)
    CM = CM.div(pd.Series(clus_n), axis=0)
    CM.columns = [f"det_{g}" for g in CM.columns]
    CP = pd.DataFrame(clus_cnt).T.fillna(0).astype(int)
    share = CP.div(CP.sum(1), axis=0)
    out = meta.assign(mean_counts=meta["counts_sum"] / meta["n"], mean_area=meta["area_sum"] / meta["n"],
                      top_patient=share.idxmax(1), top_patient_share=share.max(1), patients_ge5pct=(share >= 0.05).sum(1)).join(CM)
    out.index.name = "cluster"
    out = out.reset_index(); out["cluster_num"] = pd.to_numeric(out["cluster"], errors="coerce")  # '' = cells without a cluster
    out = out.sort_values("cluster_num", na_position="last").drop(columns="cluster_num")
    out.to_csv(os.path.join(a.out, "annot_cluster_markers.tsv"), sep="\t", index=False, float_format="%.4g")
    CP.index.name = "cluster"; CP.to_csv(os.path.join(a.out, "annot_cluster_patient.tsv"), sep="\t")
    N = pd.DataFrame(neigh_rows).fillna(0)
    w = N.drop(columns=["section"]).groupby("cluster").apply(lambda g: (g.drop(columns=["cluster", "n"]).mul(g["n"], axis=0).sum() / g["n"].sum()))
    w.to_csv(os.path.join(a.out, "annot_neighbours.tsv"), sep="\t", float_format="%.4f")
    CE = pd.DataFrame(coexp_rows).groupby("cluster")[["n", "dc_cells", "tum1_cells", "both"]].sum()
    CE["frac_dc"], CE["frac_tum1"], CE["frac_both"] = CE["dc_cells"] / CE["n"], CE["tum1_cells"] / CE["n"], CE["both"] / CE["n"]
    CE["both_over_independent"] = CE["frac_both"] / (CE["frac_dc"] * CE["frac_tum1"]).replace(0, np.nan)
    CE.to_csv(os.path.join(a.out, "annot_coexpression.tsv"), sep="\t", float_format="%.4g")
    I = pd.DataFrame(imm_rows).groupby("patient")[["n_cells", "n_labelled", "immune_labels", "ptprc_cells"]].sum()
    I["immune_frac_all"] = I["immune_labels"] / I["n_cells"]; I["immune_frac_labelled"] = I["immune_labels"] / I["n_labelled"]
    I["ptprc_frac_all"] = I["ptprc_cells"] / I["n_cells"]
    I.to_csv(os.path.join(a.out, "annot_patient_immune.tsv"), sep="\t", float_format="%.4f")
    with pd.option_context("display.width", 220, "display.max_columns", 20):
        print(M.to_string(index=False)); print(I.to_string()); print(CE.to_string())
    print(f"done -> {a.out}")


if __name__ == "__main__":
    main()
