#!/usr/bin/env python3
"""E2 annotation audit v2 on the standardized Xenium sections (read-only; writes --out only).

The coarse labels (metadata/celltype_coarse_map.tsv) come from joint clusters + hand labels; author
Xenium labels were not released. This script measures how reliable they are and what the excluded
cells are, so that the uncertainty can be carried into B1 / B2.

1. Denominators (denominators.tsv, per patient and per section). The immune share is computed with
   several numerators and denominators, because a mismatch with the authors' "% CD45+ cells in tissue
   (Xenium)" (Suppl. Table 2) is only an annotation error if the definitions match:
     numerators   immune coarse label (T + B_plasma + Myeloid); PTPRC >= 1 count; PTPRC >= 2 counts
     denominators all segmented cells; cells in tissue (>= 5 other cells within 30 um);
                  cells with >= 10 gene counts (10x Xenium default QC convention); labelled cells
2. Excluded cells (lowcount_summary.tsv, cell table). Groups: cluster 1 (low counts, excluded),
   debris clusters 18-33, not clustered (failed QC before clustering). Per cell: gene counts, control
   (negative probe / codeword) fraction, nucleus present, cell area, in tissue, lineage marker evidence.
   Class (rules written here, not a classifier):
     artifact_likely    outside tissue, or no nucleus and area < 10 um2, or control fraction >= 0.1
     real_low_recovery  nucleus present, in tissue, control fraction < 0.1
     unresolved         the rest
   candidate lineage = the marker lineage with >= 2 counts and >= 2x every other lineage, else none.
3. Marker ambiguity of labelled cells (ambiguity_by_cluster.tsv; per-cell confidence):
     own   = counts of markers of the cell's own coarse lineage; other = highest other lineage
     confident  own >= 2 and other <= own / 2;  ambiguous  other >= 2 and other >= own;  weak  rest
   Markers: canonical lineage markers present in the panel (MARKERS below; the used genes are listed
   in markers_used.tsv).
4. Spillover (spillover.tsv): among T-labelled cells, epithelial-marker detection by the epithelial
   fraction of the 24 um neighbourhood (segmentation spillover rises with neighbour fraction; an
   intrinsic signal would not). Same test for DC markers in cluster-10 cells against the myeloid
   fraction of the neighbourhood, and for Tumor-1 markers.
5. Exclusion impact (exclusion_impact.tsv): for labelled cells, the share of their 24 um neighbours
   that are excluded; per section and per niche of --niches; change of the epithelial neighbourhood
   fraction if real_low_recovery cells with a candidate lineage were added back; 20 um grid bins whose
   cells are all excluded (holes created by exclusion).
6. HPV16 transcripts (hpv16_by_section_class.tsv, hpv16_by_cluster.tsv). The panel carries custom
   HPV16 probes (HPV16_E1 ... L2); McCord report them as selectively expressed in HPV+ tumours. Per
   cell: summed HPV16 counts, read with the authors' p16 status (metadata/mccord2026_supp_table2.tsv).
   HPV16 counts support "HPV-infected epithelium"; their absence does not make a cell normal, and
   HPV-negative patients have no such marker, so no malignant / normal split is made from them.
7. Profile consistency (centroid_consistency_by_cluster.tsv, centroid_confusion_coarse.tsv; per-cell
   corr_* columns), a marker-set-independent check in the style of SingleR (Aran 2019): Pearson
   correlation of each labelled cell's log-normalised profile (genes measured in every section) with
   every cluster centroid of this dataset. corr_best_coarse = coarse class of the best centroid;
   corr_margin = best correlation minus the best correlation to a centroid of another coarse class;
   corr_agree = best coarse == assigned coarse. The reference is this dataset's own clusters, so this
   tests internal consistency (does the cell look more like its own class than any other), not
   correctness against an external atlas.
Outputs: the TSVs above + cell_annotation_confidence.parquet (one row per segmented cell).
"""
import argparse
import os

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.spatial import cKDTree

MARKERS = {
    "T": ["CD3D", "CD3E", "CD2", "CD247", "TRAC", "TRBC1", "TRBC2"],
    "B_plasma": ["MS4A1", "CD19", "CD79A", "MZB1", "TNFRSF17", "JCHAIN"],
    # CD68 and LAMP3 left out: detected in 30-76% (CD68) and ~59% (LAMP3) of epithelial-cluster cells in p9/p12/p17/p28
    # (run 1198799 check), so they do not mark myeloid cells in this panel; see markers_specificity.tsv
    "Myeloid": ["CD14", "CD163", "LYZ", "FCGR3A", "MRC1", "FCER1A", "CD1C", "CD1A", "CD1E", "CLEC10A"],
    "Fibroblast": ["COL1A1", "DCN", "PDGFRB", "PDGFRA", "LUM"],
    "Endothelial": ["PECAM1", "VWF", "CLEC14A"],
    "Epithelial": ["EPCAM", "KRT5", "KRT7", "KRT8", "KRT14", "KRT17", "KRT19", "SFN", "TP63"],
}
DC = ["FCER1A", "CD1C", "CD1A", "CD1E"]
TUM1 = ["GPC3", "MCF2L", "C6orf118"]
IMMUNE = {"T", "B_plasma", "Myeloid"}


def group_of(cluster, coarse, cell_type):
    if cell_type == "not clustered" or cluster in ("", "nan"):
        return "not_clustered"
    if cluster == "1":
        return "cluster1_lowcount"
    if coarse == "exclude":
        return "debris_18_33"
    return "labelled"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--standard", required=True)
    ap.add_argument("--coarse-map", default="metadata/celltype_coarse_map.tsv")
    ap.add_argument("--niches", default=None, help="niche run folder (niches.tsv.gz) for exclusion impact per niche")
    ap.add_argument("--author", default="metadata/mccord2026_author_cd45.tsv")
    ap.add_argument("--radius", type=float, default=24.0)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    import anndata as ad
    os.makedirs(a.out, exist_ok=True)
    lm = pd.read_csv(a.coarse_map, sep="\t", comment="#", dtype=str)
    cmap = dict(zip(lm["cluster"], lm["coarse"]))
    nic = None
    if a.niches:
        nic = pd.read_csv(os.path.join(a.niches, "niches.tsv.gz"), sep="\t", dtype={"unit_key": str}).set_index("unit_key")["niche"]
    secs = sorted(d for d in os.listdir(a.standard) if os.path.exists(os.path.join(a.standard, d, "expression.h5ad")))
    den, cells, spill, imp, used, spec = [], [], [], [], {}, []
    prof = {}   # section -> (log-normalised csr of gene features, gene names)
    for s in secs:
        A = ad.read_h5ad(os.path.join(a.standard, s, "expression.h5ad"))
        o = A.obs
        X = A.X.tocsc() if sparse.issparse(A.X) else sparse.csc_matrix(A.X)
        vn = list(A.var_names)
        fc = A.var["feature_class"].to_numpy()
        col = {g: i for i, g in enumerate(vn)}

        def cnt(genes):
            ii = [col[g] for g in genes if g in col]
            return np.asarray(X[:, ii].sum(axis=1)).ravel() if ii else np.zeros(A.n_obs)
        for L, gs in MARKERS.items():
            used[L] = [g for g in gs if g in col]
        ctrl = np.asarray(X[:, np.where(fc == "control")[0]].sum(axis=1)).ravel()
        allm = sorted({g for v in MARKERS.values() for g in v} | {"CD68", "LAMP3", "PTPRC", "HLA-DRA"} | set(DC) | set(TUM1))
        allm = [g for g in allm if g in col]
        gene = o["gene_counts"].to_numpy(float) if "gene_counts" in o else np.asarray(X[:, np.where(fc == "gene")[0]].sum(axis=1)).ravel()
        cl = o["cluster"].astype(str).str.replace(r"\.0$", "", regex=True).replace("nan", "")
        coarse = cl.map(lambda c: cmap.get(c, "exclude"))
        grp = np.array([group_of(c, k, t) for c, k, t in zip(cl, coarse, o["cell_type"].astype(str))])
        coarse = np.where(grp == "labelled", coarse, "excluded")
        xy = o[["x_um", "y_um"]].to_numpy(float)
        tree = cKDTree(xy)
        n30 = np.array([len(h) - 1 for h in tree.query_ball_point(xy, r=30.0)])
        in_tissue = n30 >= 5
        nuc = o["nucleus_area_um2"].to_numpy(float) if "nucleus_area_um2" in o else np.full(A.n_obs, np.nan)
        has_nuc = np.nan_to_num(nuc) > 0
        area = o["cell_area_um2"].to_numpy(float)
        cfrac = ctrl / np.maximum(gene + ctrl, 1)
        lin = np.vstack([cnt(MARKERS[L]) for L in MARKERS]).T            # cells x lineages
        lnames = list(MARKERS)
        ptprc = cnt(["PTPRC"])
        # candidate lineage (for any cell): >= 2 counts and >= 2x every other lineage
        srt = np.sort(lin, axis=1)
        best = lin.argmax(axis=1)
        cand = np.where((srt[:, -1] >= 2) & (srt[:, -1] >= 2 * srt[:, -2]), np.array(lnames)[best], "none")
        # own vs other for labelled cells
        own = np.zeros(A.n_obs); other = np.zeros(A.n_obs)
        for j, L in enumerate(lnames):
            m = coarse == L
            own[m] = lin[m, j]
            other[m] = np.delete(lin[m], j, axis=1).max(axis=1)
        conf = np.where(grp != "labelled", "excluded",
                        np.where((own >= 2) & (other <= own / 2), "confident",
                                 np.where((other >= 2) & (other >= own), "ambiguous", "weak")))
        other_lin = np.full(A.n_obs, "", dtype=object)
        for j, L in enumerate(lnames):
            m = coarse == L
            if m.any():
                l2 = lin[m].copy(); l2[:, j] = -1
                other_lin[m] = np.array(lnames)[l2.argmax(axis=1)]
        lowc = np.where(grp == "labelled", "",
                        np.where(~in_tissue | ((~has_nuc) & (area < 10)) | (cfrac >= 0.1), "artifact_likely",
                                 np.where(has_nuc & in_tissue & (cfrac < 0.1), "real_low_recovery", "unresolved")))
        hpv = [g for g in vn if g.upper().startswith("HPV16")]
        hpv16 = cnt(hpv)
        gidx = np.where(fc == "gene")[0]
        Xg = X[:, gidx].tocsr().astype(np.float32)
        lib = np.asarray(Xg.sum(axis=1)).ravel()
        Xg = sparse.diags((1e4 / np.maximum(lib, 1)).astype(np.float32)) @ Xg
        Xg.data = np.log1p(Xg.data)
        prof[s] = (Xg.tocsr(), [vn[i] for i in gidx])
        C = pd.DataFrame(dict(unit_key=o.index, section=s, patient=str(o["patient"].iloc[0]), cluster=cl.to_numpy(), group=grp,
                              coarse=coarse, confidence=conf, own_marker_counts=own, other_marker_counts=other,
                              other_lineage=np.where(grp == "labelled", other_lin, ""), candidate_lineage=cand,
                              lowcount_class=lowc, gene_counts=gene, control_fraction=cfrac, nucleus_present=has_nuc,
                              cell_area_um2=area, in_tissue=in_tissue, ptprc_counts=ptprc,
                              epithelial_marker_counts=lin[:, lnames.index("Epithelial")],
                              dc_marker_counts=cnt(DC), tumour1_marker_counts=cnt(TUM1), hpv16_counts=hpv16))
        # neighbourhood (labelled cells + excluded share), radius a.radius, centre excluded
        hits = tree.query_ball_point(xy, r=a.radius, return_sorted=False)
        lens = np.fromiter((len(h) for h in hits), dtype=np.int64, count=len(hits))
        rr = np.repeat(np.arange(len(hits)), lens)
        cc = np.fromiter((j for h in hits for j in h), dtype=np.int64, count=int(lens.sum()))
        keep = rr != cc
        Adj = sparse.csr_matrix((np.ones(int(keep.sum()), dtype=np.float32), (rr[keep], cc[keep])), shape=(len(hits), len(hits)))
        del hits, rr, cc

        def nbsum(mask):
            return np.asarray(Adj @ mask.astype(np.float32)).ravel()
        exc = coarse == "excluded"
        nb_n = np.asarray(Adj.sum(axis=1)).ravel().astype(float)
        nb_exc = nbsum(exc)
        lab_n = nb_n - nb_exc
        nb_epi = nbsum(coarse == "Epithelial")
        nb_mye = nbsum(coarse == "Myeloid")
        # add back real_low_recovery cells with a candidate lineage
        addb = (lowc == "real_low_recovery") & (cand != "none")
        nb_add = nbsum(addb)
        nb_add_epi = nbsum(addb & (cand == "Epithelial"))
        C["nb_cells"] = nb_n; C["nb_excluded_frac"] = np.divide(nb_exc, nb_n, out=np.zeros_like(nb_n), where=nb_n > 0)
        C["nb_epithelial_frac"] = np.divide(nb_epi, lab_n, out=np.full_like(lab_n, np.nan), where=lab_n > 0)
        C["nb_myeloid_frac"] = np.divide(nb_mye, lab_n, out=np.full_like(lab_n, np.nan), where=lab_n > 0)
        C["nb_epithelial_frac_addback"] = np.divide(nb_epi + nb_add_epi, lab_n + nb_add, out=np.full_like(lab_n, np.nan),
                                                    where=(lab_n + nb_add) > 0)
        if nic is not None:
            C["niche"] = nic.reindex(o.index).to_numpy()
        cells.append(C)
        det = (X[:, [col[g] for g in allm]] > 0).toarray()
        for k_ in np.unique(coarse):
            m_ = coarse == k_
            spec.append(pd.DataFrame(dict(gene=allm, coarse=k_, cells=int(m_.sum()), detected=det[m_].sum(axis=0))))
        # holes: 20 um bins with cells, all excluded
        b = pd.DataFrame(dict(bx=(xy[:, 0] // 20).astype(int), by=(xy[:, 1] // 20).astype(int), exc=exc, tis=in_tissue))
        bb = b[b["tis"]].groupby(["bx", "by"])["exc"].mean()
        imp.append(dict(section=s, patient=C["patient"].iloc[0], labelled_cells=int((grp == "labelled").sum()),
                        excluded_cells=int(exc.sum()), tissue_bins_20um=len(bb), bins_all_excluded=int((bb == 1).sum()),
                        frac_bins_all_excluded=float((bb == 1).mean()) if len(bb) else np.nan,
                        labelled_nb_excluded_frac_mean=float(C.loc[grp == "labelled", "nb_excluded_frac"].mean()),
                        labelled_nb_excluded_frac_p90=float(C.loc[grp == "labelled", "nb_excluded_frac"].quantile(0.9)),
                        epithelial_frac_change_addback_mean_abs=float((C["nb_epithelial_frac_addback"] - C["nb_epithelial_frac"])
                                                                     .abs()[grp == "labelled"].mean())))
        # spillover tests
        Tm = coarse == "T"
        bins = [0, 0.1, 0.25, 0.5, 0.75, 1.01]
        for test, m, sig, nbf in (("T: epithelial markers vs neighbour epithelial fraction", Tm, C["epithelial_marker_counts"] >= 1, C["nb_epithelial_frac"]),
                                  ("cluster 10: DC markers vs neighbour myeloid fraction", (cl == "10").to_numpy(), C["dc_marker_counts"] >= 1, C["nb_myeloid_frac"]),
                                  ("cluster 7: DC markers vs neighbour myeloid fraction", (cl == "7").to_numpy(), C["dc_marker_counts"] >= 1, C["nb_myeloid_frac"])):
            if m.sum() < 50:
                continue
            d = pd.DataFrame(dict(sig=sig[m].to_numpy(), nb=nbf[m].to_numpy())).dropna()
            d["bin"] = pd.cut(d["nb"], bins, right=False)
            for k, g in d.groupby("bin", observed=True):
                spill.append(dict(section=s, test=test, neighbour_bin=str(k), cells=len(g), frac_signal=float(g["sig"].mean())))
        # denominators
        imm_lab = np.isin(coarse, list(IMMUNE))
        q10 = gene >= 10
        lab = grp == "labelled"
        row = dict(section=s, patient=C["patient"].iloc[0], all_cells=A.n_obs, in_tissue=int(in_tissue.sum()), ge10_counts=int(q10.sum()),
                   labelled=int(lab.sum()))
        for nm, num in (("immune_label", imm_lab), ("ptprc_ge1", ptprc >= 1), ("ptprc_ge2", ptprc >= 2)):
            row[f"{nm}_n"] = int(num.sum())
            for dn, dm in (("all", np.ones(A.n_obs, bool)), ("tissue", in_tissue), ("ge10", q10), ("labelled", lab)):
                row[f"{nm}_pct_of_{dn}"] = float(100 * (num & dm).sum() / max(dm.sum(), 1))
        den.append(row)
        print(f"{s}: {A.n_obs} cells; labelled {lab.sum()}; excluded {exc.sum()}; "
              f"confident {(conf == 'confident').sum()} ambiguous {(conf == 'ambiguous').sum()} weak {(conf == 'weak').sum()}", flush=True)
    C = pd.concat(cells, ignore_index=True)
    # 7. centroid consistency (SingleR-style, own clusters as reference)
    shared = sorted(set.intersection(*[set(v[1]) for v in prof.values()]))
    cl_all = C["cluster"].to_numpy(); co_all = C["coarse"].to_numpy(); labm = (C["group"] == "labelled").to_numpy()
    clus = sorted({c for c, m in zip(cl_all, labm) if m}, key=lambda z: int(z) if z.isdigit() else 999)
    csum = {c: np.zeros(len(shared)) for c in clus}; cn = {c: 0 for c in clus}
    off, sec_rows = 0, {}
    for s in secs:
        Xg, gn = prof[s]
        gpos = {g: i for i, g in enumerate(gn)}
        Xs = Xg[:, [gpos[g] for g in shared]]
        n = Xs.shape[0]
        sec_rows[s] = (off, n)
        cls = cl_all[off:off + n]; lm_ = labm[off:off + n]
        for c in np.unique(cls[lm_]):
            m = lm_ & (cls == c)
            csum[c] += np.asarray(Xs[m].sum(axis=0)).ravel(); cn[c] += int(m.sum())
        prof[s] = Xs
        off += n
    M = np.vstack([csum[c] / max(cn[c], 1) for c in clus])
    Mz = (M - M.mean(1, keepdims=True)) / np.maximum(M.std(1, keepdims=True), 1e-9)
    c_coarse = np.array([co_all[labm & (cl_all == c)][0] for c in clus])
    best_cl = np.full(len(C), "", dtype=object); best_co = np.full(len(C), "", dtype=object)
    best_r = np.full(len(C), np.nan); margin = np.full(len(C), np.nan); own_r = np.full(len(C), np.nan)
    for s in secs:
        o0, n = sec_rows[s]
        Xd = prof[s].toarray()
        Xz = (Xd - Xd.mean(1, keepdims=True)) / np.maximum(Xd.std(1, keepdims=True), 1e-9)
        R = (Xz @ Mz.T) / Xz.shape[1]
        del Xd, Xz
        j = R.argmax(1); rmax = R.max(1)
        best_cl[o0:o0 + n] = np.array(clus, dtype=object)[j]; best_co[o0:o0 + n] = c_coarse[j]; best_r[o0:o0 + n] = rmax
        mg = np.full(n, np.nan); ow = np.full(n, np.nan)
        aco = co_all[o0:o0 + n]
        for k in np.unique(c_coarse):
            if (c_coarse != k).any():
                m = c_coarse[j] == k
                mg[m] = rmax[m] - R[m][:, c_coarse != k].max(1)
            m = aco == k
            if m.any():
                ow[m] = R[m][:, c_coarse == k].max(1)
        margin[o0:o0 + n] = mg; own_r[o0:o0 + n] = ow
        prof[s] = None
    C["corr_best_cluster"] = np.where(labm, best_cl, ""); C["corr_best_coarse"] = np.where(labm, best_co, "")
    C["corr_best"] = np.where(labm, best_r, np.nan); C["corr_margin"] = np.where(labm, margin, np.nan)
    C["corr_own_class_best"] = np.where(labm, own_r, np.nan)
    C["corr_agree"] = labm & (best_co == co_all)
    lab_ = C[labm].copy()
    lab_["mk_amb_and_agree"] = (lab_["confidence"] == "ambiguous") & lab_["corr_agree"]
    lab_["disagree_class"] = np.where(lab_["corr_agree"], "", lab_["corr_best_coarse"])
    cc_ = lab_.groupby(["cluster", "coarse"]).agg(cells=("unit_key", "size"), agree=("corr_agree", "mean"),
                                                  median_margin=("corr_margin", "median"),
                                                  marker_ambiguous_but_profile_agrees=("mk_amb_and_agree", "mean"),
                                                  top_disagree_class=("disagree_class", lambda x: (
                                                      x[x != ""].value_counts().index[0] if (x != "").any() else ""))).reset_index()
    cc_["cluster_n"] = pd.to_numeric(cc_["cluster"], errors="coerce")
    cc_.sort_values("cluster_n").drop(columns="cluster_n").to_csv(os.path.join(a.out, "centroid_consistency_by_cluster.tsv"),
                                                                 sep="\t", index=False, float_format="%.4g")
    pd.crosstab(lab_["coarse"], lab_["corr_best_coarse"]).to_csv(os.path.join(a.out, "centroid_confusion_coarse.tsv"), sep="\t")
    # 6. HPV16
    H = C.assign(cls=np.where(C["group"] == "labelled", C["coarse"], C["group"])).groupby(["section", "patient", "cls"]).agg(
        cells=("unit_key", "size"), hpv16_ge1=("hpv16_counts", lambda x: float((x >= 1).mean())),
        hpv16_ge2=("hpv16_counts", lambda x: float((x >= 2).mean())), hpv16_mean=("hpv16_counts", "mean")).reset_index()
    st2 = "metadata/mccord2026_supp_table2.tsv"
    if os.path.exists(st2):
        cl2 = pd.read_csv(st2, sep="\t", dtype={"patient": str})[["patient", "p16_status", "site"]]
        H = H.merge(cl2, on="patient", how="left")
    H.to_csv(os.path.join(a.out, "hpv16_by_section_class.tsv"), sep="\t", index=False, float_format="%.4g")
    C[labm].groupby(["patient", "cluster", "coarse"]).agg(cells=("unit_key", "size"),
                                                          hpv16_ge1=("hpv16_counts", lambda x: float((x >= 1).mean())),
                                                          hpv16_mean=("hpv16_counts", "mean")).reset_index() \
        .to_csv(os.path.join(a.out, "hpv16_by_cluster.tsv"), sep="\t", index=False, float_format="%.4g")
    C.to_parquet(os.path.join(a.out, "cell_annotation_confidence.parquet"), index=False)
    D = pd.DataFrame(den)
    D.to_csv(os.path.join(a.out, "denominators_by_section.tsv"), sep="\t", index=False, float_format="%.4g")
    num = [c for c in D.columns if c.endswith("_n")] + ["all_cells", "in_tissue", "ge10_counts", "labelled"]
    P = D.groupby("patient")[num].sum().reset_index()
    for nm in ("immune_label", "ptprc_ge1", "ptprc_ge2"):
        for dn, col_ in (("all", "all_cells"), ("tissue", "in_tissue"), ("ge10", "ge10_counts"), ("labelled", "labelled")):
            # patient-level: numerator restricted to the denominator set is in the per-cell table
            sub = C if dn == "all" else C[C["in_tissue"]] if dn == "tissue" else C[C["gene_counts"] >= 10] if dn == "ge10" else C[C["group"] == "labelled"]
            sig = sub["coarse"].isin(list(IMMUNE)) if nm == "immune_label" else sub["ptprc_counts"] >= (1 if nm == "ptprc_ge1" else 2)
            P[f"{nm}_pct_of_{dn}"] = P["patient"].map(100 * sig.groupby(sub["patient"]).mean())
    if os.path.exists(a.author):
        au = pd.read_csv(a.author, sep="\t", comment="#", dtype={"patient": str})
        P = P.merge(au, on="patient", how="left")
        from scipy.stats import spearmanr
        rows = []
        for c in [c for c in P.columns if "_pct_of_" in c]:
            d = P[["author_cd45_pct", c]].dropna()
            rows.append(dict(measure=c, patients=len(d), spearman=float(spearmanr(d.iloc[:, 0], d.iloc[:, 1]).correlation),
                             median_ratio_to_author=float((d[c] / d["author_cd45_pct"]).median()),
                             max_abs_diff_pct_points=float((d[c] - d["author_cd45_pct"]).abs().max())))
        pd.DataFrame(rows).to_csv(os.path.join(a.out, "denominators_vs_author.tsv"), sep="\t", index=False, float_format="%.4g")
    P.to_csv(os.path.join(a.out, "denominators_by_patient.tsv"), sep="\t", index=False, float_format="%.4g")
    # low-count summary
    ex = C[C["group"] != "labelled"]
    L = ex.groupby(["group", "lowcount_class"]).agg(cells=("unit_key", "size"), median_gene_counts=("gene_counts", "median"),
                                                     nucleus_present=("nucleus_present", "mean"), median_area=("cell_area_um2", "median"),
                                                     median_control_fraction=("control_fraction", "median"), in_tissue=("in_tissue", "mean"),
                                                     with_candidate_lineage=("candidate_lineage", lambda x: float((x != "none").mean()))).reset_index()
    lab = C[C["group"] == "labelled"]
    L = pd.concat([L, pd.DataFrame([dict(group="labelled (reference)", lowcount_class="", cells=len(lab),
                                         median_gene_counts=lab["gene_counts"].median(), nucleus_present=lab["nucleus_present"].mean(),
                                         median_area=lab["cell_area_um2"].median(), median_control_fraction=lab["control_fraction"].median(),
                                         in_tissue=lab["in_tissue"].mean(), with_candidate_lineage=float((lab["candidate_lineage"] != "none").mean()))])])
    L.to_csv(os.path.join(a.out, "lowcount_summary.tsv"), sep="\t", index=False, float_format="%.4g")
    ex.groupby(["group", "lowcount_class", "candidate_lineage"]).size().rename("cells").reset_index() \
        .to_csv(os.path.join(a.out, "lowcount_candidate_lineage.tsv"), sep="\t", index=False)
    # ambiguity by cluster and coarse class
    A_ = lab.groupby(["cluster", "coarse"]).agg(cells=("unit_key", "size"),
                                                confident=("confidence", lambda x: float((x == "confident").mean())),
                                                ambiguous=("confidence", lambda x: float((x == "ambiguous").mean())),
                                                weak=("confidence", lambda x: float((x == "weak").mean())),
                                                top_other_lineage=("other_lineage", lambda x: x[x != ""].value_counts().index[0] if (x != "").any() else ""),
                                                median_gene_counts=("gene_counts", "median")).reset_index()
    A_["cluster_n"] = pd.to_numeric(A_["cluster"], errors="coerce")
    A_.sort_values("cluster_n").drop(columns="cluster_n").to_csv(os.path.join(a.out, "ambiguity_by_cluster.tsv"), sep="\t", index=False, float_format="%.4g")
    lab.groupby(["patient", "coarse"])["confidence"].value_counts(normalize=True).unstack(fill_value=0).reset_index() \
        .to_csv(os.path.join(a.out, "ambiguity_by_patient.tsv"), sep="\t", index=False, float_format="%.4g")
    S = pd.DataFrame(spill)
    S.groupby(["test", "neighbour_bin"]).apply(lambda g: pd.Series(dict(cells=g["cells"].sum(),
                                               frac_signal=np.average(g["frac_signal"], weights=g["cells"])))).reset_index() \
        .to_csv(os.path.join(a.out, "spillover.tsv"), sep="\t", index=False, float_format="%.4g")
    S.to_csv(os.path.join(a.out, "spillover_by_section.tsv"), sep="\t", index=False, float_format="%.4g")
    I = pd.DataFrame(imp)
    I.to_csv(os.path.join(a.out, "exclusion_impact.tsv"), sep="\t", index=False, float_format="%.4g")
    if nic is not None:
        lab.groupby("niche").agg(cells=("unit_key", "size"), nb_excluded_frac_mean=("nb_excluded_frac", "mean"),
                                 ambiguous=("confidence", lambda x: float((x == "ambiguous").mean())),
                                 weak=("confidence", lambda x: float((x == "weak").mean())),
                                 epithelial_frac_change_addback=("nb_epithelial_frac_addback",
                                                                 lambda x: float((x - lab.loc[x.index, "nb_epithelial_frac"]).abs().mean()))) \
            .reset_index().to_csv(os.path.join(a.out, "exclusion_impact_by_niche.tsv"), sep="\t", index=False, float_format="%.4g")
    # marker specificity: detection rate of every marker gene (incl. the two left out) per coarse class
    pd.concat(spec).groupby(["gene", "coarse"])[["cells", "detected"]].sum().assign(rate=lambda d: d["detected"] / d["cells"])         .reset_index().pivot(index="gene", columns="coarse", values="rate").reset_index()         .to_csv(os.path.join(a.out, "markers_specificity.tsv"), sep="	", index=False, float_format="%.4f")
    pd.DataFrame([dict(lineage=k, genes=",".join(v)) for k, v in used.items()]).to_csv(os.path.join(a.out, "markers_used.tsv"), sep="\t", index=False)
    print("done ->", a.out)


if __name__ == "__main__":
    main()
