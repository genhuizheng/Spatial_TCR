#!/usr/bin/env python3
"""E2 QC figures on real data (for scientific review, not decoration). Output: --out/*.png + .pdf + geometry_examples.tsv

FigE1 annotation QC: a T-cell epithelial-marker detection by neighbour epithelial fraction (spillover);
      b SingleR-style centroid agreement per cluster; c HPV16 (>= 2 counts) in epithelial vs T cells per
      section with the authors' p16 status; d problem example: PTPRC >= 2 cells inside epithelial clusters
      (p12_run1, the section whose immune share the labels underestimate)
FigE2 TRB detection: a detection rate by within-section decile of each covariate; b odds ratio per SD of the
      full model (tile-clustered 95% CI); c probe detection per 1000 cells by owner / validity / chain
FigE3 geometry gallery: real TRB focal cells in five settings (epithelial island, sparse stroma, internal hole,
      dense T aggregate, tissue edge); left physical rings 1-3, right filtered-graph hops 1-3. Per example
      the shell sizes and overlaps go to geometry_examples.tsv
FigE4 B2 by statistical unit: observed difference (TCR - T) with two-stage bootstrap 95% CI, per unit, with
      the null 95% intervals of the section and clone-block nulls; all patients and without p9
FigE5 B1 robustness: ARI / NMI vs the reference K=8 run and LOPO transfer ARI ranges per setting; largest
      single-patient share per niche
"""
import argparse
import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.collections import LineCollection  # noqa: E402
from scipy.spatial import ConvexHull, cKDTree  # noqa: E402
from scipy.sparse import csgraph  # noqa: E402

import nbt_style as st  # noqa: E402
from xenium_shells import delaunay_adjacency, graph_members  # noqa: E402
from e1_figures import COARSE_COL, legend_patches, mapax, scatter  # noqa: E402

UNIT_COL = {"cell_weighted": st.PAL["tcr"], "clonotype_weighted": st.PAL["peptide"], "patient_weighted": st.PAL["model"]}


def fig_annotation(a, out):
    S = pd.read_csv(os.path.join(a.annot, "spillover.tsv"), sep="\t")
    CC = pd.read_csv(os.path.join(a.annot, "centroid_consistency_by_cluster.tsv"), sep="\t")
    H = pd.read_csv(os.path.join(a.annot, "hpv16_by_section_class.tsv"), sep="\t", dtype={"patient": str})
    sh = st.Sheet(7.2, 4.6)
    ax = sh.ax(0.55, 2.75, 1.6, 1.45); st.tidy(ax)
    s = S[S["test"].str.startswith("T:")].copy()
    s["lo"] = s["neighbour_bin"].str.extract(r"\[([\d.]+)").astype(float)
    s = s.sort_values("lo")
    ax.plot(range(len(s)), s["frac_signal"], "o-", color=st.PAL["tcr"], ms=3, lw=st.LW_MAIN)
    ax.set_xticks(range(len(s))); ax.set_xticklabels(["<.1", ".1-.25", ".25-.5", ".5-.75", ">=.75"][:len(s)], fontsize=st.FS_ANNOT)
    ax.set_xlabel("epithelial share of 24 um neighbours"); ax.set_ylabel("T cells with EPCAM/KRT7 >= 1")
    ax.set_title("spillover into T-labelled cells", loc="left")
    ax = sh.ax(2.75, 2.75, 1.9, 1.45); st.tidy(ax)
    cc = CC.sort_values("cluster")
    ax.bar(range(len(cc)), cc["agree"], color=[COARSE_COL.get(k, st.NEUTRAL) for k in cc["coarse"]], lw=0)
    ax.set_xticks(range(len(cc))); ax.set_xticklabels(cc["cluster"].astype(str), fontsize=st.FS_ANNOT)
    ax.set_ylim(0, 1.02); ax.axhline(1, **st.REF_KW)
    ax.set_xlabel("joint cluster"); ax.set_ylabel("profile agrees with own class")
    ax.set_title("centroid consistency (SingleR-style)", loc="left")
    ax = sh.ax(5.25, 2.75, 1.8, 1.45); st.tidy(ax)
    e = H[H["cls"] == "Epithelial"].set_index("section")["hpv16_ge2"]
    t = H[H["cls"] == "T"].set_index("section")["hpv16_ge2"]
    p16 = H.drop_duplicates("section").set_index("section")["p16_status"].fillna("not in Table 2")
    mk = {"Positive": ("o", st.PAL["model"]), "Negative": ("s", st.INK), "not_reported": ("^", st.NEUTRAL), "not in Table 2": ("x", st.NEUTRAL)}
    for k, (m, c) in mk.items():
        idx = [x for x in e.index if p16.get(x) == k]
        if idx:
            ax.scatter(t.reindex(idx), e.reindex(idx), marker=m, s=12, color=c if m == "x" else "none" if m != "o" else c,
                       edgecolors=c, lw=0.6, label=f"p16 {k}")
    ax.plot([0, 1], [0, 1], **st.REF_KW)
    ax.set_xlabel("T cells, HPV16 >= 2 counts"); ax.set_ylabel("epithelial cells, HPV16 >= 2")
    ax.set_title("HPV16 per section", loc="left")
    ax.legend(frameon=False, fontsize=st.FS_LEGEND, loc="lower right", handletextpad=0.2)
    # problem example
    import anndata as ad
    sec = "p12_run1"
    A = ad.read_h5ad(os.path.join(a.standard, sec, "expression.h5ad"), backed="r")
    o = A.obs[["x_um", "y_um"]]
    C = pd.read_parquet(a.annot_cells, columns=["unit_key", "coarse", "ptprc_counts", "group"]).set_index("unit_key").reindex(o.index)
    xy = o.to_numpy(float)
    epi_imm = ((C["coarse"] == "Epithelial") & (C["ptprc_counts"] >= 2)).to_numpy()
    tr = cKDTree(xy[epi_imm]); dens = np.array([len(h) for h in tr.query_ball_point(xy[epi_imm], 60)])
    f = np.where(epi_imm)[0][np.argmax(dens)]
    win = 120
    m = (np.abs(xy[:, 0] - xy[f, 0]) < win) & (np.abs(xy[:, 1] - xy[f, 1]) < win)
    ax = sh.ax(0.3, 0.12, 2.0, 2.0)
    scatter(ax, xy[m, 0], xy[m, 1], C["coarse"].map(COARSE_COL).fillna("#EEEEEE").to_numpy()[m], s=7)
    mm = m & epi_imm
    ax.scatter(xy[mm, 0], xy[mm, 1], s=14, facecolors="none", edgecolors=st.PAL["model"], lw=0.5)
    ax.set_xlim(xy[f, 0] - win, xy[f, 0] + win); ax.set_ylim(xy[f, 1] - win, xy[f, 1] + win)
    mapax(ax, f"{sec}: epithelial-labelled cells with PTPRC >= 2 (red rings)")
    ax.plot([xy[f, 0] - win + 8, xy[f, 0] - win + 58], [xy[f, 1] + win - 8] * 2, color=st.INK, lw=1)
    legend_patches(sh, 2.65, 2.2, [(k, v) for k, v in COARSE_COL.items()], ncol=1)
    ax = sh.ax(4.3, 0.45, 2.7, 1.55); st.tidy(ax)
    hh = H[H["cls"].isin(["Epithelial", "T", "Fibroblast", "Myeloid"])].pivot_table(index="patient", columns="cls", values="hpv16_ge2", aggfunc="mean")
    hh = hh.loc[sorted(hh.index, key=int)]
    w = 0.2
    for i, ccls in enumerate(["Epithelial", "T", "Fibroblast", "Myeloid"]):
        ax.bar(np.arange(len(hh)) + (i - 1.5) * w, hh[ccls], width=w, color=COARSE_COL[ccls], lw=0, label=ccls)
    ax.set_xticks(range(len(hh))); ax.set_xticklabels([f"p{p}\n{p16_pat(H, p)}" for p in hh.index], fontsize=st.FS_ANNOT)
    ax.set_ylabel("cells with HPV16 >= 2"); ax.set_title("HPV16 by patient and class (p16 from Suppl. Table 2)", loc="left")
    ax.set_ylim(0, 1.25)
    ax.legend(frameon=False, fontsize=st.FS_LEGEND, ncol=4, loc="upper right")
    for L, x, y in (("a", 0.02, 4.55), ("b", 2.3, 4.55), ("c", 4.75, 4.55), ("d", 0.02, 2.42), ("e", 3.85, 2.42)):
        sh.panel(L, x, y)
    sh.save(Path(out), "FigE1_annotation_QC")


def p16_pat(H, p):
    v = H.loc[H["patient"] == p, "p16_status"].dropna()
    return {"Positive": "p16+", "Negative": "p16-", "not_reported": "n.r."}.get(v.iat[0] if len(v) else "", "-")


def fig_detection(a, out):
    D = pd.read_csv(os.path.join(a.tcr, "detect_by_decile.tsv"), sep="\t")
    G = pd.read_csv(os.path.join(a.tcr, "detect_glm.tsv"), sep="\t")
    P = pd.read_csv(os.path.join(a.tcr, "probe_detection_summary.tsv"), sep="\t")
    sh = st.Sheet(7.2, 3.0)
    covs = ["gene_counts", "TRBC", "TRAC", "cell_area_um2", "n_T_r", "epi_frac_r", "distance_to_tissue_edge_um", "propensity"]
    cols = plt.get_cmap("tab10")
    ax = sh.ax(0.5, 0.55, 2.2, 2.1); st.tidy(ax)
    for i, v in enumerate(covs):
        d = D[D["covariate"] == v]
        ax.plot(d["decile"], d["rate"], "-o", ms=2, lw=0.8, color=cols(i), label=v)
    ax.set_xlabel("within-section decile"); ax.set_ylabel("TRB-tier detection rate (T cells)")
    ax.set_title("detection by covariate decile", loc="left")
    ax.legend(frameon=False, fontsize=st.FS_ANNOT, loc="upper left", ncol=1)
    g = G[(G["model"] == "TRB_full") & (G["cluster"] == "tile")].dropna(subset=["or_per_sd"])
    ax = sh.ax(3.55, 0.55, 1.5, 2.1); st.tidy(ax)
    y = np.arange(len(g))[::-1]
    ax.errorbar(g["or_per_sd"], y, xerr=[g["or_per_sd"] - g["ci_lo"], g["ci_hi"] - g["or_per_sd"]], fmt="o", ms=2.5,
                color=st.PAL["model"], lw=st.LW_ERR, capsize=1.5)
    ax.axvline(1, **st.REF_KW); ax.set_xscale("log")
    ax.set_yticks(y); ax.set_yticklabels(g["term"], fontsize=st.FS_ANNOT)
    ax.set_xlabel("odds ratio per SD (tile-clustered 95% CI)")
    ax.set_title("full model, section FE", loc="left")
    ax = sh.ax(5.7, 0.55, 1.4, 2.1); st.tidy(ax)
    P["lab"] = np.where(P["owner"] == "own", "own " + np.where(P["valid"], "valid ", "invalid ") + P["chain"], "other-patient " + P["chain"])
    y = np.arange(len(P))
    ax.barh(y - 0.2, P["rate_T_per_1000"], height=0.38, color=st.PAL["tcr"], lw=0, label="T cells")
    ax.barh(y + 0.2, P["rate_nonT_per_1000"], height=0.38, color=st.NEUTRAL, lw=0, label="non-T cells")
    ax.set_yticks(y); ax.set_yticklabels(P["lab"], fontsize=st.FS_ANNOT)
    ax.set_xlim(0, 1.3 * P[["rate_T_per_1000", "rate_nonT_per_1000"]].to_numpy().max())
    ax.set_xlabel("cells >= 1 count per 1000, per probe")
    ax.legend(frameon=False, fontsize=st.FS_ANNOT, loc="center right")
    ax.set_title("probe identity", loc="left")
    sh.panel("a", 0.02, 2.95); sh.panel("b", 2.9, 2.95); sh.panel("c", 5.1, 2.95)
    sh.save(Path(out), "FigE2_TRB_detection")


def pick_examples(a):
    E = pd.read_parquet(os.path.join(a.tcr, "tcr_environment.parquet"))
    E = E[E["tier_TRB"]].drop_duplicates("unit_key").copy()
    cov = pd.read_parquet(os.path.join(a.tcr, "cell_covariates.parquet"))
    ex = {}
    ex["dense T aggregate"] = E.loc[E["n_T_r"].idxmax(), "unit_key"]
    sp = E[(E["epi_frac_r"] < 0.2) & (E["distance_to_tissue_edge_um"] > 100)]
    ex["sparse stroma"] = sp.loc[sp["n_cells_r"].idxmin(), "unit_key"] if len(sp) else None
    hull_d = {}
    for s, g in cov.groupby("section"):
        xy = g[["x_um", "y_um"]].to_numpy(float)
        hu = ConvexHull(xy)
        eq = hu.equations   # inside the hull every facet value is <= 0; distance to the hull = -max
        hull_d.update(dict(zip(g["unit_key"], -(xy @ eq[:, :2].T + eq[:, 2]).max(axis=1))))
    E["hull_distance_um"] = E["unit_key"].map(hull_d)
    hole = E[(E["distance_to_tissue_edge_um"] < 30) & (E["hull_distance_um"] > 300)]
    ex["internal hole"] = hole.loc[hole["distance_to_tissue_edge_um"].idxmin(), "unit_key"] if len(hole) else None
    edg = E[(E["hull_distance_um"] < 60)]
    ex["tissue edge"] = edg.loc[edg["distance_to_tissue_edge_um"].idxmin(), "unit_key"] if len(edg) else None
    return E, ex


def fig_geometry(a, out):
    import anndata as ad
    E, ex = pick_examples(a)
    annot = pd.read_parquet(a.annot_cells, columns=["unit_key", "coarse"]).set_index("unit_key")["coarse"]
    # island: a TRB cell next to a small epithelial component of the filtered graph (searched in sections with TRB cells)
    cache, rows = {}, []

    def section(sec):
        if sec in cache:
            return cache[sec]
        o = ad.read_h5ad(os.path.join(a.standard, sec, "expression.h5ad"), backed="r").obs[["x_um", "y_um"]]
        xy = o.to_numpy(float)
        tree = cKDTree(xy); occ = float(np.quantile(tree.query(xy, k=2)[0][:, 1], 0.99))
        A_, _, _, _ = delaunay_adjacency(xy, None, "cellcharter+gap", 99.0, occ, tree)
        w = json.load(open(os.path.join(a.shells, sec, "shells", "config.json")))["width_um"]
        co = annot.reindex(o.index).fillna("excluded").to_numpy()
        cache[sec] = (o, xy, tree, A_, w, co)
        return cache[sec]
    best = None
    for sec in E["section"].value_counts().index[:6]:
        o, xy, tree, A_, w, co = section(sec)
        ep = np.where(co == "Epithelial")[0]
        sub = A_[ep][:, ep]
        nc, lab = csgraph.connected_components(sub, directed=False)
        size = np.bincount(lab)
        small = (size[lab] >= 10) & (size[lab] <= 300)
        if not small.any():
            continue
        t2 = cKDTree(xy[ep[small]])
        e = E[E["section"] == sec]
        d, j = t2.query(e[["x_um", "y_um"]].to_numpy(float))
        ok = d < 30
        if ok.any():
            k = np.argmin(np.where(ok, size[lab[small]][j], 1e9))
            comp = lab[small][j][k]
            cand = (size[lab[small]][j][k], e["unit_key"].iat[k], ep[lab == comp])
            best = cand if best is None or cand[0] < best[0] else best
    ex = {"epithelial island": best[1] if best else None, **ex}
    order = ["epithelial island", "sparse stroma", "internal hole", "dense T aggregate", "tissue edge"]
    sh = st.Sheet(7.2, 9.4)
    trb = set(E["unit_key"])
    for i, name in enumerate(order):
        key = ex.get(name)
        y0 = 9.4 - (i + 1) * 1.82
        if key is None:
            sh.text(0.3, y0 + 0.9, f"{name}: no example found", fontsize=st.FS_ANNOT)
            continue
        sec = key.split(":")[1]
        o, xy, tree, A_, w, co = section(sec)
        f = o.index.get_loc(key)
        r_, c_, d_ = graph_members(A_, xy, np.array([f]), 3)
        hop = r_ % 4
        dd = np.linalg.norm(xy - xy[f], axis=1)
        ring = np.where(dd > 0, np.maximum(np.ceil(dd / w - 1e-9), 1), 0).astype(int)
        ring[f] = 0
        win = max(3 * w, float(d_.max()) if len(d_) else 0) + 15
        m = (np.abs(xy[:, 0] - xy[f, 0]) < win) & (np.abs(xy[:, 1] - xy[f, 1]) < win)
        mi = np.where(m)[0]
        Aw = A_[mi][:, mi].tocoo()
        segs = [(xy[mi[u]], xy[mi[v]]) for u, v in zip(Aw.row, Aw.col) if u < v]
        for j, scheme in enumerate(("physical", "graph")):
            ax = sh.ax(0.35 + j * 2.35, y0, 1.6, 1.6)
            if scheme == "graph":
                ax.add_collection(LineCollection(segs, colors=st.GUIDE, linewidths=0.35, zorder=0))
            scatter(ax, xy[m, 0], xy[m, 1], pd.Series(co[m]).map(COARSE_COL).fillna("#EEEEEE").to_numpy(), s=8)
            if name == "epithelial island" and best is not None:
                ax.scatter(xy[best[2], 0], xy[best[2], 1], s=14, facecolors="none", edgecolors=st.PAL["peptide"], lw=0.5)
            istrb = o.index[m].isin(trb)
            ax.scatter(xy[m][istrb, 0], xy[m][istrb, 1], marker="x", s=8, color="black", lw=0.4)
            if scheme == "physical":
                for k in (1, 2, 3):
                    ax.add_patch(plt.Circle(xy[f], k * w, fill=False, lw=0.5, color=st.RULE, ls=st.DASH))
            else:
                for h, mk in ((1, "o"), (2, "s"), (3, "^")):
                    sel = c_[hop == h]
                    ax.scatter(xy[sel, 0], xy[sel, 1], s=16, facecolors="none", edgecolors=st.INK, lw=0.4, marker=mk)
            ax.scatter([xy[f, 0]], [xy[f, 1]], marker="*", s=55, color=st.PAL["model"], zorder=6)
            ax.set_xlim(xy[f, 0] - win, xy[f, 0] + win); ax.set_ylim(xy[f, 1] - win, xy[f, 1] + win)
            mapax(ax, f"{name}: {scheme}" + (f" rings w={w:.1f} um" if scheme == "physical" else " hops 1-3 (filtered)")
                  + (f"; component {best[0]} cells (brown rings)" if name == "epithelial island" and scheme == "physical" and best else ""))
        rec = dict(example=name, unit_key=key, section=sec, ring_width_um=w,
                   distance_to_tissue_edge_um=float(E.set_index("unit_key").loc[key, "distance_to_tissue_edge_um"]),
                   n_cells_r=float(E.set_index("unit_key").loc[key, "n_cells_r"]),
                   epi_frac_r=float(E.set_index("unit_key").loc[key, "epi_frac_r"]))
        for k in (1, 2, 3):
            P_ = set(np.where(ring == k)[0]); G_ = set(c_[hop == k])
            rec[f"shell{k}_physical_cells"] = len(P_); rec[f"shell{k}_graph_cells"] = len(G_)
            rec[f"shell{k}_jaccard"] = len(P_ & G_) / max(len(P_ | G_), 1)
            rec[f"shell{k}_graph_max_um"] = float(d_[hop == k].max()) if (hop == k).any() else np.nan
            rec[f"shell{k}_physical_empty"] = len(P_) == 0
        rows.append(rec)
        tx = 5.15
        sh.text(tx, y0 + 1.45, f"{name} ({sec})", fontsize=st.FS_TITLE)
        for k_, line in enumerate([f"tissue edge {rec['distance_to_tissue_edge_um']:.0f} um", f"{rec['n_cells_r']:.0f} cells within 30 um",
                                   f"epithelial share {rec['epi_frac_r']:.2f}", "shell  phys  graph  Jaccard  graph max"] +
                                  [f"{k}        {rec[f'shell{k}_physical_cells']:>3}     {rec[f'shell{k}_graph_cells']:>3}      "
                                   f"{rec[f'shell{k}_jaccard']:.2f}      {rec[f'shell{k}_graph_max_um']:.0f} um" for k in (1, 2, 3)]):
            sh.text(tx, y0 + 1.25 - k_ * st.leading(st.FS_ANNOT), line, fontsize=st.FS_ANNOT, color=st.SUBTLE)
    legend_patches(sh, 5.15, 0.75, [(k, v) for k, v in COARSE_COL.items()] + [("TRB TCR cell", dict(marker="x", color="black", ms=4, lw=0))], ncol=2)
    sh.save(Path(out), "FigE3_geometry_gallery")
    pd.DataFrame(rows).to_csv(os.path.join(out, "geometry_examples.tsv"), sep="\t", index=False, float_format="%.4g")


def fig_units(a, out):
    R = pd.read_csv(os.path.join(a.tcr, "units_tests.tsv"), sep="\t")
    feats = ["tmo_inside", "tmo_inside_edge_gt50um", "tni_tumour", "tni_tumour_alt_map", "nni_boundary",
             "epi_frac_r", "epi_frac_ge_0.3", "epi_frac_ge_0.5", "epi_frac_ge_0.7"] + sorted(f for f in R["feature"].unique() if f.startswith("niche_"))
    feats = [f for f in feats if f in set(R["feature"])]
    sh = st.Sheet(7.2, 4.4)
    for j, sub in enumerate(("all_patients", "without_p9")):
        ax = sh.ax(1.45 + j * 2.95, 0.5, 2.5, 3.35); st.tidy(ax)
        for k, u in enumerate(("cell_weighted", "clonotype_weighted", "patient_weighted")):
            r = R[(R["subset"] == sub) & (R["unit"] == u)]
            sec = r[r["null"] == "section"].set_index("feature").reindex(feats)
            cb = r[r["null"] == "clone_block"].set_index("feature").reindex(feats)
            y = np.arange(len(feats))[::-1] + (1 - k) * 0.25
            ax.hlines(y, sec["null_lo"], sec["null_hi"], color=st.GUIDE, lw=3.2, zorder=0)
            ax.hlines(y, cb["null_lo"], cb["null_hi"], color=st.NEUTRAL, lw=0.8, zorder=1)
            ax.errorbar(sec["observed"], y, xerr=[sec["observed"] - sec["boot_ci_lo"], sec["boot_ci_hi"] - sec["observed"]],
                        fmt="o", ms=2.3, color=UNIT_COL[u], lw=st.LW_ERR, capsize=1, label=u.replace("_", " "), zorder=3)
        ax.axvline(0, **st.REF_KW)
        ax.set_yticks(np.arange(len(feats))[::-1]); ax.set_yticklabels(feats if j == 0 else [], fontsize=st.FS_ANNOT)
        ax.set_xlabel("TCR - T (difference in share or mean)")
        n = R[(R["subset"] == sub)]["n_patients"].iat[0]
        ax.set_title(f"{sub.replace('_', ' ')} ({n} patients)", loc="left")
        if j == 0:
            mk_ = lambda c: dict(marker="o", color="none", markerfacecolor=c, markeredgecolor="none", ms=4)  # noqa: E731
            legend_patches(sh, 1.45, 4.38, [(u.replace("_", " "), mk_(c)) for u, c in UNIT_COL.items()], ncol=3)
    sh.text(1.45, 0.08, "dots: observed with bootstrap 95% CI (patients, then clonotypes); wide grey: section-null 95%; thin grey: clone-block null 95%",
            fontsize=st.FS_ANNOT, color=st.SUBTLE)
    sh.save(Path(out), "FigE4_B2_units")


def fig_b1(a, out):
    S = pd.read_csv(os.path.join(a.b1, "b1_variant_summary.tsv"), sep="\t")
    P = pd.read_csv(os.path.join(a.b1, "b1_patient_share.tsv"), sep="\t")
    sh = st.Sheet(7.2, 2.6)
    ax = sh.ax(0.9, 0.5, 2.6, 1.8); st.tidy(ax)
    y = np.arange(len(S))[::-1]
    ax.scatter(S["ari_vs_ref"], y, s=10, color=st.PAL["tcr"], label="ARI vs reference")
    ax.scatter(S["nmi_vs_ref"], y, s=10, marker="s", facecolors="none", edgecolors=st.PAL["tcr"], lw=0.6, label="NMI vs reference")
    ax.hlines(y, S["lopo_ari_min_lo"], S["lopo_ari_min_hi"], color=st.PAL["model"], lw=1.2)
    ax.scatter(S["lopo_ari_min"], y, s=10, marker="|", color=st.PAL["model"], label="LOPO min ARI (range over repeats)")
    ax.set_yticks(y); ax.set_yticklabels(S["run"], fontsize=st.FS_ANNOT); ax.set_xlim(0, 1.02)
    ax.legend(frameon=False, fontsize=st.FS_ANNOT, loc="center left"); ax.set_title("agreement with the reference K=8 run", loc="left")
    ax = sh.ax(4.4, 0.5, 2.6, 1.8); st.tidy(ax)
    for i, (run, g) in enumerate(P.groupby("run", sort=False)):
        ax.scatter(np.full(len(g), i), g["largest_patient_share"], s=6, color=st.PAL["tcr"] if run == "reference" else st.NEUTRAL)
    ax.set_xticks(range(P["run"].nunique())); ax.set_xticklabels(list(P.groupby("run", sort=False).groups), rotation=35, ha="right",
                                                              fontsize=st.FS_ANNOT)
    ax.set_ylabel("largest single-patient share"); ax.set_title("patient specificity of niches", loc="left")
    sh.panel("a", 0.02, 2.55); sh.panel("b", 3.7, 2.55)
    sh.save(Path(out), "FigE5_B1_robustness")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--standard", required=True)
    ap.add_argument("--annot", required=True, help="e2_annotation run folder")
    ap.add_argument("--tcr", required=True, help="e2_tcr run folder")
    ap.add_argument("--b1", required=True, help="e2_b1 comparison folder")
    ap.add_argument("--shells", required=True, help="xenium_shells run (per-section shells/config.json)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--only", default="annotation,detection,geometry,units,b1")
    a = ap.parse_args()
    a.annot_cells = os.path.join(a.annot, "cell_annotation_confidence.parquet")
    os.makedirs(a.out, exist_ok=True)
    st.apply()
    for k, fn in (("annotation", fig_annotation), ("detection", fig_detection), ("geometry", fig_geometry), ("units", fig_units), ("b1", fig_b1)):
        if k in a.only.split(","):
            fn(a, a.out)
            print(k, "done", flush=True)


if __name__ == "__main__":
    main()
