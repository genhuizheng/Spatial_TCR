#!/usr/bin/env python3
"""E1 review figures on real data (for scientific review, not decoration). Output: --out/*.png + .pdf

Fig1  graph-shell failure and repair:
      a  per-hop p95 of the farthest member distance (median over sections), legacy vs filtered
      b  legacy graph: one focal cell's hops 1-8 on the whole section (long edges send hops across gaps)
      c  the same focal cell with the filtered graph
Fig2  whole-section maps for representative sections: coarse cell type | legacy K=10 niche | unified K=8 niche |
      boundaries from the K=8 run (tumour-mass outline border, red where it lies on the tissue edge;
      epithelial/non-epithelial niche interface; TRB TCR-bearing cells). p12_run1 is the failure case: the
      legacy run gives it one patient-specific niche.
Fig3  TCR-centred zoom: a p9 TRB focal cell (CDR3 --cdr3) with physical rings, filtered graph hops 1-3,
      boundaries and the other TCR-bearing cells; b ring composition (coarse types) out to 250 um
Fig4  TRA specificity: mean T-cell detection rate of each patient's own vs other patients' probes
      (section patient x probe owner), TRA and TRB; detection vs T-cell transcript depth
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

import nbt_style as st  # noqa: E402
from xenium_shells import delaunay_adjacency, graph_members  # noqa: E402
from scipy.spatial import cKDTree  # noqa: E402

COARSE_COL = {"T": "#2C6E9B", "B_plasma": "#7FB3D5", "Myeloid": "#B4702A", "Fibroblast": "#4E8A6B",
              "Endothelial": "#A8C686", "Epithelial": "#D9C9B0", "exclude": "#EEEEEE"}
NICHE_COL = ["#8C6D31", "#C49A6C", "#6B8E9F", "#D6B37A", "#9FB7A3", "#B9A0C8", "#7F9C6B", "#E0A458", "#5A7DA8", "#C46F6F",
             "#7A7A7A", "#A3C4BC", "#D4A5A5", "#9E9AC8", "#BDBDBD", "#F2C14E"]


def load_section(std, sec, cmap):
    import anndata as ad
    o = ad.read_h5ad(os.path.join(std, sec, "expression.h5ad"), backed="r").obs
    o = o[["x_um", "y_um", "cell_type", "cluster", "patient"]].copy()
    o["coarse"] = o["cluster"].astype(str).str.replace(r"\.0$", "", regex=True).map(cmap).fillna("exclude")
    return o


def scatter(ax, x, y, c, s=0.15, **kw):
    ax.scatter(x, y, c=c, s=s, lw=0, rasterized=True, **kw)


def mapax(ax, title):
    ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_title(title, fontsize=st.FS_TITLE, loc="left")
    ax.invert_yaxis()


def scalebar(ax, um=500):
    x0, x1 = ax.get_xlim(); y0, y1 = ax.get_ylim()
    xa = min(x0, x1) + 0.05 * abs(x1 - x0); ya = max(y0, y1) - 0.04 * abs(y1 - y0)
    ax.plot([xa, xa + um], [ya, ya], color=st.INK, lw=1.0)
    ax.text(xa + um / 2, ya - 0.015 * abs(y1 - y0), f"{um} um", ha="center", va="bottom", fontsize=st.FS_ANNOT)


def legend_patches(sh, x, y, items, ncol, fs=None, marker="s"):
    """Frameless legend placed in figure inches; items = [(label, colour or dict(marker=..,...))]."""
    from matplotlib.lines import Line2D
    h = []
    for lab, c in items:
        kw = c if isinstance(c, dict) else dict(marker=marker, color="none", markerfacecolor=c, markeredgecolor="none", ms=4)
        h.append(Line2D([], [], ls="none", label=lab, **kw))
    sh.fig.legend(handles=h, loc="upper left", bbox_to_anchor=(x / sh.W, y / sh.H), ncol=ncol,
                  fontsize=fs or st.FS_LEGEND, frameon=False, handletextpad=0.3, columnspacing=0.9, borderaxespad=0)


def fig1(a, out, cmap):
    H = pd.read_csv(os.path.join(a.new_shells, "compare", "graph_shell_compare_by_hop.tsv"), sep="\t")
    g = H.groupby("hop")[["old_dist_max_p95", "new_dist_max_p95"]].median()
    sec = a.fail_section
    R = pd.read_csv(os.path.join(a.old_shells, sec, "shells", "shells_graph_rows.tsv"), sep="\t", dtype={"focal_cell_id": str})
    cand = R[(R["shell"] <= 6) & (R["dist_max_um"] > 1000)]
    fid = cand.sort_values("shell").iloc[0]["focal_cell_id"] if len(cand) else R["focal_cell_id"].iat[0]
    o = load_section(a.std, sec, cmap)
    xy = o[["x_um", "y_um"]].to_numpy(float)
    f = int(np.where(o.index.str.endswith(":" + fid))[0][0])
    tree = cKDTree(xy)
    occ = float(np.quantile(tree.query(xy, k=2)[0][:, 1], 0.99))
    A_old, L_old, _, _ = delaunay_adjacency(xy, None, "none")
    A_new, _, _, q = delaunay_adjacency(xy, None, "cellcharter+gap", 99.0, occ, tree)
    sh = st.Sheet(7.2, 2.9)
    ax = sh.ax(0.55, 0.45, 1.7, 2.0); st.tidy(ax)
    ax.plot(g.index, g["old_dist_max_p95"], color=st.NEUTRAL, lw=st.LW_MAIN, label="legacy (no filter)")
    ax.plot(g.index, g["new_dist_max_p95"], color=st.PAL["model"], lw=st.LW_MAIN, label="p99 + empty-space filter")
    ax.set_yscale("log"); ax.set_xlabel("graph hop"); ax.set_ylabel("p95 farthest member (um)\nmedian over 17 sections")
    ax.legend(fontsize=st.FS_LEGEND, loc="upper left", frameon=False)
    sh.panel("a", 0.02, 2.88)
    res = {}
    axb = None
    for j, (A_, lab) in enumerate(((A_old, "legacy graph, whole section"), (A_new, "filtered graph, 500 um window"))):
        ax = sh.ax(2.75 + j * 2.15, 0.25, 2.0, 2.25)
        r, c, d = graph_members(A_, xy, np.array([f]), 8)
        hop = r % 9
        res[lab] = float(d.max())
        if j == 0:
            axb = ax
            scatter(ax, xy[:, 0], xy[:, 1], "#E3E6E8", s=0.05)
            Au = A_old.tocoo(); m = Au.row < Au.col
            ln = np.linalg.norm(xy[Au.row[m]] - xy[Au.col[m]], axis=1)
            long_ = ln > 250
            segs = np.stack([xy[Au.row[m][long_]], xy[Au.col[m][long_]]], axis=1)
            ax.add_collection(LineCollection(segs, colors=st.PAL["model"], linewidths=0.25, alpha=0.6))
            s_ = 0.6
        else:
            win = 250
            mm = (np.abs(xy[:, 0] - xy[f, 0]) < win) & (np.abs(xy[:, 1] - xy[f, 1]) < win)
            scatter(ax, xy[mm, 0], xy[mm, 1], "#E3E6E8", s=2)
            s_ = 3
        sc = ax.scatter(xy[c, 0], xy[c, 1], c=hop, cmap="viridis_r", vmin=1, vmax=8, s=s_, lw=0, rasterized=True)
        ax.scatter([xy[f, 0]], [xy[f, 1]], marker="*", s=30, color=st.PAL["model"], zorder=5)
        if j == 1:
            ax.set_xlim(xy[f, 0] - win, xy[f, 0] + win); ax.set_ylim(xy[f, 1] - win, xy[f, 1] + win)
        mapax(ax, f"{lab}\nhops 1-8 reach {d.max():.0f} um")
        scalebar(ax, 1000 if j == 0 else 100)
        sh.panel("bc"[j], 2.6 + j * 2.15, 2.88)
    sh.text(2.75, 0.12, "red lines: legacy edges > 250 um", fontsize=st.FS_SUB, color=st.PAL["model"], va="top")
    cb = sh.ax(7.0, 0.5, 0.06, 1.2); plt.colorbar(sc, cax=cb); cb.set_title("hop", fontsize=st.FS_SUB)
    sh.save(Path(out), "Fig1_graph_shell_repair")
    return dict(fail_section=sec, focal=fid, hop8_max_um=res, filter_qc=q)


def niche_colours(names):
    # semantic: each K=8 niche takes the colour of its dominant coarse type (epithelial niches in browns/grey-violet)
    sem = {"Epithelial core": "#8C6D31", "Epithelial, immune-admixed": "#C49A6C", "Epithelial-stroma admixed (near cut)": "#9E8FB2",
           "Fibroblast stroma": COARSE_COL["Fibroblast"], "Vascular (endothelial-rich)": COARSE_COL["Endothelial"],
           "T-cell-rich": COARSE_COL["T"], "Myeloid-rich": COARSE_COL["Myeloid"], "B/plasma-rich lymphoid aggregate": COARSE_COL["B_plasma"]}
    return {int(r.niche): sem.get(r.name, NICHE_COL[i % len(NICHE_COL)]) for i, r in enumerate(names.itertuples())}


def fig2(a, out, cmap, sections):
    nic = pd.read_csv(os.path.join(a.niches, "niches.tsv.gz"), sep="\t", dtype={"unit_key": str}).set_index("unit_key")["niche"]
    nnew = pd.read_csv(os.path.join(a.niches_new, "niches.tsv.gz"), sep="\t", dtype={"unit_key": str}).set_index("unit_key")["niche"]
    nm_new = pd.read_csv(a.names_new, sep="\t", comment="#")
    col_new = niche_colours(nm_new)
    O = pd.read_parquet(os.path.join(a.b2, "b2_observations.parquet"), columns=["unit_key", "section", "tier_TRB"])
    trb = set(O.loc[O["tier_TRB"], "unit_key"])
    n = len(sections)
    rowh, leg = 1.85, 1.0
    sh = st.Sheet(7.2, rowh * n + leg + 0.15)
    info = {}
    for i, sec in enumerate(sections):
        o = load_section(a.std, sec, cmap)
        B = pd.read_parquet(os.path.join(a.boundaries_new, sec, "boundaries.parquet")).set_index("unit_key")
        y0 = leg + rowh * (n - 1 - i)
        x, y = o["x_um"].to_numpy(), o["y_um"].to_numpy()
        cols = [sh.ax(0.12 + j * 1.78, y0, 1.68, rowh - 0.3) for j in range(4)]
        scatter(cols[0], x, y, o["coarse"].map(COARSE_COL).to_numpy())
        mapax(cols[0], f"{sec}\ncoarse cell type"); scalebar(cols[0])
        nn = nic.reindex(o.index)
        scatter(cols[1], x, y, np.array([NICHE_COL[int(v) % len(NICHE_COL)] if pd.notna(v) else "#EEEEEE" for v in nn]))
        mapax(cols[1], "\nlegacy K=10 niche (9-class)")
        nn = nnew.reindex(o.index)
        scatter(cols[2], x, y, np.array([col_new.get(int(v), "#EEEEEE") if pd.notna(v) else "#EEEEEE" for v in nn]))
        mapax(cols[2], "\nunified K=8 niche (coarse)")
        ax = cols[3]
        scatter(ax, x, y, "#E3E6E8")
        bb = B.reindex(o.index)
        bord = (bb["tmo_region"] == "Border").to_numpy()
        edge = bb["tmo_border_on_tissue_edge"].fillna(False).to_numpy().astype(bool)
        iface = bb["tni_interface"].fillna(False).to_numpy().astype(bool)
        scatter(ax, x[iface], y[iface], "#E0A458", s=0.4)
        scatter(ax, x[bord & ~edge], y[bord & ~edge], st.PAL["mutation"], s=1.2)
        scatter(ax, x[bord & edge], y[bord & edge], st.PAL["model"], s=1.2)
        t_ = o.index.isin(trb)
        ax.scatter(x[t_], y[t_], s=1.5, color="black", lw=0, rasterized=True)
        tni = bb["tni_compartment"].dropna().iloc[0] if bb["tni_compartment"].notna().any() else "n/a"
        mapax(ax, f"boundaries; TRB cells {t_.sum()}\n" + ("no epithelial region" if tni == "no_tumour_region" else
                                                          f"border on tissue edge {edge.sum()}/{bord.sum()}"))
        info[sec] = dict(trb_cells=int(t_.sum()), tmo_border=int(bord.sum()), tmo_border_on_edge=int(edge.sum()),
                         tni_interface=int(iface.sum()))
    legend_patches(sh, 0.12, leg - 0.05, [(k, v) for k, v in COARSE_COL.items()], ncol=1)
    sh.text(1.9, leg - 0.08, "legacy K=10 colours arbitrary;\nnames: xenium_niches_K10_names.tsv", fontsize=st.FS_SUB,
            color=st.SUBTLE, va="top")
    legend_patches(sh, 3.68, leg - 0.05, [(f"{r.niche} {r.name}", col_new[int(r.niche)]) for r in nm_new.itertuples()], ncol=1)
    legend_patches(sh, 5.46, leg - 0.05, [("tumour-mass outline border", st.PAL["mutation"]),
                                          ("  same, on tissue edge", st.PAL["model"]),
                                          ("epithelial/non-epithelial\nniche interface (K=8)", "#E0A458"),
                                          ("TRB TCR-bearing cell", "black")], ncol=1)
    sh.save(Path(out), "Fig2_section_maps")
    return info


def fig3(a, out, cmap):
    O = pd.read_parquet(os.path.join(a.b2, "b2_observations.parquet"))
    O = O[O["tier_TRB"] & (O["cdr3_aa"] == a.cdr3)]
    sec = O["section"].value_counts().idxmax()
    o = load_section(a.std, sec, cmap)
    xy = o[["x_um", "y_um"]].to_numpy(float)
    kO = O[O["section"] == sec]["unit_key"].unique()
    idx = o.index.get_indexer(kO)
    # focal = the clonotype cell with the most same-clonotype cells within 100 um
    t = cKDTree(xy[idx]); cnt = np.array([len(t.query_ball_point(xy[i], 100)) for i in idx])
    f = int(idx[np.argmax(cnt)])
    tree = cKDTree(xy); occ = float(np.quantile(tree.query(xy, k=2)[0][:, 1], 0.99))
    A_, _, _, _ = delaunay_adjacency(xy, None, "cellcharter+gap", 99.0, occ, tree)
    r, c, d = graph_members(A_, xy, np.array([f]), 3)
    B = pd.read_parquet(os.path.join(a.boundaries_new, sec, "boundaries.parquet")).set_index("unit_key").reindex(o.index)
    cfg = json.load(open(os.path.join(a.new_shells, sec, "shells", "config.json")))
    w = cfg["width_um"]
    win = 130
    m = (np.abs(xy[:, 0] - xy[f, 0]) < win) & (np.abs(xy[:, 1] - xy[f, 1]) < win)
    sh = st.Sheet(7.2, 3.4)
    ax = sh.ax(0.05, 0.1, 3.0, 3.0)
    scatter(ax, xy[m, 0], xy[m, 1], o["coarse"].map(COARSE_COL).to_numpy()[m], s=9)
    for k in range(2, int(250 / w) + 1, 2):
        ax.add_patch(plt.Circle(xy[f], k * w, fill=False, lw=0.3, color=st.RULE, ls=st.DASH))
    hop = r % 4
    for h, mk in ((1, "o"), (2, "s"), (3, "^")):
        sel = c[hop == h]
        ax.scatter(xy[sel, 0], xy[sel, 1], s=14, facecolors="none", edgecolors=st.INK, lw=0.35, marker=mk)
    bord = (B["tmo_region"] == "Border").to_numpy() & m
    iface = B["tni_interface"].fillna(False).to_numpy().astype(bool) & m
    ax.scatter(xy[iface, 0], xy[iface, 1], s=2, color="#E0A458")
    ax.scatter(xy[bord, 0], xy[bord, 1], s=4, color=st.PAL["mutation"])
    allT = pd.read_parquet(os.path.join(a.b2, "b2_observations.parquet"), columns=["unit_key", "tier_TRB", "cdr3_aa"])
    other = o.index.isin(allT.loc[allT["tier_TRB"], "unit_key"]) & m
    same = o.index.isin(kO) & m
    ax.scatter(xy[other, 0], xy[other, 1], s=10, marker="x", color="black", lw=0.5)
    ax.scatter(xy[same, 0], xy[same, 1], s=18, marker="D", facecolors="none", edgecolors=st.PAL["model"], lw=0.7)
    ax.scatter([xy[f, 0]], [xy[f, 1]], marker="*", s=60, color=st.PAL["model"], zorder=6)
    ax.set_xlim(xy[f, 0] - win, xy[f, 0] + win); ax.set_ylim(xy[f, 1] - win, xy[f, 1] + win)
    mapax(ax, f"{sec}: TRB {a.cdr3} focal cell (star); rings every {2 * w:.0f} um")
    ax.plot([xy[f, 0] - win + 10, xy[f, 0] - win + 60], [xy[f, 1] + win - 10] * 2, color=st.INK, lw=1)
    ax.text(xy[f, 0] - win + 35, xy[f, 1] + win - 14, "50 um", ha="center", fontsize=st.FS_ANNOT)
    # ring composition
    dd = np.linalg.norm(xy - xy[f], axis=1)
    ring = np.ceil(dd / w).astype(int)
    keep = (ring >= 1) & (ring <= int(250 / w))
    tab = pd.crosstab(ring[keep], o["coarse"].to_numpy()[keep], normalize="index")
    ax2 = sh.ax(3.75, 1.45, 3.3, 1.7); st.tidy(ax2)
    bottom = np.zeros(len(tab))
    for ct in [c_ for c_ in COARSE_COL if c_ in tab.columns]:
        ax2.bar(tab.index * w, tab[ct], width=w * 0.9, bottom=bottom, color=COARSE_COL[ct], label=ct, lw=0)
        bottom += tab[ct].to_numpy()
    ax2.set_xlabel("ring outer radius (um)"); ax2.set_ylabel("fraction of cells")
    ax2.set_xlim(0, 260)
    legend_patches(sh, 3.4, 0.95, [(k, v) for k, v in COARSE_COL.items() if k in tab.columns], ncol=2)
    mk = lambda **k: dict(dict(color="none", ms=4, markeredgewidth=0.6), **k)
    legend_patches(sh, 5.35, 0.95, [("graph hop 1", mk(marker="o", markeredgecolor=st.INK)),
                                    ("graph hop 2", mk(marker="s", markeredgecolor=st.INK)),
                                    ("graph hop 3", mk(marker="^", markeredgecolor=st.INK)),
                                    ("same CDR3", mk(marker="D", markeredgecolor=st.PAL["model"])),
                                    ("other TRB cell", mk(marker="x", markeredgecolor="black")),
                                    ("outline border", st.PAL["mutation"]), ("niche interface", "#E0A458")], ncol=2)
    sh.panel("a", 0.02, 3.38); sh.panel("b", 3.3, 3.38)
    sh.save(Path(out), "Fig3_TCR_centred_zoom")
    return dict(section=sec, focal=o.index[f], cdr3=a.cdr3, same_cdr3_cells=int(len(kO)))


def fig4(a, out):
    S = pd.read_csv(os.path.join(a.audit, "offpatient_probe_summary.tsv"), sep="\t", dtype={"patient": str, "owner_patient": str})
    D = pd.read_csv(os.path.join(a.audit, "offpatient_depth.tsv"), sep="\t")
    pats = sorted(S["patient"].unique(), key=int)
    owners = sorted(S["owner_patient"].unique(), key=lambda v: (not v.isdigit(), int(v) if v.isdigit() else 0))
    sh = st.Sheet(7.2, 2.9)
    for j, ch in enumerate(("TRA", "TRB")):
        M = S[S["chain"] == ch].groupby(["patient", "owner_patient"])["rate_T"].mean().unstack().reindex(index=pats, columns=owners)
        ax = sh.ax(0.45 + j * 2.1, 0.55, 1.75, 2.0)
        im = ax.imshow(np.log10(M.to_numpy() + 1e-4), cmap="magma_r", vmin=-4, vmax=-1, aspect="auto")
        ax.set_xticks(range(len(owners))); ax.set_xticklabels(owners, rotation=90, fontsize=st.FS_SUB)
        ax.set_yticks(range(len(pats))); ax.set_yticklabels(pats, fontsize=st.FS_SUB)
        for i_, p in enumerate(pats):
            if p in owners:
                ax.add_patch(plt.Rectangle((owners.index(p) - 0.5, i_ - 0.5), 1, 1, fill=False, lw=0.6, color=st.PAL["tcr"]))
        ax.set_xlabel("probe owner patient")
        if j == 0:
            ax.set_ylabel("section patient")
        ax.set_title(f"{ch} probes\nbox = own patient; white = not on panel", fontsize=st.FS_TITLE, loc="left")
    cb = sh.ax(4.35, 0.8, 0.06, 1.5); plt.colorbar(im, cax=cb)
    cb.set_ylabel("log10 mean T-cell\ndetection rate", fontsize=st.FS_SUB)
    ax = sh.ax(5.6, 0.55, 1.5, 2.0); st.tidy(ax)
    g = D.groupby(["chain", "probes", "count_quartile"])["frac_detecting_any"].median().reset_index()
    for (ch, pr), d in g.groupby(["chain", "probes"]):
        ax.plot(d["count_quartile"], d["frac_detecting_any"], marker="o", ms=2.5, lw=st.LW_COMP if pr == "own" else st.LW_MAIN,
                ls="-" if pr == "own" else "--", color=st.PAL["tcr"] if ch == "TRB" else st.PAL["peptide"], label=f"{ch} {pr}")
    ax.set_xlabel("T-cell total-count quartile"); ax.set_ylabel("T cells detecting any probe")
    ax.legend(fontsize=st.FS_LEGEND, frameon=False)
    sh.panel("a", 0.02, 2.88); sh.panel("b", 5.0, 2.88)
    sh.save(Path(out), "Fig4_TRA_specificity")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--std", required=True)
    ap.add_argument("--old-shells", required=True)
    ap.add_argument("--new-shells", required=True)
    ap.add_argument("--niches", required=True)
    ap.add_argument("--boundaries", help="legacy boundaries (unused since the K=8 run; kept for provenance)")
    ap.add_argument("--b2", required=True)
    ap.add_argument("--niches-new", required=True, help="unified coarse-ontology niche run (Fig2 column 3)")
    ap.add_argument("--names-new", required=True, help="names file of --niches-new")
    ap.add_argument("--boundaries-new", required=True, help="boundaries built from --niches-new (Fig2 column 4, Fig3)")
    ap.add_argument("--audit", required=True)
    ap.add_argument("--coarse-map", default="metadata/celltype_coarse_map.tsv")
    ap.add_argument("--sections", default="p9_run2,p17_run2,p19_run2,p12_run1")
    ap.add_argument("--fail-section", default="p9_run2")
    ap.add_argument("--cdr3", default="CASTTGATNEKLFF")
    ap.add_argument("--out", required=True)
    ap.add_argument("--figs", default="1,2,3,4")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    st.apply()
    lm = pd.read_csv(a.coarse_map, sep="\t", comment="#", dtype=str)
    cmap = dict(zip(lm["cluster"], lm["coarse"]))
    info = {}
    figs = set(a.figs.split(","))
    for k, fn in (("1", lambda: fig1(a, a.out, cmap)), ("2", lambda: fig2(a, a.out, cmap, a.sections.split(","))),
                  ("3", lambda: fig3(a, a.out, cmap)), ("4", lambda: fig4(a, a.out))):
        if k in figs:
            try:
                info[f"fig{k}"] = fn()
                print(f"fig{k} done", flush=True)
            except Exception as e:  # keep going; report
                import traceback; traceback.print_exc()
                info[f"fig{k}"] = f"FAILED: {e}"
    json.dump(info, open(os.path.join(a.out, "figures_info.json"), "w"), indent=1, default=str)


if __name__ == "__main__":
    main()
