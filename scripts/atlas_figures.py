#!/usr/bin/env python3
"""QC figures for an atlas run (technical / coverage figures; no biological test or claim).

FigA1_coverage        per atlas group: TCR observations, TCR-bearing units and clonotypes as separate counts; primary-tier
                      share per chain; availability of each layer (fraction of observations)
FigA2_shells          per atlas group: Shell 0 (the unit itself) and outer physical rings, drawn in separate panels, for marker
                      genes (median lognorm over sampled primary-tier observations; IQR); units per ring
FigA3_niches          per atlas group: mean composition per B1 niche over TCR-bearing units (composition source named), and the
                      assignment margin per niche (uncertainty)
FigA4_resolution      unit size, ring width, hop-1 distance and outer reach per group; feature comparability classes with the
                      fraction of observations that carry each feature
    python scripts/atlas_figures.py --atlas outputs/atlas/<run> --out outputs/atlas/<run>/figures
"""
import argparse
import os
import re
import sys
import textwrap
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import nbt_style as st  # noqa: E402
from spatial_tcr_atlas import Atlas  # noqa: E402

GENES = ["CD3E", "CD8A", "CD4", "PTPRC", "CD68", "COL1A1", "EPCAM", "KRT5"]
GCOL = ["#2C6E9B", "#5B8DB8", "#8FB3D3", "#4E8A6B", "#B4702A", "#7D3C98", "#C0392B", "#6B7280"]
AV = [("has_expression", "expression"), ("has_shell_physical", "physical shells"), ("has_shell_graph", "graph shells"),
      ("has_composition", "composition"), ("has_niche", "B1 niche"), ("has_boundary_nni", "B2 niche boundary"),
      ("has_boundary_tmo", "B2 tumour margin"), ("has_boundary_tni", "B2 T-niche interface")]
CMP_COL = {"direct": "#4E8A6B", "conditional": "#B4702A", "not_comparable": "#B0B5B9"}
UNIT_UM = {"cell": "segmented cell", "cell_bin": "cell bin", "spot": "55 µm spot", "bead": "10 µm bead"}


def glab(g):
    return g.replace("SCP1348:", "SCP1348\n")


def num(s):
    v = [float(x) for x in re.findall(r"[0-9.]+", str(s))]
    return (min(v), max(v)) if v else (np.nan, np.nan)


def fig_coverage(A, out):
    C = A.table("atlas_coverage"); G = C[(C["level"] == "atlas_group")]
    groups = list(G.loc[G["chain"] == "ALL", "atlas_group"]); n = len(groups)
    sh = st.Sheet(7.2, 4.6)
    y = np.arange(n)[::-1]
    keys = [("tcr_observations", "TCR observations"), ("tcr_bearing_units", "TCR-bearing units"), ("distinct_clonotypes", "clonotypes")]
    for i, (k, lab) in enumerate(keys):
        ax = sh.ax(1.05 + i * 1.32, 2.55, 1.05, 1.7); st.tidy(ax)
        v = G[G["chain"] == "ALL"].set_index("atlas_group").loc[groups, k].astype(float)
        ax.barh(y, v, color=st.PAL["tcr"], height=0.62)
        ax.set_xscale("log"); ax.set_xlim(10, v.max() * 8)
        for yy, vv in zip(y, v):
            ax.text(vv * 1.15, yy, f"{int(vv):,}", va="center", fontsize=st.FS_ANNOT, color=st.SUBTLE)
        ax.set_yticks(y); ax.set_yticklabels([glab(g) for g in groups] if i == 0 else [])
        ax.set_title(lab, loc="left"); ax.set_xlabel("count (log)")
    pt = G[G["chain"] == "ALL"].set_index("atlas_group").loc[groups]
    ax = sh.ax(5.15, 2.55, 0.5, 1.7); ax.axis("off")
    ax.set_ylim(-0.5, n - 0.5)
    for yy, g in zip(y, groups):
        ax.text(0, yy, f"{int(pt.loc[g, 'patients'])} pt / {int(pt.loc[g, 'sections'])} sec", va="center", fontsize=st.FS_ANNOT, color=st.INK)
    ax.set_title("patients / sections", loc="left", fontsize=st.FS_TITLE)
    # primary tier share per chain
    ax = sh.ax(6.05, 2.55, 1.0, 1.7); st.tidy(ax)
    for j, (ch, col) in enumerate((("TRA", st.PAL["mhc"]), ("TRB", st.PAL["tcr"]))):
        R = G[G["chain"] == ch].set_index("atlas_group").reindex(groups)
        f = R["tier_primary_obs"].astype(float) / R["tcr_observations"].astype(float)
        ax.barh(y + (0.17 if j == 0 else -0.17), f.fillna(0), height=0.32, color=col, label=ch)
        for yy, ff, nn in zip(y, f, R["tcr_observations"]):
            if pd.isna(nn) or nn == 0:
                ax.text(0.02, yy + (0.17 if j == 0 else -0.17), f"no {ch} obs", va="center", fontsize=st.FS_MIN, color=st.SUBTLE)
            elif ff == 0:
                ax.text(0.02, yy + (0.17 if j == 0 else -0.17), f"0 of {int(nn):,} {ch}", va="center", fontsize=st.FS_MIN, color=st.SUBTLE)
    ax.set_xlim(0, 1); ax.set_yticks(y); ax.set_yticklabels([]); ax.set_xlabel("fraction of obs")
    ax.set_title("primary tier", loc="left"); ax.legend(frameon=False, fontsize=st.FS_LEGEND, loc="lower right", handlelength=0.8)
    # availability heatmap (fraction of observations)
    I = A.index
    M = np.array([[I.loc[I["atlas_group"] == g, c].astype(bool).mean() for c, _ in AV] for g in groups])
    ax = sh.ax(1.05, 0.55, 4.0, 1.45)
    ax.imshow(M, cmap="Greys", vmin=0, vmax=1.6, aspect="auto")
    for r in range(M.shape[0]):
        for c in range(M.shape[1]):
            ax.text(c, r, "—" if M[r, c] == 0 else f"{M[r, c]:.2f}", ha="center", va="center", fontsize=st.FS_ANNOT,
                    color="white" if M[r, c] > 0.9 else st.INK)
    ax.set_xticks(range(len(AV))); ax.set_xticklabels([textwrap.fill(l, 11) for _, l in AV], fontsize=st.FS_TICK)
    ax.xaxis.tick_top(); ax.set_yticks(range(n)); ax.set_yticklabels([g.replace("SCP1348:", "SCP1348 ") for g in groups])
    for s in ax.spines.values():
        s.set_visible(False)
    ax.tick_params(length=0)
    sh.text(5.25, 1.95, "availability: fraction of TCR observations\nwhose unit has the layer; — = not available\n"
            "(not available ≠ zero; B2 boundary types\nexist only where the B2 run defined them)",
            fontsize=st.FS_MIN, color=st.SUBTLE, va="top", linespacing=1.32)
    sh.panel("a", 0.05, 4.5); sh.panel("b", 5.95, 4.5); sh.panel("c", 0.05, 2.25)
    sh.save(Path(out), "FigA1_coverage")


def shell_summary(A, g, rng, n=120):
    I = A.index
    D = I[(I["atlas_group"] == g) & I["tier_primary"].fillna(False) & I["has_shell_physical"].astype(bool)]
    D = D.drop_duplicates("unit_key")
    if len(D) > n:
        D = D.iloc[rng.choice(len(D), n, replace=False)]
    rows = []
    for oid in D["obs_id"]:
        p = A.shells(oid, scheme="physical", which="both", layer="lognorm", genes=GENES)
        m = p.matrix.copy(); m["shell"] = p.meta["shell"].astype(int).to_numpy(); m["r_outer_um"] = p.meta["r_outer_um"].astype(float).to_numpy()
        m["n_cells"] = p.meta["n_cells"].astype(float).to_numpy(); m["obs"] = oid
        rows.append(m)
    return (pd.concat(rows) if rows else pd.DataFrame()), len(D)


def fig_shells(A, out, seed=3):
    rng = np.random.default_rng(seed)
    groups = sorted(A.index["atlas_group"].unique()); P = A.table("atlas_platforms").set_index("atlas_group")
    sh = st.Sheet(7.2, 0.55 + 1.32 * len(groups))
    top = sh.H - 0.35
    for i, g in enumerate(groups):
        S, nobs = shell_summary(A, g, rng)
        y0 = top - (i + 1) * 1.32 + 0.3
        ax0 = sh.ax(1.2, y0, 1.1, 0.9); ax1 = sh.ax(2.75, y0, 2.6, 0.9); ax2 = sh.ax(5.85, y0, 1.2, 0.9)
        for ax in (ax0, ax1, ax2):
            st.tidy(ax)
        lvl = P.loc[g, "expression_level"] if g in P.index else ""
        sh.text(0.08, y0 + 0.88, glab(g), fontsize=st.FS_TITLE, va="top", linespacing=1.32)
        sh.text(0.08, y0 + 0.55, textwrap.fill(f"{lvl}; n = {nobs} units", 22), fontsize=st.FS_MIN, color=st.SUBTLE, va="top",
                linespacing=1.32)
        if S.empty:
            ax1.text(0.5, 0.5, "no primary-tier unit with shells", transform=ax1.transAxes, ha="center", fontsize=st.FS_ANNOT); continue
        gs = [x for x in GENES if x in S.columns]
        s0 = S[S["shell"] == 0]
        for j, gene in enumerate(gs):
            q = s0[gene].quantile([0.25, 0.5, 0.75])
            ax0.plot([q[0.25], q[0.75]], [j, j], color=GCOL[GENES.index(gene)], lw=st.LW_ERR)
            ax0.plot(q[0.5], j, "o", ms=3, color=GCOL[GENES.index(gene)])
        ax0.set_yticks(range(len(gs))); ax0.set_yticklabels(gs, fontsize=st.FS_MIN, style="italic"); ax0.invert_yaxis()
        ax0.set_xlabel("lognorm", fontsize=st.FS_TICK); ax0.set_xlim(left=-0.05 * max(1e-9, s0[gs].quantile(0.75).max()) if len(gs) else 0)
        if s0[gs].quantile(0.75).max() == 0:
            ax0.set_xlim(-0.05, 1); ax0.text(0.97, 0.02, "all zero at IQR", transform=ax0.transAxes, ha="right", fontsize=st.FS_MIN, color=st.SUBTLE)
        if i == 0:
            ax0.set_title("Shell 0 (unit itself)", loc="left")
            ax1.set_title("outer physical rings by ring index (median, IQR band)", loc="left"); ax2.set_title("units per ring", loc="left")
        # aggregate by ring index (ring width differs per section on Xenium / Stereo); x = median outer radius of that ring
        O = S[S["shell"] > 0]
        agg = O.groupby("shell"); xr = agg["r_outer_um"].median()
        for gene in gs:
            med = agg[gene].median(); lo = agg[gene].quantile(0.25); hi = agg[gene].quantile(0.75)
            c = GCOL[GENES.index(gene)]
            ax1.plot(xr.values, med.values, color=c, lw=st.LW_COMP * 1.6, label=gene)
            ax1.fill_between(xr.values, lo.values, hi.values, color=c, alpha=0.10, lw=0)
        ax1.set_xlabel("ring outer radius (µm)", fontsize=st.FS_TICK); ax1.set_ylabel("lognorm", fontsize=st.FS_TICK)
        if i == 0:
            ax1.legend(frameon=False, fontsize=st.FS_MIN, ncol=4, loc="upper right", handlelength=0.9, columnspacing=0.8,
                       bbox_to_anchor=(1.0, 1.42))
        nc = agg["n_cells"].median()
        ax2.plot(xr.values, nc.values, color=st.INK, lw=st.LW_COMP * 1.6)
        ax2.set_xlabel("ring outer radius (µm)", fontsize=st.FS_TICK); ax2.set_ylabel("units (median)", fontsize=st.FS_TICK)
        ax2.set_ylim(0, None)
    sh.text(0.08, 0.12, "Descriptive QC of the shell files: rings of the platform's own width; values are unit-level (spot, bin or "
            "bead) except Xenium (segmented cells); not compared across platforms.", fontsize=st.FS_MIN, color=st.SUBTLE)
    sh.save(Path(out), "FigA2_shells")


def fig_niches(A, out):
    U = A.units; groups = sorted(U["atlas_group"].unique())
    sh = st.Sheet(7.2, 0.45 + 1.55 * len(groups)); top = sh.H - 0.3
    cmap = plt.get_cmap("tab20"); PALC = [cmap(k) for k in range(20) if k not in (14, 15)]
    for i, g in enumerate(groups):
        D = U[(U["atlas_group"] == g) & U["has_niche"].astype(bool)]
        y0 = top - (i + 1) * 1.55 + 0.35
        ax = sh.ax(1.25, y0, 3.35, 1.05); ax2 = sh.ax(5.55, y0, 1.5, 1.05)
        st.tidy(ax); st.tidy(ax2)
        src = str(D["composition_source"].dropna().iat[0]) if D["composition_source"].notna().any() else "none"
        sh.text(0.08, y0 + 1.03, glab(g), fontsize=st.FS_TITLE, va="top", linespacing=1.32)
        sh.text(0.08, y0 + 0.66, textwrap.fill(f"composition: {src}", 24), fontsize=st.FS_MIN, color=st.SUBTLE, va="top", linespacing=1.32)
        comp = [c for c in D.columns if c.startswith("comp_") and D[c].notna().any()]
        if not len(D) or not comp:
            ax.text(0.5, 0.5, "no niche / composition", transform=ax.transAxes, ha="center", fontsize=st.FS_ANNOT); continue
        D = D.assign(niche=D["niche"].map(lambda v: str(int(float(v))) if re.fullmatch(r"[0-9.]+", str(v)) else str(v)))
        niches = sorted(D["niche"].dropna().unique(), key=lambda x: (0, int(x)) if x.isdigit() else (1, x))
        M = D.groupby("niche")[comp].mean().reindex(niches)
        keep = list(M.mean().sort_values(ascending=False).index[:9])
        M2 = M[keep].copy(); M2["comp_other"] = (M[comp].sum(axis=1) - M[keep].sum(axis=1)).clip(lower=0)
        x = np.arange(len(niches)); b = np.zeros(len(niches))
        for j, c in enumerate(M2.columns):
            col = st.NEUTRAL if c == "comp_other" else PALC[j % len(PALC)]
            ax.bar(x, M2[c].fillna(0), bottom=b, color=col, width=0.78, label=c[5:].replace("_", " ")); b += M2[c].fillna(0).to_numpy()
        nn = D.groupby("niche").size().reindex(niches)
        ax.set_xticks(x); ax.set_xticklabels([f"{n}\n{int(k)}" for n, k in zip(niches, nn)], fontsize=st.FS_MIN, linespacing=1.32)
        ax.set_ylabel("mean composition", fontsize=st.FS_TICK); ax.set_ylim(0, max(1.0, b.max()) * 1.02)
        ax.legend(frameon=False, fontsize=st.FS_MIN, loc="upper left", bbox_to_anchor=(1.0, 1.05), handlelength=0.7, labelspacing=0.25)
        if i == 0:
            ax.set_title("mean composition per niche (TCR-bearing units; tick: niche, units)", loc="left")
            ax2.set_title("assignment margin", loc="left")
        mg = [D.loc[D["niche"] == n, "assignment_margin"].dropna().astype(float).to_numpy() for n in niches]
        if any(len(v) for v in mg):
            ax2.boxplot([v if len(v) else [np.nan] for v in mg], positions=x, widths=0.6, showfliers=False,
                        medianprops=dict(color=st.PAL["tcr"], lw=st.LW_ERR), boxprops=dict(lw=st.LW_AXIS), whiskerprops=dict(lw=st.LW_AXIS),
                        capprops=dict(lw=st.LW_AXIS))
            ax2.set_xticks(x); ax2.set_xticklabels([str(n) for n in niches], fontsize=st.FS_MIN)
        else:
            ax2.text(0.5, 0.5, "margin not recorded", transform=ax2.transAxes, ha="center", fontsize=st.FS_ANNOT)
        ax2.set_ylabel("margin", fontsize=st.FS_TICK)
    sh.text(0.08, 0.1, "Niche ids are dataset-specific (niche_uid = group:K:niche); composition types differ (cell fractions, bin labels, "
            "marker scores, RCTD weights) and are not compared across groups.", fontsize=st.FS_MIN, color=st.SUBTLE)
    sh.save(Path(out), "FigA3_niches")


def fig_resolution(A, out):
    P = A.table("atlas_platforms"); groups = list(P["atlas_group"])
    sh = st.Sheet(7.2, 4.9)
    ax = sh.ax(1.05, 3.1, 2.6, 1.5); st.tidy(ax)
    y = np.arange(len(groups))[::-1]
    for yy, (_, r) in zip(y, P.iterrows()):
        w = num(r.get("physical_ring_width_um")); h1 = num(r.get("graph_hop1_median_distance_um")); rm = num(r.get("physical_max_radius_um"))
        hl = num(r.get("graph_last_hop_median_distance_um"))
        ax.plot([w[0], w[1]], [yy + 0.15] * 2, color=st.PAL["tcr"], lw=2.2, solid_capstyle="butt")
        ax.plot(w[0], yy + 0.15, "|", color=st.PAL["tcr"], ms=5)
        ax.plot([h1[0], h1[1]], [yy - 0.15] * 2, color=st.PAL["peptide"], lw=2.2, solid_capstyle="butt")
        ax.plot(h1[0], yy - 0.15, "|", color=st.PAL["peptide"], ms=5)
        ax.plot(rm[1], yy + 0.15, "o", ms=3, mfc="white", mec=st.PAL["tcr"], mew=0.8)
        ax.plot(hl[1], yy - 0.15, "o", ms=3, mfc="white", mec=st.PAL["peptide"], mew=0.8)
    ax.set_xscale("log"); ax.set_yticks(y); ax.set_yticklabels([g.replace("SCP1348:", "SCP1348 ") for g in groups])
    ax.set_xlabel("µm (log)"); ax.set_title("spatial scale of the shells", loc="left")
    from matplotlib.lines import Line2D
    ax.legend(handles=[Line2D([], [], color=st.PAL["tcr"], lw=2.2, label="ring width"),
                       Line2D([], [], color=st.PAL["peptide"], lw=2.2, label="hop-1 median distance"),
                       Line2D([], [], marker="o", ls="", mfc="white", mec=st.INK, ms=3, label="outer reach (last ring / hop)")],
              frameon=False, fontsize=st.FS_MIN, loc="upper left", bbox_to_anchor=(1.02, 1.0))
    ax = sh.ax(5.2, 3.1, 1.85, 1.5); ax.axis("off")
    ax.set_title("measurement unit", loc="left", fontsize=st.FS_TITLE)
    for k, (_, r) in enumerate(P.iterrows()):
        ax.text(0, 1 - k / len(P) - 0.05, f"{r['atlas_group'].replace('SCP1348:', '')}: {r['measurement_unit']}"
                f"{' (single-cell)' if str(r.get('shell0_single_cell')) == 'yes' else ''}; {r.get('gene_features', '')} genes",
                transform=ax.transAxes, fontsize=st.FS_MIN, va="top")
    # comparability x availability
    F = A.table("atlas_feature_compatibility"); I = A.index; G = sorted(I["atlas_group"].unique())
    rows = []
    for _, f in F.iterrows():
        cols = [c.strip() for c in str(f["atlas_columns"]).split(",") if c.strip()]
        cols = [c for c in cols if c in I.columns] or [c for c in I.columns if any(c.startswith(p.rstrip("*")) for p in cols if p.endswith("*"))]
        if not cols:
            continue
        rows.append((f["feature"], f["comparability"], [float(I.loc[I["atlas_group"] == g, cols].notna().any(axis=1).mean()) for g in G]))
    rows = sorted(rows, key=lambda r: ["direct", "conditional", "not_comparable"].index(r[1]) if r[1] in CMP_COL else 3)
    ax = sh.ax(2.35, 0.2, 3.0, 2.05)
    M = np.array([r[2] for r in rows])
    ax.imshow(M, cmap="Greys", vmin=0, vmax=1.6, aspect="auto")
    ax.set_yticks(range(len(rows))); ax.set_yticklabels([r[0] for r in rows], fontsize=st.FS_MIN)
    for t, r in zip(ax.get_yticklabels(), rows):
        t.set_color(CMP_COL.get(r[1], st.INK) if r[1] != "not_comparable" else st.SUBTLE)
    ax.set_xticks(range(len(G))); ax.set_xticklabels([g.replace("SCP1348:", "") for g in G], rotation=35, ha="left", fontsize=st.FS_MIN)
    ax.xaxis.tick_top(); ax.tick_params(length=0)
    for s in ax.spines.values():
        s.set_visible(False)
    sh.text(5.55, 2.25, "feature label colour:\n  direct  •  conditional  •  not comparable\n"
            "cell shade: fraction of observations\nwith a value (white = none)\n\nclasses and reasons:\natlas_feature_compatibility.tsv",
            fontsize=st.FS_MIN, color=st.SUBTLE, va="top", linespacing=1.32)
    sh.panel("a", 0.05, 4.8); sh.panel("b", 5.05, 4.8); sh.panel("c", 0.05, 2.75)
    sh.save(Path(out), "FigA4_resolution_comparability")


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--atlas", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--root", default=".")
    a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
    st.apply(); A = Atlas(a.atlas, root=os.path.abspath(a.root))
    fig_coverage(A, a.out); fig_resolution(A, a.out); fig_niches(A, a.out); fig_shells(A, a.out)


if __name__ == "__main__":
    main()
