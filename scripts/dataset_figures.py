#!/usr/bin/env python3
"""QC figures for a non-Xenium standardized dataset after A + B1 + B2 (GSE328481 Stereo-XCR-seq; GSE179572 Visium spots).
When there is no author structural annotation (Visium) the author-structure panels use the T reference (ref_T) map and the
niche x centre dominant marker class table, and examples are split by tumour-niche compartment instead of author Tumor.
Real data only; problem cases are shown on purpose. Output: --out/FigS*.png/.pdf + figure_examples.tsv

FigS1 data and TCR QC: a TRB observations per patient by origin evidence (author-T vs non-T classes);
      b T-transcript support (CD3D/E/G, CD2, CD247 >= 1 count) per author label, one dot per patient;
      c units within r um per section, with the B1 radius
FigS2 spatial maps for two patients (most non-T TRB; most author-T TRB): author coarse labels, unified niches with
      the authors' Tumor outline, TRB units by origin evidence
FigS3 TCR-centred examples (A): four real focal units (author-T TRB in Tumor, author-T TRB outside Tumor, non-T next
      to a same-clone T unit, non-T with no T evidence); physical rings 1-3 and graph hop-1 edges; same-clone units
FigS4 B1: niche composition; niche share per patient; niche x author structural annotation (row-normalised)
FigS5 B2 (TRB_T): TCR - T difference per feature and unit with bootstrap 95% CI and the section / clone-block null 95%
"""
import argparse
import textwrap
import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.ticker  # noqa: E402
from matplotlib.collections import LineCollection  # noqa: E402
from matplotlib.patches import Circle  # noqa: E402
from scipy.spatial import cKDTree  # noqa: E402

import nbt_style as st  # noqa: E402
from e1_figures import COARSE_COL, NICHE_COL, legend_patches, mapax, scatter  # noqa: E402
from xenium_shells import delaunay_adjacency  # noqa: E402

ORIGIN_COL = {"T_label": st.PAL["tcr"], "nonT_label_T_transcripts": "#7FB3D5", "nonT_label_near_same_clone_T": st.PAL["peptide"],
              "nonT_label_clone_seen_in_T": "#D6B37A", "nonT_label_unexplained": st.PAL["model"]}
ORIGIN_LAB = {"T_label": "author T", "nonT_label_T_transcripts": "non-T, T transcripts", "nonT_label_near_same_clone_T": "non-T, same-clone T <= r",
              "nonT_label_clone_seen_in_T": "non-T, clone seen in T", "nonT_label_unexplained": "non-T, no T evidence"}
STRUCT_COL = {"Tumor": "#C9A27E", "Stroma": "#9FB7A3", "Alveolar": "#D5D8DB", "LA-TLS": "#5A7DA8",
              "LA-PCA": "#B9A0C8", "LA-myloid-aggregate": "#B4702A"}
ORIGIN_COL.update({"spot_T_transcripts": st.PAL["tcr"], "spot_TR_transcripts_only": "#7FB3D5",
                   "spot_near_same_clone": st.PAL["peptide"], "spot_no_T_evidence": st.PAL["model"]})
ORIGIN_LAB.update({"spot_T_transcripts": "spot with T transcripts (T ref)", "spot_TR_transcripts_only": "spot, TR transcripts only",
                   "spot_near_same_clone": "spot, same clone in next spot", "spot_no_T_evidence": "spot, no T evidence"})
NEAR = ("nonT_label_near_same_clone_T", "spot_near_same_clone")
NONE_EV = ("nonT_label_unexplained", "spot_no_T_evidence")
COL = dict(COARSE_COL, Brain="#9E9AC8", Mural="#7F9C6B", Glia_tumour="#C8B08A", Tumour="#C9A27E")
STRUCT_COL.update({"Infiltrating": "#E3D3BF", "LeadingEdge": "#9FB7A3", "Necrosis": "#7A7A7A", "unassigned": "#F4F4F4"})
# SCP1348 author regions (melanoma pucks): MelA tumour lobes kept as the authors named them
STRUCT_COL.update({"Lobe1": "#E3C9A8", "Lobe2": "#A9825C", "Fibrostromal": "#9FB7A3", "TLS": "#5A7DA8"})
UNIT_COL = {"cell_weighted": st.PAL["tcr"], "clonotype_weighted": st.PAL["peptide"], "patient_weighted": st.PAL["model"]}


def pnum(p):
    return int(str(p).split("P")[-1]) if "P" in str(p) else str(p)


def load_obs(a, sec, cols):
    import anndata as ad
    o = ad.read_h5ad(os.path.join(a.standard, sec, "expression.h5ad"), backed="r").obs
    return o[[c for c in cols if c in o]]


SHORT = {}


def _short(sec):
    parts = sec.split("_")
    return parts[1] if len(parts) > 1 and len(parts[1]) > 2 else parts[0]


def set_short(secs):
    """panel labels: the second token of <dataset/chip>_<id> names, unless it is a 1-2 letter suffix (GSE238071
    UKF248_T: T = tumour block), in which case the first token. If two sections would get the same label (SCP1348
    RCC_220408_13 / _14: '220408'), every section is labelled by everything after the first token instead."""
    lab = {s: _short(s) for s in secs}
    if len(set(lab.values())) < len(lab):
        lab = {s: ("_".join(s.split("_")[1:]) or s) for s in secs}
    if len(set(lab.values())) < len(lab):
        lab = {s: s for s in secs}
    SHORT.clear(); SHORT.update(lab)


def short(sec):
    return SHORT.get(sec, _short(sec))


def dot_size(xy, w_in, extent, floor=0.06):
    """marker area (pt^2) so that a unit's spacing fills ~80% of its share of a panel w_in inches wide over extent um."""
    sp = float(np.median(cKDTree(xy).query(xy, k=2)[0][:, 1]))
    return max(floor, (w_in * 72 * sp / max(extent, 1e-9) * 0.8) ** 2)


def fig_qc(a, E, out):
    sh = st.Sheet(7.2, 2.7)
    ax = sh.ax(0.55, 0.62, 2.55, 1.75); st.tidy(ax)
    t = E[E["chain"] == "TRB"].groupby(["patient", "origin_evidence"])["unit_key"].nunique().unstack(fill_value=0)
    t = t.loc[sorted(t.index, key=pnum)]
    bottom = np.zeros(len(t))
    for k in ORIGIN_COL:
        if k in t:
            ax.bar(np.arange(len(t)), t[k], bottom=bottom, color=ORIGIN_COL[k], width=0.75, label=ORIGIN_LAB[k]); bottom += t[k].to_numpy()
    tl = [str(pnum(p)) for p in t.index]
    ax.set_xticks(np.arange(len(t)))
    ax.set_xticklabels(tl, **(dict(rotation=45, ha="right") if max(map(len, tl)) > 3 else {})); ax.set_xlabel("patient")
    ax.set_ylabel("TRB units"); ax.set_title("TRB units by origin evidence", loc="left")
    ax.set_ylim(0, bottom.max() * 1.55)
    ax.legend(frameon=False, fontsize=st.FS_LEGEND, loc="upper left", handlelength=0.8)
    M = pd.concat([pd.read_csv(os.path.join(a.standard, s, "qc_annotation_markers.tsv"), sep="\t") for s in a.sections])
    ax = sh.ax(3.65, 0.62, 1.55, 1.75); st.tidy(ax)
    labs = [l for l in M.groupby("cell_type")["units"].sum().sort_values(ascending=False).index if l not in ("exclude", "nan")][:8]
    if a.ref_label in labs:
        labs = [a.ref_label] + [l for l in labs if l != a.ref_label][:7]
    for i, l in enumerate(labs):
        v = M.loc[M["cell_type"] == l, "T_transcripts_ge1"].to_numpy()
        ax.scatter(np.full(len(v), i) + np.linspace(-0.2, 0.2, len(v)), v, s=5, color=st.PAL["tcr"] if l == a.ref_label else st.NEUTRAL, lw=0)
        ax.hlines(np.median(v), i - 0.3, i + 0.3, color=st.INK, lw=st.LW_ERR)
    ax.set_xticks(range(len(labs))); ax.set_xticklabels([l.replace("_cell", "").replace("_", " ") for l in labs], rotation=40, ha="right")
    ax.set_ylim(0, None); ax.set_ylabel("units with T transcripts"); ax.set_title("T-transcript support of labels", loc="left")
    N = pd.concat([pd.read_csv(os.path.join(a.standard, s, "qc_neighbourhood.tsv"), sep="\t") for s in a.sections])
    ax = sh.ax(5.75, 0.62, 1.3, 1.75); st.tidy(ax)
    for s, g in N.groupby("section"):
        ax.plot(g["radius_um"], g["median_cells"], color=st.NEUTRAL, lw=st.LW_COMP)
    ax.axvline(a.radius, **st.REF_KW)
    if a.nb_band != "none":
        lo_, hi_ = (float(x) for x in a.nb_band.split(","))
        ax.axhspan(lo_, hi_, color=st.GUIDE, lw=0, zorder=0)
    ax.set_xlabel("radius (um)"); ax.set_ylabel("median units within r"); ax.set_title("neighbourhood size", loc="left")
    sh.panel("a", 0.02, 2.62); sh.panel("b", 3.2, 2.62); sh.panel("c", 5.3, 2.62)
    sh.save(Path(out), "FigS1_data_TCR_QC")


def fig_maps(a, E, NI, out):
    trb = E[E["chain"] == "TRB"]
    nonT = trb[~trb["tier_T"]].groupby("section")["unit_key"].nunique()
    isT = trb[trb["tier_T"]].groupby("section")["unit_key"].nunique()
    secs = [nonT.idxmax() if len(nonT) else isT.idxmax()]
    rest = isT.drop(secs[0], errors="ignore")
    if len(rest):
        secs.append(rest.idxmax())
    sh = st.Sheet(7.2, 0.8 + 2.45 * len(secs))
    for r_, sec in enumerate(secs):
        o = load_obs(a, sec, ["x_um", "y_um", "cell_type_coarse", "author_structure", "ref_T", "comp_T"])
        nic = NI.reindex(o.index)
        y0 = 0.8 + (len(secs) - 1 - r_) * 2.45
        lo, hi = o[["x_um", "y_um"]].quantile(0.002), o[["x_um", "y_um"]].quantile(0.998)
        ds = dot_size(o[["x_um", "y_um"]].to_numpy(float), 1.68, float((hi - lo).max()))
        second = (("author structure", o["author_structure"].astype(str).map(STRUCT_COL).fillna("#F4F4F4"))
                  if "author_structure" in o else ("T reference units (ref_T)", np.where(o["ref_T"].astype(bool), st.PAL["tcr"], "#E6E6E6")))
        # spot datasets carry the unified marker-score track (comp_*): cell_type is then our dominant marker class
        first = "dominant marker class" if "comp_T" in o else "author labels (coarse)"
        for j, (title, col) in enumerate(((first, o["cell_type_coarse"].astype(str).map(COL).fillna("#EEEEEE")),
                                          second,
                                          ("unified niches", nic.map(lambda k: NICHE_COL[int(k) % len(NICHE_COL)] if pd.notna(k) else "#EEEEEE")),
                                          ("TRB units by origin", None))):
            ax = sh.ax(0.1 + j * 1.78, y0, 1.68, 2.1)
            if col is None:
                scatter(ax, o["x_um"], o["y_um"], "#E6E6E6", s=ds)
                e = trb[trb["section"] == sec].drop_duplicates("unit_key")
                for k in ORIGIN_COL:
                    m = e["origin_evidence"] == k
                    ax.scatter(e.loc[m, "x_um"], e.loc[m, "y_um"], s=max(1.0, ds), color=ORIGIN_COL[k], lw=0, rasterized=True)
            else:
                scatter(ax, o["x_um"], o["y_um"], np.asarray(col), s=ds)
            ax.set_xlim(lo["x_um"], hi["x_um"]); ax.set_ylim(lo["y_um"], hi["y_um"])
            mapax(ax, f"{short(sec)}: {title}")
    present_ct = set(pd.concat([load_obs(a, s_, ["cell_type_coarse"]) for s_ in secs])["cell_type_coarse"].astype(str))
    legend_patches(sh, 0.15, 0.62, [(k, v) for k, v in COL.items() if k != "exclude" and k in present_ct], 2)
    if "author_structure" in E:
        legend_patches(sh, 1.93, 0.62, [(k, v) for k, v in STRUCT_COL.items() if k in set(E["author_structure"].astype(str))], 2)
    K = int(NI.max()) + 1
    legend_patches(sh, 3.71, 0.62, [(f"niche {k}", NICHE_COL[k % len(NICHE_COL)]) for k in range(K)], 3)
    present = set(E["origin_evidence"])
    legend_patches(sh, 5.49, 0.62, [(ORIGIN_LAB[k], v) for k, v in ORIGIN_COL.items() if k in present], 1)
    sh.save(Path(out), "FigS2_spatial_maps")


def fig_examples(a, E, out):
    import anndata as ad
    base = E[(E["chain"] == "TRB") & E["complete_A_B1_B2"]]
    # examples show productive CDR3s only (no stop * or frameshift _), when the dataset has any
    prod = ~base["cdr3_aa"].astype(str).str.contains(r"[*_]", regex=True)
    base = base[prod] if prod.any() else base
    picks = []
    sec0 = str(base["section"].iat[0])
    spot = "comp_T" in ad.read_h5ad(os.path.join(a.standard, sec0, "expression.h5ad"), backed="r").obs
    tname = "T-ref" if spot else "author-T"  # spot data: the T reference is ref_T, labels are our marker classes
    if "author_structure" in base:
        tum, tl = base["author_structure"] == "Tumor", (f"{tname} TRB in author Tumor", f"{tname} TRB outside Tumor")
    else:
        tum, tl = base["niche_compartment"] == "tumour", ("T-ref TRB in tumour niche", "T-ref TRB outside tumour niche")
    near = base["origin_evidence"].isin(NEAR)
    for lab, m in ((tl[0], base["tier_T"] & tum), (tl[1], base["tier_T"] & ~tum),
                   ("non-T next to same-clone T", near if near.any() else
                    (~base["tier_T"]) & ~base["origin_evidence"].isin(NONE_EV)),
                   ("non-T, no T evidence", base["origin_evidence"].isin(NONE_EV))):
        c = base[m]
        if len(c):
            c = c.sort_values("same_clone_units_within_r", ascending=False)
            fresh = c[~c["clonotype_id"].isin([p_[1]["clonotype_id"] for p_ in picks])]  # one clonotype per panel when possible
            c = fresh if len(fresh) else c
            r_ = c.iloc[len(c) // 4]
            if lab.startswith("non-T next") and r_["origin_evidence"] not in NEAR:
                lab = "non-T, " + ORIGIN_LAB[r_["origin_evidence"]].split(", ", 1)[-1]
            picks.append((lab, r_))
    sh = st.Sheet(7.2, 2.95)
    rows, shown = [], set()
    for j, (lab, r) in enumerate(picks):
        sec = r["section"]
        A = ad.read_h5ad(os.path.join(a.standard, sec, "expression.h5ad"), backed="r")
        o = A.obs[["x_um", "y_um", "cell_type_coarse"]]
        xy = o[["x_um", "y_um"]].to_numpy(float)
        S = ad.read_h5ad(os.path.join(a.standard, sec, "shells_physical.h5ad"), backed="r")
        w = json.loads(S.uns["shell_definition"])["width_um"]
        so = S.obs[S.obs["focal_key"] == r["unit_key"]]
        f = o.index.get_loc(r["unit_key"]); c0 = xy[f]
        half = max(60.0, 3.5 * w)
        win = np.where(np.abs(xy - c0).max(1) < half)[0]
        ax = sh.ax(0.1 + j * 1.78, 0.85, 1.65, 1.65)
        tree = cKDTree(xy); occ = float(np.quantile(tree.query(xy, k=2)[0][:, 1], 0.99))
        sub = xy[win]
        Aw, _, _, _ = delaunay_adjacency(sub, None, "cellcharter+gap", 99.0, occ, cKDTree(sub))
        fi = np.where(win == f)[0][0]
        nb = Aw[fi].indices
        ax.add_collection(LineCollection([[sub[fi], sub[k]] for k in nb], colors=st.INK, linewidths=0.4))
        ds = 9 if half <= 60 else 0.45 * dot_size(xy, 1.65, 2 * half, 9)
        shown |= set(o["cell_type_coarse"].iloc[win].astype(str))
        ax.scatter(sub[:, 0], sub[:, 1], s=ds, c=o["cell_type_coarse"].iloc[win].astype(str).map(COL).fillna("#EEEEEE").to_numpy(), lw=0)
        same = E[(E["section"] == sec) & (E["clonotype_id"] == r["clonotype_id"])]["unit_key"]
        sm = np.isin(o.index[win], same) & (win != f)
        ax.scatter(sub[sm, 0], sub[sm, 1], s=ds * (2.4 if half <= 60 else 1.6), facecolor="none", edgecolor=st.PAL["model"], lw=0.5)
        ax.scatter([c0[0]], [c0[1]], marker="*", s=40, color=st.PAL["model"], lw=0, zorder=5)
        for k in (1, 2, 3):
            ax.add_patch(Circle(c0, k * w, fill=False, ls=st.DASH, lw=st.LW_REF, color=st.RULE))
        ax.set_xlim(c0[0] - half, c0[0] + half); ax.set_ylim(c0[1] - half, c0[1] + half)
        mapax(ax, lab)
        n = so.set_index("shell")["n_cells"]
        where = f"author {r['author_structure']}" if "author_structure" in r else f"compartment {r.get('niche_compartment', '')}"
        txt = [f"{short(sec)} {r['cdr3_aa']}", f"label {r['cell_type']}; niche {int(r['niche'])} {str(r.get('niche_name', ''))[:22]}",
               f"{where}; shells 1-3: {int(n.get(1, 0))}/{int(n.get(2, 0))}/{int(n.get(3, 0))} units",
               f"same-clone units <= {r['clone_radius_um']:.0f} um: {int(r['same_clone_units_within_r'])}"]
        for i_, t_ in enumerate(txt):
            t_ = t_ if len(t_) <= 46 else t_[:45] + "."
            sh.text(0.12 + j * 1.78, 0.68 - i_ * st.leading(st.FS_ANNOT), t_, fontsize=st.FS_ANNOT, color=st.SUBTLE)
        rows.append(dict(example=lab, row=int(r.name), section=sec, unit_key=r["unit_key"], clonotype=r["clonotype_id"], label=r["cell_type"],
                         niche=r["niche"], author_structure=r.get("author_structure", ""), ring_width_um=w,
                         shell1=int(n.get(1, 0)), shell2=int(n.get(2, 0)), shell3=int(n.get(3, 0)),
                         graph_hop1=len(nb), same_clone_within_r=int(r["same_clone_units_within_r"])))
    legend_patches(sh, 0.15, 2.92, [(k, v) for k, v in COL.items() if k != "exclude" and k in shown] +
                   [("focal", dict(marker="*", color="none", markerfacecolor=st.PAL["model"], markeredgecolor="none", ms=6)),
                    ("same clone", dict(marker="o", color="none", markerfacecolor="none", markeredgecolor=st.PAL["model"], ms=4))], 8)
    sh.save(Path(out), "FigS3_TCR_centred_examples")
    pd.DataFrame(rows).to_csv(os.path.join(out, "figure_examples.tsv"), sep="\t", index=False)


def fig_b1(a, NI, out):
    C = pd.read_csv(os.path.join(a.niches, "niche_composition.tsv"), sep="\t").set_index("niche")
    P = pd.read_csv(os.path.join(a.niches, "niche_by_patient.tsv"), sep="\t").set_index("niche")
    types = [c for c in C.columns if c != "n_cells"]
    names = pd.read_csv(a.names, sep="\t", comment="#").set_index("niche")["name"] if a.names else pd.Series(dtype=str)
    sh = st.Sheet(7.2, 2.9)
    ax = sh.ax(1.45, 0.75, 1.35, 1.9)
    ax.imshow(C[types].to_numpy(), cmap="Greys", vmin=0, vmax=1, aspect="auto")
    ax.set_xticks(range(len(types))); ax.set_xticklabels(types, rotation=45, ha="right")
    # full niche names: wrapped onto two lines when a row has room for them (>= 0.22 in), else cut with a visible ellipsis
    two = 1.9 / max(len(C), 1) >= 0.22
    lab = [f"{k} {names.get(k, '')}".strip() for k in C.index]
    cut = lambda t, n: t if len(t) <= n else t[:n - 1] + "…"
    lab = ["\n".join(textwrap.wrap(cut(t, 60), 30)[:2]) if two else cut(t, 30) for t in lab]
    ax.set_yticks(range(len(C))); ax.set_yticklabels(lab, linespacing=1.32)
    ax.set_title("mean neighbourhood fraction", loc="left")
    ax = sh.ax(3.35, 0.75, 1.5, 1.9); st.tidy(ax)
    sp = P.div(P.sum(1), axis=0)
    sp = sp[sorted(sp.columns, key=pnum)]
    left = np.zeros(len(sp))
    cols = [st.NEUTRAL if i % 2 else "#D5D8DB" for i in range(sp.shape[1])]
    for i, p in enumerate(sp.columns):
        ax.barh(np.arange(len(sp)), sp[p], left=left, color=cols[i], edgecolor="white", lw=0.3); left += sp[p].to_numpy()
    ax.set_yticks(range(len(sp))); ax.set_yticklabels(sp.index); ax.invert_yaxis(); ax.set_xlabel("share of niche units")
    unit = "sections" if set(map(str, sp.columns)) <= set(a.sections) else "patients"
    ax.set_title(f"{unit} per niche" + (" (one patient)" if unit == "sections" else ""), loc="left")
    X = []
    for s in a.sections:
        o = load_obs(a, s, ["author_structure", "cell_type"]); o["niche"] = NI.reindex(o.index); X.append(o.dropna())
    X = pd.concat(X)
    ccol, ctitle = (("author_structure", "niche x author structure") if "author_structure" in X else
                    ("cell_type", "niche x centre dominant class"))
    ct = pd.crosstab(X["niche"].astype(int), X[ccol].astype(str))
    ct = ct.div(ct.sum(1), axis=0)
    ax = sh.ax(5.35, 0.75, 1.7, 1.9)
    ax.imshow(ct.to_numpy(), cmap="Greys", vmin=0, vmax=1, aspect="auto")
    ax.set_xticks(range(ct.shape[1])); ax.set_xticklabels(ct.columns, rotation=45, ha="right")
    ax.set_yticks(range(len(ct))); ax.set_yticklabels(ct.index); ax.set_title(ctitle, loc="left")
    sh.panel("a", 0.02, 2.85); sh.panel("b", 3.0, 2.85); sh.panel("c", 4.95, 2.85)
    sh.save(Path(out), "FigS4_B1_niches")


def fig_b2(a, out):
    R = pd.read_csv(os.path.join(a.b2, "b2_units.tsv"), sep="\t")
    R = R[(R["tier"] == "TRB_T") & (R["family"] != "sensitivity")]
    subsets = list(dict.fromkeys(R["subset"]))
    # features with no estimate in this dataset (e.g. author_tumour_interface when the authors drew no Tumor region) are
    # dropped from the plot and listed in a footnote, instead of leaving an empty row
    est = R.groupby("feature")["observed"].apply(lambda v: v.notna().any())
    feats = [f for f in dict.fromkeys(R["feature"]) if est.get(f, False)]
    gone = [f for f in dict.fromkeys(R["feature"]) if not est.get(f, False)]
    subsets = subsets[:2]
    w = 2.3 if len(subsets) > 1 else 4.6   # one subset (one patient): one wide facet, no empty right half
    sh = st.Sheet(7.2, 0.9 + 0.19 * len(feats) + (0.12 if gone else 0))
    for j, sub in enumerate(subsets):
        ax = sh.ax(1.75 + j * 2.75, 0.45 + (0.12 if gone else 0), w, 0.19 * len(feats)); st.tidy(ax)
        for i, f in enumerate(feats):
            for u_i, (u, col) in enumerate(UNIT_COL.items()):
                r = R[(R["subset"] == sub) & (R["feature"] == f) & (R["unit"] == u)]
                if not len(r):
                    continue
                r = r.iloc[0]; y = i + (u_i - 1) * 0.22
                ax.plot([r["null_clone_block_lo"], r["null_clone_block_hi"]], [y, y], color=st.GUIDE, lw=2.2, solid_capstyle="butt")
                ax.plot([r["boot_ci_lo"], r["boot_ci_hi"]], [y, y], color=col, lw=st.LW_ERR)
                ax.scatter([r["observed"]], [y], s=6, color=col, zorder=3, lw=0)
        ax.axvline(0, **st.REF_KW)
        ax.set_yticks(range(len(feats))); ax.set_yticklabels(feats if j == 0 else []); ax.invert_yaxis()
        n = R[R["subset"] == sub]["n_patients"].iat[0]
        ax.set_title(f"{sub.replace('_', ' ')} ({n} patient{'s' if n != 1 else ''})", loc="left"); ax.set_xlabel("TCR - T (share)")
        ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(4))
    legend_patches(sh, 1.8, sh.H - 0.02, [(u.replace("_", " "), c) for u, c in UNIT_COL.items()] + [("clone-block null 95%", st.GUIDE)], 4, marker="o")
    if gone:
        sh.fig.text(1.75 / sh.W, 0.04 / sh.H, "not estimable here: " + ", ".join(gone), fontsize=st.FS_MIN, color=st.SUBTLE)
    sh.save(Path(out), "FigS5_B2_units")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for k in ("standard", "niches", "boundaries", "b2", "out"):
        ap.add_argument(f"--{k}", required=True)
    ap.add_argument("--samples", default=None, help="comma list of sections the B1 / B2 run used (same as SAMPLES in the slurm)")
    ap.add_argument("--names", default=None); ap.add_argument("--radius", type=float, default=24.0)
    ap.add_argument("--ref-label", default="Tcell", help="reference T label highlighted in FigS1b (Visium: T)")
    ap.add_argument("--nb-band", default="10,20", help="target neighbourhood size band in FigS1c, or none")
    a = ap.parse_args()
    st.apply()
    os.makedirs(a.out, exist_ok=True)
    a.sections = sorted(d for d in os.listdir(a.standard) if os.path.exists(os.path.join(a.standard, d, "manifest.json")))
    if a.samples:
        want = a.samples.split(","); miss = sorted(set(want) - set(a.sections))
        if miss:
            raise SystemExit(f"--samples not in {a.standard}: {miss}")
        a.sections = [s for s in a.sections if s in want]
    set_short(a.sections)
    E = pd.read_parquet(os.path.join(a.b2, "tcr_environment.parquet"))
    NI = pd.read_csv(os.path.join(a.niches, "niches.tsv.gz"), sep="\t").set_index("unit_key")["niche"]
    for name, fn in (("S1", lambda: fig_qc(a, E, a.out)), ("S2", lambda: fig_maps(a, E, NI, a.out)),
                     ("S3", lambda: fig_examples(a, E, a.out)), ("S4", lambda: fig_b1(a, NI, a.out)), ("S5", lambda: fig_b2(a, a.out))):
        fn(); print(f"Fig{name} done", flush=True)


if __name__ == "__main__":
    main()
