#!/usr/bin/env python3
"""Synthetic geometry tests for the Delaunay long-edge filter of xenium_shells.py.

Run: python tests/test_graph_filter.py  (writes tests/out/graph_filter_tests.tsv; exits 1 on failure)

Layouts (um, jittered hexagonal packing, 12 um spacing like Xenium centroids):
  two_islands_gap{G}   two 600 x 600 um tissue pieces separated by an empty gap of G um
  island_and_speck     a large piece plus a 30-cell speck 150 um away
  sparse_stroma        one piece whose right half has 3x lower density (contiguous tissue)
  hole                 one piece with an empty 200 um circular hole (lumen)
Checks per layout and filter:
  cross_edges          edges joining different pieces (must be 0 with the filter)
  hop_reach_other      focal cells in piece A whose hop shells reach piece B within 25 hops (must be 0)
  max_dist_per_hop     maximum focal-to-member distance divided by hop number (should stay near spacing)
  contiguous tissue must stay connected: largest component >= 99% of cells of one piece
"""
import os
import sys

import numpy as np
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "scripts"))
from xenium_shells import delaunay_adjacency, graph_members  # noqa: E402

RNG = np.random.default_rng(0)


def hexpatch(x0, y0, w, h, sp=12.0, jitter=2.0):
    xs, ys = [], []
    for r, y in enumerate(np.arange(0, h, sp * np.sqrt(3) / 2)):
        for x in np.arange((r % 2) * sp / 2, w, sp):
            xs.append(x0 + x); ys.append(y0 + y)
    p = np.c_[xs, ys]
    return p + RNG.normal(0, jitter, p.shape)


def layouts():
    out = {}
    for g in (30, 60, 150, 500):
        a, b = hexpatch(0, 0, 600, 600), hexpatch(600 + g, 0, 600, 600)
        out[f"two_islands_gap{g}"] = (np.r_[a, b], np.r_[np.zeros(len(a), int), np.ones(len(b), int)], True)
    a = hexpatch(0, 0, 600, 600); s = hexpatch(750, 250, 60, 60)
    out["island_and_speck"] = (np.r_[a, s], np.r_[np.zeros(len(a), int), np.ones(len(s), int)], True)
    a = hexpatch(0, 0, 300, 600); b = hexpatch(300, 0, 300, 600, sp=12 * np.sqrt(3))
    out["sparse_stroma"] = (np.r_[a, b], np.zeros(len(a) + len(b), int), False)
    a = hexpatch(0, 0, 800, 800); keep = np.linalg.norm(a - 400, axis=1) > 100
    out["hole"] = (a[keep], np.zeros(keep.sum(), int), False)
    return out


def main():
    rows, fail = [], 0
    for name, (xy, piece, separate) in layouts().items():
        tree = cKDTree(xy)
        occ = float(np.quantile(tree.query(xy, k=2)[0][:, 1], 0.99))
        focal = RNG.choice(np.where(piece == 0)[0], 40, replace=False)
        for filt in ("none", "cellcharter", "cellcharter+gap"):
            A, length, n_all, qc = delaunay_adjacency(xy, None, filt, 99.0, occ, tree)
            i, j = A.nonzero()
            cross = int((piece[i] != piece[j]).sum() // 2)
            r, c, d = graph_members(A, xy, focal, 25)
            hop = r % 26
            reach = len(set((r[piece[c] != piece[focal[r // 26]]] // 26).tolist()))
            ratio = float(np.max(d / hop)) if len(d) else np.nan
            comp_ok = qc["largest_component_frac"] >= (0.99 if not separate else 0.0)
            ok = True
            if filt == "cellcharter+gap":
                ok = (cross == 0 and reach == 0) if separate else comp_ok
            fail += not ok
            rows.append([name, filt, len(xy), n_all, qc["edges_kept"], qc["removed_percentile"], qc["removed_gap"],
                         cross, reach, round(ratio, 1), qc["components"], round(qc["largest_component_frac"], 4),
                         ("PASS" if ok else "FAIL") if filt == "cellcharter+gap" else "baseline (not checked)"])
    hdr = ["layout", "edge_filter", "cells", "edges", "kept", "removed_p99", "removed_gap", "cross_piece_edges",
           "focal_reaching_other_piece", "max_dist_per_hop_um", "components", "largest_component_frac", "check"]
    os.makedirs(os.path.join(os.path.dirname(os.path.abspath(__file__)), "out"), exist_ok=True)
    p = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out", "graph_filter_tests.tsv")
    with open(p, "w") as fh:
        fh.write("\t".join(hdr) + "\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")
    w = [max(len(str(x)) for x in col) for col in zip(hdr, *rows)]
    for r in [hdr] + rows:
        print("  ".join(str(x).ljust(k) for x, k in zip(r, w)))
    print(f"{'FAILED' if fail else 'all passed'}: {fail} failing checks -> {p}")
    sys.exit(1 if fail else 0)


if __name__ == "__main__":
    main()
