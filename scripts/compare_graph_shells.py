#!/usr/bin/env python3
"""Old vs new graph shells (legacy unfiltered Delaunay vs long-edge-filtered), per section and hop.

Inputs: two xenium_shells.slurm run folders (<run>/<sample>/shells/shells_{graph,physical}{.h5,_rows.tsv}).
Outputs in --out:
  graph_shell_compare_by_hop.tsv  section x hop: focal rows, empty rows, n_cells median, dist_max
                                  median / p95 / max, rows with dist_max > 250 um and > 1 mm, old and new
  graph_shell_feature_compare.tsv section x hop: per (focal, hop) row, Pearson r of the lognorm
                                  profiles old vs new (median, p05), fraction of rows whose member set
                                  changed (n_cells differs) and raw-count total ratio new/old
  edge_filter_by_section.tsv      the new run's edge_filter.json per section
  physical_identity.tsv           whether physical shells are unchanged (raw CSR identical)
"""
import argparse
import json
import os

import h5py
import numpy as np
import pandas as pd
from scipy import sparse


def csr(path, name):
    with h5py.File(path, "r") as f:
        g = f[name]
        return sparse.csr_matrix((g["data"][:], g["indices"][:], g["indptr"][:]), shape=tuple(g["shape"][:]))


def rowwise_r(A, B):
    """Pearson r between matching rows of two CSR matrices (dense per chunk)."""
    out = np.full(A.shape[0], np.nan)
    for s in range(0, A.shape[0], 2000):
        a = A[s:s + 2000].toarray(); b = B[s:s + 2000].toarray()
        a = a - a.mean(1, keepdims=True); b = b - b.mean(1, keepdims=True)
        den = np.sqrt((a * a).sum(1) * (b * b).sum(1))
        out[s:s + 2000] = np.where(den > 0, (a * b).sum(1) / np.where(den > 0, den, 1), np.nan)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--old", required=True)
    ap.add_argument("--new", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    secs = sorted(s for s in os.listdir(a.new) if os.path.exists(os.path.join(a.new, s, "shells", "shells_graph_rows.tsv")))
    hop_rows, feat_rows, ef_rows, phys = [], [], [], []
    for s in secs:
        o, n = os.path.join(a.old, s, "shells"), os.path.join(a.new, s, "shells")
        if not os.path.exists(os.path.join(o, "shells_graph_rows.tsv")):
            print(f"{s}: no legacy graph shells, skipped"); continue
        ef = json.load(open(os.path.join(n, "edge_filter.json")))
        ef_rows.append(dict(section=s, **ef))
        R = {}
        for tag, d in (("old", o), ("new", n)):
            R[tag] = pd.read_csv(os.path.join(d, "shells_graph_rows.tsv"), sep="\t", dtype={"focal_cell_id": str})
        if not (R["old"][["focal_cell_id", "shell"]].values == R["new"][["focal_cell_id", "shell"]].values).all():
            raise SystemExit(f"{s}: focal/shell rows differ between runs")
        for h, g in R["old"].groupby("shell"):
            gn = R["new"].loc[g.index]
            row = dict(section=s, hop=h)
            for tag, x in (("old", g), ("new", gn)):
                dm = x["dist_max_um"]
                row.update({f"{tag}_empty_rows": int((x["n_cells"] == 0).sum()), f"{tag}_n_cells_median": float(x["n_cells"].median()),
                            f"{tag}_dist_max_median": float(dm.median()), f"{tag}_dist_max_p95": float(dm.quantile(0.95)),
                            f"{tag}_dist_max_max": float(dm.max()), f"{tag}_rows_gt250um": int((dm > 250).sum()),
                            f"{tag}_rows_gt1mm": int((dm > 1000).sum())})
            row["focal_rows"] = len(g)
            hop_rows.append(row)
        Lo, Ln = csr(os.path.join(o, "shells_graph.h5"), "lognorm"), csr(os.path.join(n, "shells_graph.h5"), "lognorm")
        Ro, Rn = csr(os.path.join(o, "shells_graph.h5"), "raw"), csr(os.path.join(n, "shells_graph.h5"), "raw")
        r = rowwise_r(Lo, Ln)
        to, tn = np.asarray(Ro.sum(1)).ravel(), np.asarray(Rn.sum(1)).ravel()
        changed = (R["old"]["n_cells"].values != R["new"]["n_cells"].values)
        for h in sorted(R["old"]["shell"].unique()):
            m = (R["old"]["shell"].values == h)
            feat_rows.append(dict(section=s, hop=h, rows=int(m.sum()), rows_changed=int(changed[m].sum()),
                                  frac_rows_changed=float(changed[m].mean()),
                                  lognorm_r_median=float(np.nanmedian(r[m])) if np.isfinite(r[m]).any() else np.nan,
                                  lognorm_r_p05=float(np.nanquantile(r[m], 0.05)) if np.isfinite(r[m]).any() else np.nan,
                                  raw_total_ratio_median=float(np.median(np.divide(tn[m], to[m], out=np.full(m.sum(), np.nan), where=to[m] > 0)))))
        po, pn = os.path.join(o, "shells_physical.h5"), os.path.join(n, "shells_physical.h5")
        if os.path.exists(po) and os.path.exists(pn):
            A, B = csr(po, "raw"), csr(pn, "raw")
            phys.append(dict(section=s, identical=bool(A.shape == B.shape and (A != B).nnz == 0)))
        print(f"{s}: edges kept {ef['edges_kept']}/{ef['edges_total']}, rows changed {changed.mean():.1%}")
    pd.DataFrame(hop_rows).to_csv(os.path.join(a.out, "graph_shell_compare_by_hop.tsv"), sep="\t", index=False, float_format="%.4g")
    pd.DataFrame(feat_rows).to_csv(os.path.join(a.out, "graph_shell_feature_compare.tsv"), sep="\t", index=False, float_format="%.4g")
    pd.DataFrame(ef_rows).to_csv(os.path.join(a.out, "edge_filter_by_section.tsv"), sep="\t", index=False, float_format="%.4g")
    pd.DataFrame(phys).to_csv(os.path.join(a.out, "physical_identity.tsv"), sep="\t", index=False)
    H = pd.DataFrame(hop_rows)
    if len(H):
        agg = H.groupby("hop")[["old_dist_max_p95", "new_dist_max_p95", "old_rows_gt1mm", "new_rows_gt1mm"]].agg(
            {"old_dist_max_p95": "median", "new_dist_max_p95": "median", "old_rows_gt1mm": "sum", "new_rows_gt1mm": "sum"})
        print(agg.to_string())
    print(f"done -> {a.out}")


if __name__ == "__main__":
    main()
