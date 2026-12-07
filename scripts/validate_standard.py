#!/usr/bin/env python3
"""Check standardized sections (METHODS.md section 2 (local, not in git)) and, for Xenium, that conversion changed nothing.

Schema checks for every <dir>/<section>/: required files and columns, unique unit keys, numeric
coordinates, integer raw counts, TCR observations pointing at existing units, shells var equal to
expression var, exactly one shell-0 row per focal unit, and shell-0 counts equal the focal unit's
own counts. With --raw/--sheet/--calls/--shells (Xenium) it also compares with the sources: raw
counts and centroids, TCR-bearing cells (= tier_mccord of cell_calls.tsv), and shell matrices.
Exit code 1 if any check fails.
"""
import argparse
import json
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

OBS_REQ = ["unit_id", "dataset", "patient", "section", "unit_type", "x_um", "y_um", "x_raw", "y_raw", "cell_type"]
VAR_REQ = ["feature_id", "feature_name", "feature_class"]
TCR_REQ = ["dataset", "patient", "section", "unit_id", "unit_key", "unit_type", "x_um", "y_um", "assay", "chain",
           "cdr3_aa", "cdr3_nt", "clonotype_id", "count", "call_rule", "probe_valid", "tcr_bearing_cell", "pairing_status"]
SHELL_REQ = ["focal_key", "focal_cell_id", "shell", "scheme", "n_cells"]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("dir")
    ap.add_argument("--sheet"); ap.add_argument("--raw", default="data/raw")
    ap.add_argument("--calls"); ap.add_argument("--shells")
    args = ap.parse_args()
    import anndata as ad
    results = []

    def check(sec, name, ok, detail=""):
        results.append((sec, name, bool(ok), detail))

    secs = sorted(d for d in os.listdir(args.dir) if os.path.isdir(os.path.join(args.dir, d)))
    sheet = {}
    if args.sheet:
        with open(args.sheet) as fh:
            cols = fh.readline().rstrip("\n").split("\t")
            sheet = {r["sample"]: r for r in (dict(zip(cols, l.rstrip("\n").split("\t"))) for l in fh if l.strip())}
    for sec in secs:
        d = os.path.join(args.dir, sec)
        files = {f: os.path.exists(os.path.join(d, f)) for f in ("expression.h5ad", "tcr_observations.parquet", "manifest.json")}
        check(sec, "required files", all(files.values()), str([f for f, v in files.items() if not v]))
        if not files["expression.h5ad"]:
            continue
        A = ad.read_h5ad(os.path.join(d, "expression.h5ad"))
        check(sec, "obs columns", all(c in A.obs for c in OBS_REQ), str([c for c in OBS_REQ if c not in A.obs]))
        check(sec, "var columns", all(c in A.var for c in VAR_REQ), str([c for c in VAR_REQ if c not in A.var]))
        check(sec, "unit keys unique", A.obs_names.is_unique)
        check(sec, "coordinates finite", np.isfinite(A.obs[["x_um", "y_um"]].to_numpy()).all())
        X = A.X
        check(sec, "raw counts integer", np.issubdtype(X.dtype, np.integer) and (X.data >= 0).all() if X.nnz else True)
        T = pd.read_parquet(os.path.join(d, "tcr_observations.parquet")) if files["tcr_observations.parquet"] else pd.DataFrame()
        if len(T):
            check(sec, "tcr columns", all(c in T for c in TCR_REQ), str([c for c in TCR_REQ if c not in T]))
            check(sec, "tcr units exist", T["unit_key"].isin(A.obs_names).all())
            # counts in the observation table equal the probe columns of the expression matrix
            pos = {n: i for i, n in enumerate(A.var_names)}
            rows = A.obs_names.get_indexer(T["unit_key"])
            cols = np.array([pos[p] for p in T["probe"]])
            check(sec, "tcr counts = expression", np.array_equal(np.asarray(X[rows, cols]).ravel(), T["count"].to_numpy()))
            probe_cols = np.where(A.var["feature_class"].to_numpy() == "tcr_probe")[0]
            check(sec, "every probe detection listed", int((X[:, probe_cols] > 0).sum()) == len(T))
        focal = set(T.loc[T["tcr_bearing_cell"], "unit_key"]) if len(T) else set()
        for scheme in ("physical", "graph"):
            f = os.path.join(d, f"shells_{scheme}.h5ad")
            if not os.path.exists(f):
                continue
            S = ad.read_h5ad(f)
            check(sec, f"{scheme}: obs columns", all(c in S.obs for c in SHELL_REQ))
            check(sec, f"{scheme}: var = expression var", list(S.var_names) == list(A.var_names))
            s0 = S.obs[S.obs["shell"] == 0]
            check(sec, f"{scheme}: one shell-0 row per focal", s0["focal_key"].is_unique and len(s0) == S.obs["focal_key"].nunique())
            check(sec, f"{scheme}: focal = TCR-bearing cells", set(s0["focal_key"]) == focal,
                  f"{len(set(s0['focal_key']))} vs {len(focal)}")
            i0 = np.where(S.obs["shell"].to_numpy() == 0)[0]
            own = A.obs_names.get_indexer(s0["focal_key"])
            diff = abs(S.X[i0] - A.X[own]).sum() if len(i0) else 0
            check(sec, f"{scheme}: shell 0 = focal counts", diff == 0)
            if args.shells:
                from xenium_to_standard import read_csr
                src = read_csr(os.path.join(args.shells, sec, "shells", f"shells_{scheme}.h5"), "raw")
                check(sec, f"{scheme}: shells = source", src.shape == S.X.shape and abs(src - S.X).sum() == 0)
        if sheet.get(sec):
            from xenium_shells import read_10x_h5, read_parquet
            pre = os.path.join(args.raw, sheet[sec]["prefix"])
            R, bc, _ = read_10x_h5(pre + "_cell_feature_matrix.h5")
            pos = {b: i for i, b in enumerate(bc)}
            idx = [pos[u] for u in A.obs["unit_id"]]
            check(sec, "expression = source counts", abs(R[idx] - A.X).sum() == 0)
            c = read_parquet(pre + "_cells.parquet.gz").to_pandas().set_index("cell_id").loc[A.obs["unit_id"]]
            check(sec, "coordinates = source", np.allclose(c["x_centroid"].to_numpy(), A.obs["x_um"]) and
                  np.allclose(c["y_centroid"].to_numpy(), A.obs["y_um"]))
        if args.calls and len(T):
            cc = pd.read_csv(os.path.join(args.calls, sec, "calls", "cell_calls.tsv"), sep="\t", dtype=str)
            src = {f"{A.obs['dataset'].iat[0]}:{sec}:{u}" for u in cc.loc[cc["tier_mccord"] == "yes", "cell_id"]}
            check(sec, "TCR-bearing cells = source calls", src == focal, f"{len(src)} vs {len(focal)}")

    bad = [r for r in results if not r[2]]
    by_sec = {}
    for sec, name, ok, det in results:
        by_sec.setdefault(sec, [0, 0])[0 if ok else 1] += 1
    for sec, (g, b) in by_sec.items():
        print(f"{sec:<10} {g:3d} passed, {b} failed")
    for sec, name, ok, det in bad:
        print(f"FAILED {sec}: {name} {det}")
    print(f"total: {sum(r[2] for r in results)} passed, {len(bad)} failed")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
