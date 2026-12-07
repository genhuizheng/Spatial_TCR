#!/usr/bin/env python3
"""Check standardized sections (METHODS.md section 2 (local, not in git)) and, for Xenium, that conversion changed nothing.

Schema checks for every <dir>/<section>/: required files and columns, unique unit keys, numeric
coordinates, integer raw counts, TCR observations pointing at existing units, shells var equal to
expression var, exactly one shell-0 row per focal unit, and shell-0 counts equal the focal unit's
own counts. With --raw/--sheet/--calls/--shells (Xenium) it also compares with the sources: raw
counts and centroids, TCR-bearing cells (= tier_mccord of cell_calls.tsv), and shell matrices.
Independent checks (2026-12-07): shells files are required wherever a section has TCR-bearing cells
(missing = FAIL); layers["lognorm"] is recomputed from the raw shell counts (log1p(raw / gene total x
1e4), gene total over feature_class == gene); physical rings are re-summed from the expression matrix
and the centroids for --ring-sample focal cells (no shell code involved); graph shells must satisfy
the triangle bound dist_max <= hop x longest kept edge (edge_filter QC); manifest sources are
re-hashed (sha256 / size) and the shells' calls folder must be the --calls folder.
Exit code 1 if any check fails.
"""
import argparse
import json
import os
import sys

import numpy as np
import pandas as pd
from scipy import sparse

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
    ap.add_argument("--ring-sample", type=int, default=20, help="focal cells per section re-summed from scratch")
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
    cache = {}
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
            if "probe" in T and (T["probe"].astype(str) != "").all():
                # probe assays (Xenium): counts in the observation table equal the probe columns of the expression matrix
                pos = {n: i for i, n in enumerate(A.var_names)}
                rows = A.obs_names.get_indexer(T["unit_key"])
                cols = np.array([pos[p] for p in T["probe"]])
                check(sec, "tcr counts = expression", np.array_equal(np.asarray(X[rows, cols]).ravel(), T["count"].to_numpy()))
                probe_cols = np.where(A.var["feature_class"].to_numpy() == "tcr_probe")[0]
                check(sec, "every probe detection listed", int((X[:, probe_cols] > 0).sum()) == len(T))
            else:
                check(sec, "tcr: no probe columns (sequencing-based calls)", True, str(T["assay"].iat[0]))
                check(sec, "tcr: coordinates = unit coordinates", np.allclose(
                    A.obs.loc[T["unit_key"], ["x_um", "y_um"]].to_numpy(float), T[["x_um", "y_um"]].to_numpy(float)))
        focal = set(T.loc[T["tcr_bearing_cell"], "unit_key"]) if len(T) else set()
        man = json.load(open(os.path.join(d, "manifest.json"))) if files["manifest.json"] else {}
        if man.get("source_h5ad") and os.path.exists(man["source_h5ad"]):
            # sequencing-based datasets deposited as AnnData (GSE328481): compare with the source file
            Src = ad.read_h5ad(man["source_h5ad"])
            sid = Src.obs["cellID"].astype(str).to_numpy()
            pos_ = pd.Index(sid).get_indexer(A.obs["unit_id"].astype(str))
            check(sec, "source: every unit found", (pos_ >= 0).all() and len(pos_) == Src.n_obs)
            SX = sparse.csr_matrix(Src.X)[pos_]
            check(sec, "source: var names equal", list(Src.var_names) == list(A.var_names))
            check(sec, "expression = source counts", abs(SX - A.X.astype(SX.dtype)).sum() == 0)
            sc = float(man["coordinates"]["scale_to_um"])
            check(sec, "coordinates = source x scale", np.allclose(Src.obs["x"].to_numpy(float)[pos_] * sc, A.obs["x_um"]) and
                  np.allclose(Src.obs["y"].to_numpy(float)[pos_] * sc, A.obs["y_um"]), f"scale {sc}")
            for ch in ("TRA", "TRB"):
                v = Src.obs[f"{ch}cdr3aa"].astype(str).replace("nan", "").to_numpy()[pos_]
                want = {(k, c) for k, c in zip(A.obs_names, v) if c}
                got = set(zip(T.loc[T["chain"] == ch, "unit_key"], T.loc[T["chain"] == ch, "cdr3_aa"])) if len(T) else set()
                check(sec, f"source: {ch} CDR3 calls = observations", want == got, f"{len(want)} vs {len(got)}")
            check(sec, "author labels kept", np.array_equal(Src.obs["anno"].astype(str).to_numpy()[pos_], A.obs["cell_type"].astype(str).to_numpy()))
            del Src, SX
        if man.get("source_10x_h5") and os.path.exists(man["source_10x_h5"]):
            # Visium (GSE179572): compare with the 10x matrix, the spatial tar and the TRB spot table
            import scanpy as sc
            from scipy.spatial import cKDTree
            from visium_to_standard import lattice_um_per_px, read_spatial
            Src = sc.read_10x_h5(man["source_10x_h5"])
            bc = np.array(Src.obs_names.astype(str))
            pos_ = pd.Index(bc).get_indexer(A.obs["unit_id"].astype(str))
            nn_ = cKDTree(A.obs[["x_um", "y_um"]].to_numpy(float)).query(A.obs[["x_um", "y_um"]].to_numpy(float), k=2)[0][:, 1]
            # scale is set from same-row lattice neighbours (= 100 um by construction); the nearest neighbour is usually
            # the diagonal one, which is shorter when the image is slightly anisotropic (GSE238071 UKF269: 98.4 um), so 2%
            check(sec, "spot spacing 100 um (within 2%)", abs(np.median(nn_) - 100) < 2, f"median nn {np.median(nn_):.2f} um")
            check(sec, "source: every spot found", (pos_ >= 0).all() and len(pos_) == Src.n_obs)
            check(sec, "source: gene ids equal", list(Src.var["gene_ids"].astype(str)) == list(A.var["feature_id"].astype(str)))
            SX = sparse.csr_matrix(Src.X)[pos_]
            check(sec, "expression = source counts", abs(SX - A.X.astype(SX.dtype)).sum() == 0)
            if man.get("source_spatial_tar"):
                P, sf, _ = read_spatial(man["source_spatial_tar"])
            else:
                from sptcr_to_standard import read_positions_csv
                P = read_positions_csv(man["source_positions_csv"])
            sc_ = lattice_um_per_px(P)[0]
            Pp = P.loc[A.obs["unit_id"].astype(str)]
            check(sec, "coordinates = tissue positions x lattice scale (100 um spacing)",
                  np.allclose(Pp["pxl_col"].to_numpy(float) * sc_, A.obs["x_um"]) and np.allclose(Pp["pxl_row"].to_numpy(float) * sc_, A.obs["y_um"]),
                  f"scale {sc_:.5f}")
            if man.get("source_tcr_long"):
                Lg = pd.read_csv(man["source_tcr_long"], sep="\t", dtype={"barcode": str, "cdr3_nt": str})
                Lg = Lg[(Lg["chain"] == "TRB") & Lg["barcode"].isin(set(A.obs["unit_id"].astype(str)))]
                want = Lg.groupby(["barcode", "cdr3_nt"])["umi_count"].sum()
                got = T.set_index(["unit_id", "cdr3_nt"])["count"] if len(T) else pd.Series(dtype=float)
                check(sec, "source: TRB spot calls = observations (UMIs)", set(want.index) == set(got.index) and
                      np.allclose(want.sort_index().to_numpy(float), got.sort_index().to_numpy(float)), f"{len(want)} vs {len(got)}")
            if man.get("source_tcr_processed"):
                # GSE238071: observations re-derived from the authors' processed table; author spot tracks re-read
                from rds_read import read_rds, to_py
                from sptcr_to_standard import IVY_GROUP, load_processed, observations
                if "_sptcr" not in cache:
                    H_ = to_py(read_rds(man["source_histology"])); H_["barcodes"] = H_["barcodes"].astype(str)
                    cache["_sptcr"] = (H_, load_processed(man["source_tcr_processed"], H_))
                H_, PR = cache["_sptcr"]
                hsmp = [k for k, v in PR.items() if v["index"] == man["processed_list_index"]][0]
                Hh = H_[H_["sample"] == hsmp].set_index("barcodes")
                ids = A.obs["unit_id"].astype(str)
                check(sec, "linkage: authors' spot set = in-tissue spots", set(Hh.index) == set(P.index[P["in_tissue"] == 1]) == set(ids))
                check(sec, "author IVY histology kept", np.array_equal(Hh["Histology_IVY"].reindex(ids).astype(str).to_numpy(),
                                                                    A.obs["author_ivy"].astype(str).to_numpy()))
                check(sec, "author_structure = IVY grouping", np.array_equal(
                    A.obs["author_ivy"].astype(str).map(IVY_GROUP).fillna("unassigned").to_numpy(), A.obs["author_structure"].astype(str).to_numpy()))
                check(sec, "author TCR class kept", np.array_equal(Hh["TCR_prams"].reindex(ids).astype(str).to_numpy(),
                                                                A.obs["author_tcr_class"].astype(str).to_numpy()))
                want, _ = observations(PR[hsmp]["spot_TCR"], list(ids))
                want = want.set_index(["barcode", "cdr3_aa"])["count"]
                got = T.set_index(["unit_id", "cdr3_aa"])["count"] if len(T) else pd.Series(dtype=float)
                check(sec, "source: processed TRB calls = observations (UMIs)", set(want.index) == set(got.index) and
                      np.allclose(want.sort_index().to_numpy(float), got.sort_index().to_numpy(float)), f"{len(want)} vs {len(got)}")
                check(sec, "source: every processed CDR3 kept", set(PR[hsmp]["spot_TCR"]["CDR3_aa"].dropna().astype(str)) ==
                      set(T["cdr3_aa"].astype(str)), "")
                rawp = os.path.join(d, "tcr_source_raw.parquet")
                if man.get("source_tcr_raw_geo", "").endswith(".csv.gz"):
                    Rg = pd.read_csv(man["source_tcr_raw_geo"], low_memory=False)
                    Rs = pd.read_parquet(rawp) if os.path.exists(rawp) else pd.DataFrame()
                    def same_col(a, b):  # missing values read back as None from parquet and NaN from the CSV
                        a, b = a.reset_index(drop=True), b.reset_index(drop=True)
                        na = a.isna()
                        return na.equals(b.isna()) and a[~na].astype(str).equals(b[~na].astype(str))
                    check(sec, "raw GEO calls copied verbatim", len(Rs) == len(Rg) and all(same_col(Rs[c], Rg[c]) for c in Rg.columns),
                          f"{len(Rs)} vs {len(Rg)} rows, {Rg.shape[1]} columns")
            del Src, SX
        if man.get("source_slideseq"):
            # SCP1348 Slide-TCR-seq: re-read the expression file, the author bead table and the per-UMI TCR table
            from scipy.spatial import cKDTree
            from slidetcr_to_standard import CLASSES, HARM, UM_PER_PX, UNIFIED
            ss = man["source_slideseq"]
            D = pd.read_csv(ss["cell_clones"], index_col=0); D.index = D.index.astype(str)
            ids = A.obs["unit_id"].astype(str).to_numpy()
            check(sec, "units = author-annotated beads", set(ids) == set(D.index) and len(ids) == len(D))
            D = D.loc[ids]
            check(sec, "coordinates = author x, y x 0.65 um", np.allclose(D["x"].to_numpy(float) * UM_PER_PX, A.obs["x_um"]) and
                  np.allclose(D["y"].to_numpy(float) * UM_PER_PX, A.obs["y_um"]))
            xy_ = A.obs[["x_um", "y_um"]].to_numpy(float)
            nn_ = np.median(cKDTree(xy_).query(xy_, k=2)[0][:, 1])
            check(sec, "bead pitch 8-11 um (10 um beads)", 8 <= nn_ <= 11, f"median nn {nn_:.2f} um")
            check(sec, "author type / region / TRB kept", np.array_equal(D["type"].astype(str).to_numpy(), A.obs["author_cell_type"].astype(str).to_numpy())
                  and np.array_equal(D["spot"].astype(str).to_numpy(), A.obs["author_region"].astype(str).to_numpy())
                  and np.array_equal(D["TRBs"].fillna("").astype(str).to_numpy(), A.obs["author_trb"].astype(str).to_numpy()))
            wc = [c for c in D.columns if c in HARM]
            Wu = np.zeros((len(D), len(CLASSES)))
            for c in wc:
                Wu[:, CLASSES.index(UNIFIED[HARM[c]])] += D[c].to_numpy(float)
            Wu = Wu / np.maximum(Wu.sum(axis=1, keepdims=True), 1e-300)
            check(sec, "comp_ = RCTD weights by class / row sum", np.allclose(Wu, A.obs[[f"comp_{c}" for c in CLASSES]].to_numpy(float), atol=1e-6))
            want = set(zip(ids[D["TRBs"].notna().to_numpy()], D["TRBs"].dropna().astype(str)))
            got = set(zip(T["unit_id"].astype(str), T["cdr3_aa"].astype(str))) if len(T) else set()
            check(sec, "source: author TRB calls = observations", want == got, f"{len(want)} vs {len(got)}")
            if ss["expression_format"] == "npz_csc":
                import ast
                z = np.load(ss["expression_file"], allow_pickle=False)
                gb = pd.read_csv(ss["genes_barcodes"]); genes = ast.literal_eval(gb["Genes"].iat[0]); bcs = ast.literal_eval(gb["Barcodes"].iat[0])
                M = sparse.csc_matrix((z["data"], z["indices"], z["indptr"]), shape=tuple(z["shape"]))
                M = M.tocsr() if M.shape[0] == len(bcs) else M.T.tocsr()
                p_ = pd.Index([b if b.endswith("-1") else b + "-1" for b in bcs]).get_indexer(ids)
                check(sec, "expression = npz counts", (p_ >= 0).all() and abs(M[p_] - A.X.astype(M.dtype)).sum() == 0)
                check(sec, "genes = npz gene list", list(genes) == list(A.var["feature_name"].astype(str)))
                if ss.get("dge_text"):
                    # the deposited text matrix (genes x beads), compared in full on the converted beads
                    Xc = A.X.tocsc(); bad_g = 0; ng = 0; names_ok = True
                    with open(ss["dge_text"]) as fh:
                        hdr = fh.readline().rstrip("\n").split("\t")[1:]
                        q_ = pd.Index([b if b.endswith("-1") else b + "-1" for b in hdr]).get_indexer(ids)
                        for g_, line in enumerate(fh):
                            nm, rest = line.split("\t", 1)
                            v = np.fromstring(rest, sep="\t")
                            names_ok &= g_ < len(genes) and nm == genes[g_]
                            col = np.zeros(len(ids)); s_, e_ = Xc.indptr[g_], Xc.indptr[g_ + 1]
                            col[Xc.indices[s_:e_]] = Xc.data[s_:e_]
                            bad_g += int(not np.array_equal(v[q_], col)); ng += 1
                    check(sec, "expression = deposited DGE text (all genes)", (q_ >= 0).all() and names_ok and bad_g == 0 and ng == A.n_vars,
                          f"{bad_g} of {ng} genes differ")
            elif ss["expression_format"] == "cellxgene_h5ad":
                import h5py
                with h5py.File(ss["expression_file"], "r") as h:
                    dec = lambda ds: [b.decode() if isinstance(b, bytes) else str(b) for b in ds[:]]
                    idx = np.array(dec(h["obs"][h["obs"].attrs.get("_index", "_index")]))
                    p_ = pd.Index(idx).get_indexer(ids)
                    check(sec, "source: every bead found", (p_ >= 0).all())
                    sxy = h["obsm"]["spatial"][:][p_]
                    check(sec, "source: x, y = author table", np.allclose(sxy, D[["x", "y"]].to_numpy(float)))
                    g = h["var"]["gene"]
                    gn = list(np.array(dec(g["categories"]), dtype=object)[g["codes"][:]]) if isinstance(g, h5py.Group) else dec(g)
                    check(sec, "genes = cellxgene var gene", gn == list(A.var["feature_name"].astype(str)))
                    x = h["X"]
                    M = sparse.csr_matrix((x["data"][:], x["indices"][:], x["indptr"][:]), shape=tuple(x.attrs["shape"]))
                    check(sec, "expression = cellxgene X", abs(M[p_] - A.X.astype(M.dtype)).sum() == 0)
            else:
                import h5py
                with h5py.File(ss["expression_file"], "r") as h:
                    idx = np.array([b.decode() if isinstance(b, bytes) else str(b) for b in h["obs"]["_index"][:]])
                    idx = np.array([b if b.endswith("-1") else b + "-1" for b in idx])
                    p_ = pd.Index(idx).get_indexer(ids)
                    check(sec, "source: every bead found", (p_ >= 0).all())
                    check(sec, "source: x, y = author table", np.allclose(h["obs"]["x"][:][p_], D["x"].to_numpy(float)) and
                          np.allclose(h["obs"]["y"][:][p_], D["y"].to_numpy(float)))
                    gn = [g.decode() if isinstance(g, bytes) else str(g) for g in h["var"]["_index"][:]]
                    check(sec, "genes = h5ad var", gn == list(A.var["feature_name"].astype(str)))
                    o_ = np.argsort(p_); bad_r = 0; Xr = A.X.tocsr()
                    for s_ in range(0, len(o_), 1000):
                        sel = o_[s_:s_ + 1000]; ps = p_[sel]  # increasing file rows
                        B = h["X"][ps[0]:ps[-1] + 1][ps - ps[0]]
                        bad_r += int(np.abs(B - Xr[sel].toarray()).sum() > 0)
                    check(sec, "expression = h5ad X", bad_r == 0, f"{bad_r} blocks differ")
            if ss.get("clone_bcumi"):
                U = pd.read_csv(ss["clone_bcumi"]); CLx = pd.read_csv(ss["clones_txt"], sep="\t")
                aa = dict(zip(CLx["cloneId"], CLx["aaSeqImputedCDR3"].astype(str)))
                tb = U[U["chains"] == "TRB"]
                um = {}
                for b_, c_, u_ in zip(tb["bc"].astype(str) + "-1", tb["cloneId"].map(aa), tb["umi"]):
                    um.setdefault((b_, c_), set()).add(u_)
                exp_ = np.array([len(um.get((b_, c_), ())) for b_, c_ in zip(T["unit_id"].astype(str), T["cdr3_aa"].astype(str))], float)
                check(sec, "source: counts = distinct UMIs in clone_bcumi", np.array_equal(exp_, T["count"].to_numpy(float)))
                rawp = os.path.join(d, "tcr_source_raw.parquet")
                Rs = pd.read_parquet(rawp) if os.path.exists(rawp) else pd.DataFrame()
                check(sec, "raw per-UMI table copied verbatim", len(Rs) == len(U) and all(
                    Rs[c].astype(str).reset_index(drop=True).equals(U[c].astype(str).reset_index(drop=True)) for c in U.columns))
            for k_, f_ in ss.get("labels", {}).items():
                with open(f_) as fh:
                    lb = [x.strip().strip('"') for x in fh.readline().strip().split(",")]
                    lv = [x.strip().strip('"') for x in fh.readline().strip().split(",")]
                s_ = pd.Series(lv, index=[x if x.endswith("-1") else x + "-1" for x in lb])
                check(sec, f"author {k_} kept", np.array_equal(s_.reindex(ids).fillna("").astype(str).to_numpy(),
                                                             A.obs["author_tcr_" + k_].astype(str).to_numpy()))
        for src in man.get("sources", []):
            pth = src.get("path")
            if not pth:
                continue
            ok = os.path.exists(pth)
            det = pth
            if ok and src.get("bytes") is not None:
                ok = os.path.getsize(pth) == src["bytes"]; det += " size"
            if ok and src.get("sha256"):
                import hashlib
                h = hashlib.sha256()
                with open(pth, "rb") as fh:
                    for b in iter(lambda: fh.read(1 << 20), b""):
                        h.update(b)
                ok = h.hexdigest() == src["sha256"]; det += " sha256"
            check(sec, f"manifest source intact: {os.path.basename(pth)}", ok, det)
        gene = A.var["feature_class"].to_numpy() == "gene"
        for scheme in ("physical", "graph"):
            f = os.path.join(d, f"shells_{scheme}.h5ad")
            if not os.path.exists(f):
                check(sec, f"{scheme}: shells file present", not focal,
                      f"missing with {len(focal)} TCR-bearing cells" if focal else "no TCR-bearing cells: not applicable")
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
                check(sec, f"{scheme}: shells = source copy", src.shape == S.X.shape and abs(src - S.X).sum() == 0)
            # lognorm recomputed from the raw shell counts
            raw = S.X.tocsr().astype(np.float64)
            gt = np.asarray(raw[:, gene].sum(axis=1)).ravel()
            ln = raw.multiply(np.divide(1e4, gt, out=np.zeros_like(gt), where=gt > 0)[:, None]).tocsr()
            ln.data = np.log1p(ln.data)
            L = S.layers["lognorm"].tocsr() if "lognorm" in S.layers else None
            check(sec, f"{scheme}: lognorm = recomputed", L is not None and L.shape == ln.shape and
                  (abs(L.astype(np.float64) - ln).max() if L.nnz or ln.nnz else 0) < 1e-4)
            cfgd = json.loads(S.uns["shell_definition"]) if "shell_definition" in S.uns else {}
            if args.calls and cfgd.get("calls"):
                check(sec, f"{scheme}: shells used the --calls folder",
                      os.path.realpath(cfgd["calls"]).startswith(os.path.realpath(args.calls)), cfgd["calls"])
            ob = S.obs
            if scheme == "physical" and cfgd.get("width_um") and len(i0):
                # independent re-summation of rings from expression + centroids
                w = float(cfgd["width_um"]); K = int(cfgd["n_physical_rings"])
                xy = A.obs[["x_um", "y_um"]].to_numpy(float)
                rng = np.random.default_rng(0)
                fk = rng.choice(np.array(sorted(set(s0["focal_key"]))), min(args.ring_sample, len(s0)), replace=False)
                Xr = A.X.tocsr()
                bad_ = 0
                for k_ in fk:
                    fi = A.obs_names.get_loc(k_)
                    dd = np.linalg.norm(xy - xy[fi], axis=1)
                    ring = np.maximum(np.ceil(dd / w - 1e-9).astype(int), 1)
                    ring[fi] = 0
                    rows_ = np.where(ob["focal_key"].to_numpy() == k_)[0]
                    for r_ in rows_:
                        sh = int(ob["shell"].iat[r_])
                        if sh > K:
                            continue
                        mem = np.where((ring == sh) & ((dd <= K * w) | (sh == 0)))[0]
                        exp_ = np.asarray(Xr[mem].sum(axis=0)).ravel()
                        bad_ += int(np.abs(exp_ - S.X[r_].toarray().ravel()).sum() > 0)
                check(sec, "physical: rings re-summed from scratch", bad_ == 0, f"{bad_} rows differ in {len(fk)} focal cells")
            if scheme == "graph":
                q = cfgd.get("edge_filter_qc") or {}
                lm = q.get("length_max_kept_um")
                if lm:
                    h = ob["shell"].to_numpy(); dm = pd.to_numeric(ob["dist_max_um"], errors="coerce").to_numpy()
                    viol = int(np.sum((h > 0) & np.isfinite(dm) & (dm > h * lm + 1e-6)))
                    check(sec, "graph: dist_max <= hop x longest kept edge", viol == 0, f"{viol} rows; longest kept edge {lm:.1f} um")
                else:
                    check(sec, "graph: edge filter recorded", False, "no edge_filter_qc in shell_definition (legacy unfiltered graph)")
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
    pd.DataFrame(results, columns=["section", "check", "passed", "detail"]).to_csv(
        os.path.join(args.dir, "validation_checks.tsv"), sep="	", index=False)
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
