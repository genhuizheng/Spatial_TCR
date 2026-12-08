#!/usr/bin/env python3
"""Check the SCP1348 CELLxGENE h5ads (data/raw/cellxgene_02b01703, scripts/cellxgene_download.py) before any conversion.
Declared before the files were opened for analysis (METHODS.md 7f.10); a FAIL stops the melanoma conversion.

Per puck (author table = SCP1348 other/Puck_<puck>_cell_clones.csv, the authors' annotated beads):
  K1 beads        CELLxGENE obs index == author bead ids (set; order reported)
  K2 coordinates  obsm['spatial'] == author x, y (pixels; max |diff|)
  K3 author track obs Cell_Type == type, Cell_Type_Max_Weight == maxw, Tissue_Region == spot; two representation rules found on
                  the first run of this check (outputs/qc/20261207_154029_cellxgene_check, logs/scp/cxg_k3diag.txt) and applied
                  explicitly, both reported: TRB_CDR3 = "<4-digit clone index>_<CDR3 aa>" (prefix stripped before comparing
                  with TRBs; the called bead set must be identical); RCTD weight columns are row-normalised in CELLxGENE
                  (rows sum to 1), compared with the author weights divided by their row sum
  K4 counts       X has only non-negative integer values (every stored value); no raw/ or layers
  K5 metadata     donor_id / disease / tissue as in metadata/scp1348_cellxgene.tsv (one value per file)
  K6 p09 only     CELLxGENE X vs the SCP npz (Puck_220408_09_sparse_matrix.npz + genenames_barcodes.csv) on the same beads:
                  genes matched by the authors' symbol (var `gene`; feature_name has duplicates, reported); every count of the
                  shared genes equal; genes only in the npz and
                  the counts they carry reported (CELLxGENE drops symbols it cannot map to its gene reference)
Outputs (--out): cellxgene_check.tsv (puck, check, status, detail), p09_gene_diff.tsv, cellxgene_check.json. Exit 1 on FAIL.
Reads h5ad with h5py and the npz with allow_pickle=False; no pickles.
"""
import argparse
import ast
import json
import os
import sys
import time

import h5py
import numpy as np
import pandas as pd
from scipy import sparse

W = ["B-cell", "CD4", "CD8 Exh.", "CD8 NonExh.", "Myeloid", "Plasma", "Tfh", "Treg", "Tumor"]


def col(h, name):
    o = h["obs"][name]
    if isinstance(o, h5py.Group):
        cats = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in o["categories"][:]], dtype=object)
        codes = o["codes"][:]
        out = np.where(codes >= 0, cats[np.clip(codes, 0, None)], None)
        return pd.Series(out, dtype=object)
    v = o[:]
    return pd.Series([x.decode() if isinstance(x, bytes) else x for x in v]) if v.dtype.kind in "OS" else pd.Series(v)


def strs(ds):
    return [x.decode() if isinstance(x, bytes) else str(x) for x in ds[:]]


def var_names(h, prefer="gene"):
    """gene symbols of X columns: var `gene` (the authors' symbol, kept by CELLxGENE curation) if present, else feature_name."""
    v = h["var"]
    for c in (prefer, "feature_name"):
        if c in v:
            o = v[c]
            if isinstance(o, h5py.Group):
                cats = np.array(strs(o["categories"]), dtype=object); return list(cats[o["codes"][:]]), c
            return strs(o), c
    return strs(v[v.attrs.get("_index", "_index")]), "_index"


def _unused(h):
    v = h["var"]
    if "feature_name" in v:
        o = v["feature_name"]
        if isinstance(o, h5py.Group):
            cats = np.array(strs(o["categories"]), dtype=object); return list(cats[o["codes"][:]])
        return strs(o)
    return strs(v[v.attrs.get("_index", "_index")])


def csr(h):
    x = h["X"]
    if isinstance(x, h5py.Dataset):
        return sparse.csr_matrix(x[:])
    shp = tuple(x.attrs["shape"])
    enc = x.attrs.get("encoding-type", "csr_matrix")
    M = (sparse.csr_matrix if enc == "csr_matrix" else sparse.csc_matrix)((x["data"][:], x["indices"][:], x["indptr"][:]), shape=shp)
    return M.tocsr()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--table", default="metadata/scp1348_cellxgene.tsv")
    ap.add_argument("--dir", default="data/raw/cellxgene_02b01703")
    ap.add_argument("--root", default="data/raw/SCP1348/SCP1348")
    ap.add_argument("--pucks", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    T = pd.read_csv(a.table, sep="\t", comment="#", dtype=str).set_index("puck")
    R = []
    add = lambda p, c, s, d: R.append(dict(puck=p, check=c, status=s, detail=d))
    for p in a.pucks.split(","):
        t = T.loc[p]
        f = os.path.join(a.dir, t["dataset_version_id"] + ".h5ad")
        D = pd.read_csv(os.path.join(a.root, "other", f"Puck_{p}_cell_clones.csv"), index_col=0)
        D.index = D.index.astype(str)
        with h5py.File(f, "r") as h:
            idx = strs(h["obs"][h["obs"].attrs.get("_index", "_index")])
            same_set = set(idx) == set(D.index)
            add(p, "K1_beads", "PASS" if same_set and len(idx) == len(D) else "FAIL",
                f"cellxgene {len(idx)}, author {len(D)}, shared {len(set(idx) & set(D.index))}, same order {idx == list(D.index)}")
            pos = pd.Index(idx).get_indexer(D.index)
            if (pos < 0).any():
                add(p, "K2_coordinates", "FAIL", "beads missing"); continue
            xy = h["obsm"]["spatial"][:][pos]
            dxy = float(np.abs(xy - D[["x", "y"]].to_numpy(float)).max())
            add(p, "K2_coordinates", "PASS" if dxy < 1e-3 else "FAIL", f"max |diff| {dxy:.3g} px")
            o = {c: col(h, c).to_numpy()[pos] for c in ("Cell_Type", "Cell_Type_Max_Weight", "TRB_CDR3", "Tissue_Region")}
            ty = (pd.Series(o["Cell_Type"]).astype(str).to_numpy() == D["type"].astype(str).to_numpy()).mean()
            mw = float(np.nanmax(np.abs(pd.to_numeric(pd.Series(o["Cell_Type_Max_Weight"]), errors="coerce").to_numpy() - D["maxw"].to_numpy(float))))
            norm = lambda v: pd.Series(v).fillna("").astype(str).replace({"nan": "", "None": ""}).to_numpy()
            raw_trb = norm(o["TRB_CDR3"])
            pref = pd.Series(raw_trb).str.match(r"^\d{4}_").to_numpy()
            strip = pd.Series(raw_trb).str.replace(r"^\d{4}_", "", regex=True).to_numpy()
            tr_raw = (raw_trb == norm(D["TRBs"])).mean()
            tr = (strip == norm(D["TRBs"])).mean()
            same_called = bool(((strip != "") == (norm(D["TRBs"]) != "")).all())
            n_pref = int(pref.sum()); n_call = int((raw_trb != "").sum())
            rg = (norm(o["Tissue_Region"]) == norm(D["spot"])).mean()
            wc = [c for c in W if c in D and c in h["obs"]]
            Xw = np.column_stack([col(h, c).to_numpy(float)[pos] for c in wc]); Yw = D[wc].to_numpy(float)
            wd_raw = float(np.nanmax(np.abs(Xw - Yw)))
            wd = float(np.nanmax(np.abs(Xw - Yw / Yw.sum(1, keepdims=True))))
            cx_rs = float(np.median(Xw.sum(1))); au_rs = float(np.median(Yw.sum(1)))
            ok = ty == 1 and tr == 1 and same_called and n_pref == n_call and rg == 1 and mw < 1e-5 and wd < 1e-6
            add(p, "K3_author_track", "PASS" if ok else "FAIL",
                f"type agree {ty:.4f}; maxw max|diff| {mw:.2g}; TRB agree {tr:.4f} after stripping the clone-index prefix "
                f"({n_pref} of {n_call} values prefixed; verbatim agree {tr_raw:.4f}); same called beads {same_called} "
                f"(author called {int((norm(D['TRBs']) != '').sum())}); region agree {rg:.4f}; weights max|diff| {wd:.2g} vs row-normalised "
                f"author weights (verbatim {wd_raw:.2g}; row-sum median cellxgene {cx_rs:.3f}, author {au_rs:.3f})")
            X = csr(h)
            dat = X.data
            isint = bool(np.all(dat == np.round(dat))) and bool((dat >= 0).all())
            extra = [k for k in ("raw",) if k in h] + ([f"layers:{list(h['layers'].keys())}"] if "layers" in h and len(h["layers"].keys()) else [])
            add(p, "K4_counts", "PASS" if isint and not extra else "FAIL",
                f"{X.shape[0]} x {X.shape[1]}, nnz {X.nnz}, all non-negative integer {isint}, max {dat.max():.0f}; extra matrices {extra or 'none'}")
            md = {c: sorted(set(col(h, c).astype(str))) for c in ("donor_id", "disease", "tissue")}
            okm = md["donor_id"] == [t["donor_id"]] and md["disease"] == [t["disease"]] and md["tissue"] == [t["tissue"]]
            add(p, "K5_metadata", "PASS" if okm else "FAIL", json.dumps(md))
            if p == "220408_09":
                z = np.load(os.path.join(a.root, "other", "Puck_220408_09_sparse_matrix.npz"), allow_pickle=False)
                M = sparse.csc_matrix((z["data"], z["indices"], z["indptr"]), shape=tuple(z["shape"]))
                gb = pd.read_csv(os.path.join(a.root, "other", "Puck_220408_09_genenames_barcodes.csv"))
                genes = ast.literal_eval(gb["Genes"].iat[0]); bcs = ast.literal_eval(gb["Barcodes"].iat[0])
                M = M.tocsr() if M.shape[0] == len(bcs) else M.T.tocsr()
                bcs = [b if b.endswith("-1") else b + "-1" for b in bcs]
                rp = pd.Index(bcs).get_indexer(D.index)
                N = M[rp]
                C = X[pos]
                cg, cname = var_names(h)
                fn, _ = var_names(h, prefer="feature_name")
                gi = pd.Index(cg)
                npz_g = pd.Index(genes)
                dup_c = set(gi[gi.duplicated()]); dup_n = set(npz_g[npz_g.duplicated()])
                shared = [g for g in npz_g.unique() if g in set(cg) and g not in dup_c and g not in dup_n]
                dup = f"npz {len(dup_n)}, cellxgene `{cname}` {len(dup_c)} (feature_name duplicated {int(pd.Index(fn).duplicated().sum())}); duplicated names excluded from the entry comparison"
                ni = npz_g.get_indexer(shared)
                ci = gi.get_indexer(shared)
                diff = (N[:, ni] - C[:, ci]); diff.eliminate_zeros()
                only_npz = [g for g in npz_g.unique() if g not in set(cg)]
                only_cxg = [g for g in cg if g not in set(npz_g)]
                onl_idx = [i for i, g in enumerate(npz_g) if g not in set(cg)]
                tot_n = float(N.sum()); lost = float(N[:, onl_idx].sum()) if onl_idx else 0.0
                sh_n = float(N[:, ni].sum()); sh_c = float(C[:, ci].sum()); tot_c = float(C.sum())
                add(p, "K6_p09_vs_npz", "PASS" if diff.nnz == 0 else "FAIL",
                    f"beads {len(rp)} (all in npz {bool((rp >= 0).all())}); genes npz {len(npz_g)}, cellxgene {len(cg)}; duplicated: {dup}; "
                    f"shared by symbol {len(shared)}; unequal entries on shared genes {diff.nnz}; genes only in npz {len(only_npz)} "
                    f"carrying {lost:.0f} of {tot_n:.0f} counts ({lost / tot_n:.4%}); genes only in cellxgene {len(only_cxg)}; "
                    f"shared-gene totals npz {sh_n:.0f} / cellxgene {sh_c:.0f}; cellxgene total {tot_c:.0f}; names matched on `{cname}`")
                rows = [dict(gene=npz_g[i], side="npz_only", counts=float(N[:, i].sum())) for i in onl_idx]
                rows += [dict(gene=g, side="cellxgene_only", counts=float(C[:, j].sum())) for j, g in enumerate(cg) if g not in set(npz_g)]
                rows += [dict(gene=g, side="duplicated_name", counts=np.nan) for g in sorted(dup_c | dup_n)]
                pd.DataFrame(rows).sort_values("counts", ascending=False).to_csv(os.path.join(a.out, "p09_gene_diff.tsv"), sep="\t", index=False)
    RT = pd.DataFrame(R)
    RT.to_csv(os.path.join(a.out, "cellxgene_check.tsv"), sep="\t", index=False)
    verdict = "FAIL" if (RT["status"] == "FAIL").any() else "PASS"
    json.dump(dict(verdict=verdict, pucks=a.pucks.split(","), counts=RT["status"].value_counts().to_dict(),
                   created=time.strftime("%Y-%m-%dT%H:%M:%S")), open(os.path.join(a.out, "cellxgene_check.json"), "w"), indent=1)
    with pd.option_context("display.width", 300, "display.max_colwidth", 260):
        print(RT.to_string(index=False))
    print(f"cellxgene check {verdict} -> {a.out}")
    sys.exit(1 if verdict == "FAIL" else 0)


if __name__ == "__main__":
    main()
