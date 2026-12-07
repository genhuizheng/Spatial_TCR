#!/usr/bin/env python3
"""Convert the existing Xenium outputs to the minimal standard schema (METHODS.md section 2 (local, not in git)).

Nothing is recomputed: the converter only re-packages
  raw counts and centroids   data/raw/GSE300147/<prefix>_{cell_feature_matrix.h5, cells.parquet.gz}
  shared clusters + labels   xenium_cluster_all.py r<res>/clusters.tsv + hand labels
  TCR calls                  xenium_probe_validation.py --calls-out <dir>/<sample>/calls/
  shells                     xenium_shells.py <run>/<sample>/shells/shells_{physical,graph}.h5 + rows
into, per section, <out>/<sample>/:
  expression.h5ad            cells x features, X = raw counts (int32 CSR, Xenium's own assignment),
                             obs = ids, centroids (Xenium reports um), areas, counts, cluster, cell_type
  tcr_observations.parquet   one row per cell and TCR probe detected (own and other-patient probes),
                             with McCord-rule validity, strict tier, T-cluster status, clonotype id
  shells_physical.h5ad, shells_graph.h5ad   (focal cell x shell) x features, X = summed raw counts,
                             layers["lognorm"]; obs = the shell row table; var identical to expression
  manifest.json              sources (size, sha256 for small files), parameters, versions, git commit
and a TSV copy of tcr_observations for reading by eye. A TCR observation is one probe detected in one
cell; the TCR-bearing cell is the focal unit of the shells; the clonotype id here is chain-level
(dataset:patient:chain:CDR3aa) because Xenium probes measure one chain and no pairing is measured.
Run validate_standard.py afterwards: it compares every converted value with its source.
"""
import argparse
import hashlib
import json
import os
import subprocess
import sys
import time

import numpy as np
import pandas as pd
from scipy import sparse

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from xenium_shells import PROBE_RE, read_10x_h5, read_parquet  # noqa: E402

DATASET = "GSE300147"


def tsv(path):
    with open(path) as fh:
        lines = [l for l in fh if not l.startswith("#")]
    cols = lines[0].rstrip("\n").split("\t")
    return [dict(zip(cols, l.rstrip("\n").split("\t"))) for l in lines[1:] if l.strip()]


def file_info(path, sha_max=200 * 1024 ** 2):
    st = os.stat(path)
    info = dict(path=path, bytes=st.st_size)
    if st.st_size <= sha_max:
        h = hashlib.sha256()
        with open(path, "rb") as fh:
            for b in iter(lambda: fh.read(1 << 20), b""):
                h.update(b)
        info["sha256"] = h.hexdigest()
    return info


def read_csr(path, name):
    import h5py
    with h5py.File(path, "r") as h5:
        g = h5[name]
        return sparse.csr_matrix((g["data"][:], g["indices"][:], g["indptr"][:]), shape=tuple(g["shape"][:]))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sheet", required=True)
    ap.add_argument("--raw", default="data/raw")
    ap.add_argument("--clusters", required=True, help="r<res>/clusters.tsv of xenium_cluster_all.py")
    ap.add_argument("--labels", required=True)
    ap.add_argument("--calls", required=True, help="--calls-out folder of xenium_probe_validation.py")
    ap.add_argument("--shells", required=True, help="run folder of xenium_shells.slurm (<sample>/shells/)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--samples", default=None, help="comma list; default all in --sheet")
    args = ap.parse_args()
    import anndata as ad
    os.makedirs(args.out, exist_ok=True)
    try:
        commit = subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
    except Exception:
        commit = ""
    labels = {r["cluster"]: r["label"] for r in tsv(args.labels)}
    sheet = tsv(args.sheet)
    if args.samples:
        keep_s = set(args.samples.split(","))
        sheet = [r for r in sheet if r["sample"] in keep_s]
    clus = {}
    with open(args.clusters) as fh:
        fh.readline()
        for l in fh:
            s, c, k = l.rstrip("\n").split("\t")
            clus[(s, c)] = k
    sections = []
    for r in sheet:
        smp, pat = r["sample"], r["patient"]
        pre = os.path.join(args.raw, r["prefix"])
        d = os.path.join(args.out, smp)
        os.makedirs(d, exist_ok=True)
        t0 = time.time()
        # expression
        X, bc, feats = read_10x_h5(pre + "_cell_feature_matrix.h5")
        cells = read_parquet(pre + "_cells.parquet.gz").to_pandas().set_index("cell_id")
        idx = [i for i, b in enumerate(bc) if b in cells.index]
        X = X[idx].tocsr().astype(np.int32)
        bc = [bc[i] for i in idx]
        cfg = json.load(open(os.path.join(args.calls, smp, "calls", "calls_config.json")))
        own_group = cfg.get("probe_group")
        fcls, fgroup, fchain, fcdr3 = [], [], [], []
        for n, t in zip(feats["name"], feats["feature_type"]):
            m = PROBE_RE.match(n)
            if t != "Gene Expression":
                fcls.append("control"); fgroup.append(""); fchain.append(""); fcdr3.append("")
            elif m:
                fcls.append("tcr_probe"); fgroup.append(m.group(1)); fchain.append(m.group(3)); fcdr3.append(m.group(2))
            else:
                fcls.append("gene"); fgroup.append(""); fchain.append(""); fcdr3.append("")
        var = pd.DataFrame({"feature_id": feats["id"], "feature_name": feats["name"], "feature_type": feats["feature_type"],
                            "feature_class": fcls, "probe_group": fgroup, "probe_chain": fchain, "probe_cdr3_aa": fcdr3,
                            "probe_own_patient": [g == own_group and g != "" for g in fgroup]},
                           index=pd.Index(feats["name"], name="feature"))
        c = cells.loc[bc]
        gene_cols = np.where(np.array(fcls) == "gene")[0]
        clu = [clus.get((smp, b), "") for b in bc]
        obs = pd.DataFrame({
            "unit_id": bc, "dataset": DATASET, "patient": pat, "section": smp, "run": r["run"], "gsm": r["gsm"],
            "unit_type": "cell", "x_um": c["x_centroid"].to_numpy(float), "y_um": c["y_centroid"].to_numpy(float),
            "x_raw": c["x_centroid"].to_numpy(float), "y_raw": c["y_centroid"].to_numpy(float),
            "cell_area_um2": c["cell_area"].to_numpy(float) if "cell_area" in c else np.nan,
            "nucleus_area_um2": pd.to_numeric(c["nucleus_area"], errors="coerce").to_numpy(float) if "nucleus_area" in c else np.nan,
            "total_counts": np.asarray(X.sum(axis=1)).ravel(),
            "gene_counts": np.asarray(X[:, gene_cols].sum(axis=1)).ravel(),
            "n_genes": np.asarray((X[:, gene_cols] > 0).sum(axis=1)).ravel(),
            "cluster": clu, "cell_type": [labels.get(k, "") if k else "" for k in clu],
            "cell_type_source": "joint Leiden (xenium_cluster_all.py) + hand labels " + os.path.basename(args.labels),
        }, index=pd.Index([f"{DATASET}:{smp}:{b}" for b in bc], name="unit_key"))
        obs.loc[obs["cluster"] == "", "cell_type"] = "not clustered"
        A = ad.AnnData(X=X, obs=obs, var=var)
        A.uns["coordinates"] = json.dumps(dict(unit="um", source="Xenium cells.parquet x_centroid/y_centroid (reported in um)",
                                               scale_to_um=1.0, image_pixel_um=0.2125))
        A.uns["provenance"] = json.dumps(dict(dataset=DATASET, section=smp, patient=pat, converter="xenium_to_standard.py",
                                              git_commit=commit, clusters=args.clusters, labels=args.labels))
        A.write_h5ad(os.path.join(d, "expression.h5ad"), compression="gzip")

        # TCR observations: every probe detection, own and other-patient
        pc = {p["probe"]: p for p in tsv(os.path.join(args.calls, smp, "calls", "probe_calls.tsv"))}
        isT = obs["cell_type"].to_numpy() == "T"
        Xc = X.tocsc()
        rows = []
        for k in np.where(np.array(fcls) == "tcr_probe")[0]:
            name = feats["name"][k]
            p = pc.get(name, {})
            col = Xc[:, k]
            for ci, v in zip(col.indices, col.data):
                own = fgroup[k] == own_group
                valid = own and p.get("mccord_pass") == "yes"
                strict = own and p.get("strict_pass") == "yes"
                rows.append(dict(
                    dataset=DATASET, patient=pat, section=smp, unit_id=bc[ci], unit_key=obs.index[ci], unit_type="cell",
                    x_um=obs["x_um"].iat[ci], y_um=obs["y_um"].iat[ci], assay="xenium_cdr3_probe", probe=name,
                    probe_group=fgroup[k], probe_owner="own_patient" if own else "other_patient", chain=fchain[k],
                    cdr3_aa=fcdr3[k], cdr3_nt="", v_gene="", j_gene="",
                    clonotype_id=f"{DATASET}:{pat}:{fchain[k]}:{fcdr3[k]}" if own else "",
                    count=int(v), cell_type=obs["cell_type"].iat[ci], in_t_cluster=bool(isT[ci]),
                    call_rule="mccord2026_ge5T_RE1_patient_pooled", probe_valid=valid, probe_strict=strict,
                    tcr_bearing_cell=bool(valid and isT[ci]), strict_cell=bool(strict and isT[ci]),
                    pairing_status="unpaired: probes measure one chain", paired_chain="", paired_cdr3_aa=""))
        T = pd.DataFrame(rows)
        T.to_parquet(os.path.join(d, "tcr_observations.parquet"), index=False)
        T.to_csv(os.path.join(d, "tcr_observations.tsv"), sep="\t", index=False)

        # shells: same var as expression, obs = shell row table
        sd = os.path.join(args.shells, smp, "shells")
        made = []
        for scheme in ("physical", "graph"):
            h5 = os.path.join(sd, f"shells_{scheme}.h5")
            if not os.path.exists(h5):
                continue
            raw = read_csr(h5, "raw").astype(np.int64)
            ln = read_csr(h5, "lognorm").astype(np.float32)
            so = pd.read_csv(os.path.join(sd, f"shells_{scheme}_rows.tsv"), sep="\t", dtype={"focal_cell_id": str})
            so.insert(1, "focal_key", [f"{DATASET}:{smp}:{b}" for b in so["focal_cell_id"]])
            so.index = pd.Index([f"{k}:{scheme}:{s_}" for k, s_ in zip(so["focal_key"], so["shell"])], name="shell_key")
            fs = pd.read_csv(os.path.join(sd, "features.tsv"), sep="\t")
            if list(fs["name"]) != list(var.index):
                sys.exit(f"{smp}: shell features differ from the expression features")
            S = ad.AnnData(X=raw, obs=so, var=var.copy())
            S.layers["lognorm"] = ln
            S.uns["shell_definition"] = json.dumps(json.load(open(os.path.join(sd, "config.json"))))
            S.write_h5ad(os.path.join(d, f"shells_{scheme}.h5ad"), compression="gzip")
            made.append(scheme)

        srcs = [file_info(pre + "_cell_feature_matrix.h5"), file_info(pre + "_cells.parquet.gz"),
                file_info(os.path.join(args.calls, smp, "calls", "probe_calls.tsv")),
                file_info(os.path.join(args.calls, smp, "calls", "cell_calls.tsv"))]
        srcs += [file_info(os.path.join(sd, f"shells_{s_}.h5"), sha_max=0) for s_ in made]
        man = dict(dataset=DATASET, section=smp, patient=pat, run=r["run"], gsm=r["gsm"], platform="10x Xenium",
                   unit_type="cell", n_units=int(A.n_obs), n_features=int(A.n_vars),
                   coordinates=dict(unit="um", note="Xenium centroids are reported in micrometres; x_raw = x_um"),
                   tcr=dict(own_probe_group=own_group, call_rule="McCord et al. 2026: >= 5 T-cluster cells and relative "
                            "enrichment 1 in the T cell cluster, patient sections pooled", valid_probes=cfg.get("valid_probes"),
                            strict_probes=cfg.get("strict_probes"), n_observations=int(len(T)),
                            n_tcr_bearing_cells=int(T.loc[T["tcr_bearing_cell"], "unit_id"].nunique()) if len(T) else 0),
                   shells=made, sources=srcs, labels=args.labels, clusters=args.clusters,
                   converter="scripts/xenium_to_standard.py", git_commit=commit,
                   created=time.strftime("%Y-%m-%dT%H:%M:%S"),
                   versions=dict(anndata=ad.__version__, pandas=pd.__version__, numpy=np.__version__))
        json.dump(man, open(os.path.join(d, "manifest.json"), "w"), indent=1)
        sections.append(dict(dataset=DATASET, section=smp, patient=pat, run=r["run"], n_cells=A.n_obs,
                             n_tcr_observations=len(T), n_tcr_bearing_cells=man["tcr"]["n_tcr_bearing_cells"],
                             shells=",".join(made)))
        print(f"{smp}: {A.n_obs} cells, {len(T)} TCR observations, {man['tcr']['n_tcr_bearing_cells']} TCR-bearing cells, "
              f"shells {made} ({time.time() - t0:.0f} s)")
    pd.DataFrame(sections).to_csv(os.path.join(args.out, "sections.tsv"), sep="\t", index=False)
    print(f"done -> {args.out}")


if __name__ == "__main__":
    main()
