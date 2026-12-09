"""Read-only probe of the Xenium v1 env chain inputs (atlas v2 design)."""
import glob, json, os
import pandas as pd, h5py
STD = "outputs/standard/GSE300147/20261206_202240_1198733"
B2 = "outputs/xenium_b2/20261206_204839_1198769"
E2 = "outputs/e2_tcr/20261206_213638_1198908"
print(json.load(open(f"{E2}/config.json")))
print(sorted(os.listdir(B2)), sorted(os.listdir(f"{B2}/b2"))[:30])
secs = sorted(d for d in os.listdir(STD) if os.path.isdir(f"{STD}/{d}"))
print(len(secs), secs[:3])
tot = 0
for s in secs:
    T = pd.read_parquet(f"{STD}/{s}/tcr_observations.parquet")
    own = T.probe_owner == "own_patient"
    new = own & T.probe_valid & ~T.tcr_bearing_cell
    bp = f"{B2}/boundaries/{s}/boundaries.parquet"
    nb = None
    if os.path.exists(bp):
        B = pd.read_parquet(bp)
        nb = (len(B), int(T.loc[new, "unit_key"].isin(B.unit_key).sum()))
    with h5py.File(f"{STD}/{s}/expression.h5ad") as h:
        n = h["obs"]["unit_id"].shape[0] if "unit_id" in h["obs"] else None
    tot += int(new.sum())
    print(s, "obs", len(T), "own", int(own.sum()), "valid", int((own & T.probe_valid).sum()), "tcrbear", int(T.tcr_bearing_cell.sum()),
          "new", int(new.sum()), "new_units", T.loc[new, "unit_key"].nunique(), "cells", n, "bound(n, new_in)", nb,
          "new_celltypes", T.loc[new, "cell_type"].value_counts().head(4).to_dict())
print("TOTAL new", tot)
B = pd.read_parquet(glob.glob(f"{B2}/boundaries/*/boundaries.parquet")[0])
print(B.columns.tolist())
cc = pd.read_parquet(f"{E2}/cell_covariates.parquet")
print(cc.shape, cc.columns.tolist())
an = pd.read_parquet("outputs/audit/20261206_212722_1198852_e2_annot/cell_annotation_confidence.parquet")
print(an.shape, an.columns.tolist())
E = pd.read_parquet(f"{E2}/tcr_environment.parquet")
print(E.shape); print(E.dtypes.to_string())
print(os.listdir("outputs/xenium_niches/20261206_204507_1198766") if os.path.exists("outputs/xenium_niches/20261206_204507_1198766") else glob.glob("outputs/*/*1198766*"))
print(glob.glob("outputs/*/*1198804*"), glob.glob("outputs/*/*1198545*"))
print(json.load(open(f"{B2}/provenance.json")) if os.path.exists(f"{B2}/provenance.json") else os.listdir(B2))
