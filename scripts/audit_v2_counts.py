"""Read-only: patient / section / specimen counts per atlas group from the atlas v1 index (audit v2)."""
import glob, os, sys
import pandas as pd
A = sys.argv[1] if len(sys.argv) > 1 else "outputs/atlas/20261208_161453_1204264"
f = [p for p in glob.glob(os.path.join(A, "*index*.parquet"))]
print(f)
I = pd.read_parquet(f[0])
print(list(I.columns))
g = "atlas_group" if "atlas_group" in I.columns else "dataset"
cols = [c for c in ["patient", "section", "specimen", "specimen_id", "sample"] if c in I.columns]
out = I.groupby(g).agg(**{f"n_{c}": (c, "nunique") for c in cols}, rows=(cols[0], "size"))
print(out.to_string())
for c in ["patient"]:
    if c in I.columns:
        print(I.groupby(g)[c].unique().to_string())
if "tier_primary" in I.columns:
    t = I[I["tier_primary"].astype(bool)]
    print("tier_primary patients", t.groupby(g)["patient"].nunique().to_string())
