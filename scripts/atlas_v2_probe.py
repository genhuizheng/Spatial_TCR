"""Read-only probe: all labels of the annotation columns per atlas group (atlas v2 design)."""
import pandas as pd
I = pd.read_parquet("outputs/atlas/20261208_161453_1204264/atlas_index.parquet")
cols = ["cell_type", "cell_type_fine", "author_structure", "author_ivy", "author_cell_type", "niche", "niche_name", "niche_group", "author_PCAcluster", "author_TLScluster"]
for g, D in I.groupby("atlas_group"):
    U = D.drop_duplicates("unit_key")
    for c in cols:
        if c in U and U[c].notna().any():
            if c == "niche":
                print(g, c, "|", "; ".join(f"{k}={v}" for k, v in U.groupby("niche")["niche_name"].first().items()))
                continue
            v = U[c].astype(str).value_counts()
            print(g, c, "|", "; ".join(f"{k}:{n}" for k, n in v.items()))
