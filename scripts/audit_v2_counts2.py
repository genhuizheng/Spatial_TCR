"""Read-only: non-null share of shell-summary columns per atlas group (audit v2)."""
import pandas as pd
I = pd.read_parquet("outputs/atlas/20261208_161453_1204264/atlas_index.parquet",
                    columns=["atlas_group", "phys_shell1_cells", "phys_shell1_coverage", "graph_hop1_cells", "ring_width_um", "n_obs_in_unit", "unit_total_counts"])
print(I.groupby("atlas_group").agg(lambda s: round(s.notna().mean(), 3)).to_string())
