# Standard data format for the spatial TCR atlas (minimal schema, 2026-12-03)

One layout for every dataset, whatever the platform, so that shells (branch A), the niche atlas
(B1) and TCR–niche relations (B2) read the same files. Raw data stay untouched in `data/raw`;
standardized data are written to `outputs/standard/<dataset>/<section>/` by one converter per
platform. Every converter records provenance and is checked by one validator.

## 1. Units and identifiers

- A **unit** is the smallest spatial measurement: `cell` (Xenium), `spot` (Visium, SPTCR-seq),
  `bead` (Slide-TCR-seq), `bin` (Stereo-seq cell bin). The type is stored, never assumed.
- Ids are strings: `dataset` (accession, e.g. `GSE300147`), `patient` (as in the source paper),
  `section` (one tissue section / run, e.g. `p19_run2`), `unit_id` (the original barcode or cell
  id, unchanged). The global key is `dataset:section:unit_id`.
- Source coordinates are always kept (`x_raw`, `y_raw`, with their native unit in
  `uns["coordinates"]`). `x_um`, `y_um` are filled only where the calibration is verified (Xenium
  centroids are reported in µm, so `x_um = x_raw`); otherwise they are NaN and the native unit is
  used. A section never mixes with another section.
- Three different things are kept apart: a **TCR observation** (one TCR chain/probe detected in one
  unit, one row of `tcr_observations.parquet`), a **TCR-bearing unit** (a unit with at least one
  valid observation; the focal unit of the shells) and a **clonotype** (all observations of the same
  receptor in one patient). One unit can carry several observations and one clonotype many units.

## 2. Files per section

| file | content |
|---|---|
| `expression.h5ad` | AnnData, units × features. `X` = raw counts (integer, CSR). `obs`: unit_id, dataset, patient, section, run, unit_type, x_um, y_um, x_raw, y_raw, total_counts, n_features, in_tissue, cell_type, cell_type_source, cluster. `var`: feature_id, feature_name, feature_class (`gene`, `tcr_probe`, `control`, `other`). `uns`: provenance, coordinates, panel. |
| `tcr_observations.parquet` | One row per unit and TCR observation (long format, many-to-many kept); a `.tsv` copy is written for reading by eye. Columns below. |
| `shells_physical.h5ad`, `shells_graph.h5ad` | AnnData, (focal unit × shell) × features, same `var` as `expression.h5ad`. `X` = summed raw counts, `layers["lognorm"]` = log1p(counts / gene total × 1e4). `obs`: focal_key, focal_unit_id, shell (0 = focal unit), scheme, r_inner_um, r_outer_um (physical) or hop (graph), n_units, n_units_with_counts, gene_counts, dist_median_um, dist_max_um, coverage, n_tcr_units, n_same_clone_units, tier flags. The three shell-0 views are `obs` filters (`shell == 0`, `shell > 0`, all). |
| `manifest.json` | dataset, section, patient, platform, unit_type, n_units, coordinate unit and scale, source files with size and sha256, converter script and git commit, date, parameters (ring width, max radius, hops, TCR rule). |

Dataset level: `outputs/standard/<dataset>/sections.tsv` (one row per section) and
`clonotypes.tsv` (one row per clonotype: clonotype_id, patient, chain(s), cdr3_aa, cdr3_nt,
v_gene, j_gene, n_units, n_sections, sources).

## 3. `tcr_observations.parquet` columns

| column | meaning |
|---|---|
| dataset, patient, section, unit_id, x_um, y_um | where |
| unit_type | cell, spot, bead, bin |
| assay | `xenium_cdr3_probe`, `visium_tcr_seq`, `stereo_xcr`, `slide_tcr_seq`, `sptcr_seq` |
| chain | TRA, TRB (TRG, TRD if present) |
| cdr3_aa, cdr3_nt | CDR3 sequence; nt empty when the assay has only amino acids (probes, Stereo-XCR) |
| v_gene, j_gene | when measured, else empty |
| clonotype_id | `dataset:patient:chain:cdr3` for single chains; paired ids only from a measured pairing |
| count | probe counts / UMIs of this chain in this unit |
| call_rule | the published rule used (e.g. `mccord2026_ge5T_RE1`, `hudson2022_mixcr3`) |
| tier | `valid`, `strict` or empty; never a new threshold without a note |
| in_t_cluster | yes / no / NA (single-cell platforms) |
| pairing_status, paired_chain, paired_cdr3_aa | `unpaired: ...` unless a pairing is measured (e.g. a matched scTCR link); a pairing is never inferred |
| probe_owner (Xenium) | `own_patient` or `other_patient` (mismatched-probe detections are kept, flagged, never counted as valid) |
| probe_valid, probe_strict, tcr_bearing_cell, strict_cell | the published rule's result and the stricter tier, per observation |

## 4. Rules

1. Raw counts are always kept; normalized values are extra layers.
2. Feature names are the original ones; TCR probes keep their names (`<group>_<CDR3>_<chain>`).
3. One table per concept: no wide spot × clone matrices; long format only.
4. Missing is empty (TSV) or NaN (h5ad), never 0.
5. Every file is rewritten only by its converter; outputs go to a new run folder, never overwrite.
6. `scripts/validate_standard.py` checks every section: required files and columns, unit keys
   unique, coordinates finite, raw counts integer, TCR observations point at existing units and
   their counts equal the expression matrix, every probe detection is listed, shells `var` equal
   to expression `var`, one shell-0 row per focal unit, shell-0 counts equal the focal unit's own
   counts, focal units = TCR-bearing units. For Xenium it also compares with the sources (raw
   counts, centroids, the TCR calls, the shell matrices), so conversion is shown not to change
   expression, shells or TCR assignments.
7. Only the infrastructure that B1/B2 need is built; other platforms get a converter when they
   are processed.

## 5. First datasets

| dataset | platform | unit | source of the current outputs |
|---|---|---|---|
| GSE300147 | Xenium + CDR3 probes | cell | `outputs/xenium_validation/20261203_121610_login_calls`, `outputs/xenium_shells/20261203_121712_1191358` |
| GSE179572 + PRJNA742564 (+ PRJNA743437) | Visium + TCR-seq (+ scTCR pairing) | spot | `outputs/visium_tcr`, `outputs/sctcr_link` |
| GSE328481 | Stereo-XCR-seq | bin | not processed yet |
| GSE238071 + Dryad | SPTCR-seq + Visium | spot | not processed yet (section join to verify) |
| SCP1348 | Slide-TCR-seq | bead | not processed yet |
