# New spatial TCR dataset discovery (2026-11-02)

Scope: findings that are new since `metadata/RAW_DATA_FORMATS.md`. The full table is
`metadata/SPATIAL_TCR_NEW_DATASET_CANDIDATES.tsv`. Existing downloads (GSE300147, GSE287301,
GSE285951, GSE238071, Dryad h70rxwdmj, OSF 8qbdz/65y3t, SCP1348, GSE179572 expression) are not
repeated here.

Constraint: NCBI GEO and PMC return 403 or a browser check to this workstation, so GEO file lists
for new series are not verified yet. They are listed with the TACC dry-run command below, which
downloads nothing.

## Ranked short list

1. **GSE179572 + PRJNA742564 (brain metastases, Visium TCRβ). Tier A, downloaded 2026-11-03 (12/12 FASTQ MD5 OK).**
   This changes an earlier assessment: GSE179572 was treated as expression-only, but its spatial
   TCR reads are deposited separately as BioProject PRJNA742564.
   - The 6 ENA runs (SRR15052437–42) carry sample titles Patient 15, 16, 19, 24, 26, 27, matching
     the 6 Visium samples pt15–pt27 one to one (ENA filereport, checked 2026-11-02).
   - Read structure checked on the local copy: read 1 = 16 nt Visium barcode + 12 nt UMI + poly-T;
     read 2 begins in TRBV framework 3, consistent with the published V-primer enrichment.
   - Join: the TCR library is amplified from the same spatially barcoded cDNA, so the spot barcode
     links TCR, expression and coordinates within the same section by construction.
   - Limits: TRB only; no processed per-spot TCR table is deposited, so CDR3 calls must be
     reproduced with the authors' pipeline (github.com/whhudson/spatialTCR, MiXCR 3.0.13); per-sample
     TCR UMIs ranged 1–1,973 in the preprint, so some samples will be sparse.
   - The F: drive copies are interleaved SRA dumps whose MD5 does not match ENA; use ENA.
   - Matched scRNA/scTCR for the same patients: GSE179373 (Tier C, supports paired-chain lookup).
2. **GSE328481 (lung adenocarcinoma, Stereo-XCR-seq). Tier B, verify file list.**
   Subcellular-capture spatial transcriptome with TCR/BCR enrichment from the same chip; 11 samples.
   The method preprint claims paired chains at single-cell resolution. Promote to Tier A only after
   the GEO file list shows TCR tables with spatial coordinates.
3. **Zenodo 7961605 (Spatial VDJ, tonsil and HER2+ breast cancer). Tier B.**
   One 25.6 GB zip (CC BY 4.0, MD5 published); raw reads are controlled at EGA (EGAS00001007337).
   Same-section by construction, but zip contents are not yet confirmed to include per-spot TCR calls.
4. **GSE296577 (recurrent glioblastoma after oncolytic HSV, Xenium + TCR probes). Tier B.**
   A conference abstract reports Xenium with custom TCR probes; whether the Xenium outputs are in
   GEO is unverified.
5. **GSE280314 / GSE280318 (10x colorectal cancer, Xenium). Tier B, low priority.**
   Public 10x data; TCR detection by Xenium may cover very few clones. Check the Xenium feature list
   for CDR3-like probe names before any large download.

Not promoted: CNGB STT0000123 (access and file types unstated), neuroblastoma COG and pancreatic
CDR3-probe preprints (no accession), FR3AK-seq (abstract only).

## Other facts verified in this pass

- **Slide-TCR-seq unit conversion (SCP1348):** the original paper states "50 pixels (i.e., 32.5 µm)"
  and adjacent beads "within 20 pixels (i.e., 13 µm)", so 0.65 µm per pixel (paper text on F:,
  where the PDF extraction renders µm as "mm").
- **McCord et al. (GSE300147) methods:** no per-cell TCR probe threshold is published; probes were
  accepted if "detected in at least five T cells" and enriched in the T-cell cluster; mismatched
  patients' probes served as negative controls. No author cell annotations or code were released.
  Published spatial parameters: DBSCAN on CD45+ cells, at least 35 cells within 80 µm; neighborhood
  analyses at 15 µm and "five nearest cells within a 15 µm radius".

## TACC dry-run results (2026-11-02, file lists only, nothing downloaded)

| Series | Files | Size | Consequence |
|---|---|---|---|
| GSE328481 | 11 per-chip `.h5ad` | 6.6 GB | small enough to download and inspect for TCR fields |
| GSE296577 | 20 per-sample tar.gz, Seurat RDS, custom panel, README | 402 GB | read panel + README first |
| GSE179373 | expression MTX only on GEO; VDJ FASTQs are in ENA PRJNA743437 (see below) | 0.2 GB | VDJ for pt15, pt16 and two pools (16/26/27): 8 runs, 9.9 GB |
| GSE280314 | 3 Xenium outs zips, gene panel, H&E with alignment CSV | 68 GB | check panel for CDR3 targets first |
| PRJNA742564 | 12 FASTQ (ENA, MD5) | 3.2 GB | downloaded 2026-11-03, all MD5 OK |
| Zenodo 7961605 | 1 zip (MD5) | 25.6 GB | ready when wanted |

Every GEO series again ships a `*_RAW.tar` that repeats the per-sample files; always exclude it.

## Commands (user runs on TACC; nothing here has been run)

List files and sizes only:

```bash
cd /scratch/10119/ghzheng/spatial_TCR && git pull && python3 scripts/geo_download.py --out data/raw --cache data/raw/geo_meta --dry-run GSE328481 GSE296577 GSE179373 GSE280314 2>&1 | tee logs/geo_dryrun_newcandidates_$(date +%Y%m%d).log
```

```bash
cd /scratch/10119/ghzheng/spatial_TCR && python3 scripts/ena_download.py --out data/raw/PRJNA742564 --dry-run PRJNA742564 && python3 scripts/zenodo_download.py 7961605 --out data/raw/zenodo_7961605 --dry-run
```

Download the Tier A reads (3.2 GB, MD5-verified, resumable):

```bash
cd /scratch/10119/ghzheng/spatial_TCR && nohup python3 scripts/ena_download.py --out data/raw/PRJNA742564 PRJNA742564 > logs/ena_PRJNA742564_$(date +%Y%m%d).log 2>&1 &
```

Sources: [STAR Protocols PMC9189629](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC9189629/),
[whhudson/spatialTCR](https://github.com/whhudson/spatialTCR),
[OmicsDI GSE328481](https://www.omicsdi.org/dataset/geo/GSE328481),
[OmicsDI GSE296577](https://www.omicsdi.org/dataset/geo/GSE296577),
[Zenodo 7961605](https://zenodo.org/records/7961605),
[Oliveira 2025 PubMed](https://pubmed.ncbi.nlm.nih.gov/40473992/),
[CNGB STT0000123](https://db.cngb.org/stomics/project/STT0000123),
[Stereo-XCR-seq preprint](https://www.biorxiv.org/content/10.1101/2025.01.16.630222.full.pdf).

## Integrity repair (2026-11-02)

Integrity job 1117137 (gzip -t on every file) found 13 files of the correct size whose first
bytes were an NCBI XML error page: 3 in GSE179572, 6 in GSE238071, the GSE287301 cloupe and 4
Xenium files of GSM9054487/88 in GSE300147. `scripts/repair_bad.sh` re-downloaded them with
`--verify-gzip`; all 13 are FIXED. The archives for GSE179572, GSE238071, GSE287301, GSE300147
and geo_meta were rebuilt (job 1117711, all OK).

## Tier A processing: Visium TCR spot calls (2026-11-03)

Published method, reproduced as written (github.com/whhudson/spatialTCR, commit 6347f12):
MiXCR 3.0.13 `analyze shotgun -s hsa --starting-material rna --align "-OsaveOriginalReads=true"
--assemble "--write-alignments"` on read 2, `exportReadsForClones -s`, then spot barcode
(read 1 bases 1-16) and UMI (17-28) joined to each clone read, first read per barcode+UMI counted.

- `scripts/visium_tcr_counts.py` is a Python 3 port of the authors' `combine_counts.py`. Checked
  locally on the authors' own test set (patient 16, 100k reads): identical to their published
  `output_counts.txt` (357 clones, 2,822 UMIs, 0 differing spot-clone cells), also after renaming
  the reads to the ENA naming scheme.
- Why a port: ENA names mates `SRR15052440.1 1/1` and `.1 1/2`; the original pairs mates by
  replacing `1:N:0` with `2:N:0` and would count nothing on the public FASTQs.
- MiXCR `shotgun` calls all chains; in the test set only 197 of 2,822 UMIs are TRB (most are
  IGK), so downstream work filters `chain == TRB`.
- MiXCR 3.0.13 as distributed now (jar rebuilt 2022-07) needs a free academic license key
  (licensing.milaboratories.com), read from `$HOME/mi.license`. Job 1119390 failed for that reason.
- Run order on TACC: `bash scripts/setup_mixcr.sh` (login node), then `sbatch
  scripts/visium_tcr.slurm`; the job runs the authors' test set first and stops unless it
  matches their counts.
- Sample sheet: `metadata/visium_tcr_samples.tsv` (SRR15052437-42 = patients 27, 26, 24, 19, 16,
  15 per ENA sample titles; GSM5420749-54 = pt15, 16, 19, 24, 26, 27).

### Result: job 1119475 (2026-11-03, 3 min on one gg node)

The test sample run on TACC also matched the authors' published counts (357 clones, 2,822
UMIs, `MATCH`), so this installation and the port reproduce the published method. Outputs:
`outputs/visium_tcr/<sample>/spot_clone_{matrix,long}.tsv` and `outputs/visium_tcr/summary.tsv`.

| sample | R2 reads | aligned | clonotypes (TRB) | UMIs on spots | TRB UMIs in tissue | in-tissue spots with TRB / in-tissue spots |
|---|---|---|---|---|---|---|
| pt15 | 509,157 | 9.84% | 334 (57) | 7,383 | 590 | 415 / 2,112 |
| pt16 | 2,057,866 | 5.76% | 925 (248) | 36,376 | 1,982 | 928 / 1,716 |
| pt19 | 348,486 | 0.03% | 4 (2) | 5 | 1 | 1 / 946 |
| pt24 | 754,089 | 3.18% | 204 (87) | 9,392 | 136 | 92 / 1,298 |
| pt26 | 1,130,748 | 0.07% | 23 (14) | 74 | 21 | 19 / 4,342 |
| pt27 | 2,993,934 | 1.37% | 365 (194) | 1,713 | 415 | 275 / 2,152 |

- Usable TRB signal: pt16 > pt15 > pt27 > pt24. pt19 and pt26 have essentially no TCR reads
  (0.03% and 0.07% aligned), so they are not usable for spatial TCR analysis.
- Brain metastasis "pt19" here is unrelated to the McCord HNSCC pilot Patient 19
  (GSE300147, GSM9054481/82); the patient numbers come from different studies.
- Most UMIs are not TRB (e.g. pt16: 2,083 of 36,376), mainly immunoglobulin chains; downstream
  work uses `chain == TRB` only.

## Matched single-cell TCR for the brain metastasis cohort (2026-11-03)

Correction: GSE179373 has no VDJ files on GEO, but its raw reads in ENA (PRJNA743437, checked
with the ENA filereport) include 10x VDJ libraries; sample titles end in [GEX], [CITE] or [VDJ].
VDJ libraries that overlap the Visium patients (`metadata/bm_sctcr_samples.tsv`):

| sample | GSM | patients | cells sorted | runs | GB |
|---|---|---|---|---|---|
| sc_pt15 | GSM5416363 | 15 | PD-1+ CD8 | SRR15034101, SRR15034102 | 1.6 |
| sc_pt16 | GSM5416366 | 16 | PD-1+ CD8 | SRR15034107, SRR15034108 | 4.0 |
| sc_pool1 | GSM5416372 | 16, 26, 27 | all T cells | SRR15034119, SRR15034120 | 2.5 |
| sc_pool2 | GSM5416375 | 16, 26, 27 | all T cells | SRR15034125, SRR15034126 | 1.7 |

Patients 5, 14 and 17 also have VDJ but no Visium. Pooled captures were hashtag-multiplexed
([CITE] libraries, 5.2 GB for the two pools, not downloaded); no hashtag-to-patient table was
found, so pooled clonotypes are attributed to a patient only when their TRB nt CDR3 occurs in
exactly one of the pool's patients' Visium data.

- Assembly: MiXCR 4.7.0 preset `10x-sc-xcr-vdj` (`scripts/sctcr_mixcr.slurm`). Cell Ranger, the
  10x standard and probably the authors' tool (not checked), has no ARM build, and Vista is ARM.
- Linking: `scripts/link_spot_sctcr.py`, exact TRB CDR3 nucleotide identity; amino-acid-only
  matches reported but not used; patient-mismatched pairs are the negative control.

### Result: MiXCR job 1120239 + `link_bm_sctcr.sh` (2026-11-04)

Single-cell assembly (MiXCR 4.7.0, JDK 17): sc_pt15 3,172 cells / 813 cell groups (499 with
TRA+TRB); sc_pt16 8,715 / 3,133 (2,142); sc_pool1 7,135 / 4,793 (3,441); sc_pool2 6,803 / 4,711
(3,422). Adapter cell counts agree with MiXCR's group table for every group.

Links (exact TRB CDR3 nt, in-tissue spots); `outputs/sctcr_link/` on TACC:

| Visium patient | sc sample | Visium TRB clones linked | TRB UMIs linked |
|---|---|---|---|
| pt15 | sc_pt15 | 10 / 22 | 79% |
| pt16 | sc_pt16 | 66 / 116 | 87% |
| pt16 | sc_pool1, sc_pool2 | 53, 51 / 116 | 84%, 84% |
| pt26 | sc_pool1, sc_pool2 | 4, 6 / 7 | 86%, 95% |
| pt27 | sc_pool1, sc_pool2 | 30, 28 / 85 | 39%, 32% |

- Negative control: all 18 patient-mismatched pairs have 0 nucleotide matches (a few amino-acid-only
  matches, which are not used), so the links are not chance or public CDR3 sharing.
- No pooled CDR3 occurs in more than one of patients 16, 26 and 27, so every pooled link is attributed.
- 1,137 in-tissue spots now carry a paired TRA. V genes agree for 85-94% of links (Visium read 2
  starts in TRBV framework 3, so its V calls are less certain).
- pt19 and pt24 have no single-cell data; pt26 links are few because its Visium TRB signal is tiny.

## Panel and hashtag checks (`scripts/data_checks.sh`, 2026-11-04)

- **GSE296577 (GBM Xenium): promoted to Tier A.** The custom 100-gene panel contains per-patient
  TCR probes named `TCR_P28_<n>` and `TCR_P34_<n>` (only the first 60 matching strings were
  listed, so other patients may also have probes). TCR probes are features of the same Xenium run
  as the genes, and the sample tar holds full Xenium outputs (cells, transcripts, boundaries,
  cell_feature_matrix). The README says the Seurat object carries Tier1/Tier2/Tier1_T
  annotations, coordinates and "TCR clonotype mapping for expanded T cell clones". Open: the
  probe-to-CDR3 table is not in the panel files (custom_sequences.csv holds probe sequences only).
- **GSE280314 (CRC Xenium): Tier C.** The colon add-on panel targets a single clonotype
  (`Clonotype1_TRB`, `Clonotype1_TRA1`, `Clonotype1_TRA2`), so it cannot support TCR-centred
  comparisons.
- **GSE287301 hashtags: present.** The aggregated matrix has 38,606 Gene Expression features and
  4 Antibody Capture features named `1`-`4` (the four hashtags), over 366,632 barcodes whose
  suffixes 1-16 follow aggregation.csv (e.g. 9 = chip1pool6, 13 = chip2pool6, 8 = chip2pool16).
  Per-cell hashtag demultiplexing, then patient_matrix, can therefore assign patients. Patient 19
  (the Xenium pilot) is hash3 in pool6 and pool16. Demultiplexing itself is not done yet.
- GSE328481 h5ad inspection: job 1122562 submitted 2026-11-04.

## Xenium pilot shells, branch A (`scripts/xenium_shells.py`, 2026-11-04)

McCord Patient 19 runs 1 and 2 (`metadata/xenium_pilot_samples.tsv`, probe group 240103).
- Expression: Xenium's own cell assignment (`cell_feature_matrix.h5`), unchanged.
- TCR calls: a probe passes if detected in >= 5 cells (the detection half of McCord's rule;
  the T-cell-cluster enrichment half needs annotations and is only reported); a focal cell has
  >= 1 count of a passing own-patient probe. Other patients' probes are the negative control.
  Chains are not paired.
- Shell 0 = the focal cell, always its own row. Physical shells are rings one cell layer wide
  (default width = median Delaunay edge length) out to 250 um; graph shells are Delaunay hops up
  to 25. Raw counts are summed per shell, so coarser radius sets (e.g. 25/75/150 um) are sums of
  rings (`xenium_shell_views.py --merge`). Views `shell0_only`, `outer_only` and
  `shell0_plus_outer` are row selections of the same files.
- Tested locally on a synthetic section: every row matched a brute-force recomputation, graph
  hops matched SciPy shortest paths, and the three views add up. Not yet run on TACC.

## GSE328481 inspection (job 1122562): promoted to Tier A

Each of the 11 per-chip h5ad holds Stereo-seq cell bins with raw counts over 33,021 genes,
x/y (DNB units) and cell-border polygons, author annotations (`anno` 11 types, `anno2` 41
subtypes, a bin50 structural annotation incl. Tumor, TLS and PCA clusters) and per-cell
`TRAcdr3aa` / `TRBcdr3aa` (plus IGH, IGK/L) in obs. TCR, expression and coordinates therefore
share the cell bin by construction. Open: TCR-positive cells per chip (the smallest chip has only
a handful of distinct CDR3s), amino-acid CDR3 only, and the DNB-to-um scale (0.5 um assumed).

## First Xenium shell run (job 1130524, 2026-11-08): TCR calls not yet specific

Shells ran for both Patient 19 runs (run1 23,496 cells, run2 59,995) and all view checks passed.
The probe table shows that "detected in >= 5 cells" does not separate own from other-patient
probes in this section:
- Two TRA probes look nonspecific: own `CAINNARLMF_TRA` (842 / 3,441 cells, T-marker fraction
  0.35 / 0.28) and other-patient `240322_CAAPRGGYSTLTF_TRA` (893 / 1,444 cells, 0.39 / 0.27),
  both near the background T-marker fraction (0.33 / 0.25).
- Several other-patient TRA probes are detected in many T-marker-positive cells (e.g.
  `240322_CAVASGGSYIPTF_TRA` 485 / 1,305 cells, 0.79 / 0.59), as many as the best own TRA probes.
  Shared J-region sequence (e.g. own `CATEASGGSYIPTF` vs other `CAVASGGSYIPTF`) may explain this
  cross-detection; not verified.
- TRB separates better: the top own TRB probes (`CASSLRESSYEQYF` 134 / 354 cells,
  `CASSGISSNEQFF` 97 / 110) exceed every T-enriched other-patient TRB probe (at most 20 / 62).
- Delaunay graph shells beyond about 12 hops jump to >1 mm because of long edges across gaps.
The shell machinery stands; the focal-cell definition must be revisited against McCord's full
method (their T-cell-cluster enrichment and mismatched-probe controls) before interpretation.

### TCR calls redone after McCord's full rule (`scripts/xenium_tcr_calls.py`, 2026-11-08)

- T label: gene-only clustering (TCR probes and controls excluded), normalize 1e4 + log1p + scale,
  PCA 30, kNN k = 20, Leiden resolution 0.8 (scanpy; McCord used Seurat, whose default is
  Louvain). Clusters are labelled by the highest mean z-scored lineage-marker score, printed for
  checking, and can be overridden with a hand-checked table.
- McCord rule: >= 5 detecting T-cluster cells and T-cluster enrichment (one-sided Fisher exact,
  BH FDR < 0.05, own and control probes corrected separately). The same rule on other-patient
  probes gives the false-pass count.
- Strict tier (sensitivity): an own probe's T-cell excess (T-cluster detection rate minus non-T
  rate) must exceed every same-chain other-patient probe on the slide. A plain empirical p cannot
  work here: with 18 TRB controls its minimum is 1/19 > 0.05.
- Focal cells are T-cluster cells with a passing own probe; shells carry `focal_strict`, and
  `xenium_shell_views.py --strict` keeps the strict tier only. Tested on a synthetic section with
  a real clone, a sticky probe and a cross-detecting control; not yet run on TACC.

### Reproducing McCord et al.'s probe validation on all 18 sections (2026-11-08)

Published targets (main text): "70 TCR-targeting probes", "61 validated probes present in over
2,000 T cells in eight patients", "Six of seven samples yielded successful TCR probes in both
runs", ten unsupervised clusters over all sections, and mismatched sample-probe combinations as
negative controls ("specifically detected in T cells from the corresponding patient tissue but not
in mismatched samples"). Per-patient numbers are only in the supplement (Supplementary Table 3,
Supplementary Figures), which PMC serves behind a bot check and Europe PMC does not release (not
open access); the user can download it in a browser.
For scale: the first Patient 19 run already had 425 + 581 T-cluster cells under the McCord rule,
so the counts are not low against the paper's >2,000 over eight patients.
Pipeline: `xenium_cluster_all.py` (joint Leiden over all sections, resolution chosen to give ~10
clusters, hand labels), `xenium_tcr_calls.py --clusters --labels --probe-group auto`, and
`xenium_probe_validation.py` (headline numbers plus each probe's detection in mismatched tissue),
run by `scripts/xenium_validation.slurm` in two stages. Tested on synthetic sections.

### Result: McCord Fig. S10 probe validation reproduced (2026-12-03)

Joint Leiden clustering of all 18 sections (job 1187208, 1.18 M cells, 399 shared genes) separates
the lineages at resolution 0.5 (34 clusters, a clean T cell cluster of 56,317 cells: CD2, TRBC1,
CD3D, CD3E, CD247, TRAC); hand labels in `metadata/xenium_joint_labels_r0.5.tsv`. Run on the
login node (`xenium_probe_validation.py`, 12 s; output
`outputs/xenium_validation/20261203_114510_login_main/validation`), over the nine Fig. S10E patients:

| | here | paper |
|---|---|---|
| matched probes detected | 180 | 173 plotted |
| matched probes with relative enrichment 1 | 85 | 88 |
| selected, >= 5 T cells and RE = 1 (main text rule) | **62** | **61** |
| selected, count > 5 and RE = 1 (legend wording) | 83 | 61 |
| duplicate patients with a selected probe in both runs | **6 of 7** (patient 20 fails run 1) | **6 of 7** |
| patients with a selected probe | 9 | 8 |
| T cells with a selected probe, summed over sections | 4,638 | > 2,000 |

- The main-text rule ("detected in at least five T cells") reproduces the published count; the
  legend's "count > 5" does not, so >= 5 T cells is the rule to use.
- Per patient, matched probe counts equal the paper for patients 9, 12, 17, 19 and 28 and are within
  1-3 elsewhere; RE = 1 counts are within 4 except patient 12 (6 vs 12), whose T cluster is small
  here (257 and 471 cells). Patient 19: 23 matched (23), RE = 1 13 (15), 11 selected.
- Panel M is reproduced only roughly (patient 19: 38.5 / 15.4 / 46.2 vs a published row
  35.7 / 21.4 / 42.9; several other patients have fewer probes passing in both runs).
- Excluding or keeping the low-count cluster changes little (65 vs 63 selected with the legend
  rule); patient 10 (ameloblastoma) and patient 15 (no own probes on its panel) are not in Fig. S10E.
