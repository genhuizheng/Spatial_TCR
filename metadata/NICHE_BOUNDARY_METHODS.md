# Niche (B1) and boundary methods: sources and choices (2026-12-03)

Every choice below is taken from a published method or a maintained package and checked against the
primary source (Methods text or source code) on 2026-12-03. Nothing here is a new algorithm. Where
we had to adapt (units, platform, software availability) it is stated.

## 1. Sources read

| source | what it defines | how verified |
|---|---|---|
| **Dai Y, …, Wang L et al. 2025, Nat Genet**, "Multi-modal spatial characterization of tumor immune microenvironments identifies targetable inflammatory niches in diffuse large B-cell lymphoma" (PMC12597830, doi 10.1038/s41588-025-02353-5; code Zenodo 10.5281/zenodo.15675991). Linghua Wang is an author (MD Anderson). | Cellular neighbourhoods and spatial niches on CosMx: "We defined a cellular neighborhood as the collection of cells whose centroid lies within 200 pixels (24 µm) of the centroid of the center cell ... most cellular neighborhoods contain ~10–20 cells. A cell-by-cell state composition matrix was then calculated ... the count of a cell state within that center cell's neighborhood. We tested multiple neighborhood radii (from 100 pixels to 2,000 pixels) ... pairwise Spearman correlation analysis was performed to assess the similarity of the neighborhood structures ... k-means clustering was performed based on the cell-by-cell state composition matrix ... Multiple resolutions were tested to optimize the clustering results. Then, clusters with similar structures were combined to reduce redundancy." Niches were then named from their composition and DEGs. | Methods section "Identification of cellular neighborhoods and spatial niches", Europe PMC full text |
| **Schürch CM et al. 2020, Cell**, "Coordinated cellular neighborhoods orchestrate antitumoral immunity at the colorectal cancer invasive front" (PMC7479520) | The original "cellular neighbourhood" (CN): "For every cell in the tissue, its 10 nearest spatial neighbors, which we labeled its 'window,' were identified ... each window was converted to a vector ... containing the frequency of each of the 29 cell types among the 10 neighbors, and the windows were subsequently clustered using Python's scikit-learn implementation of MiniBatchKMeans with k = 10 ... these allocations were overlaid on the original tissue H&E-stained and fluorescent images" (an artifact CN was removed). | Methods, Europe PMC full text |
| **Seurat v5 `BuildNicheAssay`** (satijalab/seurat, R/utilities.R) | k nearest centroids (`FindNeighbors(coords, k.param = neighbors.k)`, which includes the cell itself as its first neighbour), summed cell-type counts (`neighbors[["nn"]] %*% cell.type.mtx`), `ScaleData` (centre, scale, clip 10), `kmeans(..., centers = niches.k, nstart = 30)`; defaults neighbors.k = 20, niches.k = 4; Xenium vignette uses neighbors.k = 30, niches.k = 5. | Source code downloaded from GitHub master and read; reference page and vignette |
| **CellCharter** (Varrone M et al. 2024, Nat Genet, doi 10.1038/s41588-023-01588-4; package v0.3.9, BSD-3) | Number of clusters by stability: `ClusterAutoK` repeats the clustering (max_runs = 10) and scores agreement between runs of K and K−1 / K+1 with the Fowlkes–Mallows index; best K = highest stability. Spatial graph: Delaunay (`squidpy.gr.spatial_neighbors(delaunay=True)`) then `gr.remove_long_links` (drop edges above the 99th distance percentile). Inter-niche edges: `gr.remove_intra_cluster_links`. Spatially connected regions: `gr.connected_components(cluster_key, min_cells = 250)`. Region outlines: `tl.boundaries` (alpha shape of each component, Delaunay triangles with circumradius < alpha, alpha_start = 2000, doubled until a single polygon). | Source code (gr/_build.py, tl/_shape.py, tl/_autok.py) and docs; the paper itself is behind a login and was not read |
| **SPIAT** (Feng Y et al. 2023, Nat Commun, PMC10185501) | Tumour margin: "Our margin detection algorithm is based on computing an alpha hull ... The cells on the alpha hull are defined as the bordering cells of the structure. Next, cells are assigned as either being 'Inside', 'Border', or 'Outside' ... point.in.polygon()". `identify_bordering_cells(ahull_alpha = NULL, n_to_exclude = 10)`: default alpha 60 if < 200 reference cells, 90 if > 5,000, else (n − 300)/160 + 60; hull pieces with < 10 cells dropped. `calculate_distance_to_margin`: minimum distance to the bordering cells (unsigned; side is in Region). `define_structure(n_margin_layers = 5)`: internal / external margin = within 5 × average minimum cell distance of the border, inside / outside. | Methods (PMC10185501) and R source on GitHub master |
| **McCord et al. 2026, Sci Immunol** (PMC13138865) | Spatial analyses reported: DBSCAN on CD45+ cells (minimum 35 cells within 80 µm) for immune aggregates; neighbourhoods of 15 µm and "the five nearest cells within a 15 µm radius"; Moran's I. No formal tumour–stroma boundary or niche definition. | Main text read earlier (2026-11-xx) |

## 2. Choices for B1 (niche atlas, TCR-independent)

| choice | primary (Wang group, Dai et al. 2025) | sensitivity runs |
|---|---|---|
| neighbourhood | all cells whose centroid is within **24 µm** of the centre cell's centroid, within one section | 12 and 48 µm (radius robustness, as Dai tested several radii); Schürch window (10 nearest); Seurat (30 nearest, incl. self) |
| centre cell | included (its centroid lies within the radius; Dai's neighbourhood is centred on it). The Methods do not state this explicitly; Seurat's kNN also includes the cell. | excluded |
| composition | **counts** of each cell type (Dai; Seurat) | fractions (Schürch) |
| clustering | **k-means** on the count matrix, jointly over all 18 sections | Seurat-style scaled counts + k-means nstart = 30 |
| K | scan K; stability = agreement between repeated runs (CellCharter's idea: Fowlkes–Mallows between runs; we also report ARI and silhouette); then, as in Dai, "clusters with similar structures were combined" by hand, documented | — |
| radius robustness | Spearman correlation between neighbourhood composition matrices at 12, 24, 48 µm (Dai) | — |
| naming | from composition + gene programmes (Dai named CNs by the dominant / mixed cell states and DEGs); spatial overlay check (Schürch) | — |
| inputs | cell types from the joint Leiden clusters (genes only; TCR probes and controls excluded) and centroids. TCR information is never read. | — |

Unit note: Dai's 24 µm (200 CosMx pixels at 0.12 µm) is a physical distance, so it transfers to
Xenium centroids, which are in µm. Xenium cells are smaller (median nearest-neighbour distance
7–9 µm here), so 24 µm holds more cells than in CosMx; the number of cells per neighbourhood is
reported per section.

## 3. Choices for boundaries

**A. Tumour–stroma interface (SPIAT).** Reference cells = cells labelled Tumor 1 or Tumor 2.
Border cells = tumour cells on the alpha hull of the tumour cells (SPIAT `identify_bordering_cells`,
default alpha rule, hull pieces with < 10 cells dropped). Region = Inside / Border / Outside (point
in polygon). Distance = minimum distance to a border cell (SPIAT `calculate_distance_to_margin`).
Signed distance = that distance, positive Inside, negative Outside, 0 on the border: the sign is
SPIAT's own Region, not a new rule. Margins (SPIAT `define_structure`): internal / external margin
= within 5 × average minimum cell distance of the border.

Implementation note: SPIAT could not be built on Vista (aarch64; the available R lacks a working
C/C++ compiler and GDAL, so its dependencies fail to compile). The steps are therefore ported to
Python: the alpha hull's boundary points equal the vertices of the alpha shape for the same alpha
(the alpha shape is the straight-edge form of the alpha hull, Edelsbrunner, Kirkpatrick & Seidel
1983), computed as CellCharter does (Delaunay triangles with circumradius < alpha). The default
alpha rule is SPIAT's, applied in µm; alpha = 45 and 180 µm are run as sensitivity checks.

**B. Niche–niche boundaries (CellCharter graph operations).** Spatial graph = Delaunay
triangulation of the centroids per section, with edges above the 99th distance percentile removed
(`remove_long_links`). Inter-niche edges = edges whose two cells have different niches
(`remove_intra_cluster_links`). A cell is at a niche boundary if it has at least one inter-niche
edge; its adjacent niches are the niches across those edges. For every cell: distance (µm) and
graph hops to the nearest boundary cell of its own niche region, and the nearest other niche.
Spatially connected niche regions = connected components of the same-niche subgraph with ≥ 250
cells (`connected_components`, min_cells = 250); smaller pieces are reported as fragments.

**C. Local tumour–stroma interface (added 2026-12-06, `tsi_*`).** On the real data, A traces only
the outline of the tumour mass: in the 12 tumour-rich sections 86–99% of all cells are Inside at
the default alpha (70–98% at alpha 45 µm), and border cells lie along the tissue edge, so stroma
within the tumour is not resolved. A is kept as the tumour-mass (invasive) margin, and C applies
B's graph operations to two compartments, tumour niches vs non-tumour niches (`compartment` in
`metadata/xenium_niches_K10_names.tsv`; niches are TCR-blind, so the interface is too):
- tumour compartment = connected tumour-niche pieces with ≥ 250 cells (the B region rule); smaller
  pieces are `tumour_fragment` and count as outside; sections without such a piece are
  `no_tumour_region` and get no tsi distances (p1, p12, p13, p23: almost no tumour cells).
- `tsi_interface` = a Delaunay edge (long links removed) to the other compartment;
  `tsi_signed_distance_um` = distance to the nearest cell of the other compartment, + tumour side,
  − outside; `tsi_signed_hops` = the same in graph hops.

The boundaries are kept as separate fields everywhere (tumour mass: `ts_*`; local tumour–stroma
interface: `tsi_*`; niche–niche: `niche_*`).

## 3b. K and niche names (2026-12-06)

K scan (job 1198489; 1,069,398 labelled cells, 18 sections; 5 seeds, 200k subsample):

| K | silhouette | FMI seeds | ARI seeds | ARI halves |
|---|---|---|---|---|
| 4 | 0.467 | 1.000 | 1.000 | 0.998 |
| 6 | 0.431 | 0.999 | 0.999 | 0.986 |
| 8 | 0.406 | 0.957 | 0.948 | 0.996 |
| 10 | 0.400 | 0.921 | 0.909 | 0.914 |
| 12 | 0.350 | 0.750 | 0.718 | 0.693 |
| 14 | 0.342 | 0.747 | 0.720 | 0.568 |
| 16 | 0.328 | 0.683 | 0.655 | 0.765 |

Radius robustness (Spearman of composition matrices, mean over sections): 12–24 µm 0.839,
24–48 µm 0.827, 12–48 µm 0.702. Neighbourhood size at 24 µm: median 9–23 cells per section (Dai:
about 10–20).

Chosen: K = 10, the largest K with every stability score ≥ 0.9 (stability drops sharply at 12).
Compared with K = 8 (cross-tab of labels), K = 10 splits K = 8's stroma niche into stroma and a
B-cell-rich niche (B 0.74, T 0.11; CD79A, MZB1, CXCR4) and rearranges the Tumour 1 niches; the two
Tumour 2 niches are already separate at K = 8. All ten niches are therefore kept, with a coarser
`group` column as the Dai-style merge (`metadata/xenium_niches_K10_names.tsv`). Names are
provisional (composition + genes measured in all sections; panels differ: 399 shared of 407 genes),
not checked against pathology.

Several niches are patient-specific (niche_by_section.tsv), because the joint clustering gave
patient-specific tumour and epithelial cell types: Tumour 1 niches 0, 7, 9 are only in patient 9
(apart from 21 cells in p13); Epithelial 1 (2) only in p12; Epithelial 2 (4, 5) only in p13 and
p23; the B-cell-rich niche (8) is 62% from p1. Shared across patients: Tumour 2 (1, 3), stroma (6)
and the B-rich niche (8). Consequence for B2: pooled TCR-vs-T niche ratios mix patient identity
with niche, so B2 also reports the ratios within each patient (b2_niche_enrichment_by_patient.tsv).

## 4. Not adopted, and why

- DBSCAN immune aggregates (McCord): defines immune clusters, not a tissue-wide niche map; can be
  added as an extra B2 field later.
- Banksy, UTAG, CellCharter's learned features (scVI): change the feature space away from the
  agreed composition baseline; possible comparison later.
- Pathology-based tumour masks: H&E is not registered to the Xenium coordinates (earlier audit).
