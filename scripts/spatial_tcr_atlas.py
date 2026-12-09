#!/usr/bin/env python3
"""Retrieval interface for the Spatial TCR Environment Atlas, v1 (outputs/atlas/<run>/, scripts/atlas_build.py) and v2
(outputs/atlas_v2/<run>/, scripts/atlas_v2_build.py). The same calls work on both; v2-only parts return None with a note on v1.

    TCR observation -> spatial unit -> Shell 0 RNA -> outer-shell RNA -> niche features -> B2 spatial attributes

    import sys; sys.path.insert(0, "scripts")
    from spatial_tcr_atlas import Atlas
    A = Atlas("outputs/atlas/<run>")                      # project root = three levels above (outputs/atlas/<run>) unless root= is given
    o = A.find(atlas_group="GSE238071", tier_primary=True).iloc[0]
    A.observation(o.obs_id)                                # one row: identity, tiers, flags, references, B1, B2, provenance
    A.clonotype(o.clonotype_id)                            # every observation of that (patient-scoped) clonotype
    A.find(section="UKF248_T")                             # all observations of a section; also specimen_id, dataset, chain ...
    p = A.shells(o.obs_id, scheme="physical", which="both", max_radius_um=220, layer="raw", genes=["CD3E", "CD8A"])
    p.matrix, p.meta, p.expression_level, p.layer          # shells x genes; ring radii, units per ring, coverage
    A.shells(o.obs_id, which="shell0", layer="lognorm")    # Shell 0 only; which="outer" for outer shells only
    A.unit_expression(o.obs_id)                            # the unit's raw counts from expression.h5ad (source row)
    A.niche(o.obs_id); A.b2(o.obs_id); A.provenance(o.obs_id)
    A.environment(o.obs_id)                                # the whole chain in one dict
    A.evidence(o.obs_id)                                   # v2: sequence / T-cell / spatial-assignment / clonotype evidence, kept apart
    A.annotations(o.obs_id)                                # v2: every annotation track of the unit (author first), with provenance
    A.annotations(o.obs_id)["fields"]                      # v2.1: author_niche / author_spatial_domain / author_histology /
                                                           #   author_cell_type / author_deconvolution / derived_niche kept apart

Rules the interface enforces:
- Matrices are read from the source runs' h5ad files (rows by key, h5py); nothing is copied or recomputed.
- layer="raw" returns summed raw integer counts (h5ad X); layer="lognorm" returns layers["lognorm"] = log1p(raw / gene total
  x 1e4). The two are never mixed in one profile and every profile states its layer.
- Every profile carries expression_level from the atlas index: "single-cell (segmented cell)" only for Xenium; cell-bin,
  spot or bead level elsewhere, with a note that the expression is not single-cell.
- Missing values stay missing: a unit without a shell file, niche or boundary returns None / NaN with the reason, never 0.
- Niche ids are dataset-specific (niche_uid = <atlas_group>:K<K>:<niche>); compatibility in atlas_feature_compatibility.tsv.
- lognorm denominators differ by platform: Xenium = gene-class panel features (CDR3 probes and controls excluded); every other
  platform = all features of the matrix, TR genes included. Each profile states its denominator (source["normalisation"]).
- Shell 0 of a spot / bead / bin is one measurement unit, not a cell.
- v2.1: lognorm rows whose denominator total is 0 (empty shells) are returned as NaN (undefined), not 0; raw stays 0.
- v2.1: author_niche is never filled from a domain, histology or cell-type track; a missing author niche comes with its reason.
"""
import json
import os
from dataclasses import dataclass, field

import h5py
import numpy as np
import pandas as pd
from scipy import sparse

B1_COLS = ["niche", "niche_uid", "niche_namespace", "niche_K", "niche_name", "niche_group", "niche_compartment",
           "assignment_margin", "second_niche", "neighbourhood_cells", "composition_source", "composition_method",
           "composition_unit", "composition_reference", "composition_confidence", "niche_interpretation", "niches_run"]
B2_COLS = ["distance_to_tissue_edge_um", "tmo_region", "tmo_structure", "tmo_distance_um", "tmo_signed_distance_um",
           "tmo_border_on_tissue_edge", "tni_compartment", "tni_interface", "tni_signed_distance_um", "tni_signed_hops",
           "nni_boundary", "nni_n_inter_edges", "nni_adjacent", "nni_region", "nni_boundary_distance_um", "nni_boundary_hops",
           "nni_nearest_other_niche", "nni_nearest_other_niche_distance_um", "author_structure", "author_tumour_signed_distance_um",
           "b2_run"]
PROV_COLS = ["atlas_version", "atlas_group", "dataset", "platform", "assay", "specimen_id", "cancer_type", "patient",
             "section", "registry_status", "review_flag", "review_detail", "tier_primary", "tier_primary_rule", "tier_T",
             "tier_T_supported", "evidence_tier", "origin_evidence", "productive", "standard_run", "standard_job",
             "standard_git_commit", "niches_run", "niches_job", "niches_git_commit", "b2_run", "b2_job", "b2_git_commit",
             "env_source", "env_source_row", "composition_source", "composition_confidence", "niche_interpretation"]
AVAIL = ["has_tcr_assignment", "has_expression", "has_shell_physical", "has_shell_graph", "has_composition", "has_niche",
         "has_boundary_nni", "has_boundary_tmo", "has_boundary_tni", "has_unit_label"]


def _s(v):
    return v.decode() if isinstance(v, bytes) else str(v)


def _clean(v):
    if v is None or (isinstance(v, float) and np.isnan(v)) or v is pd.NA:
        return None
    if isinstance(v, (np.integer,)):
        return int(v)
    if isinstance(v, (np.floating,)):
        return float(v)
    if isinstance(v, (np.bool_,)):
        return bool(v)
    return v


class _H5:
    """row access to an h5ad without loading it: obs index, obs columns, var names, CSR / dense rows of X or a layer."""

    def __init__(self, path):
        self.path = path
        with h5py.File(path, "r") as h:
            o = h["obs"]; self.obs_index = pd.Index([_s(x) for x in o[o.attrs.get("_index", "_index")][()]])
            v = h["var"]; self.var_index = np.array([_s(x) for x in v[v.attrs.get("_index", "_index")][()]])
            self.var_name = (np.array([_s(x) for x in self._col(v, "feature_name")]) if "feature_name" in v else self.var_index)
            # column labels: the feature name, or name|feature_id where a name occurs more than once (e.g. Visium symbols)
            dup = pd.Series(self.var_name).duplicated(keep=False).to_numpy()
            self.var_label = np.where(dup, np.char.add(np.char.add(self.var_name.astype(str), "|"), self.var_index.astype(str)),
                                      self.var_name).astype(object)
            self.feature_class = (np.array([_s(x) for x in self._col(v, "feature_class")]) if "feature_class" in v else
                                  np.array(["gene"] * len(self.var_index)))
            self.layers = list(h["layers"].keys()) if "layers" in h else []
            self.uns = {k: (_s(h["uns"][k][()]) if isinstance(h["uns"][k], h5py.Dataset) else None) for k in h["uns"]} if "uns" in h else {}

    @staticmethod
    def _col(g, c):
        x = g[c]
        if isinstance(x, h5py.Group):
            cats = np.array([_s(y) for y in x["categories"][()]], dtype=object); codes = x["codes"][()]
            return np.where(codes >= 0, cats[np.clip(codes, 0, None)], None)
        v = x[()]
        return np.array([_s(y) for y in v], dtype=object) if v.dtype.kind in "SO" else v

    def obs_cols(self, rows, cols):
        with h5py.File(self.path, "r") as h:
            o = h["obs"]
            return pd.DataFrame({c: self._col(o, c)[rows] for c in cols if c in o}, index=self.obs_index[rows])

    def rows(self, rows, layer=None):
        """CSR of the requested rows (in the given order) from X (layer=None) or layers[layer]."""
        rows = np.asarray(rows, dtype=np.int64)
        with h5py.File(self.path, "r") as h:
            X = h["X"] if layer is None else h["layers"][layer]
            if isinstance(X, h5py.Dataset):
                return sparse.csr_matrix(X[np.sort(rows)][np.argsort(np.argsort(rows))])
            enc = _s(X.attrs.get("encoding-type", "csr_matrix"))
            if enc != "csr_matrix":
                raise ValueError(f"{self.path}: {enc} not supported (expected csr_matrix)")
            ip = X["indptr"]; shape = tuple(int(s) for s in X.attrs["shape"])
            data, ind, ptr = [], [], [0]
            for r in rows:
                a, b = int(ip[r]), int(ip[r + 1])
                data.append(X["data"][a:b]); ind.append(X["indices"][a:b]); ptr.append(ptr[-1] + (b - a))
            d = np.concatenate(data) if data else np.zeros(0); i = np.concatenate(ind) if ind else np.zeros(0, int)
            return sparse.csr_matrix((d, i, np.array(ptr)), shape=(len(rows), shape[1]))


@dataclass
class Profile:
    """Expression rows for one TCR observation's unit (Shell 0 and / or outer shells, or the source expression row)."""
    obs_id: str
    scheme: str                    # physical / graph / expression (source row)
    layer: str                     # raw (integer counts) or lognorm (log1p(raw / gene total x 1e4))
    expression_level: str          # single-cell (segmented cell) / cell-bin / spot / bead level
    matrix: pd.DataFrame           # rows = shells (or the unit), columns = features
    meta: pd.DataFrame             # per row: shell, r_inner_um, r_outer_um, n_cells, coverage, dist_median_um, gene_counts ...
    source: dict = field(default_factory=dict)
    notes: list = field(default_factory=list)

    def shell0(self):
        return self.matrix.loc[self.meta.index[self.meta["shell"] == 0]]

    def outer(self):
        return self.matrix.loc[self.meta.index[self.meta["shell"] > 0]]

    def __repr__(self):
        return (f"Profile({self.obs_id}, scheme={self.scheme}, layer={self.layer}, level={self.expression_level}, "
                f"rows={self.matrix.shape[0]}, features={self.matrix.shape[1]}, notes={self.notes})")


class Atlas:
    def __init__(self, atlas_dir, root=None):
        self.dir = os.path.abspath(atlas_dir)
        self.root = os.path.abspath(root) if root else os.path.abspath(os.path.join(self.dir, "..", "..", ".."))
        self._index = None; self._units = None; self._h5 = {}
        self.config = json.load(open(os.path.join(self.dir, "config.json")))
        self.version = self.config.get("atlas_version", "v1")
        self._tracks = None

    # ---- tables
    @property
    def index(self):
        if self._index is None:
            self._index = pd.read_parquet(os.path.join(self.dir, "atlas_index.parquet")).set_index("obs_id", drop=False)
        return self._index

    @property
    def units(self):
        if self._units is None:
            self._units = pd.read_parquet(os.path.join(self.dir, "atlas_units.parquet")).set_index("unit_key", drop=False)
        return self._units

    def table(self, name):
        """atlas_coverage / atlas_platforms / atlas_feature_compatibility / atlas_columns / atlas_sources; v2 adds
        atlas_annotation_sources / atlas_annotation_mapping / atlas_scale_availability / atlas_v1_v2_reconciliation /
        atlas_tcr_inclusion / atlas_shared_genes."""
        return pd.read_csv(os.path.join(self.dir, f"{name}.tsv"), sep="\t", comment="#")

    # ---- observation queries
    def observation(self, obs_id):
        if obs_id not in self.index.index:
            raise KeyError(f"{obs_id} is not an atlas observation")
        return self.index.loc[obs_id]

    def find(self, **kw):
        """filter by any index column (equality; a list means 'in'); e.g. atlas_group=, section=, specimen_id=, chain=,
        clonotype_id=, cdr3_aa=, tier_primary=True, has_niche=False."""
        I = self.index; m = np.ones(len(I), bool)
        for k, v in kw.items():
            if k not in I:
                raise KeyError(f"no column {k}")
            col = I[k]
            m &= col.isin(v).to_numpy() if isinstance(v, (list, tuple, set)) else (col == v).fillna(False).to_numpy()
        return I[m]

    def clonotype(self, clonotype_id):
        """observations of one clonotype; ids are patient-scoped, so this never crosses patients or specimens."""
        return self.find(clonotype_id=clonotype_id)

    def unit_observations(self, obs_id):
        """all TCR observations sharing this observation's spatial unit (they share one environment)."""
        return self.find(unit_key=self.observation(obs_id)["unit_key"])

    # ---- expression
    def _file(self, rel):
        p = os.path.join(self.root, rel)
        if p not in self._h5:
            self._h5[p] = _H5(p)
        return self._h5[p]

    def _cols(self, H, genes, gene_only):
        if genes is None:
            cols = np.where(H.feature_class == "gene")[0] if gene_only else np.arange(len(H.var_index))
        else:
            pos = {}
            for i, (n, v, l) in enumerate(zip(H.var_name, H.var_index, H.var_label)):
                pos.setdefault(n, []).append(i); pos.setdefault(v, []).append(i); pos.setdefault(l, []).append(i)
            cols = np.array(list(dict.fromkeys(i for g in genes for i in pos.get(g, []))), dtype=int)
        return cols

    def _level_notes(self, o):
        n = []
        if not bool(o["shell0_single_cell"]):
            n.append(f"Shell 0 is one {o['measurement_unit']} ({o['expression_level']}); not single-cell expression")
        if pd.notna(o.get("review_flag")):
            n.append(f"section review flag: {o['review_flag']} ({o['review_detail']})")
        return n

    def unit_expression(self, obs_id, genes=None, gene_only=True):
        """the unit's raw counts from its section's expression.h5ad (the source row); raw only (no lognorm stored there)."""
        o = self.observation(obs_id)
        if not bool(o["has_expression"]):
            return None
        H = self._file(o["expression_file"]); r = H.obs_index.get_indexer([o["unit_key"]])
        cols = self._cols(H, genes, gene_only); M = H.rows(r)[:, cols].toarray()
        names = list(H.var_label[cols])
        found = set(H.var_name[cols]) | set(H.var_index[cols]) | set(names)
        missing = [] if genes is None else [g for g in genes if g not in found]
        notes = self._level_notes(o) + ([f"genes not in this panel: {missing}"] if missing else [])
        return Profile(obs_id, "expression", "raw", o["expression_level"],
                       pd.DataFrame(M, index=[o["unit_key"]], columns=names),
                       pd.DataFrame(dict(shell=[0]), index=[o["unit_key"]]), dict(file=o["expression_file"], row=o["unit_key"]), notes)

    def shells(self, obs_id, scheme="physical", which="both", shells=None, max_radius_um=None, max_hop=None, layer="raw",
               genes=None, gene_only=True):
        """shell rows for one observation's unit.
        scheme: physical (distance rings, µm) or graph (Delaunay hops); which: shell0 / outer / both; shells: explicit list of
        shell indices; max_radius_um (physical) / max_hop (graph) cap the outer shells; layer: raw or lognorm."""
        if layer not in ("raw", "lognorm"):
            raise ValueError("layer must be 'raw' or 'lognorm'")
        if which not in ("shell0", "outer", "both"):
            raise ValueError("which must be shell0 / outer / both")
        o = self.observation(obs_id)
        if not bool(o[f"has_shell_{scheme}"]):
            return Profile(obs_id, scheme, layer, o["expression_level"], pd.DataFrame(), pd.DataFrame(),
                           notes=[f"no {scheme} shells for this unit (has_shell_{scheme} = False)"])
        H = self._file(o[f"shell_{scheme}_file"])
        n_max = int(o[f"shell_{scheme}_max_shell"])
        want = list(range(0, n_max + 1)) if shells is None else sorted(set(int(s) for s in shells))
        if which == "shell0":
            want = [0]
        elif which == "outer":
            want = [s for s in want if s > 0]
        keys = [f"{o['unit_key']}:{scheme}:{s}" for s in want]
        r = H.obs_index.get_indexer(keys)
        keys = [k for k, i in zip(keys, r) if i >= 0]; r = r[r >= 0]
        meta = H.obs_cols(r, ["focal_key", "shell", "scheme", "r_inner_um", "r_outer_um", "area_um2", "n_cells", "n_cells_with_counts",
                              "coverage", "dist_median_um", "dist_max_um", "gene_counts", "n_tcr_cells", "n_same_probe_cells"])
        # n_cells counts measurement units (cells, cell bins, spots or beads, see unit_type); empty = no unit in the shell;
        # partial = the ring's mid-circle is not fully covered by tissue (coverage < 1; physical rings only)
        meta["n_units"] = meta["n_cells"]
        meta["empty_shell"] = meta["n_cells"].astype(int) == 0
        meta["partial_shell"] = (meta["coverage"].astype(float) < 1.0) if scheme == "physical" else pd.Series(pd.NA, index=meta.index, dtype="boolean")
        meta["unit_type"] = o["unit_type"]
        if scheme == "physical" and max_radius_um is not None:
            keep = (meta["shell"].astype(int) == 0) | (meta["r_outer_um"].astype(float) <= max_radius_um + 1e-9)
        elif scheme == "graph" and max_hop is not None:
            keep = meta["shell"].astype(int) <= max_hop
        else:
            keep = pd.Series(True, index=meta.index)
        meta = meta[keep.to_numpy()]; r = r[keep.to_numpy()]
        if not (meta["focal_key"].astype(str) == o["unit_key"]).all():
            raise RuntimeError(f"{obs_id}: shell rows do not belong to unit {o['unit_key']}")
        cols = self._cols(H, genes, gene_only)
        M = H.rows(r, None if layer == "raw" else "lognorm")[:, cols].toarray()
        names = list(H.var_label[cols])
        notes = self._level_notes(o)
        if genes is not None:
            found = set(H.var_name[cols]) | set(H.var_index[cols]) | set(names)
            miss = [g for g in genes if g not in found]
            if miss:
                notes.append(f"genes not in this panel: {miss}")
        if layer == "raw":
            M = M.astype(np.int64)
        else:
            zt = (pd.to_numeric(meta["gene_counts"], errors="coerce").to_numpy() == 0)
            if zt.any():
                M = M.astype(np.float64); M[zt, :] = np.nan
                notes.append(f"{int(zt.sum())} shell row(s) with denominator total 0 (empty shell): lognorm undefined, returned as NaN")
        try:
            sd = json.loads(H.uns.get("shell_definition") or "{}")
        except json.JSONDecodeError:
            sd = {}
        return Profile(obs_id, scheme, layer, o["expression_level"], pd.DataFrame(M, index=meta.index, columns=names), meta,
                       dict(file=o[f"shell_{scheme}_file"], keys=list(meta.index), width_um=sd.get("width_um"),
                            max_radius_um=sd.get("max_radius_um"), max_hops=sd.get("max_hops"), edge_filter=sd.get("edge_filter"),
                            normalisation="raw = summed integer counts" if layer == "raw" else
                            "lognorm = log1p(raw / total x 1e4), total over " + self._denominator(o),
                            normalisation_verified=self._norm_verified(o)), notes)

    def _norm_verified(self, o):
        p = os.path.join(self.dir, "atlas_normalisation_summary.tsv")
        if not os.path.exists(p):
            return None
        S = pd.read_csv(p, sep="\t").set_index("atlas_group")
        g = str(o["atlas_group"])
        if g not in S.index:
            return None
        r = S.loc[g]
        return dict(definition=r["corrected_definition"], verified_on_rows=int(r["rows"]), all_sections_match=bool(r["all_match"]),
                    zero_total=r["zero_total_behaviour"], v1_text=r.get("v1_atlas_platforms_text"), v1_text_correct=bool(r.get("v1_text_correct")))

    def _tsv(self, name):
        if not hasattr(self, "_tsvs"):
            self._tsvs = {}
        if name not in self._tsvs:
            p = os.path.join(self.dir, f"{name}.tsv")
            self._tsvs[name] = pd.read_csv(p, sep="\t", comment="#") if os.path.exists(p) else None
        return self._tsvs[name]

    @staticmethod
    def _denominator(o):
        d = o.get("lognorm_denominator") if hasattr(o, "get") else None
        if d is not None and not (isinstance(d, float) and np.isnan(d)) and d is not pd.NA:
            return str(d)
        if str(o["dataset"]) == "GSE300147":
            return "gene-class features of the panel (CDR3 probes and control probes excluded)"
        return "all features of the expression matrix (whole transcriptome, TR genes included)"

    # ---- B1 / B2 / provenance
    def niche(self, obs_id):
        o = self.observation(obs_id)
        d = {c: _clean(o[c]) for c in B1_COLS if c in o.index}
        d["composition"] = {c[5:]: _clean(o[c]) for c in o.index if c.startswith("comp_") and pd.notna(o[c])}
        d["available"] = bool(o["has_niche"]); d["composition_available"] = bool(o["has_composition"])
        if not d["available"]:
            d["missing_reason"] = "unit has no B1 niche in the niches run (e.g. outside the neighbourhood rule or excluded)"
        d["comparability"] = "niche ids and composition are dataset-specific; see atlas_feature_compatibility.tsv"
        if not d["composition_available"] and o.get("composition_missing_reason") is not None:
            d["composition_missing_reason"] = _clean(o.get("composition_missing_reason"))
        NP = self._tsv("atlas_niche_provenance")
        if NP is not None and d["available"]:
            r = NP[NP["niche_uid"] == o["niche_uid"]]
            d["provenance"] = {k: _clean(v) for k, v in r.iloc[0].items()} if len(r) else None
            d["note"] = "derived (project) niche; stability is leave-one-patient-out or, for SCP1348, leave-one-section-out within one patient; not patient-level validation"
        return d

    def b2(self, obs_id):
        o = self.observation(obs_id)
        d = {c: _clean(o[c]) for c in B2_COLS if c in o.index}
        for b in ("nni", "tmo", "tni"):
            d[f"has_boundary_{b}"] = bool(o[f"has_boundary_{b}"])
        BD = self._tsv("atlas_boundary_definitions")
        if BD is not None:
            d["boundary_definitions"] = BD[BD["atlas_group"] == o["atlas_group"]].drop(columns=["atlas_group"]).to_dict("records")
            d["note"] = "computed boundaries are inferred (project); none is histology-verified; B2 here is descriptive"
        return d

    def provenance(self, obs_id):
        o = self.observation(obs_id)
        d = {c: _clean(o[c]) for c in PROV_COLS if c in o.index}
        d["availability"] = {c: bool(o[c]) for c in AVAIL if c in o.index}
        d["observations_in_unit"] = int(o["n_obs_in_unit"])
        return d

    EVIDENCE = dict(
        sequence=["chain", "cdr3_aa", "cdr3_nt", "v_gene", "d_gene", "j_gene", "c_gene", "seq_productive", "seq_productive_assessed",
                  "seq_support_value", "seq_support_unit", "author_call_status", "author_call_method", "call_rule", "probe",
                  "probe_owner", "probe_valid", "v2_inclusion_rule"],
        t_cell=["t_marker_umis", "t_marker_genes", "t_marker_measured", "tr_transcripts_umis", "tr_transcripts_definition",
                "t_label_author", "t_label_author_is_T", "t_label_ours", "t_label_ours_is_T", "t_label_source", "t_label_uncertainty",
                "annotation_source", "in_t_cluster", "ref_T"],
        spatial_assignment=["platform", "unit_type", "unit_key", "x_um", "y_um", "coordinate_unit", "coordinate_calibration",
                            "spatial_assignment_method", "spatial_unit_mixed", "background_control", "section_background_metric",
                            "section_background_value", "expression_level"],
        clonotype=["clonotype_id", "clonotype_id_aa", "clonotype_id_nt", "clonotype_level_v1", "clonotype_definition_author",
                   "clonotype_author_differs", "aa_with_multiple_nt", "clonotype_units_v2", "mixcr_clone_ids"],
        legacy=["tier_primary", "tier_primary_status", "tier_primary_scope", "tier_primary_estimand", "tier_primary_purpose",
                "in_atlas_v1", "obs_id_v1"],
        notes_count=["count_definition_note"])

    def evidence(self, obs_id):
        """TCR evidence kept in separate groups (no single confidence score). Missing = not measured / not deposited, never negative."""
        o = self.observation(obs_id)
        d = {k: {c: _clean(o[c]) for c in cols if c in o.index} for k, cols in self.EVIDENCE.items()}
        d["notes"] = ["missing values mean not measured or not deposited, never a negative result",
                      "labels (t_label_*) are inferred annotations; t_marker_umis are measured counts"]
        if self.version == "v1":
            d["notes"].append("v1 atlas: v2 evidence columns are absent; use a v2 release for the full evidence fields")
        return d

    @property
    def tracks(self):
        if self._tracks is None:
            p = os.path.join(self.dir, "atlas_annotation_tracks.parquet")
            self._tracks = pd.read_parquet(p) if os.path.exists(p) else None
        return self._tracks

    def annotations(self, obs_id):
        """every annotation track of the observation's unit (author tracks first), original labels, provenance, standardised
        concept, availability and TCR independence; plus the display annotation and its rule."""
        o = self.observation(obs_id)
        T = self.tracks
        if T is None:
            cols = [c for c in ("cell_type", "cell_type_fine", "author_structure", "author_ivy", "author_cell_type", "niche_name",
                                "annotation_source") if c in o.index]
            return dict(tracks=None, unit_columns={c: _clean(o[c]) for c in cols},
                        notes=["v1 atlas: no annotation-track table; unit columns returned as stored"])
        t = T[T["unit_key"] == o["unit_key"]].copy()
        fields = None
        if "author_spatial_domain" in o.index:   # v2.1: explicit author-first fields, never merged
            def f(col, src=None, status=None):
                return dict(value=_clean(o.get(col)), source=_clean(o.get(src)) if src else None, status=_clean(o.get(status)) if status else None)
            fields = dict(author_niche=f("author_niche", status="author_niche_status"),
                          author_spatial_domain=f("author_spatial_domain", "author_spatial_domain_source"),
                          author_histology=f("author_histology", "author_histology_source"),
                          author_cell_type=f("author_cell_type_label", "author_cell_type_label_source"),
                          author_cell_state=f("author_cell_state"),
                          author_deconvolution=dict(value=_clean(o.get("author_deconvolution")), weight=_clean(o.get("author_deconvolution_weight")),
                                                    source=_clean(o.get("author_deconvolution_source"))),
                          author_specimen=f("author_specimen_annotation", "author_specimen_annotation_source"),
                          derived_niche=dict(value=_clean(o.get("derived_niche")), uid=_clean(o.get("derived_niche_uid")),
                                             source=_clean(o.get("derived_niche_source")), provisional=_clean(o.get("niche_provisional")),
                                             provisional_reason=_clean(o.get("niche_provisional_reason"))),
                          project_histology_group=f("project_histology_group", "project_histology_group_source"),
                          project_cell_type=f("project_cell_type"))
        t["_order"] = (~t["annotation_source"].eq("author")).astype(int)
        t = t.sort_values(["_order", "track"]).drop(columns="_order")
        return dict(tracks=t.reset_index(drop=True), fields=fields, display_annotation=_clean(o.get("display_annotation")),
                    display_annotation_track=_clean(o.get("display_annotation_track")),
                    display_annotation_rule=_clean(o.get("display_annotation_rule")),
                    author_niche_status=_clean(o.get("author_niche_status")),
                    notes=["tracks with annotation_tcr_independent = no are TCR-derived and are not environment annotations",
                           "standardised concepts (atlas_annotation_mapping.tsv) are a project interpretation of the original labels",
                           "display_annotation is for display only; it never fills author_niche"])

    def limits(self, obs_id):
        """known limits of this observation's environment (platform, unit, annotation, replication)."""
        o = self.observation(obs_id)
        L = self._level_notes(o)
        if o.get("spatial_unit_mixed") is not None and str(o.get("spatial_unit_mixed")).startswith("yes"):
            L.append(f"spatial unit mixes cells: {o['spatial_unit_mixed']}")
        if str(o.get("background_control", "")).startswith("none"):
            L.append("no negative-control background is available for this platform")
        if o.get("patients_in_group") is not None and _clean(o.get("patients_in_group")) == 1:
            L.append("one patient in this atlas group: no between-patient replication")
        if not bool(o["has_niche"]):
            L.append("no B1 niche for this unit")
        elif _clean(o.get("niche_provisional")):
            L.append(f"derived niche is provisional: {_clean(o.get('niche_provisional_reason'))}")
        if not bool(o["has_composition"]) and o.get("composition_missing_reason") is not None:
            L.append(f"no composition: {_clean(o.get('composition_missing_reason'))}")
        if o.get("count_definition_note") is not None and _clean(o.get("count_definition_note")):
            L.append(_clean(o.get("count_definition_note")))
        for b in ("nni", "tmo", "tni"):
            if not bool(o[f"has_boundary_{b}"]):
                L.append(f"no {b} boundary distance for this unit (missing, not zero)")
        if o.get("in_atlas_v1") is not None and _clean(o.get("in_atlas_v1")) is False:
            L.append("added in v2 (own-patient valid probe outside our T cluster); not part of any v1 B2 analysis")
        return L

    def environment(self, obs_id, scheme="physical", layer="lognorm", genes=None, max_radius_um=None, max_hop=None):
        """TCR observation -> unit -> Shell 0 -> outer shells -> niche -> B2, with provenance and uncertainty."""
        o = self.observation(obs_id)
        prof = self.shells(obs_id, scheme=scheme, which="both", layer=layer, genes=genes, max_radius_um=max_radius_um,
                           max_hop=max_hop)
        return dict(observation={c: _clean(o[c]) for c in ("obs_id", "chain", "cdr3_aa", "clonotype_id", "tier_primary",
                                                           "evidence_tier", "origin_evidence", "productive", "count")},
                    unit={c: _clean(o[c]) for c in ("unit_key", "section", "unit_type", "measurement_unit", "expression_level",
                                                    "x_um", "y_um", "cell_type", "annotation_source", "n_obs_in_unit")},
                    shell0=prof.shell0() if len(prof.matrix) else None, outer_shells=prof.outer() if len(prof.matrix) else None,
                    shell_meta=prof.meta, shell_notes=prof.notes, shell_source=prof.source, niche=self.niche(obs_id),
                    b2=self.b2(obs_id), provenance=self.provenance(obs_id), evidence=self.evidence(obs_id),
                    annotations=self.annotations(obs_id), limits=self.limits(obs_id), atlas_version=self.version)
