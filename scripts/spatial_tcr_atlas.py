#!/usr/bin/env python3
"""Retrieval interface for the Spatial TCR Environment Atlas v1 (outputs/atlas/<run>/, built by scripts/atlas_build.py).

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

Rules the interface enforces:
- Matrices are read from the source runs' h5ad files (rows by key, h5py); nothing is copied or recomputed.
- layer="raw" returns summed raw integer counts (h5ad X); layer="lognorm" returns layers["lognorm"] = log1p(raw / gene total
  x 1e4). The two are never mixed in one profile and every profile states its layer.
- Every profile carries expression_level from the atlas index: "single-cell (segmented cell)" only for Xenium; cell-bin,
  spot or bead level elsewhere, with a note that the expression is not single-cell.
- Missing values stay missing: a unit without a shell file, niche or boundary returns None / NaN with the reason, never 0.
- Niche ids are dataset-specific (niche_uid = <atlas_group>:K<K>:<niche>); compatibility in atlas_feature_compatibility.tsv.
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
        """atlas_coverage / atlas_platforms / atlas_feature_compatibility / atlas_columns / atlas_sources."""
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
        meta = H.obs_cols(r, ["focal_key", "shell", "scheme", "r_inner_um", "r_outer_um", "n_cells", "n_cells_with_counts",
                              "coverage", "dist_median_um", "dist_max_um", "gene_counts", "n_tcr_cells"])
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
        try:
            sd = json.loads(H.uns.get("shell_definition") or "{}")
        except json.JSONDecodeError:
            sd = {}
        return Profile(obs_id, scheme, layer, o["expression_level"], pd.DataFrame(M, index=meta.index, columns=names), meta,
                       dict(file=o[f"shell_{scheme}_file"], keys=list(meta.index), width_um=sd.get("width_um"),
                            max_radius_um=sd.get("max_radius_um"), max_hops=sd.get("max_hops"), edge_filter=sd.get("edge_filter"),
                            normalisation="raw = summed integer counts" if layer == "raw" else
                            "lognorm = log1p(raw / gene total x 1e4), gene total over gene features of the shell"), notes)

    # ---- B1 / B2 / provenance
    def niche(self, obs_id):
        o = self.observation(obs_id)
        d = {c: _clean(o[c]) for c in B1_COLS if c in o.index}
        d["composition"] = {c[5:]: _clean(o[c]) for c in o.index if c.startswith("comp_") and pd.notna(o[c])}
        d["available"] = bool(o["has_niche"]); d["composition_available"] = bool(o["has_composition"])
        if not d["available"]:
            d["missing_reason"] = "unit has no B1 niche in the niches run (e.g. outside the neighbourhood rule or excluded)"
        d["comparability"] = "niche ids and composition are dataset-specific; see atlas_feature_compatibility.tsv"
        return d

    def b2(self, obs_id):
        o = self.observation(obs_id)
        d = {c: _clean(o[c]) for c in B2_COLS if c in o.index}
        for b in ("nni", "tmo", "tni"):
            d[f"has_boundary_{b}"] = bool(o[f"has_boundary_{b}"])
        return d

    def provenance(self, obs_id):
        o = self.observation(obs_id)
        d = {c: _clean(o[c]) for c in PROV_COLS if c in o.index}
        d["availability"] = {c: bool(o[c]) for c in AVAIL if c in o.index}
        d["observations_in_unit"] = int(o["n_obs_in_unit"])
        return d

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
                    b2=self.b2(obs_id), provenance=self.provenance(obs_id))
