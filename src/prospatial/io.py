"""Reading Xenium output folders into a standard per-sample cell table.

Standard table (``cells.h5ad``), identical for every segmentation method:

* ``X`` / ``layers["counts"]``: raw integer counts, gene features only
* ``obs``: ``sample``, ``cell_id``, ``cell_area``, optional ``nucleus_area``, one ``*_counts`` column
  per control category, ``total_counts`` (genes only), ``n_genes``
* ``obsm["spatial"]``: cell centroids in microns
* ``uns["prospatial"]``: sample name, method, number of features per category, instrument metadata
"""

from __future__ import annotations

import json
import logging
import re
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp

log = logging.getLogger(__name__)

GENE = "gene"
# category -> (10x feature_type values, name pattern used when no feature_type is available)
CONTROL_CATEGORIES: dict[str, tuple[tuple[str, ...], str]] = {
    "control_probe": (("Negative Control Probe",), r"^NegControlProbe_"),
    "control_codeword": (("Negative Control Codeword",), r"^NegControlCodeword_"),
    "unassigned_codeword": (("Unassigned Codeword", "Blank Codeword"), r"^(UnassignedCodeword_|BLANK_)"),
    "genomic_control": (("Genomic Control",), r"^(Intergenic_Region_|GenomicControl_)"),
    "deprecated_codeword": (("Deprecated Codeword",), r"^DeprecatedCodeword_"),
}
CONTROL_COLUMNS = [f"{c}_counts" for c in CONTROL_CATEGORIES]


def classify_features(names, feature_types=None) -> np.ndarray:
    """Assign every feature to ``gene`` or one of the control categories."""
    names = np.asarray(names, dtype=str)
    out = np.full(len(names), GENE, dtype=object)
    for category, (types, pattern) in CONTROL_CATEGORIES.items():
        mask = np.array([bool(re.search(pattern, n)) for n in names])
        if feature_types is not None:
            mask |= np.isin(np.asarray(feature_types, dtype=str), types)
        out[mask] = category
    return out


def read_experiment(path: str | Path) -> dict:
    """Instrument metadata from ``experiment.xenium`` (empty if the file is absent)."""
    file = Path(path) / "experiment.xenium"
    if not file.exists():
        return {}
    with file.open() as fh:
        return json.load(fh)


def read_metrics_summary(path: str | Path) -> dict:
    """The instrument's own ``metrics_summary.csv`` as a flat dict (empty if absent)."""
    file = Path(path) / "metrics_summary.csv"
    if not file.exists():
        return {}
    row = pd.read_csv(file).iloc[0]
    return {k: (None if pd.isna(v) else v.item() if hasattr(v, "item") else v) for k, v in row.items()}


def _read_feature_matrix(path: Path) -> ad.AnnData:
    file = path / "cell_feature_matrix.h5"
    if not file.exists():
        raise FileNotFoundError(f"{file} not found; is {path} a complete Xenium output folder?")
    with h5py.File(file, "r") as f:
        m = f["matrix"]
        shape = tuple(int(v) for v in m["shape"][:])  # (features, cells)
        matrix = sp.csc_matrix((m["data"][:], m["indices"][:], m["indptr"][:]), shape=shape)
        barcodes = m["barcodes"][:].astype(str)
        feats = m["features"]
        var = pd.DataFrame(
            {
                "gene_id": feats["id"][:].astype(str),
                "feature_type": feats["feature_type"][:].astype(str),
            },
            index=pd.Index(feats["name"][:].astype(str), name=None),
        )
    adata = ad.AnnData(X=matrix.T.tocsr().astype(np.int32), var=var)
    adata.obs_names = barcodes
    adata.var_names_make_unique()
    return adata


def read_cells(path: str | Path) -> pd.DataFrame:
    """The instrument's per-cell table (``cells.parquet``), indexed by cell id."""
    path = Path(path)
    if (path / "cells.parquet").exists():
        cells = pd.read_parquet(path / "cells.parquet")
    elif (path / "cells.csv.gz").exists():
        cells = pd.read_csv(path / "cells.csv.gz")
    else:
        raise FileNotFoundError(f"neither cells.parquet nor cells.csv.gz found in {path}")
    cells["cell_id"] = cells["cell_id"].astype(str)
    return cells.set_index("cell_id")


def read_10x_table(path: str | Path, sample: str) -> ad.AnnData:
    """Cell table for the segmentation shipped with the Xenium output.

    Reads ``cell_feature_matrix.h5`` and ``cells.parquet`` directly, so it does not depend on the
    morphology images or their file naming.
    """
    path = Path(path)
    full = _read_feature_matrix(path)
    cells = read_cells(path)
    missing = full.obs_names.difference(cells.index)
    if len(missing):
        raise ValueError(
            f"{path}: {len(missing)} cells of the feature matrix are missing from the cells table"
        )
    cells = cells.loc[full.obs_names]

    obs = pd.DataFrame(index=full.obs_names)
    obs["cell_id"] = full.obs_names.to_numpy()
    for col in ("cell_area", "nucleus_area", "nucleus_count", "segmentation_method"):
        if col in cells.columns:
            obs[col] = cells[col].to_numpy()
    full.obs = obs
    full.obsm["spatial"] = cells[["x_centroid", "y_centroid"]].to_numpy(dtype=np.float32)

    adata = standardize_table(full, sample=sample, method="10x", feature_types=full.var["feature_type"])
    # cells.parquet also counts categories that are not features of the matrix (e.g. unassigned codewords).
    for col in CONTROL_COLUMNS:
        if col in cells.columns:
            adata.obs[col] = cells[col].to_numpy()
    adata.uns["prospatial"]["experiment"] = _jsonable(read_experiment(path))
    return adata


def standardize_table(adata: ad.AnnData, sample: str, method: str, feature_types=None) -> ad.AnnData:
    """Bring a cell table into the standard layout (see module docstring)."""
    if adata.raw is not None:
        adata.raw = None
    X = adata.X
    X = sp.csr_matrix(X) if not sp.issparse(X) else X.tocsr()
    if X.nnz and not np.allclose(X.data, np.round(X.data)):
        raise ValueError("expected raw integer counts in X")
    X = X.astype(np.int32)

    category = classify_features(adata.var_names, feature_types)
    obs = adata.obs.copy()
    n_features = {}
    for cat in CONTROL_CATEGORIES:
        mask = category == cat
        n_features[cat] = int(mask.sum())
        obs[f"{cat}_counts"] = np.asarray(X[:, mask].sum(axis=1)).ravel().astype(np.int64)
    genes = category == GENE
    n_features[GENE] = int(genes.sum())

    for alias in ("area", "volume"):
        if "cell_area" not in obs.columns and alias in obs.columns:
            obs["cell_area"] = obs[alias].astype(float)
    if "cell_id" not in obs.columns:
        obs["cell_id"] = adata.obs_names.astype(str)
    obs["cell_id"] = obs["cell_id"].astype(str)
    obs["sample"] = sample

    var = adata.var.loc[genes].copy()
    keep_var = [c for c in ("gene_id",) if c in var.columns]
    out = ad.AnnData(X=X[:, genes].copy(), obs=obs, var=var[keep_var])
    out.obs_names = [f"{sample}_{cid}" for cid in obs["cell_id"]]
    if not out.obs_names.is_unique:
        raise ValueError(f"{sample}: cell ids are not unique")
    out.layers["counts"] = out.X.copy()
    out.obs["total_counts"] = np.asarray(out.X.sum(axis=1)).ravel().astype(np.int64)
    out.obs["n_genes"] = np.asarray((out.X > 0).sum(axis=1)).ravel().astype(np.int64)
    if "spatial" not in adata.obsm:
        raise ValueError("cell table has no obsm['spatial'] centroids")
    out.obsm["spatial"] = np.asarray(adata.obsm["spatial"], dtype=np.float32)[:, :2]
    out.uns["prospatial"] = {"sample": sample, "method": method, "n_features": n_features}
    return out


def _jsonable(d: dict) -> dict:
    """Keep only values h5ad can store without surprises."""
    return {k: v for k, v in d.items() if isinstance(v, str | int | float | bool)}


def write_h5ad(adata: ad.AnnData, path: str | Path) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    for col in adata.obs.columns:
        if adata.obs[col].dtype == object or pd.api.types.is_string_dtype(adata.obs[col].dtype):
            adata.obs[col] = adata.obs[col].astype(str).astype("category")
    tmp = path.with_suffix(path.suffix + ".tmp")
    adata.write_h5ad(tmp, compression="gzip")
    tmp.replace(path)


def write_json(obj: dict, path: str | Path) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as fh:
        json.dump(obj, fh, indent=2, default=_json_default)


def _json_default(o):
    if isinstance(o, np.generic):
        return o.item()
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, Path):
        return str(o)
    raise TypeError(f"not JSON serialisable: {type(o)}")


def read_json(path: str | Path) -> dict:
    with Path(path).open() as fh:
        return json.load(fh)
