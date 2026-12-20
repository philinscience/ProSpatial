"""Step 3: merge samples, attach metadata, normalise, embed, cluster and find markers.

Works the same for one sample and for many. Without cellpin the embedding is a PCA of the
log-normalised panel counts (no batch correction). With cellpin enabled, the neighbourhood graph is
built on ``X_cellpin`` and the transferred labels are carried along.
"""

from __future__ import annotations

import logging
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp

from prospatial import io
from prospatial.config import AnalysisConfig

log = logging.getLogger(__name__)

ANNOTATION = "cellpin_annotation"
CERTAINTY = "cellpin_annotation_certainty"
UNKNOWN = "Unknown"
CELLPIN_OBS = [ANNOTATION, CERTAINTY]


def normalize(adata: ad.AnnData, method: str = "area", target_sum: float = 1000) -> str:
    """Write ``layers['log1p_norm']`` (and ``X``) from ``layers['counts']``. Returns the method used."""
    counts = adata.layers["counts"].astype(np.float32)
    if method == "area":
        area = adata.obs["cell_area"].to_numpy(dtype=float) if "cell_area" in adata.obs else None
        if area is None or not np.all(np.isfinite(area)) or np.any(area <= 0):
            log.warning("cell_area missing or not positive for some cells: using total-count normalisation")
            method = "total"
    if method == "area":
        # Same convention as cellpin: counts per `target_sum` square microns.
        factor = target_sum / area
    else:
        totals = np.asarray(counts.sum(axis=1)).ravel()
        factor = np.divide(target_sum, totals, out=np.zeros_like(totals, dtype=float), where=totals > 0)
    norm = sp.diags(factor.astype(np.float32)) @ sp.csr_matrix(counts)
    norm = norm.tocsr()
    norm.data = np.log1p(norm.data)
    adata.layers["log1p_norm"] = norm
    adata.X = norm.copy()
    return method


def merge_samples(
    qc_files: list[str | Path], samples: pd.DataFrame, cellpin_files: list | None = None
) -> ad.AnnData:
    """Concatenate the QC-passing cells of all samples and join the sample-sheet metadata."""
    from prospatial.samples import metadata_columns

    tables = []
    for i, file in enumerate(qc_files):
        a = ad.read_h5ad(file)
        a = a[a.obs["qc_pass"].to_numpy()].copy()
        if cellpin_files:
            cp = ad.read_h5ad(cellpin_files[i], backed="r")
            if not a.obs_names.equals(cp.obs_names):
                raise ValueError(f"{cellpin_files[i]}: cells do not match {file}")
            a.obsm["X_cellpin"] = np.asarray(cp.obsm["X_cellpin"], dtype=np.float32)
            for col in CELLPIN_OBS:
                if col in cp.obs.columns:
                    a.obs[col] = cp.obs[col].to_numpy()
            cp.file.close()
        a.uns = {}
        tables.append(a)

    gene_sets = [set(t.var_names) for t in tables]
    shared = set.intersection(*gene_sets)
    if any(len(g) != len(shared) for g in gene_sets):
        log.warning(
            "samples carry different gene panels: keeping the %d shared genes (largest panel: %d)",
            len(shared),
            max(len(g) for g in gene_sets),
        )
    adata = ad.concat(tables, join="inner", merge="first") if len(tables) > 1 else tables[0]
    if adata.n_obs == 0:
        raise ValueError("no cell passed QC in any sample")
    if adata.n_vars == 0:
        raise ValueError("the samples share no gene")

    sheet = samples.set_index("sample")
    adata.obs["sample"] = pd.Categorical(adata.obs["sample"].astype(str), categories=list(samples["sample"]))
    for col in metadata_columns(samples):
        values = sheet[col].reindex(adata.obs["sample"].astype(str)).to_numpy()
        numeric = pd.to_numeric(pd.Series(values), errors="coerce")
        if numeric.notna().all():
            adata.obs[col] = numeric.to_numpy()
        else:
            adata.obs[col] = pd.Categorical(pd.Series(values).fillna("NA").astype(str))
    return adata


def embed_and_cluster(adata: ad.AnnData, cfg: AnalysisConfig) -> None:
    """Neighbours, UMAP and Leiden at every configured resolution, in place."""
    if cfg.embedding == "scvi":
        use_rep = scvi_embedding(adata, cfg)
    elif "X_cellpin" in adata.obsm:
        use_rep = "X_cellpin"
    else:
        n_comps = int(min(cfg.n_pcs, adata.n_vars - 1, adata.n_obs - 1))
        sc.pp.pca(adata, n_comps=n_comps, random_state=cfg.seed)
        use_rep = "X_pca"
    n_neighbors = int(min(cfg.n_neighbors, max(2, adata.n_obs - 1)))
    sc.pp.neighbors(adata, n_neighbors=n_neighbors, use_rep=use_rep, random_state=cfg.seed)
    sc.tl.umap(adata, min_dist=0.3, random_state=cfg.seed)
    for res in cfg.resolutions:
        sc.tl.leiden(
            adata,
            resolution=res,
            key_added=cluster_key(res),
            flavor="igraph",
            n_iterations=2,
            directed=False,
            random_state=cfg.seed,
        )
    adata.uns["prospatial"] = {
        "use_rep": use_rep,
        "batch_key": adata.uns.pop("_scvi_batch_key", None) or "",
        "resolutions": [float(r) for r in cfg.resolutions],
        "report_resolution": float(report_resolution(cfg)),
    }


def scvi_embedding(adata: ad.AnnData, cfg: AnalysisConfig) -> str:
    """Train scVI on the raw counts and store its latent space in ``obsm["X_scVI"]``. Returns that key.

    The batch column is only used when it has more than one value; with a single sample scVI still
    gives a denoised embedding, just without anything to correct.
    """
    try:
        import scvi
    except ImportError as err:
        raise RuntimeError(
            "analysis.embedding is 'scvi' but scvi-tools is not installed: pip install 'prospatial[scvi]'"
        ) from err
    from prospatial.device import lightning_accelerator, torch_device

    s = cfg.scvi
    batch_key = s.batch_key
    if batch_key is not None and batch_key not in adata.obs.columns:
        raise ValueError(
            f"analysis.scvi.batch_key '{batch_key}' is not a column of the cells; "
            f"choose 'sample' or a metadata column ({sorted(adata.obs.columns)})"
        )
    if batch_key is not None and adata.obs[batch_key].nunique() < 2:
        log.warning("scVI: '%s' has a single value, so there is no batch effect to correct", batch_key)
        batch_key = None

    scvi.settings.seed = cfg.seed
    # A copy: scvi-tools registers itself in the object it is given.
    work = ad.AnnData(X=adata.layers["counts"].copy(), obs=adata.obs[[batch_key] if batch_key else []].copy())
    if batch_key is not None:
        work.obs[batch_key] = work.obs[batch_key].astype(str).astype("category")
    scvi.model.SCVI.setup_anndata(work, batch_key=batch_key)
    model = scvi.model.SCVI(work, n_latent=s.n_latent, n_layers=s.n_layers, gene_likelihood=s.gene_likelihood)
    accelerator = lightning_accelerator(torch_device(s.accelerator))
    model.train(max_epochs=s.max_epochs, accelerator=accelerator, early_stopping=True)
    adata.obsm["X_scVI"] = model.get_latent_representation().astype(np.float32)
    adata.uns["_scvi_batch_key"] = batch_key
    log.info("scVI: %d latent dimensions, batch key %s, trained on %s", s.n_latent, batch_key, accelerator)
    return "X_scVI"


def cluster_key(resolution: float) -> str:
    return f"leiden_{resolution:g}"


def report_resolution(cfg: AnalysisConfig) -> float:
    if cfg.report_resolution is not None:
        if cfg.report_resolution not in cfg.resolutions:
            raise ValueError("analysis.report_resolution must be one of analysis.resolutions")
        return cfg.report_resolution
    return sorted(cfg.resolutions)[len(cfg.resolutions) // 2]


def rank_groups(adata: ad.AnnData, key: str, n_markers: int) -> pd.DataFrame:
    """Wilcoxon markers of every group of ``obs[key]`` on the measured, log-normalised counts.

    Columns: ``group``, ``rank``, ``gene``, ``score``, ``logfoldchanges``, ``pvals_adj``. Empty when
    fewer than two groups have at least two cells.
    """
    cols = ["group", "rank", "gene", "score", "logfoldchanges", "pvals_adj"]
    sizes = adata.obs[key].value_counts()
    groups = [g for g in sizes.index if sizes[g] >= 2]
    if len(groups) < 2:
        return pd.DataFrame(columns=cols)
    rank_key = f"rank_{key}"
    sc.tl.rank_genes_groups(
        adata,
        groupby=key,
        groups=groups,
        method="wilcoxon",
        layer="log1p_norm",
        use_raw=False,
        key_added=rank_key,
    )
    df = sc.get.rank_genes_groups_df(adata, group=None, key=rank_key)
    del adata.uns[rank_key]
    if "group" not in df.columns:
        df["group"] = groups[0]
    df = df.rename(columns={"names": "gene", "scores": "score"})
    df["rank"] = df.groupby("group", observed=True).cumcount() + 1
    return df.loc[df["rank"] <= n_markers, cols].reset_index(drop=True)


def find_markers(adata: ad.AnnData, cfg: AnalysisConfig) -> pd.DataFrame:
    """Cluster markers for every resolution."""
    frames = []
    for res in cfg.resolutions:
        df = rank_groups(adata, cluster_key(res), cfg.n_markers).rename(columns={"group": "cluster"})
        df.insert(0, "resolution", res)
        frames.append(df)
    return pd.concat(frames, ignore_index=True)


def cell_type_summary(adata: ad.AnnData, markers: pd.DataFrame) -> pd.DataFrame:
    """One row per transferred cell type: how many cells, how confident, and basic QC of those cells.

    ``markers`` is the output of :func:`rank_groups` for ``obs["cellpin_annotation"]``. Cells whose
    label was not confident enough are in the row ``Unknown``.
    """
    obs = adata.obs
    labels = obs[ANNOTATION].astype(str)
    grouped = obs.groupby(labels, observed=True)
    summary = pd.DataFrame(
        {
            "cells": grouped.size(),
            "percent_of_cells": 100 * grouped.size() / len(obs),
            "median_certainty": grouped[CERTAINTY].median() if CERTAINTY in obs else np.nan,
            "median_transcripts": grouped["total_counts"].median(),
            "median_genes": grouped["n_genes"].median(),
            "median_area_um2": grouped["cell_area"].median() if "cell_area" in obs else np.nan,
        }
    )
    top = markers[markers["rank"] <= 5].groupby("group", observed=True)["gene"].agg(", ".join)
    summary["top_markers"] = top.reindex(summary.index).fillna("")
    if obs["sample"].nunique() > 1:
        per_sample = pd.crosstab(labels, obs["sample"].astype(str)).add_prefix("cells_")
        summary = summary.join(per_sample)
    summary = summary.sort_values("cells", ascending=False)
    # Unknown last: it is not a cell type.
    order = [i for i in summary.index if i != UNKNOWN] + [i for i in summary.index if i == UNKNOWN]
    return summary.loc[order].rename_axis("cell_type").reset_index()


def run_analysis(
    qc_files: list[str | Path],
    samples: pd.DataFrame,
    cfg: AnalysisConfig,
    out_h5ad: str | Path,
    out_markers: str | Path,
    cellpin_files: list | None = None,
    out_cell_types: str | Path | None = None,
    out_cell_type_markers: str | Path | None = None,
) -> ad.AnnData:
    """Merge, normalise, embed, cluster and find markers; write the tables and the clustered cells.

    When cellpin transferred cell-type labels, also write a per-cell-type summary and its markers.
    """
    adata = merge_samples(qc_files, samples, cellpin_files)
    used = normalize(adata, cfg.normalization, cfg.target_sum)
    embed_and_cluster(adata, cfg)
    adata.uns["prospatial"]["normalization"] = used
    markers = find_markers(adata, cfg)
    Path(out_markers).parent.mkdir(parents=True, exist_ok=True)
    markers.to_csv(out_markers, index=False)
    for stale in (out_cell_types, out_cell_type_markers):
        if stale is not None:
            Path(stale).unlink(missing_ok=True)  # from an earlier run that had labels
    if ANNOTATION in adata.obs and out_cell_types is not None:
        type_markers = rank_groups(adata, ANNOTATION, cfg.n_markers).rename(columns={"group": "cell_type"})
        type_markers.to_csv(out_cell_type_markers, index=False)
        summary = cell_type_summary(adata, type_markers.rename(columns={"cell_type": "group"}))
        summary.to_csv(out_cell_types, index=False)
    io.write_h5ad(adata, out_h5ad)
    log.info(
        "analysis: %d cells, %d genes, embedding %s",
        adata.n_obs,
        adata.n_vars,
        adata.uns["prospatial"]["use_rep"],
    )
    return adata
