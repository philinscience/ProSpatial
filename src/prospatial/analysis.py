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

CELLPIN_OBS = ["cellpin_annotation", "cellpin_annotation_certainty"]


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
    if "X_cellpin" in adata.obsm:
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
        "resolutions": [float(r) for r in cfg.resolutions],
        "report_resolution": float(report_resolution(cfg)),
    }


def cluster_key(resolution: float) -> str:
    return f"leiden_{resolution:g}"


def report_resolution(cfg: AnalysisConfig) -> float:
    if cfg.report_resolution is not None:
        if cfg.report_resolution not in cfg.resolutions:
            raise ValueError("analysis.report_resolution must be one of analysis.resolutions")
        return cfg.report_resolution
    return sorted(cfg.resolutions)[len(cfg.resolutions) // 2]


def find_markers(adata: ad.AnnData, cfg: AnalysisConfig) -> pd.DataFrame:
    """Wilcoxon markers on the measured, log-normalised counts for every resolution."""
    frames = []
    for res in cfg.resolutions:
        key = cluster_key(res)
        sizes = adata.obs[key].value_counts()
        groups = [g for g in sizes.index if sizes[g] >= 2]
        if len(groups) < 2:
            continue
        sc.tl.rank_genes_groups(
            adata,
            groupby=key,
            groups=groups,
            method="wilcoxon",
            layer="log1p_norm",
            use_raw=False,
            key_added=f"rank_{key}",
        )
        df = sc.get.rank_genes_groups_df(adata, group=None, key=f"rank_{key}")
        if "group" not in df.columns:
            df["group"] = groups[0]
        df = df.rename(columns={"group": "cluster", "names": "gene", "scores": "score"})
        df["rank"] = df.groupby("cluster", observed=True).cumcount() + 1
        df = df[df["rank"] <= cfg.n_markers]
        df.insert(0, "resolution", res)
        frames.append(df)
        del adata.uns[f"rank_{key}"]
    cols = ["resolution", "cluster", "rank", "gene", "score", "logfoldchanges", "pvals_adj"]
    if not frames:
        return pd.DataFrame(columns=cols)
    return pd.concat(frames, ignore_index=True)[cols]


def run_analysis(
    qc_files: list[str | Path],
    samples: pd.DataFrame,
    cfg: AnalysisConfig,
    out_h5ad: str | Path,
    out_markers: str | Path,
    cellpin_files: list | None = None,
) -> ad.AnnData:
    adata = merge_samples(qc_files, samples, cellpin_files)
    used = normalize(adata, cfg.normalization, cfg.target_sum)
    embed_and_cluster(adata, cfg)
    adata.uns["prospatial"]["normalization"] = used
    markers = find_markers(adata, cfg)
    Path(out_markers).parent.mkdir(parents=True, exist_ok=True)
    markers.to_csv(out_markers, index=False)
    io.write_h5ad(adata, out_h5ad)
    log.info(
        "analysis: %d cells, %d genes, embedding %s",
        adata.n_obs,
        adata.n_vars,
        adata.uns["prospatial"]["use_rep"],
    )
    return adata
