"""Optional step: cellpin embedding, denoising/imputation and label transfer.

Off unless ``cellpin.enabled`` is true, and it needs a single-cell reference of the same tissue and
species. The model is trained once per run on the reference and applied to every sample, so all samples
share one embedding space.

Imputed values are model estimates, not measurements. The measured counts stay untouched in
``layers['counts']``; imputed values live in their own layers.
"""

from __future__ import annotations

import logging
from pathlib import Path

import anndata as ad
import numpy as np
import scanpy as sc
import scipy.sparse as sp

from prospatial import analysis, io
from prospatial.config import AnalysisConfig, CellpinConfig
from prospatial.device import lightning_accelerator, torch_device

log = logging.getLogger(__name__)

LAYER = "counts"
MIN_REFERENCE_CELLS = 20_000


# Usual names of a cell-type column, most specific first (compared without case).
LABEL_CANDIDATES = (
    "cell_type",
    "celltype",
    "cell_types",
    "cell_type_fine",
    "annotation",
    "cell_annotation",
    "cell_ontology_class",
    "cell_label",
    "labels",
    "label",
)


def _require_cellpin():
    try:
        import cellpin
        import torch
    except ImportError as err:  # pragma: no cover - depends on the installed extras
        raise RuntimeError("cellpin is enabled but not installed: pip install 'prospatial[cellpin]'") from err
    return cellpin, torch


def _is_integer(matrix) -> bool:
    data = matrix.data if sp.issparse(matrix) else np.asarray(matrix)
    data = data.ravel()[:200_000]
    return bool(data.size == 0 or (np.all(data >= 0) and np.allclose(data, np.round(data))))


def resolve_label_key(setting: str | None, columns: list[str]) -> str | None:
    """The reference column holding cell-type labels: as configured, or found by its name for ``"auto"``."""
    if setting != "auto":
        return setting
    by_lower_name = {c.lower(): c for c in reversed(columns)}
    for candidate in LABEL_CANDIDATES:
        if candidate in by_lower_name:
            log.info("cellpin: using reference column '%s' as cell-type labels", by_lower_name[candidate])
            return by_lower_name[candidate]
    log.info("cellpin: the reference has no column named like a cell-type annotation; no labels transferred")
    return None


def prepare_reference(cfg: CellpinConfig, panel_genes: list[str]) -> tuple[ad.AnnData, dict]:
    """Load the reference and reduce it to panel genes plus batch-aware highly variable genes."""
    ref = ad.read_h5ad(cfg.reference)
    if cfg.gene_symbols is not None:
        if cfg.gene_symbols not in ref.var.columns:
            raise ValueError(f"cellpin.gene_symbols: column '{cfg.gene_symbols}' not in the reference var")
        ref.var_names = ref.var[cfg.gene_symbols].astype(str)
    ref.var_names_make_unique()

    if cfg.counts_layer is None:
        counts = ref.X
    elif cfg.counts_layer in ref.layers:
        counts = ref.layers[cfg.counts_layer]
    else:
        raise ValueError(
            f"cellpin.counts_layer '{cfg.counts_layer}' not found in the reference "
            f"(layers: {list(ref.layers)}); set it to null if .X holds raw counts"
        )
    if not _is_integer(counts):
        raise ValueError("the cellpin reference must provide raw integer counts (check cellpin.counts_layer)")
    label_key = resolve_label_key(cfg.label_key, list(ref.obs.columns))
    for key, name in ((cfg.batch_key, "batch_key"), (label_key, "label_key")):
        if key is not None and key not in ref.obs.columns:
            raise ValueError(f"cellpin.{name} '{key}' not found in the reference obs")

    keep_obs = [k for k in (cfg.batch_key, label_key) if k is not None]
    ref = ad.AnnData(
        X=sp.csr_matrix(counts).astype(np.float32), obs=ref.obs[keep_obs].copy(), var=ref.var[[]].copy()
    )
    if label_key is not None:
        ref = ref[ref.obs[label_key].notna()].copy()
        ref.obs[label_key] = ref.obs[label_key].astype(str)
        sizes = ref.obs[label_key].value_counts()
        rare = sizes[sizes < 2].index
        if len(rare):
            log.warning("dropping reference labels with a single cell: %s", list(rare))
            ref = ref[~ref.obs[label_key].isin(rare)].copy()
    if cfg.max_reference_cells is not None and ref.n_obs > cfg.max_reference_cells:
        sc.pp.subsample(ref, n_obs=cfg.max_reference_cells, random_state=cfg.seed)

    panel = [g for g in panel_genes if g in set(ref.var_names)]
    overlap = len(panel) / len(panel_genes)
    if len(panel) < 10:
        raise ValueError(
            f"only {len(panel)} of {len(panel_genes)} panel genes are in the reference: gene identifiers "
            "probably differ (symbols vs Ensembl ids, species). See cellpin.gene_symbols."
        )
    if overlap < 0.8:
        log.warning("only %.0f%% of the panel genes are in the reference", 100 * overlap)
    if ref.n_obs < MIN_REFERENCE_CELLS:
        log.warning(
            "the reference has %d cells; cellpin recommends at least %d", ref.n_obs, MIN_REFERENCE_CELLS
        )

    hvgs: set[str] = set()
    if cfg.n_hvg > 0 and ref.n_vars > len(panel):
        tmp = ref.copy()
        sc.pp.filter_genes(tmp, min_cells=1)
        sc.pp.normalize_total(tmp, target_sum=1e4)
        sc.pp.log1p(tmp)
        batch_key = cfg.batch_key
        if batch_key is not None and tmp.obs[batch_key].value_counts().min() < 50:
            batch_key = None  # tiny batches make per-batch variance estimates unstable
        sc.pp.highly_variable_genes(tmp, n_top_genes=min(cfg.n_hvg, tmp.n_vars), batch_key=batch_key)
        hvgs = set(tmp.var_names[tmp.var["highly_variable"]])
    keep = ref.var_names.isin(set(panel) | hvgs)
    ref = ref[:, keep].copy()
    ref.layers[LAYER] = ref.X.copy()
    info = {
        "reference": str(cfg.reference),
        "n_reference_cells": int(ref.n_obs),
        "n_reference_genes": int(ref.n_vars),
        "n_panel_genes": len(panel_genes),
        "n_panel_genes_in_reference": len(panel),
        "panel_genes": list(panel_genes),
        "label_key": label_key,
    }
    # Stored with the reference, so applying the model uses the same column that training found.
    ref.uns["prospatial"] = {"label_key": label_key or ""}
    return ref, info


def _spatial_input(qc_file: str | Path, analysis_cfg: AnalysisConfig) -> ad.AnnData:
    """QC-passing cells with raw counts in ``layers['counts']`` and a measured normalised layer."""
    adata = ad.read_h5ad(qc_file)
    adata = adata[adata.obs["qc_pass"].to_numpy()].copy()
    if adata.n_obs == 0:
        raise ValueError(f"{qc_file}: no cell passed QC")
    analysis.normalize(adata, analysis_cfg.normalization, analysis_cfg.target_sum)
    adata.X = adata.layers[LAYER].copy()
    return adata


def train(
    cfg: CellpinConfig,
    analysis_cfg: AnalysisConfig,
    qc_files: list[str | Path],
    out_model: str | Path,
    out_reference: str | Path,
    out_json: str | Path,
) -> dict:
    """Train one model for the run and store it together with the prepared, embedded reference."""
    cellpin, torch = _require_cellpin()
    from torch.utils.data import DataLoader

    panels = []
    for file in qc_files:
        a = ad.read_h5ad(file, backed="r")
        panels.append(list(a.var_names))
        a.file.close()
    if any(set(p) != set(panels[0]) for p in panels):
        raise ValueError(
            "cellpin needs one gene panel for all samples of a run; run samples with different panels separately"
        )

    ref, info = prepare_reference(cfg, panels[0])
    spatial = _spatial_input(qc_files[0], analysis_cfg)
    sc_dataset, _ = cellpin.pp.setup_data(ref, spatial, layer=LAYER, batch_key=cfg.batch_key)

    batch_size = cfg.batch_size or (512 if ref.n_obs > 30_000 else 256)
    batch_size = int(min(batch_size, max(2, ref.n_obs // 4)))
    device = torch_device(cfg.accelerator)
    work_dir = Path(out_model).parent / "training"
    trainer_kwargs = {"accelerator": lightning_accelerator(device), "seed": cfg.seed}
    if device == "cpu":
        trainer_kwargs["precision"] = "32-true"
    model = cellpin.CellPin(sc_dataset, config=dict(cfg.model_config_overrides) or None)
    model.fit(
        sc_dataset,
        pretrain_epochs=cfg.pretrain_epochs,
        train_epochs=cfg.train_epochs,
        batch_size=batch_size,
        output_dir=str(work_dir),
        **trainer_kwargs,
    )

    model.to(device)
    with torch.no_grad():
        loader = DataLoader(sc_dataset, batch_size=1024, shuffle=False)
        ref.obsm["X_cellpin"] = np.asarray(model.get_cell_embedding(loader), dtype=np.float32)
    Path(out_model).parent.mkdir(parents=True, exist_ok=True)
    model.save(out_model)
    io.write_h5ad(ref, out_reference)
    info.update(
        batch_size=batch_size,
        device=device,
        pretrain_epochs=cfg.pretrain_epochs,
        train_epochs=cfg.train_epochs,
        cellpin_version=cellpin.__version__,
        batch_key=cfg.batch_key,
    )
    io.write_json(info, out_json)
    return info


def apply(
    cfg: CellpinConfig,
    analysis_cfg: AnalysisConfig,
    qc_file: str | Path,
    model_file: str | Path,
    reference_file: str | Path,
    out_h5ad: str | Path,
    out_json: str | Path,
) -> dict:
    """Embed (and, unless ``cellpin.impute`` is false, impute) one sample; transfer labels if configured."""
    cellpin, torch = _require_cellpin()
    from torch.utils.data import DataLoader

    ref = ad.read_h5ad(reference_file)
    spatial = _spatial_input(qc_file, analysis_cfg)
    sc_dataset, sp_dataset = cellpin.pp.setup_data(ref, spatial, layer=LAYER, batch_key=cfg.batch_key)
    model = cellpin.CellPin(sc_dataset, checkpoint=model_file)
    model.to(torch_device(cfg.accelerator))
    model.eval()
    loader = DataLoader(sp_dataset, batch_size=1024, shuffle=False)  # shuffle must stay off

    if cfg.impute:
        slim = ad.AnnData(
            X=spatial.layers[LAYER].copy(),
            obs=spatial.obs.copy(),
            var=spatial.var.copy(),
            obsm={"spatial": spatial.obsm["spatial"]},
            layers={LAYER: spatial.layers[LAYER], "log1p_norm": spatial.layers["log1p_norm"]},
        )
        area_key = "cell_area" if analysis_cfg.normalization == "area" and "cell_area" in slim.obs else None
        out = model.impute(
            loader,
            obs_adata=slim,
            return_norm=True,
            return_int=True,
            area_key=area_key,
            norm_target_sum=analysis_cfg.target_sum,
            nb_count_samples=20,
            nb_seed=cfg.seed,
            return_var=cfg.return_var,
        )
    else:
        with torch.no_grad():
            embedding = model.get_cell_embedding(loader)
        out = ad.AnnData(
            X=spatial.layers[LAYER].copy(),
            obs=spatial.obs.copy(),
            var=spatial.var.copy(),
            obsm={"spatial": spatial.obsm["spatial"], "X_cellpin": np.asarray(embedding, dtype=np.float32)},
            layers={LAYER: spatial.layers[LAYER], "log1p_norm": spatial.layers["log1p_norm"]},
        )
        out.var["is_measured"] = True

    info: dict = {
        "sample": str(spatial.obs["sample"].iloc[0]),
        "n_cells": int(out.n_obs),
        "imputed": cfg.impute,
    }
    label_key = ref.uns.get("prospatial", {}).get("label_key") or None
    if label_key is not None:
        accuracy, out = cellpin.tl.label_transfer(
            model, ref, label_key, out, conf_threshold=cfg.conf_threshold, sc_layer=LAYER, sp_layer=LAYER
        )
        labels = out.obs["cellpin_annotation"].astype(str)
        info.update(
            reference_holdout_accuracy=float(accuracy),
            fraction_unknown=float((labels == "Unknown").mean()),
            label_counts={str(k): int(v) for k, v in labels.value_counts().items()},
        )
    if cfg.impute:
        info["measured_vs_imputed_pearson"] = _measured_vs_imputed(out)
    io.write_h5ad(out, out_h5ad)
    io.write_json(info, out_json)
    return info


def _measured_vs_imputed(adata: ad.AnnData, max_cells: int = 50_000) -> dict:
    """Per-gene Pearson r between measured and imputed counts over the panel genes (a sanity check)."""
    measured = adata.var["is_measured"].to_numpy()
    idx = np.arange(adata.n_obs)
    if len(idx) > max_cells:
        idx = np.random.default_rng(0).choice(idx, max_cells, replace=False)
    a = np.asarray(adata.layers[LAYER][idx][:, measured].todense(), dtype=np.float32)
    b = np.asarray(adata.layers["imputed"][idx][:, measured].todense(), dtype=np.float32)
    a -= a.mean(axis=0)
    b -= b.mean(axis=0)
    denom = np.sqrt((a**2).sum(axis=0) * (b**2).sum(axis=0))
    r = np.divide((a * b).sum(axis=0), denom, out=np.full(a.shape[1], np.nan), where=denom > 0)
    return {
        "median": float(np.nanmedian(r)) if np.isfinite(r).any() else None,
        "n_genes": int(np.isfinite(r).sum()),
    }
