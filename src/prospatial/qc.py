"""Step 2: quality control.

Cells are flagged, never silently removed: the QC table keeps every cell with ``qc_pass`` and
``qc_fail_reason``. Downstream steps use the passing cells.

Cell filters
    fixed floors (``min_counts``, ``min_genes``), a ceiling on the share of control counts, optional
    area limits, and per-sample adaptive outlier detection (median +/- n MADs on the log scale) for low
    counts, low gene numbers and extreme cell areas.

Sample metrics
    control-probe and control-codeword rates, both raw and per feature (the latter estimates the false
    discovery rate), transcript Q-scores, share of transcripts assigned to cells, and medians.
    Thresholds in ``qc.warn`` turn metrics into warnings; they never remove data.
"""

from __future__ import annotations

import logging
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

from prospatial import io
from prospatial.config import QCConfig

log = logging.getLogger(__name__)

CONTROL_CATEGORIES = list(io.CONTROL_CATEGORIES)


def mad_bounds(values: np.ndarray, nmads: float) -> tuple[float, float]:
    """Median +/- nmads * MAD (scaled to be comparable with a standard deviation)."""
    values = np.asarray(values, dtype=float)
    values = values[np.isfinite(values)]
    if values.size == 0:
        return -np.inf, np.inf
    median = np.median(values)
    mad = 1.4826 * np.median(np.abs(values - median))
    if mad == 0:
        return -np.inf, np.inf
    return median - nmads * mad, median + nmads * mad


def flag_cells(adata: ad.AnnData, cfg: QCConfig) -> dict:
    """Add QC columns to ``adata.obs`` in place. Returns the thresholds that were applied."""
    obs = adata.obs
    control = np.zeros(adata.n_obs, dtype=float)
    for cat in CONTROL_CATEGORIES:
        col = f"{cat}_counts"
        if col in obs.columns:
            control += obs[col].to_numpy(dtype=float)
    all_counts = obs["total_counts"].to_numpy(dtype=float) + control
    obs["control_counts"] = control.astype(np.int64)
    obs["control_fraction"] = np.divide(control, all_counts, out=np.zeros_like(control), where=all_counts > 0)

    has_area = "cell_area" in obs.columns and obs["cell_area"].notna().any()
    if has_area:
        area = obs["cell_area"].to_numpy(dtype=float)
        obs["counts_per_um2"] = np.divide(
            obs["total_counts"].to_numpy(dtype=float), area, out=np.zeros_like(area), where=area > 0
        )
        if "nucleus_area" in obs.columns:
            obs["nucleus_ratio"] = np.divide(
                obs["nucleus_area"].to_numpy(dtype=float),
                area,
                out=np.full_like(area, np.nan),
                where=area > 0,
            )

    fails: dict[str, np.ndarray] = {
        "low_counts": obs["total_counts"].to_numpy() < cfg.min_counts,
        "low_genes": obs["n_genes"].to_numpy() < cfg.min_genes,
        "high_control": obs["control_fraction"].to_numpy() > cfg.max_control_fraction,
    }
    thresholds: dict = {
        "min_counts": cfg.min_counts,
        "min_genes": cfg.min_genes,
        "max_control_fraction": cfg.max_control_fraction,
    }
    if has_area:
        if cfg.min_area is not None:
            fails["small_area"] = area < cfg.min_area
            thresholds["min_area"] = cfg.min_area
        if cfg.max_area is not None:
            fails["large_area"] = area > cfg.max_area
            thresholds["max_area"] = cfg.max_area

    if cfg.mad.enabled:
        # Bounds are estimated on cells above the fixed floors, so empty cells do not drag them down.
        base = ~(fails["low_counts"] | fails["low_genes"])
        if base.sum() >= 50:
            n = cfg.mad.nmads
            log_counts = np.log1p(obs["total_counts"].to_numpy(dtype=float))
            log_genes = np.log1p(obs["n_genes"].to_numpy(dtype=float))
            lo_c, _ = mad_bounds(log_counts[base], n)
            lo_g, _ = mad_bounds(log_genes[base], n)
            fails["low_counts_outlier"] = log_counts < lo_c
            fails["low_genes_outlier"] = log_genes < lo_g
            thresholds["mad_min_counts"] = float(np.expm1(lo_c)) if np.isfinite(lo_c) else None
            thresholds["mad_min_genes"] = float(np.expm1(lo_g)) if np.isfinite(lo_g) else None
            if has_area:
                log_area = np.log(np.clip(area, 1e-9, None))
                lo_a, hi_a = mad_bounds(log_area[base], n)
                fails["area_outlier"] = (log_area < lo_a) | (log_area > hi_a)
                thresholds["mad_min_area"] = float(np.exp(lo_a)) if np.isfinite(lo_a) else None
                thresholds["mad_max_area"] = float(np.exp(hi_a)) if np.isfinite(hi_a) else None
        else:
            log.warning("too few cells above the fixed floors for adaptive thresholds; skipped")

    failed_any = np.zeros(adata.n_obs, dtype=bool)
    reason = np.full(adata.n_obs, "", dtype=object)
    for name, mask in fails.items():
        mask = np.asarray(mask, dtype=bool)
        reason[mask & ~failed_any] = name  # first failing rule, in order of the checks above
        failed_any |= mask
    reason[~failed_any] = "pass"
    obs["qc_pass"] = ~failed_any
    obs["qc_fail_reason"] = pd.Categorical(reason)
    thresholds["n_failed_by_rule"] = {name: int(np.asarray(m).sum()) for name, m in fails.items()}
    return thresholds


def transcript_stats(xenium_dir: str | Path, qv_threshold: int = 20, max_row_groups: int = 12) -> dict:
    """Q-score statistics from ``transcripts.parquet``, estimated on evenly spaced row groups."""
    import pyarrow.parquet as pq

    file = Path(xenium_dir) / "transcripts.parquet"
    if not file.exists():
        return {}
    pf = pq.ParquetFile(file)
    names = set(pf.schema_arrow.names)
    if "qv" not in names:
        return {"n_transcripts": pf.metadata.num_rows}
    n_groups = pf.metadata.num_row_groups
    groups = np.unique(np.linspace(0, n_groups - 1, min(n_groups, max_row_groups)).round().astype(int))
    columns = ["qv"] + [c for c in ("cell_id",) if c in names]
    table = pf.read_row_groups(groups.tolist(), columns=columns)
    qv = table.column("qv").to_numpy()
    out = {
        "n_transcripts": int(pf.metadata.num_rows),
        "sampled_transcripts": int(len(qv)),
        "qv_threshold": qv_threshold,
        "fraction_q20": float((qv >= qv_threshold).mean()) if len(qv) else None,
        "median_qv": float(np.median(qv)) if len(qv) else None,
    }
    counts, edges = np.histogram(qv, bins=np.arange(0, 42, 2))
    out["qv_hist"] = {"edges": edges.tolist(), "counts": counts.tolist()}
    out["estimated_q20_transcripts"] = (
        int(out["fraction_q20"] * out["n_transcripts"]) if out["fraction_q20"] is not None else None
    )
    return out


def sample_metrics(adata: ad.AnnData, thresholds: dict, transcripts: dict, instrument: dict) -> dict:
    """Sample-level metrics. ``adata`` must already carry the QC flags."""
    obs = adata.obs
    n_features = dict(adata.uns["prospatial"]["n_features"])
    gene_counts = float(obs["total_counts"].sum())
    totals = {
        cat: float(obs.get(f"{cat}_counts", pd.Series(0, index=obs.index)).sum())
        for cat in CONTROL_CATEGORIES
    }
    all_counts = gene_counts + sum(totals.values())
    passing = obs["qc_pass"].to_numpy()

    metrics: dict = {
        "sample": adata.uns["prospatial"]["sample"],
        "method": adata.uns["prospatial"]["method"],
        "n_cells": int(adata.n_obs),
        "n_cells_pass": int(passing.sum()),
        "fraction_cells_pass": float(passing.mean()) if adata.n_obs else 0.0,
        "n_genes_panel": int(adata.n_vars),
        "median_counts": float(obs["total_counts"].median()),
        "median_genes": float(obs["n_genes"].median()),
        "median_counts_pass": float(obs.loc[passing, "total_counts"].median()) if passing.any() else 0.0,
        "median_genes_pass": float(obs.loc[passing, "n_genes"].median()) if passing.any() else 0.0,
        "total_gene_counts": gene_counts,
        "fail_reasons": {str(k): int(v) for k, v in obs["qc_fail_reason"].value_counts().items()},
        "thresholds": thresholds,
        "n_features": n_features,
    }
    if "cell_area" in obs.columns:
        metrics["median_cell_area"] = float(obs["cell_area"].median())
    if "nucleus_ratio" in obs.columns:
        metrics["median_nucleus_ratio"] = float(obs["nucleus_ratio"].median())
    if "segmentation_method" in obs.columns:
        share = obs["segmentation_method"].astype(str).value_counts(normalize=True)
        metrics["cell_segmentation_source"] = {str(k): float(v) for k, v in share.items()}

    per_gene_feature = gene_counts / n_features["gene"] if n_features.get("gene") else np.nan
    for cat in CONTROL_CATEGORIES:
        metrics[f"{cat}_rate"] = totals[cat] / all_counts if all_counts else 0.0
        n = n_features.get(cat, 0)
        # Counts per control feature relative to counts per gene feature: an estimate of the
        # false discovery rate that does not depend on how many controls the panel carries.
        metrics[f"{cat}_rate_per_feature"] = (
            (totals[cat] / n) / per_gene_feature
            if n and per_gene_feature and np.isfinite(per_gene_feature)
            else None
        )

    if transcripts:
        metrics["transcripts"] = transcripts
        q20 = transcripts.get("estimated_q20_transcripts")
        if q20:
            metrics["fraction_transcripts_assigned"] = min(1.0, all_counts / q20)
    if instrument:
        keep = [
            "panel_name",
            "fraction_transcripts_decoded_q20",
            "fraction_transcripts_assigned",
            "adjusted_negative_control_probe_rate",
            "adjusted_negative_control_codeword_rate",
            "median_transcripts_per_cell",
            "median_genes_per_cell",
            "num_cells_detected",
            "decoded_transcripts_per_100um2",
            "stain_definition",
        ]
        metrics["instrument"] = {k: instrument[k] for k in keep if instrument.get(k) is not None}
        # For the instrument's own segmentation its exact figure beats our estimate from sampled transcripts.
        if metrics["method"] == "10x" and instrument.get("fraction_transcripts_assigned") is not None:
            metrics["fraction_transcripts_assigned"] = float(instrument["fraction_transcripts_assigned"])
    return metrics


def sample_warnings(metrics: dict, cfg: QCConfig) -> list[str]:
    w = cfg.warn
    out = []

    def check(value, limit, kind, text):
        if value is None:
            return
        if (kind == "min" and value < limit) or (kind == "max" and value > limit):
            out.append(f"{text}: {value:.3g} ({'below' if kind == 'min' else 'above'} {limit:g})")

    check(metrics.get("median_counts"), w.min_median_counts, "min", "Median transcripts per cell")
    check(metrics.get("median_genes"), w.min_median_genes, "min", "Median genes per cell")
    check(
        metrics.get("control_probe_rate_per_feature"),
        w.max_control_probe_rate,
        "max",
        "Negative control probe rate",
    )
    check(
        metrics.get("control_codeword_rate_per_feature"),
        w.max_control_codeword_rate,
        "max",
        "Negative control codeword rate",
    )
    check(
        (metrics.get("transcripts") or {}).get("fraction_q20"),
        w.min_fraction_q20,
        "min",
        "Share of transcripts at Q20 or better",
    )
    check(
        metrics.get("fraction_transcripts_assigned"),
        w.min_fraction_assigned,
        "min",
        "Share of transcripts assigned to cells",
    )
    check(
        metrics.get("fraction_cells_pass"), w.min_fraction_cells_passing, "min", "Share of cells passing QC"
    )
    return out


def run_qc(
    in_h5ad: str | Path,
    out_h5ad: str | Path,
    out_json: str | Path,
    cfg: QCConfig,
    qv_threshold: int = 20,
) -> dict:
    adata = ad.read_h5ad(in_h5ad)
    thresholds = flag_cells(adata, cfg)
    xenium_dir = adata.uns["prospatial"].get("xenium_dir")
    transcripts, instrument = {}, {}
    if xenium_dir and Path(xenium_dir).exists():
        if cfg.transcript_qv:
            transcripts = transcript_stats(xenium_dir, qv_threshold)
        instrument = io.read_metrics_summary(xenium_dir)
    metrics = sample_metrics(adata, thresholds, transcripts, instrument)
    metrics["warnings"] = sample_warnings(metrics, cfg)
    for message in metrics["warnings"]:
        log.warning("%s: %s", metrics["sample"], message)
    io.write_h5ad(adata, out_h5ad)
    io.write_json(metrics, out_json)
    log.info(
        "%s: %d of %d cells pass QC (%.1f%%)",
        metrics["sample"],
        metrics["n_cells_pass"],
        metrics["n_cells"],
        100 * metrics["fraction_cells_pass"],
    )
    return metrics
