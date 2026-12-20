"""The two files that make a results folder self-explanatory: ``summary.csv`` and ``README.md``."""

from __future__ import annotations

from pathlib import Path

import pandas as pd

from prospatial import __version__, io
from prospatial.config import Config
from prospatial.paths import Paths
from prospatial.samples import metadata_columns

# summary.csv column -> key in qc_metrics.json
SUMMARY_COLUMNS = {
    "cells": "n_cells",
    "cells_passing_qc": "n_cells_pass",
    "fraction_passing_qc": "fraction_cells_pass",
    "median_transcripts_per_cell": "median_counts",
    "median_genes_per_cell": "median_genes",
    "median_cell_area_um2": "median_cell_area",
    "control_probe_rate_per_feature": "control_probe_rate_per_feature",
    "control_codeword_rate_per_feature": "control_codeword_rate_per_feature",
    "fraction_transcripts_in_cells": "fraction_transcripts_assigned",
}


def summary_table(cfg: Config, samples: pd.DataFrame, paths: Paths) -> pd.DataFrame:
    """One row per sample and segmentation method: metadata, key QC numbers, warnings."""
    sheet = samples.set_index("sample")
    rows = []
    for method in cfg.segmentation.methods:
        for sample in samples["sample"]:
            metrics = io.read_json(paths.qc_json(sample, method))
            row = {"sample": sample, "method": method}
            row.update({col: sheet.loc[sample, col] for col in metadata_columns(samples)})
            row.update({col: metrics.get(key) for col, key in SUMMARY_COLUMNS.items()})
            row["warnings"] = "; ".join(metrics.get("warnings", []))
            rows.append(row)
    return pd.DataFrame(rows)


def write_summary(cfg: Config, samples: pd.DataFrame, paths: Paths) -> None:
    summary_table(cfg, samples, paths).to_csv(paths.summary, index=False)
    paths.guide.write_text(guide_text(cfg, samples, paths), encoding="utf-8")


def guide_text(cfg: Config, samples: pd.DataFrame, paths: Paths) -> str:
    """``README.md`` of a results folder: what each file is and how to open it."""
    methods = list(cfg.segmentation.methods)
    first_method, first_sample = methods[0], samples["sample"].iloc[0]

    def rel(path: Path) -> str:
        return str(path.relative_to(paths.root))

    lines = [
        f"# Results of `{cfg.run_id}`",
        "",
        f"Written by ProSpatial {__version__}: {len(samples)} sample(s), segmentation {', '.join(methods)}, "
        f"cellpin {'on' if cfg.cellpin.enabled else 'off'}.",
        "",
        "## Start here",
        "",
        "| File | What it is |",
        "|---|---|",
    ]
    lines += [
        f"| `{rel(paths.report(m))}` | The report for segmentation `{m}`. Open it in a browser. |"
        for m in methods
    ]
    lines += [
        f"| `{rel(paths.summary)}` | One row per sample and method: cell numbers, medians, control rates, warnings. |",
        "",
        "## Data, ready for analysis",
        "",
        "`<method>` is one of: " + ", ".join(f"`{m}`" for m in methods) + ".",
        "",
        "| File | What it is |",
        "|---|---|",
        "| `analysis/<method>/clustered.h5ad` | All samples together, cells that passed QC only. "
        "Raw counts, normalised values, UMAP, clusters and your metadata. **Use this for analysis.** |",
        "| `analysis/<method>/markers.csv` | Marker genes of every cluster. |",
        "| `samples/<sample>/<method>/cells_qc.h5ad` | Every cell of one sample, including those that "
        "failed QC, with the reason. Use this to revisit the QC thresholds. |",
        "| `samples/<sample>/<method>/qc_metrics.json` | Sample-level QC numbers, thresholds and warnings. |",
        "| `samples/<sample>/<method>/cells.h5ad` | The cell table before QC. |",
        "| `samples/<sample>/he/` | The H&E link of the sample and an overview picture, if an image was given. |",
    ]
    if cfg.cellpin.enabled:
        lines += [
            "| `samples/<sample>/<method>/cellpin.h5ad` | cellpin embedding, labels and (if enabled) imputed "
            "expression for the QC-passing cells. |",
            "| `analysis/<method>/cell_types.csv` | If the reference has cell-type labels: one row per cell "
            "type with cell numbers, certainty, QC medians and top markers. The label of every cell is in "
            "`obs['cellpin_annotation']` of `clustered.h5ad`. |",
            "| `analysis/<method>/cell_type_markers.csv` | Marker genes of every cell type, from the measured counts. |",
            "| `cellpin/` | The trained model and the prepared reference. |",
        ]
    if cfg.outputs.spatialdata:
        lines.append(
            "| `samples/<sample>/<method>/sdata.zarr` | Images, transcripts and cell outlines as SpatialData. |"
        )
    if cfg.outputs.explorer:
        lines.append(
            "| `samples/<sample>/<method>/explorer/` | Files for Xenium Explorer (re-segmented samples). |"
        )
    lines += [
        "",
        "## Inside the `.h5ad` files",
        "",
        "| Where | Content |",
        "|---|---|",
        "| `X` | Normalised, log-transformed expression in `clustered.h5ad`; raw counts in the per-sample files. |",
        "| `layers['counts']` | Raw transcript counts per cell and gene. Always untouched. |",
        "| `obs['sample']` and your metadata columns | Which sample a cell comes from, and what you wrote in the sample sheet. |",
        "| `obs['total_counts']`, `obs['n_genes']`, `obs['cell_area']` | Transcripts, detected genes and area (µm²) of the cell. |",
        "| `obs['qc_pass']`, `obs['qc_fail_reason']` | Whether the cell passed QC, and the first rule it failed. |",
        "| `obs['leiden_<resolution>']` | Cluster of the cell at each resolution. |",
        "| `obs['*_counts']` | Counts of control probes and codewords in the cell (not part of `X`). |",
        "| `obsm['spatial']` | Position of the cell on the slide, in microns. |",
        "| `obsm['X_umap']` | UMAP coordinates. |",
        "",
        "```python",
        "import anndata as ad",
        f'adata = ad.read_h5ad("{rel(paths.analysis(first_method))}")',
        f'all_cells = ad.read_h5ad("{rel(paths.qc(first_sample, first_method))}")  # includes QC failures',
        "```",
        "",
        "## Housekeeping",
        "",
        "| File | What it is |",
        "|---|---|",
        f"| `{rel(paths.config)}` | Every setting this run used, including defaults. |",
        f"| `{rel(paths.samples)}` | The samples and metadata this run used. |",
        "| `logs/` | One log per step and sample. Look here first when a step fails. |",
        "",
    ]
    return "\n".join(lines)
