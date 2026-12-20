"""The HTML page of the segmentation comparison (see :mod:`prospatial.compare`)."""

from __future__ import annotations

from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from jinja2 import Environment, PackageLoader, select_autoescape

from prospatial.compare import EDGE_MARGIN, IOU_MATCH
from prospatial.report import plots
from prospatial.report import segmentation_plots as sp
from prospatial.report.build import fmt, versions
from prospatial.roi import Roi

# column -> (table heading, panel title, digits)
METRICS = {
    "cells": ("Cells", "Cells", 0),
    "median_transcripts": ("Median transcripts / cell", "Median transcripts per cell", 0),
    "median_genes": ("Median genes / cell", "Median genes per cell", 0),
    "median_area_um2": ("Median area (µm²)", "Median cell area (µm²)", 1),
    "transcripts_assigned_pct": ("Transcripts in cells", "Transcripts in cells (%)", 1),
    "negative_control_pct": ("Negative controls", "Negative controls (% of counts)", 3),
    "runtime_s": ("Runtime", "Runtime (s)", 0),
}
PERCENT = {"transcripts_assigned_pct", "negative_control_pct"}


def write_report(
    out_dir: Path,
    sample: str,
    cfg,
    roi,
    results: list,
    metrics: pd.DataFrame,
    agreement: pd.DataFrame,
    image: np.ndarray,
    extent: Roi,
    transcripts: np.ndarray,
    zoom: Roi,
    n_transcripts: int,
) -> Path:
    """Draw the figures (also saved as PNG under ``figures/``) and write ``comparison.html``."""
    done = [r for r in results if r.ok]
    boundaries = {r.method: r.boundaries for r in done}
    figures = {
        "overview": sp.outlines(image, extent, boundaries, roi),
        "closeup": sp.outlines(
            image, extent, boundaries, zoom, transcripts[zoom.contains(transcripts)], linewidth=1.3
        ),
        "metrics": sp.metric_bars(metrics, {c: title for c, (_, title, _) in METRICS.items()}),
        "distributions": sp.distributions({r.method: r.cells.obs for r in done}),
    }
    if len(done) > 1:
        figures["agreement"] = sp.agreement_heatmap(agreement)

    figure_dir = out_dir / "figures"
    figure_dir.mkdir(parents=True, exist_ok=True)
    encoded = {}
    for name, fig in figures.items():
        fig.savefig(figure_dir / f"{name}.png")
        encoded[name] = plots.to_png(fig)

    env = Environment(
        loader=PackageLoader("prospatial.report", "."), autoescape=select_autoescape(["html", "j2"])
    )
    html = env.get_template("compare.html.j2").render(
        sample=sample,
        generated=datetime.now().strftime("%Y-%m-%d %H:%M"),
        roi=roi,
        zoom_size=zoom.width,
        edge_margin=EDGE_MARGIN,
        iou_match=IOU_MATCH,
        tiles=[
            {"label": "Region", "value": f"{roi.width:.0f} × {roi.height:.0f} µm"},
            {"label": "Usable transcripts in region", "value": fmt(n_transcripts)},
            {"label": "Methods compared", "value": str(len(done))},
        ],
        header=["Method", *[heading for heading, _, _ in METRICS.values()]],
        rows=[_row(row) for row in metrics.to_dict("records")],
        skipped=[{"method": sp.METHOD_LABELS[r.method], "error": r.error} for r in results if not r.ok],
        figures=encoded,
        files=[r.method for r in done],
        settings_yaml=yaml.safe_dump(cfg.segmentation.model_dump(mode="json"), sort_keys=False),
        versions=versions(),
    )
    out_html = out_dir / "comparison.html"
    out_html.write_text(html, encoding="utf-8")
    return out_html


def _row(record: dict) -> list[str]:
    cells = [sp.METHOD_LABELS[record["method"]]]
    for column, (_, _, digits) in METRICS.items():
        value = record[column]
        if column == "runtime_s":
            cells.append("shipped with the data" if pd.isna(value) else f"{value:,.0f} s")
        elif column in PERCENT:
            cells.append(fmt(value / 100 if pd.notna(value) else None, digits, pct=True))
        else:
            cells.append(fmt(None if pd.isna(value) else value, digits))
    return cells
