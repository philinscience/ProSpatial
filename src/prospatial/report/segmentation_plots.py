"""Figures for the head-to-head comparison of segmentation methods. Every function returns a Figure."""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.collections import LineCollection
from matplotlib.ticker import NullFormatter, ScalarFormatter

from prospatial.report.plots import GRID, INK2, SEQ, SERIES
from prospatial.roi import Roi

# One fixed colour per method, wherever it appears.
METHOD_COLORS = {
    "10x": SERIES[0],
    "cellpose_dapi": SERIES[1],
    "proseg": SERIES[2],
    "baysor": SERIES[3],
    "cellpose": SERIES[4],
}
METHOD_LABELS = {
    "10x": "10x (shipped)",
    "cellpose_dapi": "Cellpose DAPI",
    "cellpose": "Cellpose (your stains)",
    "proseg": "Proseg",
    "baysor": "Baysor",
}
SHORT_LABELS = {
    "10x": "10x",
    "cellpose_dapi": "Cellpose DAPI",
    "cellpose": "Cellpose",
    "proseg": "Proseg",
    "baysor": "Baysor",
}


def _rings(outlines_in_view) -> list[np.ndarray]:
    """Outer rings of all polygons (a cell can consist of several pieces)."""
    rings = []
    for geom in outlines_in_view.geometry:
        parts = geom.geoms if hasattr(geom, "geoms") else [geom]
        rings.extend(np.asarray(part.exterior.coords) for part in parts if not part.is_empty)
    return rings


def outlines(
    image: np.ndarray,
    extent: Roi,
    boundaries: dict,
    window: Roi,
    transcripts: np.ndarray | None = None,
    linewidth: float = 0.6,
):
    """One panel per method: cell outlines on the nuclear stain, all panels showing the same window.

    ``extent`` is the area the image covers and ``window`` the area to show, both in microns;
    ``boundaries`` maps method name to a GeoDataFrame in microns; ``transcripts`` is an optional
    (n, 2) array drawn as faint dots.
    """
    methods = list(boundaries)
    x0, y0, x1, y1 = window.x_min, window.y_min, window.x_max, window.y_max
    low, high = np.percentile(image, [1, 99.7])
    fig, axes = plt.subplots(1, len(methods), figsize=(4.1 * len(methods), 4.4), squeeze=False)
    for ax, method in zip(axes[0], methods, strict=True):
        ax.imshow(
            image,
            cmap="gray",
            vmin=low,
            vmax=max(high, low + 1),
            extent=(extent.x_min, extent.x_max, extent.y_max, extent.y_min),
            interpolation="nearest",
        )
        if transcripts is not None and len(transcripts):
            ax.scatter(transcripts[:, 0], transcripts[:, 1], s=1.2, c="#ffffff", alpha=0.35, linewidths=0)
        in_view = boundaries[method].cx[x0:x1, y0:y1]
        ax.add_collection(LineCollection(_rings(in_view), colors=METHOD_COLORS[method], linewidths=linewidth))
        ax.set_xlim(x0, x1)
        ax.set_ylim(y1, y0)  # image convention: y grows downwards, as in Xenium Explorer
        ax.set_aspect("equal")
        ax.set_title(f"{METHOD_LABELS[method]} · {len(in_view):,} cells in view")
        ax.set_xlabel("x (µm)")
        ax.tick_params(length=2)
    axes[0][0].set_ylabel("y (µm)")
    fig.tight_layout()
    return fig


def metric_bars(metrics: pd.DataFrame, columns: dict[str, str]):
    """Small multiples: one panel per metric, one bar per method. ``columns`` maps column -> title."""
    methods = list(metrics["method"])
    n_cols = 4
    n_rows = int(np.ceil(len(columns) / n_cols))
    fig, axes = plt.subplots(n_rows, n_cols, figsize=(3.0 * n_cols, 2.9 * n_rows), squeeze=False)
    positions = np.arange(len(methods))
    for ax in axes.ravel()[len(columns) :]:
        ax.axis("off")
    for ax, (column, title) in zip(axes.ravel(), columns.items(), strict=False):
        values = pd.to_numeric(metrics[column], errors="coerce").to_numpy(dtype=float)
        ax.bar(
            positions, np.nan_to_num(values), width=0.42, color=[METHOD_COLORS[m] for m in methods], zorder=2
        )
        top = np.nanmax(values) if np.isfinite(values).any() else 1.0
        for x, value in zip(positions, values, strict=True):
            label = "n/a" if not np.isfinite(value) else f"{value:,.0f}" if value >= 100 else f"{value:.3g}"
            ax.text(x, (value if np.isfinite(value) else 0) + 0.02 * top, label, ha="center", va="bottom")
        ax.set_xticks(positions, [SHORT_LABELS[m] for m in methods], rotation=30, ha="right")
        ax.set_ylim(0, 1.18 * top if top > 0 else 1)
        ax.set_title(title)
        ax.grid(axis="y", color=GRID, zorder=0)
        ax.tick_params(length=0)
        ax.spines["left"].set_visible(False)
    fig.tight_layout()
    return fig


def distributions(cells: dict):
    """Cumulative distributions of per-cell transcripts, genes and area, one line per method.

    ``cells`` maps method -> obs DataFrame. Read a curve as "this share of cells is at or below x";
    a curve further to the right means larger values.
    """
    panels = [
        ("total_counts", "Transcripts per cell"),
        ("n_genes", "Genes per cell"),
        ("cell_area", "Cell area (µm²)"),
    ]
    fig, axes = plt.subplots(1, len(panels), figsize=(4.1 * len(panels), 3.0))
    for ax, (column, title) in zip(axes, panels, strict=True):
        for method, obs in cells.items():
            values = np.sort(obs[column].to_numpy(dtype=float))
            values = values[values > 0]
            if len(values) == 0:
                continue
            share = np.arange(1, len(values) + 1) / len(values)
            ax.step(
                values,
                share,
                where="post",
                color=METHOD_COLORS[method],
                linewidth=2,
                label=METHOD_LABELS[method],
            )
        ax.set_xscale("log")
        ax.xaxis.set_major_formatter(ScalarFormatter())
        ax.xaxis.set_minor_formatter(NullFormatter())
        ax.set_ylim(0, 1)
        ax.set_title(title)
        ax.grid(color=GRID)
    axes[0].set_ylabel("Cumulative share of cells")
    axes[0].legend(loc="upper left", fontsize=8)
    fig.tight_layout()
    return fig


def agreement_heatmap(agreement: pd.DataFrame):
    """Share of the row method's cells that have a matching cell in the column method."""
    n = len(agreement)
    fig, ax = plt.subplots(figsize=(1.6 + 1.05 * n, 1.2 + 0.8 * n))
    values = agreement.to_numpy(dtype=float)
    ax.pcolormesh(
        np.arange(n + 1) - 0.5,
        np.arange(n + 1) - 0.5,
        values,
        cmap=SEQ,
        vmin=0,
        vmax=100,
        edgecolors="white",
        linewidth=2,
    )
    ax.invert_yaxis()
    ax.set_aspect("equal")
    for i in range(n):
        for j in range(n):
            if i == j or not np.isfinite(values[i, j]):
                continue
            ax.text(
                j,
                i,
                f"{values[i, j]:.0f}%",
                ha="center",
                va="center",
                color="white" if values[i, j] > 55 else "#191919",
            )
    labels = [SHORT_LABELS[m] for m in agreement.index]
    ax.set_xticks(range(n), labels)
    ax.set_yticks(range(n), labels)
    ax.set_xlabel("... with a matching cell in", color=INK2)
    ax.set_ylabel("Cells of ...", color=INK2)
    ax.tick_params(length=0)
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.set_title("Cells matched between methods")
    fig.tight_layout()
    return fig
