"""Static figures for the HTML report. Every function returns a base64-encoded PNG."""

from __future__ import annotations

import base64
import io as _io

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap

INK = "#191919"
INK2 = "#666666"
GRID = "#e7e7e7"
AXIS = "#c2c2c2"
SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
BLUE = SERIES[0]
NEUTRAL = "#c2c2c2"
CRITICAL = "#dc3c3d"
SEQ = LinearSegmentedColormap.from_list(
    "prospatial_blue", ["#eef5fe", "#cce3fd", "#6aabf1", "#257de0", "#0e3d7e"]
)
MAX_POINTS = 150_000

plt.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.size": 9,
        "axes.edgecolor": AXIS,
        "axes.labelcolor": INK2,
        "axes.titlecolor": INK,
        "axes.titlesize": 10,
        "axes.titleweight": "regular",
        "axes.titlelocation": "left",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": False,
        "xtick.color": INK2,
        "ytick.color": INK2,
        "text.color": INK,
        "legend.frameon": False,
        "figure.dpi": 110,
        "savefig.dpi": 140,
        "savefig.bbox": "tight",
        "figure.facecolor": "white",
    }
)


def to_png(fig) -> str:
    buf = _io.BytesIO()
    fig.savefig(buf, format="png")
    plt.close(fig)
    return base64.b64encode(buf.getvalue()).decode("ascii")


def file_png(path) -> str:
    with open(path, "rb") as fh:
        return base64.b64encode(fh.read()).decode("ascii")


def category_colors(categories) -> dict:
    """Fixed colour per category, in category order. More than eight fall back to a 20-colour map."""
    categories = [str(c) for c in categories]
    if len(categories) <= len(SERIES):
        colors = SERIES
    else:
        cmap = plt.get_cmap("tab20")
        colors = [matplotlib.colors.to_hex(cmap(i % 20)) for i in range(len(categories))]
    out = {c: colors[i] for i, c in enumerate(categories)}
    if "Unknown" in out:
        out["Unknown"] = NEUTRAL
    return out


def _subsample(n: int, seed: int = 0) -> np.ndarray:
    if n <= MAX_POINTS:
        return np.arange(n)
    return np.sort(np.random.default_rng(seed).choice(n, MAX_POINTS, replace=False))


def natural(values) -> list[str]:
    values = [str(v) for v in values]
    try:
        return [str(v) for v in sorted(values, key=lambda v: float(v))]
    except ValueError:
        return sorted(values)


def _legend(ax, colors: dict, title: str | None = None, max_items: int = 30) -> None:
    items = list(colors.items())[:max_items]
    handles = [plt.Line2D([], [], marker="o", ls="", color=c, markersize=6, label=k) for k, c in items]
    ax.legend(
        handles=handles,
        title=title,
        loc="center left",
        bbox_to_anchor=(1.01, 0.5),
        fontsize=8,
        ncol=1 if len(items) <= 15 else 2,
        handletextpad=0.2,
        labelcolor=INK2,
    )


def scatter_categorical(xy, values, title, label_on_data=False, equal=False, legend=True, order=None) -> str:
    """Scatter of cells coloured by a categorical value (UMAP or tissue coordinates)."""
    values = pd.Series(np.asarray(values).astype(str))
    categories = order or natural(values.unique())
    colors = category_colors(categories)
    idx = _subsample(len(values))
    xy = np.asarray(xy)[idx]
    vals = values.to_numpy()[idx]
    shuffle = np.random.default_rng(0).permutation(len(idx))
    fig, ax = plt.subplots(figsize=(6.2, 5.2))
    size = float(np.clip(40_000 / max(len(idx), 1), 0.3, 12))
    ax.scatter(
        xy[shuffle, 0],
        xy[shuffle, 1],
        c=[colors[v] for v in vals[shuffle]],
        s=size,
        linewidths=0,
        rasterized=True,
    )
    if label_on_data:
        for cat in categories:
            mask = vals == cat
            if mask.any():
                cx, cy = np.median(xy[mask], axis=0)
                ax.text(
                    cx,
                    cy,
                    cat,
                    fontsize=8,
                    ha="center",
                    va="center",
                    color=INK,
                    bbox={"boxstyle": "round,pad=0.15", "fc": "white", "ec": "none", "alpha": 0.8},
                )
    if equal:
        ax.set_aspect("equal")
        ax.invert_yaxis()
        ax.set_xlabel("x (µm)")
        ax.set_ylabel("y (µm)")
    else:
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_xlabel("UMAP 1")
        ax.set_ylabel("UMAP 2")
    ax.set_title(title)
    if legend and len(categories) > 1:
        _legend(ax, colors)
    return to_png(fig)


def scatter_continuous(xy, values, title, label, equal=False) -> str:
    idx = _subsample(len(values))
    xy = np.asarray(xy)[idx]
    vals = np.asarray(values, dtype=float)[idx]
    order = np.argsort(vals)
    fig, ax = plt.subplots(figsize=(6.2, 5.2))
    size = float(np.clip(40_000 / max(len(idx), 1), 0.3, 12))
    vmax = np.nanpercentile(vals, 99) if len(vals) else 1
    pts = ax.scatter(
        xy[order, 0],
        xy[order, 1],
        c=vals[order],
        s=size,
        linewidths=0,
        cmap=SEQ,
        vmin=0,
        vmax=vmax or 1,
        rasterized=True,
    )
    cb = fig.colorbar(pts, ax=ax, shrink=0.6, pad=0.02)
    cb.set_label(label, color=INK2)
    cb.outline.set_visible(False)
    if equal:
        ax.set_aspect("equal")
        ax.invert_yaxis()
        ax.set_xlabel("x (µm)")
        ax.set_ylabel("y (µm)")
    else:
        ax.set_xticks([])
        ax.set_yticks([])
    ax.set_title(title)
    return to_png(fig)


def qc_distributions(obs: pd.DataFrame, thresholds: dict, sample: str) -> str:
    """Histograms of transcripts, genes and area per cell with the applied thresholds."""
    panels = [
        ("total_counts", "Transcripts per cell", ["min_counts", "mad_min_counts"]),
        ("n_genes", "Genes per cell", ["min_genes", "mad_min_genes"]),
    ]
    if "cell_area" in obs.columns:
        panels.append(
            ("cell_area", "Cell area (µm²)", ["min_area", "max_area", "mad_min_area", "mad_max_area"])
        )
    fig, axes = plt.subplots(1, len(panels), figsize=(3.6 * len(panels), 2.8))
    axes = np.atleast_1d(axes)
    for ax, (col, label, keys) in zip(axes, panels, strict=True):
        values = obs[col].to_numpy(dtype=float)
        positive = values[values > 0]
        if positive.size == 0:
            ax.set_axis_off()
            continue
        lo, hi = np.log10(positive.min()), np.log10(positive.max())
        bins = np.logspace(lo, hi if hi > lo else lo + 1, 60)
        ax.hist(positive, bins=bins, color=BLUE, linewidth=0)
        ax.set_xscale("log")
        ax.set_xlabel(label)
        ax.set_ylabel("Cells")
        ax.yaxis.grid(True, color=GRID, linewidth=1)
        ax.set_axisbelow(True)
        limits = [thresholds.get(k) for k in keys]
        limits = [v for v in limits if v is not None and v > 0]
        # Only the binding limits are informative: the highest lower bound, the lowest upper bound.
        lower = [thresholds.get(k) for k in keys if "min" in k and thresholds.get(k)]
        upper = [thresholds.get(k) for k in keys if "max" in k and thresholds.get(k)]
        for value in ([max(lower)] if lower else []) + ([min(upper)] if upper else []):
            ax.axvline(value, color=INK2, linewidth=1.5, linestyle=(0, (6, 4)))
            ax.text(value, ax.get_ylim()[1], f" {value:.3g}", color=INK2, fontsize=8, va="top", ha="left")
    axes[0].set_title(f"{sample}: per-cell distributions (dashed: QC limit)")
    fig.tight_layout()
    return to_png(fig)


def qv_histogram(hist: dict, threshold: float, sample: str) -> str:
    edges = np.asarray(hist["edges"], dtype=float)
    counts = np.asarray(hist["counts"], dtype=float)
    share = counts / counts.sum() if counts.sum() else counts
    fig, ax = plt.subplots(figsize=(4.2, 2.6))
    ax.bar(edges[:-1], share, width=np.diff(edges) - 0.25, align="edge", color=BLUE, linewidth=0)
    ax.axvline(threshold, color=INK2, linewidth=1.5, linestyle=(0, (6, 4)))
    ax.text(threshold, ax.get_ylim()[1], f" Q{threshold:g}", color=INK2, fontsize=8, va="top")
    ax.set_xlabel("Transcript Q-score")
    ax.set_ylabel("Share of transcripts")
    ax.yaxis.grid(True, color=GRID, linewidth=1)
    ax.set_axisbelow(True)
    ax.set_title(f"{sample}: transcript quality")
    return to_png(fig)


def sample_bars(
    table: pd.DataFrame,
    column: str,
    label: str,
    limit: float | None = None,
    limit_label: str | None = None,
    fmt: str = "{:,.0f}",
) -> str:
    """One horizontal bar per sample for a single metric."""
    data = table[["sample", column]].dropna()
    n = len(data)
    values = data[column].to_numpy(dtype=float)
    fig, ax = plt.subplots(figsize=(5.2, 0.3 * n + 1.0))
    y = np.arange(n)[::-1]
    ax.barh(y, values, height=0.45, color=BLUE, linewidth=0)
    ax.set_yticks(y, data["sample"])
    ax.set_ylim(-0.7, n - 0.3)
    ax.tick_params(axis="y", length=0)
    ax.xaxis.grid(True, color=GRID, linewidth=1)
    ax.set_axisbelow(True)
    ax.spines["left"].set_visible(False)
    top = float(np.nanmax(values)) if n else 1.0
    for yi, value in zip(y, values, strict=True):
        ax.text(value + 0.01 * (top or 1), yi, fmt.format(value), va="center", fontsize=8, color=INK)
    if limit is not None:
        ax.axvline(limit, color=INK2, linewidth=1.5, linestyle=(0, (6, 4)))
        label = f"{label} (dashed: {limit_label or 'limit'} {limit:g})"
    ax.set_xlim(0, max(top, limit or 0) * 1.15 or 1)
    ax.set_title(label)
    return to_png(fig)


def composition_heatmap(obs: pd.DataFrame, cluster_col: str, group_col: str, title: str) -> str:
    """Share of each cluster within each group (rows sum to 100%)."""
    table = pd.crosstab(obs[group_col].astype(str), obs[cluster_col].astype(str), normalize="index") * 100
    table = table[natural(table.columns)]
    fig, ax = plt.subplots(figsize=(0.42 * table.shape[1] + 2.2, 0.36 * table.shape[0] + 1.3))
    im = ax.imshow(table.to_numpy(), cmap=SEQ, aspect="auto", vmin=0)
    ax.set_xticks(np.arange(table.shape[1]), table.columns, rotation=90 if table.shape[1] > 12 else 0)
    ax.set_yticks(np.arange(table.shape[0]), table.index)
    ax.tick_params(length=0)
    for spine in ax.spines.values():
        spine.set_visible(False)
    if table.size <= 200:
        top = table.to_numpy().max() or 1
        for (i, j), value in np.ndenumerate(table.to_numpy()):
            ax.text(
                j,
                i,
                f"{value:.0f}",
                ha="center",
                va="center",
                fontsize=7,
                color="white" if value > 0.55 * top else INK,
            )
    cb = fig.colorbar(im, ax=ax, shrink=0.8, pad=0.02)
    cb.set_label("% of cells in row", color=INK2)
    cb.outline.set_visible(False)
    ax.set_xlabel(cluster_col)
    ax.set_title(title)
    return to_png(fig)


def marker_dotplot(adata, markers: pd.DataFrame, cluster_col: str, per_cluster: int = 3) -> str | None:
    """Mean measured expression (colour) and share of expressing cells (size) of the top markers."""
    if markers.empty:
        return None
    clusters = natural(adata.obs[cluster_col].astype(str).unique())
    genes: list[str] = []
    for cluster in clusters:
        top = markers.loc[markers["cluster"].astype(str) == cluster].sort_values("rank")["gene"]
        genes += [g for g in top.head(per_cluster) if g not in genes]
    if not genes:
        return None
    X = adata[:, genes].layers["log1p_norm"]
    labels = adata.obs[cluster_col].astype(str).to_numpy()
    mean = np.zeros((len(clusters), len(genes)))
    frac = np.zeros_like(mean)
    for i, cluster in enumerate(clusters):
        block = X[labels == cluster]
        mean[i] = np.asarray(block.mean(axis=0)).ravel()
        frac[i] = np.asarray((block > 0).mean(axis=0)).ravel()
    scaled = mean / np.where(mean.max(axis=0) > 0, mean.max(axis=0), 1)
    fig, ax = plt.subplots(figsize=(0.26 * len(genes) + 2.4, 0.3 * len(clusters) + 1.6))
    gx, gy = np.meshgrid(np.arange(len(genes)), np.arange(len(clusters)))
    pts = ax.scatter(
        gx.ravel(),
        gy.ravel(),
        s=frac.ravel() * 110 + 2,
        c=scaled.ravel(),
        cmap=SEQ,
        vmin=0,
        vmax=1,
        linewidths=0,
    )
    ax.set_xticks(np.arange(len(genes)), genes, rotation=90, fontsize=7)
    ax.set_yticks(np.arange(len(clusters)), clusters)
    ax.set_ylim(len(clusters) - 0.5, -0.5)
    ax.set_xlim(-0.7, len(genes) - 0.3)
    ax.tick_params(length=0)
    ax.set_ylabel(cluster_col)
    cb = fig.colorbar(pts, ax=ax, shrink=0.7, pad=0.02)
    cb.set_label("Mean expression (scaled per gene)", color=INK2)
    cb.outline.set_visible(False)
    ax.set_title("Top markers per cluster (dot size: share of cells expressing)")
    return to_png(fig)


def count_bars(counts: dict, title: str, max_items: int = 30) -> str:
    items = sorted(counts.items(), key=lambda kv: -kv[1])[:max_items]
    table = pd.DataFrame(items, columns=["sample", "n"])
    return sample_bars(table, "n", title)
