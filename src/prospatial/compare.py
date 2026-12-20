"""Head-to-head comparison of segmentation methods on one square of one sample.

Running every method on a whole slide takes hours. A few hundred microns are enough to see how the
methods differ, and small enough to inspect cell by cell. :func:`compare_segmentations` therefore

1. cuts a square out of the Xenium data (chosen automatically, or around a given centre),
2. runs each requested method on it and counts transcripts per cell the same way for all of them,
3. writes the outlines, cell tables, a metrics table and one HTML page that shows them side by side.

Cells cut by the border of the square are incomplete for every method, so the per-cell metrics only
use cells whose centre lies at least ``EDGE_MARGIN`` microns inside it.
"""

from __future__ import annotations

import logging
import shutil
import time
from dataclasses import dataclass
from pathlib import Path
from typing import TYPE_CHECKING

import anndata as ad
import numpy as np
import pandas as pd

from prospatial import io, segment
from prospatial.config import SEGMENTATION_METHODS, Config
from prospatial.roi import Roi, crop, pick_roi

if TYPE_CHECKING:
    import geopandas as gpd

log = logging.getLogger(__name__)

EDGE_MARGIN = 10.0  # microns
ZOOM_SIZE = 100.0  # microns, side of the close-up window
IOU_MATCH = 0.5
MIN_SIZE = 4 * EDGE_MARGIN  # smallest square that leaves a useful interior
MAX_IMAGE_PX = 3000


@dataclass
class MethodResult:
    """What one method produced on the square (or why it did not run)."""

    method: str
    cells: ad.AnnData | None = None
    boundaries: gpd.GeoDataFrame | None = None  # in microns, indexed like cells.obs["cell_id"]
    seconds: float | None = None
    error: str | None = None

    @property
    def ok(self) -> bool:
        return self.cells is not None


def compare_segmentations(
    xenium_dir: str | Path,
    out_dir: str | Path,
    cfg: Config,
    methods: list[str],
    size: float = 400.0,
    center: tuple[float, float] | None = None,
    sample: str = "sample",
    explorer: bool = False,
) -> Path:
    """Run ``methods`` on one square of a Xenium sample and write the comparison. Returns the HTML path."""
    import spatialdata

    from prospatial.report.compare import write_report

    if size < MIN_SIZE:
        raise ValueError(f"the square must be at least {MIN_SIZE:.0f} µm wide (got {size:g})")
    xenium_dir, out_dir = Path(xenium_dir), Path(out_dir)
    _clear_previous_outputs(out_dir)

    full = segment.read_sdata(xenium_dir, cfg.segmentation, with_10x_boundaries=True)
    roi = Roi.around(center, size) if center else pick_roi(xenium_dir, size)
    roi = roi.clip(*_slide_size_microns(full))
    if min(roi.width, roi.height) < MIN_SIZE:
        raise ValueError(f"only {roi.width:.0f} x {roi.height:.0f} µm of the square lie on the slide")
    log.info("region: x %.0f-%.0f µm, y %.0f-%.0f µm", roi.x_min, roi.x_max, roi.y_min, roi.y_max)

    cropped = crop(full, roi)
    if not cropped.points or "cell_boundaries" not in cropped.shapes:
        raise ValueError("there are no cells or transcripts in this region; choose another --center")
    # Work on an on-disk copy of the square: sopa caches there, and it can be opened later in napari.
    zarr_path = out_dir / "region.zarr"
    cropped.write(zarr_path)
    sdata = spatialdata.read_zarr(zarr_path)

    results = [
        _run_and_measure(sdata, method, cfg, sample, out_dir / "explorer" / method if explorer else None)
        for method in methods
    ]
    done = [r for r in results if r.ok]
    if not done:
        failures = "\n".join(f"  {r.method}: {r.error}" for r in results)
        raise RuntimeError(f"no segmentation method ran:\n{failures}")

    n_transcripts = _count_usable_transcripts(sdata)
    metrics = metrics_table(done, roi, n_transcripts)
    agreement = agreement_matrix({r.method: r.boundaries for r in done}, roi.shrink(EDGE_MARGIN))
    _write_tables(out_dir, sample, xenium_dir, roi, results, metrics, agreement, n_transcripts)

    image, extent = _stain_image(sdata, cfg.segmentation.cellpose.channels[-1])
    return write_report(
        out_dir=out_dir,
        sample=sample,
        cfg=cfg,
        roi=roi,
        results=results,
        metrics=metrics,
        agreement=agreement,
        image=image,
        extent=extent,
        transcripts=_transcript_positions(sdata),
        zoom=Roi.around(roi.center, min(ZOOM_SIZE, roi.width, roi.height)),
        n_transcripts=n_transcripts,
    )


def _clear_previous_outputs(out_dir: Path) -> None:
    """Remove what an earlier comparison left in ``out_dir``, so the page never sits next to stale files."""
    out_dir.mkdir(parents=True, exist_ok=True)
    for name in ("region.zarr", "explorer", "figures", *SEGMENTATION_METHODS):
        shutil.rmtree(out_dir / name, ignore_errors=True)


def _run_and_measure(sdata, method: str, cfg: Config, sample: str, explorer_dir: Path | None) -> MethodResult:
    """Run one method and count its cells; a failure (for example a missing program) is recorded, not raised.

    With ``explorer_dir`` the result is also written as Xenium Explorer files, to browse interactively.
    """
    log.info("running %s", method)
    start = time.perf_counter()
    try:
        shapes_key = segment.run_method(sdata, method, cfg)
        seconds = None if method == "10x" else time.perf_counter() - start
        shipped_ids = _ids_by_shape(sdata, shapes_key) if method == "10x" else None
        cells = segment.aggregate(sdata, shapes_key, cfg.segmentation, sample, method)
        boundaries = segment.boundaries_in_microns(sdata, shapes_key).loc[cells.obs["cell_id"]]
        if shipped_ids is not None:
            _restore_ids(cells, boundaries, shipped_ids, sample)
    except Exception as err:  # noqa: BLE001 - one broken method must not hide the others
        log.warning("%s failed: %s", method, err)
        return MethodResult(method, error=f"{type(err).__name__}: {err}")
    if explorer_dir is not None:
        _write_explorer(sdata, shapes_key, explorer_dir)
    return MethodResult(method, cells=cells, boundaries=boundaries, seconds=seconds)


def _ids_by_shape(sdata, shapes_key: str) -> pd.Series:
    """Cell id of every outline, keyed by the outline itself (sopa renames cells when it aggregates)."""
    outlines = segment.boundaries_in_microns(sdata, shapes_key)
    return pd.Series(outlines.index, index=outlines.geometry.to_wkb())


def _restore_ids(cells: ad.AnnData, boundaries, ids_by_shape: pd.Series, sample: str) -> None:
    """Give the shipped 10x cells their original ids back, so they can be joined to the Xenium output."""
    ids = ids_by_shape.loc[boundaries.geometry.to_wkb()].to_numpy().astype(str)
    boundaries.index = ids
    cells.obs["cell_id"] = ids
    cells.obs_names = [f"{sample}_{cell_id}" for cell_id in ids]


def _write_explorer(sdata, shapes_key: str, path: Path) -> None:
    import sopa

    try:
        shutil.rmtree(path, ignore_errors=True)
        path.parent.mkdir(parents=True, exist_ok=True)
        sopa.io.explorer.write(str(path), sdata, shapes_key=shapes_key, gene_column="feature_name")
    except Exception as err:  # noqa: BLE001 - an optional export must not discard the segmentation
        log.warning("could not write Xenium Explorer files to %s: %s", path, err)


def _write_tables(out_dir, sample, xenium_dir, roi, results, metrics, agreement, n_transcripts) -> None:
    metrics.to_csv(out_dir / "metrics.csv", index=False)
    agreement.to_csv(out_dir / "agreement.csv")
    for r in results:
        if r.ok:
            io.write_h5ad(r.cells, out_dir / r.method / "cells.h5ad")
            r.boundaries.to_parquet(out_dir / r.method / "boundaries.parquet")
    io.write_json(
        {
            "sample": sample,
            "xenium_dir": str(xenium_dir),
            "region_microns": roi.as_dict(),
            "usable_transcripts": n_transcripts,
            "methods": {r.method: {"seconds": r.seconds, "error": r.error} for r in results},
        },
        out_dir / "region.json",
    )


def metrics_table(results: list[MethodResult], roi: Roi, n_transcripts: int) -> pd.DataFrame:
    """One row per method. Per-cell figures use interior cells only (see the module docstring)."""
    inner = roi.shrink(EDGE_MARGIN)
    rows = []
    for r in results:
        obs = r.cells.obs
        control = obs[["control_probe_counts", "control_codeword_counts"]].to_numpy().sum()
        assigned = int(obs["total_counts"].sum() + obs[io.CONTROL_COLUMNS].to_numpy().sum())
        interior = obs[inner.contains(r.cells.obsm["spatial"])]
        rows.append(
            {
                "method": r.method,
                "cells": len(interior),
                "cells_per_mm2": len(interior) / inner.area_mm2,
                "median_transcripts": float(interior["total_counts"].median()),
                "median_genes": float(interior["n_genes"].median()),
                "median_area_um2": float(interior["cell_area"].median()),
                "transcripts_assigned_pct": 100 * assigned / n_transcripts if n_transcripts else np.nan,
                "negative_control_pct": 100 * control / assigned if assigned else np.nan,
                "runtime_s": r.seconds if r.seconds is not None else np.nan,
            }
        )
    return pd.DataFrame(rows)


def agreement_matrix(boundaries: dict, inner: Roi | None = None) -> pd.DataFrame:
    """Percentage of each method's cells (rows) that overlap one cell of another method (columns).

    Two cells match when the intersection of their outlines covers at least ``IOU_MATCH`` of their
    union. With ``inner``, only row cells centred inside it are scored; their partner may lie anywhere.
    """
    methods = list(boundaries)
    out = pd.DataFrame(np.nan, index=methods, columns=methods)
    for a in methods:
        cells = boundaries[a]
        if inner is not None:
            centroids = cells.geometry.centroid
            cells = cells[inner.contains(np.c_[centroids.x, centroids.y])]
        for b in methods:
            if a != b and len(cells):
                out.loc[a, b] = 100 * float((best_iou(cells, boundaries[b]) >= IOU_MATCH).mean())
    return out


def best_iou(cells, others) -> np.ndarray:
    """For every polygon in ``cells``, the highest intersection-over-union with any polygon in ``others``."""
    import shapely

    a = shapely.make_valid(cells.geometry.to_numpy())
    b = shapely.make_valid(others.geometry.to_numpy())
    best = np.zeros(len(a))
    if len(b) == 0:
        return best
    ia, ib = shapely.STRtree(b).query(a, predicate="intersects")
    intersection = shapely.area(shapely.intersection(a[ia], b[ib]))
    union = shapely.area(a[ia]) + shapely.area(b[ib]) - intersection
    np.maximum.at(best, ia, np.divide(intersection, union, out=np.zeros_like(union), where=union > 0))
    return best


def _slide_size_microns(sdata) -> tuple[float, float]:
    import sopa

    image = sopa.utils.get_spatial_image(sdata)
    scale = segment.pixels_per_micron(sdata)
    return image.sizes["x"] / scale, image.sizes["y"] / scale


def _usable_transcripts(sdata):
    """Transcripts a cell could receive: those at or above the Q-score threshold."""
    points = sdata[segment.transcripts_key(sdata)]
    if "low_quality_transcript" in points.columns:
        points = points[~points["low_quality_transcript"]]
    return points


def _count_usable_transcripts(sdata) -> int:
    return int(len(_usable_transcripts(sdata)))


def _transcript_positions(sdata) -> np.ndarray:
    return _usable_transcripts(sdata)[["x", "y"]].compute().to_numpy(dtype=np.float32)


def _stain_image(sdata, channel: str) -> tuple[np.ndarray, Roi]:
    """The nuclear stain of the square as a 2D array, and the area it covers in microns."""
    import sopa
    from spatialdata.transformations import get_transformation

    image = sopa.utils.get_spatial_image(sdata)
    channels = [str(c) for c in image.coords["c"].values]
    if channel not in channels:
        log.warning("channel %s not in the image (%s): showing %s", channel, channels, channels[0])
    plane = image.isel(c=channels.index(channel) if channel in channels else 0)
    step = max(1, int(np.ceil(max(plane.sizes["x"], plane.sizes["y"]) / MAX_IMAGE_PX)))
    array = np.asarray(plane.data[::step, ::step].compute())

    to_global = get_transformation(image, "global").to_affine_matrix(("x", "y"), ("x", "y"))
    scale = segment.pixels_per_micron(sdata)
    x_min, y_min = to_global[0, 2] / scale, to_global[1, 2] / scale
    return array, Roi(x_min, y_min, x_min + plane.sizes["x"] / scale, y_min + plane.sizes["y"] / scale)
