"""Region handling and the comparison metrics. The full comparison needs real Xenium data:
set PROSPATIAL_TEST_DATA to a Xenium output folder to run it."""

from __future__ import annotations

import os

import anndata as ad
import geopandas as gpd
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp
from shapely.geometry import box

from prospatial import compare, io
from prospatial.config import Config
from prospatial.roi import Roi, pick_roi


def test_roi_geometry():
    roi = Roi.around((100, 200), 50)
    assert (roi.x_min, roi.y_min, roi.x_max, roi.y_max) == (75, 175, 125, 225)
    assert roi.center == (100, 200)
    assert roi.area_mm2 == pytest.approx(2.5e-3)
    assert roi.shrink(5).width == 40
    assert list(roi.contains(np.array([[100, 200], [0, 0]]))) == [True, False]


def test_roi_clip_keeps_the_part_on_the_slide():
    assert Roi(-10, -10, 50, 50).clip(40, 100) == Roi(0, 0, 40, 50)
    with pytest.raises(ValueError, match="outside the slide"):
        Roi(500, 500, 600, 600).clip(100, 100)


def test_pick_roi_lands_on_tissue(bundle):
    cells = io.read_cells(bundle)[["x_centroid", "y_centroid"]].to_numpy()
    roi = pick_roi(bundle, size=50)
    assert roi.width == roi.height == 50
    assert roi.contains(cells).sum() > 0


def _squares(origins, side=10.0):
    return gpd.GeoDataFrame(geometry=[box(x, y, x + side, y + side) for x, y in origins])


def test_best_iou():
    a = _squares([(0, 0), (100, 100)])
    b = _squares([(0, 0), (5, 0), (500, 500)])
    iou = compare.best_iou(a, b)
    assert iou[0] == pytest.approx(1.0)  # identical square wins over the half-overlapping one
    assert iou[1] == 0.0  # nothing nearby
    assert compare.best_iou(_squares([(5, 0)]), _squares([(0, 0)]))[0] == pytest.approx(1 / 3)


def test_agreement_matrix_is_directional():
    few, many = _squares([(0, 0)]), _squares([(0, 0), (50, 50)])
    agreement = compare.agreement_matrix({"10x": few, "cellpose": many})
    assert agreement.loc["10x", "cellpose"] == 100
    assert agreement.loc["cellpose", "10x"] == 50
    assert np.isnan(agreement.loc["10x", "10x"])


def test_agreement_scores_interior_cells_against_all_partners():
    # The row cell is inside the scored area; its partner is centred outside and must still count.
    inner = Roi(0, 0, 12, 12)
    agreement = compare.agreement_matrix(
        {"10x": _squares([(4, 4)]), "baysor": _squares([(4, 4), (100, 100)])}, inner
    )
    assert agreement.loc["10x", "baysor"] == 100
    assert agreement.loc["baysor", "10x"] == 100  # the far cell is not scored at all


def test_too_small_square_is_rejected(bundle, tmp_path):
    with pytest.raises(ValueError, match="at least"):
        compare.compare_segmentations(bundle, tmp_path, Config(input=bundle), ["10x"], size=20)


def _result(method, xy, counts, seconds=None):
    n = len(xy)
    adata = ad.AnnData(X=sp.csr_matrix(np.full((n, 2), counts // 2, dtype=np.int32)))
    adata.obs["total_counts"] = counts
    adata.obs["n_genes"] = 2
    adata.obs["cell_area"] = 40.0
    for col in io.CONTROL_COLUMNS:
        adata.obs[col] = 0
    adata.obs["control_probe_counts"] = 1
    adata.obsm["spatial"] = np.asarray(xy, dtype=float)
    return compare.MethodResult(method, cells=adata, boundaries=None, seconds=seconds)


def test_metrics_table_ignores_border_cells_for_per_cell_numbers():
    roi = Roi(0, 0, 100, 100)
    # One cell in the middle, one inside the 10 micron border.
    result = _result("proseg", [(50, 50), (2, 2)], counts=20, seconds=3.0)
    row = compare.metrics_table([result], roi, n_transcripts=84).iloc[0]
    assert row["cells"] == 1
    assert row["median_transcripts"] == 20
    assert row["cells_per_mm2"] == pytest.approx(1 / (80 * 80 / 1e6))
    # Shares use every cell: 2 x (20 gene + 1 control) of 84 transcripts.
    assert row["transcripts_assigned_pct"] == pytest.approx(50.0)
    assert row["negative_control_pct"] == pytest.approx(100 * 2 / 42)
    assert row["runtime_s"] == 3.0


def test_metrics_table_marks_the_shipped_segmentation_as_untimed():
    row = compare.metrics_table([_result("10x", [(50, 50)], 20)], Roi(0, 0, 100, 100), 100).iloc[0]
    assert pd.isna(row["runtime_s"])


@pytest.mark.slow
@pytest.mark.skipif("PROSPATIAL_TEST_DATA" not in os.environ, reason="needs a real Xenium output folder")
def test_compare_on_real_data(tmp_path):
    data = os.environ["PROSPATIAL_TEST_DATA"]
    html = compare.compare_segmentations(data, tmp_path, Config(input=data), ["10x"], size=150)
    assert "Segmentation comparison" in html.read_text()
    metrics = pd.read_csv(tmp_path / "metrics.csv")
    assert metrics.loc[0, "cells"] > 0
    cells = ad.read_h5ad(tmp_path / "10x" / "cells.h5ad")
    outlines = gpd.read_parquet(tmp_path / "10x" / "boundaries.parquet")
    assert list(outlines.index) == list(cells.obs["cell_id"])
    # The shipped cells keep their Xenium ids, so they can be joined to the original output.
    assert set(cells.obs["cell_id"]) <= set(io.read_cells(data).index)
    # Cell centres must lie where the outlines are (guards the pixel/micron conversion after cropping).
    centroids = outlines.geometry.centroid
    assert np.allclose(cells.obsm["spatial"], np.c_[centroids.x, centroids.y], atol=1e-3)
