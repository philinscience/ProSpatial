from __future__ import annotations

import numpy as np
import pandas as pd
import pytest
import yaml
from conftest import HE_MATRIX, N_GENES, PIXEL_SIZE, make_bundle

from prospatial import analysis, he, io, qc
from prospatial.config import Config, QCConfig, load_config
from prospatial.samples import discover, load_samples, sample_name_from_folder

# ---------------------------------------------------------------- config


def test_config_defaults_and_relative_paths(project):
    cfg = load_config(project["config"])
    assert Config(samples="samples.csv").segmentation.methods == ["cellpose_dapi"]
    assert cfg.segmentation.methods == ["10x"]  # set by the test project
    assert cfg.cellpin.enabled is False
    assert cfg.output_dir == project["tmp"] / "results"
    assert cfg.samples == project["sheet"]


def test_config_rejects_unknown_keys_and_missing_source(tmp_path):
    with pytest.raises(ValueError):
        Config(input=tmp_path, typo_key=1)
    with pytest.raises(ValueError):
        Config()
    with pytest.raises(ValueError):
        Config(input=tmp_path, samples=tmp_path / "s.csv")


def test_cellpin_needs_reference(tmp_path):
    with pytest.raises(ValueError, match="reference"):
        Config(input=tmp_path, cellpin={"enabled": True})


# ---------------------------------------------------------------- samples


@pytest.mark.parametrize(
    ("folder", "expected"),
    [
        ("output-XETG00050__0021612__CSC391__20240711__111517", "CSC391"),
        ("output-XETG00050__0082238__89__20260129__093907", "89"),
        ("output-XETG00050__0021612__A__B__20240711__111517", "A__B"),
        ("my sample (1)", "my_sample_1"),
    ],
)
def test_sample_name(folder, expected):
    assert sample_name_from_folder(folder) == expected


def test_discover_single_and_many(project):
    one = discover(project["bundles"][0])
    assert list(one["sample"]) == ["S1"]
    many = discover(project["root"])
    assert list(many["sample"]) == ["S1", "S2"]
    assert list(discover(project["root"], exclude=["S2"])["sample"]) == ["S1"]


def test_discover_disambiguates_duplicate_regions(tmp_path):
    make_bundle(tmp_path / "output-XETG1__0001__R1__20260101__120000", n_cells=20)
    make_bundle(tmp_path / "output-XETG1__0002__R1__20260101__120000", n_cells=20)
    found = discover(tmp_path)
    assert found["sample"].is_unique


def test_sample_sheet_with_metadata(project):
    samples = load_samples(load_config(project["config"]))
    assert list(samples.columns[:4]) == ["sample", "path", "he_image", "he_alignment"]
    assert {"condition", "age"} <= set(samples.columns)


def test_separate_metadata_file(project):
    meta = project["tmp"] / "meta.csv"
    pd.DataFrame({"sample": ["S1", "S2"], "patient": ["p1", "p2"]}).to_csv(meta, index=False)
    raw = dict(project["raw"], metadata="meta.csv")
    project["config"].write_text(yaml.safe_dump(raw))
    samples = load_samples(load_config(project["config"]))
    assert list(samples["patient"]) == ["p1", "p2"]
    pd.DataFrame({"sample": ["S1"], "patient": ["p1"]}).to_csv(meta, index=False)
    with pytest.raises(ValueError, match="no metadata row"):
        load_samples(load_config(project["config"]))


def test_sample_sheet_errors(project):
    df = pd.read_csv(project["sheet"])
    df.loc[1, "sample"] = "S1"
    df.to_csv(project["sheet"], index=False)
    with pytest.raises(ValueError, match="duplicate"):
        load_samples(load_config(project["config"]))
    df.loc[1, "sample"] = "S2"
    df.loc[1, "path"] = str(project["tmp"])
    df.to_csv(project["sheet"], index=False)
    with pytest.raises(ValueError, match="not a Xenium output folder"):
        load_samples(load_config(project["config"]))


# ---------------------------------------------------------------- reading


def test_read_10x_table(bundle):
    adata = io.read_10x_table(bundle, "S1")
    assert adata.shape == (600, N_GENES)
    assert not any(n.startswith("NegControl") for n in adata.var_names)
    assert adata.obs_names[0] == "S1_cell00000-1"
    assert adata.obsm["spatial"].shape == (600, 2)
    assert adata.uns["prospatial"]["n_features"] == {
        "control_probe": 5,
        "control_codeword": 5,
        "unassigned_codeword": 0,
        "genomic_control": 0,
        "deprecated_codeword": 0,
        "gene": N_GENES,
    }
    cells = pd.read_parquet(bundle / "cells.parquet")
    np.testing.assert_array_equal(adata.obs["control_probe_counts"], cells["control_probe_counts"])
    np.testing.assert_array_equal(adata.obs["total_counts"], cells["transcript_counts"])
    assert (adata.layers["counts"] != adata.X).nnz == 0


def test_exclude_cells_inside_region(bundle, tmp_path):
    import geopandas as gpd
    from shapely.geometry import box

    from prospatial.segment import exclude_cells

    adata = io.read_10x_table(bundle, "S1")
    x, y = adata.obsm["spatial"][:, 0], adata.obsm["spatial"][:, 1]
    cut = float(np.median(x))
    region = tmp_path / "region.geojson"
    gpd.GeoDataFrame(geometry=[box(x.min() - 1, y.min() - 1, cut, y.max() + 1)]).to_file(
        region, driver="GeoJSON"
    )
    kept = exclude_cells(adata, region)
    assert (kept.obsm["spatial"][:, 0] >= cut).all()
    assert kept.n_obs + kept.uns["prospatial"]["excluded_region"]["n_cells_removed"] == adata.n_obs
    assert 0 < kept.n_obs < adata.n_obs


def test_classify_features_by_name():
    names = [
        "ACTB",
        "NegControlProbe_1",
        "NegControlCodeword_2",
        "UnassignedCodeword_3",
        "BLANK_0001",
        "Intergenic_Region_4",
        "DeprecatedCodeword_5",
    ]
    assert list(io.classify_features(names)) == [
        "gene",
        "control_probe",
        "control_codeword",
        "unassigned_codeword",
        "unassigned_codeword",
        "genomic_control",
        "deprecated_codeword",
    ]


# ---------------------------------------------------------------- QC


def test_mad_bounds():
    lo, hi = qc.mad_bounds(np.array([1, 2, 3, 4, 5, 6, 7, 8, 9.0]), 2)
    assert lo == pytest.approx(5 - 2 * 1.4826 * 2)
    assert hi == pytest.approx(5 + 2 * 1.4826 * 2)
    assert qc.mad_bounds(np.ones(10), 3) == (-np.inf, np.inf)


def test_flag_cells_keeps_all_cells_and_flags_empty_ones(bundle):
    adata = io.read_10x_table(bundle, "S1")
    thresholds = qc.flag_cells(adata, QCConfig())
    assert adata.n_obs == 600  # nothing removed
    assert not adata.obs["qc_pass"].iloc[:40].any()  # the nearly empty cells
    assert adata.obs["qc_pass"].iloc[40:].mean() > 0.95
    assert set(adata.obs["qc_fail_reason"].cat.categories) <= {
        "pass",
        "low_counts",
        "low_genes",
        "high_control",
        "low_counts_outlier",
        "low_genes_outlier",
        "area_outlier",
    }
    assert thresholds["min_counts"] == 10


def test_area_and_control_filters(bundle):
    adata = io.read_10x_table(bundle, "S1")
    adata.obs.loc[adata.obs_names[100], "control_probe_counts"] = 500
    adata.obs.loc[adata.obs_names[101], "cell_area"] = 5000
    qc.flag_cells(adata, QCConfig(max_area=1000, mad={"enabled": False}))
    assert adata.obs["qc_fail_reason"].iloc[100] == "high_control"
    assert adata.obs["qc_fail_reason"].iloc[101] == "large_area"


def test_transcript_stats(bundle):
    stats = qc.transcript_stats(bundle, qv_threshold=20, max_row_groups=3)
    assert stats["n_transcripts"] == 5000
    assert stats["sampled_transcripts"] == 3000
    assert stats["fraction_q20"] == pytest.approx(0.8, abs=0.05)
    assert sum(stats["qv_hist"]["counts"]) == 3000


def test_sample_metrics_and_warnings(bundle, tmp_path):
    adata = io.read_10x_table(bundle, "S1")
    adata.uns["prospatial"]["xenium_dir"] = str(bundle)
    io.write_h5ad(adata, tmp_path / "cells.h5ad")
    metrics = qc.run_qc(tmp_path / "cells.h5ad", tmp_path / "qc.h5ad", tmp_path / "qc.json", QCConfig())
    assert metrics["n_cells"] == 600
    assert 0 < metrics["control_probe_rate_per_feature"] < 0.05
    assert metrics["fraction_transcripts_assigned"] == pytest.approx(0.8)  # instrument value for 10x
    assert io.read_json(tmp_path / "qc.json")["sample"] == "S1"
    strict = QCConfig(warn={"min_median_counts": 1e6})
    assert any("Median transcripts" in w for w in qc.sample_warnings(metrics, strict))


# ---------------------------------------------------------------- analysis


def test_normalize_area_and_fallback(bundle):
    adata = io.read_10x_table(bundle, "S1")
    assert analysis.normalize(adata, "area", 1000) == "area"
    row = adata.layers["counts"][50].toarray().ravel()
    expected = np.log1p(row * 1000 / adata.obs["cell_area"].iloc[50])
    np.testing.assert_allclose(adata.layers["log1p_norm"][50].toarray().ravel(), expected, rtol=1e-5)
    del adata.obs["cell_area"]
    assert analysis.normalize(adata, "area", 1000) == "total"


# ---------------------------------------------------------------- H&E


def test_he_resolve_autodetects(project):
    image, alignment = he.resolve(project["bundles"][0])
    assert image.endswith("sample_he_image.ome.tif")
    assert alignment.endswith("sample_he_imagealignment.csv")
    assert he.resolve(project["bundles"][1]) == (None, None)


def test_he_coordinate_mapping_roundtrip():
    he_px = np.array([[10.0, 20.0], [300.0, 150.0]])
    morph_px = np.c_[he_px, np.ones(2)] @ HE_MATRIX.T
    microns = morph_px[:, :2] * PIXEL_SIZE
    np.testing.assert_allclose(he.microns_to_he_pixels(microns, HE_MATRIX, PIXEL_SIZE), he_px)


def test_he_link_registered_unregistered_and_missing(project, tmp_path):
    b1, b2 = project["bundles"]
    image, alignment = he.resolve(b1)
    info = he.link_sample("S1", b1, image, alignment, tmp_path / "a.json", tmp_path / "a.png")
    assert info["linked"] and info["registered"]
    assert info["fraction_cells_inside_image"] > 0.9
    info = he.link_sample("S1", b1, image, None, tmp_path / "b.json", tmp_path / "b.png")
    assert info["linked"] and not info["registered"]
    info = he.link_sample("S2", b2, None, None, tmp_path / "c.json", tmp_path / "c.png")
    assert not info["linked"] and (tmp_path / "c.png").exists()


def test_example_config_matches_defaults():
    from pathlib import Path

    raw = yaml.safe_load((Path(__file__).parents[1] / "config" / "config.example.yaml").read_text())
    assert Config.model_validate(raw).model_dump() == Config(samples="samples.csv").model_dump()


def test_sopa_table_is_standardized_in_microns():
    """The re-segmentation path ends in the same table layout; shapes in pixels are converted to microns."""
    pytest.importorskip("sopa")
    import anndata as ad
    import geopandas as gpd
    import scipy.sparse as sp
    from shapely.geometry import box
    from spatialdata import SpatialData
    from spatialdata.models import PointsModel, ShapesModel
    from spatialdata.transformations import Scale, Translation

    from prospatial import segment

    # Outlines in pixels of a cropped image: 0.2 microns per pixel, shifted by (100, 50) pixels.
    shapes = ShapesModel.parse(
        gpd.GeoDataFrame(geometry=[box(0, 0, 10, 10)], index=["c1"]),
        transformations={"global": Translation([100, 50], axes=("x", "y"))},
    )
    points = PointsModel.parse(
        pd.DataFrame({"x": [1.0], "y": [1.0]}),
        transformations={"global": Scale([1 / 0.2, 1 / 0.2], axes=("x", "y"))},
    )
    sdata = SpatialData(shapes={"cells": shapes}, points={"transcripts": points})
    assert segment.pixels_per_micron(sdata) == pytest.approx(5)
    outlines = segment.boundaries_in_microns(sdata, "cells")
    assert outlines.total_bounds == pytest.approx([20, 10, 22, 12])
    assert outlines.area.iloc[0] == pytest.approx(4.0)

    table = ad.AnnData(X=sp.csr_matrix(np.array([[3, 1, 2]])))
    table.var_names = ["ACTB", "NegControlProbe_1", "UnassignedCodeword_2"]
    table.obs["cell_id"] = ["c1"]
    table.obs["area"] = [50.0]
    table.obsm["spatial"] = np.array([[1.0, 2.0]])
    out = io.standardize_table(table, sample="S", method="cellpose")
    assert list(out.var_names) == ["ACTB"]
    assert out.obs["control_probe_counts"].iloc[0] == 1
    assert out.obs["unassigned_codeword_counts"].iloc[0] == 2
    assert out.obs["cell_area"].iloc[0] == 50.0


# --------------------------------------------------------------------------------------------------
# hardware, external tools, output guide
# --------------------------------------------------------------------------------------------------


def test_use_gpu_follows_explicit_setting_and_detects_otherwise():
    from prospatial import device

    assert device.use_gpu(True) is True
    assert device.use_gpu(False) is False
    assert device.use_gpu("auto") is (device.best_device() != "cpu")
    assert device.describe()["device"] in {"cpu", "cuda", "mps"}


def test_tools_are_found_in_the_private_folder_and_put_on_path(tmp_path, monkeypatch):
    import os

    from prospatial import tools

    monkeypatch.setenv("PROSPATIAL_TOOLS", str(tmp_path))
    monkeypatch.setenv("PATH", "/usr/bin")
    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    assert tools.find("proseg") is None
    with pytest.raises(RuntimeError, match="prospatial tools install proseg"):
        tools.require("proseg")

    exe = tmp_path / "bin" / "proseg"
    exe.parent.mkdir()
    exe.write_text("#!/bin/sh\necho proseg 9.8.7\n")
    exe.chmod(0o755)
    assert tools.find("proseg") == exe
    assert tools.version("proseg") == "9.8.7"
    tools.activate()
    # Appended, not prepended: programs already on PATH keep priority.
    assert os.environ["PATH"].split(os.pathsep) == ["/usr/bin", str(tmp_path / "bin")]
    with pytest.raises(ValueError, match="unknown tool"):
        tools.install(["cellranger"])


def test_guide_names_every_top_level_output(project, tmp_path):
    from prospatial.config import load_config
    from prospatial.paths import Paths
    from prospatial.samples import load_samples
    from prospatial.summary import guide_text

    cfg = load_config(project["config"])
    paths = Paths(cfg.output_dir)
    text = guide_text(cfg, load_samples(cfg), paths)
    for expected in ("report_10x.html", "summary.csv", "clustered.h5ad", "cells_qc.h5ad", "run/config.yaml"):
        assert expected in text
    assert "cellpin.h5ad" not in text  # cellpin is off by default


def test_cellpin_label_column_is_found_by_name():
    from prospatial.cellpin_step import resolve_label_key

    assert resolve_label_key("auto", ["donor", "Cell_Type", "n_counts"]) == "Cell_Type"
    assert resolve_label_key("auto", ["label", "annotation"]) == "annotation"  # the more specific name wins
    assert resolve_label_key("auto", ["donor", "n_counts"]) is None
    assert resolve_label_key("my_labels", ["cell_type"]) == "my_labels"  # an explicit choice is kept
    assert resolve_label_key(None, ["cell_type"]) is None
