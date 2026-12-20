"""End-to-end runs of the workflow on synthetic data."""

from __future__ import annotations

import importlib.util
import subprocess
import sys

import anndata as ad
import pandas as pd
import pytest
import yaml
from conftest import make_reference

from prospatial import io

pytestmark = pytest.mark.slow


def prospatial(*args, check=True):
    result = subprocess.run(
        [sys.executable, "-m", "prospatial.cli", *map(str, args)], capture_output=True, text=True
    )
    if check and result.returncode != 0:
        raise AssertionError(
            f"prospatial {' '.join(map(str, args))} failed:\n{result.stdout[-3000:]}\n{result.stderr[-3000:]}"
        )
    return result


def test_single_sample_without_config(bundle, tmp_path):
    out = tmp_path / "out"
    prospatial("run", "--input", bundle, "--output", out, "--methods", "10x", "--cores", 2)
    report = out / "report_10x.html"
    assert report.exists()
    html = report.read_text()
    assert (
        "S1" in html and "No H&amp;E image linked" in html and "cellpin" not in html.split("Run details")[0]
    )
    adata = ad.read_h5ad(out / "analysis" / "10x" / "clustered.h5ad")
    assert adata.uns["prospatial"]["use_rep"] == "X_pca"
    assert adata.obs["qc_pass"].all()
    qc_table = ad.read_h5ad(out / "samples" / "S1" / "10x" / "cells_qc.h5ad")
    assert qc_table.n_obs == 600 and not qc_table.obs["qc_pass"].all()  # failing cells are kept, flagged


def test_multi_sample_with_metadata_and_he(project):
    prospatial("validate", "-c", project["config"])
    dry = prospatial("run", "-c", project["config"], "--cores", 2, "--dry-run")
    assert "cellpin" not in dry.stdout
    prospatial("run", "-c", project["config"], "--cores", 2)
    out = project["tmp"] / "results"
    adata = ad.read_h5ad(out / "analysis" / "10x" / "clustered.h5ad")
    assert set(adata.obs["sample"]) == {"S1", "S2"}
    assert set(adata.obs["condition"]) == {"control", "treated"}
    assert adata.obs.groupby("sample", observed=True)["age"].first().to_dict() == {"S1": 61, "S2": 58}
    assert {"leiden_0.3", "leiden_0.8"} <= set(adata.obs.columns)
    markers = pd.read_csv(out / "analysis" / "10x" / "markers.csv")
    assert set(markers["resolution"]) == {0.3, 0.8}
    he1 = io.read_json(out / "samples" / "S1" / "he" / "he.json")
    he2 = io.read_json(out / "samples" / "S2" / "he" / "he.json")
    assert he1["registered"] and not he2["linked"]
    html = (out / "report_10x.html").read_text()
    assert "Sample comparison" in html and "Metadata" not in html.split("Clustering")[0]
    assert "registered with" in html
    # a second run has nothing to do
    again = prospatial("run", "-c", project["config"], "--cores", 2)
    assert "Nothing to be done" in again.stdout + again.stderr


def test_until_qc_stops_early(project):
    prospatial("run", "-c", project["config"], "--cores", 2, "--until", "qc")
    out = project["tmp"] / "results"
    assert (out / "samples" / "S1" / "10x" / "qc_metrics.json").exists()
    assert not (out / "analysis").exists()


@pytest.mark.cellpin
@pytest.mark.skipif(importlib.util.find_spec("cellpin") is None, reason="cellpin extra not installed")
def test_cellpin_with_reference(project):
    reference = make_reference(project["tmp"] / "reference.h5ad")
    raw = dict(project["raw"])
    raw["cellpin"] = {
        "enabled": True,
        "reference": str(reference),
        "counts_layer": "counts",
        # label_key is left at "auto": the reference column "cell_type" must be found on its own.
        "batch_key": "donor",
        "n_hvg": 50,
        "pretrain_epochs": 20,
        "train_epochs": 20,
        "accelerator": "cpu",
        "model_config_overrides": {"n_hidden": 64, "n_latent": 16, "encoder_layers": 2},
    }
    project["config"].write_text(yaml.safe_dump(raw))
    prospatial("run", "-c", project["config"], "--cores", 2)
    out = project["tmp"] / "results"
    train = io.read_json(out / "cellpin" / "train.json")
    assert train["n_panel_genes_in_reference"] == 60
    sample = ad.read_h5ad(out / "samples" / "S1" / "10x" / "cellpin.h5ad")
    assert sample.n_vars > 60  # panel plus imputed genes
    assert sample.var["is_measured"].sum() == 60
    assert {"counts", "imputed", "imputed_norm", "log1p_norm"} <= set(sample.layers)
    assert sample.obsm["X_cellpin"].shape[1] == 16
    assert "cellpin_annotation" in sample.obs
    info = io.read_json(out / "samples" / "S1" / "10x" / "cellpin.json")
    # A tiny model trained for seconds: this checks the plumbing, not model quality. The exact value
    # differs between machines (0.10 to 0.27 seen), so only its sign is asserted.
    assert info["measured_vs_imputed_pearson"]["median"] > 0
    assert (sample.obs["cellpin_annotation"] != "Unknown").mean() > 0.8
    adata = ad.read_h5ad(out / "analysis" / "10x" / "clustered.h5ad")
    assert adata.uns["prospatial"]["use_rep"] == "X_cellpin"
    assert adata.n_vars == 60  # the merged analysis table keeps the measured panel only
    assert "cellpin_annotation" in adata.obs
    html = (out / "report_10x.html").read_text()
    assert "<h2>cellpin</h2>" in html and "model estimates" in html

    # An annotated reference ships the annotation: per-cell labels, a per-cell-type table and markers.
    assert train["label_key"] == "cell_type"
    cell_types = pd.read_csv(out / "analysis" / "10x" / "cell_types.csv")
    assert cell_types["cells"].sum() == adata.n_obs
    assert cell_types["percent_of_cells"].sum() == pytest.approx(100)
    assert {
        "median_certainty",
        "median_transcripts",
        "median_area_um2",
        "top_markers",
        "cells_S1",
        "cells_S2",
    } <= set(cell_types.columns)
    known = cell_types[cell_types["cell_type"] != "Unknown"]
    assert set(known["cell_type"]) <= set(ad.read_h5ad(reference, backed="r").obs["cell_type"].astype(str))
    markers = pd.read_csv(out / "analysis" / "10x" / "cell_type_markers.csv")
    assert set(markers["cell_type"]) <= set(cell_types["cell_type"])
    assert "<h2>Cell types</h2>" in html
    assert "cell_types.csv" in (out / "README.md").read_text()


@pytest.mark.scvi
@pytest.mark.skipif(importlib.util.find_spec("scvi") is None, reason="scvi extra not installed")
def test_scvi_embedding_replaces_pca(project):
    raw = dict(project["raw"])
    raw["analysis"] = {**raw["analysis"], "embedding": "scvi", "scvi": {"max_epochs": 3, "n_latent": 5}}
    with project["config"].open("w") as fh:
        yaml.safe_dump(raw, fh)
    prospatial("run", "-c", project["config"], "--cores", 2)
    out = project["tmp"] / "results"
    adata = ad.read_h5ad(out / "analysis" / "10x" / "clustered.h5ad")
    assert adata.obsm["X_scVI"].shape == (adata.n_obs, 5)
    assert adata.uns["prospatial"]["use_rep"] == "X_scVI"
    assert adata.uns["prospatial"]["batch_key"] == "sample"
    assert "X_pca" not in adata.obsm
    assert "scVI latent space, corrected for" in (out / "report_10x.html").read_text()
