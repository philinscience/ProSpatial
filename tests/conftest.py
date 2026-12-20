"""Synthetic Xenium output folders, small enough to run the whole workflow in a test."""

from __future__ import annotations

import json
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp
import yaml

N_GENES = 60
N_TYPES = 3
PIXEL_SIZE = 0.2125
# H&E pixel -> morphology pixel: the H&E image is 4x coarser and shifted.
HE_MATRIX = np.array([[4.0, 0.0, 100.0], [0.0, 4.0, 50.0], [0.0, 0.0, 1.0]])


def gene_names() -> list[str]:
    return [f"GENE{i:03d}" for i in range(N_GENES)]


def type_profiles(n_genes: int, rng: np.random.Generator, n_types: int = N_TYPES) -> np.ndarray:
    """Mean expression per cell type: a low background plus a block of marker genes per type."""
    profiles = rng.gamma(0.3, 0.3, size=(n_types, n_genes))
    block = n_genes // n_types
    for t in range(n_types):
        profiles[t, t * block : (t + 1) * block] += rng.uniform(2, 6, size=block)
    return profiles


def make_bundle(
    folder: Path, n_cells: int = 600, seed: int = 0, with_he: bool = False, n_empty: int = 40
) -> Path:
    """Write the files of a Xenium output folder that the pipeline reads."""
    rng = np.random.default_rng(seed)
    folder.mkdir(parents=True, exist_ok=True)
    genes = gene_names()
    probes = [f"NegControlProbe_{i:05d}" for i in range(5)]
    codewords = [f"NegControlCodeword_{i:04d}" for i in range(5)]
    features = genes + probes + codewords
    feature_types = (
        ["Gene Expression"] * N_GENES + ["Negative Control Probe"] * 5 + ["Negative Control Codeword"] * 5
    )

    profiles = type_profiles(N_GENES, np.random.default_rng(123))  # same biology in every sample
    cell_type = rng.integers(0, N_TYPES, n_cells)
    size = rng.lognormal(0, 0.3, n_cells)
    counts = rng.poisson(profiles[cell_type] * size[:, None])
    n_empty = min(n_empty, n_cells // 4)
    counts[:n_empty] = rng.poisson(0.02, size=(n_empty, N_GENES))  # nearly empty cells, should fail QC
    controls = rng.poisson(0.01, size=(n_cells, 10))
    matrix = sp.csc_matrix(np.hstack([counts, controls]).T.astype(np.int32))  # features x cells
    cell_ids = np.array([f"cell{i:05d}-1" for i in range(n_cells)])

    with h5py.File(folder / "cell_feature_matrix.h5", "w") as f:
        m = f.create_group("matrix")
        m["barcodes"] = cell_ids.astype("S")
        m["data"] = matrix.data
        m["indices"] = matrix.indices.astype(np.int64)
        m["indptr"] = matrix.indptr.astype(np.int64)
        m["shape"] = np.array(matrix.shape, dtype=np.int32)
        feats = m.create_group("features")
        feats["name"] = np.array(features, dtype="S")
        feats["id"] = np.array([f"ID_{n}" for n in features], dtype="S")
        feats["feature_type"] = np.array(feature_types, dtype="S")
        feats["genome"] = np.array(["Unknown"] * len(features), dtype="S")

    # Cell types occupy different x ranges, so tissue maps show structure.
    x = rng.uniform(0, 150, n_cells) + 150 * cell_type
    y = rng.uniform(0, 300, n_cells)
    area = 60 * size
    cells = pd.DataFrame(
        {
            "cell_id": cell_ids,
            "x_centroid": x,
            "y_centroid": y,
            "transcript_counts": counts.sum(1),
            "control_probe_counts": controls[:, :5].sum(1),
            "control_codeword_counts": controls[:, 5:].sum(1),
            "unassigned_codeword_counts": 0,
            "deprecated_codeword_counts": 0,
            "genomic_control_counts": 0,
            "total_counts": counts.sum(1) + controls.sum(1),
            "cell_area": area,
            "nucleus_area": area * 0.4,
        }
    )
    cells.to_parquet(folder / "cells.parquet")

    n_tx = 5000
    transcripts = pd.DataFrame(
        {
            "transcript_id": np.arange(n_tx, dtype=np.uint64),
            "cell_id": rng.choice(np.append(cell_ids[:50], "UNASSIGNED"), n_tx),
            "feature_name": rng.choice(genes, n_tx),
            "x_location": rng.uniform(0, 450, n_tx).astype(np.float32),
            "y_location": rng.uniform(0, 300, n_tx).astype(np.float32),
            "z_location": np.zeros(n_tx, dtype=np.float32),
            "qv": rng.choice([10.0, 25.0, 40.0], n_tx, p=[0.2, 0.2, 0.6]).astype(np.float32),
        }
    )
    transcripts.to_parquet(folder / "transcripts.parquet", row_group_size=1000)

    with (folder / "experiment.xenium").open("w") as fh:
        json.dump({"pixel_size": PIXEL_SIZE, "region_name": folder.name, "panel_name": "synthetic"}, fh)
    pd.DataFrame(
        [
            {
                "panel_name": "synthetic",
                "fraction_transcripts_assigned": 0.8,
                "fraction_transcripts_decoded_q20": 0.8,
            }
        ]
    ).to_csv(folder / "metrics_summary.csv", index=False)

    if with_he:
        import tifffile

        # Morphology extent in pixels, mapped back through the alignment matrix.
        he = np.full((500, 600, 3), 235, dtype=np.uint8)
        he[100:300, 100:400] = (200, 120, 170)
        tifffile.imwrite(folder / "sample_he_image.ome.tif", he, photometric="rgb")
        pd.DataFrame(HE_MATRIX).to_csv(folder / "sample_he_imagealignment.csv", header=False, index=False)
    return folder


def make_reference(path: Path, n_cells: int = 1500, n_extra_genes: int = 90, seed: int = 1) -> Path:
    """A single-cell reference with the same cell types as the synthetic bundles, plus unmeasured genes."""
    rng = np.random.default_rng(seed)
    panel_profiles = type_profiles(N_GENES, np.random.default_rng(123))
    extra_profiles = type_profiles(n_extra_genes, np.random.default_rng(456))
    profiles = np.hstack([panel_profiles, extra_profiles])
    cell_type = rng.integers(0, N_TYPES, n_cells)
    size = rng.lognormal(0, 0.3, n_cells)
    counts = rng.poisson(profiles[cell_type] * size[:, None] * 2)
    adata = ad.AnnData(X=sp.csr_matrix(np.log1p(counts).astype(np.float32)))
    adata.layers["counts"] = sp.csr_matrix(counts.astype(np.float32))
    adata.var_names = gene_names() + [f"EXTRA{i:03d}" for i in range(n_extra_genes)]
    adata.obs_names = [f"ref{i}" for i in range(n_cells)]
    adata.obs["cell_type"] = pd.Categorical([f"type{t}" for t in cell_type])
    adata.obs["donor"] = pd.Categorical(rng.choice(["d1", "d2"], n_cells))
    adata.write_h5ad(path)
    return path


@pytest.fixture
def bundle(tmp_path) -> Path:
    return make_bundle(tmp_path / "output-XETG00001__0001__S1__20260101__120000", seed=0)


@pytest.fixture
def project(tmp_path) -> dict:
    """Two samples with metadata; the first has an H&E image with an alignment file."""
    root = tmp_path / "raw"
    b1 = make_bundle(root / "output-XETG00001__0001__S1__20260101__120000", seed=0, with_he=True)
    b2 = make_bundle(root / "output-XETG00001__0001__S2__20260101__120000", seed=1)
    sheet = tmp_path / "samples.csv"
    pd.DataFrame(
        {
            "sample": ["S1", "S2"],
            "path": [str(b1), str(b2)],
            "condition": ["control", "treated"],
            "age": [61, 58],
        }
    ).to_csv(sheet, index=False)
    config = tmp_path / "config.yaml"
    raw = {
        "run_id": "test_run",
        "samples": "samples.csv",
        "output_dir": "results",
        # The synthetic bundles have no images, so the tests use the shipped segmentation.
        "segmentation": {"methods": ["10x"]},
        "analysis": {"n_pcs": 10, "resolutions": [0.3, 0.8]},
    }
    with config.open("w") as fh:
        yaml.safe_dump(raw, fh)
    return {"root": root, "config": config, "sheet": sheet, "tmp": tmp_path, "raw": raw, "bundles": [b1, b2]}
