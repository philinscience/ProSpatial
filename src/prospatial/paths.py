"""Output layout. The CLI steps and the Snakemake workflow both take their paths from here."""

from __future__ import annotations

from pathlib import Path


class Paths:
    def __init__(self, output_dir: str | Path):
        self.root = Path(output_dir)

    # run level
    @property
    def config(self) -> Path:
        return self.root / "run" / "config.yaml"

    @property
    def samples(self) -> Path:
        return self.root / "run" / "samples.csv"

    @property
    def summary(self) -> Path:
        return self.root / "summary.csv"

    @property
    def guide(self) -> Path:
        return self.root / "README.md"

    def log(self, step: str, *parts: str) -> Path:
        return self.root / "logs" / ("__".join([step, *parts]) + ".log")

    # per sample
    def he_json(self, sample: str) -> Path:
        return self.root / "samples" / sample / "he" / "he.json"

    def he_png(self, sample: str) -> Path:
        return self.root / "samples" / sample / "he" / "he_overview.png"

    def sample_dir(self, sample: str, method: str) -> Path:
        return self.root / "samples" / sample / method

    def cells(self, sample: str, method: str) -> Path:
        return self.sample_dir(sample, method) / "cells.h5ad"

    def zarr(self, sample: str, method: str) -> Path:
        return self.sample_dir(sample, method) / "sdata.zarr"

    def explorer(self, sample: str, method: str) -> Path:
        return self.sample_dir(sample, method) / "explorer"

    def qc(self, sample: str, method: str) -> Path:
        return self.sample_dir(sample, method) / "cells_qc.h5ad"

    def qc_json(self, sample: str, method: str) -> Path:
        return self.sample_dir(sample, method) / "qc_metrics.json"

    def cellpin(self, sample: str, method: str) -> Path:
        return self.sample_dir(sample, method) / "cellpin.h5ad"

    def cellpin_json(self, sample: str, method: str) -> Path:
        return self.sample_dir(sample, method) / "cellpin.json"

    # cellpin model (one per run)
    @property
    def cellpin_model(self) -> Path:
        return self.root / "cellpin" / "model.pt"

    @property
    def cellpin_reference(self) -> Path:
        return self.root / "cellpin" / "reference.h5ad"

    @property
    def cellpin_train_json(self) -> Path:
        return self.root / "cellpin" / "train.json"

    # per method
    def analysis(self, method: str) -> Path:
        return self.root / "analysis" / method / "clustered.h5ad"

    def markers(self, method: str) -> Path:
        return self.root / "analysis" / method / "markers.csv"

    def cell_types(self, method: str) -> Path:
        return self.root / "analysis" / method / "cell_types.csv"

    def cell_type_markers(self, method: str) -> Path:
        return self.root / "analysis" / method / "cell_type_markers.csv"

    def report(self, method: str) -> Path:
        return self.root / f"report_{method}.html"
