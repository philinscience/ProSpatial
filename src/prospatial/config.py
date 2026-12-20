"""Validated run configuration.

Every key has a default, so a config file only needs to state what differs.
Unknown keys are rejected, which catches typos before a long run starts.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any, Literal, get_args

import yaml
from pydantic import BaseModel, ConfigDict, Field, model_validator

from prospatial.device import GpuSetting

SegmentationMethod = Literal["10x", "cellpose_dapi", "cellpose", "proseg", "baysor"]
SEGMENTATION_METHODS: tuple[str, ...] = get_args(SegmentationMethod)


class _Model(BaseModel):
    model_config = ConfigDict(extra="forbid", validate_assignment=True)


class CellposeConfig(_Model):
    """Settings shared by ``cellpose_dapi`` (always DAPI only) and ``cellpose`` (the channels below)."""

    # Stains for the `cellpose` method: one channel, or [cytoplasm or boundary stain, nuclear stain].
    channels: list[str] = ["DAPI"]
    diameter: int = 30
    flow_threshold: float = 2.0
    cellprob_threshold: float = -6.0
    min_area: int = 400  # pixels squared (400 is about 18 square microns)
    gpu: GpuSetting = "auto"  # "auto" uses a GPU (NVIDIA or Apple Silicon) when one is present
    # None = the default of the installed cellpose (cellpose 4: "cpsam"; cellpose 3: sopa's "cyto3").
    pretrained_model: str | None = None
    patch_width_pixel: int = 6000
    patch_overlap_pixel: int = 150


class ProsegConfig(_Model):
    # "auto" uses the 10x segmentation as the prior, as sopa recommends.
    prior_shapes_key: str = "auto"
    command_line_suffix: str = ""
    # "polygons": count transcripts inside the proseg cell outlines, like every other method (keeps
    # the control probes needed for QC). "proseg": keep proseg's own counts (no control features).
    counts: Literal["polygons", "proseg"] = "polygons"


class BaysorConfig(_Model):
    patch_width_microns: float = 1000
    patch_overlap_microns: float = 20
    prior_shapes_key: str | None = "auto"
    # Passed to sopa.segmentation.baysor(config=...); a dict or a path to a toml file.
    config: dict[str, Any] | str | None = None


class SegmentationConfig(_Model):
    # Default: Cellpose on the DAPI stain. "10x" uses the segmentation shipped in the Xenium output
    # (no re-segmentation, takes seconds).
    methods: list[SegmentationMethod] = ["cellpose_dapi"]
    qv_threshold: int = Field(
        20, ge=0, description="Transcripts below this Q-score are not assigned to cells"
    )
    min_transcripts: int = Field(
        10, ge=0, description="Cells below this are dropped at aggregation (sopa methods)"
    )
    cellpose: CellposeConfig = CellposeConfig()
    proseg: ProsegConfig = ProsegConfig()
    baysor: BaysorConfig = BaysorConfig()

    @model_validator(mode="after")
    def _unique(self):
        if not self.methods:
            raise ValueError("segmentation.methods must name at least one method")
        if len(set(self.methods)) != len(self.methods):
            raise ValueError("segmentation.methods contains duplicates")
        return self


class MadConfig(_Model):
    """Per-sample adaptive outlier detection on the log scale."""

    enabled: bool = True
    nmads: float = Field(5.0, gt=0)


class QCWarnConfig(_Model):
    """Sample-level thresholds. Crossing one raises a warning in the report; nothing is removed."""

    min_median_counts: float = 50
    min_median_genes: float = 20
    max_control_probe_rate: float = 0.02
    max_control_codeword_rate: float = 0.02
    min_fraction_q20: float = 0.75
    min_fraction_assigned: float = 0.5
    min_fraction_cells_passing: float = 0.7


class QCConfig(_Model):
    min_counts: int = Field(10, ge=0)
    min_genes: int = Field(5, ge=0)
    max_control_fraction: float = Field(0.05, ge=0, le=1)
    min_area: float | None = None
    max_area: float | None = None
    mad: MadConfig = MadConfig()
    # Read Q-scores from transcripts.parquet (sampled). Disable for very slow storage.
    transcript_qv: bool = True
    warn: QCWarnConfig = QCWarnConfig()


Accelerator = Literal["auto", "cpu", "cuda", "mps"]


class ScviConfig(_Model):
    """Settings for ``analysis.embedding: scvi`` (needs the ``scvi`` extra)."""

    # obs column whose effect is removed: "sample", or a metadata column such as a slide or patient.
    # null trains without batch correction.
    batch_key: str | None = "sample"
    n_latent: int = Field(30, ge=2)
    n_layers: int = Field(2, ge=1)
    gene_likelihood: Literal["nb", "zinb", "poisson"] = "nb"
    max_epochs: int | None = None  # null = chosen by scvi-tools from the number of cells
    accelerator: Accelerator = "auto"


class AnalysisConfig(_Model):
    # "area" divides counts by cell area (robust to cell-size differences in imaging data),
    # "total" is classical library-size normalisation.
    normalization: Literal["area", "total"] = "area"
    target_sum: float = 1000
    # What clustering and UMAP are computed on. "pca": PCA of the normalised counts, no batch
    # correction. "scvi": scVI latent space, corrected for `scvi.batch_key`. When cellpin is on,
    # its embedding is used unless this is set to "scvi".
    embedding: Literal["pca", "scvi"] = "pca"
    scvi: ScviConfig = ScviConfig()
    n_pcs: int = Field(30, ge=2)
    n_neighbors: int = Field(15, ge=2)
    resolutions: list[float] = [0.2, 0.5, 1.0]
    report_resolution: float | None = None  # default: the middle resolution
    n_markers: int = Field(10, ge=1)
    seed: int = 0


class CellpinConfig(_Model):
    """Optional reference-based embedding, denoising and label transfer. Off by default."""

    enabled: bool = False
    reference: Path | None = None
    counts_layer: str | None = "counts"  # None = reference .X holds raw counts
    gene_symbols: str | None = None  # reference var column to use as gene names
    batch_key: str | None = None
    # Reference obs column with cell-type labels. "auto" finds a column with a usual name
    # (cell_type, annotation, ...); null switches label transfer off.
    label_key: str | None = "auto"
    n_hvg: int = Field(2000, ge=0)
    max_reference_cells: int | None = None
    batch_size: int | None = None  # default: 512 above 30k reference cells, else 256
    pretrain_epochs: int = 50
    train_epochs: int = 60
    impute: bool = True  # False = embedding (and labels) only, much faster
    return_var: bool = False
    conf_threshold: float = Field(0.5, ge=0, le=1)
    accelerator: Accelerator = "auto"
    seed: int = 0
    model_config_overrides: dict[str, Any] = {}

    @model_validator(mode="after")
    def _needs_reference(self):
        if self.enabled and self.reference is None:
            raise ValueError("cellpin.enabled is true but cellpin.reference is not set")
        return self


class HEConfig(_Model):
    thumbnail_max_px: int = Field(2000, ge=256)
    overlay_max_cells: int = Field(50000, ge=0)


class OutputsConfig(_Model):
    # Write a SpatialData zarr per sample and method (images, transcripts, shapes, H&E).
    # Needs several GB per sample; the 10x method does not need it for QC and analysis.
    spatialdata: bool = False
    # Write a Xenium Explorer bundle for re-segmented samples (sopa methods only).
    explorer: bool = False


class Config(_Model):
    run_id: str = "xenium_run"
    # Exactly one of samples / input:
    samples: Path | None = None  # sample sheet (csv/tsv)
    input: Path | None = None  # one Xenium output folder, or a folder to scan for them
    exclude: list[str] = []  # folder or sample names to skip when scanning `input`
    metadata: Path | None = None  # optional table keyed by `sample`
    output_dir: Path = Path("results")
    segmentation: SegmentationConfig = SegmentationConfig()
    qc: QCConfig = QCConfig()
    analysis: AnalysisConfig = AnalysisConfig()
    cellpin: CellpinConfig = CellpinConfig()
    he: HEConfig = HEConfig()
    outputs: OutputsConfig = OutputsConfig()

    @model_validator(mode="after")
    def _one_source(self):
        if (self.samples is None) == (self.input is None):
            raise ValueError("set exactly one of `samples` (sample sheet) or `input` (Xenium folder)")
        return self


_PATH_KEYS = [
    ("samples",),
    ("input",),
    ("metadata",),
    ("output_dir",),
    ("cellpin", "reference"),
    ("segmentation", "baysor", "config"),
]


def load_config(path: str | Path, overrides: dict[str, Any] | None = None) -> Config:
    """Load a YAML config. Relative paths are resolved against the config file's folder."""
    path = Path(path).expanduser().resolve()
    with path.open() as fh:
        raw = yaml.safe_load(fh) or {}
    if not isinstance(raw, dict):
        raise ValueError(f"{path}: expected a mapping at the top level")
    for key, value in (overrides or {}).items():
        raw[key] = value
    for keys in _PATH_KEYS:
        node = raw
        for key in keys[:-1]:
            node = node.get(key) if isinstance(node, dict) else None
        # Only strings are paths: `segmentation.baysor.config` may also be an inline mapping.
        if isinstance(node, dict) and isinstance(node.get(keys[-1]), str):
            p = Path(str(node[keys[-1]])).expanduser()
            node[keys[-1]] = str(p if p.is_absolute() else (path.parent / p).resolve())
    return Config.model_validate(raw)


def dump_config(cfg: Config, path: str | Path) -> None:
    """Write the fully resolved config, so a run records exactly what it used."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as fh:
        yaml.safe_dump(cfg.model_dump(mode="json"), fh, sort_keys=False)
