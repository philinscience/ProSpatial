# Changelog

## Unreleased

- Sample sheet column `exclude_region`: a GeoJSON polygon in microns; cells whose centroid lies
  inside are removed at segmentation (for tissue of another sample on the same slide, folds, debris).

## 0.1.0

First release. ProSpatial replaces the collection of snakefiles and scripts in the earlier `Xenium_TB`
repository with one installable package.

- The `prospatial` command and one Snakemake workflow, for one sample or many, with optional metadata.
- Settings and sample sheet are checked before anything runs.
- Segmentation with Cellpose 4 (`cellpose_dapi` on DAPI only, the default; `cellpose` on stains of
  your choice), proseg, Baysor or the cells shipped by the instrument, through the
  sopa Python API. `prospatial tools install` sets up proseg and Baysor.
- `prospatial compare`: head-to-head comparison of the segmentation methods on one square of a sample.
- QC that marks cells instead of deleting them: fixed floors, control-count ceiling, per-sample
  adaptive outliers, control-probe rates, transcript Q-scores, sample-level warnings.
- Optional cellpin step (embedding, imputation, label transfer) with a reference. Off by default.
  An annotated reference also gives a cell type per cell, a per-cell-type QC table and markers.
- Optional scVI embedding with batch correction, as an alternative to PCA.
- scVI integration from the old pipeline is available again as `analysis.embedding: scvi`.
- Optional H&E image per sample, with a registration check in the report.
- One HTML report per run and segmentation method, plus `summary.csv` and a README in every results
  folder that explains its files.
- A GPU (NVIDIA or Apple Silicon) is detected and used automatically; none is required.
  `prospatial doctor` shows what a machine offers.
- `prospatial example` downloads a small public dataset; the documentation tutorial runs on it.
