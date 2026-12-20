# Understanding the results

Every results folder contains a `README.md` that lists its files. This page is the general version.

```text
results/
├── report_cellpose_dapi.html   ← open this first
├── summary.csv                ← one row per sample: the key numbers
├── README.md                  ← what every file is
├── analysis/cellpose_dapi/
│   ├── clustered.h5ad         ← all samples, cells that passed QC: use this for analysis
│   └── markers.csv
├── samples/<sample>/cellpose_dapi/
│   ├── cells_qc.h5ad          ← every cell of the sample, with QC result
│   ├── qc_metrics.json
│   └── cells.h5ad             ← before QC
├── samples/<sample>/he/       ← H&E link and overview
├── run/                       ← the settings and samples this run used
└── logs/                      ← one log per step
```

`cellpose_dapi` is the segmentation method (the default). With several methods, each has its own
report and folders.

## The three files most people need

| File | Open with | Content |
|---|---|---|
| `report_<method>.html` | a browser | Warnings, sample table, QC plots, UMAPs, clusters, markers, tissue maps. |
| `summary.csv` | Excel, R, pandas | Per sample: cells, cells passing QC, medians, control rates, warnings, your metadata. |
| `analysis/<method>/clustered.h5ad` | scanpy, anndata, Seurat (via conversion) | The cells that passed QC, ready for analysis. |

## Inside the `.h5ad` files

| Where | Content |
|---|---|
| `X` | Normalised, log-transformed expression in `clustered.h5ad`. Raw counts in the per-sample files. |
| `layers["counts"]` | Raw transcript counts per cell and gene. Never modified. |
| `obs["sample"]` and your metadata columns | The sample of each cell and what you wrote in the sample sheet. |
| `obs["total_counts"]`, `obs["n_genes"]`, `obs["cell_area"]` | Transcripts, detected genes and area (µm²) per cell. |
| `obs["qc_pass"]`, `obs["qc_fail_reason"]` | Whether the cell passed QC and the first rule it failed. |
| `obs["leiden_0.5"]` | Cluster at resolution 0.5; one column per resolution. |
| `obs["*_counts"]` | Control probe and codeword counts per cell. These are not part of `X`. |
| `obsm["spatial"]` | Position of the cell on the slide, in microns. |
| `obsm["X_umap"]` | UMAP coordinates. |
| `obsm["X_scVI"]`, `obsm["X_cellpin"]` | The scVI or cellpin embedding, when used. |
| `obs["cellpin_annotation"]` | Cell type from an annotated cellpin reference, see [cellpin](cellpin.md). |

```python
import anndata as ad
import scanpy as sc

adata = ad.read_h5ad("results/analysis/cellpose_dapi/clustered.h5ad")
sc.pl.umap(adata, color=["leiden_0.5", "sample"])
sc.pl.embedding(adata, basis="spatial", color="leiden_0.5")

all_cells = ad.read_h5ad("results/samples/S1/cellpose_dapi/cells_qc.h5ad")  # includes cells that failed QC
all_cells.obs["qc_fail_reason"].value_counts()
```

## When a step fails

`prospatial run` prints which step failed. Its log is in `logs/`, named after the step, the sample and
the method, for example `logs/qc__S1__cellpose_dapi.log`. After fixing the cause, run the same command again:
finished steps are not repeated.
