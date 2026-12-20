# Running your own samples

## One sample

```bash
prospatial run --input /data/output-XETG00050__0082238__89__20260129__093907 --output results --cores 8
```

The default segmentation, Cellpose on DAPI, takes hours per slide on a CPU and far less on a GPU. For
a quick first report that uses the cells shipped by the instrument, add `--methods 10x`.

## Several samples

Point `--input` at a folder that contains the Xenium output folders:

```bash
prospatial run --input /data/my_xenium_run --output results --cores 16
```

Sample names come from the folder names: `output-XETG00050__0021612__CSC391__20240711__111517` becomes
`CSC391`. If two slides carry the same region name, the full folder name is used.

## With metadata, H&E images or your own settings

```bash
prospatial init --input /data/my_xenium_run --dest my_project   # writes config.yaml and samples.csv
```

Edit `my_project/samples.csv`. It has one row per sample; add any columns you like:

| sample | path | he_image | he_alignment | condition | patient |
|---|---|---|---|---|---|
| CSC391 | /data/.../CSC391 | | | tumour | P1 |
| CSC392 | /data/.../CSC392 | /data/he/CSC392.ome.tif | /data/he/CSC392_alignment.csv | normal | P1 |

| Column | Meaning |
|---|---|
| `path` | The Xenium output folder. The only required column. |
| `sample` | A unique name. Taken from the folder name if left out. |
| `he_image`, `he_alignment` | Optional [H&E image](he.md) and its alignment file. |
| `exclude_region` | Optional GeoJSON file with polygons in Xenium coordinates (microns), for example tissue that belongs to another sample. Cells whose centroid lies inside are removed at segmentation, whatever the method; `cells.h5ad` records how many (`uns["prospatial"]["excluded_region"]`). The SpatialData zarr keeps every outline. |
| anything else | Metadata. Copied to every cell and shown in the report. |

Metadata can also sit in a separate table with a `sample` column; name it under `metadata:` in the
config. Paths may be relative to the folder of the sample sheet.

Then check and run:

```bash
prospatial validate -c my_project/config.yaml     # checks everything, runs nothing
prospatial run -c my_project/config.yaml --cores 16
```

`config.yaml` only needs the settings you want to change. See [all settings](configuration.md).

## What the workflow does

1. **segment**: segments the cells (by default with Cellpose on the DAPI stain) and builds one cell
   table per sample, in the same layout for every segmentation method.
2. **he**: records the H&E link and draws an overview.
3. **qc**: marks cells that fail and computes sample metrics. See [Quality control](qc.md).
4. **cellpin** (only when switched on): trains on the reference once, then processes each sample.
5. **analyze**: merges the cells that passed QC, adds metadata, normalises, computes UMAP, clusters
   and marker genes.
6. **report** and **summary**: write the report, `summary.csv` and the README of the results folder.

## Normalisation

By default counts are divided by cell area (counts per 1000 µm²) and log-transformed. In imaging data
large cells collect more transcripts, and cell size differs between cell types, so dividing by the
total count per cell can remove real differences. Set `analysis.normalization: total` for the
classical total-count normalisation.

## Embedding: PCA or scVI

Clusters and UMAP are computed on an embedding of the cells. There are two choices:

| Setting | Embedding | Batch correction across samples |
|---|---|---|
| default | PCA of the normalised counts | none |
| `analysis.embedding: scvi` | scVI latent space | yes, for `analysis.scvi.batch_key` (default `sample`) |

```yaml
analysis:
  embedding: scvi
  scvi:
    batch_key: sample        # or a metadata column, for example slide or patient
```

When [cellpin](cellpin.md) is switched on, its embedding is used in place of PCA.

scVI needs an extra install: `uv pip install -e ".[scvi]"`. It trains on the raw counts of the cells
that passed QC; a GPU makes it much faster. The latent space is stored in `obsm["X_scVI"]`. If both
scVI and cellpin are switched on, scVI is used for clustering and cellpin still adds its labels and
imputed expression.

Correcting for `sample` also removes real differences between samples when each sample is its own
condition. Choose the batch column with that in mind.

## Limits to keep in mind

- With the default PCA there is no batch correction across samples.
- QC and warning thresholds are starting values. Tune them to your tissue and panel.
