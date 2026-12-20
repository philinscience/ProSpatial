# Tutorial on public data

This tutorial runs ProSpatial on a small public dataset: two fields of view of human lung, measured
with the Xenium human lung panel (289 genes) and published by 10x Genomics. Everything shown here was
produced by the commands on this page, on a Linux machine without a GPU.

You need a working [installation](install.md), about 2 GB of disk space and, without a GPU, about 45 minutes (most of it Cellpose).

## 1. Get the data

```bash
prospatial example --dest data
```

This downloads 280 MB and unpacks them to `data/Xenium_V1_human_Lung_2fov`, a normal Xenium output
folder.

## 2. Run the workflow

```bash
prospatial run --input data/Xenium_V1_human_Lung_2fov --output results --cores 8
```

The default segmentation is Cellpose on the DAPI stain. On the CPU-only machine that built this page it took 36 minutes with 16 cores; with a GPU it is much faster. For a first look in under a minute, add `--methods 10x` to use the cells shipped by the instrument. It ends with:

```text
Done. Results are in /home/user/results
  Report   /home/user/results/report_cellpose_dapi.html
  Summary  /home/user/results/summary.csv
  Guide    /home/user/results/README.md   (what every file is)
```

## 3. Read the report

Open `results/report_cellpose_dapi.html` in a browser, or look at the
[report produced by this tutorial](examples/report_cellpose_dapi.html).

The top of the report gives the totals. For this dataset:

| | |
|---|---|
| Cells detected | 11,212 |
| Cells passing QC | 11,208 (over 99.9%) |
| Genes in panel | 289 |
| Median transcripts per cell | 55 |
| Median genes per cell | 24 |
| Clusters at resolution 0.5 | 4 |

Below the totals come warnings (none here), the QC plots, the UMAP with clusters, marker genes, and
maps of the tissue:

![UMAP coloured by cluster](assets/report_umap.png){ width="560" }

![Tissue map coloured by cluster](assets/report_tissue.png){ width="640" }

## 4. Use the results

`results/README.md` lists every file ([explained here](outputs.md)). The file for further analysis is
`results/analysis/cellpose_dapi/clustered.h5ad`:

```python
import anndata as ad
import scanpy as sc

adata = ad.read_h5ad("results/analysis/cellpose_dapi/clustered.h5ad")
print(adata)
sc.pl.umap(adata, color="leiden_0.5")
sc.pl.embedding(adata, basis="spatial", color="leiden_0.5")
```

`results/summary.csv` has one row per sample with the same key numbers as the report.

## 5. Compare segmentation methods on one square

The report above used the default segmentation, Cellpose on DAPI. To see how it compares with the
cells shipped by the instrument, proseg and Baysor on the same tissue, run them all on one small square:

```bash
prospatial tools install          # once: installs proseg and Baysor
prospatial compare --input data/Xenium_V1_human_Lung_2fov --output comparison
```

On this machine (CPU only) that took 6 minutes. Open `comparison/comparison.html`, or look at the
[comparison produced by this tutorial](examples/comparison.html).

ProSpatial chose a 400 µm square of dense tissue and ran all four methods on it:

![Outlines of all four methods on the whole square](assets/compare_overview.png)

The close-up shows the central 100 µm. Grey is the nuclear stain, white dots are transcripts:

![Outlines of all four methods, close-up](assets/compare_closeup.png)

The table from the report:

| Method | Cells | Median transcripts | Median genes | Median area (µm²) | Transcripts in cells | Runtime |
|---|---|---|---|---|---|---|
| 10x (shipped) | 2,509 | 54 | 24 | 42.8 | 93.8% | shipped |
| Cellpose DAPI | 2,413 | 57 | 25 | 44.2 | 93.5% | 190 s |
| Proseg | 2,502 | 54 | 24 | 43.0 | 94.9% | 64 s |
| Baysor | 2,525 | 52 | 24 | 36.0 | 89.7% | 34 s |

![Metrics per method](assets/compare_metrics.png)

Some things to notice in this example:

- **Baysor draws smaller cells** (median 36.0 µm², against 43 to 44 µm² for the others) and leaves
  more transcripts outside cells (89.7% inside, against 93.5 to 94.9%).
- **Cellpose on DAPI finds slightly fewer cells** (2,413, against about 2,500) with slightly more
  transcripts each. It was the slowest on a CPU (190 s for this square).
- **proseg keeps the most transcripts** (94.9%). Its outlines are jagged because it builds cells from
  small boxes (voxels), not smooth polygons.

proseg and Baysor contain random steps, so their numbers change a little from run to run.

The last figure asks whether the methods find the same cells:

![Share of cells matched between methods](assets/compare_agreement.png){ width="460" }

10x, Cellpose and Baysor agree on 81 to 92% of their cells. proseg finds almost the same number of
cells as 10x, but only 58 to 61% of them match by overlap, because its outlines have a different shape.

None of this says which method is right; there is no ground truth. The
[guide to the comparison](compare.md) explains how to read each part.

## 6. Run a different method on everything

Write a config with the method you chose, and run again into a new folder:

```yaml
# config.yaml
input: data/Xenium_V1_human_Lung_2fov
output_dir: results_proseg
segmentation:
  methods: ["proseg"]
```

```bash
prospatial run -c config.yaml --cores 8
```

## Data source

The dataset is "Xenium_V1_human_Lung_2fov" from the 10x Genomics public datasets, licensed under
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
