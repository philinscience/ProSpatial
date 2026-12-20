# ProSpatial

ProSpatial turns 10x Xenium output folders into quality-controlled, clustered cells and a report you
can open in a browser. It works on one sample or many, with or without metadata.

```text
Xenium folder ─► segment ─► QC ─► [cellpin] ─► cluster ─► report
                   H&E link (optional) ──────────────────────┘
```

## Three commands

```bash
prospatial example --dest data                                   # a small public dataset
prospatial run --input data/Xenium_V1_human_Lung_2fov --output results
prospatial compare --input data/Xenium_V1_human_Lung_2fov --output comparison
```

The second command writes `results/report_cellpose_dapi.html`. The third compares four segmentation methods on
one small square of the tissue. The [tutorial](tutorial.md) walks through both.

## What it does

- **Segmentation:** Cellpose on DAPI by default; also Cellpose on stains you choose, proseg, Baysor,
  or the cells shipped by the instrument. [Compare them](compare.md) on a small square before committing hours to a whole slide.
- **Quality control:** marks cells that fail, with the reason. Nothing is deleted.
- **Clustering:** normalisation, UMAP, clusters at several resolutions, marker genes.
- **Report:** one HTML file per run. A [README in the results folder](outputs.md) explains every file.
- **Optional:** [H&E images](he.md) linked per sample, and [cellpin](cellpin.md) for a
  reference-based embedding, denoised expression and cell-type labels.

## Where to go next

- [Install](install.md)
- [Tutorial on public data](tutorial.md)
- [Running your own samples](usage.md)
