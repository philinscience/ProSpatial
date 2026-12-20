# Comparing segmentation methods

Re-segmenting a whole slide takes hours per method. To choose a method, a few hundred microns are
enough. `prospatial compare` cuts one square out of a sample, runs every method on it, and puts the
results side by side so you can look at the cells yourself.

```bash
prospatial compare --input /data/output-XETG...__my_sample --output comparison
```

Open `comparison/comparison.html`.

![Cell outlines of four methods on the same close-up](assets/compare_closeup.png)

The picture above is the close-up from the [tutorial](tutorial.md): the same 100 µm of human lung,
with the outlines of each method drawn on the nuclear stain. White dots are transcripts.

## Choosing the square

| | |
|---|---|
| `--size 400` | Side of the square in microns. 300 to 500 is a good range. |
| `--center 1200,3400` | Centre of the square, in microns as shown in Xenium Explorer. |
| neither | ProSpatial picks a square that is typical of dense tissue. |

Run it on two or three different squares (for example tumour, stroma and a border region). A method
can do well in one tissue and poorly in another.

## Choosing the methods

```bash
prospatial compare --input ... --output comparison --methods 10x,proseg
```

The default is `10x,cellpose_dapi,proseg,baysor`. Add `cellpose` to also run Cellpose on the stains
set in `segmentation.cellpose.channels` (pass them with `--config`). A method that cannot run (for example because
its program is not installed) is listed in the report with the reason, and the others still run.

To compare your own settings, put them in a config file and pass `--config config.yaml`. Only the
`segmentation` section is used.

## What the report shows

| Section | What to look for |
|---|---|
| At a glance | One row per method: cells, transcripts and genes per cell, area, share of transcripts inside cells, negative controls, runtime. |
| The whole square | Do outlines follow the tissue? Are there empty regions with cells drawn in them? |
| Close-up | Does each nucleus sit in one cell? Do outlines cut through nuclei or swallow neighbours? Where do the transcripts around a nucleus end up? |
| Metrics and distributions | Bar charts of the table, and how transcripts, genes and area are distributed per cell. |
| Do the methods find the same cells? | For each pair of methods, the share of cells that overlap well. |

!!! warning "There is no ground truth"
    These numbers describe how the methods differ. They cannot say which one is right. More
    transcripts per cell is good only if the extra transcripts belong to that cell; a method reaches
    the same number by drawing cells too large. Use the close-up to judge.

## How the methods are made comparable

- Every method runs on exactly the same image and transcripts.
- Transcripts are counted the same way for all methods: inside the outline, Q-score at least 20.
- Cells within 10 µm of the border of the square are cut off for every method, so the per-cell
  numbers leave them out.
- proseg and Baysor start from the 10x cells by default. That is how they are normally used, but it
  pulls their result towards the 10x segmentation.
- Runtime is measured on the square and on your machine. It does not scale linearly to a whole slide.

## Looking closer

Everything is saved next to the report:

| File | Content |
|---|---|
| `metrics.csv`, `agreement.csv` | The numbers behind the report. |
| `figures/` | The figures as PNG. |
| `<method>/cells.h5ad` | Cell-by-gene counts per method. |
| `<method>/boundaries.parquet` | Cell outlines per method, in microns. |
| `region.zarr` | The square as SpatialData, with image, transcripts and all outlines. |
| `explorer/<method>/` | With `--explorer`: files to open in Xenium Explorer. |

```python
import geopandas as gpd
import spatialdata

outlines = gpd.read_parquet("comparison/proseg/boundaries.parquet")
sdata = spatialdata.read_zarr("comparison/region.zarr")  # open with napari-spatialdata to browse
```

## From the square to the whole slide

When you have chosen, run the full workflow with that method:

```yaml
segmentation:
  methods: ["proseg"]        # or several, to get one report per method
```
