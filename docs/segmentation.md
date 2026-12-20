# Segmentation

```yaml
segmentation:
  methods: ["cellpose_dapi"]   # one or several of: cellpose_dapi, cellpose, proseg, baysor, 10x
```

| Method | What it uses | Needs | Speed on a whole slide |
|---|---|---|---|
| `10x` | The cells shipped in the Xenium output | nothing | seconds |
| `cellpose_dapi` | The DAPI nuclear stain only (Cellpose 4, model `cpsam`) | a GPU helps a lot | hours on a CPU |
| `cellpose` | The stains you name in `segmentation.cellpose.channels` | a GPU helps a lot | hours on a CPU |
| `proseg` | Transcript positions, starting from the 10x cells | `prospatial tools install` | tens of minutes |
| `baysor` | Transcript positions, starting from the 10x cells | `prospatial tools install` | tens of minutes to hours |

The default is `cellpose_dapi`. For a first quick look at a run, `10x` gives a report in minutes:
`prospatial run --input ... --output ... --methods 10x`. Not sure which to use? [Compare them on a small square](compare.md) first.

## One cell table for every method

Whatever the method, a transcript is counted for a cell when it lies inside the cell outline and its
Q-score is at least `segmentation.qv_threshold` (default 20). QC, clustering and the report are
therefore the same for every method, and the numbers can be compared.

One difference remains: the Cellpose methods, proseg and Baysor drop cells with fewer than
`segmentation.min_transcripts` (default 10) transcripts when counting, while the 10x table keeps every
cell and lets QC mark them. Compare the number of cells that pass QC, not the number detected.

proseg also produces its own counts, in which transcripts are assigned by its model and not by the
outline. Set `segmentation.proseg.counts: proseg` to use those. They contain no control probes, so
the control rates in QC are then not meaningful.

## Several methods in one run

```yaml
segmentation:
  methods: ["10x", "proseg"]
```

Each method gets its own report and folders, and each report ends with a table comparing the methods
per sample.

## Method settings

All settings are listed under [All settings](configuration.md). The ones changed most often:

- `segmentation.cellpose.channels`: the stains the `cellpose` method looks at, for example
  `["ATP1A1/CD45/E-Cadherin", "DAPI"]` (boundary stain, then nuclear stain) for runs with the multimodal
  cell segmentation kit. Until you set it, it is DAPI only, the same as `cellpose_dapi`.
  `cellpose_dapi` always uses DAPI only, so both can run side by side. All other Cellpose settings
  apply to both.
- `segmentation.cellpose.diameter`: expected cell diameter in pixels (one pixel is 0.2125 µm).
- `segmentation.cellpose.pretrained_model`: Cellpose 4 uses the `cpsam` model. Earlier pipelines based
  on Cellpose 3 used `cyto3`, and results differ between the two.
- `segmentation.proseg.command_line_suffix`: extra arguments passed to proseg.
- `segmentation.baysor.config`: a Baysor configuration, as a mapping or a path to a `.toml` file.

## Extra outputs

- `outputs.spatialdata: true` writes a SpatialData `.zarr` per sample and method, with images,
  transcripts, outlines and the H&E image. It needs several GB per sample.
- `outputs.explorer: true` writes Xenium Explorer files for re-segmented samples.
