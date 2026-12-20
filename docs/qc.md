# Quality control

QC flags cells; it never deletes them. `cells_qc.h5ad` holds every cell with `qc_pass` and
`qc_fail_reason`. Analysis and cellpin use the passing cells.

## Cell filters

| rule | default | config |
|---|---|---|
| too few transcripts | below 10 | `qc.min_counts` |
| too few genes | below 5 | `qc.min_genes` |
| too many control counts | above 5% of the cell's counts | `qc.max_control_fraction` |
| area limits | off | `qc.min_area`, `qc.max_area` (µm²) |
| adaptive outliers | 5 MADs | `qc.mad` |

The adaptive rule works per sample on the log scale. It estimates median and MAD on the cells that are
above the fixed floors, then flags cells with unusually low counts or gene numbers, and cells with
unusually small or large area. Large-area outliers are mostly merged cells. High counts are not
filtered: in tissue they are usually real, and merged cells are caught by area.

`qc_fail_reason` names the first rule a cell failed, in the order of the table.

Genes are not filtered. Dropping genes per sample would make samples incomparable.

## Control features

Negative control probes, negative control codewords, unassigned (blank) codewords, genomic controls and
deprecated codewords are removed from the expression matrix and kept as per-cell counts in `obs`
(`control_probe_counts`, ...).

Two rates are reported per category:

- `*_rate`: control counts divided by all counts.
- `*_rate_per_feature`: counts per control feature divided by counts per gene. It does not depend on how
  many controls the panel carries and estimates the false discovery rate. The report shows this one.

Both are computed on transcripts assigned to cells. The instrument's own "adjusted" rates in
`metrics_summary.csv` use all transcripts and are listed under "Instrument summary".

## Transcript quality

Q-scores are read from `transcripts.parquet` on evenly spaced row groups (a sample, so the share at Q20
is an estimate). The 10x cell table only counts transcripts at Q20 or better. For re-segmentation,
`segmentation.qv_threshold` applies the same cut.

## Sample warnings

`qc.warn` holds limits for sample-level metrics: median transcripts and genes per cell, control rates,
share of Q20 transcripts, share of transcripts assigned to cells, share of cells passing. Crossing a
limit puts a warning in the report and the log. Nothing is removed. The defaults are starting points;
tune them to your tissue and panel.

## Comparing segmentation methods

With several `segmentation.methods`, each report ends with a table comparing cells, pass rate, medians,
area and assigned transcripts across methods. For a closer look, see
[Comparing segmentation methods](compare.md).
