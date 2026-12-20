# Commands

| Command | What it does |
|---|---|
| `prospatial run --input DIR --output DIR` | Run everything with default settings on one Xenium folder, or on a folder that contains several. |
| `prospatial run -c config.yaml` | Run everything with your settings. |
| `prospatial init --input DIR --dest DIR` | Find Xenium folders and write a starter `config.yaml` and `samples.csv`. |
| `prospatial validate -c config.yaml` | Check settings, samples, H&E links and the cellpin reference. Runs nothing. |
| `prospatial compare --input DIR --output DIR` | [Compare segmentation methods](compare.md) on one square of one sample. |
| `prospatial example --dest data` | Download a small public Xenium dataset. |
| `prospatial doctor` | Show CPU, memory, GPU and which optional parts are installed. |
| `prospatial tools install` | Install proseg and Baysor. |
| `prospatial step NAME ...` | Run one step of the workflow by hand, for debugging. |

Every command explains its options with `--help`.

## Options of `prospatial run`

| Option | Meaning |
|---|---|
| `--cores N` | CPU cores to use. Default 8. |
| `--methods 10x` | Without a config: segmentation methods, comma-separated. Default `cellpose_dapi`. |
| `--dry-run` | Show what would run. |
| `--until segment`, `qc` or `analyze` | Stop after that step, for example to look at QC before clustering. |
| anything else | Passed to Snakemake, for example `--forcerun qc` or `--keep-going`. |

A second `prospatial run` only repeats steps whose inputs changed. After changing a setting, name the
first step it affects: `prospatial run -c config.yaml --forcerun qc` repeats QC and everything after it.

## Options of `prospatial compare`

| Option | Meaning |
|---|---|
| `--methods 10x,cellpose_dapi,proseg,baysor` | Which methods to run. This is the default; `cellpose` (your own stains) can be added. |
| `--size 400` | Side of the square in microns. |
| `--center 1200,3400` | Centre of the square in microns. Default: a typical dense spot is chosen. |
| `--config config.yaml` | Take the segmentation settings from a config file. |
| `--explorer` | Also write Xenium Explorer files for every method. |
