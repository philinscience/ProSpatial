# ProSpatial

ProSpatial turns 10x Xenium output folders into quality-controlled, clustered cells and a report you
can open in a browser. It works on one sample or many, with or without metadata.

```text
Xenium folder ─► segment ─► QC ─► [cellpin] ─► cluster ─► report
                   H&E link (optional) ──────────────────────┘
```

- **Segmentation:** Cellpose 4 on DAPI by default; also Cellpose on your own choice of stains, proseg,
  Baysor, or the cells shipped by the instrument.
- **Head-to-head comparison** of the segmentation methods on one small square of your tissue.
- **Quality control** that marks cells instead of deleting them.
- **Clustering, markers and one HTML report** per run.
- **Optional:** linked H&E images, an scVI embedding with batch correction, and
  [cellpin](https://github.com/Saur-Lab/cellpin) for a reference-based embedding, denoised expression
  and cell types from an annotated reference (with a per-cell-type QC table). Both are off by default.

## Install

```bash
git clone https://github.com/philinscience/ProSpatial.git
cd ProSpatial
uv venv --python 3.12 && source .venv/bin/activate
uv pip install -e .            # or: pip install -e .
prospatial tools install       # only needed for proseg and Baysor
prospatial doctor              # shows CPU, memory, GPU and what is installed
```

Linux and macOS, Python 3.12. A GPU is used automatically when there is one; none is required.
Details: [docs/install.md](docs/install.md).

## Try it on public data

```bash
prospatial example --dest data            # 280 MB, two fields of view of human lung (10x Genomics)
prospatial run --input data/Xenium_V1_human_Lung_2fov --output results --cores 8
```

Open `results/report_cellpose_dapi.html`. `results/README.md` explains every other file.

## Compare segmentation methods on one square

```bash
prospatial compare --input data/Xenium_V1_human_Lung_2fov --output comparison
```

This cuts a 400 µm square out of the sample, runs 10x, Cellpose DAPI, proseg and Baysor on it and writes
`comparison/comparison.html`: outlines side by side on the nuclear stain, a close-up, and a metrics
table. On a CPU it takes about five minutes.

![Cell outlines of four segmentation methods on the same close-up](docs/assets/compare_closeup.png)

## Your own samples

```bash
prospatial run --input /data/my_xenium_run --output results          # one folder, or a folder of folders
prospatial run --input /data/my_xenium_run --output quick --methods 10x   # fast first look, shipped cells

prospatial init --input /data/my_xenium_run --dest my_project        # writes config.yaml and samples.csv
prospatial validate -c my_project/config.yaml                        # checks everything, runs nothing
prospatial run -c my_project/config.yaml --cores 16
```

Add metadata columns and H&E image paths to `samples.csv`. Change settings in `config.yaml`; every
setting has a default, listed in [config/config.example.yaml](config/config.example.yaml).

## Documentation

| | |
|---|---|
| [Install](docs/install.md) | Package, proseg and Baysor, GPUs |
| [Tutorial](docs/tutorial.md) | The whole workflow on public data |
| [Running your own samples](docs/usage.md) | Sample sheet, metadata, settings |
| [Understanding the results](docs/outputs.md) | Every output file |
| [Comparing segmentation methods](docs/compare.md) | The one-square comparison |
| [Segmentation](docs/segmentation.md), [Quality control](docs/qc.md), [H&E](docs/he.md), [cellpin](docs/cellpin.md) | Details per step |

The same pages build as a website with `mkdocs serve` (after `uv pip install -e ".[docs]"`) and are
set up for Read the Docs.

## Development

```bash
uv pip install -e ".[dev,cellpin]"     # add scvi to also run the scVI test
pytest -m "not slow"        # unit tests, seconds
pytest                      # plus end-to-end runs on synthetic data, about two minutes
ruff check . && ruff format --check .
```

Set `PROSPATIAL_TEST_DATA` to a Xenium output folder to also test the segmentation comparison on real
data.

## Licence and author

MIT licence, see [LICENSE](LICENSE). Written by Philipp Putze.

## Limits

- With the default PCA embedding there is no batch correction across samples; switch on scVI for that.
- Expression imputed by cellpin and transferred labels are model output. Check them against the
  measured counts.
- The segmentation comparison has no ground truth. It shows how the methods differ, not which is right.
