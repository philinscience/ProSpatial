# Install

ProSpatial runs on Linux and macOS, with or without a GPU. It needs Python 3.12.

## 1. The package

```bash
git clone https://github.com/philinscience/ProSpatial.git
cd ProSpatial
uv venv --python 3.12 && source .venv/bin/activate
uv pip install -e .
```

`pip install -e .` in any Python environment works the same way. This installs everything for the
default workflow, which segments with Cellpose (version 4) on the DAPI stain.

## 2. proseg and Baysor (only for those two methods)

proseg and Baysor are separate programs, not Python packages. One command installs both into a
private folder of ProSpatial:

```bash
prospatial tools install
```

It uses conda (or mamba, micromamba) when one is present. Without conda it downloads the Baysor
release and builds proseg with Rust's `cargo`, which must then be installed.

If you prefer a single conda environment with everything inside:

```bash
conda env create -f environment.yml
conda activate prospatial
```

## 3. cellpin and scVI (optional)

```bash
uv pip install -e ".[cellpin]"     # reference-based embedding, cell types, imputed expression
uv pip install -e ".[scvi]"        # scVI embedding with batch correction
```

The `scvi` extra installs a PyTorch version below 2.16, because scvi-tools does not work with 2.16
yet.

## Check the machine

```bash
prospatial doctor
```

```text
ProSpatial  0.1.0
Python      3.12.13 on Linux x86_64
CPU cores   80
Memory      404 GB
GPU         none found: everything runs on the CPU
torch       2.16.0+cu132 (device: cpu)
sopa        2.3.1
cellpose    4.2.1.1
cellpin     0.4.0
proseg      3.2.0 at /home/user/.local/share/prospatial/tools/bin/proseg
baysor      0.8.3 at /home/user/.local/share/prospatial/tools/bin/baysor
```

## GPUs

Nothing needs to be configured. ProSpatial asks PyTorch what the machine has and uses it:

| Machine | Cellpose | cellpin and scVI |
|---|---|---|
| NVIDIA GPU | GPU | GPU |
| Apple Silicon | GPU (MPS) | CPU, unless you set their `accelerator: mps` |
| No GPU | CPU | CPU |

Cellpose is the step that gains most from a GPU, and it is part of the default workflow. QC,
clustering, the report, the `10x` method, proseg and Baysor do not use one.
To force a choice, set `segmentation.cellpose.gpu: true` or `false`, and `cellpin.accelerator: cpu`.

If `prospatial doctor` shows no GPU on a machine that has one, the installed PyTorch build does not
match the driver. Reinstall PyTorch following [pytorch.org](https://pytorch.org/get-started/locally/).

On a machine with a GPU, steps that use it run one at a time, so they do not compete for its memory.

!!! note "What has been tested"
    Development and tests ran on Linux without a GPU. The GPU paths use the standard PyTorch device
    detection but have not been run on NVIDIA or Apple hardware yet.

## Rough resource needs

| Step | Memory | Time per sample |
|---|---|---|
| Default workflow (Cellpose on DAPI), whole slide | 16 GB or more | hours on a CPU, far less on a GPU |
| With `--methods 10x`, 170,000 cells | below 16 GB | about 6 minutes on 16 cores |
| proseg, Baysor, whole slide | grows with the number of transcripts | tens of minutes to hours |
| cellpin training | depends on the reference | a GPU is strongly recommended |
