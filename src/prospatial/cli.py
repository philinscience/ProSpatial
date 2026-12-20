"""Command line interface: ``prospatial``."""

from __future__ import annotations

import logging
import subprocess
import sys
from pathlib import Path
from typing import Annotated

import pandas as pd
import typer
import yaml

from prospatial.config import SEGMENTATION_METHODS, Config, dump_config, load_config
from prospatial.paths import Paths
from prospatial.samples import discover, load_samples, metadata_columns

app = typer.Typer(
    add_completion=False,
    no_args_is_help=True,
    help="ProSpatial: from Xenium output folders to QC'd, clustered cells and a report.",
)
step = typer.Typer(
    no_args_is_help=True, help="Run one pipeline step (used by the workflow; handy for debugging)."
)
tools_app = typer.Typer(no_args_is_help=True, help="The external segmentation tools: proseg and Baysor.")
app.add_typer(step, name="step")
app.add_typer(tools_app, name="tools")

ConfigOpt = Annotated[
    Path, typer.Option("--config", "-c", exists=True, dir_okay=False, help="Run configuration (YAML).")
]
SampleOpt = Annotated[str, typer.Option("--sample", help="Sample name.")]
MethodOpt = Annotated[str, typer.Option("--method", help="Segmentation method.")]

WORKFLOW = Path(__file__).parent / "workflow" / "Snakefile"
UNTIL_STEPS = ("segment", "qc", "analyze")


def _setup_logging() -> None:
    logging.basicConfig(
        level=logging.INFO, format="%(asctime)s %(levelname)s %(name)s: %(message)s", force=True
    )


def _load(config: Path) -> tuple[Config, pd.DataFrame, Paths]:
    cfg = load_config(config)
    samples = load_samples(cfg)
    return cfg, samples, Paths(cfg.output_dir)


def _row(samples: pd.DataFrame, sample: str) -> pd.Series:
    match = samples[samples["sample"] == sample]
    if match.empty:
        raise typer.BadParameter(f"unknown sample '{sample}'; known: {list(samples['sample'])}")
    return match.iloc[0]


def _check_setup(cfg: Config) -> None:
    """Stop before a long run when something it needs is missing."""
    import importlib.util

    from prospatial import tools

    for method in cfg.segmentation.methods:
        if method in tools.TOOLS and tools.find(method) is None:
            raise typer.BadParameter(
                f"segmentation method '{method}' needs the {method} program: prospatial tools install {method}"
            )
    if cfg.analysis.embedding == "scvi" and importlib.util.find_spec("scvi") is None:
        raise typer.BadParameter(
            "analysis.embedding is 'scvi' but scvi-tools is not installed: pip install 'prospatial[scvi]'"
        )
    if cfg.cellpin.enabled:
        if not Path(cfg.cellpin.reference).exists():
            raise typer.BadParameter(f"cellpin reference not found: {cfg.cellpin.reference}")
        if importlib.util.find_spec("cellpin") is None:
            raise typer.BadParameter(
                "cellpin is switched on but not installed: pip install 'prospatial[cellpin]'"
            )


# --------------------------------------------------------------------------------------------------
# user-facing commands
# --------------------------------------------------------------------------------------------------


@app.command()
def init(
    input: Annotated[
        Path,
        typer.Option(
            "--input", "-i", exists=True, help="A Xenium output folder, or a folder containing several."
        ),
    ],
    dest: Annotated[
        Path, typer.Option("--dest", "-d", help="Where to write config.yaml and samples.csv.")
    ] = Path("."),
    output: Annotated[
        Path, typer.Option("--output", "-o", help="Results folder to put into the config.")
    ] = Path("results"),
    exclude: Annotated[
        list[str] | None, typer.Option("--exclude", help="Folder or sample name to skip (repeatable).")
    ] = None,
    force: Annotated[bool, typer.Option("--force", help="Overwrite existing files.")] = False,
):
    """Scan for Xenium outputs and write a starter config and sample sheet."""
    samples = discover(input.resolve(), exclude or [])
    samples["he_image"] = ""
    samples["he_alignment"] = ""
    dest.mkdir(parents=True, exist_ok=True)
    sheet, config = dest / "samples.csv", dest / "config.yaml"
    for file in (sheet, config):
        if file.exists() and not force:
            raise typer.BadParameter(f"{file} exists; use --force to overwrite")
    samples.to_csv(sheet, index=False)
    with config.open("w") as fh:
        yaml.safe_dump(
            {
                "run_id": "xenium_run",
                "samples": "samples.csv",
                "output_dir": str(output),
                "segmentation": {"methods": ["cellpose_dapi"]},
                "cellpin": {"enabled": False},
            },
            fh,
            sort_keys=False,
        )
    typer.echo(f"Found {len(samples)} sample(s). Wrote {sheet} and {config}.")
    typer.echo("Add metadata columns to the sample sheet as needed, then: prospatial run -c " + str(config))


@app.command()
def validate(config: ConfigOpt):
    """Check the config and sample sheet, and print what would run."""
    cfg, samples, paths = _load(config)
    typer.echo(f"Run id      : {cfg.run_id}")
    typer.echo(f"Output      : {paths.root}")
    typer.echo(f"Methods     : {', '.join(cfg.segmentation.methods)}")
    typer.echo(
        f"cellpin     : {'on, reference ' + str(cfg.cellpin.reference) if cfg.cellpin.enabled else 'off'}"
    )
    typer.echo(f"Embedding   : {cfg.analysis.embedding}")
    typer.echo(f"Metadata    : {', '.join(metadata_columns(samples)) or 'none'}")
    typer.echo(f"Samples ({len(samples)}):")
    from prospatial.he import resolve

    for row in samples.itertuples():
        image, alignment = resolve(row.path, row.he_image, row.he_alignment)
        he = "no H&E" if image is None else ("H&E registered" if alignment else "H&E linked, not registered")
        typer.echo(f"  {row.sample:<24} {he:<28} {row.path}")
    _check_setup(cfg)
    typer.echo("OK")


@app.command(context_settings={"allow_extra_args": True, "ignore_unknown_options": True})
def run(
    ctx: typer.Context,
    config: Annotated[
        Path | None,
        typer.Option("--config", "-c", exists=True, dir_okay=False, help="Run configuration (YAML)."),
    ] = None,
    input: Annotated[
        Path | None,
        typer.Option(
            "--input", "-i", exists=True, help="Without a config: one Xenium folder or a folder of them."
        ),
    ] = None,
    output: Annotated[
        Path | None, typer.Option("--output", "-o", help="Without a config: results folder.")
    ] = None,
    methods: Annotated[
        str | None,
        typer.Option(
            "--methods",
            "-m",
            help="Without a config: comma-separated segmentation methods. Default: cellpose_dapi.",
        ),
    ] = None,
    cores: Annotated[int, typer.Option("--cores", "-j", help="CPU cores for the workflow.")] = 8,
    dry_run: Annotated[bool, typer.Option("--dry-run", "-n", help="Show what would run.")] = False,
    until: Annotated[
        str | None, typer.Option("--until", help="Stop after this step: segment, qc, analyze.")
    ] = None,
):
    """Run the whole workflow. Extra arguments are passed on to snakemake."""
    if (config is None) == (input is None):
        raise typer.BadParameter(
            "give either --config, or --input (with --output) for a run with default settings"
        )
    if config is not None and (output is not None or methods is not None):
        raise typer.BadParameter("--output and --methods only apply without --config; set them in the config")
    if config is None:
        # No config given: write a minimal one into the results folder and use defaults for the rest.
        output = (output or Path("results")).resolve()
        config = Paths(output).config
        config.parent.mkdir(parents=True, exist_ok=True)
        with config.open("w") as fh:
            minimal: dict = {"input": str(input.resolve()), "output_dir": str(output)}
            if methods is not None:
                minimal["segmentation"] = {"methods": _parse_methods(methods)}
            yaml.safe_dump(minimal, fh)
    cfg, samples, paths = _load(config)
    _check_setup(cfg)
    paths.root.mkdir(parents=True, exist_ok=True)
    dump_config(cfg, paths.config)
    samples.to_csv(paths.samples, index=False)

    cmd = [
        sys.executable,
        "-m",
        "snakemake",
        "--snakefile",
        str(WORKFLOW),
        "--directory",
        str(paths.root),
        "--config",
        f"prospatial_config={paths.config}",
        "--cores",
        str(cores),
        "--resources",
        "gpu=1",
        "--rerun-triggers",
        "mtime",
        "--printshellcmds",
    ]
    if dry_run:
        cmd.append("--dry-run")
    cmd += ctx.args  # before --until, which would otherwise swallow a trailing positional argument
    if until:
        if until not in UNTIL_STEPS:
            raise typer.BadParameter(f"--until must be one of {list(UNTIL_STEPS)}")
        cmd += ["--until", until]
    typer.echo(" ".join(cmd))
    code = subprocess.call(cmd)
    if code == 0 and not dry_run and until is None:
        typer.echo("\nDone. Results are in " + str(paths.root))
        for method in cfg.segmentation.methods:
            typer.echo(f"  Report   {paths.report(method)}")
        typer.echo(f"  Summary  {paths.summary}")
        typer.echo(f"  Guide    {paths.guide}   (what every file is)")
    elif code != 0:
        typer.echo(f"\nA step failed. Its log is in {paths.root / 'logs'}", err=True)
    raise typer.Exit(code)


@app.command()
def compare(
    input: Annotated[Path, typer.Option("--input", "-i", exists=True, help="One Xenium output folder.")],
    output: Annotated[Path, typer.Option("--output", "-o", help="Folder for the comparison.")],
    methods: Annotated[
        str, typer.Option("--methods", "-m", help="Comma-separated methods to compare.")
    ] = "10x,cellpose_dapi,proseg,baysor",
    size: Annotated[float, typer.Option("--size", help="Side of the square, in microns.")] = 400.0,
    center: Annotated[
        str | None,
        typer.Option("--center", help="Centre of the square as 'x,y' in microns. Default: chosen for you."),
    ] = None,
    config: Annotated[
        Path | None,
        typer.Option(
            "--config", "-c", exists=True, dir_okay=False, help="Take segmentation settings from this config."
        ),
    ] = None,
    explorer: Annotated[
        bool, typer.Option("--explorer", help="Also write Xenium Explorer files per method.")
    ] = False,
):
    """Compare segmentation methods head to head on one small square of a sample."""
    _setup_logging()
    from prospatial.compare import compare_segmentations
    from prospatial.samples import is_xenium_bundle, sample_name_from_folder

    if not is_xenium_bundle(input):
        raise typer.BadParameter(f"{input} is not a Xenium output folder")
    chosen = _parse_methods(methods)
    xy = _parse_center(center) if center else None
    cfg = load_config(config) if config else Config(input=input.resolve())
    try:
        html = compare_segmentations(
            input.resolve(),
            output.resolve(),
            cfg,
            chosen,
            size=size,
            center=xy,
            sample=sample_name_from_folder(input.resolve()),
            explorer=explorer,
        )
    except ValueError as err:  # a region that cannot be used: say so without a traceback
        raise typer.BadParameter(str(err)) from err
    typer.echo(f"\nDone. Open {html}")


def _parse_methods(text: str) -> list[str]:
    chosen = [m.strip() for m in text.split(",") if m.strip()]
    if not chosen or set(chosen) - set(SEGMENTATION_METHODS):
        raise typer.BadParameter(f"--methods must name some of {list(SEGMENTATION_METHODS)}")
    return chosen


def _parse_center(text: str) -> tuple[float, float]:
    try:
        x, y = (float(value) for value in text.split(","))
    except ValueError as err:
        raise typer.BadParameter("--center must look like 1200,3400 (microns)") from err
    return x, y


@app.command()
def example(
    dest: Annotated[Path, typer.Option("--dest", "-d", help="Folder to download into.")] = Path("data"),
    name: Annotated[str, typer.Option("--name", help="Which dataset: lung or breast.")] = "lung",
):
    """Download a small public Xenium dataset (10x Genomics, CC BY 4.0) to try ProSpatial on."""
    from prospatial import datasets

    if name not in datasets.EXAMPLES:
        raise typer.BadParameter(f"--name must be one of {sorted(datasets.EXAMPLES)}")
    typer.echo(f"Downloading the {name} example ({datasets.EXAMPLES[name][2]}) ...")
    folder = datasets.download_example(name, dest)
    typer.echo(f"Ready: {folder}")
    typer.echo(f"Try:   prospatial run --input {folder} --output results")


@app.command()
def doctor():
    """Show what this machine offers: CPU, memory, GPU and which optional parts are installed."""
    import os
    import platform
    from importlib import metadata

    from prospatial import __version__, device, tools

    def installed(package: str) -> str:
        try:
            return metadata.version(package)
        except metadata.PackageNotFoundError:
            return "not installed"

    accelerator = device.describe()
    rows = [
        ("ProSpatial", __version__),
        ("Python", f"{platform.python_version()} on {platform.system()} {platform.machine()}"),
        ("CPU cores", str(os.cpu_count())),
        ("Memory", _memory()),
        ("GPU", ", ".join(accelerator["gpus"]) or "none found: everything runs on the CPU"),
        ("torch", f"{accelerator['torch'] or 'not installed'} (device: {accelerator['device']})"),
        ("sopa", installed("sopa")),
        ("cellpose", installed("cellpose")),
        ("cellpin", installed("cellpin").replace("not installed", "not installed (optional extra)")),
        ("scvi-tools", installed("scvi-tools").replace("not installed", "not installed (optional extra)")),
    ]
    for name in tools.TOOLS:
        found = tools.find(name)
        rows.append(
            (
                name,
                f"{tools.version(name)} at {found}" if found else "not installed: prospatial tools install",
            )
        )
    for label, value in rows:
        typer.echo(f"{label:<11} {value}")


def _memory() -> str:
    import os

    try:
        return f"{os.sysconf('SC_PAGE_SIZE') * os.sysconf('SC_PHYS_PAGES') / 1e9:.0f} GB"
    except (ValueError, OSError, AttributeError):
        return "unknown"


@tools_app.command("install")
def tools_install(
    names: Annotated[list[str] | None, typer.Argument(help="proseg and/or baysor. Default: both.")] = None,
    force: Annotated[bool, typer.Option("--force", help="Reinstall even if already present.")] = False,
):
    """Install proseg and Baysor into ProSpatial's own folder (nothing else on the machine changes)."""
    _setup_logging()
    from prospatial import tools

    try:
        found = tools.install(names, force=force)
    except (RuntimeError, ValueError, subprocess.CalledProcessError) as err:
        typer.echo(f"Installation failed: {err}", err=True)
        raise typer.Exit(1) from err
    for name, path in found.items():
        typer.echo(f"{name:<8} {tools.version(name)} at {path}")


# --------------------------------------------------------------------------------------------------
# steps
# --------------------------------------------------------------------------------------------------


@step.command("segment")
def step_segment(config: ConfigOpt, sample: SampleOpt, method: MethodOpt):
    """Build the standard cell table for one sample."""
    _setup_logging()
    from prospatial import he, segment

    cfg, samples, paths = _load(config)
    row = _row(samples, sample)
    image, alignment = he.resolve(row["path"], row["he_image"], row["he_alignment"])
    segment.segment_sample(
        cfg,
        sample,
        row["path"],
        method,
        paths.cells(sample, method),
        out_zarr=paths.zarr(sample, method) if cfg.outputs.spatialdata else None,
        out_explorer=paths.explorer(sample, method) if cfg.outputs.explorer and method != "10x" else None,
        he_image=image,
        he_alignment=alignment,
        exclude_region=row["exclude_region"] if isinstance(row["exclude_region"], str) else None,
    )


@step.command("he")
def step_he(config: ConfigOpt, sample: SampleOpt):
    """Record the H&E link of one sample and draw the overview."""
    _setup_logging()
    from prospatial import he

    cfg, samples, paths = _load(config)
    row = _row(samples, sample)
    image, alignment = he.resolve(row["path"], row["he_image"], row["he_alignment"])
    he.link_sample(
        sample,
        row["path"],
        image,
        alignment,
        paths.he_json(sample),
        paths.he_png(sample),
        max_px=cfg.he.thumbnail_max_px,
        max_cells=cfg.he.overlay_max_cells,
    )


@step.command("qc")
def step_qc(config: ConfigOpt, sample: SampleOpt, method: MethodOpt):
    """Flag cells and compute sample metrics."""
    _setup_logging()
    from prospatial import qc

    cfg, _samples, paths = _load(config)
    qc.run_qc(
        paths.cells(sample, method),
        paths.qc(sample, method),
        paths.qc_json(sample, method),
        cfg.qc,
        qv_threshold=cfg.segmentation.qv_threshold,
    )


@step.command("cellpin-train")
def step_cellpin_train(config: ConfigOpt, method: MethodOpt):
    """Train the cellpin model on the reference."""
    _setup_logging()
    from prospatial import cellpin_step

    cfg, samples, paths = _load(config)
    cellpin_step.train(
        cfg.cellpin,
        cfg.analysis,
        [paths.qc(s, method) for s in samples["sample"]],
        paths.cellpin_model,
        paths.cellpin_reference,
        paths.cellpin_train_json,
    )


@step.command("cellpin-apply")
def step_cellpin_apply(config: ConfigOpt, sample: SampleOpt, method: MethodOpt):
    """Embed, impute and label one sample with the trained cellpin model."""
    _setup_logging()
    from prospatial import cellpin_step

    cfg, _samples, paths = _load(config)
    cellpin_step.apply(
        cfg.cellpin,
        cfg.analysis,
        paths.qc(sample, method),
        paths.cellpin_model,
        paths.cellpin_reference,
        paths.cellpin(sample, method),
        paths.cellpin_json(sample, method),
    )


@step.command("analyze")
def step_analyze(config: ConfigOpt, method: MethodOpt):
    """Merge samples, cluster and find markers."""
    _setup_logging()
    from prospatial import analysis

    cfg, samples, paths = _load(config)
    names = list(samples["sample"])
    analysis.run_analysis(
        [paths.qc(s, method) for s in names],
        samples,
        cfg.analysis,
        paths.analysis(method),
        paths.markers(method),
        cellpin_files=[paths.cellpin(s, method) for s in names] if cfg.cellpin.enabled else None,
        out_cell_types=paths.cell_types(method),
        out_cell_type_markers=paths.cell_type_markers(method),
    )


@step.command("summary")
def step_summary(config: ConfigOpt):
    """Write summary.csv and the README that explains the results folder."""
    _setup_logging()
    from prospatial.summary import write_summary

    write_summary(*_load(config))


@step.command("report")
def step_report(config: ConfigOpt, method: MethodOpt):
    """Write the HTML report."""
    _setup_logging()
    from prospatial.report.build import build_report

    cfg, samples, paths = _load(config)
    names = list(samples["sample"])
    others = {m: [paths.qc_json(s, m) for s in names] for m in cfg.segmentation.methods if m != method}
    build_report(
        cfg,
        samples,
        method,
        paths.analysis(method),
        paths.markers(method),
        [paths.qc(s, method) for s in names],
        [paths.qc_json(s, method) for s in names],
        [paths.he_json(s) for s in names],
        [paths.he_png(s) for s in names],
        paths.report(method),
        cell_types_csv=paths.cell_types(method),
        cell_type_markers_csv=paths.cell_type_markers(method),
        cellpin_train_json=paths.cellpin_train_json if cfg.cellpin.enabled else None,
        cellpin_jsons=[paths.cellpin_json(s, method) for s in names] if cfg.cellpin.enabled else None,
        other_method_jsons=others or None,
    )


if __name__ == "__main__":
    app()
