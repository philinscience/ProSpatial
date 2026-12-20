"""Sample sheet handling: one sample, many samples, optional metadata and H&E links."""

from __future__ import annotations

import os
import re
from pathlib import Path

import pandas as pd

from prospatial.config import Config

RESERVED = ["sample", "path", "he_image", "he_alignment", "exclude_region"]
_BUNDLE_MARKERS = ("experiment.xenium", "cell_feature_matrix.h5")


def is_xenium_bundle(path: str | Path) -> bool:
    path = Path(path)
    return path.is_dir() and any((path / m).exists() for m in _BUNDLE_MARKERS)


def sample_name_from_folder(folder: str | Path) -> str:
    """Derive a sample name from a Xenium output folder.

    ``output-XETG00050__0021612__CSC391__20240711__111517`` -> ``CSC391``.
    Folders that do not follow the instrument naming keep their own name.
    """
    name = Path(folder).name
    parts = name.split("__")
    if name.startswith("output-") and len(parts) >= 5 and re.fullmatch(r"\d{8}", parts[-2]):
        return sanitize("__".join(parts[2:-2]))
    return sanitize(name)


def sanitize(name: str) -> str:
    cleaned = re.sub(r"[^A-Za-z0-9._-]+", "_", str(name)).strip("_")
    if not cleaned:
        raise ValueError(f"cannot derive a usable sample name from {name!r}")
    return cleaned


def discover(root: str | Path, exclude: list[str] | None = None) -> pd.DataFrame:
    """Find Xenium output folders below ``root`` (or ``root`` itself)."""
    root = Path(root)
    exclude = set(exclude or [])
    if is_xenium_bundle(root):
        found = [root]
    else:
        found = []
        for current, dirs, _files in os.walk(root):
            dirs[:] = sorted(d for d in dirs if d not in exclude)
            if is_xenium_bundle(current):
                found.append(Path(current))
                dirs[:] = []  # a bundle does not contain further bundles
    rows = [{"sample": sample_name_from_folder(p), "path": str(p)} for p in found]
    rows = [r for r in rows if r["sample"] not in exclude]
    if not rows:
        raise FileNotFoundError(f"no Xenium output folder found under {root}")
    df = pd.DataFrame(rows)
    # Same region name on several slides: fall back to the unique folder name.
    dup = df["sample"].duplicated(keep=False)
    df.loc[dup, "sample"] = [sanitize(Path(p).name) for p in df.loc[dup, "path"]]
    return df.sort_values("sample").reset_index(drop=True)


def _read_table(path: Path) -> pd.DataFrame:
    sep = "\t" if path.suffix.lower() in {".tsv", ".txt"} else ","
    return pd.read_csv(path, sep=sep, dtype=str, keep_default_na=False, na_values=[""])


def load_samples(cfg: Config) -> pd.DataFrame:
    """Return the validated sample table.

    Columns: ``sample``, ``path``, ``he_image``, ``he_alignment`` followed by any metadata columns.
    """
    if cfg.samples is not None:
        df = _read_table(cfg.samples)
        base = cfg.samples.parent
        if "path" not in df.columns:
            raise ValueError(f"{cfg.samples}: a `path` column is required")
        for col in ("path", "he_image", "he_alignment", "exclude_region"):
            if col in df.columns:
                df[col] = [
                    None
                    if pd.isna(v)
                    else str(p if (p := Path(v).expanduser()).is_absolute() else (base / p).resolve())
                    for v in df[col]
                ]
        if "sample" not in df.columns:
            df["sample"] = [sample_name_from_folder(p) for p in df["path"]]
        df["sample"] = [sanitize(s) for s in df["sample"]]
    else:
        df = discover(cfg.input, cfg.exclude)

    for col in ("he_image", "he_alignment", "exclude_region"):
        if col not in df.columns:
            df[col] = None

    if cfg.metadata is not None:
        meta = _read_table(cfg.metadata)
        if "sample" not in meta.columns:
            raise ValueError(f"{cfg.metadata}: a `sample` column is required")
        meta["sample"] = [sanitize(s) for s in meta["sample"]]
        if meta["sample"].duplicated().any():
            raise ValueError(f"{cfg.metadata}: duplicate sample names")
        clash = (set(meta.columns) & set(df.columns)) - {"sample"}
        if clash:
            raise ValueError(f"{cfg.metadata}: columns already in the sample sheet: {sorted(clash)}")
        missing = sorted(set(df["sample"]) - set(meta["sample"]))
        if missing:
            raise ValueError(f"{cfg.metadata}: no metadata row for sample(s) {missing}")
        df = df.merge(meta, on="sample", how="left", validate="one_to_one")

    _validate(df)
    meta_cols = [c for c in df.columns if c not in RESERVED]
    return df[RESERVED + meta_cols].reset_index(drop=True)


def _validate(df: pd.DataFrame) -> None:
    if df.empty:
        raise ValueError("the sample sheet has no rows")
    if df["sample"].duplicated().any():
        dups = sorted(df.loc[df["sample"].duplicated(), "sample"].unique())
        raise ValueError(f"duplicate sample names: {dups}")
    problems = []
    for row in df.itertuples():
        if _missing(row.path):
            problems.append(f"{row.sample}: no path given")
            continue
        if not is_xenium_bundle(row.path):
            problems.append(f"{row.sample}: {row.path} is not a Xenium output folder")
        for col in ("he_image", "he_alignment", "exclude_region"):
            value = getattr(row, col)
            if value is not None and not pd.isna(value) and not Path(value).exists():
                problems.append(f"{row.sample}: {col} not found: {value}")
        if _missing(row.he_image) and not _missing(row.he_alignment):
            problems.append(f"{row.sample}: he_alignment given without he_image")
    reserved_obs = {"qc_pass", "qc_fail_reason", "cell_id", "cell_area", "total_counts"}
    clash = sorted(reserved_obs & set(df.columns))
    if clash:
        problems.append(f"metadata columns clash with pipeline columns: {clash}")
    if problems:
        raise ValueError("invalid sample sheet:\n  " + "\n  ".join(problems))


def _missing(value) -> bool:
    return value is None or (isinstance(value, float) and pd.isna(value))


def metadata_columns(df: pd.DataFrame) -> list[str]:
    return [c for c in df.columns if c not in RESERVED]
