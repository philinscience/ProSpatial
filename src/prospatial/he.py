"""Linking an H&E image to a Xenium sample.

An H&E image is linked through the sample sheet (``he_image``, optional ``he_alignment``) or picked up
automatically when the files exported by Xenium Explorer sit in the Xenium output folder
(``*he_image.ome.tif`` and ``*he_imagealignment.csv``).

The alignment file is the 3x3 matrix Xenium Explorer exports. It maps H&E pixels to pixels of the
Xenium morphology image. Without it the image is still linked and shown, but marked as unregistered.
"""

from __future__ import annotations

import logging
from pathlib import Path

import numpy as np
import pandas as pd

from prospatial import io

log = logging.getLogger(__name__)

HE_IMAGE_SUFFIX = "he_image.ome.tif"
HE_ALIGNMENT_SUFFIX = "he_imagealignment.csv"
DEFAULT_PIXEL_SIZE = 0.2125


def _none(value) -> bool:
    return value is None or (isinstance(value, float) and np.isnan(value)) or value == ""


def resolve(xenium_dir, he_image=None, he_alignment=None) -> tuple[str | None, str | None]:
    """Return (image, alignment), auto-detecting Xenium Explorer exports in the bundle folder."""
    he_image = None if _none(he_image) else str(he_image)
    he_alignment = None if _none(he_alignment) else str(he_alignment)
    folder = Path(xenium_dir)
    if he_image is None:
        found = sorted(folder.glob(f"*{HE_IMAGE_SUFFIX}"))
        if len(found) == 1:
            he_image = str(found[0])
        elif len(found) > 1:
            log.warning("%s: several H&E images found, name one in the sample sheet", folder)
    if he_image is not None and he_alignment is None:
        stem = Path(he_image).name.removesuffix(HE_IMAGE_SUFFIX)
        candidate = Path(he_image).with_name(f"{stem}{HE_ALIGNMENT_SUFFIX}")
        if candidate.exists():
            he_alignment = str(candidate)
    return he_image, he_alignment


def load_alignment(path: str | Path) -> np.ndarray:
    """Read the 3x3 affine matrix (H&E pixel -> morphology pixel)."""
    matrix = pd.read_csv(path, header=None).to_numpy(dtype=float)
    if matrix.shape == (2, 3):
        matrix = np.vstack([matrix, [0.0, 0.0, 1.0]])
    if matrix.shape != (3, 3):
        raise ValueError(f"{path}: expected a 3x3 alignment matrix, got shape {matrix.shape}")
    if abs(np.linalg.det(matrix[:2, :2])) < 1e-12:
        raise ValueError(f"{path}: alignment matrix is not invertible")
    return matrix


def read_thumbnail(path: str | Path, max_px: int) -> tuple[np.ndarray, float]:
    """Read an RGB overview of a (pyramidal) TIFF.

    Returns the image as ``(y, x, 3)`` uint8 and the factor ``thumbnail pixel / full-resolution pixel``.
    """
    import tifffile

    with tifffile.TiffFile(path) as tif:
        series = tif.series[0]
        levels = list(series.levels)
        full = _yx(levels[0])
        # Smallest pyramid level that is still at least max_px on its long side.
        chosen = levels[0]
        for level in levels:
            if max(_yx(level)) >= max_px:
                chosen = level
        image = _to_rgb(chosen.asarray(), chosen.axes)
    scale = image.shape[0] / full[0]
    step = int(np.ceil(max(image.shape[:2]) / max_px))
    if step > 1:
        image = image[::step, ::step]
        scale = scale / step
    return np.ascontiguousarray(image), float(scale)


def _yx(level) -> tuple[int, int]:
    axes = level.axes
    return level.shape[axes.index("Y")], level.shape[axes.index("X")]


def _to_rgb(array: np.ndarray, axes: str) -> np.ndarray:
    channel_axis = next((a for a in ("S", "C") if a in axes), None)
    keep = [a for a in ("Y", "X", channel_axis) if a]
    # Drop any leading singleton axes (T, Z, ...).
    index = tuple(slice(None) if a in keep else 0 for a in axes)
    array = array[index]
    remaining = [a for a in axes if a in keep]
    array = np.transpose(array, [remaining.index(a) for a in keep])
    if array.ndim == 2:
        array = np.repeat(array[..., None], 3, axis=2)
    if array.shape[2] == 1:
        array = np.repeat(array, 3, axis=2)
    array = array[..., :3]
    if array.dtype != np.uint8:
        array = array.astype(np.float32)
        top = float(array.max()) or 1.0
        array = (255 * array / top).astype(np.uint8)
    return array


def microns_to_he_pixels(xy_microns: np.ndarray, matrix: np.ndarray, pixel_size: float) -> np.ndarray:
    """Map Xenium coordinates (microns) to full-resolution H&E pixel coordinates."""
    morph_px = np.asarray(xy_microns, dtype=float) / pixel_size
    homogeneous = np.c_[morph_px, np.ones(len(morph_px))]
    he_px = homogeneous @ np.linalg.inv(matrix).T
    return he_px[:, :2] / he_px[:, 2:3]


def link_sample(
    sample: str,
    xenium_dir: str | Path,
    he_image: str | None,
    he_alignment: str | None,
    out_json: str | Path,
    out_png: str | Path,
    max_px: int = 2000,
    max_cells: int = 50000,
    seed: int = 0,
) -> dict:
    """Record the H&E link for a sample and draw an overview with the cell centroids on top.

    Always writes ``out_json`` and ``out_png`` (a placeholder when no image is linked), so the workflow
    has the same outputs for every sample.
    """
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    info: dict = {"sample": sample, "linked": False, "registered": False, "image": None, "alignment": None}
    out_png = Path(out_png)
    out_png.parent.mkdir(parents=True, exist_ok=True)

    if he_image is None:
        fig, ax = plt.subplots(figsize=(4, 1.2))
        ax.text(0.5, 0.5, "No H&E image linked", ha="center", va="center", color="#666666")
        ax.axis("off")
        fig.savefig(out_png, dpi=100)
        plt.close(fig)
        io.write_json(info, out_json)
        return info

    thumb, scale = read_thumbnail(he_image, max_px)
    info.update(
        linked=True, image=str(he_image), thumbnail_scale=scale, thumbnail_shape=list(thumb.shape[:2])
    )

    height, width = thumb.shape[:2]
    fig, ax = plt.subplots(figsize=(8, 8 * height / width))
    ax.imshow(thumb)
    if he_alignment is not None:
        matrix = load_alignment(he_alignment)
        pixel_size = float(io.read_experiment(xenium_dir).get("pixel_size", DEFAULT_PIXEL_SIZE))
        cells = io.read_cells(Path(xenium_dir))
        xy = cells[["x_centroid", "y_centroid"]].to_numpy()
        if max_cells and len(xy) > max_cells:
            xy = xy[np.random.default_rng(seed).choice(len(xy), max_cells, replace=False)]
        px = microns_to_he_pixels(xy, matrix, pixel_size) * scale
        inside = (px[:, 0] >= 0) & (px[:, 0] < width) & (px[:, 1] >= 0) & (px[:, 1] < height)
        ax.scatter(px[:, 0], px[:, 1], s=1.5, c="#257de0", alpha=0.5, linewidths=0, rasterized=True)
        info.update(
            registered=True,
            alignment=str(he_alignment),
            matrix=matrix.tolist(),
            pixel_size=pixel_size,
            fraction_cells_inside_image=float(inside.mean()),
        )
        ax.set_title(f"{sample}: H&E with Xenium cell centroids", fontsize=10, color="#191919", loc="left")
    else:
        ax.set_title(f"{sample}: H&E (linked, not registered)", fontsize=10, color="#191919", loc="left")
    ax.set_xlim(0, width)
    ax.set_ylim(height, 0)
    ax.axis("off")
    fig.savefig(out_png, dpi=150, bbox_inches="tight")
    plt.close(fig)
    io.write_json(info, out_json)
    return info
