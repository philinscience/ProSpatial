"""A square region of interest, in microns: where to look when comparing segmentation methods."""

from __future__ import annotations

from dataclasses import asdict, dataclass
from pathlib import Path

import numpy as np

from prospatial import io


@dataclass(frozen=True)
class Roi:
    x_min: float
    y_min: float
    x_max: float
    y_max: float

    @classmethod
    def around(cls, center: tuple[float, float], size: float) -> Roi:
        half = size / 2
        return cls(center[0] - half, center[1] - half, center[0] + half, center[1] + half)

    @property
    def width(self) -> float:
        return self.x_max - self.x_min

    @property
    def height(self) -> float:
        return self.y_max - self.y_min

    @property
    def area_mm2(self) -> float:
        return self.width * self.height / 1e6

    @property
    def center(self) -> tuple[float, float]:
        return (self.x_min + self.x_max) / 2, (self.y_min + self.y_max) / 2

    def clip(self, width: float, height: float) -> Roi:
        """Restrict the square to a slide of ``width`` x ``height`` microns."""
        roi = Roi(max(self.x_min, 0.0), max(self.y_min, 0.0), min(self.x_max, width), min(self.y_max, height))
        if roi.width <= 0 or roi.height <= 0:
            raise ValueError(f"the region {self} lies outside the slide ({width:.0f} x {height:.0f} µm)")
        return roi

    def shrink(self, margin: float) -> Roi:
        return Roi(self.x_min + margin, self.y_min + margin, self.x_max - margin, self.y_max - margin)

    def contains(self, xy: np.ndarray) -> np.ndarray:
        xy = np.asarray(xy)
        return (
            (xy[:, 0] >= self.x_min)
            & (xy[:, 0] <= self.x_max)
            & (xy[:, 1] >= self.y_min)
            & (xy[:, 1] <= self.y_max)
        )

    def as_dict(self) -> dict:
        return asdict(self)


def pick_roi(xenium_dir: str | Path, size: float, quantile: float = 0.9) -> Roi:
    """Choose a square of ``size`` microns that is typical of dense tissue.

    The slide is cut into tiles of that size and the tile at the given quantile of the cell count
    (among tiles containing cells) is returned: clearly tissue, but not the single most crowded spot.
    """
    xy = io.read_cells(Path(xenium_dir))[["x_centroid", "y_centroid"]].to_numpy()
    if len(xy) == 0:
        raise ValueError(f"{xenium_dir}: the cells table is empty, give the region centre explicitly")
    x_edges = np.arange(xy[:, 0].min(), xy[:, 0].max() + size, size)
    y_edges = np.arange(xy[:, 1].min(), xy[:, 1].max() + size, size)
    counts, _, _ = np.histogram2d(xy[:, 0], xy[:, 1], bins=[x_edges, y_edges])
    occupied = np.argwhere(counts > 0)
    values = counts[occupied[:, 0], occupied[:, 1]]
    target = np.quantile(values, quantile, method="lower")
    ix, iy = occupied[np.argmin(np.abs(values - target))]
    return Roi(x_edges[ix], y_edges[iy], x_edges[ix] + size, y_edges[iy] + size)


def crop(sdata, roi: Roi):
    """Cut a SpatialData object down to the region. Transcripts must be in microns (as in Xenium)."""
    import spatialdata

    from prospatial.segment import pixels_per_micron

    scale = pixels_per_micron(sdata)
    cropped = spatialdata.bounding_box_query(
        sdata,
        axes=("x", "y"),
        min_coordinate=[roi.x_min * scale, roi.y_min * scale],
        max_coordinate=[roi.x_max * scale, roi.y_max * scale],
        target_coordinate_system="global",
    )
    # sopa finds the image and transcripts through these attributes. The path of the original folder
    # is left out: the square is no longer that dataset (Explorer export would link the full slide).
    cropped.attrs.update({k: v for k, v in sdata.attrs.items() if k != "xenium_output_path"})
    cropped.attrs.pop("xenium_output_path", None)
    return cropped
