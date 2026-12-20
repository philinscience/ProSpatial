"""Step 1: produce the standard cell table for one sample and one segmentation method.

``10x`` reads the segmentation shipped with the Xenium output. ``cellpose_dapi``, ``cellpose``, ``proseg``
and ``baysor`` re-segment through the sopa Python API. Whatever the method, counting transcripts per cell is done the
same way (:func:`aggregate`), so the methods can be compared like for like.

The three building blocks are also used by :mod:`prospatial.compare`:

* :func:`read_sdata`  - Xenium folder -> SpatialData
* :func:`run_method`  - add the cell boundaries of one method, return their key
* :func:`aggregate`   - boundaries -> standard cell table
"""

from __future__ import annotations

import copy
import logging
import shutil
import tomllib
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

from prospatial import device, io, tools
from prospatial.config import Config, SegmentationConfig

log = logging.getLogger(__name__)

DAPI = "DAPI"  # name of the nuclear stain in Xenium morphology images
# Name of the boundaries each method adds to the SpatialData object.
SHAPES_KEYS = {
    "10x": "cell_boundaries",
    "cellpose_dapi": "cellpose_dapi_boundaries",
    "cellpose": "cellpose_boundaries",
    "proseg": "proseg_boundaries",
    "baysor": "baysor_boundaries",
}


def segment_sample(
    cfg: Config,
    sample: str,
    xenium_dir: str | Path,
    method: str,
    out_h5ad: str | Path,
    out_zarr: str | Path | None = None,
    out_explorer: str | Path | None = None,
    he_image: str | Path | None = None,
    he_alignment: str | Path | None = None,
    exclude_region: str | Path | None = None,
) -> ad.AnnData:
    """Write the standard cell table of one sample; optionally also a SpatialData zarr and Explorer files.

    ``exclude_region``: GeoJSON file of polygons in Xenium coordinates (microns). Cells whose centroid
    lies inside are removed from the cell table (the SpatialData zarr keeps every outline).
    """
    xenium_dir = Path(xenium_dir)
    if method == "10x":
        adata = io.read_10x_table(xenium_dir, sample)
        if out_zarr is not None:
            sdata = _read_full_10x(xenium_dir)
            _add_he(sdata, he_image, he_alignment)
            _write_zarr(sdata, out_zarr)
    else:
        adata = _resegment(cfg, sample, xenium_dir, method, out_zarr, out_explorer, he_image, he_alignment)
    adata.uns["prospatial"]["xenium_dir"] = str(xenium_dir)
    if exclude_region is not None:
        adata = exclude_cells(adata, exclude_region)
    io.write_h5ad(adata, out_h5ad)
    log.info("%s [%s]: %d cells x %d genes -> %s", sample, method, adata.n_obs, adata.n_vars, out_h5ad)
    return adata


def exclude_cells(adata: ad.AnnData, region_file: str | Path) -> ad.AnnData:
    """Remove the cells whose centroid lies inside the polygons of ``region_file`` (GeoJSON, microns)."""
    import geopandas as gpd
    import shapely

    region = gpd.read_file(region_file).geometry.union_all()
    xy = np.asarray(adata.obsm["spatial"], dtype=float)
    inside = shapely.contains_xy(region, xy[:, 0], xy[:, 1])
    kept = adata[~inside].copy()
    kept.uns["prospatial"]["excluded_region"] = {
        "file": str(region_file),
        "n_cells_removed": int(inside.sum()),
    }
    log.info("%s: %d cells inside the excluded region removed", region_file, int(inside.sum()))
    return kept


def _resegment(cfg, sample, xenium_dir, method, out_zarr, out_explorer, he_image, he_alignment):
    import sopa
    import spatialdata

    sdata = read_sdata(xenium_dir, cfg.segmentation)
    _add_he(sdata, he_image, he_alignment)
    if out_zarr is not None:
        # Work on the on-disk object, so sopa caches its patches next to the data.
        _write_zarr(sdata, out_zarr)
        sdata = spatialdata.read_zarr(out_zarr)

    shapes_key = run_method(sdata, method, cfg)
    adata = aggregate(sdata, shapes_key, cfg.segmentation, sample, method)

    if out_explorer is not None:
        sopa.io.explorer.write(str(out_explorer), sdata, shapes_key=shapes_key, gene_column="feature_name")
    return adata


def read_sdata(xenium_dir: str | Path, seg: SegmentationConfig, with_10x_boundaries: bool = False):
    """Morphology image and transcripts (and, on request, the 10x cell boundaries) as SpatialData."""
    import sopa

    return sopa.io.xenium(
        xenium_dir, qv_threshold=seg.qv_threshold, cells_boundaries=with_10x_boundaries, aligned_images=False
    )


def run_method(sdata, method: str, cfg: Config) -> str:
    """Run one segmentation method on ``sdata`` and return the key of the boundaries it added."""
    import sopa

    seg = cfg.segmentation
    shapes_key = SHAPES_KEYS[method]
    if method == "10x":
        if shapes_key not in sdata.shapes:
            raise ValueError("the 10x boundaries were not loaded: read_sdata(..., with_10x_boundaries=True)")
    elif method in ("cellpose_dapi", "cellpose"):
        c = seg.cellpose
        sopa.make_image_patches(sdata, patch_width=c.patch_width_pixel, patch_overlap=c.patch_overlap_pixel)
        sopa.segmentation.cellpose(
            sdata,
            channels=[DAPI] if method == "cellpose_dapi" else c.channels,
            diameter=c.diameter,
            flow_threshold=c.flow_threshold,
            cellprob_threshold=c.cellprob_threshold,
            min_area=c.min_area,
            gpu=device.use_gpu(c.gpu),
            pretrained_model=c.pretrained_model,
            key_added=shapes_key,
        )
    elif method == "proseg":
        tools.require("proseg")
        tools.activate()
        p = seg.proseg
        sopa.make_transcript_patches(sdata, patch_width=None, prior_shapes_key=p.prior_shapes_key)
        sopa.segmentation.proseg(sdata, command_line_suffix=p.command_line_suffix, key_added=shapes_key)
    elif method == "baysor":
        tools.require("baysor")
        tools.activate()
        b = seg.baysor
        sopa.make_transcript_patches(
            sdata,
            patch_width=b.patch_width_microns,
            patch_overlap=b.patch_overlap_microns,
            prior_shapes_key=b.prior_shapes_key,
        )
        sopa.segmentation.baysor(sdata, config=_baysor_config(b.config), key_added=shapes_key)
    else:
        raise ValueError(f"unknown segmentation method: {method}")
    return shapes_key


def _baysor_config(config: dict | str | None) -> dict | None:
    """Baysor settings as a fresh dict (sopa changes the dict it is given); a path is read as TOML."""
    if config is None:
        return None
    if isinstance(config, dict):
        return copy.deepcopy(config)
    with Path(config).open("rb") as fh:
        return tomllib.load(fh)


def aggregate(sdata, shapes_key: str, seg: SegmentationConfig, sample: str, method: str) -> ad.AnnData:
    """Count transcripts inside the boundaries ``shapes_key`` and return the standard cell table."""
    import sopa

    # sopa reuses a table left by an earlier step (proseg writes its own, without control features).
    # Dropping it makes every method count the same way: transcripts inside the cell polygon.
    if "table" in sdata.tables and not (method == "proseg" and seg.proseg.counts == "proseg"):
        del sdata.tables["table"]
    # Count control features too: they are needed for QC and are moved to obs by standardize_table.
    previous = sopa.settings.gene_exclude_pattern
    sopa.settings.gene_exclude_pattern = None
    try:
        sopa.aggregate(
            sdata, shapes_key=shapes_key, aggregate_channels=False, min_transcripts=seg.min_transcripts
        )
    finally:
        sopa.settings.gene_exclude_pattern = previous

    table = sdata.tables["table"].copy()
    outlines = boundaries_in_microns(sdata, shapes_key).geometry.loc[table.obs_names]
    centroids = outlines.centroid
    table.obsm["spatial"] = np.c_[centroids.x.to_numpy(), centroids.y.to_numpy()]
    table.obs = pd.DataFrame(
        {"cell_id": table.obs_names.astype(str), "cell_area": outlines.area.to_numpy()}, index=table.obs_names
    )
    return io.standardize_table(table, sample=sample, method=method)


def transcripts_key(sdata) -> str:
    from sopa.constants import SopaAttrs

    return sdata.attrs.get(SopaAttrs.TRANSCRIPTS) or next(iter(sdata.points))


def boundaries_in_microns(sdata, shapes_key: str):
    """Cell outlines as a plain GeoDataFrame in microns (the coordinates of the transcripts)."""
    import geopandas as gpd
    import sopa

    outlines = sopa.utils.to_intrinsic(sdata, shapes_key, transcripts_key(sdata))
    # A fresh frame: the original carries SpatialData transformations that cannot be saved to parquet.
    return gpd.GeoDataFrame(geometry=outlines.geometry.to_numpy(), index=outlines.index.astype(str))


def pixels_per_micron(sdata) -> float:
    """Pixels of the morphology image per micron (transcript coordinates are in microns)."""
    from spatialdata.transformations import get_transformation

    transcripts = sdata[transcripts_key(sdata)]
    matrix = get_transformation(transcripts, "global").to_affine_matrix(("x", "y"), ("x", "y"))
    return float(np.sqrt(abs(np.linalg.det(matrix[:2, :2]))))


def _read_full_10x(xenium_dir: Path):
    """Full SpatialData object, falling back to fewer images when morphology files are non-standard."""
    import spatialdata_io

    attempts = [
        {"morphology_focus": True, "morphology_mip": False},
        {"morphology_focus": False, "morphology_mip": True},
        {"morphology_focus": False, "morphology_mip": False},
    ]
    last_error: Exception | None = None
    for kwargs in attempts:
        try:
            return spatialdata_io.xenium(xenium_dir, aligned_images=False, **kwargs)
        except (ValueError, FileNotFoundError, KeyError, AssertionError) as err:
            log.warning("reading %s with %s failed: %s", xenium_dir, kwargs, err)
            last_error = err
    raise RuntimeError(f"could not read {xenium_dir} as SpatialData") from last_error


def _add_he(sdata, he_image, he_alignment) -> None:
    if he_image is None:
        return
    import spatialdata_io

    sdata.images["he_image"] = spatialdata_io.xenium_aligned_image(
        he_image, he_alignment, c_coords=None, rgba=True
    )
    if he_alignment is None:
        log.warning("H&E image stored without an alignment file: it is not registered to the Xenium data")


def _write_zarr(sdata, out_zarr) -> None:
    out_zarr = Path(out_zarr)
    if out_zarr.exists():
        shutil.rmtree(out_zarr)
    out_zarr.parent.mkdir(parents=True, exist_ok=True)
    sdata.write(out_zarr)
