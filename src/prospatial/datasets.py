"""Small public Xenium datasets, for trying ProSpatial and for the documentation.

The data are published by 10x Genomics under the Creative Commons Attribution 4.0 licence.
"""

from __future__ import annotations

import shutil
import urllib.request
import zipfile
from pathlib import Path

from prospatial import __version__

_BASE = "https://cf.10xgenomics.com/samples/xenium/2.0.0"
EXAMPLES = {
    # name: (folder name, url, approximate download size)
    "lung": (
        "Xenium_V1_human_Lung_2fov",
        f"{_BASE}/Xenium_V1_human_Lung_2fov/Xenium_V1_human_Lung_2fov_outs.zip",
        "280 MB",
    ),
    "breast": (
        "Xenium_V1_human_Breast_2fov",
        f"{_BASE}/Xenium_V1_human_Breast_2fov/Xenium_V1_human_Breast_2fov_outs.zip",
        "380 MB",
    ),
}


def download_example(name: str, dest: str | Path) -> Path:
    """Download and unpack one example into ``dest``. Returns the Xenium output folder."""
    if name not in EXAMPLES:
        raise ValueError(f"unknown example '{name}'; choose from {sorted(EXAMPLES)}")
    folder_name, url, _size = EXAMPLES[name]
    folder = Path(dest) / folder_name
    if folder.exists():
        return folder
    # Download and unpack next to the target and rename at the end: an interrupted run leaves no
    # half-filled folder that looks complete.
    Path(dest).mkdir(parents=True, exist_ok=True)
    archive = folder.with_name(folder_name + ".zip.part")
    unpacking = folder.with_name(folder_name + ".unpacking")
    # The server refuses Python's default client name.
    request = urllib.request.Request(url, headers={"User-Agent": f"prospatial/{__version__}"})  # noqa: S310
    with urllib.request.urlopen(request, timeout=120) as response, archive.open("wb") as out:  # noqa: S310
        shutil.copyfileobj(response, out)
    shutil.rmtree(unpacking, ignore_errors=True)
    with zipfile.ZipFile(archive) as zf:
        root = unpacking.resolve()
        for member in zf.namelist():
            if not (root / member).resolve().is_relative_to(root):
                raise RuntimeError(f"unsafe path in archive: {member}")
        zf.extractall(unpacking)
    unpacking.rename(folder)
    archive.unlink()
    return folder
