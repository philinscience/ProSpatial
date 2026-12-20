"""The two segmentation tools that are not Python packages: proseg (Rust) and Baysor (C++).

``prospatial tools install`` puts them into a private folder, so nothing else on the machine changes::

    <tools_dir>/bin/       links to the two programs, and nothing else (this is what goes on PATH)
    <tools_dir>/conda/     a conda environment, when conda did the install
    <tools_dir>/release/   the Baysor release, when it was downloaded
    <tools_dir>/cargo/     proseg built with cargo

Install order:

1. conda / mamba / micromamba, if present: both tools from bioconda (Linux and macOS, x86 and ARM).
2. Otherwise, or if conda fails: Baysor from its GitHub release (checksum-verified) and proseg through
   ``cargo install``.
"""

from __future__ import annotations

import hashlib
import logging
import os
import platform
import re
import shutil
import subprocess
import tarfile
import tempfile
import urllib.request
from pathlib import Path

from platformdirs import user_data_dir

log = logging.getLogger(__name__)

TOOLS = ("proseg", "baysor")
CONDA_PACKAGES = {"proseg": "rust-proseg", "baysor": "baysor-cpp"}
BAYSOR_VERSION = "0.9.0"
BAYSOR_RELEASE = f"https://github.com/kharchenkolab/Baysor/releases/download/cpp-{BAYSOR_VERSION}"
BAYSOR_ASSETS = {
    ("Linux", "x86_64"): f"baysor-{BAYSOR_VERSION}-linux-x86_64.tar.gz",
    ("Darwin", "arm64"): f"baysor-{BAYSOR_VERSION}-macos-arm64.tar.gz",
}


def tools_dir() -> Path:
    """Private install folder. Override with the ``PROSPATIAL_TOOLS`` environment variable."""
    return Path(os.environ.get("PROSPATIAL_TOOLS") or Path(user_data_dir("prospatial")) / "tools")


def _bin_dir() -> Path:
    return tools_dir() / "bin"


def find(name: str) -> Path | None:
    """Path of an installed tool, or ``None``.

    Looks where sopa will look, in the same order: ``PATH`` first, then the private folder (which
    :func:`activate` appends to ``PATH``), then the default folders of cargo and Julia.
    """
    on_path = shutil.which(name)
    if on_path:
        return Path(on_path)
    home = Path.home()
    for folder in (_bin_dir(), home / ".cargo" / "bin", home / ".julia" / "bin"):
        candidate = folder / name
        if candidate.is_file() and os.access(candidate, os.X_OK):
            return candidate
    return None


def version(name: str) -> str | None:
    """Version of an installed tool, ``"unknown version"`` if it cannot be told, ``None`` if absent."""
    exe = find(name)
    if exe is None:
        return None
    try:
        out = subprocess.run([str(exe), "--version"], capture_output=True, text=True, timeout=60)
        match = re.search(r"\d+\.\d+(\.\d+)?", out.stdout) if out.returncode == 0 else None
    except (OSError, subprocess.TimeoutExpired):
        match = None
    if match:
        return match.group(0)
    # Baysor (C++) has no version flag: read it from where the program was installed.
    target = exe.resolve()
    for meta in (target.parent.parent / "conda-meta").glob(f"{CONDA_PACKAGES[name]}-*.json"):
        return meta.name.removeprefix(f"{CONDA_PACKAGES[name]}-").split("-")[0]
    in_folder_name = re.search(rf"{name}-(\d+\.\d+\.\d+)", str(target))
    return in_folder_name.group(1) if in_folder_name else "unknown version"


def require(name: str) -> Path:
    """Path of a tool, or an error that says how to get it."""
    exe = find(name)
    if exe is None:
        raise RuntimeError(f"'{name}' is not installed. Run:  prospatial tools install {name}")
    return exe


def activate() -> None:
    """Make privately installed tools visible to sopa, which looks them up on ``PATH``.

    The folder is appended, so a program already on ``PATH`` keeps priority, and it only holds the
    two tools, so nothing else on ``PATH`` is shadowed.
    """
    current = os.environ.get("PATH", "").split(os.pathsep)
    folder = str(_bin_dir())
    if _bin_dir().is_dir() and folder not in current:
        os.environ["PATH"] = os.pathsep.join([*current, folder])


def install(names: list[str] | None = None, force: bool = False) -> dict[str, Path]:
    """Install the named tools (default: both) into :func:`tools_dir`. Returns their paths."""
    names = list(names or TOOLS)
    unknown = sorted(set(names) - set(TOOLS))
    if unknown:
        raise ValueError(f"unknown tool(s) {unknown}; choose from {list(TOOLS)}")
    todo = [n for n in names if force or find(n) is None]
    conda = next((c for c in ("mamba", "micromamba", "conda") if shutil.which(c)), None)
    if todo and conda:
        try:
            _install_with_conda(conda, todo, force)
            todo = []
        except (subprocess.CalledProcessError, OSError) as err:
            log.warning("installing with %s failed (%s); trying without conda", conda, err)
    for name in todo:
        (_install_baysor_release if name == "baysor" else _install_proseg_with_cargo)()
    return {n: require(n) for n in names}


def _link(name: str, target: Path) -> None:
    """Expose one program in the private ``bin`` folder."""
    link = _bin_dir() / name
    link.parent.mkdir(parents=True, exist_ok=True)
    link.unlink(missing_ok=True)
    link.symlink_to(target)


def _install_with_conda(conda: str, names: list[str], force: bool) -> None:
    prefix = tools_dir() / "conda"
    prefix.parent.mkdir(parents=True, exist_ok=True)
    exists = (prefix / "conda-meta").is_dir()
    cmd = [conda, "install" if exists else "create", "--yes", "--prefix", str(prefix)]
    cmd += ["--override-channels", "-c", "conda-forge", "-c", "bioconda"]
    if exists and force:
        cmd.append("--force-reinstall")
    cmd += [CONDA_PACKAGES[n] for n in names]
    log.info("installing %s: %s", ", ".join(names), " ".join(cmd))
    subprocess.run(cmd, check=True)
    for name in names:
        _link(name, prefix / "bin" / name)


def _install_baysor_release() -> None:
    asset = BAYSOR_ASSETS.get((platform.system(), platform.machine()))
    if asset is None:
        raise RuntimeError(
            f"no Baysor binary for {platform.system()} {platform.machine()}; "
            "install conda and run this command again, or build Baysor from source"
        )
    target = tools_dir() / "release"
    with tempfile.TemporaryDirectory() as tmp:
        archive = Path(tmp) / asset
        _download(f"{BAYSOR_RELEASE}/{asset}", archive)
        sums = Path(tmp) / "SHA256SUMS"
        _download(f"{BAYSOR_RELEASE}/SHA256SUMS", sums)
        expected = {
            line.split()[1].lstrip("*"): line.split()[0] for line in sums.read_text().splitlines() if line
        }
        if expected.get(asset) != hashlib.sha256(archive.read_bytes()).hexdigest():
            raise RuntimeError(f"checksum mismatch for {asset}; refusing to install it")
        unpacked = Path(tmp) / "unpacked"
        with tarfile.open(archive) as tar:
            tar.extractall(unpacked, filter="data")
        binary = next((p for p in unpacked.rglob("baysor") if p.is_file()), None)
        if binary is None:
            raise RuntimeError(f"{asset} does not contain a 'baysor' executable")
        # Keep the release folder together: it ships libraries next to the program.
        shutil.rmtree(target, ignore_errors=True)
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copytree(unpacked, target, symlinks=True)
        installed = target / binary.relative_to(unpacked)
    installed.chmod(0o755)
    _link("baysor", installed)


def _install_proseg_with_cargo() -> None:
    cargo = shutil.which("cargo") or str(Path.home() / ".cargo" / "bin" / "cargo")
    if not Path(cargo).exists():
        raise RuntimeError(
            "proseg needs conda or the Rust toolchain. Either install conda (then run this command "
            "again), or install Rust from https://rustup.rs and run this command again."
        )
    root = tools_dir() / "cargo"
    subprocess.run([cargo, "install", "proseg", "--root", str(root)], check=True)
    _link("proseg", root / "bin" / "proseg")


def _download(url: str, dest: Path) -> None:
    log.info("downloading %s", url)
    with urllib.request.urlopen(url, timeout=120) as response, dest.open("wb") as out:  # noqa: S310
        shutil.copyfileobj(response, out)
