"""Hardware detection, so the same config runs on a laptop, a CPU server and a GPU node."""

from __future__ import annotations

from typing import Literal

GpuSetting = Literal["auto"] | bool


def _torch():
    """The torch module, or ``None`` when it is missing or cannot load (for example broken GPU libraries)."""
    try:
        import torch
    except (ImportError, OSError):
        return None
    return torch


def best_device() -> str:
    """``"cuda"`` (NVIDIA), ``"mps"`` (Apple Silicon) or ``"cpu"``, whichever torch can use here."""
    torch = _torch()
    if torch is None:
        return "cpu"
    if torch.cuda.is_available():
        return "cuda"
    mps = getattr(torch.backends, "mps", None)
    if mps is not None and mps.is_available():
        return "mps"
    return "cpu"


def torch_device(setting: str = "auto") -> str:
    """Device for model training (cellpin, scVI): ``"cuda"``, ``"mps"`` or ``"cpu"``.

    ``"auto"`` picks an NVIDIA GPU when there is one and the CPU otherwise. Apple GPUs are only used
    when asked for by name: neither model is tested on them.
    """
    if setting != "auto":
        return setting
    return "cuda" if best_device() == "cuda" else "cpu"


def lightning_accelerator(device: str) -> str:
    """The name PyTorch Lightning uses for a torch device."""
    return "gpu" if device == "cuda" else device


def use_gpu(setting: GpuSetting = "auto") -> bool:
    """Resolve a ``gpu`` config value. ``"auto"`` uses a GPU when one is present."""
    if setting == "auto":
        return best_device() != "cpu"
    return bool(setting)


def describe() -> dict:
    """Facts about the accelerator, for ``prospatial doctor`` and the reports."""
    info: dict = {"device": best_device(), "torch": None, "gpus": []}
    torch = _torch()
    if torch is None:
        return info
    info["torch"] = torch.__version__
    if torch.cuda.is_available():
        for i in range(torch.cuda.device_count()):
            props = torch.cuda.get_device_properties(i)
            info["gpus"].append(f"{props.name} ({props.total_memory / 1e9:.0f} GB)")
    elif info["device"] == "mps":
        info["gpus"].append("Apple Silicon GPU (MPS)")
    return info
