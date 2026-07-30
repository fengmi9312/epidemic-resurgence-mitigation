"""Optional Torch conversion helpers shared by scientific modules."""

from __future__ import annotations

import importlib
from typing import Any

try:
    from scipy import sparse
except ImportError:
    sparse = None

_torch_module = None
_torch_import_error = None


def require_torch():
    """Return the imported Torch module or raise a focused dependency error."""
    global _torch_module, _torch_import_error
    if _torch_module is None and _torch_import_error is None:
        try:
            _torch_module = importlib.import_module("torch")
        except (ImportError, OSError) as exc:
            _torch_import_error = exc
    if _torch_module is None:
        raise ImportError("torch is required") from _torch_import_error
    return _torch_module


def is_torch_tensor(value: Any) -> bool:
    """Identify a Torch tensor without loading Torch for ordinary NumPy use."""
    if value is None or type(value).__module__.split(".", 1)[0] != "torch":
        return False
    return bool(require_torch().is_tensor(value))


def to_torch_tensor(value: Any, *, device: Any = None, dtype: Any = None):
    """Convert a dense or SciPy-sparse numeric value to a Torch tensor."""
    torch_module = require_torch()
    device = torch_module.device("cpu") if device is None else torch_module.device(device)
    dtype = torch_module.float64 if dtype is None else dtype
    if torch_module.is_tensor(value):
        return value.to(device=device, dtype=dtype)
    if sparse is not None and sparse.issparse(value):
        value = value.toarray()
    return torch_module.as_tensor(value, device=device, dtype=dtype)


def resolve_torch_device_dtype(*values: Any, device: Any = None, dtype: Any = None):
    """Infer a Torch device and dtype from nested tensor-containing values."""
    torch_module = require_torch()
    pending = list(values)
    while pending and (device is None or dtype is None):
        value = pending.pop(0)
        if value is None:
            continue
        if torch_module.is_tensor(value):
            if device is None:
                device = value.device
            if dtype is None:
                dtype = value.dtype
            continue
        if isinstance(value, dict):
            pending.extend(value.values())
            continue
        if isinstance(value, (list, tuple)):
            pending.extend(value)
    device = torch_module.device("cpu") if device is None else torch_module.device(device)
    dtype = torch_module.float64 if dtype is None else dtype
    return device, dtype


__all__ = ["is_torch_tensor", "require_torch", "resolve_torch_device_dtype", "to_torch_tensor"]
