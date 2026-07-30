"""Shared numerical and domain-independent support modules."""
from .tensors import is_torch_tensor, require_torch, resolve_torch_device_dtype, to_torch_tensor

__all__ = ["is_torch_tensor", "require_torch", "resolve_torch_device_dtype", "to_torch_tensor"]
