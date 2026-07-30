"""Small, domain-independent helpers retained from the legacy utility file."""

from __future__ import annotations

from collections.abc import Hashable, MutableMapping
from typing import Any, TypeVar

import numpy as np
from numpy.typing import NDArray

K = TypeVar("K", bound=Hashable)


def _integer(value: int, *, name: str, minimum: int) -> int:
    if isinstance(value, (bool, np.bool_, str, bytes)):
        raise ValueError(f"{name} must be an integer")
    try:
        numeric = float(value)
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValueError(f"{name} must be an integer") from exc
    if not np.isfinite(numeric) or not numeric.is_integer():
        raise ValueError(f"{name} must be an integer")
    result = int(numeric)
    if result < minimum:
        raise ValueError(f"{name} must be at least {minimum}")
    return result


def ensure_list_entry(mapping: MutableMapping[K, Any], key: K) -> list[Any]:
    """Return a list stored at ``key``, creating it when absent.

    Unlike the legacy helper, an existing non-list value is rejected where the
    type mismatch originates instead of failing later during an append.
    """
    if key not in mapping:
        mapping[key] = []
    value = mapping[key]
    if not isinstance(value, list):
        raise TypeError(f"mapping[{key!r}] must be a list")
    return value


def split_integer(total: int, chunk_size: int) -> NDArray[np.int64]:
    """Split a non-negative integer into fixed chunks and one remainder."""
    total = _integer(total, name="total", minimum=0)
    chunk_size = _integer(chunk_size, name="chunk_size", minimum=1)
    full_chunks, remainder = divmod(total, chunk_size)
    result = np.full(full_chunks + int(remainder > 0), chunk_size, dtype=np.int64)
    if remainder:
        result[-1] = remainder
    return result


def reverse_history_stop(position: int, window_length: int) -> int | None:
    """Return the exclusive stop used by a negative-step history slice."""
    position = _integer(position, name="position", minimum=0)
    window_length = _integer(window_length, name="window_length", minimum=1)
    stop = position - window_length
    return None if stop < 0 else stop


def available_history_length(position: int, window_length: int) -> int:
    """Return the number of history rows available at ``position``."""
    position = _integer(position, name="position", minimum=0)
    window_length = _integer(window_length, name="window_length", minimum=1)
    return min(position + 1, window_length)


__all__ = [
    "available_history_length",
    "ensure_list_entry",
    "reverse_history_stop",
    "split_integer",
]
