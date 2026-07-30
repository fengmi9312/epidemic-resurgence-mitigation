"""Shared normalization for optimizer-independent box bounds."""

from __future__ import annotations

import numpy as np


def normalize_bounds(bounds, size: int):
    """Return lower, upper, and keep-feasible arrays for generic box bounds."""
    if bounds is None:
        return None
    if hasattr(bounds, "lb") and hasattr(bounds, "ub"):
        lower = np.broadcast_to(np.asarray(bounds.lb, dtype=float), (size,)).copy()
        upper = np.broadcast_to(np.asarray(bounds.ub, dtype=float), (size,)).copy()
        keep_feasible = getattr(bounds, "keep_feasible", False)
    else:
        bounds_list = list(bounds)
        if len(bounds_list) != size:
            raise ValueError("bounds must provide one (lower, upper) pair per variable")
        lower = np.empty(size, dtype=float)
        upper = np.empty(size, dtype=float)
        for index, bound_pair in enumerate(bounds_list):
            if len(bound_pair) != 2:
                raise ValueError("each bounds entry must contain exactly two values")
            lower_value, upper_value = bound_pair
            lower[index] = -np.inf if lower_value is None else float(lower_value)
            upper[index] = np.inf if upper_value is None else float(upper_value)
        keep_feasible = False
    if np.any(np.isnan(lower)) or np.any(np.isnan(upper)):
        raise ValueError("bounds cannot contain NaN")
    if np.any(lower > upper):
        raise ValueError("each lower bound must be <= the corresponding upper bound")
    return lower, upper, keep_feasible


__all__ = ["normalize_bounds"]
