"""Shared numerical helpers used by the model mixins."""

from __future__ import annotations

import numpy as np
from numpy.typing import NDArray

from ...epidemiology.survival import as_survival_matrix, hazard_from_survival
from ...support.tensors import resolve_torch_device_dtype, to_torch_tensor
from ...support.utilities import available_history_length, reverse_history_stop


class HelpersMixin:
    """Provide history, survival-curve, and Torch conversion utilities."""

    @staticmethod
    def _get_head(pos: int, actual_len: int) -> int | None:
        """Return the exclusive lower slice bound for a reversed history window."""
        return reverse_history_stop(pos, actual_len)

    @staticmethod
    def _get_tail(pos: int, actual_len: int) -> int:
        """Return the effective number of history rows available at `pos`."""
        return available_history_length(pos, actual_len)

    @staticmethod
    def _get_srv_eff(srv: NDArray[np.float64], n_cols: int | None = None) -> NDArray[np.float64]:
        """Normalize a survival curve to a 2D, non-increasing, padded array."""
        if np.asarray(srv).ndim == 1 and n_cols is None:
            raise ValueError("n_cols must be provided when srv is a 1D array")
        return as_survival_matrix(srv, n_groups=n_cols, tail_policy="append_zero", atol=0.0)

    @staticmethod
    def _safe_hazard_from_survival(srv_eff: NDArray[np.float64]) -> NDArray[np.float64]:
        """Convert survival probabilities into step hazards without divide-by-zero."""
        return hazard_from_survival(srv_eff, atol=0.0)

    @staticmethod
    def _to_torch_tensor(value, *, device=None, dtype=None):
        """Convert dense or sparse numeric inputs to a Torch tensor."""
        return to_torch_tensor(value, device=device, dtype=dtype)

    @staticmethod
    def _resolve_torch_device_dtype(*values, device=None, dtype=None):
        """Infer a Torch device and dtype from nested tensor inputs."""
        return resolve_torch_device_dtype(*values, device=device, dtype=dtype)
