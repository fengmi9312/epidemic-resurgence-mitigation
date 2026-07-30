"""Stateful pre-vaccination parameterization and application."""

from __future__ import annotations

import numpy as np
from numpy.typing import NDArray

from ...prevaccination.calculations import susceptible_after_prevaccination
from ...support.tensors import is_torch_tensor, require_torch


def _coerce_prevac_vector(value, n_groups: int, *, name: str = "prevac") -> NDArray[np.float64]:
    """Broadcast or validate a pre-vaccination vector."""
    array = np.asarray(value, dtype=float)
    if array.ndim == 0:
        return np.full(n_groups, float(array), dtype=float)
    if array.ndim == 1 and len(array) == n_groups:
        return array.copy()
    raise ValueError(f"{name} must be a scalar or 1D array of length {n_groups}")


def _validate_prevac_params(prevac, efficacy, n_groups: int):
    """Validate pre-vaccination coverage and efficacy vectors."""
    coverage = _coerce_prevac_vector(prevac, n_groups, name="prevac")
    efficacy_array = _coerce_prevac_vector(efficacy, n_groups, name="efficacy")
    if np.any((coverage < 0.0) | (coverage > 1.0)):
        raise ValueError("all prevac values must be in [0, 1]")
    if np.any((efficacy_array < 0.0) | (efficacy_array > 1.0)):
        raise ValueError("all efficacy values must be in [0, 1]")
    return coverage, efficacy_array


class PrevacMixin:
    """Map selected pre-vaccination allocations to susceptible-state changes."""

    def calc_param_from_prevac_strategy(self, prevac, *, efficacy, st=None, device=None, dtype=None, validate_bounds: bool = True):
        """Convert coverage into an explicitly reduced susceptible vector."""
        if is_torch_tensor(prevac):
            torch = require_torch()
            def coerce_tensor(value, name):
                tensor = self._to_torch_tensor(value, device=device, dtype=dtype)
                if tensor.ndim == 0:
                    return torch.full((self._n_groups,), float(tensor.item()), device=tensor.device, dtype=tensor.dtype)
                if tensor.ndim == 1 and len(tensor) == self._n_groups:
                    return tensor
                raise ValueError(f"{name} must be scalar or 1D of length n_groups")

            coverage_t = coerce_tensor(prevac, "prevac")
            efficacy_t = coerce_tensor(efficacy, "efficacy")
            if validate_bounds and (torch.any((coverage_t < 0.0) | (coverage_t > 1.0)) or torch.any((efficacy_t < 0.0) | (efficacy_t > 1.0))):
                raise ValueError("prevac and efficacy values must be in [0, 1]")
            susceptible_t = self._to_torch_tensor(self._s[self._current_step] if st is None else st, device=coverage_t.device, dtype=coverage_t.dtype).reshape(-1)
            reduction_t = coverage_t * efficacy_t
            if torch.any(susceptible_t < reduction_t):
                raise ValueError("prevac * efficacy cannot exceed s_state population")
            return {"st": susceptible_t - reduction_t}

        if validate_bounds:
            coverage, efficacy_array = _validate_prevac_params(prevac, efficacy, self._n_groups)
        else:
            coverage = _coerce_prevac_vector(prevac, self._n_groups, name="prevac")
            efficacy_array = _coerce_prevac_vector(efficacy, self._n_groups, name="efficacy")
        susceptible = self._s[self._current_step].copy() if st is None else np.asarray(st, dtype=float).reshape(-1)
        if validate_bounds:
            reduced_susceptible = susceptible_after_prevaccination(susceptible, coverage, efficacy_array)
        else:
            reduction = coverage * efficacy_array
            if np.any(susceptible < reduction):
                raise ValueError("prevac * efficacy cannot exceed s_state population")
            reduced_susceptible = susceptible - reduction
        return {"st": reduced_susceptible}

    def set_prevac(self, prevac, efficacy) -> None:
        """Apply a selected pre-vaccination allocation to the current state."""
        coverage, efficacy_array = _validate_prevac_params(prevac, efficacy, self._n_groups)
        susceptible_before = self._s[self._current_step].copy()
        susceptible_after = susceptible_after_prevaccination(susceptible_before, coverage, efficacy_array)
        self._prevac = coverage
        self._efficacy = efficacy_array
        self._effective_reduction = susceptible_before - susceptible_after
        self._s[self._current_step] = susceptible_after
