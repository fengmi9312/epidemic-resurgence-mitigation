"""Stateless calculations shared by pre-vaccination workflows."""

from __future__ import annotations

import numpy as np

from ..epidemiology.transmission import effective_reproduction_number


def _group_vector(value, n_groups: int, *, name: str) -> np.ndarray:
    array = np.asarray(value, dtype=float)
    if array.ndim == 0:
        array = np.full(n_groups, float(array), dtype=float)
    if array.ndim != 1 or array.size != n_groups:
        raise ValueError(f"{name} must be a scalar or a length-{n_groups} vector")
    if not np.all(np.isfinite(array)):
        raise ValueError(f"{name} must contain only finite values")
    return array.copy()


def susceptible_after_prevaccination(susceptible, coverage, efficacy) -> np.ndarray:
    """Return susceptible fractions after an explicitly selected allocation."""
    susceptible_array = np.asarray(susceptible, dtype=float).reshape(-1)
    if susceptible_array.size == 0 or not np.all(np.isfinite(susceptible_array)) or np.any(susceptible_array < 0.0):
        raise ValueError("susceptible must be a non-empty finite non-negative vector")
    coverage_array = _group_vector(coverage, susceptible_array.size, name="coverage")
    efficacy_array = _group_vector(efficacy, susceptible_array.size, name="efficacy")
    if np.any((coverage_array < 0.0) | (coverage_array > 1.0)):
        raise ValueError("coverage must lie in [0, 1]")
    if np.any((efficacy_array < 0.0) | (efficacy_array > 1.0)):
        raise ValueError("efficacy must lie in [0, 1]")
    reduction = coverage_array * efficacy_array
    if np.any(reduction > susceptible_array + 1e-12):
        raise ValueError("coverage * efficacy cannot exceed susceptible")
    return np.maximum(susceptible_array - reduction, 0.0)


def prevaccination_coverage_upper_bounds(susceptible, efficacy) -> np.ndarray:
    """Return the largest valid coverage in each group."""
    susceptible_array = np.asarray(susceptible, dtype=float).reshape(-1)
    if susceptible_array.size == 0 or not np.all(np.isfinite(susceptible_array)) or np.any(susceptible_array < 0.0):
        raise ValueError("susceptible must be a non-empty finite non-negative vector")
    efficacy_array = _group_vector(efficacy, susceptible_array.size, name="efficacy")
    if np.any((efficacy_array < 0.0) | (efficacy_array > 1.0)):
        raise ValueError("efficacy must lie in [0, 1]")
    upper = np.ones_like(susceptible_array)
    positive_efficacy = efficacy_array > 0.0
    upper[positive_efficacy] = np.minimum(1.0, susceptible_array[positive_efficacy] / efficacy_array[positive_efficacy])
    return upper


def total_prevaccination(coverage, populations) -> float:
    """Return population-weighted vaccination coverage."""
    populations_array = np.asarray(populations, dtype=float).reshape(-1)
    if populations_array.size == 0 or not np.all(np.isfinite(populations_array)) or np.any(populations_array < 0.0):
        raise ValueError("populations must be a non-empty finite non-negative vector")
    coverage_array = _group_vector(coverage, populations_array.size, name="coverage")
    if np.any((coverage_array < 0.0) | (coverage_array > 1.0)):
        raise ValueError("coverage must lie in [0, 1]")
    return float(coverage_array @ populations_array)


def reproduction_number_after_prevaccination(coverage, efficacy, *, susceptible, transmission_matrix, effective_infectiousness) -> float:
    """Return Rt after applying one explicit pre-vaccination allocation."""
    reduced_susceptible = susceptible_after_prevaccination(susceptible, coverage, efficacy)
    return effective_reproduction_number(reduced_susceptible, transmission_matrix, effective_infectiousness)


__all__ = ["prevaccination_coverage_upper_bounds", "reproduction_number_after_prevaccination", "susceptible_after_prevaccination", "total_prevaccination"]
