"""Stateless calculations for pre-vaccination of age groups."""

from __future__ import annotations

import numpy as np
from numpy.typing import ArrayLike, NDArray

from ..epidemiology.transmission import effective_reproduction_number


def _group_vector(value: ArrayLike, n_groups: int, *, name: str) -> NDArray[np.float64]:
    """Broadcast a scalar or copy one value per age group."""
    array = np.asarray(value, dtype=float)
    if array.ndim == 0:
        array = np.full(n_groups, float(array), dtype=float)
    if array.shape != (n_groups,):
        raise ValueError(f"{name} must be a scalar or a vector of length {n_groups}")
    if np.any(~np.isfinite(array)):
        raise ValueError(f"{name} must contain finite values")
    return array.copy()


def _susceptible_vector(susceptible: ArrayLike) -> NDArray[np.float64]:
    values = np.asarray(susceptible, dtype=float)
    if values.ndim == 0:
        values = values.reshape(1)
    if values.ndim != 1 or values.size == 0 or np.any(~np.isfinite(values)) or np.any((values < 0.0) | (values > 1.0)):
        raise ValueError("susceptible must be a non-empty finite vector in [0, 1]")
    return values.copy()


def susceptible_after_prevaccination(susceptible: ArrayLike, coverage: ArrayLike, efficacy: ArrayLike) -> NDArray[np.float64]:
    """Return ``susceptible - coverage * efficacy`` for each age group.

    Coverage is measured as a fraction of the original age-group population,
    so its efficacy-weighted reduction cannot exceed the currently susceptible
    fraction.
    """
    susceptible_array = _susceptible_vector(susceptible)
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


def prevaccination_coverage_upper_bounds(susceptible: ArrayLike, efficacy: ArrayLike) -> NDArray[np.float64]:
    """Return the largest valid coverage in each age group."""
    susceptible_array = _susceptible_vector(susceptible)
    efficacy_array = _group_vector(efficacy, susceptible_array.size, name="efficacy")
    if np.any((efficacy_array < 0.0) | (efficacy_array > 1.0)):
        raise ValueError("efficacy must lie in [0, 1]")
    upper = np.ones_like(susceptible_array)
    positive_efficacy = efficacy_array > 0.0
    upper[positive_efficacy] = np.minimum(1.0, susceptible_array[positive_efficacy] / efficacy_array[positive_efficacy])
    return upper


def total_prevaccination(coverage: ArrayLike, populations: ArrayLike) -> float:
    """Return ``coverage @ populations``.

    With population fractions this is total coverage as a population fraction;
    with counts it is the corresponding number of vaccine courses.
    """
    populations_array = np.asarray(populations, dtype=float)
    if populations_array.ndim == 0:
        populations_array = populations_array.reshape(1)
    if populations_array.ndim != 1 or populations_array.size == 0 or np.any(~np.isfinite(populations_array)) or np.any(populations_array < 0.0) or float(populations_array.sum()) <= 0.0:
        raise ValueError("populations must be finite, non-negative, and have a positive total")
    coverage_array = _group_vector(coverage, populations_array.size, name="coverage")
    if np.any((coverage_array < 0.0) | (coverage_array > 1.0)):
        raise ValueError("coverage must lie in [0, 1]")
    return float(coverage_array @ populations_array)


def reproduction_number_after_prevaccination(coverage: ArrayLike, efficacy: ArrayLike, *, susceptible: ArrayLike, transmission_matrix: ArrayLike, effective_infectiousness: ArrayLike) -> float:
    """Return the effective reproduction number after one allocation."""
    reduced_susceptible = susceptible_after_prevaccination(susceptible, coverage, efficacy)
    return effective_reproduction_number(reduced_susceptible, transmission_matrix, effective_infectiousness)


__all__ = [
    "prevaccination_coverage_upper_bounds",
    "reproduction_number_after_prevaccination",
    "susceptible_after_prevaccination",
    "total_prevaccination",
]
