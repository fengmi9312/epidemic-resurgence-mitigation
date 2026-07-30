"""Independent-source transmission probability calculations."""

from __future__ import annotations

import numpy as np
from numpy.typing import ArrayLike, NDArray
from scipy import sparse


def infection_probability_from_exposures(exposure_counts: ArrayLike, source_infection_probabilities: ArrayLike) -> NDArray[np.float64]:
    """Combine independent source probabilities across target-source exposure.

    ``exposure_counts`` has shape ``(target, source)`` and may contain
    non-integer non-negative intensities. The result is one infection
    probability per target.
    """
    probabilities = np.asarray(source_infection_probabilities, dtype=float)
    if probabilities.ndim != 1:
        raise ValueError("source_infection_probabilities must be a 1D array")
    if not np.all(np.isfinite(probabilities)):
        raise ValueError("source_infection_probabilities must be finite")
    if np.any((probabilities < 0.0) | (probabilities > 1.0)):
        raise ValueError("source_infection_probabilities must lie in [0, 1]")

    is_sparse = sparse.issparse(exposure_counts)
    if is_sparse:
        exposures = exposure_counts.astype(float).tocsr()
        if exposures.ndim != 2:
            raise ValueError("exposure_counts must be a 2D matrix")
        if not np.all(np.isfinite(exposures.data)) or np.any(exposures.data < 0.0):
            raise ValueError("exposure_counts must be finite and non-negative")
    else:
        exposures = np.asarray(exposure_counts, dtype=float)
        if exposures.ndim != 2:
            raise ValueError("exposure_counts must be a 2D matrix")
        if not np.all(np.isfinite(exposures)) or np.any(exposures < 0.0):
            raise ValueError("exposure_counts must be finite and non-negative")
    if exposures.shape[1] != probabilities.size:
        raise ValueError("the source dimension of exposure_counts must match the probability vector")

    certain_sources = probabilities == 1.0
    finite_sources = ~certain_sources
    if np.any(finite_sources):
        log_source_escape = np.log1p(-probabilities[finite_sources])
        log_escape = np.asarray(exposures[:, finite_sources] @ log_source_escape, dtype=float).ravel()
    else:
        log_escape = np.zeros(exposures.shape[0], dtype=float)
    result = -np.expm1(log_escape)

    if np.any(certain_sources):
        if is_sparse:
            certain_exposure = np.asarray(exposures[:, certain_sources].sum(axis=1), dtype=float).ravel() > 0.0
        else:
            certain_exposure = np.any(exposures[:, certain_sources] > 0.0, axis=1)
        result[certain_exposure] = 1.0
    return np.clip(result, 0.0, 1.0)


def _reproduction_inputs(susceptible: ArrayLike, transmission_matrix: ArrayLike, effective_infectiousness: ArrayLike):
    """Validate and normalize inputs shared by reproduction-number calculations."""
    susceptible_array = np.asarray(susceptible, dtype=float).reshape(-1)
    effective_array = np.asarray(effective_infectiousness, dtype=float).reshape(-1)
    matrix = transmission_matrix.toarray() if sparse.issparse(transmission_matrix) else np.asarray(transmission_matrix, dtype=float)
    n_groups = susceptible_array.size
    if effective_array.shape != (n_groups,) or matrix.shape != (n_groups, n_groups):
        raise ValueError("susceptible, transmission_matrix, and effective_infectiousness have incompatible shapes")
    if np.any(~np.isfinite(susceptible_array)) or np.any(susceptible_array < 0.0):
        raise ValueError("susceptible must contain finite non-negative values")
    if np.any(~np.isfinite(effective_array)) or np.any(effective_array < 0.0):
        raise ValueError("effective_infectiousness must contain finite non-negative values")
    if np.any(~np.isfinite(matrix)) or np.any(matrix < 0.0):
        raise ValueError("transmission_matrix must contain finite non-negative values")
    return susceptible_array, matrix, effective_array


def effective_reproduction_number(susceptible: ArrayLike, transmission_matrix: ArrayLike, effective_infectiousness: ArrayLike) -> float:
    """Return the spectral radius after susceptible and infectiousness scaling."""
    susceptible_array, matrix, effective_array = _reproduction_inputs(susceptible, transmission_matrix, effective_infectiousness)
    next_generation_matrix = (susceptible_array[:, None] * matrix) * effective_array[None, :]
    return float(np.max(np.real(np.linalg.eigvals(next_generation_matrix))))


def effective_reproduction_number_and_susceptible_gradient(susceptible: ArrayLike, transmission_matrix: ArrayLike, effective_infectiousness: ArrayLike) -> tuple[float, NDArray[np.float64]]:
    """Return Rt and its analytic gradient with respect to susceptible mass."""
    susceptible_array, matrix, effective_array = _reproduction_inputs(susceptible, transmission_matrix, effective_infectiousness)
    scaled_transmission = matrix * effective_array[None, :]
    next_generation_matrix = susceptible_array[:, None] * scaled_transmission
    eigenvalues, right_eigenvectors = np.linalg.eig(next_generation_matrix)
    dominant_index = int(np.argmax(np.real(eigenvalues)))
    dominant_eigenvalue = eigenvalues[dominant_index]
    if eigenvalues.size > 1:
        separations = np.abs(eigenvalues - dominant_eigenvalue)
        separations[dominant_index] = np.inf
        separation_tolerance = 1e-10 * max(1.0, float(abs(dominant_eigenvalue)))
        if float(np.min(separations)) <= separation_tolerance:
            raise RuntimeError("dominant eigenvalue is not simple; its susceptible gradient is undefined")
    left_eigenvalues, left_eigenvectors = np.linalg.eig(next_generation_matrix.T)
    left_index = int(np.argmin(np.abs(left_eigenvalues - dominant_eigenvalue)))
    right_vector = np.real(right_eigenvectors[:, dominant_index])
    left_vector = np.real(left_eigenvectors[:, left_index])
    normalizer = float(left_vector @ right_vector)
    if abs(normalizer) < 1e-12:
        raise RuntimeError("dominant eigenvector normalization is numerically unstable")
    gradient = left_vector * (scaled_transmission @ right_vector) / normalizer
    return float(np.real(dominant_eigenvalue)), np.asarray(gradient, dtype=float)


__all__ = ["effective_reproduction_number", "effective_reproduction_number_and_susceptible_gradient", "infection_probability_from_exposures"]
