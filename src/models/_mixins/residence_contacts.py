"""Residence-based construction of population fractions and contact matrices."""

from __future__ import annotations

import re
from collections import defaultdict
from typing import Any

import numpy as np
from numpy.typing import NDArray

CITY_NAME_PATTERN = re.compile(r"^(.+?) \((.+?)\)$")


def _parse_city_name(name: str) -> tuple[str, str]:
    """Split a display label in the form `City (Province)`."""
    match = CITY_NAME_PATTERN.fullmatch(name.strip())
    if match is None:
        raise ValueError('each city_names entry must use the format "City (Province)"')
    city_name = match.group(1).strip()
    province_name = match.group(2).strip()
    if not city_name or not province_name:
        raise ValueError('each city_names entry must use the format "City (Province)"')
    return city_name, province_name


def _coerce_names(value: Any, *, n_groups: int) -> tuple[str, ...]:
    """Validate and normalize city labels for residence-based inputs."""
    if value is None:
        raise ValueError("city_names must be provided when residence-based inputs are used")
    if isinstance(value, np.ndarray):
        names = [str(item) for item in value.tolist()]
    else:
        names = [str(item) for item in list(value)]
    if len(names) != n_groups:
        raise ValueError("city_names must have the same length as population_counts")
    for name in names:
        _parse_city_name(name)
    return tuple(names)


def _spectral_order(weights: NDArray[np.float64], labels: list[str]) -> list[int]:
    """Order nodes with the Fiedler vector of the graph Laplacian."""
    n = int(weights.shape[0])
    if n <= 1:
        return list(range(n))
    matrix = np.array(weights, dtype=float, copy=True)
    matrix[np.isnan(matrix)] = 0.0
    np.fill_diagonal(matrix, 0.0)
    if np.allclose(matrix, 0.0):
        return sorted(range(n), key=lambda i: labels[i])
    degree = matrix.sum(axis=1)
    laplacian = np.diag(degree) - matrix
    eigenvalues, eigenvectors = np.linalg.eigh(laplacian)
    # The first positive eigenvector gives a stable one-dimensional layout for
    # connected weighted graphs; label sorting handles degenerate cases.
    positive = [i for i, v in enumerate(eigenvalues) if v > 1e-10]
    if not positive:
        return sorted(range(n), key=lambda i: (-degree[i], labels[i]))
    fiedler = eigenvectors[:, positive[0]]
    return list(np.argsort(fiedler, kind="stable"))


def _build_grouped_order(contacts: NDArray[np.float64], city_names: tuple[str, ...]) -> list[int]:
    """Build a province-first city order for contact-matrix visualization."""
    symmetric = np.array(contacts, dtype=float, copy=True)
    symmetric[np.isnan(symmetric)] = 0.0
    np.fill_diagonal(symmetric, 0.0)
    symmetric = symmetric + symmetric.T

    province_groups: dict[str, list[int]] = defaultdict(list)
    city_labels: dict[int, str] = {}
    for idx, name in enumerate(city_names):
        city_label, province_label = _parse_city_name(name)
        province_groups[province_label].append(idx)
        city_labels[idx] = city_label

    province_keys = sorted(province_groups)
    province_weight = np.zeros((len(province_keys), len(province_keys)), dtype=float)
    for i, pi in enumerate(province_keys):
        for j, pj in enumerate(province_keys):
            province_weight[i, j] = symmetric[np.ix_(province_groups[pi], province_groups[pj])].sum()

    province_order_idx = _spectral_order(province_weight, province_keys)
    ordered_provinces = [province_keys[i] for i in province_order_idx]

    final_order: list[int] = []
    for province in ordered_provinces:
        group_indices = province_groups[province]
        submatrix = symmetric[np.ix_(group_indices, group_indices)]
        sublabels = [city_labels[i] for i in group_indices]
        suborder = _spectral_order(submatrix, sublabels)
        final_order.extend(group_indices[i] for i in suborder)
    return final_order


STATE_KEY = "_residence_contacts_state"


class ResidenceContactsMixin:
    """Prepare direct or residence-derived contact inputs for the core model."""

    @staticmethod
    def _prepare_residence_state(config: dict[str, Any]) -> dict[str, Any] | None:
        """Populate `config` with derived populations and contacts when needed."""
        if STATE_KEY in config:
            return config[STATE_KEY]

        input_keys = ("residence", "population_counts", "effective_density", "city_names")
        provided = {k: k in config and config[k] is not None for k in input_keys}

        if not any(provided.values()):
            if config.get("populations") is None or config.get("contacts") is None:
                raise KeyError("either provide populations and contacts, or provide the full residence-based input set: residence, population_counts, effective_density, city_names")
            return None

        missing = [k for k, present in provided.items() if not present]
        if missing:
            raise KeyError("residence-based initialization requires all of " f"{', '.join(input_keys)}; missing {', '.join(sorted(missing))}")

        residence = np.asarray(config["residence"], dtype=float)
        if residence.ndim != 2 or residence.shape[0] != residence.shape[1]:
            raise ValueError("residence must be a square 2D matrix")

        n_groups = residence.shape[0]
        population_counts = np.asarray(config["population_counts"], dtype=float)
        effective_density = np.asarray(config["effective_density"], dtype=float)
        city_names = _coerce_names(config["city_names"], n_groups=n_groups)

        if population_counts.ndim != 1 or len(population_counts) != n_groups:
            raise ValueError("population_counts must be a 1D array with length matching residence")
        if effective_density.ndim != 1 or len(effective_density) != n_groups:
            raise ValueError("effective_density must be a 1D array with length matching residence")
        if np.any(population_counts < 0.0):
            raise ValueError("population_counts must be non-negative")
        if np.any(effective_density <= 0.0):
            raise ValueError("effective_density must be strictly positive")
        if np.any(~np.isfinite(residence)) or np.any(residence < 0.0):
            raise ValueError("residence must contain only finite non-negative values")

        total_counts = float(population_counts.sum())
        if total_counts <= 0.0:
            raise ValueError("population_counts must sum to a positive value")

        populations = population_counts / total_counts
        residence_population = residence @ populations
        if np.any(residence_population <= 0.0):
            raise ValueError("each residence row must have a positive population-weighted mass")

        normalized_effective_density = effective_density / residence_population
        # Residence rows describe where people spend time; multiplying by
        # effective density and projecting back creates a city-by-city contact
        # intensity matrix aligned with population fractions.
        contacts = residence.T @ (normalized_effective_density[:, None] * residence)
        if float(contacts.sum()) <= 0.0:
            raise ValueError("the contact matrix must have a positive total sum")

        # Preserve the caller-provided city order so residence-based inputs stay
        # aligned with external vectors such as i0, srv_inf, and srv_rem.
        order = list(range(n_groups))

        state = {"residence": residence, "population_counts": population_counts, "effective_density": effective_density, "normalized_effective_density": normalized_effective_density, "city_names": city_names, "populations": populations, "contacts": contacts, "contact_degree": 1.0, "order": tuple(order)}
        config[STATE_KEY] = state
        config["residence"] = residence
        config["population_counts"] = population_counts
        config["effective_density"] = effective_density
        config["city_names"] = city_names
        config["populations"] = populations
        config["contacts"] = contacts
        return state

    def _setup_residence_contacts(self, config: dict[str, Any]) -> None:
        """Attach residence-derived state to the model instance."""
        state = self._prepare_residence_state(config)
        if state is None:
            return
        self._residence = np.asarray(state["residence"], dtype=float).copy()
        self._population_counts = np.asarray(state["population_counts"], dtype=float).copy()
        self._effective_density = np.asarray(state["effective_density"], dtype=float).copy()
        self._normalized_effective_density = np.asarray(state["normalized_effective_density"], dtype=float).copy()
        self._city_names = tuple(state["city_names"])
        self._contact_degree = float(state["contact_degree"])
        self._residence_order = tuple(state["order"])
