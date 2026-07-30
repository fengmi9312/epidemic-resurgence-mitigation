"""Priority grouping, allocation, and inequity metrics for vaccination."""

from __future__ import annotations

from collections.abc import Iterable

import numpy as np
from numpy.typing import ArrayLike, NDArray


def _finite_vector(values: ArrayLike, *, name: str, nonempty: bool = True) -> NDArray[np.float64]:
    array = np.asarray(values, dtype=float)
    if array.ndim != 1:
        raise ValueError(f"{name} must be a 1D array")
    if nonempty and array.size == 0:
        raise ValueError(f"{name} must not be empty")
    if not np.all(np.isfinite(array)):
        raise ValueError(f"{name} must contain only finite values")
    return array


def group_indices_by_priority(values: ArrayLike, *, descending: bool = True) -> tuple[tuple[int, ...], ...]:
    """Group stable sorted indices whose priority values are exactly tied."""
    array = _finite_vector(values, name="values")
    order = np.argsort(-array if descending else array, kind="stable")
    groups: list[list[int]] = []
    for raw_index in order:
        index = int(raw_index)
        if not groups or array[index] != array[groups[-1][-1]]:
            groups.append([index])
        else:
            groups[-1].append(index)
    return tuple(tuple(group) for group in groups)


def normalized_allocation_inequity(allocation: ArrayLike) -> float:
    """Return the finite-group normalized Gini-type inequity in ``[0, 1]``."""
    array = _finite_vector(allocation, name="allocation")
    if np.any(array < 0.0):
        raise ValueError("allocation must be non-negative")
    total = float(array.sum())
    if total == 0.0:
        raise ValueError("allocation must have positive total mass")
    if array.size == 1:
        return 0.0
    cumulative = np.concatenate([[0.0], np.sort(array).cumsum()])
    equal_cumulative = np.linspace(0.0, total, cumulative.size)
    denominator = float(equal_cumulative[:-1].sum())
    return float(np.clip((equal_cumulative - cumulative).sum() / denominator, 0.0, 1.0))


def allocate_vaccine_with_priority(susceptible_fractions: ArrayLike, population_counts: ArrayLike, available_doses: float, *, priority_groups: Iterable[int] | None = None) -> NDArray[np.float64]:
    """Allocate doses first to priority groups, then to all remaining groups.

    Returned values are fractions of each group's full population. Within each
    stage, doses are proportional to susceptible population and never exceed
    the susceptible capacity. Excess supply remains unallocated.
    """
    susceptible = _finite_vector(susceptible_fractions, name="susceptible_fractions")
    populations = _finite_vector(population_counts, name="population_counts")
    if susceptible.shape != populations.shape:
        raise ValueError("susceptible_fractions and population_counts must have the same length")
    if np.any((susceptible < 0.0) | (susceptible > 1.0)):
        raise ValueError("susceptible_fractions must lie in [0, 1]")
    if np.any(populations <= 0.0):
        raise ValueError("population_counts must be strictly positive")
    if isinstance(available_doses, (bool, np.bool_, str, bytes)):
        raise ValueError("available_doses must be a finite non-negative number")
    try:
        available_doses = float(available_doses)
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValueError("available_doses must be a finite non-negative number") from exc
    if not np.isfinite(available_doses) or available_doses < 0.0:
        raise ValueError("available_doses must be a finite non-negative number")

    if priority_groups is None:
        priority: list[int] = []
    else:
        priority = []
        for value in priority_groups:
            if isinstance(value, (bool, np.bool_, str, bytes)):
                raise ValueError("priority group indices must be integers")
            try:
                numeric = float(value)
            except (TypeError, ValueError, OverflowError) as exc:
                raise ValueError("priority group indices must be integers") from exc
            if not np.isfinite(numeric) or not numeric.is_integer():
                raise ValueError("priority group indices must be integers")
            index = int(numeric)
            if index < 0 or index >= susceptible.size:
                raise ValueError("priority group index is out of range")
            priority.append(index)
        if len(set(priority)) != len(priority):
            raise ValueError("priority group indices must be unique")

    priority_set = set(priority)
    remaining_groups = [index for index in range(susceptible.size) if index not in priority_set]
    stages = [priority, remaining_groups] if priority else [remaining_groups]
    fractions = np.zeros_like(susceptible)
    remaining_doses = available_doses
    for stage in stages:
        if not stage or remaining_doses <= 0.0:
            continue
        indices = np.asarray(stage, dtype=int)
        capacity = susceptible[indices] * populations[indices]
        total_capacity = float(capacity.sum())
        if total_capacity <= 0.0:
            continue
        stage_doses = min(remaining_doses, total_capacity)
        allocated_counts = capacity * (stage_doses / total_capacity)
        fractions[indices] = allocated_counts / populations[indices]
        remaining_doses = max(0.0, remaining_doses - stage_doses)
    return fractions


__all__ = [
    "allocate_vaccine_with_priority",
    "group_indices_by_priority",
    "normalized_allocation_inequity",
]
