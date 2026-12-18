"""Two-phase final states on the 24 two-dimensional screening boundaries."""

from __future__ import annotations

from dataclasses import dataclass
from itertools import combinations, product

import numpy as np
from numpy.typing import NDArray

from experiments.free_screening_dynamics.configuration import ExperimentSettings, OBJECTIVES
from experiments.free_screening_dynamics.model import ExperimentContext, PolicyEvaluator


PHASES = ("npi_on", "npi_off")


@dataclass(frozen=True)
class Case:
    """Fix two screening groups at endpoints and vary the other two."""

    case_id: int
    fixed_groups: tuple[int, int]
    fixed_rates: tuple[float, float]
    varying_groups: tuple[int, int]


def boundary_cases() -> tuple[Case, ...]:
    """Return six fixed-group pairs, each with four ordered endpoint choices."""
    cases = []
    for fixed_groups in combinations(range(4), 2):
        varying_groups = tuple(group for group in range(4) if group not in fixed_groups)
        for fixed_rates in product((0.0, 1.0), repeat=2):
            cases.append(Case(len(cases), fixed_groups, fixed_rates, varying_groups))
    return tuple(cases)


def rates_for_case(case: Case, axis) -> NDArray[np.float64]:
    """Build an ij-indexed grid; the first axis varies varying_groups[0]."""
    values = np.asarray(axis, dtype=float)
    if values.ndim != 1 or values.size == 0 or np.any(~np.isfinite(values)) or np.any((values < 0.0) | (values > 1.0)) or np.any(np.diff(values) <= 0.0):
        raise ValueError("axis must be a nonempty, strictly increasing finite vector in [0, 1]")
    if len(case.fixed_groups) != 2 or len(case.varying_groups) != 2 or sorted((*case.fixed_groups, *case.varying_groups)) != list(range(4)):
        raise ValueError("fixed_groups and varying_groups must partition the four screening groups into two pairs")
    if len(case.fixed_rates) != 2 or any(rate not in (0.0, 1.0) for rate in case.fixed_rates):
        raise ValueError("fixed_rates must contain exactly two endpoints, each 0 or 1")

    rates = np.empty((values.size, values.size, 4), dtype=float)
    rates[:, :, case.fixed_groups[0]] = case.fixed_rates[0]
    rates[:, :, case.fixed_groups[1]] = case.fixed_rates[1]
    rates[:, :, case.varying_groups[0]] = values[:, None]
    rates[:, :, case.varying_groups[1]] = values[None, :]
    return rates


def evaluate_case(case: Case, axis, context: ExperimentContext, settings: ExperimentSettings) -> dict[str, NDArray[np.float64]]:
    """Evaluate screened and withdrawal cumulative finals at every grid point.

    NPI-off includes infections accumulated during NPI-on. Neither phase is
    serialized as a phase increment. A fresh evaluator for each row bounds its
    policy cache without changing the shared strict final-state solver.
    """
    rates = rates_for_case(case, axis)
    shape = rates.shape[:2]
    cumulative = np.empty((*shape, len(PHASES), context.population_counts.size), dtype=float)
    normalized = np.empty((*shape, len(PHASES), len(OBJECTIVES)), dtype=float)
    absolute = np.empty_like(normalized)
    for row_index in range(shape[0]):
        evaluator = PolicyEvaluator(context, settings)
        for column_index in range(shape[1]):
            evaluation = evaluator.evaluate(rates[row_index, column_index], strict=True)
            cumulative[row_index, column_index] = evaluation.cumulative_states
            for objective_index, objective in enumerate(OBJECTIVES):
                normalized[row_index, column_index, :, objective_index] = evaluation.normalized_totals[objective]
                absolute[row_index, column_index, :, objective_index] = evaluation.absolute_totals[objective]
    return {"screening_rates": rates, "cumulative_fraction": cumulative, "normalized_totals": normalized, "absolute_totals": absolute}


__all__ = ["Case", "OBJECTIVES", "PHASES", "boundary_cases", "evaluate_case", "rates_for_case"]
