"""Independent time evolution for the eight-age contact-scaling grid.

Both terminal states are obtained from the discrete renewal dynamics. The
second phase inherits the simulated first cumulative state, treats its tiny
remaining infectious tail as removed, and introduces a declared small seed
from remaining susceptibility. No final-state prediction controls the run.
"""

from __future__ import annotations

import time

import numpy as np

from experiments.screening_penalty_case_study.trajectories import _simulate_phase
from src.epidemiology import effective_reproduction_number

from .model import CONTACT_SCALES, R0_VALUES, Reference


TERMINAL_WINDOW_DAYS = 50.0
SAMPLE_DAYS = 1.0
DEFAULT_MAX_PHASE_DAYS = 1_000_000.0


def _phase_fields(prefix: str, diagnostics: dict | None) -> dict[str, object]:
    fields = {
        "terminal_day": "terminal_day",
        "max_infectious": "terminal_max_natural_infectious_fraction",
        "window_increment": "terminal_window_increment",
        "previous_window_increment": "terminal_previous_window_increment",
        "previous_max_infectious": "terminal_previous_window_infectious",
        "previous_rt": "terminal_previous_window_rt",
        "rt": "terminal_effective_reproduction_number",
        "reference_rt": "terminal_reference_effective_reproduction_number",
        "successive_windows": "terminal_successive_windows",
        "remaining_infections_bound": "terminal_remaining_infections_bound",
        "previous_remaining_infections_bound": "terminal_previous_remaining_infections_bound",
    }
    result = {f"{prefix}_converged": bool(diagnostics and diagnostics["converged"])}
    result.update({f"{prefix}_{name}": None if diagnostics is None else diagnostics[key] for name, key in fields.items()})
    return result


def simulate_pair(reference: Reference, r0_index: int, scale_index: int, *, infectious_tolerance: float = 1e-8, increment_tolerance: float = 1e-7, seed_fraction: float = 1e-8, max_phase_days: float = DEFAULT_MAX_PHASE_DAYS, include_trajectories: bool = False) -> dict[str, object]:
    """Simulate one grid coordinate, returning fractions and convergence evidence.

    ``seed_fraction`` is the fraction of *remaining susceptible individuals*
    infected in each age group at the start of the reopened phase. Failure to
    converge is explicit: a nonterminal first phase is never used to initialize
    the second, and its second-phase fields remain ``None``.
    """
    started = time.perf_counter()
    for index, size, name in ((r0_index, len(R0_VALUES), "r0_index"), (scale_index, len(CONTACT_SCALES), "scale_index")):
        if isinstance(index, (bool, np.bool_)) or not isinstance(index, (int, np.integer)) or not 0 <= index < size:
            raise ValueError(f"{name} must be an integer in [0, {size - 1}]")
    if not np.isfinite(seed_fraction) or not 0.0 < seed_fraction < 1.0:
        raise ValueError("seed_fraction must lie strictly between zero and one")
    if not np.isfinite(max_phase_days) or max_phase_days <= 0.0:
        raise ValueError("max_phase_days must be finite and positive")

    base_r0, contact_scale = float(R0_VALUES[r0_index]), float(CONTACT_SCALES[scale_index])
    context = reference.context
    baseline_matrix = base_r0 * reference.transmission_at_r0_one
    kernel = np.asarray(context.model.infectiousness_kernel, dtype=float)
    survival = np.asarray(context.model.removal_survival, dtype=float)
    weights = np.asarray(context.population_weights, dtype=float)
    initial = np.broadcast_to(reference.settings.model.initial_infection, weights.shape).copy()
    common = {
        "time_step_days": reference.settings.model.time_step_days,
        "sample_days": SAMPLE_DAYS,
        "max_phase_days": max_phase_days,
        "terminal_window_days": TERMINAL_WINDOW_DAYS,
        "terminal_infectious_tolerance": infectious_tolerance,
        "terminal_increment_tolerance": increment_tolerance,
        "terminal_tail_bound": True,
    }
    first_arrays, first_diagnostics = _simulate_phase(contact_scale * baseline_matrix, kernel, survival, survival, np.zeros_like(initial), initial, **common)
    first = first_arrays["cumulative_fraction_by_age"][-1]
    susceptible = 1.0 - first
    reference_effective = np.asarray(context.open_parameters.effective_infectiousness, dtype=float)
    row: dict[str, object] = {
        "r0_index": int(r0_index),
        "scale_index": int(scale_index),
        "base_r0": base_r0,
        "contact_scale": contact_scale,
        "contact_reduction": 1.0 - contact_scale,
        "npi_on_r0": base_r0 * contact_scale,
        "first_final_fraction": float(weights @ first),
        "second_final_fraction": None,
        "reopened_rt_at_first_final": effective_reproduction_number(susceptible, baseline_matrix, reference_effective),
        "reopened_dynamic_rt_at_first_final": effective_reproduction_number(susceptible, baseline_matrix, kernel.sum(axis=0)),
    }
    row.update({f"first_final_age_{age}_fraction": float(value) for age, value in enumerate(first)})
    row.update({f"second_final_age_{age}_fraction": None for age in range(len(first))})
    row.update(_phase_fields("first", first_diagnostics))
    row.update(_phase_fields("second", None))
    row.update({"seed_fraction": float(seed_fraction), "seed_mass_fraction": None, "reset_infectious_max": None})

    second_arrays = None
    if first_diagnostics["converged"]:
        if np.any(susceptible < -1e-12):
            raise RuntimeError("first-phase cumulative infections exceed population mass")
        # Former first-phase infections retain their cumulative burden. Moving
        # the negligible residual infectious tail to removed does not change S.
        seed = seed_fraction * np.maximum(susceptible, 0.0)
        second_arrays, second_diagnostics = _simulate_phase(baseline_matrix, kernel, survival, survival, first, seed, **common)
        second = second_arrays["cumulative_fraction_by_age"][-1]
        row["second_final_fraction"] = float(weights @ second)
        row.update({f"second_final_age_{age}_fraction": float(value) for age, value in enumerate(second)})
        row.update(_phase_fields("second", second_diagnostics))
        row["seed_mass_fraction"] = float(weights @ seed)
        row["reset_infectious_max"] = first_diagnostics["terminal_max_natural_infectious_fraction"]
        if np.any(second < first - 1e-12) or np.any(second > 1.0 + 1e-12):
            raise RuntimeError("time evolution violated cumulative-infection physical bounds")

    row["elapsed_seconds"] = time.perf_counter() - started
    if include_trajectories:
        row["trajectories"] = {"first": first_arrays, "second": second_arrays}
    return row


__all__ = ["DEFAULT_MAX_PHASE_DAYS", "SAMPLE_DAYS", "TERMINAL_WINDOW_DAYS", "simulate_pair"]
