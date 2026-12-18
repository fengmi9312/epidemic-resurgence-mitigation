"""Terminal-separated screening trajectories with natural-removal outcomes.

Screening changes transmission and isolation, but death and YLL observations
follow the unscreened natural disease duration. The second phase starts from
the strict first final state, with its former infections naturally removed.
"""

from __future__ import annotations

import time

import numpy as np
from scipy.fft import irfft, next_fast_len, rfft

from experiments.free_screening_dynamics.configuration import OBJECTIVES
from experiments.free_screening_dynamics.model import PolicyEvaluator
from src.epidemiology import effective_reproduction_number


BLOCK_STEPS = 128
TERMINAL_NATURAL_INFECTIOUS = 1e-10
TERMINAL_INCIDENCE_PER_DAY = 1e-11


def _remaining_infections_bound(susceptible, matrix, effective, remaining_force, increment_tolerance):
    """Bound future incidence by a subcritical frozen-susceptibility process.

    Before future infections in any group exceed ``increment_tolerance``,
    each source's infection force is at most the integrated force remaining
    from its current cohorts plus that tolerance. Bounding ``-log(1-force)``
    by ``force/(1-epsilon)`` gives a linear branching upper bound. A solution
    below the same tolerance closes this bootstrap argument and bounds all
    subsequent infections. The integrated old-cohort force equals current
    infectious prevalence when infection and removal profiles are identical.
    """
    epsilon = float(np.max(remaining_force) + increment_tolerance)
    if not 0.0 <= epsilon < 1.0:
        return None
    scaled_matrix = susceptible[:, None] * matrix / (1.0 - epsilon)
    offspring = scaled_matrix * effective[None, :]
    if float(np.max(np.real(np.linalg.eigvals(offspring)))) >= 1.0:
        return None
    forcing = scaled_matrix @ remaining_force
    system = np.eye(len(susceptible)) - offspring
    try:
        bound = np.linalg.solve(system, forcing)
    except np.linalg.LinAlgError:
        return None
    if not np.all(np.isfinite(bound)) or np.any(bound < 0.0):
        return None
    if not np.allclose(system @ bound, forcing, rtol=1e-9, atol=1e-18):
        return None
    return float(np.max(bound))


def _simulate_phase(matrix, kernel, natural_survival, adjusted_survival, initial_removed, initial_infections, *, time_step_days, sample_days, max_phase_days, block_steps=BLOCK_STEPS, extend_horizon=False, terminal_window_days=None, terminal_infectious_tolerance=1e-8, terminal_increment_tolerance=1e-7, terminal_tail_bound=False):
    """Advance the discrete infection equation with block convolution.

    The optional window criterion requires two consecutive, non-overlapping
    intervals with negligible cumulative growth and infectious prevalence,
    and a subcritical current susceptible state. It never uses a predicted
    final size. Omitting it preserves the original screening stopping rule.
    """
    matrix = np.asarray(matrix, dtype=float)
    kernel = np.asarray(kernel, dtype=float)
    initial_removed = np.asarray(initial_removed, dtype=float)
    initial_infections = np.asarray(initial_infections, dtype=float)
    groups = initial_infections.size
    dt = float(time_step_days)
    sample_steps = round(sample_days / dt)
    max_steps = round(max_phase_days / dt)
    if sample_steps < 1 or not np.isclose(sample_steps * dt, sample_days) or max_steps < 1 or block_steps < 1:
        raise ValueError("sample_days must be a positive multiple of the model time step")
    window_steps = None
    if terminal_window_days is not None:
        window_steps = round(float(terminal_window_days) / dt)
        if window_steps < 1 or not np.isclose(window_steps * dt, terminal_window_days) or window_steps % sample_steps != 0:
            raise ValueError("terminal_window_days must be a positive multiple of sample_days")
        if not 0.0 < terminal_infectious_tolerance < 1.0 or not 0.0 < terminal_increment_tolerance < 1.0:
            raise ValueError("terminal tolerances must lie strictly between zero and one")
    if terminal_tail_bound:
        if window_steps is None:
            raise ValueError("the tail bound requires the window stopping rule")
        if np.any(~np.isfinite(kernel)) or np.any(kernel < 0.0) or np.any(kernel > 1.0):
            raise ValueError("the tail bound requires kernel entries in [0, 1]")
    if np.any(initial_removed < 0.0) or np.any(initial_infections < 0.0) or np.any(initial_removed + initial_infections > 1.0):
        raise ValueError("initial natural removals and infection cohorts exceed population mass")
    susceptible = 1.0 - initial_removed - initial_infections
    cumulative = initial_removed + initial_infections
    history_steps = max(len(natural_survival), len(adjusted_survival), len(kernel))
    # The initial zero padding represents the absence of older infection
    # cohorts. Only the finite infection-age memory is retained at full dt.
    incoming = np.zeros((history_steps + block_steps + 1, groups), dtype=float)
    incoming[history_steps] = initial_infections
    # Previously completed blocks contribute a known future infection force.
    # Only infections in the current small block need a direct convolution.
    prior_force = np.zeros((kernel.shape[0] + block_steps, groups), dtype=float)
    fft_size = next_fast_len(kernel.shape[0] + block_steps - 1)
    kernel_fft = rfft(kernel, n=fft_size, axis=0)
    # The actual discrete renewal equation linearizes to sum(kernel). The
    # final-state reference uses -sum(log(1-kernel)); record both instead of
    # letting that small approximation difference block trajectory extinction.
    effective = kernel.sum(axis=0)
    reference_effective = -np.log1p(-kernel).sum(axis=0)
    remaining_kernel = np.cumsum(kernel[::-1], axis=0)[::-1] if terminal_tail_bound else None
    sample_indices = [0]
    cumulative_samples = [cumulative.copy()]
    natural_samples = [initial_infections.copy()]
    adjusted_samples = [initial_infections.copy()]
    converged = False
    natural_infectious = initial_infections.copy()
    rt = effective_reproduction_number(susceptible, matrix, effective)
    minimum_steps = max(round(20.0 / dt), sample_steps)
    following = 0
    window_start_cumulative = cumulative.copy()
    successful_windows = 0
    latest_window_increment = previous_window_increment = None
    latest_window_infectious = previous_window_infectious = None
    latest_window_rt = previous_window_rt = None
    latest_remaining_bound = previous_remaining_bound = None

    horizon_steps = max_steps
    hard_max_steps = max_steps * (64 if extend_horizon else 1)
    extensions = 0
    block_start = 0
    while block_start < hard_max_steps:
        block_end = min(block_start + block_steps, horizon_steps)
        for step in range(block_start, block_end):
            local_step = step - block_start
            current = history_steps + local_step
            history = incoming[history_steps : current + 1][::-1]
            length = min(len(history), len(kernel))
            force = prior_force[local_step] + np.einsum("ij,ij->j", kernel[:length], history[:length])
            force = np.clip(force, 0.0, np.nextafter(1.0, 0.0))
            new_infections = susceptible * (-np.expm1(matrix @ np.log1p(-force)))
            susceptible -= new_infections
            cumulative += new_infections
            following = step + 1
            incoming[current + 1] = new_infections
            if following % sample_steps != 0 and following != horizon_steps:
                continue
            sample_indices.append(following)
            recent = incoming[current + 1 :: -1]
            natural_infectious = np.einsum("ij,ij->j", natural_survival, recent[: len(natural_survival)])
            adjusted_infectious = np.einsum("ij,ij->j", adjusted_survival, recent[: len(adjusted_survival)])
            cumulative_samples.append(cumulative.copy())
            natural_samples.append(natural_infectious.copy())
            adjusted_samples.append(adjusted_infectious.copy())
            rt = effective_reproduction_number(susceptible, matrix, effective)
            # A supercritical seed can initially be tiny. Requiring Rt <= 1
            # prevents interpreting its pre-growth period as epidemic extinction.
            if window_steps is not None:
                if following % window_steps != 0:
                    continue
                previous_window_increment = latest_window_increment
                previous_window_infectious = latest_window_infectious
                previous_window_rt = latest_window_rt
                previous_remaining_bound = latest_remaining_bound
                latest_remaining_bound = None
                latest_window_increment = float(np.max(cumulative - window_start_cumulative))
                latest_window_infectious = float(np.max(natural_infectious))
                latest_window_rt = float(rt)
                window_start_cumulative = cumulative.copy()
                acceptable = rt <= 1.0 and latest_window_infectious <= terminal_infectious_tolerance and latest_window_increment <= terminal_increment_tolerance
                if acceptable and terminal_tail_bound:
                    # This includes force from the current cohort age, which
                    # will generate the very next infection step. Computing
                    # the tail explicitly also supports unequal profiles.
                    remaining_force = np.einsum("ij,ij->j", remaining_kernel, recent[: len(kernel)])
                    latest_remaining_bound = _remaining_infections_bound(susceptible, matrix, effective, remaining_force, terminal_increment_tolerance)
                    acceptable = latest_remaining_bound is not None and latest_remaining_bound <= terminal_increment_tolerance
                successful_windows = successful_windows + 1 if acceptable else 0
                converged = successful_windows >= 2
            elif following >= minimum_steps and rt <= 1.0 and np.max(natural_infectious) <= TERMINAL_NATURAL_INFECTIOUS and np.max(new_infections) / dt <= TERMINAL_INCIDENCE_PER_DAY:
                converged = True
            if converged:
                break
        if converged:
            break
        block_length = block_end - block_start
        convolution = irfft(rfft(incoming[history_steps : history_steps + block_length], n=fft_size, axis=0) * kernel_fft, n=fft_size, axis=0)
        tail_length = kernel.shape[0] - 1
        prior_force[block_length : block_length + tail_length] += convolution[block_length : block_length + tail_length]
        prior_force[:-block_length] = prior_force[block_length:]
        prior_force[-block_length:] = 0.0
        incoming[: history_steps + 1] = incoming[block_length : block_length + history_steps + 1]
        incoming[history_steps + 1 :] = 0.0
        block_start = block_end
        if block_end == horizon_steps and horizon_steps < hard_max_steps:
            horizon_steps = min(2 * horizon_steps, hard_max_steps)
            extensions += 1

    cumulative = np.asarray(cumulative_samples)
    natural_infectious_samples = np.asarray(natural_samples)
    natural_removed = np.clip(cumulative - natural_infectious_samples, initial_removed, cumulative)
    natural_removed[0] = initial_removed
    indices = np.asarray(sample_indices, dtype=int)
    # Daily incidence is an interval average; the imported time-zero cohort is
    # kept separately instead of displayed as a spurious daily infection peak.
    sample_incidence = np.zeros((len(indices), groups), dtype=float)
    sample_incidence[1:] = np.diff(cumulative, axis=0) / (np.diff(indices) * dt)[:, None]
    arrays = {
        "time_days": indices * dt,
        "incidence_fraction_by_age_per_day": sample_incidence,
        "cumulative_fraction_by_age": cumulative,
        "natural_removed_fraction_by_age": natural_removed,
        "natural_infectious_fraction_by_age": natural_infectious_samples,
        "screening_adjusted_infectious_fraction_by_age": np.asarray(adjusted_samples),
        "initial_infection_fraction_by_age": initial_infections.copy(),
    }
    diagnostics = {
        "converged": converged,
        "terminal_day": following * dt,
        "terminal_max_natural_infectious_fraction": float(np.max(natural_infectious)),
        "terminal_max_incidence_fraction_per_day": float(np.max(new_infections) / dt),
        "terminal_effective_reproduction_number": float(rt),
        "terminal_reference_effective_reproduction_number": effective_reproduction_number(susceptible, matrix, reference_effective),
        "sample_count": len(indices),
        "initial_horizon_days": max_phase_days,
        "horizon_extensions": extensions,
        "maximum_horizon_days": hard_max_steps * dt,
    }
    if window_steps is not None:
        diagnostics.update({
            "terminal_window_days": float(terminal_window_days),
            "terminal_infectious_tolerance": float(terminal_infectious_tolerance),
            "terminal_increment_tolerance": float(terminal_increment_tolerance),
            "terminal_successive_windows": successful_windows,
            "terminal_window_increment": latest_window_increment,
            "terminal_previous_window_increment": previous_window_increment,
            "terminal_previous_window_infectious": previous_window_infectious,
            "terminal_previous_window_rt": previous_window_rt,
        })
        if terminal_tail_bound:
            diagnostics.update({
                "terminal_remaining_infections_bound": latest_remaining_bound,
                "terminal_previous_remaining_infections_bound": previous_remaining_bound,
            })
    return arrays, diagnostics


def _outcome_arrays(arrays, context):
    arrays["cumulative_infections_by_age"] = arrays["cumulative_fraction_by_age"] * context.population_counts
    natural_removed = arrays["natural_removed_fraction_by_age"] * context.population_counts
    arrays["deaths_by_age"] = natural_removed * context.ifr
    arrays["yll_by_age"] = natural_removed * context.yll_per_infection


def simulate_policy(context, settings, screening_rates, *, importation_fraction=1e-8, check_importation_fraction=1e-10, sample_days=1.0, max_phase_days=5000.0):
    """Simulate NPI-on and independently seeded NPI-off phases for one policy.

    Outputs retain eight-age arrays. Deaths/YLL use natural removals, while
    reference final-state deaths/YLL retain the cumulative-infection weights.
    The smaller seed repeats only NPI-off, sharing the same strict first final.
    """
    started = time.perf_counter()
    if not 0.0 < check_importation_fraction < importation_fraction < 1.0:
        raise ValueError("importation fractions must satisfy 0 < check < main < 1")
    evaluation = PolicyEvaluator(context, settings).evaluate(screening_rates, strict=True)
    model = context.model
    if np.any(model.screening_rates != 0.0):
        raise ValueError("the context model must retain its open natural removal profile")
    rates = np.asarray(screening_rates, dtype=float)
    natural_survival = np.asarray(model.removal_survival, dtype=float)
    open_kernel = np.asarray(model.infectiousness_kernel, dtype=float)
    survival_factor = np.power(model.screening_unit_survival, rates[context.model_age_to_screening_group][None, :])
    screened_survival = natural_survival * survival_factor
    screened_kernel = open_kernel * survival_factor[: len(open_kernel)]
    matrix = np.asarray(model.transmission_matrix, dtype=float)
    common = {"time_step_days": settings.model.time_step_days, "sample_days": sample_days, "max_phase_days": max_phase_days, "extend_horizon": True}
    on_initial = np.broadcast_to(settings.model.initial_infection, context.population_counts.shape).copy()
    first_final = evaluation.cumulative_states[0]
    if np.any(first_final + importation_fraction > 1.0):
        raise ValueError("the per-capita importation seed exceeds remaining susceptible mass")
    phase_specs = (
        ("npi_on", screened_kernel, screened_survival, np.zeros_like(first_final), on_initial, 0),
        ("npi_off", open_kernel, natural_survival, first_final, np.full_like(first_final, importation_fraction), 1),
        ("seed_check", open_kernel, natural_survival, first_final, np.full_like(first_final, check_importation_fraction), 1),
    )
    output_arrays = {}
    diagnostics = {}
    final_cumulative = {}
    for name, kernel, survival, removed, seed, phase_index in phase_specs:
        arrays, phase_diagnostics = _simulate_phase(matrix, kernel, natural_survival, survival, removed, seed, **common)
        _outcome_arrays(arrays, context)
        final = arrays["cumulative_fraction_by_age"][-1]
        final_cumulative[name] = final
        phase_diagnostics["final_normalized_totals"] = {objective: float(context.objective_weights[objective] @ final) for objective in OBJECTIVES}
        phase_diagnostics["final_absolute_totals"] = {objective: context.total_population * value for objective, value in phase_diagnostics["final_normalized_totals"].items()}
        phase_diagnostics["absolute_normalized_errors_vs_strict"] = {objective: abs(phase_diagnostics["final_normalized_totals"][objective] - evaluation.normalized_totals[objective][phase_index]) for objective in OBJECTIVES}
        phase_diagnostics["relative_errors_vs_strict"] = {objective: phase_diagnostics["absolute_normalized_errors_vs_strict"][objective] / max(abs(evaluation.normalized_totals[objective][phase_index]), np.finfo(float).tiny) for objective in OBJECTIVES}
        phase_diagnostics["max_age_fraction_error_vs_strict"] = float(np.max(np.abs(final - evaluation.cumulative_states[phase_index])))
        diagnostics[name] = phase_diagnostics
        output_arrays.update({f"{name}_{key}": value for key, value in arrays.items()})
    diagnostics["seed_comparison"] = {
        "main_importation_fraction": float(importation_fraction),
        "check_importation_fraction": float(check_importation_fraction),
        "max_age_fraction_difference": float(np.max(np.abs(final_cumulative["npi_off"] - final_cumulative["seed_check"]))),
        "absolute_normalized_differences": {objective: abs(float(weights @ (final_cumulative["npi_off"] - final_cumulative["seed_check"]))) for objective, weights in context.objective_weights.items()},
    }
    diagnostics["elapsed_seconds"] = time.perf_counter() - started
    return {"arrays": output_arrays, "diagnostics": diagnostics}


__all__ = ["simulate_policy"]
