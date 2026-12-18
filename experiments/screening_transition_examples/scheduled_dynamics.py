"""Continue infection cohorts through scheduled screening and vaccination.

At a policy switch the effective infectious-duration distribution is replaced
for every extant infection-age cohort. Natural disease histories are retained
separately for infection/death outcomes; cohorts are never reset or reseeded.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.fft import irfft, next_fast_len, rfft

from experiments.screening_penalty_case_study.trajectories import _remaining_infections_bound
from experiments.screening_transition_examples.run import reproduction_curve


@dataclass
class CohortState:
    time_days: float
    cumulative: np.ndarray
    protected: np.ndarray
    coverage: np.ndarray
    incoming: np.ndarray


class SegmentLimitError(RuntimeError):
    """Carry finite partial results if a terminal horizon is exhausted."""

    def __init__(self, state, arrays, diagnostics):
        super().__init__("segment exhausted its finite horizon before two terminal bounds: " + str(diagnostics["terminal_windows"]))
        self.state, self.arrays, self.diagnostics = state, arrays, diagnostics


def initial_state(model, initial_infection):
    memory = len(model.removal_survival)
    history = np.zeros((memory, model.transmission_matrix.shape[0]))
    history[0] = initial_infection
    zeros = np.zeros(history.shape[1])
    return CohortState(0.0, history[0].copy(), zeros.copy(), zeros.copy(), history)


def inherited_force(state, kernel):
    """Future force of the retained history under the replacement kernel."""
    force = np.zeros_like(kernel)
    for elapsed in range(len(kernel)):
        count = min(len(state.incoming), len(kernel) - elapsed)
        force[elapsed] = np.einsum("ij,ij->j", state.incoming[:count], kernel[elapsed:elapsed + count])
    return force


def advance_segment(state, model, screening, config, *, duration_days=None, additional_coverage=None, efficacy=0.9, block_steps=128):
    """Advance one constant-screening segment, optionally delivering doses."""
    dt = float(config["time_step_days"])
    sample_steps = round(config["sample_days"] / dt)
    horizon = config["max_phase_days"] if duration_days is None else duration_days
    steps = round(horizon / dt)
    window_steps = round(config["terminal_window_days"] / dt)
    if steps < 1 or sample_steps < 1 or window_steps < 1 or block_steps < 1 or any(not np.isclose(value / dt, round(value / dt)) for value in (horizon, config["sample_days"], config["terminal_window_days"])):
        raise ValueError("segment timing must use positive integer model steps")
    if steps % sample_steps or window_steps % sample_steps:
        raise ValueError("segment and terminal windows must align with sampling")
    natural = np.asarray(model.removal_survival)
    base_kernel = np.asarray(model.infectiousness_kernel)
    log_unit = np.log(np.maximum(model.screening_unit_survival, np.finfo(float).tiny))
    screening = np.asarray(screening)
    if screening.shape != (4,) or not np.isfinite(screening).all() or np.any((screening < 0) | (screening > 1)):
        raise ValueError("four screening rates must lie in [0,1]")
    rates = screening[np.repeat(np.arange(4), 2)]
    kernel = base_kernel * np.exp(log_unit[:len(base_kernel)] * rates)
    effective = kernel.sum(axis=0)
    reference = -np.log1p(-kernel).sum(axis=0)
    remaining_kernel = np.cumsum(kernel[::-1], axis=0)[::-1]
    old_force = inherited_force(state, kernel)
    doses = np.zeros_like(state.coverage) if additional_coverage is None else np.asarray(additional_coverage)
    if np.any(~np.isfinite(doses)) or np.any(doses < 0) or not 0 < efficacy <= 1:
        raise ValueError("nonnegative finite doses and a valid efficacy are required")
    if additional_coverage is not None and duration_days is None:
        raise ValueError("vaccination requires a prescribed finite duration")
    vaccinating = additional_coverage is not None
    memory, groups = state.incoming.shape
    incoming = np.zeros((memory + block_steps + 1, groups))
    incoming[:memory + 1] = np.vstack((np.zeros(groups), state.incoming[::-1]))
    prior = np.zeros((len(kernel) + block_steps, groups))
    fft_size = next_fast_len(len(kernel) + block_steps - 1)
    kernel_fft = rfft(kernel, n=fft_size, axis=0)
    cumulative = state.cumulative.copy()
    coverage = state.coverage.copy()
    protected = state.protected.copy()
    samples = {key: [] for key in ("time_days", "phase_time_days", "susceptible", "infectious", "removed", "cumulative", "protected", "vaccination_coverage", "incidence_per_day", "screening_rates", "rt_reference", "rt_discrete")}

    def sample(step, recent):
        natural_i = np.einsum("ij,ij->j", natural, recent[:len(natural)])
        susceptible = 1 - cumulative - protected
        last_c = state.cumulative if not samples["cumulative"] else samples["cumulative"][-1]
        interval = 1.0 if not samples["phase_time_days"] else step * dt - samples["phase_time_days"][-1]
        values = {"time_days": state.time_days + step * dt, "phase_time_days": step * dt, "susceptible": susceptible, "infectious": natural_i, "removed": cumulative - natural_i, "cumulative": cumulative.copy(), "protected": protected.copy(), "vaccination_coverage": coverage.copy(), "incidence_per_day": (cumulative - last_c) / interval, "screening_rates": screening.copy(), "rt_reference": reproduction_curve(susceptible[None, :], model.transmission_matrix, reference)[0], "rt_discrete": reproduction_curve(susceptible[None, :], model.transmission_matrix, effective)[0]}
        for key, value in values.items():
            samples[key].append(value)
        return natural_i, susceptible

    sample(0, state.incoming)
    window_start = cumulative.copy()
    terminal_windows = []
    converged = False
    following = 0
    last_new = np.zeros(groups)
    for block_start in range(0, steps, block_steps):
        block_end = min(block_start + block_steps, steps)
        local = np.zeros((block_steps + 1, groups))
        if block_start:
            local[0] = last_new
        for step in range(block_start, block_end):
            index = step - block_start
            length = min(index + 1, len(kernel))
            force = prior[index] + np.einsum("ij,ij->j", kernel[:length], local[index::-1][:length])
            if step < len(old_force):
                force += old_force[step]
            force = np.clip(force, 0.0, np.nextafter(1.0, 0.0))
            following = step + 1
            target_coverage = state.coverage + following / steps * doses if vaccinating else coverage
            next_protected = state.protected + efficacy * (target_coverage - state.coverage) if vaccinating else protected
            susceptible = 1 - cumulative - next_protected
            if np.any(susceptible < -1e-12):
                raise ValueError("scheduled vaccine protection exceeds remaining susceptibility")
            last_new = np.maximum(susceptible, 0) * (-np.expm1(model.transmission_matrix @ np.log1p(-force)))
            cumulative += last_new
            coverage, protected = target_coverage, next_protected
            local[index + 1] = last_new
            incoming[memory + index + 1] = last_new
            if following % sample_steps:
                continue
            recent = incoming[memory + index + 1::-1][:memory]
            natural_i, susceptible = sample(following, recent)
            if duration_days is not None or following % window_steps:
                continue
            increment = float(np.max(cumulative - window_start))
            window_start = cumulative.copy()
            remaining = np.einsum("ij,ij->j", remaining_kernel, recent[:len(kernel)])
            bound = _remaining_infections_bound(susceptible, model.transmission_matrix, effective, remaining, config["increment_tolerance"]) if following >= memory else None
            valid = samples["rt_discrete"][-1] <= 1 and float(np.max(natural_i)) <= config["infectious_tolerance"] and increment <= config["increment_tolerance"] and bound is not None and bound <= config["increment_tolerance"]
            terminal_windows.append({"time_days": state.time_days + following * dt, "increment": increment, "maximum_natural_infectious": float(np.max(natural_i)), "remaining_infections_bound": bound, "valid": bool(valid)})
            converged = len(terminal_windows) >= 2 and all(window["valid"] for window in terminal_windows[-2:])
            if converged:
                break
        if converged or following == steps:
            break
        length = block_end - block_start
        convolution = irfft(rfft(local[:length], n=fft_size, axis=0) * kernel_fft, n=fft_size, axis=0)
        tail = len(kernel) - 1
        prior[length:length + tail] += convolution[length:length + tail]
        prior[:-length] = prior[length:]
        prior[-length:] = 0
        incoming[:memory + 1] = incoming[length:length + memory + 1]
        incoming[memory + 1:] = 0
    recent = incoming[memory + following - block_start::-1][:memory].copy()
    end = CohortState(state.time_days + following * dt, cumulative, protected, coverage, recent)
    arrays = {key: np.asarray(values) for key, values in samples.items()}
    diagnostics = {"status": "prescribed_duration" if duration_days is not None else "converged", "start_day": state.time_days, "end_day": end.time_days, "terminal_windows": terminal_windows[-2:], "incoming_history_preserved": True, "screening_distribution_replaced": True, "added_infection_seed": 0.0, "terminal_tail_cleared": False}
    if duration_days is None and not converged:
        diagnostics["status"] = "limit_reached"
        raise SegmentLimitError(end, arrays, diagnostics)
    return end, arrays, diagnostics
