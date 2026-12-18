"""One-group SIR final states and a control-withdrawal trajectory.

Trajectories use physical days and exponential recovery with a declared mean
infectious period. A control strength ``u`` changes the first-stage reproduction
number from ``R0`` to ``R0 * (1 - u)``. The final-size grid is time-scale free.
"""

from __future__ import annotations

from dataclasses import dataclass
from math import gamma

import numpy as np
from numpy.typing import NDArray
from scipy.integrate import solve_ivp

from src.final_state import EpidemicState, FinalStateParameters, predict_final_state_sequence


@dataclass(frozen=True)
class StudySettings:
    name: str = "single_group_rebound_dynamics"
    r0_start: float = 1.0
    r0_stop: float = 11.0
    r0_count: int = 101
    control_start: float = 0.0
    control_stop: float = 1.0
    control_count: int = 101
    initial_infected_fraction: float = 0.002
    selected_r0: float = 2.0
    selected_control_strength: float = 0.4
    mean_infectious_period_days: float = 5.665 * gamma(1.0 + 1.0 / 2.826)
    withdrawal_time_days: float = 300.0
    reopened_terminal_infected_fraction: float = 1e-10
    trajectory_sample_step_days: float = 0.5

    @property
    def r0_values(self) -> NDArray[np.float64]:
        return np.linspace(self.r0_start, self.r0_stop, self.r0_count)

    @property
    def control_values(self) -> NDArray[np.float64]:
        return np.linspace(self.control_start, self.control_stop, self.control_count)


SETTINGS = StudySettings()


@dataclass(frozen=True)
class FinalStatePair:
    base_r0: float
    control_strength: float
    controlled_r0: float
    first_final_fraction: float
    second_final_fraction: float
    second_increment_fraction: float
    reopened_rt_at_first_final: float
    second_wave_possible: bool


@dataclass(frozen=True)
class TrajectoryResult:
    time_days: NDArray[np.float64]
    phase_time_days: NDArray[np.float64]
    phase: tuple[str, ...]
    event: tuple[str, ...]
    active_reproduction_number: NDArray[np.float64]
    control_strength: NDArray[np.float64]
    susceptible_fraction: NDArray[np.float64]
    infectious_fraction: NDArray[np.float64]
    removed_fraction: NDArray[np.float64]
    cumulative_infection_fraction: NDArray[np.float64]
    instantaneous_rt: NDArray[np.float64]
    withdrawal_time_days: float
    peak_time_days: float | None
    final_time_days: float
    second_wave_possible: bool
    continued_control_final_fraction: float
    cumulative_at_withdrawal_fraction: float
    reopened_rt_at_withdrawal: float
    second_final_fraction: float


@dataclass(frozen=True)
class NoControlTrajectoryResult:
    time_days: NDArray[np.float64]
    event: tuple[str, ...]
    susceptible_fraction: NDArray[np.float64]
    infectious_fraction: NDArray[np.float64]
    removed_fraction: NDArray[np.float64]
    cumulative_infection_fraction: NDArray[np.float64]
    instantaneous_rt: NDArray[np.float64]
    peak_time_days: float
    final_time_days: float
    final_fraction: float


def _finite_scalar(value: float, name: str) -> float:
    result = float(value)
    if not np.isfinite(result):
        raise ValueError(f"{name} must be finite")
    return result


def _phase_parameters(reproduction_number: float) -> FinalStateParameters:
    return FinalStateParameters(
        transmission_matrix=np.array([[reproduction_number]], dtype=float),
        effective_infectiousness=np.ones(1, dtype=float),
        memory_term=np.zeros(1, dtype=float),
    )


def critical_control_strength_for_rebound(base_r0: float, initial_infected_fraction: float = SETTINGS.initial_infected_fraction) -> float:
    """Return the minimum reduction for reopened Rt to exceed one.

    The boundary is the controlled first final with susceptible fraction
    ``1 / base_r0``. A strictly larger reduction leaves enough susceptible
    population for a reopened major outbreak.
    """

    base_r0 = _finite_scalar(base_r0, "base_r0")
    initial_infected_fraction = _finite_scalar(initial_infected_fraction, "initial_infected_fraction")
    if base_r0 <= 1.0:
        return float("nan")
    if not 0.0 < initial_infected_fraction < 1.0 / base_r0:
        raise ValueError("initial_infected_fraction must lie below the reopened herd-immunity threshold")
    boundary_final = 1.0 - 1.0 / base_r0
    boundary_controlled_r0 = -np.log((1.0 - boundary_final) / (1.0 - initial_infected_fraction)) / boundary_final
    return float(1.0 - boundary_controlled_r0 / base_r0)


def two_phase_final_states(base_r0: float, control_strength: float, initial_infected_fraction: float = SETTINGS.initial_infected_fraction) -> FinalStatePair:
    """Return cumulative first and reopened-second terminal infection fractions.

    The second phase uses the final-size solver's largest zero-seed branch.  It
    therefore represents the major outbreak conditional on an arbitrarily
    small residual infection or external reintroduction; a strictly infection-
    free deterministic system cannot restart by itself.
    """

    base_r0 = _finite_scalar(base_r0, "base_r0")
    control_strength = _finite_scalar(control_strength, "control_strength")
    initial_infected_fraction = _finite_scalar(initial_infected_fraction, "initial_infected_fraction")
    if base_r0 <= 0.0:
        raise ValueError("base_r0 must be positive")
    if not 0.0 <= control_strength <= 1.0:
        raise ValueError("control_strength must lie in [0, 1]")
    if not 0.0 < initial_infected_fraction < 1.0:
        raise ValueError("initial_infected_fraction must lie in (0, 1)")

    controlled_r0 = base_r0 * (1.0 - control_strength)
    initial_state = EpidemicState(
        total=np.ones(1, dtype=float),
        susceptible=np.array([1.0 - initial_infected_fraction], dtype=float),
        removed=np.zeros(1, dtype=float),
    )
    prediction = predict_final_state_sequence(
        initial_state,
        (_phase_parameters(controlled_r0), _phase_parameters(base_r0)),
        ctol=1e-12,
        max_iter=10_000,
    )
    first_final = float(np.asarray(prediction.cumulative[0], dtype=float)[0])
    second_final = float(np.asarray(prediction.cumulative[1], dtype=float)[0])
    reopened_rt = base_r0 * (1.0 - first_final)
    second_increment = second_final - first_final
    if abs(second_increment) < 1e-14:
        second_increment = 0.0
    return FinalStatePair(
        base_r0=base_r0,
        control_strength=control_strength,
        controlled_r0=controlled_r0,
        first_final_fraction=first_final,
        second_final_fraction=second_final,
        second_increment_fraction=second_increment,
        reopened_rt_at_first_final=reopened_rt,
        second_wave_possible=bool(reopened_rt > 1.0 + 1e-12),
    )


def _sir_rhs(reproduction_number: float, mean_infectious_period_days: float):
    removal_rate_per_day = 1.0 / mean_infectious_period_days
    transmission_rate_per_day = reproduction_number * removal_rate_per_day

    def rhs(_time: float, state: NDArray[np.float64]) -> tuple[float, float, float]:
        susceptible, infectious, _removed = state
        incidence = transmission_rate_per_day * susceptible * infectious
        removal = removal_rate_per_day * infectious
        return -incidence, incidence - removal, removal

    return rhs


def _solve_for_duration(initial_state: NDArray[np.float64], reproduction_number: float, duration_days: float, mean_infectious_period_days: float):
    solution = solve_ivp(
        _sir_rhs(reproduction_number, mean_infectious_period_days),
        (0.0, duration_days),
        initial_state,
        method="DOP853",
        dense_output=True,
        rtol=1e-10,
        atol=1e-12,
        max_step=0.05 * mean_infectious_period_days,
    )
    if not solution.success or not np.isclose(solution.t[-1], duration_days, rtol=0.0, atol=1e-12):
        raise RuntimeError("the SIR trajectory did not reach the requested withdrawal time")
    return solution


def _solve_until(initial_state: NDArray[np.float64], reproduction_number: float, event_function, mean_infectious_period_days: float):
    event_function.terminal = True
    solution = solve_ivp(
        _sir_rhs(reproduction_number, mean_infectious_period_days),
        (0.0, 2_000.0 * mean_infectious_period_days),
        initial_state,
        method="DOP853",
        events=event_function,
        dense_output=True,
        rtol=1e-10,
        atol=1e-12,
        max_step=0.05 * mean_infectious_period_days,
    )
    if not solution.success or not solution.t_events or solution.t_events[0].size != 1:
        raise RuntimeError("the SIR trajectory did not reach its requested event")
    return solution


def _sample_solution(solution, sample_step_days: float) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    duration = float(solution.t[-1])
    sample_times = np.arange(0.0, duration, sample_step_days, dtype=float)
    if sample_times.size == 0 or sample_times[-1] != duration:
        sample_times = np.append(sample_times, duration)
    states = np.asarray(solution.sol(sample_times), dtype=float).T
    return sample_times, states


def _validate_trajectory_settings(settings: StudySettings) -> None:
    for name in ("mean_infectious_period_days", "withdrawal_time_days", "trajectory_sample_step_days"):
        if _finite_scalar(getattr(settings, name), name) <= 0.0:
            raise ValueError(f"{name} must be positive")
    initial_infected = _finite_scalar(settings.initial_infected_fraction, "initial_infected_fraction")
    if not 0.0 < initial_infected < 1.0:
        raise ValueError("initial_infected_fraction must lie in (0, 1)")
    if _finite_scalar(settings.selected_r0, "selected_r0") <= 0.0:
        raise ValueError("selected_r0 must be positive")
    terminal_infected = _finite_scalar(settings.reopened_terminal_infected_fraction, "reopened_terminal_infected_fraction")
    if not 0.0 < terminal_infected < initial_infected:
        raise ValueError("reopened_terminal_infected_fraction must lie below the initial infected fraction")


def simulate_selected_trajectory(settings: StudySettings = SETTINGS) -> TrajectoryResult:
    """Simulate control withdrawal at the requested fixed time.

    The first phase ends at ``withdrawal_time_days``. The reopened phase starts
    from the actual susceptible, infectious, and removed fractions at that day.
    """

    _validate_trajectory_settings(settings)
    continued_control = two_phase_final_states(settings.selected_r0, settings.selected_control_strength, settings.initial_infected_fraction)
    reopened_threshold = settings.reopened_terminal_infected_fraction

    controlled_r0 = continued_control.controlled_r0
    initial_state = np.array([1.0 - settings.initial_infected_fraction, settings.initial_infected_fraction, 0.0], dtype=float)
    controlled_solution = _solve_for_duration(initial_state, controlled_r0, settings.withdrawal_time_days, settings.mean_infectious_period_days)
    controlled_time, controlled_states = _sample_solution(controlled_solution, settings.trajectory_sample_step_days)
    release_state = np.asarray(controlled_solution.y[:, -1], dtype=float)
    withdrawal_time = float(controlled_time[-1])
    if reopened_threshold >= release_state[1]:
        raise ValueError("reopened_terminal_infected_fraction must lie below the infectious fraction at withdrawal")
    reopened_rt = settings.selected_r0 * float(release_state[0])
    second_wave_possible = bool(reopened_rt > 1.0 + 1e-12)

    def second_terminal(_time: float, state: NDArray[np.float64]) -> float:
        return float(state[1] - reopened_threshold)

    second_terminal.direction = -1
    peak_time = None
    peak_offset = None
    if second_wave_possible:
        def infection_peak(_time: float, state: NDArray[np.float64]) -> float:
            return float(state[0] - 1.0 / settings.selected_r0)

        infection_peak.direction = -1
        growth_solution = _solve_until(release_state, settings.selected_r0, infection_peak, settings.mean_infectious_period_days)
        peak_state = np.asarray(growth_solution.y_events[0][0], dtype=float)
        decay_solution = _solve_until(peak_state, settings.selected_r0, second_terminal, settings.mean_infectious_period_days)
        growth_time, growth_states = _sample_solution(growth_solution, settings.trajectory_sample_step_days)
        decay_time, decay_states = _sample_solution(decay_solution, settings.trajectory_sample_step_days)
        reopened_time = np.concatenate((growth_time, float(growth_time[-1]) + decay_time[1:]))
        reopened_states = np.vstack((growth_states, decay_states[1:]))
        peak_offset = growth_time.size - 1
        peak_time = withdrawal_time + float(growth_time[-1])
    else:
        reopened_solution = _solve_until(release_state, settings.selected_r0, second_terminal, settings.mean_infectious_period_days)
        reopened_time, reopened_states = _sample_solution(reopened_solution, settings.trajectory_sample_step_days)

    absolute_time = np.concatenate((controlled_time, withdrawal_time + reopened_time))
    phase_time = np.concatenate((controlled_time, reopened_time))
    states = np.vstack((controlled_states, reopened_states))
    phase = ("controlled",) * controlled_time.size + ("reopened",) * reopened_time.size
    events = [""] * absolute_time.size
    events[0] = "first_phase_start"
    events[controlled_time.size - 1] = "scheduled_control_withdrawal"
    events[controlled_time.size] = "reopened_with_residual_infection"
    if peak_offset is not None:
        events[controlled_time.size + peak_offset] = "second_wave_peak"
    events[-1] = "operational_second_final"

    active_r0 = np.concatenate((np.full(controlled_time.size, controlled_r0), np.full(reopened_time.size, settings.selected_r0)))
    controls = np.concatenate((np.full(controlled_time.size, settings.selected_control_strength), np.zeros(reopened_time.size)))
    susceptible, infectious, removed = states.T
    cumulative = 1.0 - susceptible
    return TrajectoryResult(
        time_days=absolute_time,
        phase_time_days=phase_time,
        phase=phase,
        event=tuple(events),
        active_reproduction_number=active_r0,
        control_strength=controls,
        susceptible_fraction=susceptible,
        infectious_fraction=infectious,
        removed_fraction=removed,
        cumulative_infection_fraction=cumulative,
        instantaneous_rt=active_r0 * susceptible,
        withdrawal_time_days=withdrawal_time,
        peak_time_days=peak_time,
        final_time_days=float(absolute_time[-1]),
        second_wave_possible=second_wave_possible,
        continued_control_final_fraction=continued_control.first_final_fraction,
        cumulative_at_withdrawal_fraction=float(1.0 - release_state[0]),
        reopened_rt_at_withdrawal=reopened_rt,
        second_final_fraction=float(cumulative[-1]),
    )


def simulate_no_control_trajectory(settings: StudySettings = SETTINGS) -> NoControlTrajectoryResult:
    """Simulate the matching R0 trajectory with no intervention."""

    _validate_trajectory_settings(settings)
    initial_state = np.array([1.0 - settings.initial_infected_fraction, settings.initial_infected_fraction, 0.0], dtype=float)
    if settings.selected_r0 * initial_state[0] <= 1.0:
        raise ValueError("the configured no-control comparison must have an epidemic peak")

    def infection_peak(_time: float, state: NDArray[np.float64]) -> float:
        return float(state[0] - 1.0 / settings.selected_r0)

    def terminal(_time: float, state: NDArray[np.float64]) -> float:
        return float(state[1] - settings.reopened_terminal_infected_fraction)

    infection_peak.direction = -1
    terminal.direction = -1
    growth_solution = _solve_until(initial_state, settings.selected_r0, infection_peak, settings.mean_infectious_period_days)
    peak_state = np.asarray(growth_solution.y_events[0][0], dtype=float)
    decay_solution = _solve_until(peak_state, settings.selected_r0, terminal, settings.mean_infectious_period_days)
    growth_time, growth_states = _sample_solution(growth_solution, settings.trajectory_sample_step_days)
    decay_time, decay_states = _sample_solution(decay_solution, settings.trajectory_sample_step_days)
    time = np.concatenate((growth_time, float(growth_time[-1]) + decay_time[1:]))
    states = np.vstack((growth_states, decay_states[1:]))
    events = [""] * time.size
    events[0] = "no_control_start"
    events[growth_time.size - 1] = "no_control_peak"
    events[-1] = "no_control_final"
    susceptible, infectious, removed = states.T
    cumulative = 1.0 - susceptible
    return NoControlTrajectoryResult(
        time_days=time,
        event=tuple(events),
        susceptible_fraction=susceptible,
        infectious_fraction=infectious,
        removed_fraction=removed,
        cumulative_infection_fraction=cumulative,
        instantaneous_rt=settings.selected_r0 * susceptible,
        peak_time_days=float(growth_time[-1]),
        final_time_days=float(time[-1]),
        final_fraction=float(cumulative[-1]),
    )


__all__ = ["SETTINGS", "FinalStatePair", "NoControlTrajectoryResult", "StudySettings", "TrajectoryResult", "critical_control_strength_for_rebound", "simulate_no_control_trajectory", "simulate_selected_trajectory", "two_phase_final_states"]
