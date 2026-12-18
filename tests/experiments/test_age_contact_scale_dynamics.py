"""Independent terminal detection and state transfer for contact-scale dynamics."""

from __future__ import annotations

import numpy as np
import pytest

from experiments.age_contact_scale_rebound.dynamics import simulate_pair
from experiments.age_contact_scale_rebound.model import build_reference
from experiments.screening_penalty_case_study.trajectories import _simulate_phase


def test_two_complete_windows_are_required_without_using_a_predicted_target():
    survival = np.array([[1.0], [0.5], [0.0]])
    common = {"time_step_days": 1.0, "sample_days": 1.0, "terminal_window_days": 50.0}
    arrays, diagnostics = _simulate_phase(np.zeros((1, 1)), np.zeros((2, 1)), survival, survival, np.array([0.2]), np.array([0.01]), max_phase_days=150.0, **common)
    assert diagnostics["converged"]
    assert diagnostics["terminal_day"] == 100.0
    assert diagnostics["terminal_successive_windows"] == 2
    assert diagnostics["terminal_window_increment"] == diagnostics["terminal_previous_window_increment"] == 0.0
    np.testing.assert_allclose(arrays["cumulative_fraction_by_age"], 0.21)
    _, short = _simulate_phase(np.zeros((1, 1)), np.zeros((2, 1)), survival, survival, np.array([0.2]), np.array([0.01]), max_phase_days=99.0, **common)
    assert not short["converged"]
    assert short["terminal_successive_windows"] == 1


def test_window_rule_rejects_a_tiny_supercritical_seed():
    survival = np.array([[1.0], [0.5], [0.0]])
    _, diagnostics = _simulate_phase(np.array([[1.12]]), np.array([[0.5], [0.4]]), survival, survival, np.zeros(1), np.array([1e-20]), time_step_days=1.0, sample_days=1.0, max_phase_days=100.0, block_steps=16, terminal_window_days=50.0)
    assert diagnostics["terminal_max_natural_infectious_fraction"] < 1e-8
    assert diagnostics["terminal_window_increment"] < 1e-7
    assert diagnostics["terminal_effective_reproduction_number"] > 1.0
    assert not diagnostics["converged"]
    assert diagnostics["terminal_successive_windows"] == 0


def test_tail_bound_rejects_a_small_but_long_lived_subcritical_tail():
    survival = np.array([[1.0], [0.5], [0.0]])
    common = {"time_step_days": 1.0, "sample_days": 1.0, "max_phase_days": 100.0, "block_steps": 16, "terminal_window_days": 50.0}
    matrix, kernel, removed, seed = np.array([[0.999999 / 0.9]]), np.array([[0.5], [0.4]]), np.zeros(1), np.array([1e-12])
    _, unbounded = _simulate_phase(matrix, kernel, survival, survival, removed, seed, **common)
    assert unbounded["converged"]
    _, bounded = _simulate_phase(matrix, kernel, survival, survival, removed, seed, terminal_tail_bound=True, **common)
    assert bounded["terminal_max_natural_infectious_fraction"] < 1e-8
    assert bounded["terminal_window_increment"] < 1e-7
    assert bounded["terminal_effective_reproduction_number"] < 1.0
    assert bounded["terminal_remaining_infections_bound"] > 1e-7
    assert not bounded["converged"]


@pytest.fixture(scope="module")
def reference():
    return build_reference()


def test_second_phase_inherits_the_simulated_first_phase_and_seed_is_taken_from_susceptibles(reference):
    row = simulate_pair(reference, 10, 100, max_phase_days=1000.0, include_trajectories=True)
    assert row["first_converged"] and row["second_converged"]
    trajectories = row["trajectories"]
    first = trajectories["first"]["cumulative_fraction_by_age"][-1]
    initial_second = trajectories["second"]["cumulative_fraction_by_age"][0]
    seed = 1e-8 * (1.0 - first)
    assert np.all(first > reference.settings.model.initial_infection)
    np.testing.assert_allclose(initial_second, first + seed, atol=1e-15, rtol=0.0)
    np.testing.assert_allclose(trajectories["second"]["natural_removed_fraction_by_age"][0], first, atol=1e-15, rtol=0.0)
    assert row["seed_mass_fraction"] == pytest.approx(reference.context.population_weights @ seed, abs=1e-15)
    assert row["second_final_fraction"] >= row["first_final_fraction"]
    assert row["reopened_dynamic_rt_at_first_final"] < row["reopened_rt_at_first_final"]
    for phase in ("first", "second"):
        assert 0.0 <= row[f"{phase}_remaining_infections_bound"] <= 1e-7
        assert 0.0 <= row[f"{phase}_previous_remaining_infections_bound"] <= 1e-7


def test_nonterminal_first_phase_does_not_initialize_a_second_phase(reference):
    row = simulate_pair(reference, 10, 60, max_phase_days=1.0)
    assert not row["first_converged"] and not row["second_converged"]
    assert row["second_final_fraction"] is None
    assert row["second_terminal_day"] is None
    assert row["seed_mass_fraction"] is None


@pytest.mark.parametrize("r0_index,scale_index", [(-1, 0), (0, 101), (0.1, 0), (True, 0)])
def test_invalid_grid_indices_are_rejected(reference, r0_index, scale_index):
    with pytest.raises(ValueError):
        simulate_pair(reference, r0_index, scale_index)
