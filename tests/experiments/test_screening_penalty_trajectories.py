"""Natural-removal timing and accelerated renewal-equation checks."""

import numpy as np

from experiments.screening_penalty_case_study.trajectories import _simulate_phase
from src.epidemiology import infection_probability_from_exposures


def test_single_cohort_outcomes_follow_natural_removal_and_not_isolation():
    natural = np.array([[1.0], [1.0], [0.75], [0.25], [0.0]])
    expected_removed = np.array([[0.1], [0.1], [0.15], [0.25], [0.3]])
    # Isolation after one step suppresses infectiousness, while natural deaths
    # from this cohort still wait until the prescribed natural-removal times.
    arrays, _ = _simulate_phase(np.zeros((1, 1)), np.zeros((4, 1)), natural, np.array([[1.0], [0.0], [0.0], [0.0], [0.0]]), np.array([0.1]), np.array([0.2]), time_step_days=1.0, sample_days=1.0, max_phase_days=4.0)
    np.testing.assert_allclose(arrays["natural_removed_fraction_by_age"], expected_removed)
    np.testing.assert_allclose(arrays["cumulative_fraction_by_age"][:, 0], 0.3)
    assert arrays["screening_adjusted_infectious_fraction_by_age"][1, 0] < 1e-15
    np.testing.assert_allclose(arrays["natural_removed_fraction_by_age"][1, 0], 0.1, atol=1e-15, rtol=0.0)


def test_block_convolution_matches_direct_nonlinear_epidemic_equation():
    matrix = np.array([[1.3, 0.2], [0.1, 1.5]])
    kernel = np.array([[0.08, 0.10], [0.11, 0.09], [0.08, 0.04], [0.03, 0.02], [0.01, 0.005]])
    survival = np.array([[1.0, 1.0], [0.95, 0.8], [0.6, 0.4], [0.3, 0.2], [0.05, 0.02], [0.0, 0.0]])
    removed = np.array([0.05, 0.08])
    seed = np.array([0.02, 0.03])
    history = [seed]
    susceptible = 1.0 - removed - seed
    for step in range(15):
        length = min(step + 1, len(kernel))
        force = (kernel[:length] * np.asarray(history[::-1])[:length]).sum(axis=0)
        new = susceptible * infection_probability_from_exposures(matrix, force)
        susceptible -= new
        history.append(new)
    expected = removed + np.cumsum(history, axis=0)
    natural_remaining = np.column_stack([np.convolve(np.asarray(history)[:, age], survival[:, age])[: len(history)] for age in range(2)])
    for block_steps in (2, 3, 8):
        arrays, diagnostics = _simulate_phase(matrix, kernel, survival, survival, removed, seed, time_step_days=1.0, sample_days=1.0, max_phase_days=15.0, block_steps=block_steps)
        np.testing.assert_allclose(arrays["cumulative_fraction_by_age"], expected, atol=2e-15, rtol=0.0)
        np.testing.assert_allclose(arrays["natural_removed_fraction_by_age"], expected - natural_remaining, atol=2e-15, rtol=0.0)
        assert not diagnostics["converged"]
        np.testing.assert_allclose(arrays["incidence_fraction_by_age_per_day"][1:], np.diff(expected, axis=0), atol=2e-15)


def test_supercritical_tiny_seed_is_not_mistaken_for_extinction():
    arrays, diagnostics = _simulate_phase(np.array([[1.2]]), np.array([[0.5], [0.4]]), np.array([[1.0], [0.5], [0.0]]), np.array([[1.0], [0.5], [0.0]]), np.array([0.0]), np.array([1e-14]), time_step_days=1.0, sample_days=1.0, max_phase_days=22.0, block_steps=4)
    assert diagnostics["terminal_effective_reproduction_number"] > 1.0
    assert not diagnostics["converged"]
    assert arrays["time_days"][-1] == 22.0


def test_smaller_importation_preserves_the_completed_major_outbreak():
    finals = []
    for seed in (1e-6, 1e-8):
        arrays, diagnostics = _simulate_phase(np.array([[3.0]]), np.array([[0.2], [0.2]]), np.array([[1.0], [0.5], [0.0]]), np.array([[1.0], [0.5], [0.0]]), np.array([0.0]), np.array([seed]), time_step_days=1.0, sample_days=1.0, max_phase_days=2000.0, block_steps=16)
        assert diagnostics["converged"]
        assert arrays["cumulative_fraction_by_age"][-1, 0] > 0.2
        assert arrays["natural_infectious_fraction_by_age"][-1, 0] <= 1e-10
        finals.append(arrays["cumulative_fraction_by_age"][-1, 0])
    assert abs(finals[0] - finals[1]) < 2e-5


def test_adaptive_horizon_retains_cohorts_across_window_boundaries():
    survival = np.array([[1.0], [0.8], [0.4], [0.0]])
    arrays, diagnostics = _simulate_phase(np.zeros((1, 1)), np.zeros((3, 1)), survival, survival, np.array([0.1]), np.array([0.2]), time_step_days=1.0, sample_days=1.0, max_phase_days=3.0, block_steps=4, extend_horizon=True)
    assert diagnostics["converged"]
    assert diagnostics["horizon_extensions"] == 3
    assert diagnostics["terminal_day"] == 20.0
    np.testing.assert_allclose(arrays["cumulative_fraction_by_age"][:, 0], 0.3, atol=1e-15)
    np.testing.assert_allclose(arrays["natural_removed_fraction_by_age"][:4, 0], [0.1, 0.14, 0.22, 0.3], atol=1e-15)
