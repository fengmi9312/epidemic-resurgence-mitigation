"""Vaccination rollout, protected mass and terminal-separated phase checks."""
from types import SimpleNamespace

import numpy as np
import pytest

from experiments.screening_transition_examples.run import physical_phase, simulate_phase, vaccination_rollout


def test_vaccination_is_delivered_over30_days_without_becoming_an_infection():
    first = np.linspace(.1, .3, 8); coverage = np.full(8, .2)
    matrix = np.eye(8)
    a = vaccination_rollout(first, coverage, .9, np.full(4, .25), matrix, np.ones(8), np.ones(8), duration_days=30, sample_days=.5, offset=100)
    assert a["time_days"][0] == 100 and a["time_days"][-1] == 130
    np.testing.assert_allclose(a["vaccination_coverage"][30], .1)
    np.testing.assert_allclose(a["vaccination_coverage"][-1], coverage)
    np.testing.assert_allclose(a["protected"][-1], .9 * coverage)
    np.testing.assert_allclose(a["cumulative"], np.broadcast_to(first, a["cumulative"].shape))
    np.testing.assert_allclose(a["susceptible"] + a["removed"] + a["protected"], 1)
    assert not a["infectious"].any() and not a["incidence_per_day"].any()


def test_protected_population_is_excluded_from_infections_and_natural_removals():
    raw = {"time_days": np.array([0., 1.]), "cumulative_fraction_by_age": np.full((2, 8), .4), "natural_removed_fraction_by_age": np.full((2, 8), .3), "natural_infectious_fraction_by_age": np.full((2, 8), .1), "incidence_fraction_by_age_per_day": np.zeros((2, 8))}
    a = physical_phase(raw, np.full(8, .2), np.full(8, .25), np.zeros(4), np.eye(8), np.ones(8), np.ones(8), 30)
    np.testing.assert_allclose(a["cumulative"], .2)
    np.testing.assert_allclose(a["removed"], .1)
    np.testing.assert_allclose(a["susceptible"] + a["infectious"] + a["removed"] + a["protected"], 1)


def toy_context():
    survival = np.tile(np.array([1., .5, 0.])[:, None], (1, 8))
    model = SimpleNamespace(removal_survival=survival, screening_unit_survival=np.ones((3, 8)), infectiousness_kernel=np.zeros((2, 8)), transmission_matrix=np.zeros((8, 8)))
    context = SimpleNamespace(model=model, model_age_to_screening_group=np.repeat(np.arange(4), 2))
    settings = SimpleNamespace(model=SimpleNamespace(initial_infection=.002, time_step_days=1.))
    config = {"sample_days": 1., "max_phase_days": 150., "terminal_window_days": 50., "infectious_tolerance": 1e-8, "increment_tolerance": 1e-7}
    return context, settings, config


def test_reintroduction_consumes_only_remaining_susceptibility_and_preserves_protection():
    context, settings, config = toy_context()
    a, d = simulate_phase(context, settings, config, np.full(8, .2), np.full(8, .1), np.full(8, .1 / .9), np.zeros(4), offset=50, seed_fraction=1e-10)
    np.testing.assert_allclose(a["cumulative"][0], .2 + .7e-10, atol=1e-15, rtol=0)
    np.testing.assert_allclose(a["removed"][0], .2, atol=1e-15)
    np.testing.assert_allclose(a["protected"], .1)
    assert d["terminal_successive_windows"] == 2 and d["terminal_remaining_infections_bound"] == 0
    assert a["time_days"][-1] == 150


def test_a_nonterminal_phase_is_rejected_instead_of_starting_the_next_phase():
    context, settings, config = toy_context(); config["max_phase_days"] = 99
    with pytest.raises(RuntimeError, match="finite terminal checks"):
        simulate_phase(context, settings, config, np.zeros(8), np.zeros(8), np.zeros(8), np.zeros(4), initial=True)


@pytest.mark.parametrize("days,sample", [(0, .5), (30, 0), (30, .7)])
def test_invalid_rollout_timing_is_rejected(days, sample):
    with pytest.raises(ValueError, match="positive multiple"):
        vaccination_rollout(np.full(8, .2), np.full(8, .1), .9, np.zeros(4), np.eye(8), np.ones(8), np.ones(8), duration_days=days, sample_days=sample, offset=0)


def test_vaccine_plan_cannot_remove_more_susceptibles_than_exist():
    with pytest.raises(ValueError, match="susceptible mass"):
        vaccination_rollout(np.full(8, .99), np.full(8, .2), .9, np.zeros(4), np.eye(8), np.ones(8), np.ones(8), duration_days=30, sample_days=.5, offset=0)
