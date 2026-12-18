"""Continuous infection ages, replacement screening profiles and 60-day dosing."""
from types import SimpleNamespace

import numpy as np
import pytest

from experiments.screening_penalty_case_study.trajectories import _simulate_phase
from experiments.screening_transition_examples.scheduled_dynamics import SegmentLimitError, advance_segment, inherited_force, initial_state


def inputs():
    natural = np.tile(np.array([1., .6, .2, 0.])[:, None], (1, 8))
    unit = np.tile(np.array([1., .7, .25, .1])[:, None], (1, 8))
    model = SimpleNamespace(removal_survival=natural, screening_unit_survival=unit, infectiousness_kernel=natural[:-1] * .2, transmission_matrix=np.eye(8) * .4)
    config = {"time_step_days": 1., "sample_days": 1., "max_phase_days": 40., "terminal_window_days": 2., "infectious_tolerance": 1e-8, "increment_tolerance": 1e-7}
    return model, config


@pytest.mark.parametrize("block_steps", [2, 3, 128])
def test_constant_policy_matches_existing_renewal_equation(block_steps):
    model, config = inputs(); rates = np.full(4, .4)
    state = initial_state(model, .01)
    end, a, _ = advance_segment(state, model, rates, config, duration_days=10, block_steps=block_steps)
    factor = model.screening_unit_survival ** .4
    expected, _ = _simulate_phase(model.transmission_matrix, model.infectiousness_kernel * factor[:-1], model.removal_survival, model.removal_survival * factor, np.zeros(8), np.full(8, .01), time_step_days=1, sample_days=1, max_phase_days=10)
    np.testing.assert_allclose(a["cumulative"], expected["cumulative_fraction_by_age"], atol=1e-14, rtol=0)
    np.testing.assert_allclose(a["infectious"], expected["natural_infectious_fraction_by_age"], atol=1e-14, rtol=0)
    assert end.time_days == 10


def test_splitting_a_policy_preserves_full_cohort_state():
    model, config = inputs(); rates = np.full(4, .4)
    state = initial_state(model, .01)
    whole, a, _ = advance_segment(state, model, rates, config, duration_days=10, block_steps=3)
    middle, _, _ = advance_segment(state, model, rates, config, duration_days=5, block_steps=2)
    split, b, _ = advance_segment(middle, model, rates, config, duration_days=5, block_steps=3)
    for key in ("incoming", "cumulative", "protected"):
        np.testing.assert_allclose(getattr(split, key), getattr(whole, key), atol=1e-14, rtol=0)
    np.testing.assert_allclose(b["infectious"][0], a["infectious"][5], atol=1e-14, rtol=0)


def test_withdrawal_uses_unscreened_distribution_for_existing_infection_ages():
    model, _ = inputs(); state = initial_state(model, 0.)
    state.incoming[1] = .05
    force = inherited_force(state, model.infectiousness_kernel)
    np.testing.assert_allclose(force[0], model.infectiousness_kernel[1] * .05)
    np.testing.assert_allclose(force[1], model.infectiousness_kernel[2] * .05)


def test_sixty_day_rollout_inherits_infections_and_keeps_them_evolving():
    model, config = inputs(); state = initial_state(model, .01); state.time_days = 200.
    end, a, d = advance_segment(state, model, np.full(4, .4), config, duration_days=60, additional_coverage=np.full(8, .2))
    np.testing.assert_allclose(a["vaccination_coverage"][30], .1)
    np.testing.assert_allclose(end.coverage, .2)
    np.testing.assert_allclose(a["susceptible"] + a["infectious"] + a["removed"] + a["protected"], 1)
    assert a["infectious"][0].min() == .01 and np.all(a["cumulative"][-1] > a["cumulative"][0])
    assert end.time_days == 260 and d["added_infection_seed"] == 0 and not d["terminal_tail_cleared"]


def test_new_screening_replaces_distribution_without_resetting_cohort_age():
    model, _ = inputs(); state = initial_state(model, 0.)
    state.incoming[1] = .05
    rates = np.full(8, .7)
    force = inherited_force(state, model.infectiousness_kernel * model.screening_unit_survival[:-1] ** rates)
    expected = .05 * model.screening_unit_survival[2] ** .7 * model.infectiousness_kernel[2]
    np.testing.assert_allclose(force[1], expected)


def test_invalid_doses_and_unconverged_horizons_are_rejected():
    model, config = inputs(); state = initial_state(model, .01)
    with pytest.raises(ValueError, match="susceptibility"):
        advance_segment(state, model, np.zeros(4), config, duration_days=2, additional_coverage=np.full(8, 2.))
    config["max_phase_days"] = 2
    with pytest.raises(SegmentLimitError, match="finite horizon") as caught:
        advance_segment(state, model, np.zeros(4), config)
    assert caught.value.diagnostics["status"] == "limit_reached"
    assert caught.value.state.time_days == 2
    assert caught.value.arrays["time_days"][-1] == 2


@pytest.mark.parametrize("vaccinate", [False, True])
def test_policy_switches_match_direct_full_history_recurrence(vaccinate):
    model, config = inputs(); model.transmission_matrix *= 5
    state = initial_state(model, .02)
    schedules = [(5, .3), (6, .3 if vaccinate else .8), (5, 0.)]
    observed = []
    for index, (duration, rate) in enumerate(schedules):
        doses = np.full(8, .1) if vaccinate and index == 1 else None
        state, arrays, _ = advance_segment(state, model, np.full(4, rate), config, duration_days=duration, additional_coverage=doses, block_steps=2)
        observed.extend(arrays["cumulative"][1:])
    # Independent reference: retain every cohort and recompute the complete
    # replacement-profile sum directly, without blocks or inherited-force code.
    history = [np.full(8, .02)]
    cumulative = history[0].copy(); protection = np.zeros(8)
    expected = []
    for step in range(16):
        rate = .3 if step < 5 or vaccinate and step < 11 else .8 if step < 11 else 0.
        kernel = model.infectiousness_kernel * model.screening_unit_survival[:-1] ** rate
        force = sum(kernel[age] * history[-1 - age] for age in range(min(len(history), len(kernel))))
        if vaccinate:
            protection = np.full(8, .9 * .1 * min(max(step + 1 - 5, 0) / 6, 1))
        new = (1 - cumulative - protection) * (-np.expm1(model.transmission_matrix @ np.log1p(-force)))
        history.append(new); cumulative += new
        expected.append(cumulative.copy())
    np.testing.assert_allclose(observed, expected, atol=2e-14, rtol=0)
