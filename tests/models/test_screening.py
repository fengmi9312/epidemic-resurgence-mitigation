"""Tests for continuous age-group screening and effective isolation."""

from __future__ import annotations

import numpy as np
import pytest

from src.epidemiology import hazard_from_survival
from src.final_state import final_state_parameters_after_terminal, final_state_parameters_from_model
from src.models import AgeRegionClosureModel, AgeRegionScreeningModel


AGE_LABELS = ("0-9", "10-19", "20-29", "30-39", "40-49", "50-59", "60-69", "70+")
POPULATION_COUNTS = np.array([12.0, 8.0, 11.0, 9.0, 10.0, 10.0, 15.0, 25.0])
INITIAL_INFECTIONS = np.linspace(0.005, 0.012, 8)
SETTING_RATES = np.stack([
    np.full((8, 8), 0.04) + 1.20 * np.eye(8),
    np.full((8, 8), 0.02) + 0.70 * np.eye(8),
    np.full((8, 8), 0.03) + 0.45 * np.eye(8),
    np.full((8, 8), 0.05) + 0.60 * np.eye(8),
])
SURVIVAL = np.array([1.0, 0.8, 0.3, 0.0])
SCREENING_SURVIVAL_UNIT = np.array([1.0, 0.85, 0.45, 0.1])


def make_model(*, srv_screening_unit=SCREENING_SURVIVAL_UNIT, screening_rates=None) -> AgeRegionScreeningModel:
    return AgeRegionScreeningModel(i0=INITIAL_INFECTIONS, contact_rates_by_setting=SETTING_RATES, population_counts=POPULATION_COUNTS, age_labels=AGE_LABELS, region_name="Example", k=0.35, srv_inf=SURVIVAL, srv_rem=SURVIVAL, srv_screening_unit=srv_screening_unit, screening_rates=screening_rates, chunk_size=20)


def make_closure_model() -> AgeRegionClosureModel:
    return AgeRegionClosureModel(i0=INITIAL_INFECTIONS, contact_rates_by_setting=SETTING_RATES, population_counts=POPULATION_COUNTS, age_labels=AGE_LABELS, region_name="Example", k=0.35, srv_inf=SURVIVAL, srv_rem=SURVIVAL, chunk_size=20)


def test_zero_screening_exactly_preserves_open_dynamics():
    model = make_model()
    open_model = make_closure_model()

    model.set_screening_rates(np.zeros(4))

    np.testing.assert_array_equal(model.screening_rates, np.zeros(4))
    np.testing.assert_array_equal(model.screening_survival, np.ones((4, 8)))
    np.testing.assert_array_equal(model.contact_rates, open_model.contact_rates)
    np.testing.assert_array_equal(model.transmission_matrix, open_model.transmission_matrix)
    np.testing.assert_array_equal(model.removal_survival, open_model.removal_survival)
    np.testing.assert_array_equal(model.infectiousness_kernel, open_model.infectiousness_kernel)
    np.testing.assert_array_equal(model.effective_infectiousness, open_model.effective_infectiousness)
    np.testing.assert_array_equal(model.infection_probability, open_model.infection_probability)


def test_screening_follows_continuous_survival_formula():
    rates = np.array([0.3, 0.8, 0.5, 1.0])
    model = make_model(screening_rates=rates)
    rates_by_age = rates[model.screening_group_index]
    expected_screening_survival = SCREENING_SURVIVAL_UNIT[:, None] ** rates_by_age[None, :]
    expected_removal = SURVIVAL[:, None] * expected_screening_survival
    infection_hazard = np.broadcast_to(hazard_from_survival(SURVIVAL)[:, None], (3, 8))
    expected_kernel = infection_hazard * expected_removal[:3]
    expected_effective = -np.log1p(-expected_kernel).sum(axis=0)

    np.testing.assert_allclose(model.screening_survival, expected_screening_survival, rtol=1e-14, atol=1e-14)
    np.testing.assert_allclose(model.removal_survival, expected_removal, rtol=1e-14, atol=1e-14)
    np.testing.assert_allclose(model.infectiousness_kernel, expected_kernel, rtol=1e-14, atol=1e-14)
    np.testing.assert_allclose(model.effective_infectiousness, expected_effective, rtol=1e-14, atol=1e-14)
    assert model.screening_total == pytest.approx(0.2 * rates[0] + 0.2 * rates[1] + 0.2 * rates[2] + 0.4 * rates[3])


def test_screening_exposes_four_variable_groups_and_pairwise_age_mapping():
    model = make_model()

    assert model.screening_group_labels == ("0-19", "20-39", "40-59", "60+")
    np.testing.assert_array_equal(model.screening_group_index, np.array([0, 0, 1, 1, 2, 2, 3, 3]))
    assert model.screening_rates.shape == (4,)


@pytest.mark.parametrize("screening_group", range(4))
def test_each_screening_variable_affects_only_its_two_model_age_groups(screening_group):
    model = make_model()
    baseline = model.effective_infectiousness.copy()
    rates = np.zeros(4)
    rates[screening_group] = 1.0

    screened = model.effective_infectiousness_for_screening(rates)

    affected = model.screening_group_index == screening_group
    assert np.all(screened[affected] < baseline[affected])
    np.testing.assert_array_equal(screened[~affected], baseline[~affected])


def test_screening_profile_can_be_shared_or_group_specific():
    rates = np.array([0.4, 0.9, 0.2, 0.7])
    shared = make_model()
    grouped_profile = np.column_stack(tuple(SCREENING_SURVIVAL_UNIT**power for power in range(1, 5)))
    grouped = make_model(srv_screening_unit=grouped_profile)

    shared.set_screening_rates(rates)
    grouped.set_screening_rates(rates)

    rates_by_age = rates[shared.screening_group_index]
    np.testing.assert_allclose(shared.screening_survival, SCREENING_SURVIVAL_UNIT[:, None] ** rates_by_age[None, :])
    np.testing.assert_allclose(grouped.screening_survival, grouped_profile[:, grouped.screening_group_index] ** rates_by_age[None, :])


def test_terminal_zero_profile_preserves_zero_rate_and_short_profile_extends_tail():
    terminal_zero = make_model(srv_screening_unit=np.array([1.0, 0.85, 0.45, 0.0]))
    terminal_zero.set_screening_rates(np.zeros(4))
    np.testing.assert_array_equal(terminal_zero.screening_survival, np.ones((4, 8)))

    short_profile = make_model(srv_screening_unit=np.array([1.0, 0.85, 0.45]), screening_rates=np.ones(4))
    np.testing.assert_array_equal(short_profile.screening_unit_survival[-1], np.full(8, 0.45))


def test_stateless_screening_calculation_does_not_mutate_model():
    model = make_model(screening_rates=np.array([0.2, 0.4, 0.3, 0.1]))
    before = (model.screening_rates, model.removal_survival.copy(), model.infectiousness_kernel.copy(), model.effective_infectiousness.copy(), model.infection_probability)

    stronger = model.effective_infectiousness_for_screening(np.array([1.0, 0.8, 0.9, 0.7]))

    assert np.all(stronger <= before[3])
    for actual, expected in zip((model.screening_rates, model.removal_survival, model.infectiousness_kernel, model.effective_infectiousness, model.infection_probability), before, strict=True):
        np.testing.assert_array_equal(actual, expected)


def test_terminal_screening_parameters_use_explicit_zero_memory():
    model = make_model()
    baseline = final_state_parameters_from_model(model)
    screened = final_state_parameters_after_terminal(baseline.updated(effective_infectiousness=model.effective_infectiousness_for_screening(np.array([0.8, 0.7, 0.9, 1.0]))))

    np.testing.assert_array_equal(screened.transmission_matrix, baseline.transmission_matrix)
    assert np.any(screened.effective_infectiousness < baseline.effective_infectiousness)
    np.testing.assert_array_equal(screened.memory_term, np.zeros(8))


def test_repeated_screening_does_not_compound_and_clear_is_exact():
    model = make_model()
    open_state = (model.removal_survival.copy(), model.infectiousness_kernel.copy(), model.effective_infectiousness.copy(), model.infection_probability)
    rates = np.array([0.7, 0.8, 0.3, 0.6])

    model.set_screening_rates(np.array([0.9, 0.1, 0.2, 0.3]))
    model.set_screening_rates(rates)
    expected = make_model(screening_rates=rates)
    np.testing.assert_array_equal(model.removal_survival, expected.removal_survival)
    np.testing.assert_array_equal(model.infectiousness_kernel, expected.infectiousness_kernel)
    np.testing.assert_array_equal(model.effective_infectiousness, expected.effective_infectiousness)

    model.clear_screening()
    for actual, baseline in zip((model.removal_survival, model.infectiousness_kernel, model.effective_infectiousness, model.infection_probability), open_state, strict=True):
        np.testing.assert_array_equal(actual, baseline)


def test_screening_does_not_change_open_contacts():
    model = make_model()
    open_matrix = model.transmission_matrix
    open_contacts = model.contact_rates
    open_effective = model.effective_infectiousness.copy()

    model.set_screening_rates(np.array([0.5, 1.0, 0.25, 0.75]))
    np.testing.assert_array_equal(model.contact_rates, open_contacts)
    np.testing.assert_array_equal(model.transmission_matrix, open_matrix)
    assert np.any(model.effective_infectiousness < open_effective)


def test_live_screening_reduces_a_short_trajectory():
    open_model = make_model()
    screened_model = make_model(screening_rates=np.ones(4))

    for _ in range(12):
        open_model.step_forward()
        screened_model.step_forward()

    assert np.all(screened_model.cumulative_infections <= open_model.cumulative_infections)
    assert np.any(screened_model.cumulative_infections < open_model.cumulative_infections)


def test_screening_model_retains_one_time_prevaccination():
    rates = np.array([0.4, 0.8, 0.3, 0.9])
    model = make_model(screening_rates=rates)
    susceptible_before = model.susceptible
    coverage = np.linspace(0.01, 0.08, 8)
    efficacy = np.linspace(0.9, 0.7, 8)

    with pytest.raises(ValueError, match="coverage must be a scalar or a vector of length 8"):
        model.set_prevaccination(np.full(4, 0.1), efficacy)
    model.set_prevaccination(coverage, efficacy)

    np.testing.assert_allclose(model.susceptible, susceptible_before - coverage * efficacy)
    np.testing.assert_array_equal(model.screening_rates, rates)
    np.testing.assert_array_equal(model.prevaccination_coverage, coverage)
    with pytest.raises(RuntimeError, match="only once"):
        model.set_prevaccination(coverage, efficacy)


def test_live_screening_cannot_change_after_simulation_starts():
    model = make_model()
    model.step_forward()

    with pytest.raises(RuntimeError, match="before the first simulation step"):
        model.set_screening_rates(np.array([0.2, 0.3, 0.4, 0.5]))
    with pytest.raises(RuntimeError, match="before the first simulation step"):
        model.clear_screening()


@pytest.mark.parametrize("rates", [np.array([-0.1, 0.0, 0.0, 0.0]), np.array([0.0, 0.0, 0.0, 1.01]), np.array([0.0, np.inf, 0.0, 0.0]), np.zeros(3), np.zeros(8), np.zeros((4, 1))])
def test_invalid_screening_rates_are_rejected(rates):
    with pytest.raises(ValueError, match="finite four-variable vector in \\[0, 1\\]"):
        make_model().set_screening_rates(rates)


def test_constructor_and_stateless_screening_share_the_unit_box_validation():
    with pytest.raises(ValueError, match="finite four-variable vector in \\[0, 1\\]"):
        make_model(screening_rates=np.array([0.0, 0.0, 0.0, 1.01]))
    with pytest.raises(ValueError, match="finite four-variable vector in \\[0, 1\\]"):
        make_model().effective_infectiousness_for_screening(np.array([0.0, 0.0, 0.0, 1.01]))


@pytest.mark.parametrize(
    "profile",
    [
        None,
        np.array([1.0, 0.8]),
        np.ones((4, 2)),
        np.ones((4, 8)),
        np.array([1.0, 0.8, 0.0, 0.0]),
    ],
)
def test_invalid_screening_profiles_are_rejected(profile):
    with pytest.raises(ValueError):
        make_model(srv_screening_unit=profile)


def test_screening_model_requires_the_ordered_eight_model_age_groups():
    with pytest.raises(ValueError, match="requires model age groups"):
        AgeRegionScreeningModel(i0=np.array([0.01, 0.02]), contact_rates_by_setting=np.ones((4, 2, 2)), population_counts=np.array([80.0, 20.0]), age_labels=("young", "old"), region_name="Example", k=0.35, srv_inf=SURVIVAL, srv_rem=SURVIVAL, srv_screening_unit=SCREENING_SURVIVAL_UNIT)

    wrong_order = AGE_LABELS[:2][::-1] + AGE_LABELS[2:]
    with pytest.raises(ValueError, match="requires model age groups"):
        AgeRegionScreeningModel(i0=INITIAL_INFECTIONS, contact_rates_by_setting=SETTING_RATES, population_counts=POPULATION_COUNTS, age_labels=wrong_order, region_name="Example", k=0.35, srv_inf=SURVIVAL, srv_rem=SURVIVAL, srv_screening_unit=SCREENING_SURVIVAL_UNIT)
