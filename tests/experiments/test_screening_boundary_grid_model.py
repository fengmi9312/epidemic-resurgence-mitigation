"""Boundary coverage and cumulative two-phase screening-grid contracts."""

from __future__ import annotations

from dataclasses import FrozenInstanceError
from itertools import combinations, product
from types import SimpleNamespace

import numpy as np
import pytest

from experiments.free_screening_dynamics.configuration import OBJECTIVES, PROJECT_ROOT, load_settings
from experiments.free_screening_dynamics.model import ExperimentContext, PolicyEvaluator, build_experiment_context
from experiments.screening_boundary_grid.model import Case, PHASES, boundary_cases, evaluate_case, rates_for_case
from src.data_loaders import EXPECTED_AGE_LABELS
from src.final_state import EpidemicState, FinalStateParameters


@pytest.fixture
def v6_settings():
    return load_settings(PROJECT_ROOT / "config" / "experiments" / "free_screening_dynamics_v6.json")


@pytest.fixture
def synthetic_context() -> ExperimentContext:
    population_counts = np.arange(1.0, 9.0) * 1000.0
    weights = population_counts / population_counts.sum()
    ifr = np.linspace(0.001, 0.08, 8)
    yll = np.linspace(0.02, 1.6, 8)
    mapping = np.repeat(np.arange(4), 2)
    return ExperimentContext(
        mixing=SimpleNamespace(age_labels=EXPECTED_AGE_LABELS),
        model=SimpleNamespace(effective_infectiousness_for_screening=lambda rates: 1.0 - 0.8 * np.asarray(rates)[mapping]),
        initial_state=EpidemicState(total=np.ones(8), susceptible=np.full(8, 0.998), removed=np.zeros(8)),
        open_parameters=FinalStateParameters(transmission_matrix=3.0 * np.eye(8), effective_infectiousness=np.ones(8), memory_term=np.zeros(8)),
        population_counts=population_counts,
        population_weights=weights,
        ifr=ifr,
        yll_per_infection=yll,
        objective_weights={"cumulative_infections": weights, "deaths": weights * ifr, "yll": weights * yll},
        screening_group_labels=("0-19", "20-39", "40-59", "60+"),
        model_age_to_screening_group=mapping,
        screening_resource_weights=np.bincount(mapping, weights=weights),
        screening_weibull_shape=3.0,
        screening_weibull_scale_days=3.477820939284191,
        target_r0=3.0,
        achieved_r0=3.0,
        reference_r0_at_k1=3.0,
        transmission_scale=1.0,
    )


def test_cases_cover_each_fixed_pair_and_endpoint_choice_once():
    cases = boundary_cases()
    assert len(cases) == 24
    assert tuple(case.case_id for case in cases) == tuple(range(24))
    expected = {(groups, rates) for groups in combinations(range(4), 2) for rates in product((0.0, 1.0), repeat=2)}
    assert {(case.fixed_groups, case.fixed_rates) for case in cases} == expected
    assert all(tuple(sorted((*case.fixed_groups, *case.varying_groups))) == (0, 1, 2, 3) for case in cases)
    with pytest.raises(FrozenInstanceError):
        cases[0].case_id = 24


def test_grid_axes_preserve_the_two_varying_group_orders():
    axis = np.array([0.0, 0.25, 1.0])
    for case in boundary_cases():
        rates = rates_for_case(case, axis)
        assert rates.shape == (3, 3, 4)
        for group, fixed_rate in zip(case.fixed_groups, case.fixed_rates, strict=True):
            np.testing.assert_array_equal(rates[:, :, group], np.full((3, 3), fixed_rate))
        np.testing.assert_array_equal(rates[:, :, case.varying_groups[0]], np.repeat(axis[:, None], 3, axis=1))
        np.testing.assert_array_equal(rates[:, :, case.varying_groups[1]], np.repeat(axis[None, :], 3, axis=0))


@pytest.mark.parametrize("axis", [[], [[0.0, 1.0]], [0.0, np.nan], [-0.1, 1.0], [0.0, 1.1], [0.0, 0.0], [1.0, 0.0]])
def test_grid_rejects_invalid_axis(axis):
    with pytest.raises(ValueError, match="axis"):
        rates_for_case(boundary_cases()[0], axis)


def test_grid_rejects_overlapping_groups_or_nonendpoint_fixed_rates():
    with pytest.raises(ValueError, match="partition"):
        rates_for_case(Case(0, (0, 1), (0.0, 1.0), (1, 3)), [0.0, 1.0])
    with pytest.raises(ValueError, match="endpoints"):
        rates_for_case(Case(0, (0, 1), (0.5, 1.0), (2, 3)), [0.0, 1.0])


def test_grid_saves_absolute_cumulative_phases_and_age_weighted_totals(v6_settings, synthetic_context):
    case = boundary_cases()[0]
    arrays = evaluate_case(case, [0.0, 0.5, 1.0], synthetic_context, v6_settings)
    cumulative = arrays["cumulative_fraction"]
    assert PHASES == ("npi_on", "npi_off")
    assert cumulative.shape == (3, 3, 2, 8)
    assert arrays["normalized_totals"].shape == (3, 3, 2, 3)
    assert arrays["absolute_totals"].shape == (3, 3, 2, 3)
    np.testing.assert_allclose(cumulative[0, 0, 0], cumulative[0, 0, 1], atol=2e-11, rtol=0.0)
    assert np.all(cumulative[:, :, 1] >= cumulative[:, :, 0] - 1e-12)
    assert np.any(cumulative[-1, -1, 1] > cumulative[-1, -1, 0] + 0.1)

    expected = PolicyEvaluator(synthetic_context, v6_settings).evaluate([0.0, 0.0, 1.0, 1.0], strict=True)
    np.testing.assert_array_equal(cumulative[-1, -1], expected.cumulative_states)
    assert not np.allclose(cumulative[-1, -1, 1], cumulative[-1, -1, 1] - cumulative[-1, -1, 0])
    for objective_index, objective in enumerate(OBJECTIVES):
        totals = cumulative @ synthetic_context.objective_weights[objective]
        np.testing.assert_allclose(arrays["normalized_totals"][:, :, :, objective_index], totals, rtol=1e-14, atol=0.0)
    np.testing.assert_allclose(arrays["absolute_totals"], arrays["normalized_totals"] * synthetic_context.total_population, rtol=1e-14, atol=0.0)


def test_real_v6_context_uses_r0_three_and_eighty_percent_unit_reduction(v6_settings):
    if any(not path.is_file() for path in v6_settings.input_paths.values()):
        pytest.skip("formal United States inputs are not present in this checkout")
    context = build_experiment_context(v6_settings, 3.0)
    assert context.achieved_r0 == pytest.approx(3.0, rel=1e-10, abs=1e-10)
    retained = context.model.effective_infectiousness_for_screening(np.ones(4)) / context.model.effective_infectiousness
    np.testing.assert_allclose(retained, 0.2, rtol=0.0, atol=1e-12)
    arrays = evaluate_case(boundary_cases()[0], [0.0, 1.0], context, v6_settings)
    assert arrays["cumulative_fraction"].shape == (2, 2, 2, 8)
    np.testing.assert_allclose(arrays["cumulative_fraction"][0, 0, 0], arrays["cumulative_fraction"][0, 0, 1], rtol=0.0, atol=2e-11)
