"""Tests for continuous age-group screening and effective isolation."""

from __future__ import annotations

import numpy as np
import pytest

from src.epidemiology import hazard_from_survival
from src.models import nm_sir_age_region_closure, nm_sir_age_region_screening


SETTING_RATES = np.array([
    [[1.4, 0.4], [0.2, 1.0]],
    [[0.8, 0.3], [0.1, 0.2]],
    [[0.4, 0.6], [0.5, 0.3]],
    [[0.9, 0.7], [0.4, 0.8]],
])
SURVIVAL = np.array([1.0, 0.8, 0.3, 0.0])
SCREENING_SURVIVAL_UNIT = np.array([1.0, 0.85, 0.45, 0.1])


def make_screening_model(*, screening_rates=None, srv_screening_unit=SCREENING_SURVIVAL_UNIT) -> nm_sir_age_region_screening:
    """Return one two-age screening model on a short infection-age grid."""
    return nm_sir_age_region_screening(i0=np.array([0.01, 0.02]), contact_rates_by_setting=SETTING_RATES, population_counts=np.array([80.0, 20.0]), age_labels=("0-4", "5+"), region_name="Example", k=0.35, srv_inf=SURVIVAL, srv_rem=SURVIVAL, srv_screening_unit=srv_screening_unit, screening_rates=screening_rates, chunk_size=20)


def make_open_model() -> nm_sir_age_region_closure:
    """Return the existing age model as an unscreened reference."""
    return nm_sir_age_region_closure(i0=np.array([0.01, 0.02]), contact_rates_by_setting=SETTING_RATES, population_counts=np.array([80.0, 20.0]), age_labels=("0-4", "5+"), region_name="Example", k=0.35, srv_inf=SURVIVAL, srv_rem=SURVIVAL, chunk_size=20)


def test_zero_screening_rates_reproduce_open_age_model():
    screening = make_screening_model()
    baseline = make_open_model()

    np.testing.assert_array_equal(screening.get_attr("screening_rates"), np.zeros(2))
    np.testing.assert_array_equal(screening.get_attr("srv_screening"), np.ones((4, 2)))
    parameters = screening.calc_param_from_screening_strategy(np.zeros(2))
    np.testing.assert_array_equal(parameters["srv_screening"], np.ones((4, 2)))
    for name in ("srv_rem", "haz_cum", "lambda_eff", "lambda_arr", "j", "contacts", "totmat"):
        np.testing.assert_array_equal(screening.get_attr(name), baseline.get_attr(name))

    terminal_zero_model = make_screening_model(srv_screening_unit=np.array([1.0, 0.85, 0.45, 0.0]))
    zero_rate_parameters = terminal_zero_model.calc_param_from_screening_strategy(np.zeros(2))
    np.testing.assert_array_equal(zero_rate_parameters["srv_screening"], np.ones((4, 2)))


def test_screening_survival_and_infectiousness_follow_continuous_formula():
    rates = np.array([0.3, 1.2])
    model = make_screening_model(screening_rates=rates)
    parameters = model.calc_param_from_screening_strategy(rates)

    expected_screening_survival = SCREENING_SURVIVAL_UNIT[:, None] ** rates[None, :]
    expected_removal = SURVIVAL[:, None] * expected_screening_survival
    expected_infection_hazard = np.broadcast_to(hazard_from_survival(SURVIVAL)[:, None], (3, 2))
    expected_kernel = expected_infection_hazard * expected_removal[:3]
    expected_effective = -np.log1p(-expected_kernel).sum(axis=0)

    np.testing.assert_allclose(parameters["srv_screening"], expected_screening_survival, rtol=1e-14, atol=1e-14)
    np.testing.assert_allclose(parameters["srv_rem"], expected_removal, rtol=1e-14, atol=1e-14)
    np.testing.assert_allclose(parameters["haz_cum"], expected_kernel, rtol=1e-14, atol=1e-14)
    np.testing.assert_allclose(parameters["lambda_eff"], expected_effective, rtol=1e-14, atol=1e-14)
    np.testing.assert_array_equal(model.get_attr("haz_inf"), expected_infection_hazard)
    assert parameters["screening_capacity_per_capita"] == pytest.approx(0.8 * rates[0] + 0.2 * rates[1])


def test_screening_profile_broadcasts_or_varies_by_group():
    rates = np.array([0.4, 0.9])
    shared = make_screening_model().calc_param_from_screening_strategy(rates)["srv_screening"]
    single_column = make_screening_model(srv_screening_unit=SCREENING_SURVIVAL_UNIT[:, None]).calc_param_from_screening_strategy(rates)["srv_screening"]
    second_group_survival = np.array([1.0, 0.95, 0.7, 0.0])
    grouped_input = np.column_stack([SCREENING_SURVIVAL_UNIT, second_group_survival])
    grouped = make_screening_model(srv_screening_unit=grouped_input).calc_param_from_screening_strategy(rates)["srv_screening"]

    expected_first = SCREENING_SURVIVAL_UNIT**rates[0]
    expected_second = second_group_survival**rates[1]
    np.testing.assert_allclose(shared[:, 0], expected_first)
    np.testing.assert_allclose(single_column, shared)
    np.testing.assert_allclose(grouped[:, 0], expected_first)
    np.testing.assert_allclose(grouped[:, 1], expected_second)


def test_screening_survival_extends_over_irrelevant_zero_removal_tail():
    short_survival = np.array([1.0, 0.85, 0.45])
    model = make_screening_model(srv_screening_unit=short_survival)

    expected_unit = np.array([1.0, 0.85, 0.45, 0.45])
    np.testing.assert_array_equal(model.get_attr("srv_screening_unit")[:, 0], expected_unit)


def test_set_screening_does_not_compound_and_clear_restores_exact_baseline():
    model = make_screening_model()
    baseline = {name: model.get_attr(name).copy() for name in ("srv_rem", "haz_cum", "lambda_eff", "lambda_arr", "j", "contacts", "totmat")}
    rates = np.array([0.25, 0.75])

    model.set_screening_rates(rates)
    first = {name: model.get_attr(name).copy() for name in ("srv_rem", "haz_cum", "lambda_eff", "lambda_arr", "j")}
    model.set_screening_rates(rates)
    for name, expected in first.items():
        np.testing.assert_array_equal(model.get_attr(name), expected)

    model.clear_screening()
    for name, expected in baseline.items():
        np.testing.assert_array_equal(model.get_attr(name), expected)


@pytest.mark.parametrize("rates", [np.array([0.2]), np.array([0.2, -0.1]), np.array([0.2, np.nan]), np.ones((2, 1))])
def test_screening_rates_must_be_finite_nonnegative_group_vector(rates):
    model = make_screening_model()
    with pytest.raises(ValueError, match="screening_rates"):
        model.calc_param_from_screening_strategy(rates)


def test_continuous_screening_rates_are_not_artificially_capped_at_one():
    model = make_screening_model()
    parameters = model.calc_param_from_screening_strategy(np.array([1.2, 2.0]))
    assert np.all(np.isfinite(parameters["lambda_eff"]))


def test_live_screening_change_after_simulation_starts_is_rejected():
    model = make_screening_model(screening_rates=np.array([0.2, 0.3]))
    model.step_forward()
    with pytest.raises(RuntimeError, match="before the first simulation step"):
        model.set_screening_rates(np.array([0.1, 0.2]))
    with pytest.raises(RuntimeError, match="before the first simulation step"):
        model.clear_screening()


def test_screening_torch_gradient_matches_finite_difference():
    torch = pytest.importorskip("torch")
    model = make_screening_model()
    rates = torch.tensor([0.3, 0.7], dtype=torch.float64, requires_grad=True)
    value = model.calc_param_from_screening_strategy(rates)["lambda_eff"].sum()
    value.backward()

    baseline = rates.detach().numpy()
    finite_difference = np.zeros(2, dtype=float)
    step = 1e-6
    for index in range(2):
        plus = baseline.copy()
        minus = baseline.copy()
        plus[index] += step
        minus[index] -= step
        plus_value = np.asarray(model.calc_param_from_screening_strategy(plus)["lambda_eff"]).sum()
        minus_value = np.asarray(model.calc_param_from_screening_strategy(minus)["lambda_eff"]).sum()
        finite_difference[index] = (plus_value - minus_value) / (2.0 * step)
    np.testing.assert_allclose(rates.grad.detach().numpy(), finite_difference, rtol=1e-9, atol=1e-10)


def test_screening_torch_parameters_preserve_input_dtype_and_device():
    torch = pytest.importorskip("torch")
    model = make_screening_model()
    rates = torch.tensor([0.3, 0.7], dtype=torch.float32)

    parameters = model.calc_param_from_screening_strategy(rates)

    for value in parameters.values():
        if torch.is_tensor(value):
            assert value.dtype == rates.dtype
            assert value.device == rates.device


def test_screening_torch_rejects_integer_rates_and_dtype_override():
    torch = pytest.importorskip("torch")
    model = make_screening_model()

    with pytest.raises(ValueError, match="floating-point tensor"):
        model.calc_param_from_screening_strategy(torch.tensor([0, 1], dtype=torch.int64))
    with pytest.raises(ValueError, match="requested dtype must be floating-point"):
        model.calc_param_from_screening_strategy(torch.tensor([0.2, 0.3]), dtype=torch.int64)


def test_screening_torch_zero_rates_handle_terminal_zero_with_finite_gradient():
    torch = pytest.importorskip("torch")
    model = make_screening_model(srv_screening_unit=np.array([1.0, 0.85, 0.45, 0.0]))
    rates = torch.zeros(2, dtype=torch.float64, requires_grad=True)

    parameters = model.calc_param_from_screening_strategy(rates)
    parameters["lambda_eff"].sum().backward()

    assert torch.equal(parameters["srv_screening"], torch.ones((4, 2), dtype=torch.float64))
    assert torch.all(torch.isfinite(rates.grad))


def test_exact_lambda_only_path_matches_full_parameters_without_mutating_model():
    model = make_screening_model(screening_rates=np.array([0.15, 0.25]))
    rates = np.array([0.35, 0.8])
    snapshot = {name: model.get_attr(name).copy() for name in ("screening_rates", "srv_rem", "haz_cum", "lambda_eff", "lambda_arr", "j")}

    exact = model.calc_effective_infectiousness_from_screening(rates)
    full = model.calc_param_from_screening_strategy(rates)["lambda_eff"]

    np.testing.assert_allclose(exact, full, rtol=1e-14, atol=1e-14)
    for name, expected in snapshot.items():
        np.testing.assert_array_equal(model.get_attr(name), expected)


def test_shared_screening_profile_defines_one_group_independent_scalar_map():
    model = make_screening_model()
    forward = model.calc_effective_infectiousness_from_screening(np.array([0.3, 0.9]))
    reverse = model.calc_effective_infectiousness_from_screening(np.array([0.9, 0.3]))

    assert forward[0] == pytest.approx(reverse[1])
    assert forward[1] == pytest.approx(reverse[0])


def test_exact_lambda_only_torch_derivative_matches_closed_form():
    torch = pytest.importorskip("torch")
    model = make_screening_model()
    rates = torch.tensor([0.3, 0.7], dtype=torch.float64, requires_grad=True)

    exact = model.calc_effective_infectiousness_from_screening(rates)
    exact.sum().backward()

    open_kernel = model.get_attr("screening_open_haz_cum")
    unit_survival = model.get_attr("srv_screening_unit")[:open_kernel.shape[0]]
    q = open_kernel * unit_survival ** rates.detach().numpy()[None, :]
    expected = np.sum(q * np.log(unit_survival) / (1.0 - q), axis=0)
    np.testing.assert_allclose(rates.grad.detach().numpy(), expected, rtol=1e-12, atol=1e-12)


def test_screening_configuration_validates_survival_curve_and_time_grid():
    common = dict(i0=0.01, contact_rates_by_setting=SETTING_RATES, population_counts=np.array([80.0, 20.0]), age_labels=("0-4", "5+"), region_name="Example", k=0.35, srv_inf=SURVIVAL, srv_rem=SURVIVAL)
    with pytest.raises(ValueError, match="same normalized time grid"):
        nm_sir_age_region_screening(**common, srv_screening_unit=np.array([1.0, 0.5]))
    with pytest.raises(ValueError, match=r"\[0, 1\]"):
        nm_sir_age_region_screening(**common, srv_screening_unit=np.array([1.0, 1.1, 0.4, 0.0]))
    with pytest.raises(ValueError, match="first value"):
        nm_sir_age_region_screening(**common, srv_screening_unit=np.array([0.9, 0.8, 0.4, 0.0]))
    with pytest.raises(ValueError, match="remain positive wherever srv_rem is positive"):
        nm_sir_age_region_screening(**common, srv_screening_unit=np.array([1.0, 0.8, 0.0, 0.0]))
