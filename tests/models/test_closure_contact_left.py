"""Tests for left-sided direct contact-matrix closure controls."""

from __future__ import annotations

import numpy as np
import pytest


def expected_left_contact_closure(contacts: np.ndarray, closure: np.ndarray) -> np.ndarray:
    """Apply the row-only activity scaling used by left contact closure."""
    activity = 1.0 - np.asarray(closure, dtype=float)
    return np.diag(activity) @ contacts


def test_left_contact_closure_exactly_scales_rows(left_contact_closure_model):
    """Left closure must implement M' = diag(1-c) M without column scaling."""
    contacts = left_contact_closure_model.get_attr("contacts").copy()
    populations = left_contact_closure_model.get_attr("populations").copy()
    closure = np.array([0.25, 0.6])
    expected_contacts = expected_left_contact_closure(contacts, closure)
    expected_totmat = left_contact_closure_model.get_attr("k") * expected_contacts * populations[None, :]

    params = left_contact_closure_model.calc_param_from_left_contact_closure_strategy(closure)

    np.testing.assert_allclose(params["contacts"], expected_contacts, rtol=0.0, atol=1e-15)
    np.testing.assert_allclose(params["totmat"], expected_totmat, rtol=0.0, atol=1e-15)
    np.testing.assert_allclose(params["contacts"][0] / contacts[0], np.full(2, 0.75), rtol=0.0, atol=1e-15)
    np.testing.assert_allclose(params["contacts"][1] / contacts[1], np.full(2, 0.4), rtol=0.0, atol=1e-15)


def test_zero_left_contact_closure_preserves_baseline(left_contact_closure_model):
    """An all-zero closure vector must be the open-contact identity."""
    baseline_totmat = left_contact_closure_model.get_attr("totmat").copy()

    params = left_contact_closure_model.calc_param_from_left_contact_closure_strategy(np.zeros(2))

    np.testing.assert_allclose(params["totmat"], baseline_totmat, rtol=0.0, atol=1e-15)


def test_full_left_contact_closure_removes_all_contacts(left_contact_closure_model):
    """Closing every row fully must produce a zero transmission matrix."""
    params = left_contact_closure_model.calc_param_from_left_contact_closure_strategy(np.ones(2))

    np.testing.assert_allclose(params["totmat"], np.zeros((2, 2)), rtol=0.0, atol=0.0)


def test_set_and_clear_left_contact_closure_restores_baseline(left_contact_closure_model):
    """Stateful left closure should update and then restore model matrices."""
    baseline_contacts = left_contact_closure_model.get_attr("contacts").copy()
    baseline_totmat = left_contact_closure_model.get_attr("totmat").copy()
    closure = np.array([0.25, 0.6])
    expected_contacts = expected_left_contact_closure(baseline_contacts, closure)
    expected_totmat = left_contact_closure_model.get_attr("k") * expected_contacts * left_contact_closure_model.get_attr("populations")[None, :]

    left_contact_closure_model.set_left_contact_closure(closure)

    np.testing.assert_allclose(left_contact_closure_model.get_attr("left_contact_closure"), closure)
    np.testing.assert_allclose(left_contact_closure_model.get_attr("contacts"), expected_contacts, rtol=0.0, atol=1e-15)
    np.testing.assert_allclose(left_contact_closure_model.get_attr("totmat"), expected_totmat, rtol=0.0, atol=1e-15)

    left_contact_closure_model.clear_left_contact_closure()

    np.testing.assert_allclose(left_contact_closure_model.get_attr("left_contact_closure"), np.zeros(2))
    np.testing.assert_allclose(left_contact_closure_model.get_attr("contacts"), baseline_contacts, rtol=0.0, atol=1e-15)
    np.testing.assert_allclose(left_contact_closure_model.get_attr("totmat"), baseline_totmat, rtol=0.0, atol=1e-15)


def test_repeated_left_contact_closure_set_uses_open_baseline(left_contact_closure_model):
    """Repeated state updates must not compound row scaling."""
    baseline_contacts = left_contact_closure_model.get_attr("contacts").copy()
    left_contact_closure_model.set_left_contact_closure(np.array([0.2, 0.3]))
    final_closure = np.array([0.5, 0.1])

    left_contact_closure_model.set_left_contact_closure(final_closure)

    expected_contacts = expected_left_contact_closure(baseline_contacts, final_closure)
    np.testing.assert_allclose(left_contact_closure_model.get_attr("contacts"), expected_contacts, rtol=0.0, atol=1e-15)


@pytest.mark.parametrize("closure", [np.array([[0.2, 0.3]]), np.array([0.2]), np.array([-0.1, 0.3]), np.array([0.2, 1.1])])
def test_left_contact_closure_rejects_invalid_strategy(left_contact_closure_model, closure):
    """Strategies must be one-dimensional, correctly sized, and bounded."""
    with pytest.raises(ValueError):
        left_contact_closure_model.calc_param_from_left_contact_closure_strategy(closure)


def test_left_contact_closure_torch_autodiff_matches_finite_difference(left_contact_closure_model):
    """The left-contact mapping must preserve Torch gradients."""
    torch = pytest.importorskip("torch")
    closure = torch.tensor([0.25, 0.6], dtype=torch.float64, requires_grad=True)

    totmat = left_contact_closure_model.calc_param_from_left_contact_closure_strategy(closure)["totmat"]
    objective = totmat.sum()
    objective.backward()

    baseline = closure.detach().numpy()
    step = 1e-6
    finite_difference = np.zeros(2, dtype=float)
    for index in range(2):
        plus = baseline.copy()
        minus = baseline.copy()
        plus[index] += step
        minus[index] -= step
        plus_value = np.asarray(left_contact_closure_model.calc_param_from_left_contact_closure_strategy(plus)["totmat"]).sum()
        minus_value = np.asarray(left_contact_closure_model.calc_param_from_left_contact_closure_strategy(minus)["totmat"]).sum()
        finite_difference[index] = (plus_value - minus_value) / (2.0 * step)

    np.testing.assert_allclose(closure.grad.detach().numpy(), finite_difference, rtol=1e-9, atol=1e-10)
