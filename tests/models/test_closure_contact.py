"""Tests for direct contact-matrix closure controls."""

from __future__ import annotations

import numpy as np
import pytest


def expected_contact_closure(contacts: np.ndarray, closure: np.ndarray) -> np.ndarray:
    """Apply the two-sided activity scaling used by contact closure."""
    activity = 1.0 - np.asarray(closure, dtype=float)
    return np.diag(activity) @ contacts @ np.diag(activity)


def test_contact_closure_exactly_scales_rows_and_columns(contact_closure_model):
    """Contact closure must implement C' = diag(1-c) C diag(1-c)."""
    contacts = contact_closure_model.get_attr("contacts").copy()
    populations = contact_closure_model.get_attr("populations").copy()
    closure = np.array([0.25, 0.6])
    expected_contacts = expected_contact_closure(contacts, closure)
    expected_totmat = contact_closure_model.get_attr("k") * expected_contacts * populations[None, :]

    params = contact_closure_model.calc_param_from_contact_closure_strategy(closure)

    np.testing.assert_allclose(params["contacts"], expected_contacts, rtol=0.0, atol=1e-15)
    np.testing.assert_allclose(params["totmat"], expected_totmat, rtol=0.0, atol=1e-15)


def test_zero_contact_closure_preserves_baseline(contact_closure_model):
    """An all-zero closure vector must be the open-contact identity."""
    baseline_totmat = contact_closure_model.get_attr("totmat").copy()

    params = contact_closure_model.calc_param_from_contact_closure_strategy(np.zeros(2))

    np.testing.assert_allclose(params["totmat"], baseline_totmat, rtol=0.0, atol=1e-15)


def test_full_contact_closure_removes_all_contacts(contact_closure_model):
    """Closing every group fully must produce a zero transmission matrix."""
    params = contact_closure_model.calc_param_from_contact_closure_strategy(np.ones(2))

    np.testing.assert_allclose(params["totmat"], np.zeros((2, 2)), rtol=0.0, atol=0.0)


def test_set_and_clear_contact_closure_restores_baseline(contact_closure_model):
    """Stateful contact closure should update and then restore model matrices."""
    baseline_contacts = contact_closure_model.get_attr("contacts").copy()
    baseline_totmat = contact_closure_model.get_attr("totmat").copy()
    closure = np.array([0.25, 0.6])
    expected_contacts = expected_contact_closure(baseline_contacts, closure)
    expected_totmat = contact_closure_model.get_attr("k") * expected_contacts * contact_closure_model.get_attr("populations")[None, :]

    contact_closure_model.set_contact_closure(closure)

    np.testing.assert_allclose(contact_closure_model.get_attr("contact_closure"), closure)
    np.testing.assert_allclose(contact_closure_model.get_attr("contacts"), expected_contacts, rtol=0.0, atol=1e-15)
    np.testing.assert_allclose(contact_closure_model.get_attr("totmat"), expected_totmat, rtol=0.0, atol=1e-15)

    contact_closure_model.clear_contact_closure()

    np.testing.assert_allclose(contact_closure_model.get_attr("contact_closure"), np.zeros(2))
    np.testing.assert_allclose(contact_closure_model.get_attr("contacts"), baseline_contacts, rtol=0.0, atol=1e-15)
    np.testing.assert_allclose(contact_closure_model.get_attr("totmat"), baseline_totmat, rtol=0.0, atol=1e-15)


def test_contact_closure_torch_autodiff_matches_finite_difference(contact_closure_model):
    """The direct-contact strategy mapping must preserve Torch gradients."""
    torch = pytest.importorskip("torch")
    closure = torch.tensor([0.25, 0.6], dtype=torch.float64, requires_grad=True)

    totmat = contact_closure_model.calc_param_from_contact_closure_strategy(closure)["totmat"]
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
        plus_value = np.asarray(contact_closure_model.calc_param_from_contact_closure_strategy(plus)["totmat"]).sum()
        minus_value = np.asarray(contact_closure_model.calc_param_from_contact_closure_strategy(minus)["totmat"]).sum()
        finite_difference[index] = (plus_value - minus_value) / (2.0 * step)

    np.testing.assert_allclose(closure.grad.detach().numpy(), finite_difference, rtol=1e-9, atol=1e-10)
