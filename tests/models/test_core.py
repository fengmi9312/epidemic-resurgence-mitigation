"""Tests for core SIR state updates."""

from __future__ import annotations

import numpy as np


def test_step_forward_updates_state_and_extends_chunks(age_closure_model):
    """A model step should advance time, update cumulative infections, and grow storage when needed."""
    initial_susceptible = age_closure_model.susceptible
    initial_cumulative = age_closure_model.cumulative_infections

    age_closure_model.step_forward()

    assert age_closure_model.current_step == 1
    assert age_closure_model.susceptible.shape == (2,)
    assert np.all(age_closure_model.susceptible <= initial_susceptible)
    assert np.all(age_closure_model.cumulative_infections >= initial_cumulative)
    assert np.any(age_closure_model.cumulative_infections > initial_cumulative)
    np.testing.assert_allclose(age_closure_model.susceptible + age_closure_model.infectious + age_closure_model.removed, np.ones(2))

    # A second step crosses the fixture's two-row chunk boundary. Reaching the
    # next public state therefore verifies that history storage grew correctly.
    age_closure_model.step_forward()

    assert age_closure_model.current_step == 2
    for state in (
        age_closure_model.susceptible,
        age_closure_model.infectious,
        age_closure_model.removed,
        age_closure_model.cumulative_infections,
        age_closure_model.infection_probability,
    ):
        assert state.shape == (2,)
        assert np.all(np.isfinite(state))
    assert np.all((age_closure_model.infection_probability >= 0.0) & (age_closure_model.infection_probability <= 1.0))
    np.testing.assert_allclose(age_closure_model.susceptible + age_closure_model.infectious + age_closure_model.removed, np.ones(2))
