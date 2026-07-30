"""Tests for core SIR state updates."""

from __future__ import annotations

import numpy as np


def test_step_forward_updates_state_and_extends_chunks(sir_model):
    """A model step should advance time, update cumulative infections, and grow storage when needed."""
    initial_s = sir_model.get_dist("s").copy()
    initial_c_value = sir_model.get_val("c")

    sir_model.step_forward()

    assert sir_model.get_attr("current_step") == 1
    assert sir_model.get_dist("s").shape == (2,)
    assert np.all(sir_model.get_dist("s") <= initial_s)
    assert sir_model.get_val("c") > initial_c_value

    sir_model.step_forward()

    assert sir_model.get_attr("current_step") == 2
    assert sir_model.get_attr("s").shape[0] == 4
    assert np.all(np.isfinite(sir_model.get_dist("j")))
