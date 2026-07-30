"""Tests for deterministic monotone scalar root solving."""

from __future__ import annotations

import numpy as np
import pytest

from src.support.numerics import solve_monotone_target


def test_solve_monotone_target_expands_increasing_bracket() -> None:
    root = solve_monotone_target(
        lambda value: value**2,
        4.0,
        bracket=(0.25, 0.5),
        bounds=(0.0, 10.0),
    )
    assert root == pytest.approx(2.0)


def test_solve_monotone_target_supports_decreasing_function() -> None:
    root = solve_monotone_target(
        lambda value: np.exp(-value),
        0.25,
        bracket=(0.0, 0.5),
        bounds=(0.0, 10.0),
    )
    assert root == pytest.approx(np.log(4.0))


def test_solve_monotone_target_handles_zero_target() -> None:
    assert solve_monotone_target(lambda value: value, 0.0, bracket=(-1.0, 1.0)) == pytest.approx(0.0)


def test_solve_monotone_target_rejects_unreachable_or_nonfinite_function() -> None:
    with pytest.raises(ValueError, match="could not be bracketed"):
        solve_monotone_target(lambda _value: 1.0, 2.0, bracket=(0.0, 1.0), bounds=(0.0, 4.0))
    with pytest.raises(FloatingPointError, match="finite scalar"):
        solve_monotone_target(lambda _value: np.nan, 0.0, bracket=(0.0, 1.0))
