"""Deterministic scalar numerical solvers shared by scientific modules."""

from __future__ import annotations

from collections.abc import Callable

import numpy as np
from scipy.optimize import brentq


def _integer(value: int, *, name: str, minimum: int) -> int:
    if isinstance(value, (bool, np.bool_, str, bytes)):
        raise ValueError(f"{name} must be an integer of at least {minimum}")
    try:
        numeric = float(value)
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValueError(f"{name} must be an integer of at least {minimum}") from exc
    if not np.isfinite(numeric) or not numeric.is_integer() or numeric < minimum:
        raise ValueError(f"{name} must be an integer of at least {minimum}")
    return int(numeric)


def solve_monotone_target(
    function: Callable[[float], float],
    target: float,
    *,
    bracket: tuple[float, float],
    bounds: tuple[float, float] = (-np.inf, np.inf),
    target_atol: float = 1e-12,
    target_rtol: float = 1e-10,
    root_xtol: float = 1e-12,
    root_rtol: float = 1e-10,
    max_iterations: int = 100,
    max_bracket_expansions: int = 64,
) -> float:
    """Solve ``function(x) == target`` with bounded bracket expansion.

    The callable must be continuous and monotone over the explored interval.
    Both increasing and decreasing functions are supported.
    """
    if isinstance(target, (bool, np.bool_, str, bytes)):
        raise ValueError("target must be finite")
    try:
        target = float(target)
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValueError("target must be finite") from exc
    if not np.isfinite(target):
        raise ValueError("target must be finite")
    left, right = (float(bracket[0]), float(bracket[1]))
    lower, upper = (float(bounds[0]), float(bounds[1]))
    if not left < right:
        raise ValueError("bracket must contain two increasing values")
    if not lower < upper:
        raise ValueError("bounds must contain two increasing values")
    if left < lower or right > upper:
        raise ValueError("bracket must lie within bounds")
    for name, value, allow_zero in (
        ("target_atol", target_atol, True),
        ("target_rtol", target_rtol, True),
        ("root_xtol", root_xtol, False),
        ("root_rtol", root_rtol, False),
    ):
        if isinstance(value, (bool, np.bool_, str, bytes)):
            raise ValueError(
                f"{name} must be finite and {'non-negative' if allow_zero else 'positive'}"
            )
        try:
            value = float(value)
        except (TypeError, ValueError, OverflowError) as exc:
            raise ValueError(
                f"{name} must be finite and {'non-negative' if allow_zero else 'positive'}"
            ) from exc
        if not np.isfinite(value) or value < 0.0 or (not allow_zero and value == 0.0):
            raise ValueError(f"{name} must be finite and {'non-negative' if allow_zero else 'positive'}")
    if float(root_rtol) < 4.0 * np.finfo(float).eps:
        raise ValueError("root_rtol must be at least four times machine epsilon")
    max_iterations = _integer(max_iterations, name="max_iterations", minimum=1)
    max_bracket_expansions = _integer(
        max_bracket_expansions,
        name="max_bracket_expansions",
        minimum=0,
    )

    def residual(x: float) -> float:
        value = np.asarray(function(float(x)), dtype=float)
        if value.ndim != 0 or not np.isfinite(value):
            raise FloatingPointError("function must return one finite scalar")
        return float(value) - target

    target_tolerance = float(target_atol) + float(target_rtol) * abs(target)
    left_residual = residual(left)
    right_residual = residual(right)
    if abs(left_residual) <= target_tolerance:
        return left
    if abs(right_residual) <= target_tolerance:
        return right

    width = right - left
    for expansion in range(max_bracket_expansions + 1):
        if np.signbit(left_residual) != np.signbit(right_residual):
            return float(
                brentq(
                    residual,
                    left,
                    right,
                    xtol=float(root_xtol),
                    rtol=float(root_rtol),
                    maxiter=max_iterations,
                )
            )

        if expansion == max_bracket_expansions:
            break
        new_left = max(lower, left - width)
        new_right = min(upper, right + width)
        if new_left == left and new_right == right:
            break
        if new_left != left:
            left = new_left
            left_residual = residual(left)
            if abs(left_residual) <= target_tolerance:
                return left
        if new_right != right:
            right = new_right
            right_residual = residual(right)
            if abs(right_residual) <= target_tolerance:
                return right
        width *= 2.0

    raise ValueError("target could not be bracketed within the requested bounds")


__all__ = ["solve_monotone_target"]
