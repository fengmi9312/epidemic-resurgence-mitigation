"""Construction of delayed immunity-onset survival profiles."""

from __future__ import annotations

from typing import Literal

import numpy as np
from numpy.typing import NDArray

from .survival import DEFAULT_MAX_SURVIVAL_STEPS, beta_survival, deterministic_survival

ImmunityProfile = Literal["delay", "variance", "var", "half_domain"]


def _positive_integer(value: int, *, name: str) -> int:
    if isinstance(value, (bool, np.bool_, str, bytes)):
        raise ValueError(f"{name} must be a positive integer")
    try:
        numeric = float(value)
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValueError(f"{name} must be a positive integer") from exc
    if not np.isfinite(numeric) or not numeric.is_integer() or numeric < 1:
        raise ValueError(f"{name} must be a positive integer")
    return int(numeric)


def _step_parameter(value: float, *, name: str) -> int:
    if isinstance(value, (bool, np.bool_, str, bytes)):
        raise ValueError(f"{name} must be a non-negative integer number of sampling steps")
    try:
        numeric = float(value)
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValueError(f"{name} must be a non-negative integer number of sampling steps") from exc
    if not np.isfinite(numeric) or not numeric.is_integer() or numeric < 0:
        raise ValueError(f"{name} must be a non-negative integer number of sampling steps")
    return int(numeric)


def immunity_survival(profile: ImmunityProfile, parameter: float, *, samples_per_day: int, max_steps: int = DEFAULT_MAX_SURVIVAL_STEPS) -> NDArray[np.float64]:
    """Build one of the delayed-immunity profiles from the legacy model.

    For ``delay`` and ``half_domain``, ``parameter`` is a number of sampling
    steps, not days. ``variance`` retains the original dimensionless shape
    parameter and centers the profile at seven days. ``var`` is accepted as a
    compatibility alias for ``variance``.
    """
    samples_per_day = _positive_integer(samples_per_day, name="samples_per_day")
    if profile == "var":
        profile = "variance"

    if profile in ("delay", "half_domain"):
        delay = _step_parameter(parameter, name="parameter")
        if delay == 0:
            return deterministic_survival(max_steps=max_steps)
        if profile == "half_domain":
            return beta_survival(3.0, 3.0, n_steps=2 * delay + 1, max_steps=max_steps)

        beta_center_limit = 3 * samples_per_day
        if delay <= beta_center_limit:
            return beta_survival(3.0, 3.0, n_steps=2 * delay + 1, max_steps=max_steps)
        return beta_survival(
            3.0,
            3.0,
            n_steps=2 * beta_center_limit + 1,
            delay_steps=delay - beta_center_limit,
            max_steps=max_steps,
        )

    if profile == "variance":
        if isinstance(parameter, (bool, np.bool_, str, bytes)):
            raise ValueError("variance parameter must lie strictly between 0 and 1.5")
        try:
            parameter = float(parameter)
        except (TypeError, ValueError, OverflowError) as exc:
            raise ValueError("variance parameter must lie strictly between 0 and 1.5") from exc
        if not np.isfinite(parameter) or not 0.0 < parameter < 1.5:
            raise ValueError("variance parameter must lie strictly between 0 and 1.5")
        beta_shape = 0.75 / parameter - 0.5
        return beta_survival(
            beta_shape,
            beta_shape,
            n_steps=6 * samples_per_day + 1,
            delay_steps=4 * samples_per_day,
            max_steps=max_steps,
        )

    raise ValueError("profile must be 'delay', 'variance', 'var', or 'half_domain'")


__all__ = ["ImmunityProfile", "immunity_survival"]
