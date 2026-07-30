"""Shared survival-curve fixtures for model tests."""

from __future__ import annotations

import numpy as np

from src.epidemiology import weibull_survival


def make_weibull_survival(shape: float = 2.0, scale: float = 4.0, n_steps: int = 200, step: float = 0.05) -> np.ndarray:
    """Build a finite sampled Weibull curve for model integration tests."""
    survival = weibull_survival(shape, scale, n_steps=n_steps + 1, step_size=step)
    survival[-1] = 0.0
    return survival
