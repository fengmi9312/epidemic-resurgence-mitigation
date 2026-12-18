"""The three calibrated screening profiles shared by all formal studies."""

from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class ScreeningProfile:
    effective_infectiousness_reduction_percent: int
    weibull_shape: float
    weibull_scale_days: float


SCREENING_PROFILES = {
    "v5": ScreeningProfile(90, 3.0, 2.6153859309891234),
    "v6": ScreeningProfile(80, 3.0, 3.477820939284191),
    "v7": ScreeningProfile(70, 3.0, 4.198179362913628),
}
DEFAULT_SCREENING_VERSION = "v5"


__all__ = ["DEFAULT_SCREENING_VERSION", "SCREENING_PROFILES", "ScreeningProfile"]
