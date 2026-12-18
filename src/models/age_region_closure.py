"""Age-structured non-Markovian SIR model with setting closures."""

from __future__ import annotations

from collections.abc import Sequence
from typing import Any

import numpy as np
from numpy.typing import NDArray

from ._mixins.age_region_contacts import CLOSURE_SETTINGS, AgeRegionContactsMixin
from ._mixins.closure import AgeRegionClosureMixin
from ._mixins.dynamics import EpidemicDynamicsMixin
from ._mixins.prevaccination import PrevaccinationMixin


class AgeRegionClosureModel(AgeRegionContactsMixin, AgeRegionClosureMixin, PrevaccinationMixin, EpidemicDynamicsMixin):
    """One-region SIR model assembled from four focused capabilities.

    Contact matrices are Prem-style per-person rates. A closure vector follows
    ``(home, school, work, other)`` and scales each matrix by ``1 - closure``.
    Pre-vaccination removes ``coverage * efficacy`` from susceptible mass and
    records that protected mass separately from cumulative infections.
    """

    def __init__(
        self,
        i0: float | NDArray[np.float64],
        contact_rates_by_setting: Any,
        population_counts: NDArray[np.float64],
        age_labels: Sequence[Any],
        region_name: str,
        k: float,
        srv_inf: NDArray[np.float64],
        srv_rem: NDArray[np.float64],
        setting_names: Sequence[str] = CLOSURE_SETTINGS,
        chunk_size: int = 1000,
    ) -> None:
        self._setup_age_region_contacts(contact_rates_by_setting=contact_rates_by_setting, population_counts=population_counts, age_labels=age_labels, region_name=region_name, setting_names=setting_names)
        self._setup_age_region_closure(k=k)
        self._setup_epidemic_dynamics(i0=i0, srv_inf=srv_inf, srv_rem=srv_rem, chunk_size=chunk_size)
        self._setup_prevaccination()

    def set_closure(self, closure) -> None:
        """Apply a closure policy and refresh the current infection pressure."""
        self._apply_closure(closure)
        self._infection_probability[self.current_step] = self._current_infection_probability()

    def clear_closure(self) -> None:
        """Restore all four contact settings."""
        self.set_closure(np.zeros(len(self.setting_names), dtype=float))

    def set_prevaccination(self, coverage, efficacy) -> None:
        """Apply one allocation to the current susceptible state."""
        if self._prevaccination_applied:
            raise RuntimeError("pre-vaccination can be applied only once to a model trajectory")
        susceptible_before = self.susceptible
        susceptible_after = self.preview_prevaccination(coverage, efficacy, susceptible=susceptible_before)
        self._susceptible[self.current_step] = susceptible_after
        self._record_prevaccination(coverage, efficacy, susceptible_before - susceptible_after)


__all__ = ["AgeRegionClosureModel", "CLOSURE_SETTINGS"]
