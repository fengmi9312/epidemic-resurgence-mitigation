"""Age-structured non-Markovian SIR model with age-group screening."""

from __future__ import annotations

from collections.abc import Sequence
from typing import Any

import numpy as np
from numpy.typing import NDArray

from ._mixins.age_region_contacts import CLOSURE_SETTINGS, AgeRegionContactsMixin
from ._mixins.dynamics import EpidemicDynamicsMixin
from ._mixins.prevaccination import PrevaccinationMixin
from ._mixins.screening import ScreeningMixin


class AgeRegionScreeningModel(AgeRegionContactsMixin, ScreeningMixin, PrevaccinationMixin, EpidemicDynamicsMixin):
    """One-region SIR model with four bounded screening decision variables.

    The eight model age groups remain available to infection outcomes and
    pre-vaccination. Screening instead uses four paired bands (0-19, 20-39,
    40-59, and 60+), each independently bounded to [0, 1]. Contacts are fully
    open. Screening changes effective removal and infectiousness without
    changing the contact or transmission matrix.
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
        srv_screening_unit: NDArray[np.float64],
        screening_rates: NDArray[np.float64] | None = None,
        setting_names: Sequence[str] = CLOSURE_SETTINGS,
        chunk_size: int = 1000,
    ) -> None:
        self._setup_age_region_contacts(contact_rates_by_setting=contact_rates_by_setting, population_counts=population_counts, age_labels=age_labels, region_name=region_name, setting_names=setting_names)
        if not np.isfinite(k) or float(k) < 0.0:
            raise ValueError("k must be finite and non-negative")
        self.transmission_scale = float(k)
        self._contact_rates = self.contact_rates_by_setting.sum(axis=0)
        self._transmission_matrix = self.transmission_scale * self._contact_rates
        self._setup_epidemic_dynamics(i0=i0, srv_inf=srv_inf, srv_rem=srv_rem, chunk_size=chunk_size)
        self._setup_prevaccination()
        self._setup_screening(srv_screening_unit)
        if screening_rates is not None:
            self.set_screening_rates(screening_rates)

    @property
    def contact_rates(self) -> NDArray[np.float64]:
        """Return the fully open per-person contact-rate matrix."""
        return self._contact_rates.copy()

    @property
    def transmission_matrix(self) -> NDArray[np.float64]:
        return self._transmission_matrix.copy()

    def set_screening_rates(self, screening_rates) -> None:
        """Apply four bounded screening variables before the first step."""
        if self.current_step != 0:
            raise RuntimeError("live screening rates can only be changed before the first simulation step")
        self._apply_screening(screening_rates)
        self._infection_probability[self.current_step] = self._current_infection_probability()

    def clear_screening(self) -> None:
        """Restore the exact unscreened infection-age dynamics."""
        if self.current_step != 0:
            raise RuntimeError("live screening rates can only be changed before the first simulation step")
        self._restore_no_screening()
        self._infection_probability[self.current_step] = self._current_infection_probability()

    def set_prevaccination(self, coverage, efficacy) -> None:
        """Apply one allocation to the current susceptible state."""
        if self._prevaccination_applied:
            raise RuntimeError("pre-vaccination can be applied only once to a model trajectory")
        susceptible_before = self.susceptible
        susceptible_after = self.preview_prevaccination(coverage, efficacy, susceptible=susceptible_before)
        self._susceptible[self.current_step] = susceptible_after
        self._record_prevaccination(coverage, efficacy, susceptible_before - susceptible_after)


__all__ = ["AgeRegionScreeningModel"]
