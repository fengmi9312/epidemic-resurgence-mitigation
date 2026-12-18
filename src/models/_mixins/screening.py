"""Continuous age-group screening with effective isolation."""

from __future__ import annotations

import numpy as np
from numpy.typing import NDArray

from ...epidemiology.survival import validate_survival
from .dynamics import _future_memory_terms


SCREENING_MODEL_AGE_LABELS = ("0-9", "10-19", "20-29", "30-39", "40-49", "50-59", "60-69", "70+")
SCREENING_GROUP_LABELS = ("0-19", "20-39", "40-59", "60+")
SCREENING_GROUP_INDEX = np.repeat(np.arange(len(SCREENING_GROUP_LABELS), dtype=int), 2)
SCREENING_GROUP_INDEX.setflags(write=False)


class ScreeningMixin:
    """Shorten effective infectious duration through four screening controls."""

    def _setup_screening(self, srv_screening_unit) -> None:
        """Record the unscreened dynamics and the unit-rate profile.

        The four screening variables represent ``0-19``, ``20-39``, ``40-59``,
        and ``60+``. Each variable is expanded to its two corresponding model
        age groups. At unit intensity, ``srv_screening_unit[t, b]`` is the
        probability that an infected person in screening band ``b`` remains
        undetected and not effectively isolated through infection age ``t``.
        """
        if self.age_labels != SCREENING_MODEL_AGE_LABELS:
            raise ValueError(f"AgeRegionScreeningModel requires model age groups {SCREENING_MODEL_AGE_LABELS}")
        self._screening_open_removal_survival = self.removal_survival.copy()
        self._screening_open_infectiousness_kernel = self.infectiousness_kernel.copy()
        self._screening_open_effective_infectiousness = self.effective_infectiousness.copy()
        self._screening_open_future_memory_terms = self._future_memory_terms.copy()
        if srv_screening_unit is None:
            raise ValueError("srv_screening_unit is required for a screening model")
        self._screening_unit_survival = self._normalized_screening_unit_survival(srv_screening_unit)
        self._screening_rates = np.zeros(len(SCREENING_GROUP_LABELS), dtype=float)
        self._screening_survival = np.ones_like(self.removal_survival)

    def _normalized_screening_unit_survival(self, srv_screening_unit) -> NDArray[np.float64]:
        """Return a validated unit-rate profile on the removal-time grid."""
        values = validate_survival(srv_screening_unit, name="srv_screening_unit", atol=0.0)
        if values.ndim == 1:
            values = np.repeat(values[:, None], self.n_groups, axis=1)
        elif values.shape[1] == 1:
            values = np.repeat(values, self.n_groups, axis=1)
        elif values.shape[1] == len(SCREENING_GROUP_LABELS):
            values = values[:, SCREENING_GROUP_INDEX]
        else:
            raise ValueError("srv_screening_unit must have one shared column or four screening-group columns")

        target_rows = self._screening_open_removal_survival.shape[0]
        if values.shape[0] == target_rows - 1 and np.all(self._screening_open_removal_survival[-1] == 0.0):
            values = np.concatenate((values, values[-1:]), axis=0)
        elif values.shape[0] != target_rows:
            raise ValueError("srv_screening_unit and srv_rem must use the same normalized time grid")
        if np.any((values == 0.0) & (self._screening_open_removal_survival > 0.0)):
            raise ValueError("srv_screening_unit must remain positive wherever srv_rem is positive")
        return values.copy()

    def _validated_screening_rates(self, screening_rates) -> NDArray[np.float64]:
        """Return the four finite screening decision variables in [0, 1]."""
        rates = np.asarray(screening_rates, dtype=float)
        expected_shape = (len(SCREENING_GROUP_LABELS),)
        if rates.shape != expected_shape or np.any(~np.isfinite(rates)) or np.any((rates < 0.0) | (rates > 1.0)):
            raise ValueError("screening_rates must be a finite four-variable vector in [0, 1]")
        return rates.copy()

    def _screening_survival_for(self, screening_rates: NDArray[np.float64]) -> NDArray[np.float64]:
        unit_survival = self._screening_unit_survival
        rates_by_age = screening_rates[SCREENING_GROUP_INDEX]
        positive = unit_survival > 0.0
        result = np.ones_like(unit_survival)
        np.power(unit_survival, rates_by_age[None, :], out=result, where=positive)
        result[(~positive) & (rates_by_age[None, :] > 0.0)] = 0.0
        return result

    def _screening_dynamics_for(self, screening_rates) -> tuple[NDArray[np.float64], NDArray[np.float64], NDArray[np.float64], NDArray[np.float64]]:
        """Return rates, screening survival, removal survival, and kernel."""
        rates = self._validated_screening_rates(screening_rates)
        screening_survival = self._screening_survival_for(rates)
        removal_survival = self._screening_open_removal_survival * screening_survival
        kernel_rows = self._screening_open_infectiousness_kernel.shape[0]
        infectiousness_kernel = np.clip(self._screening_open_infectiousness_kernel * screening_survival[:kernel_rows], 0.0, 1.0)
        return rates, screening_survival, removal_survival, infectiousness_kernel

    @property
    def screening_rates(self) -> NDArray[np.float64]:
        """Return the four active screening decision variables."""
        return self._screening_rates.copy()

    @property
    def screening_group_labels(self) -> tuple[str, ...]:
        """Return the four screening decision-group labels."""
        return SCREENING_GROUP_LABELS

    @property
    def screening_group_index(self) -> NDArray[np.int64]:
        """Map each of the eight model age groups to a screening variable."""
        return SCREENING_GROUP_INDEX.copy()

    @property
    def screening_unit_survival(self) -> NDArray[np.float64]:
        """Return the configured unit-rate screening-survival profile."""
        return self._screening_unit_survival.copy()

    @property
    def screening_survival(self) -> NDArray[np.float64]:
        """Return the active undetected-and-not-isolated survival factors."""
        return self._screening_survival.copy()

    @property
    def screening_total(self) -> float:
        """Return the population-weighted mean screening rate."""
        return float(self.population_weights @ self._screening_rates[SCREENING_GROUP_INDEX])

    def effective_infectiousness_for_screening(self, screening_rates) -> NDArray[np.float64]:
        """Return screening-adjusted effective infectiousness without mutation.

        This is the intended path for a terminal-separated screening phase,
        whose infection-age memory must be supplied explicitly as zero.
        """
        _, _, _, kernel = self._screening_dynamics_for(screening_rates)
        with np.errstate(divide="ignore"):
            return -np.log1p(-kernel).sum(axis=0)

    def _apply_screening(self, screening_rates) -> None:
        rates, screening_survival, removal_survival, infectiousness_kernel = self._screening_dynamics_for(screening_rates)
        with np.errstate(divide="ignore"):
            effective_infectiousness = -np.log1p(-infectiousness_kernel).sum(axis=0)
        self._screening_rates = rates
        self._screening_survival = screening_survival
        self.removal_survival = removal_survival
        self.infectiousness_kernel = infectiousness_kernel
        self.effective_infectiousness = effective_infectiousness
        self._future_memory_terms = _future_memory_terms(removal_survival, infectiousness_kernel)

    def _restore_no_screening(self) -> None:
        self._screening_rates = np.zeros(len(SCREENING_GROUP_LABELS), dtype=float)
        self._screening_survival = np.ones_like(self._screening_open_removal_survival)
        self.removal_survival = self._screening_open_removal_survival.copy()
        self.infectiousness_kernel = self._screening_open_infectiousness_kernel.copy()
        self.effective_infectiousness = self._screening_open_effective_infectiousness.copy()
        self._future_memory_terms = self._screening_open_future_memory_terms.copy()


__all__ = ["SCREENING_GROUP_INDEX", "SCREENING_GROUP_LABELS", "SCREENING_MODEL_AGE_LABELS", "ScreeningMixin"]
