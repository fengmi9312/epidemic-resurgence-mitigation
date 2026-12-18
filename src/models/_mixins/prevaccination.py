"""Pre-vaccination state transformation for an age-structured model."""

from __future__ import annotations

import numpy as np
from numpy.typing import NDArray

from ...prevaccination.calculations import _group_vector, susceptible_after_prevaccination


class PrevaccinationMixin:
    """Preview and record efficacy-weighted vaccination of susceptible people."""

    def _setup_prevaccination(self) -> None:
        self._prevaccination_coverage = np.zeros(self.n_groups, dtype=float)
        self._vaccine_efficacy = np.zeros(self.n_groups, dtype=float)
        self._effective_immunization = np.zeros(self.n_groups, dtype=float)
        self._prevaccination_applied = False

    @property
    def prevaccination_coverage(self) -> NDArray[np.float64]:
        """Return the applied coverage by age group."""
        return self._prevaccination_coverage.copy()

    @property
    def vaccine_efficacy(self) -> NDArray[np.float64]:
        """Return the efficacy used by the applied allocation."""
        return self._vaccine_efficacy.copy()

    @property
    def effective_immunization(self) -> NDArray[np.float64]:
        """Return cumulative susceptible mass protected by vaccination."""
        return self._effective_immunization.copy()

    @property
    def epidemic_total(self) -> NDArray[np.float64]:
        """Return population mass still participating in epidemic dynamics."""
        return 1.0 - self._effective_immunization

    def preview_prevaccination(self, coverage, efficacy, *, susceptible=None) -> NDArray[np.float64]:
        """Return the susceptible state after an allocation without applying it."""
        baseline = np.asarray(self.susceptible if susceptible is None else susceptible, dtype=float)
        if baseline.ndim == 0:
            baseline = baseline.reshape(1)
        if baseline.shape != (self.n_groups,):
            raise ValueError(f"susceptible must be a vector of length {self.n_groups}")
        return susceptible_after_prevaccination(baseline, coverage, efficacy)

    def _record_prevaccination(self, coverage, efficacy, effective_reduction) -> None:
        self._prevaccination_coverage = _group_vector(coverage, self.n_groups, name="coverage")
        self._vaccine_efficacy = _group_vector(efficacy, self.n_groups, name="efficacy")
        self._effective_immunization += np.asarray(effective_reduction, dtype=float)
        self._prevaccination_applied = True


__all__ = ["PrevaccinationMixin"]
