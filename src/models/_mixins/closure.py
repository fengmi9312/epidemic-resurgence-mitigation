"""Four-setting closure control for an age-region contact model."""

from __future__ import annotations

import numpy as np
from numpy.typing import NDArray


class AgeRegionClosureMixin:
    """Scale setting matrices supplied by ``AgeRegionContactsMixin``."""

    def _setup_age_region_closure(self, *, k: float) -> None:
        if not np.isfinite(k) or float(k) < 0.0:
            raise ValueError("k must be finite and non-negative")
        self.transmission_scale = float(k)
        self._apply_closure(np.zeros(len(self.setting_names), dtype=float))

    def _validated_closure(self, closure) -> NDArray[np.float64]:
        size = len(self.setting_names)
        values = np.zeros(size, dtype=float) if closure is None else np.asarray(closure, dtype=float)
        if values.shape != (size,) or np.any(~np.isfinite(values)) or np.any((values < 0.0) | (values > 1.0)):
            raise ValueError(f"closure must be a finite vector of length {size} in [0, 1]")
        return values.copy()

    @property
    def closure(self) -> NDArray[np.float64]:
        return self._closure.copy()

    @property
    def contact_rates(self) -> NDArray[np.float64]:
        """Return the active per-person contact-rate matrix."""
        return self._contact_rates.copy()

    @property
    def transmission_matrix(self) -> NDArray[np.float64]:
        return self._transmission_matrix.copy()

    def contact_rates_for(self, closure) -> NDArray[np.float64]:
        """Return the contact-rate matrix under one closure policy."""
        activity = 1.0 - self._validated_closure(closure)
        return np.sum(activity[:, None, None] * self.contact_rates_by_setting, axis=0)

    def transmission_matrix_for(self, closure) -> NDArray[np.float64]:
        """Return the transmission matrix under one closure policy."""
        return self.transmission_scale * self.contact_rates_for(closure)

    def _apply_closure(self, closure) -> None:
        """Update closure-dependent matrices without advancing the epidemic."""
        self._closure = self._validated_closure(closure)
        self._contact_rates = self.contact_rates_for(self._closure)
        self._transmission_matrix = self.transmission_scale * self._contact_rates


__all__ = ["AgeRegionClosureMixin"]
