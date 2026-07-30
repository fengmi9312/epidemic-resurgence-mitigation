"""Four-setting closure for age-structured regional contact rates."""

from __future__ import annotations

import numpy as np
from numpy.typing import NDArray

from ...support.tensors import is_torch_tensor, require_torch


class AgeRegionClosureMixin:
    """Scale home, school, work, and other contact-rate matrices independently."""

    def _setup_age_region_closure(self) -> None:
        """Initialize the all-open four-setting strategy."""
        self._require_age_region_closure_state()
        self._age_region_closure = np.zeros(len(self._setting_names), dtype=float)

    def _require_age_region_closure_state(self) -> None:
        """Ensure age-setting inputs required by the strategy are present."""
        missing = [name for name in ("_contact_rates_by_setting", "_setting_names", "_populations", "_k") if not hasattr(self, name)]
        if missing:
            raise RuntimeError(f"age-region closure requires age-region contact inputs; missing: {', '.join(missing)}")

    def _normalize_age_region_closure(self, closure, *, validate_bounds: bool = True) -> NDArray[np.float64]:
        """Return one validated closure value for each of the four settings."""
        size = len(self._setting_names)
        array = np.zeros(size, dtype=float) if closure is None else np.asarray(closure, dtype=float)
        if array.ndim != 1 or array.size != size:
            raise ValueError(f"age-region closure must be a 1D vector of length {size}")
        if np.any(~np.isfinite(array)):
            raise ValueError("age-region closure must contain finite values")
        if validate_bounds and np.any((array < 0.0) | (array > 1.0)):
            raise ValueError("all age-region closure values must lie in [0, 1]")
        return array.copy()

    def _build_age_region_contact_rates_from_closure(self, closure: NDArray[np.float64]) -> NDArray[np.float64]:
        """Return ``sum_s (1-c_s) M_s`` in fixed setting order."""
        activity = 1.0 - np.asarray(closure, dtype=float)
        return np.sum(activity[:, None, None] * self._contact_rates_by_setting, axis=0)

    def _build_age_region_contact_rates_from_closure_torch(self, closure, *, device=None, dtype=None):
        """Torch implementation of the four-setting contact transformation."""
        closure_t = self._to_torch_tensor(closure, device=device, dtype=dtype)
        setting_rates_t = self._to_torch_tensor(self._contact_rates_by_setting, device=closure_t.device, dtype=closure_t.dtype)
        return ((1.0 - closure_t)[:, None, None] * setting_rates_t).sum(dim=0)

    def calc_param_from_age_region_closure_strategy(self, closure, *, device=None, dtype=None, validate_bounds: bool = True):
        """Convert a four-setting closure into rates, legacy kernel, and transmission."""
        self._require_age_region_closure_state()
        if is_torch_tensor(closure):
            torch = require_torch()
            if closure.ndim != 1 or closure.numel() != len(self._setting_names):
                raise ValueError(f"age-region closure must be a 1D vector of length {len(self._setting_names)}")
            if not torch.all(torch.isfinite(closure)):
                raise ValueError("age-region closure must contain finite values")
            if validate_bounds and torch.any((closure < 0.0) | (closure > 1.0)):
                raise ValueError("all age-region closure values must lie in [0, 1]")
            contact_rates = self._build_age_region_contact_rates_from_closure_torch(closure, device=device, dtype=dtype)
            populations_t = self._to_torch_tensor(self._populations, device=contact_rates.device, dtype=contact_rates.dtype)
            k_t = self._to_torch_tensor(float(self._k), device=contact_rates.device, dtype=contact_rates.dtype)
            contacts = contact_rates / populations_t[None, :]
            return {"contact_rates": contact_rates, "contacts": contacts, "totmat": k_t * contact_rates}

        closure_array = self._normalize_age_region_closure(closure, validate_bounds=validate_bounds)
        contact_rates = self._build_age_region_contact_rates_from_closure(closure_array)
        contacts = contact_rates / self._populations[None, :]
        return {"contact_rates": contact_rates, "contacts": contacts, "totmat": float(self._k) * contact_rates}

    def set_age_region_closure(self, closure: NDArray[np.float64]) -> None:
        """Apply a selected four-setting closure to the live model."""
        closure_array = self._normalize_age_region_closure(closure)
        parameters = self.calc_param_from_age_region_closure_strategy(closure_array)
        self._age_region_closure = closure_array
        self._contact_rates = parameters["contact_rates"]
        self._contacts = parameters["contacts"]
        self._totmat = parameters["totmat"]
        self._j[self._current_step] = self._calc_inf()

    def clear_age_region_closure(self) -> None:
        """Restore all four setting-specific contact matrices."""
        self.set_age_region_closure(np.zeros(len(self._setting_names), dtype=float))


__all__ = ["AgeRegionClosureMixin"]
