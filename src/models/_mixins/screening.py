"""Continuous group-specific screening and effective-isolation controls."""

from __future__ import annotations

import numpy as np
from numpy.typing import NDArray

from ...epidemiology.survival import validate_survival
from ...support.tensors import is_torch_tensor, require_torch
from .core import _future_memory_log_terms


class ScreeningMixin:
    """Apply continuous screening-and-isolation rates to infection-age survival."""

    def _setup_screening(self, srv_screening_unit, screening_rates=None) -> None:
        """Snapshot the unscreened kernel and initialize one screening strategy.

        ``srv_screening_unit`` is the probability of remaining undetected and
        not effectively isolated under one unit of screening intensity. A
        group rate ``nu`` therefore produces ``srv_screening_unit ** nu``.
        """
        required = ("_n_groups", "_populations", "_haz_inf", "_srv_rem", "_haz_cum", "_lambda_eff", "_lambda_arr", "_current_step")
        missing = [name for name in required if not hasattr(self, name)]
        if missing:
            raise RuntimeError(f"screening requires initialized core dynamics; missing: {', '.join(missing)}")

        self._screening_open_haz_inf = np.asarray(self._haz_inf, dtype=float).copy()
        self._screening_open_srv_rem = np.asarray(self._srv_rem, dtype=float).copy()
        self._screening_open_haz_cum = np.asarray(self._haz_cum, dtype=float).copy()
        self._screening_open_lambda_eff = np.asarray(self._lambda_eff, dtype=float).copy()
        self._screening_open_lambda_arr = np.asarray(self._lambda_arr, dtype=float).copy()
        self._srv_screening_unit = self._normalize_unit_screening_survival(srv_screening_unit)
        self._restore_no_screening_state()
        if screening_rates is not None:
            self.set_screening_rates(screening_rates)

    def _normalize_unit_screening_survival(self, srv_screening_unit) -> NDArray[np.float64]:
        """Return validated unit-intensity survival on the removal-time grid."""
        array = validate_survival(srv_screening_unit, name="srv_screening_unit", atol=0.0)
        if array.ndim == 1:
            normalized = np.repeat(array[:, None], self._n_groups, axis=1)
        elif array.shape[1] == 1:
            normalized = np.repeat(array, self._n_groups, axis=1)
        elif array.shape[1] == self._n_groups:
            normalized = array.copy()
        else:
            raise ValueError("srv_screening_unit must have one shared column or exactly n_groups columns")

        target_rows = self._screening_open_srv_rem.shape[0]
        if normalized.shape[0] == target_rows - 1 and np.all(self._screening_open_srv_rem[-1] == 0.0):
            normalized = np.concatenate([normalized, normalized[-1:]], axis=0)
        elif normalized.shape[0] != target_rows:
            raise ValueError("srv_screening_unit and srv_rem must use the same normalized time grid")
        if np.any((normalized == 0.0) & (self._screening_open_srv_rem > 0.0)):
            raise ValueError("srv_screening_unit must remain positive wherever srv_rem is positive")
        return normalized

    def _normalize_screening_rates(self, screening_rates) -> NDArray[np.float64]:
        """Return one finite non-negative continuous screening rate per group."""
        array = np.asarray(screening_rates, dtype=float)
        if array.ndim != 1 or array.size != self._n_groups:
            raise ValueError("screening_rates must be a 1D vector of length n_groups")
        if np.any(~np.isfinite(array)) or np.any(array < 0.0):
            raise ValueError("screening_rates must contain finite non-negative values")
        return array.copy()

    def _screening_parameters_numpy(self, screening_rates: NDArray[np.float64]) -> dict[str, NDArray[np.float64] | float]:
        """Build effective survival and infectiousness from a NumPy rate vector."""
        positive = self._srv_screening_unit > 0.0
        screening_survival = np.ones_like(self._srv_screening_unit, dtype=float)
        np.power(self._srv_screening_unit, screening_rates[None, :], out=screening_survival, where=positive)
        screening_survival[(~positive) & (screening_rates[None, :] > 0.0)] = 0.0
        effective_removal_survival = self._screening_open_srv_rem * screening_survival
        length = min(self._screening_open_haz_inf.shape[0], effective_removal_survival.shape[0])
        infectiousness_kernel = np.clip(self._screening_open_haz_inf[:length] * effective_removal_survival[:length], 0.0, 1.0)
        with np.errstate(divide="ignore"):
            effective_infectiousness = -np.log1p(-infectiousness_kernel).sum(axis=0)
        capacity = float(self._populations @ screening_rates)
        return {
            "screening_rates": screening_rates.copy(),
            "screening_capacity_per_capita": capacity,
            "srv_screening": screening_survival,
            "srv_rem": effective_removal_survival,
            "haz_cum": infectiousness_kernel,
            "lambda_eff": effective_infectiousness,
        }

    def _screening_parameters_torch(self, screening_rates, *, device=None, dtype=None):
        """Build differentiable effective survival and infectiousness tensors."""
        torch = require_torch()
        device, dtype = self._resolve_torch_device_dtype(screening_rates, device=device, dtype=dtype)
        rates = self._to_torch_tensor(screening_rates, device=device, dtype=dtype)
        if not torch.is_floating_point(rates):
            raise ValueError("screening_rates and the requested dtype must be floating-point")
        unit_survival = self._to_torch_tensor(self._srv_screening_unit, device=rates.device, dtype=rates.dtype)
        open_removal = self._to_torch_tensor(self._screening_open_srv_rem, device=rates.device, dtype=rates.dtype)
        open_infection_hazard = self._to_torch_tensor(self._screening_open_haz_inf, device=rates.device, dtype=rates.dtype)
        positive = unit_survival > 0.0
        safe_survival = torch.where(positive, unit_survival, torch.ones_like(unit_survival))
        screening_survival = torch.pow(safe_survival, rates[None, :])
        screening_survival = torch.where((~positive) & (rates[None, :] > 0.0), torch.zeros_like(screening_survival), screening_survival)
        effective_removal_survival = open_removal * screening_survival
        length = min(open_infection_hazard.shape[0], effective_removal_survival.shape[0])
        infectiousness_kernel = torch.clamp(open_infection_hazard[:length] * effective_removal_survival[:length], min=0.0, max=1.0)
        effective_infectiousness = -torch.log1p(-infectiousness_kernel).sum(dim=0)
        populations = self._to_torch_tensor(self._populations, device=rates.device, dtype=rates.dtype)
        return {
            "screening_rates": rates,
            "screening_capacity_per_capita": populations @ rates,
            "srv_screening": screening_survival,
            "srv_rem": effective_removal_survival,
            "haz_cum": infectiousness_kernel,
            "lambda_eff": effective_infectiousness,
        }

    def calc_effective_infectiousness_from_screening(self, screening_rates, *, device=None, dtype=None):
        """Return the exact screening-adjusted ``lambda_eff`` without mutation.

        This is the fast terminal-state path. It evaluates

        ``-sum_tau log(1 - open_haz_cum[tau, i] * unit_survival[tau, i] ** nu_i)``

        directly and deliberately does not construct ``lambda_arr``. The
        latter is needed only for a live infection-age history, whereas a
        fresh or terminal-separated final-state phase has zero memory.
        """
        if is_torch_tensor(screening_rates):
            torch = require_torch()
            if screening_rates.ndim != 1 or screening_rates.numel() != self._n_groups:
                raise ValueError("screening_rates must be a 1D vector of length n_groups")
            if not torch.is_floating_point(screening_rates):
                raise ValueError("screening_rates must be a floating-point tensor")
            if not torch.all(torch.isfinite(screening_rates)) or torch.any(screening_rates < 0.0):
                raise ValueError("screening_rates must contain finite non-negative values")
            device, dtype = self._resolve_torch_device_dtype(screening_rates, device=device, dtype=dtype)
            rates = self._to_torch_tensor(screening_rates, device=device, dtype=dtype)
            if not torch.is_floating_point(rates):
                raise ValueError("screening_rates and the requested dtype must be floating-point")
            open_kernel = self._to_torch_tensor(self._screening_open_haz_cum, device=rates.device, dtype=rates.dtype)
            unit_survival = self._to_torch_tensor(self._srv_screening_unit[:open_kernel.shape[0]], device=rates.device, dtype=rates.dtype)
            safe_unit_survival = torch.where(unit_survival > 0.0, unit_survival, torch.ones_like(unit_survival))
            kernel = torch.clamp(open_kernel * torch.pow(safe_unit_survival, rates[None, :]), min=0.0, max=1.0)
            return -torch.log1p(-kernel).sum(dim=0)

        rates = self._normalize_screening_rates(screening_rates)
        open_kernel = self._screening_open_haz_cum
        unit_survival = self._srv_screening_unit[:open_kernel.shape[0]]
        safe_unit_survival = np.where(unit_survival > 0.0, unit_survival, 1.0)
        kernel = np.clip(open_kernel * np.power(safe_unit_survival, rates[None, :]), 0.0, 1.0)
        with np.errstate(divide="ignore"):
            return -np.log1p(-kernel).sum(axis=0)

    def calc_param_from_screening_strategy(self, screening_rates, *, device=None, dtype=None):
        """Map continuous group screening rates to phase infectiousness inputs.

        The returned capacity is diagnostic only. A resource constraint such as
        ``populations @ screening_rates == capacity`` belongs to the external
        optimization problem rather than this stateful model.
        """
        if is_torch_tensor(screening_rates):
            torch = require_torch()
            if screening_rates.ndim != 1 or screening_rates.numel() != self._n_groups:
                raise ValueError("screening_rates must be a 1D vector of length n_groups")
            if not torch.is_floating_point(screening_rates):
                raise ValueError("screening_rates must be a floating-point tensor")
            if not torch.all(torch.isfinite(screening_rates)) or torch.any(screening_rates < 0.0):
                raise ValueError("screening_rates must contain finite non-negative values")
            return self._screening_parameters_torch(screening_rates, device=device, dtype=dtype)
        return self._screening_parameters_numpy(self._normalize_screening_rates(screening_rates))

    def _require_initial_screening_state(self) -> None:
        """Reject retrospective kernel changes after live simulation has begun."""
        if self._current_step != 0:
            raise RuntimeError("live screening rates can only be changed before the first simulation step")

    def set_screening_rates(self, screening_rates) -> None:
        """Apply continuous screening rates before advancing the live model."""
        self._require_initial_screening_state()
        rates = self._normalize_screening_rates(screening_rates)
        parameters = self._screening_parameters_numpy(rates)
        self._screening_rates = rates
        self._srv_screening = np.asarray(parameters["srv_screening"], dtype=float)
        self._srv_rem = np.asarray(parameters["srv_rem"], dtype=float)
        self._haz_cum = np.asarray(parameters["haz_cum"], dtype=float)
        self._lambda_eff = np.asarray(parameters["lambda_eff"], dtype=float)
        self._lambda_arr = _future_memory_log_terms(self._srv_rem, self._haz_cum)
        self._j[self._current_step] = self._calc_inf()

    def _restore_no_screening_state(self) -> None:
        """Restore the exact unscreened snapshots without cumulative scaling."""
        self._screening_rates = np.zeros(self._n_groups, dtype=float)
        self._srv_screening = np.ones_like(self._screening_open_srv_rem, dtype=float)
        self._srv_rem = self._screening_open_srv_rem.copy()
        self._haz_cum = self._screening_open_haz_cum.copy()
        self._lambda_eff = self._screening_open_lambda_eff.copy()
        self._lambda_arr = self._screening_open_lambda_arr.copy()
        self._j[self._current_step] = self._calc_inf()

    def clear_screening(self) -> None:
        """Restore the unscreened survival and infectiousness kernel."""
        self._require_initial_screening_state()
        self._restore_no_screening_state()


__all__ = ["ScreeningMixin"]
