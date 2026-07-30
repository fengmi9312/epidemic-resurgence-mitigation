"""Closure controls for residence-derived activity-location contacts."""

from __future__ import annotations

import numpy as np
from numpy.typing import NDArray

from ...support.tensors import is_torch_tensor, require_torch


class ResidenceClosureMixin:
    """Reduce activity-location effective density before rebuilding contacts."""

    def _setup_residence_closure(self) -> None:
        """Validate residence inputs and initialize the all-open strategy."""
        self._require_residence_closure_state()
        self._residence_closure = np.zeros(self._n_groups, dtype=float)

    def _require_residence_closure_state(self) -> None:
        """Ensure residence-closure calculations have their required inputs."""
        missing = [name for name in ("_residence", "_normalized_effective_density", "_populations") if not hasattr(self, name)]
        if missing:
            raise RuntimeError(f"residence closure requires residence-based inputs; missing: {', '.join(missing)}")

    def _normalize_residence_closure(self, closure, *, validate_bounds: bool = True) -> NDArray[np.float64]:
        """Coerce a residence-closure vector and optionally validate bounds."""
        arr = np.zeros(self._n_groups, dtype=float) if closure is None else np.asarray(closure, dtype=float)
        if arr.ndim != 1 or len(arr) != self._n_groups:
            raise ValueError("residence closure must be a 1D vector of length n_groups")
        if validate_bounds and np.any((arr < 0.0) | (arr > 1.0)):
            raise ValueError("all values in residence closure must lie in [0, 1]")
        return arr.copy()

    def _build_residence_contacts_from_closure(self, closure: NDArray[np.float64]) -> NDArray[np.float64]:
        """Build contacts after reducing activity-location effective density."""
        self._require_residence_closure_state()
        adjusted_density = (1.0 - np.asarray(closure, dtype=float)) * self._normalized_effective_density
        return self._residence.T @ (adjusted_density[:, None] * self._residence)

    def _build_residence_totmat_from_closure(self, closure: NDArray[np.float64]) -> NDArray[np.float64]:
        """Build the transmission matrix implied by residence closure."""
        contacts = self._build_residence_contacts_from_closure(closure)
        return contacts * self._populations[None, :] * float(self._k)

    def _build_residence_contacts_from_closure_torch(self, closure, *, device=None, dtype=None):
        """Torch residence-contact construction for automatic differentiation."""
        self._require_residence_closure_state()
        closure_t = self._to_torch_tensor(closure, device=device, dtype=dtype)
        residence_t = self._to_torch_tensor(self._residence, device=closure_t.device, dtype=closure_t.dtype)
        density_t = self._to_torch_tensor(self._normalized_effective_density, device=closure_t.device, dtype=closure_t.dtype)
        adjusted_density_t = (1.0 - closure_t) * density_t
        return residence_t.transpose(0, 1) @ (adjusted_density_t[:, None] * residence_t)

    def _build_residence_totmat_from_closure_torch(self, closure, *, device=None, dtype=None):
        """Torch residence-transmission construction for autodiff."""
        contacts_t = self._build_residence_contacts_from_closure_torch(closure, device=device, dtype=dtype)
        populations_t = self._to_torch_tensor(self._populations, device=contacts_t.device, dtype=contacts_t.dtype)
        k_t = self._to_torch_tensor(float(self._k), device=contacts_t.device, dtype=contacts_t.dtype)
        return contacts_t * populations_t[None, :] * k_t

    def calc_param_from_residence_closure_strategy(self, closure, *, device=None, dtype=None, validate_bounds: bool = True):
        """Convert residence closure into explicit contacts and transmission."""
        self._require_residence_closure_state()
        if is_torch_tensor(closure):
            torch = require_torch()
            if closure.ndim != 1 or len(closure) != self._n_groups:
                raise ValueError("residence closure must be a 1D vector of length n_groups")
            if validate_bounds and torch.any((closure < 0.0) | (closure > 1.0)):
                raise ValueError("all values in residence closure must lie in [0, 1]")
            contacts = self._build_residence_contacts_from_closure_torch(closure, device=device, dtype=dtype)
            populations_t = self._to_torch_tensor(self._populations, device=contacts.device, dtype=contacts.dtype)
            k_t = self._to_torch_tensor(float(self._k), device=contacts.device, dtype=contacts.dtype)
            return {"contacts": contacts, "totmat": contacts * populations_t[None, :] * k_t}
        closure_arr = self._normalize_residence_closure(closure, validate_bounds=validate_bounds)
        contacts = self._build_residence_contacts_from_closure(closure_arr)
        return {"contacts": contacts, "totmat": contacts * self._populations[None, :] * float(self._k)}

    def set_residence_closure(self, closure: NDArray[np.float64]) -> None:
        """Apply residence closure to the live model state."""
        closure_arr = self._normalize_residence_closure(closure)
        self._residence_closure = closure_arr
        self._contacts = self._build_residence_contacts_from_closure(closure_arr)
        self._totmat = self._contacts * self._populations[None, :] * float(self._k)
        self._j[self._current_step] = self._calc_inf()

    def clear_residence_closure(self) -> None:
        """Restore the all-open residence-derived contacts."""
        self.set_residence_closure(np.zeros(self._n_groups, dtype=float))
