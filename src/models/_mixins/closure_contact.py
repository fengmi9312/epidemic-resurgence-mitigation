"""Double-sided closure controls for direct group contact matrices."""

from __future__ import annotations

import numpy as np
from numpy.typing import NDArray

from ...support.tensors import is_torch_tensor, require_torch

try:
    from scipy import sparse
except ImportError:
    sparse = None


class ContactClosureMixin:
    """Scale each contact pair by both groups' remaining activity."""

    def _setup_contact_closure(self) -> None:
        """Snapshot open contacts and initialize the all-open strategy."""
        self._contact_closure = np.zeros(self._n_groups, dtype=float)
        self._contact_closure_open_contacts = self._contacts.copy()

    def _normalize_contact_closure(self, closure, *, validate_bounds: bool = True) -> NDArray[np.float64]:
        """Coerce a contact-closure vector and optionally validate bounds."""
        arr = np.zeros(self._n_groups, dtype=float) if closure is None else np.asarray(closure, dtype=float)
        if arr.ndim != 1 or len(arr) != self._n_groups:
            raise ValueError("contact closure must be a 1D vector of length n_groups")
        if validate_bounds and np.any((arr < 0.0) | (arr > 1.0)):
            raise ValueError("all values in contact closure must lie in [0, 1]")
        return arr.copy()

    def _build_contact_contacts_from_closure(self, closure: NDArray[np.float64]):
        """Return ``diag(1-c) @ contacts @ diag(1-c)``."""
        activity = 1.0 - np.asarray(closure, dtype=float)
        baseline = self._contact_closure_open_contacts
        if sparse is not None and sparse.issparse(baseline):
            activity_matrix = sparse.diags(activity)
            return (activity_matrix @ baseline @ activity_matrix).tocsr()
        baseline_arr = np.asarray(baseline, dtype=float)
        return activity[:, None] * baseline_arr * activity[None, :]

    def _build_contact_totmat_from_contacts(self, contacts):
        """Apply the model's population and transmission-scale convention."""
        if sparse is not None and sparse.issparse(contacts):
            return (contacts.multiply(self._populations[None, :]) * float(self._k)).tocsr()
        return np.asarray(contacts, dtype=float) * self._populations[None, :] * float(self._k)

    def _build_contact_contacts_from_closure_torch(self, closure, *, device=None, dtype=None):
        """Torch double-sided contact scaling for automatic differentiation."""
        closure_t = self._to_torch_tensor(closure, device=device, dtype=dtype)
        baseline_t = self._to_torch_tensor(self._contact_closure_open_contacts, device=closure_t.device, dtype=closure_t.dtype)
        activity_t = 1.0 - closure_t
        return activity_t[:, None] * baseline_t * activity_t[None, :]

    def calc_param_from_contact_closure_strategy(self, closure, *, device=None, dtype=None, validate_bounds: bool = True):
        """Convert contact closure into explicit contacts and transmission."""
        if is_torch_tensor(closure):
            torch = require_torch()
            if closure.ndim != 1 or len(closure) != self._n_groups:
                raise ValueError("contact closure must be a 1D vector of length n_groups")
            if validate_bounds and torch.any((closure < 0.0) | (closure > 1.0)):
                raise ValueError("all values in contact closure must lie in [0, 1]")
            contacts = self._build_contact_contacts_from_closure_torch(closure, device=device, dtype=dtype)
            populations_t = self._to_torch_tensor(self._populations, device=contacts.device, dtype=contacts.dtype)
            k_t = self._to_torch_tensor(float(self._k), device=contacts.device, dtype=contacts.dtype)
            return {"contacts": contacts, "totmat": contacts * populations_t[None, :] * k_t}
        closure_arr = self._normalize_contact_closure(closure, validate_bounds=validate_bounds)
        contacts = self._build_contact_contacts_from_closure(closure_arr)
        return {"contacts": contacts, "totmat": self._build_contact_totmat_from_contacts(contacts)}

    def set_contact_closure(self, closure: NDArray[np.float64]) -> None:
        """Apply contact closure to the live model state."""
        closure_arr = self._normalize_contact_closure(closure)
        self._contact_closure = closure_arr
        self._contacts = self._build_contact_contacts_from_closure(closure_arr)
        self._totmat = self._build_contact_totmat_from_contacts(self._contacts)
        self._j[self._current_step] = self._calc_inf()

    def clear_contact_closure(self) -> None:
        """Restore the all-open contact matrix."""
        self.set_contact_closure(np.zeros(self._n_groups, dtype=float))
