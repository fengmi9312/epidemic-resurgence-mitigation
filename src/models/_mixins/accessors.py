"""Convenience accessors for the current and historical model state."""

from __future__ import annotations

from typing import Any

import numpy as np
from numpy.typing import NDArray


class AccessorsMixin:
    """Expose private state arrays through a compact read-only style API."""

    def get_attr(self, name: str) -> Any:
        """Return an internal attribute by its public state name."""
        return getattr(self, f"_{name}")

    def get_dist(self, name: str) -> NDArray[np.float64]:
        """Return the current group-level distribution for a state variable."""
        return self.get_attr(name)[self._current_step]

    def get_dist_t(self, name: str) -> NDArray[np.float64]:
        """Return the time history of a group-level state variable so far."""
        return self.get_attr(name)[: self._current_step + 1]

    def get_val(self, name: str) -> np.float64:
        """Return the current population-weighted scalar value for a state."""
        return self.get_dist(name) @ self._populations

    def get_val_t(self, name: str) -> NDArray[np.float64]:
        """Return the population-weighted scalar time series for a state."""
        return self.get_dist_t(name) @ self._populations
