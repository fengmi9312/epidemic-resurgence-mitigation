"""Validated age, population, and setting-specific contact inputs."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from typing import Any

import numpy as np
from numpy.typing import NDArray


CLOSURE_SETTINGS = ("home", "school", "work", "other")


def _population_data(counts) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    counts = np.asarray(counts, dtype=float)
    if counts.ndim != 1 or counts.size == 0:
        raise ValueError("population_counts must be a non-empty 1D array")
    if np.any(~np.isfinite(counts)) or np.any(counts <= 0.0):
        raise ValueError("population_counts must contain finite strictly positive values")
    return counts.copy(), counts / float(counts.sum())


def _age_labels(labels: Sequence[Any], n_groups: int) -> tuple[str, ...]:
    labels = tuple(str(label).strip() for label in labels)
    if len(labels) != n_groups or any(not label for label in labels):
        raise ValueError("age_labels must contain one non-empty label per age group")
    if len(set(labels)) != len(labels):
        raise ValueError("age_labels must be unique")
    return labels


def _contact_rate_stack(contact_rates, n_groups: int) -> NDArray[np.float64]:
    if isinstance(contact_rates, Mapping):
        if set(contact_rates) != set(CLOSURE_SETTINGS):
            raise ValueError(f"contact_rates_by_setting must contain exactly {CLOSURE_SETTINGS}")
        contact_rates = np.stack([contact_rates[name] for name in CLOSURE_SETTINGS])
    contact_rates = np.asarray(contact_rates, dtype=float)
    expected = (len(CLOSURE_SETTINGS), n_groups, n_groups)
    if contact_rates.shape != expected:
        raise ValueError(f"contact_rates_by_setting must have shape {expected}")
    if np.any(~np.isfinite(contact_rates)) or np.any(contact_rates < 0.0):
        raise ValueError("contact_rates_by_setting must contain finite non-negative values")
    if float(contact_rates.sum()) <= 0.0:
        raise ValueError("contact_rates_by_setting must have a positive total")
    return contact_rates.copy()


class AgeRegionContactsMixin:
    """Own the model's age metadata and Prem-style contact-rate matrices."""

    def _setup_age_region_contacts(self, *, contact_rates_by_setting, population_counts, age_labels, region_name: str, setting_names: Sequence[str]) -> None:
        if tuple(setting_names) != CLOSURE_SETTINGS:
            raise ValueError(f"setting_names must be exactly {CLOSURE_SETTINGS}")
        region_name = str(region_name).strip()
        if not region_name:
            raise ValueError("region_name must be a non-empty string")

        self.population_counts, self.population_weights = _population_data(population_counts)
        self.n_groups = int(self.population_counts.size)
        self.age_labels = _age_labels(age_labels, self.n_groups)
        self.region_name = region_name
        self.setting_names = CLOSURE_SETTINGS
        self.contact_rates_by_setting = _contact_rate_stack(contact_rates_by_setting, self.n_groups)


__all__ = ["AgeRegionContactsMixin", "CLOSURE_SETTINGS"]
