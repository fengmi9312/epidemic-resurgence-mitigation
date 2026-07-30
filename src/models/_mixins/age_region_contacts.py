"""Age-structured, setting-specific contact preparation for one region."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from typing import Any

import numpy as np
from numpy.typing import NDArray


AGE_REGION_SETTINGS = ("home", "school", "work", "other")
STATE_KEY = "_age_region_contacts_state"


def _normalize_setting_names(value: Sequence[str] | None) -> tuple[str, ...]:
    """Return the fixed setting order used by the four-dimensional control."""
    names = AGE_REGION_SETTINGS if value is None else tuple(str(item).strip() for item in value)
    if names != AGE_REGION_SETTINGS:
        raise ValueError(f"setting_names must be exactly {AGE_REGION_SETTINGS}")
    return names


def _normalize_age_labels(value: Sequence[Any], *, n_groups: int) -> tuple[str, ...]:
    """Validate age labels without assigning epidemiological meaning to them."""
    labels = tuple(str(item).strip() for item in value)
    if len(labels) != n_groups or any(not label for label in labels):
        raise ValueError("age_labels must contain one non-empty label per age group")
    if len(set(labels)) != len(labels):
        raise ValueError("age_labels must be unique")
    return labels


def _normalize_contact_rates(value: Any, *, setting_names: tuple[str, ...], n_groups: int) -> NDArray[np.float64]:
    """Coerce a mapping or array to ``(setting, target_age, source_age)``."""
    if isinstance(value, Mapping):
        missing = [name for name in setting_names if name not in value]
        extra = [str(name) for name in value if name not in setting_names]
        if missing or extra:
            raise ValueError(f"contact_rates_by_setting must have exactly {setting_names}; missing={missing}, extra={extra}")
        arrays = [np.asarray(value[name], dtype=float) for name in setting_names]
        contact_rates = np.stack(arrays, axis=0)
    else:
        contact_rates = np.asarray(value, dtype=float)
    expected_shape = (len(setting_names), n_groups, n_groups)
    if contact_rates.shape != expected_shape:
        raise ValueError(f"contact_rates_by_setting must have shape {expected_shape}")
    if np.any(~np.isfinite(contact_rates)) or np.any(contact_rates < 0.0):
        raise ValueError("contact_rates_by_setting must contain finite non-negative values")
    if float(contact_rates.sum()) <= 0.0:
        raise ValueError("contact_rates_by_setting must have a positive total")
    return contact_rates.copy()


class AgeRegionContactsMixin:
    """Prepare Prem-style per-person age contact rates for one region.

    A published rate matrix ``M`` already includes the source population
    structure.  The legacy core expects a kernel ``K`` and later multiplies
    its columns by population weights, so this mixin supplies ``K_ij=M_ij/p_j``.
    Consequently the core transmission matrix is exactly ``k*M``.
    """

    @staticmethod
    def _prepare_age_region_state(config: dict[str, Any]) -> dict[str, Any]:
        """Validate inputs and populate the generic core configuration."""
        if STATE_KEY in config:
            return config[STATE_KEY]

        population_counts = np.asarray(config.get("population_counts"), dtype=float)
        if population_counts.ndim != 1 or population_counts.size == 0:
            raise ValueError("population_counts must be a non-empty 1D array")
        if np.any(~np.isfinite(population_counts)) or np.any(population_counts <= 0.0):
            raise ValueError("population_counts must contain finite strictly positive values")
        n_groups = population_counts.size
        total_population = float(population_counts.sum())
        populations = population_counts / total_population

        setting_names = _normalize_setting_names(config.get("setting_names"))
        contact_rates_by_setting = _normalize_contact_rates(config.get("contact_rates_by_setting"), setting_names=setting_names, n_groups=n_groups)
        contact_rates = contact_rates_by_setting.sum(axis=0)
        contacts = contact_rates / populations[None, :]

        age_labels = _normalize_age_labels(config.get("age_labels"), n_groups=n_groups)
        region_name = str(config.get("region_name", "")).strip()
        if not region_name:
            raise ValueError("region_name must be a non-empty string")

        state = {
            "population_counts": population_counts,
            "populations": populations,
            "setting_names": setting_names,
            "contact_rates_by_setting": contact_rates_by_setting,
            "contact_rates": contact_rates,
            "contacts": contacts,
            "age_labels": age_labels,
            "region_name": region_name,
        }
        config[STATE_KEY] = state
        config["populations"] = populations
        config["contacts"] = contacts
        return state

    def _setup_age_region_contacts(self, config: dict[str, Any]) -> None:
        """Attach validated age-contact metadata and prepare core inputs."""
        state = self._prepare_age_region_state(config)
        self._population_counts = np.asarray(state["population_counts"], dtype=float).copy()
        self._setting_names = tuple(state["setting_names"])
        self._contact_rates_by_setting = np.asarray(state["contact_rates_by_setting"], dtype=float).copy()
        self._contact_rates = np.asarray(state["contact_rates"], dtype=float).copy()
        self._age_labels = tuple(state["age_labels"])
        self._region_name = str(state["region_name"])


__all__ = ["AGE_REGION_SETTINGS", "AgeRegionContactsMixin"]
