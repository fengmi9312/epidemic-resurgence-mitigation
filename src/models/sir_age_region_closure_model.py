"""Age-structured SIR model with four setting-specific closure controls."""

from __future__ import annotations

from collections.abc import Sequence
from typing import Any

import numpy as np
from numpy.typing import NDArray

from ._mixins import AGE_REGION_SETTINGS, AccessorsMixin, AgeRegionClosureMixin, AgeRegionContactsMixin, CoreMixin, HelpersMixin


class nm_sir_age_region_closure(AgeRegionContactsMixin, HelpersMixin, CoreMixin, AccessorsMixin, AgeRegionClosureMixin):
    """SIR model for age groups within one region and four contact settings."""

    def __init__(
        self,
        i0: float | NDArray[np.float64],
        contact_rates_by_setting: Any,
        population_counts: NDArray[np.float64],
        age_labels: Sequence[Any],
        region_name: str,
        k: float,
        srv_inf: NDArray[np.float64],
        srv_rem: NDArray[np.float64],
        setting_names: Sequence[str] = AGE_REGION_SETTINGS,
        chunk_size: int = 1000,
    ) -> None:
        """Create one regional age model from Prem-style per-person rates."""
        config: dict[str, Any] = {"i0": i0, "contact_rates_by_setting": contact_rates_by_setting, "population_counts": population_counts, "age_labels": age_labels, "region_name": region_name, "setting_names": setting_names, "k": k, "srv_inf": srv_inf, "srv_rem": srv_rem, "chunk_size": chunk_size}
        self._setup_age_region_contacts(config)
        self._setup_core(config)
        self._setup_age_region_closure()


__all__ = ["nm_sir_age_region_closure"]
