"""Age-structured SIR model with continuous screening-and-isolation allocation."""

from __future__ import annotations

from collections.abc import Sequence
from typing import Any

import numpy as np
from numpy.typing import NDArray

from ._mixins import AGE_REGION_SETTINGS, AccessorsMixin, AgeRegionContactsMixin, CoreMixin, HelpersMixin, ScreeningMixin


class nm_sir_age_region_screening(AgeRegionContactsMixin, HelpersMixin, CoreMixin, AccessorsMixin, ScreeningMixin):
    """Regional age model whose group controls are continuous screening rates."""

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
        srv_screening_unit: NDArray[np.float64],
        screening_rates: NDArray[np.float64] | None = None,
        setting_names: Sequence[str] = AGE_REGION_SETTINGS,
        chunk_size: int = 1000,
    ) -> None:
        """Create an age model with optional group screening intensities.

        ``srv_screening_unit`` is the undetected-and-not-isolated survival curve
        at one unit of screening intensity. Group ``i`` uses
        ``srv_screening_unit ** screening_rates[i]``. Screening changes
        effective removal survival, not contacts or biological infection
        hazard. Its population-weighted capacity constraint remains external.
        """
        config: dict[str, Any] = {"i0": i0, "contact_rates_by_setting": contact_rates_by_setting, "population_counts": population_counts, "age_labels": age_labels, "region_name": region_name, "setting_names": setting_names, "k": k, "srv_inf": srv_inf, "srv_rem": srv_rem, "chunk_size": chunk_size}
        self._setup_age_region_contacts(config)
        self._setup_core(config)
        self._setup_screening(srv_screening_unit, screening_rates)


__all__ = ["nm_sir_age_region_screening"]
