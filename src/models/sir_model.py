"""Base network metapopulation SIR model.

This module assembles the generic SIR dynamics, intervention parameterization,
residence-contact input preparation, and simple accessors into one public
model class. Final-state prediction and optimization live outside the model.
"""

from __future__ import annotations

from typing import Any

import numpy as np
from numpy.typing import NDArray

from ._mixins import AccessorsMixin, CoreMixin, HelpersMixin, ResidenceContactsMixin


class nm_sir(ResidenceContactsMixin, HelpersMixin, CoreMixin, AccessorsMixin):
    """Network metapopulation SIR model without residence-closure controls."""

    def __init__(
        self,
        i0: float | NDArray[np.float64],
        populations: NDArray[np.float64] | None = None,
        contacts: Any | None = None,
        k: float | None = None,
        srv_inf: NDArray[np.float64] | None = None,
        srv_rem: NDArray[np.float64] | None = None,
        residence: NDArray[np.float64] | None = None,
        population_counts: NDArray[np.float64] | None = None,
        effective_density: NDArray[np.float64] | None = None,
        city_names: Any | None = None,
        chunk_size: int = 1000,
    ) -> None:
        """Create an SIR model from direct contacts or residence-based inputs.

        Parameters are stored in a temporary config dictionary because the
        residence-contact mixin may derive `populations` and `contacts` from
        residence inputs before the core dynamics are initialized.
        """
        config: dict[str, Any] = {"i0": i0, "populations": populations, "contacts": contacts, "k": k, "srv_inf": srv_inf, "srv_rem": srv_rem, "residence": residence, "population_counts": population_counts, "effective_density": effective_density, "city_names": city_names, "chunk_size": chunk_size}
        self._setup_residence_contacts(config)
        # The core dynamics always need explicit population fractions, contact
        # intensities, a transmission scale, and survival curves.
        if config.get("populations") is None or config.get("contacts") is None:
            raise ValueError("populations and contacts must be provided (directly or via residence inputs)")
        if k is None:
            raise ValueError("k must be provided")
        if srv_inf is None or srv_rem is None:
            raise ValueError("srv_inf and srv_rem must be provided")
        self._setup_core(config)
