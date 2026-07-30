"""Left-sided direct contact-matrix closure extension of the network SIR model."""

from __future__ import annotations

from typing import Any

import numpy as np
from numpy.typing import NDArray

from ._mixins import AccessorsMixin, CoreMixin, HelpersMixin, LeftContactClosureMixin, PrevacMixin, ResidenceContactsMixin


class nm_sir_left_contact_closure(ResidenceContactsMixin, HelpersMixin, CoreMixin, AccessorsMixin, LeftContactClosureMixin, PrevacMixin):
    """SIR model whose closure scales only contact-matrix rows."""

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
        """Create a model whose closure left-scales direct contacts."""
        config: dict[str, Any] = {"i0": i0, "populations": populations, "contacts": contacts, "k": k, "srv_inf": srv_inf, "srv_rem": srv_rem, "residence": residence, "population_counts": population_counts, "effective_density": effective_density, "city_names": city_names, "chunk_size": chunk_size}
        self._setup_residence_contacts(config)
        if config.get("populations") is None or config.get("contacts") is None:
            raise ValueError("populations and contacts must be provided (directly or via residence inputs)")
        if k is None:
            raise ValueError("k must be provided")
        if srv_inf is None or srv_rem is None:
            raise ValueError("srv_inf and srv_rem must be provided")
        self._setup_core(config)
        self._setup_left_contact_closure()


__all__ = ["nm_sir_left_contact_closure"]
