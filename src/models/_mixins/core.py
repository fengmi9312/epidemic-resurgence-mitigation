"""Core state initialization and one-step SIR dynamics."""

from __future__ import annotations

from typing import Any

import numpy as np
from numpy.typing import NDArray

from ...epidemiology.generation_interval import (
    effective_infectiousness_from_survival,
    infectiousness_kernel_from_survival,
)
from ...epidemiology.transmission import infection_probability_from_exposures

try:
    from scipy import sparse
except ImportError:
    sparse = None


def _future_memory_log_terms(removal_survival: NDArray[np.float64], infectiousness_kernel: NDArray[np.float64]) -> NDArray[np.float64]:
    """Build prediction memory terms once per distinct survival profile."""
    length, n_groups = infectiousness_kernel.shape
    profile_rows = np.concatenate(
        [removal_survival[:length].T, infectiousness_kernel.T],
        axis=1,
    )
    _, unique_indices, inverse = np.unique(
        profile_rows,
        axis=0,
        return_index=True,
        return_inverse=True,
    )
    unique_removal = removal_survival[:length, unique_indices]
    unique_kernel = infectiousness_kernel[:, unique_indices]
    unique_terms = np.zeros((length, unique_indices.size), dtype=float)
    for elapsed in range(length):
        active = np.logical_and(
            unique_removal[elapsed] != 0.0,
            unique_kernel[elapsed] != unique_removal[elapsed],
        )
        hazard_tail = np.divide(
            unique_kernel[elapsed:],
            unique_removal[elapsed],
            out=np.zeros_like(unique_kernel[elapsed:], dtype=float),
            where=active[None, :],
        )
        with np.errstate(divide="ignore"):
            unique_terms[elapsed] = -np.log1p(-hazard_tail).sum(axis=0)
    result = unique_terms[:, inverse]
    if result.shape != (length, n_groups):
        raise RuntimeError("prediction memory terms have an unexpected shape")
    return result


class CoreMixin:
    """Initialize and advance the time-indexed SIR state arrays."""

    def _setup_core(self, config: dict[str, Any]) -> None:
        """Validate inputs and allocate the model state arrays."""
        populations = np.asarray(config["populations"], dtype=float)
        contacts = config["contacts"]
        i0 = config["i0"]
        k = config["k"]
        srv_inf = config["srv_inf"]
        srv_rem = config["srv_rem"]
        chunk_size = int(config.get("chunk_size", 1000))

        if populations.ndim != 1:
            raise ValueError("populations must be a 1D array")
        n_groups = len(populations)

        i0_arr = np.asarray(i0, dtype=float)
        if i0_arr.ndim == 0:
            # A scalar initial infection fraction is broadcast to every group.
            if not (0.0 <= float(i0_arr) <= 1.0):
                raise ValueError("scalar i0 must lie in [0, 1]")
            i0_arr = np.full(n_groups, float(i0_arr), dtype=float)
        elif i0_arr.ndim == 1:
            if len(i0_arr) != n_groups:
                raise ValueError("i0 and populations must have the same length")
            if np.any((i0_arr < 0.0) | (i0_arr > 1.0)):
                raise ValueError("all elements in i0 must lie in [0, 1]")
        else:
            raise ValueError("i0 must be a scalar or a 1D array")

        if sparse is not None and sparse.issparse(contacts):
            contacts_arr = contacts.astype(float).tocsr()
        else:
            contacts_arr = np.asarray(contacts, dtype=float)
        if contacts_arr.shape != (n_groups, n_groups):
            raise ValueError("contacts must have shape (n_groups, n_groups)")

        srv_inf_eff = self._get_srv_eff(srv_inf, n_cols=n_groups)
        srv_rem_eff = self._get_srv_eff(srv_rem, n_cols=n_groups)

        if srv_inf_eff.shape[0] < 2:
            raise ValueError("srv_inf must contain at least two time points")
        if np.any(srv_inf_eff[1] <= 0.0):
            raise ValueError("srv_inf cannot decay to 0 at the second element")

        inf_len = len(srv_inf_eff)
        rem_len = len(srv_rem_eff)
        haz_inf = self._safe_hazard_from_survival(srv_inf_eff)
        # `haz_cum` combines infection-age hazard with the probability of still
        # being in the infectious/removal process at each elapsed time.
        haz_cum = infectiousness_kernel_from_survival(
            srv_inf_eff,
            srv_rem_eff,
            n_groups=n_groups,
            tail_policy="preserve",
            atol=0.0,
        )
        cum_len = len(haz_cum)

        if sparse is not None and sparse.issparse(contacts_arr):
            totmat = (contacts_arr.multiply(populations[None, :]) * float(k)).tocsr()
        else:
            totmat = contacts_arr * populations[None, :] * float(k)

        self._populations = populations
        self._k = float(k)
        self._chunk_size = chunk_size
        self._n_groups = n_groups
        self._i0 = i0_arr
        self._contacts = contacts_arr
        self._totmat = totmat
        self._inf_len = inf_len
        self._rem_len = rem_len
        self._cum_len = cum_len
        self._haz_inf = haz_inf
        self._srv_rem = srv_rem_eff
        self._haz_cum = haz_cum
        self._lambda_eff = np.zeros(n_groups, dtype=float)
        self._lambda_arr = np.zeros((cum_len, n_groups), dtype=float)
        self._current_step = 0
        self._n_chunks = 1

        self._i_in = np.zeros((chunk_size, n_groups), dtype=float)
        self._s = np.zeros((chunk_size, n_groups), dtype=float)
        self._i = np.zeros((chunk_size, n_groups), dtype=float)
        self._r = np.zeros((chunk_size, n_groups), dtype=float)
        self._c = np.zeros((chunk_size, n_groups), dtype=float)
        self._j = np.zeros((chunk_size, n_groups), dtype=float)

        self._s[0] = 1.0 - i0_arr
        self._i_in[0] = i0_arr
        self._i[0] = i0_arr
        self._r[0] = 0.0
        self._c[0] = i0_arr
        self._j[0] = self._calc_inf()

        # Lambda terms summarize future hazards for fixed-point final-size
        # predictions without replaying the whole infection-age history.
        self._lambda_eff = effective_infectiousness_from_survival(
            srv_inf_eff,
            srv_rem_eff,
            n_groups=n_groups,
            tail_policy="preserve",
            allow_infinite=True,
            atol=0.0,
        )
        self._lambda_arr = _future_memory_log_terms(self._srv_rem, self._haz_cum)

    def _add_chunk(self) -> None:
        """Extend all time-series state arrays by one chunk."""
        zeros = np.zeros((self._chunk_size, self._n_groups), dtype=float)
        self._i_in = np.concatenate([self._i_in, zeros], axis=0)
        self._s = np.concatenate([self._s, zeros], axis=0)
        self._i = np.concatenate([self._i, zeros], axis=0)
        self._r = np.concatenate([self._r, zeros], axis=0)
        self._c = np.concatenate([self._c, zeros], axis=0)
        self._j = np.concatenate([self._j, zeros], axis=0)
        self._n_chunks += 1

    def _calc_inf(self) -> NDArray[np.float64]:
        """Compute the current force of infection for every group."""
        head = self._get_head(self._current_step, self._cum_len)
        tail = self._get_tail(self._current_step, self._cum_len)
        recent_i_in = self._i_in[self._current_step:head:-1]
        inf_force = (self._haz_cum[:tail] * recent_i_in).sum(axis=0)
        return infection_probability_from_exposures(self._totmat, inf_force)

    def step_forward(self) -> None:
        """Advance the model by one time step."""
        if self._current_step == self._n_chunks * self._chunk_size - 1:
            self._add_chunk()
        cur = self._current_step
        nxt = cur + 1
        head = self._get_head(nxt, self._rem_len)
        tail = self._get_tail(nxt, self._rem_len)
        new_i_in = self._s[cur] * self._j[cur]
        self._i_in[nxt] = new_i_in
        self._s[nxt] = self._s[cur] - new_i_in
        self._c[nxt] = self._c[cur] + new_i_in
        recent_i_in = self._i_in[nxt:head:-1]
        self._i[nxt] = (self._srv_rem[:tail] * recent_i_in).sum(axis=0)
        self._r[nxt] = self._c[nxt] - self._i[nxt]
        self._current_step = nxt
        self._j[nxt] = self._calc_inf()
