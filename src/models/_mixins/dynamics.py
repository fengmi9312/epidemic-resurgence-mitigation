"""Non-Markovian SIR state initialization and time stepping."""

from __future__ import annotations

import numpy as np
from numpy.typing import NDArray

from ...epidemiology.generation_interval import effective_infectiousness_from_survival, infectiousness_kernel_from_survival
from ...epidemiology.survival import as_survival_matrix
from ...epidemiology.transmission import infection_probability_from_exposures


def _initial_infections(i0, n_groups: int) -> NDArray[np.float64]:
    values = np.asarray(i0, dtype=float)
    if values.ndim == 0:
        values = np.full(n_groups, float(values))
    if values.shape != (n_groups,) or np.any(~np.isfinite(values)) or np.any((values < 0.0) | (values > 1.0)):
        raise ValueError(f"i0 must be a scalar or a finite vector of length {n_groups} in [0, 1]")
    return values.copy()


def _future_memory_terms(removal_survival: NDArray[np.float64], infectiousness_kernel: NDArray[np.float64]) -> NDArray[np.float64]:
    """Precompute the residual force contributed by infection-age history."""
    length, n_groups = infectiousness_kernel.shape
    profiles = np.concatenate((removal_survival[:length].T, infectiousness_kernel.T), axis=1)
    _, unique_indices, inverse = np.unique(profiles, axis=0, return_index=True, return_inverse=True)
    unique_removal = removal_survival[:length, unique_indices]
    unique_kernel = infectiousness_kernel[:, unique_indices]
    unique_terms = np.zeros((length, unique_indices.size), dtype=float)
    for elapsed in range(length):
        active = (unique_removal[elapsed] != 0.0) & (unique_kernel[elapsed] != unique_removal[elapsed])
        hazard_tail = np.divide(unique_kernel[elapsed:], unique_removal[elapsed], out=np.zeros_like(unique_kernel[elapsed:]), where=active[None, :])
        with np.errstate(divide="ignore"):
            unique_terms[elapsed] = -np.log1p(-hazard_tail).sum(axis=0)
    return unique_terms[:, inverse].reshape(length, n_groups)


class EpidemicDynamicsMixin:
    """Own histories and dynamics after the contact environment is initialized."""

    def _setup_epidemic_dynamics(self, *, i0, srv_inf, srv_rem, chunk_size: int) -> None:
        if isinstance(chunk_size, (bool, np.bool_)) or not isinstance(chunk_size, (int, np.integer)) or int(chunk_size) < 1:
            raise ValueError("chunk_size must be a positive integer")

        self.chunk_size = int(chunk_size)
        infection_survival = as_survival_matrix(srv_inf, n_groups=self.n_groups, tail_policy="append_zero", atol=0.0)
        self.removal_survival = as_survival_matrix(srv_rem, n_groups=self.n_groups, tail_policy="append_zero", atol=0.0)
        if infection_survival.shape[0] < 2 or np.any(infection_survival[1] <= 0.0):
            raise ValueError("srv_inf must remain positive at its second time point")
        self.infectiousness_kernel = infectiousness_kernel_from_survival(infection_survival, self.removal_survival, n_groups=self.n_groups, tail_policy="preserve", atol=0.0)
        self.effective_infectiousness = effective_infectiousness_from_survival(infection_survival, self.removal_survival, n_groups=self.n_groups, tail_policy="preserve", allow_infinite=True, atol=0.0)
        self._future_memory_terms = _future_memory_terms(self.removal_survival, self.infectiousness_kernel)
        self.current_step = 0

        initial = _initial_infections(i0, self.n_groups)
        shape = (self.chunk_size, self.n_groups)
        self._incoming_infections = np.zeros(shape, dtype=float)
        self._susceptible = np.zeros(shape, dtype=float)
        self._infectious = np.zeros(shape, dtype=float)
        self._removed = np.zeros(shape, dtype=float)
        self._cumulative_infections = np.zeros(shape, dtype=float)
        self._infection_probability = np.zeros(shape, dtype=float)
        self._incoming_infections[0] = initial
        self._susceptible[0] = 1.0 - initial
        self._infectious[0] = initial
        self._cumulative_infections[0] = initial
        self._infection_probability[0] = self._current_infection_probability()

    @property
    def susceptible(self) -> NDArray[np.float64]:
        return self._susceptible[self.current_step].copy()

    @property
    def infectious(self) -> NDArray[np.float64]:
        return self._infectious[self.current_step].copy()

    @property
    def removed(self) -> NDArray[np.float64]:
        return self._removed[self.current_step].copy()

    @property
    def cumulative_infections(self) -> NDArray[np.float64]:
        return self._cumulative_infections[self.current_step].copy()

    @property
    def infection_probability(self) -> NDArray[np.float64]:
        return self._infection_probability[self.current_step].copy()

    def final_state_memory(self) -> NDArray[np.float64]:
        """Return the live infection-age contribution used by final-size prediction."""
        length = min(self.current_step + 1, self.infectiousness_kernel.shape[0])
        recent = self._incoming_infections[self.current_step :: -1][:length]
        memory = (self._future_memory_terms[:length] * recent * self.removal_survival[:length]).sum(axis=0)
        return memory - self.effective_infectiousness * self._infectious[self.current_step]

    def _current_infection_probability(self) -> NDArray[np.float64]:
        length = min(self.current_step + 1, self.infectiousness_kernel.shape[0])
        recent = self._incoming_infections[self.current_step :: -1][:length]
        infectious_force = (self.infectiousness_kernel[:length] * recent).sum(axis=0)
        return infection_probability_from_exposures(self._transmission_matrix, infectious_force)

    def _grow_history(self) -> None:
        zeros = np.zeros((self.chunk_size, self.n_groups), dtype=float)
        self._incoming_infections = np.concatenate((self._incoming_infections, zeros), axis=0)
        self._susceptible = np.concatenate((self._susceptible, zeros), axis=0)
        self._infectious = np.concatenate((self._infectious, zeros), axis=0)
        self._removed = np.concatenate((self._removed, zeros), axis=0)
        self._cumulative_infections = np.concatenate((self._cumulative_infections, zeros), axis=0)
        self._infection_probability = np.concatenate((self._infection_probability, zeros), axis=0)

    def step_forward(self) -> None:
        """Advance the discrete-time epidemic by one step."""
        if self.current_step + 1 == len(self._susceptible):
            self._grow_history()
        current, following = self.current_step, self.current_step + 1
        new_infections = self._susceptible[current] * self._infection_probability[current]
        self._incoming_infections[following] = new_infections
        self._susceptible[following] = self._susceptible[current] - new_infections
        self._cumulative_infections[following] = self._cumulative_infections[current] + new_infections
        length = min(following + 1, self.removal_survival.shape[0])
        recent = self._incoming_infections[following :: -1][:length]
        self._infectious[following] = (self.removal_survival[:length] * recent).sum(axis=0)
        self._removed[following] = self._cumulative_infections[following] - self._infectious[following]
        self.current_step = following
        self._infection_probability[following] = self._current_infection_probability()


__all__ = ["EpidemicDynamicsMixin"]
