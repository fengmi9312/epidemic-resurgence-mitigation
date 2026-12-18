"""Epidemiological calculations required by the age-region closure workflow."""

from .final_size import solve_multigroup_final_size
from .generation_interval import (
    effective_infectiousness_from_survival,
    generation_interval_pmf_from_survival,
    generation_interval_survival,
    infectiousness_kernel_from_survival,
)
from .survival import as_survival_matrix, hazard_from_survival, validate_survival, weibull_mean, weibull_survival
from .transmission import effective_reproduction_number, infection_probability_from_exposures

__all__ = [
    "as_survival_matrix",
    "effective_infectiousness_from_survival",
    "effective_reproduction_number",
    "generation_interval_pmf_from_survival",
    "generation_interval_survival",
    "hazard_from_survival",
    "infectiousness_kernel_from_survival",
    "infection_probability_from_exposures",
    "solve_multigroup_final_size",
    "validate_survival",
    "weibull_mean",
    "weibull_survival",
]
