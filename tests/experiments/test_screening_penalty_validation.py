"""Guard the distinction between natural removals and screened isolation."""

from types import SimpleNamespace

import numpy as np

from experiments.screening_penalty_case_study.validation import validate_natural_removal_arrays


def _natural_history():
    context = SimpleNamespace(population_counts=np.full(8, 1000.0), ifr=np.linspace(0.001, 0.1, 8), yll_per_infection=np.linspace(0.05, 1.0, 8))
    cumulative = np.full((3, 8), 0.1)
    removed = np.broadcast_to(np.array([0.0, 0.05, 0.1])[:, None], (3, 8)).copy()
    arrays = {
        "npi_on_time_days": np.array([0.0, 1.0, 2.0]),
        "npi_on_incidence_fraction_by_age_per_day": np.zeros((3, 8)),
        "npi_on_cumulative_fraction_by_age": cumulative,
        "npi_on_natural_removed_fraction_by_age": removed,
        "npi_on_natural_infectious_fraction_by_age": cumulative - removed,
        "npi_on_screening_adjusted_infectious_fraction_by_age": np.zeros((3, 8)),
        "npi_on_cumulative_infections_by_age": cumulative * context.population_counts,
        "npi_on_deaths_by_age": removed * context.population_counts * context.ifr,
        "npi_on_yll_by_age": removed * context.population_counts * context.yll_per_infection,
    }
    return arrays, context


def test_isolated_cohorts_still_follow_natural_removal_for_outcomes():
    arrays, context = _natural_history()
    assert validate_natural_removal_arrays(arrays, context, "npi_on") == []


def test_rejects_deaths_recorded_at_infection_time():
    arrays, context = _natural_history()
    arrays["npi_on_deaths_by_age"] = arrays["npi_on_cumulative_infections_by_age"] * context.ifr
    errors = validate_natural_removal_arrays(arrays, context, "npi_on")
    assert any("natural-removal outcome definition" in error for error in errors)
    assert any("immediately" in error for error in errors)


def test_rejects_applying_ifr_twice_to_yll_weights():
    arrays, context = _natural_history()
    arrays["npi_on_yll_by_age"] *= context.ifr
    assert any("yll_by_age" in error for error in validate_natural_removal_arrays(arrays, context, "npi_on"))


def test_rejects_using_screening_isolation_as_natural_removal():
    arrays, context = _natural_history()
    arrays["npi_on_natural_removed_fraction_by_age"] = arrays["npi_on_cumulative_fraction_by_age"].copy()
    errors = validate_natural_removal_arrays(arrays, context, "npi_on")
    assert any("natural removal plus natural infectious" in error for error in errors)
