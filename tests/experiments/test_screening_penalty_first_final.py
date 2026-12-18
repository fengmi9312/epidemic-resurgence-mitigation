"""The first-final penalty must use a different phase from its loss constraint."""

from types import SimpleNamespace

import numpy as np
import pytest

from experiments.screening_penalty_case_study.first_final import _diverse_starts, search_first_final


class ToyEvaluator:
    def evaluate(self, rates, *, strict=False):
        assert strict
        x = float(rates[0])
        return SimpleNamespace(normalized_totals={"deaths": (2.0 - x, 3.0 + x), "yll": (5.0 + x, 6.0 - x)})


def test_first_final_penalty_has_known_second_final_boundary():
    selected, diagnostic = search_first_final(ToyEvaluator(), "deaths", np.zeros(4), 0.05, [np.ones(4)], 50)
    # J_first=2-x decreases, while J_second=3+x allows x<=0.15.
    assert selected[0] == pytest.approx(0.15, abs=1e-7)
    assert diagnostic["first_relative_value"] == pytest.approx(0.925, abs=1e-7)
    assert diagnostic["second_relative_loss"] <= 0.05 + 1e-12
    assert not diagnostic["global_optimality_certified"]


def test_same_metric_and_feasible_baseline_are_preserved():
    selected, diagnostic = search_first_final(ToyEvaluator(), "yll", np.zeros(4), 0.05, [np.ones(4)], 50)
    # YLL's first phase increases with x, unlike deaths; choose the baseline.
    assert selected[0] == pytest.approx(0.0, abs=1e-7)
    assert diagnostic["baseline_first_normalized"] == 5.0
    assert diagnostic["baseline_second_normalized"] == 6.0
    assert diagnostic["first_relative_value"] == pytest.approx(1.0)


def test_larger_cap_keeps_previous_feasible_solution_and_improves_first():
    baseline = np.zeros(4)
    small, small_diagnostic = search_first_final(ToyEvaluator(), "deaths", baseline, 0.01, [np.ones(4)], 50)
    large, large_diagnostic = search_first_final(ToyEvaluator(), "deaths", baseline, 0.05, [small], 50)
    assert large_diagnostic["first_relative_value"] <= small_diagnostic["first_relative_value"]
    assert large[0] >= small[0]


def test_grid_starts_rank_first_but_filter_second():
    rates = np.array([[0, 0, 0, 0], [0.1, 0, 0, 0], [0.8, 0, 0, 0]], dtype=float)
    selected = _diverse_starts(rates, np.array([2, 1.9, 1.2]), np.array([3, 3.1, 3.8]), 3.0, 0.05, 5)
    assert len(selected) == 2
    assert np.array_equal(selected[0], rates[1])
