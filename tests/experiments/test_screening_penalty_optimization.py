"""Population-share penalties and constrained policy selection contracts."""

from types import SimpleNamespace

import numpy as np
import pytest

import experiments.screening_penalty_case_study.optimization as optimization


def test_fairness_is_scale_invariant_and_zero_resources_are_undefined():
    population = np.array([0.1, 0.2, 0.3, 0.4])
    rates = np.array([0.8, 0.4, 0.2, 0.6])
    original = optimization.penalty_values(rates, population)
    reduced = optimization.penalty_values(0.1 * rates, population)
    assert reduced["total"] == pytest.approx(0.1 * original["total"])
    assert reduced["fairness"] == pytest.approx(original["fairness"])
    assert reduced["age"] == pytest.approx(original["age"])
    assert optimization.penalty_values(np.zeros(4), population) == {"total": 0.0, "fairness": None, "age": None}
    assert optimization.penalty_values(np.full(4, 0.4), population)["fairness"] == pytest.approx(0.0, abs=1e-30)
    assert optimization.penalty_values([0, 0, 0, 1], population)["age"] == pytest.approx(0.0)


@pytest.mark.parametrize("penalty", optimization.PENALTIES)
def test_penalty_gradients_follow_population_weighted_definitions(penalty):
    population = np.array([0.1, 0.2, 0.3, 0.4])
    rates = np.array([0.8, 0.4, 0.2, 0.6])
    difference = np.eye(4) * 1e-6
    numerical = np.array([(optimization.penalty_values(rates + delta, population)[penalty] - optimization.penalty_values(rates - delta, population)[penalty]) / 2e-6 for delta in difference])
    np.testing.assert_allclose(optimization._penalty_gradient(rates, population, penalty), numerical, rtol=1e-7, atol=1e-9)


def test_constrained_total_search_hits_the_known_loss_boundary():
    baseline = np.array([0.4, 0.5, 0.6, 0.7])
    weights = np.full(4, 0.25)
    score = lambda rates: 1.0 + np.sum((rates - baseline) ** 2)
    cap = 0.01
    selected, diagnostic = optimization._penalty_search(score, baseline, 1.0, cap, "total", weights, [baseline, np.zeros(4), np.ones(4)], 100)
    np.testing.assert_allclose(selected, baseline - 0.05, atol=1e-6)
    assert score(selected) <= 1.0 + cap + 1e-12
    assert diagnostic["successful_local_runs"] > 0


def test_failed_local_search_cannot_replace_a_feasible_baseline(monkeypatch):
    baseline = np.full(4, 0.5)
    monkeypatch.setattr(optimization, "_local_candidate", lambda *args, **kwargs: (np.zeros(4), {"success": False, "status": 9, "message": "budget", "iterations": 1, "evaluations": 1}))
    selected, _ = optimization._penalty_search(lambda rates: 1.0 + np.sum((rates - baseline) ** 2), baseline, 1.0, 0.01, "total", np.full(4, 0.25), [baseline], 1)
    np.testing.assert_array_equal(selected, baseline)


def test_objective_returns_all_cross_metrics_and_recomputes_after_better_baseline(monkeypatch):
    optimum = np.array([0.3, 0.4, 0.5, 0.6])

    class ToyEvaluator:
        def __init__(self, context, settings):
            pass

        def evaluate(self, rates, *, strict=False):
            rates = np.asarray(rates)
            value = 1.0 + float(np.sum((rates - optimum) ** 2))
            return SimpleNamespace(screening_rates=rates, normalized_totals={name: (value / 2, value) for name in optimization.OBJECTIVES},
                                   as_dict=lambda context: {"screening_rates": rates.tolist(), "phases": {"first": {}, "second": {}}})

    monkeypatch.setattr(optimization, "PolicyEvaluator", ToyEvaluator)
    monkeypatch.setattr(optimization, "_starting_candidates", lambda objective: (np.empty((0, 4)), np.empty(0), [], []))
    initial_baseline = optimum + 0.02
    monkeypatch.setattr(optimization, "_baseline_search", lambda *args: (initial_baseline, {"de_runs": [{"normalized_objective": 1.0016}], "relative_agreement_tolerance": 0.001}))

    def discover_better(score, baseline, baseline_score, cap, penalty, weights, starts, maxiter):
        score(optimum)
        return baseline.copy(), {"method": "test"}

    monkeypatch.setattr(optimization, "_penalty_search", discover_better)
    context = SimpleNamespace(target_r0=3.0, screening_resource_weights=np.full(4, 0.25))
    result = optimization.optimize_objective(context, SimpleNamespace(version="v6"), "deaths", loss_caps=(0.01,), baseline_repeats=1, de_maxiter=1, de_popsize=1, penalty_starts=1, local_maxiter=10)
    assert len(result["policies"]) == 4
    assert result["baseline"]["normalized_objective"] == pytest.approx(1.0)
    assert len(result["baseline"]["search"]["repairs"]) == 1
    assert all(row["feasible"] for row in result["policies"])
    assert all(set(row["penalties"]) == set(optimization.PENALTIES) for row in result["policies"])
    assert all(row["actual_relative_loss"] == pytest.approx(0.0, abs=1e-8) for row in result["policies"])
