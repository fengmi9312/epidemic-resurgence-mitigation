"""Fast contract tests for the formal United States closure experiment."""

from __future__ import annotations

import json
from types import SimpleNamespace

import numpy as np
import pytest

from experiments.second_wave_dynamics.configuration import OBJECTIVES, PROJECT_ROOT, load_settings
from experiments.second_wave_dynamics.model import ExperimentContext, PolicyEvaluation, build_experiment_context
from experiments.second_wave_dynamics import optimization
from experiments.second_wave_dynamics.run import _age_rows, _summary_row
from src.data_loaders import EXPECTED_AGE_LABELS
from src.optimizers import RepeatedSearchResult


def _synthetic_context(*, target_r0: float = 2.0) -> ExperimentContext:
    population_counts = np.arange(1.0, 9.0) * 1_000.0
    population_weights = population_counts / population_counts.sum()
    ifr = np.linspace(0.001, 0.08, 8)
    yll_per_infection = np.linspace(0.02, 1.6, 8)
    return ExperimentContext(
        mixing=SimpleNamespace(region_name="Synthetic United States", contact_variant="reciprocal", age_labels=EXPECTED_AGE_LABELS),
        model=None,
        initial_state=None,
        open_parameters=None,
        population_counts=population_counts,
        population_weights=population_weights,
        ifr=ifr,
        yll_per_infection=yll_per_infection,
        objective_weights={
            "cumulative_infections": population_weights,
            "deaths": population_weights * ifr,
            "yll": population_weights * yll_per_infection,
        },
        resource_weights=np.array([0.2, 0.3, 0.5]),
        target_r0=target_r0,
        achieved_r0=target_r0,
        reference_r0_at_k1=1.25,
        transmission_scale=target_r0 / 1.25,
    )


def _evaluation(context: ExperimentContext, closure, first_fraction: float, second_fraction: float) -> PolicyEvaluation:
    states = (np.full(8, first_fraction), np.full(8, second_fraction))
    normalized = {
        objective: tuple(float(weights @ state) for state in states)
        for objective, weights in context.objective_weights.items()
    }
    absolute = {
        objective: tuple(context.total_population * value for value in values)
        for objective, values in normalized.items()
    }
    return PolicyEvaluation(np.asarray(closure, dtype=float), states, normalized, absolute)


def test_formal_configuration_declares_101_r0_values_and_three_objectives():
    settings = load_settings()

    assert settings.region_code == "840"
    assert settings.contact_variant == "reciprocal"
    assert settings.objectives == ("cumulative_infections", "deaths", "yll") == OBJECTIVES
    assert settings.r0_values == tuple(round(1.0 + 0.1 * index, 12) for index in range(101))
    assert settings.r0_values[0] == 1.0
    assert settings.r0_values[-1] == 11.0
    assert settings.expected_cell_count == 303
    assert settings.search.agreement_absolute_tolerances == {"cumulative_infections": 1.0, "deaths": 1.0, "yll": 1.0}
    assert settings.output_root == PROJECT_ROOT / "outputs" / "second_wave_dynamics" / "v1"
    assert settings.log_root == PROJECT_ROOT / "logs" / "second_wave_dynamics" / "v1"
    assert all(path.is_relative_to(PROJECT_ROOT / "data_assets") for path in settings.input_paths.values())


def test_real_us_context_uses_population_ifr_and_yll_objective_weights():
    settings = load_settings()
    missing = [path for path in settings.input_paths.values() if not path.is_file()]
    if missing:
        pytest.skip("formal United States inputs are not present in this checkout")

    context = build_experiment_context(settings, target_r0=2.0)

    assert context.mixing.region_code == "840"
    assert context.mixing.contact_variant == "reciprocal"
    assert context.mixing.age_labels == EXPECTED_AGE_LABELS
    assert context.population_counts.shape == (8,)
    assert context.ifr.shape == context.yll_per_infection.shape == (8,)
    np.testing.assert_allclose(context.population_weights, context.population_counts / context.total_population, rtol=0.0, atol=1e-14)
    np.testing.assert_allclose(context.objective_weights["cumulative_infections"], context.population_weights, rtol=0.0, atol=0.0)
    np.testing.assert_allclose(context.objective_weights["deaths"], context.population_weights * context.ifr, rtol=0.0, atol=0.0)
    np.testing.assert_allclose(context.objective_weights["yll"], context.population_weights * context.yll_per_infection, rtol=0.0, atol=0.0)
    assert context.resource_weights.shape == (3,)
    np.testing.assert_allclose(context.resource_weights.sum(), 1.0, rtol=0.0, atol=1e-12)
    assert context.achieved_r0 == pytest.approx(2.0, rel=1e-10, abs=1e-10)


def test_policy_evaluation_serializes_each_age_distribution_from_cumulative_fractions():
    context = _synthetic_context()
    first = np.linspace(0.05, 0.4, 8)
    second = first + np.linspace(0.02, 0.16, 8)
    normalized = {
        objective: tuple(float(weights @ state) for state in (first, second))
        for objective, weights in context.objective_weights.items()
    }
    absolute = {
        objective: tuple(context.total_population * value for value in values)
        for objective, values in normalized.items()
    }
    evaluation = PolicyEvaluation(np.array([0.2, 0.4, 0.6]), (first, second), normalized, absolute)

    payload = evaluation.as_dict(context)
    assert payload["closure"] == [0.2, 0.4, 0.6]
    assert tuple(payload["phases"]) == ("first", "second")
    for phase_index, phase in enumerate(("first", "second")):
        state = (first, second)[phase_index]
        age_payload = payload["phases"][phase]
        infections = context.population_counts * state
        np.testing.assert_allclose(age_payload["cumulative_infection_fraction_by_age"], state)
        np.testing.assert_allclose(age_payload["cumulative_infections_by_age"], infections)
        np.testing.assert_allclose(age_payload["expected_deaths_by_age"], infections * context.ifr)
        np.testing.assert_allclose(age_payload["expected_yll_by_age"], infections * context.yll_per_infection)
        assert age_payload["absolute_totals"]["cumulative_infections"] == pytest.approx(infections.sum())
        assert age_payload["absolute_totals"]["deaths"] == pytest.approx((infections * context.ifr).sum())
        assert age_payload["absolute_totals"]["yll"] == pytest.approx((infections * context.yll_per_infection).sum())


def test_free_second_then_same_total_first_contract_and_aggregate_serialization(monkeypatch):
    settings = load_settings()
    context = _synthetic_context()
    second_closure = np.array([0.2, 0.4, 0.6])
    first_closure = np.array([0.8, 0.4, 0.36])
    shared_total = float(context.resource_weights @ second_closure)
    assert float(context.resource_weights @ first_closure) == pytest.approx(shared_total)
    events: list[str] = []

    class DeterministicEvaluator:
        def evaluate(self, closure, *, strict=False):
            closure = np.asarray(closure, dtype=float)
            if np.allclose(closure, second_closure):
                return _evaluation(context, closure, 0.20, 0.30)
            if np.allclose(closure, first_closure):
                return _evaluation(context, closure, 0.10, 0.40)
            raise AssertionError(f"unexpected policy evaluation: {closure}")

        def objective(self, objective, phase, *, strict=False):
            phase_index = ("first", "second").index(phase)
            return lambda closure: self.evaluate(closure, strict=strict).normalized_totals[objective][phase_index]

    evaluator = DeterministicEvaluator()

    def fake_de(problem, *, seeds, strict_objective, de_options, local_options, agreement_tolerance):
        events.append("free_second")
        assert len(seeds) == settings.search.de_repeats
        assert len(set(seeds)) == len(seeds)
        assert tuple(problem.bounds) == optimization.BOUNDS
        score = strict_objective(second_closure)
        return RepeatedSearchResult(second_closure, score, True, (score,) * len(seeds), 0.01, (None,) * len(seeds))

    def fake_starts(weights, total, *, initial, max_starts):
        events.append("construct_matched_total_starts")
        np.testing.assert_allclose(weights, context.resource_weights)
        np.testing.assert_allclose(initial, second_closure)
        assert total == pytest.approx(shared_total)
        assert max_starts == settings.search.slsqp_start_count
        return [second_closure.copy(), first_closure.copy()]

    def fake_slsqp(problem, starts, *, strict_objective, local_options, agreement_tolerance, allow_singleton_agreement):
        events.append("matched_total_first")
        assert len(problem.constraints) == 1
        assert problem.constraints[0].kind == "eq"
        assert problem.constraints[0].function(first_closure) == pytest.approx(0.0, abs=1e-14)
        assert allow_singleton_agreement is False
        score = strict_objective(first_closure)
        return RepeatedSearchResult(first_closure, score, True, (score, score), 0.02, (None, None))

    monkeypatch.setattr(optimization, "PolicyEvaluator", lambda supplied_context, supplied_settings: evaluator)
    monkeypatch.setattr(optimization, "minimize_de_restarts", fake_de)
    monkeypatch.setattr(optimization, "fixed_total_starts", fake_starts)
    monkeypatch.setattr(optimization, "minimize_slsqp_multistart", fake_slsqp)

    result = optimization.optimize_objective_pair(context, settings, "cumulative_infections", r0_index=10)

    assert events == ["free_second", "construct_matched_total_starts", "matched_total_first"]
    second = result["second_opt"]
    first = result["matched_total_first_opt"]
    assert second["optimized_phase"] == "second"
    assert first["optimized_phase"] == "first"
    assert second["method"] == "repeated_de_then_slsqp"
    assert second["fixed_total_crosscheck_triggered"] is False
    assert first["method"] == "feasible_multistart_slsqp"
    assert second["closure_total"] == pytest.approx(shared_total)
    assert first["closure_total"] == pytest.approx(shared_total)
    assert first["resource_residual"] == pytest.approx(0.0, abs=1e-14)
    assert second["evaluation"]["closure"] == second_closure.tolist()
    assert first["evaluation"]["closure"] == first_closure.tolist()
    assert result["qc"] == {"passed": True, "warnings": []}
    json.dumps(result, allow_nan=False)

    cell = {
        "identity": {"objective": "cumulative_infections", "r0_index": 10, "r0": 2.0},
        "context": {
            "age_labels": list(EXPECTED_AGE_LABELS),
            "population_counts": context.population_counts.tolist(),
            "resource_weights": context.resource_weights.tolist(),
            "achieved_r0": context.achieved_r0,
            "transmission_scale": context.transmission_scale,
        },
        "result": result,
    }
    summary = _summary_row(cell)
    age_rows = _age_rows(cell)

    assert summary["second_opt_closure_school"] == pytest.approx(second_closure[0])
    assert summary["matched_total_first_opt_closure_other"] == pytest.approx(first_closure[2])
    assert summary["second_opt_first_cumulative_infections_absolute"] == pytest.approx(0.20 * context.total_population)
    assert summary["second_opt_second_cumulative_infections_absolute"] == pytest.approx(0.30 * context.total_population)
    assert summary["matched_total_first_opt_first_cumulative_infections_absolute"] == pytest.approx(0.10 * context.total_population)
    assert summary["matched_total_first_opt_second_cumulative_infections_absolute"] == pytest.approx(0.40 * context.total_population)
    assert len(age_rows) == 2 * 2 * len(EXPECTED_AGE_LABELS)
    assert {(row["policy"], row["phase"]) for row in age_rows} == {
        ("second_opt", "first"),
        ("second_opt", "second"),
        ("matched_total_first_opt", "first"),
        ("matched_total_first_opt", "second"),
    }


def test_dominating_matched_policy_triggers_same_total_second_refinement(monkeypatch):
    settings = load_settings()
    context = _synthetic_context()
    initial_free_closure = np.array([0.2, 0.4, 0.6])
    matched_first_closure = np.array([0.8, 0.4, 0.36])
    refined_second_closure = np.array([0.5, 0.6, 0.36])
    shared_total = float(context.resource_weights @ initial_free_closure)
    for closure in (matched_first_closure, refined_second_closure):
        assert float(context.resource_weights @ closure) == pytest.approx(shared_total)
    events: list[str] = []

    class DeterministicEvaluator:
        def evaluate(self, closure, *, strict=False):
            closure = np.asarray(closure, dtype=float)
            if np.allclose(closure, initial_free_closure):
                return _evaluation(context, closure, 0.20, 0.50)
            if np.allclose(closure, matched_first_closure):
                return _evaluation(context, closure, 0.10, 0.40)
            if np.allclose(closure, refined_second_closure):
                return _evaluation(context, closure, 0.16, 0.35)
            raise AssertionError(f"unexpected policy evaluation: {closure}")

        def objective(self, objective, phase, *, strict=False):
            phase_index = ("first", "second").index(phase)
            return lambda closure: self.evaluate(closure, strict=strict).normalized_totals[objective][phase_index]

    evaluator = DeterministicEvaluator()

    def fake_de(problem, *, seeds, strict_objective, de_options, local_options, agreement_tolerance):
        events.append("free_second")
        score = strict_objective(initial_free_closure)
        return RepeatedSearchResult(initial_free_closure, score, True, (score,) * len(seeds), 0.01, (None,) * len(seeds))

    def fake_starts(weights, total, *, initial, max_starts):
        np.testing.assert_allclose(weights, context.resource_weights)
        assert total == pytest.approx(shared_total)
        if len([event for event in events if event.startswith("starts_")]) == 0:
            events.append("starts_for_first")
            np.testing.assert_allclose(initial, initial_free_closure)
            return [initial_free_closure.copy(), matched_first_closure.copy()]
        events.append("starts_for_second_crosscheck")
        np.testing.assert_allclose(initial, matched_first_closure)
        starts = [matched_first_closure.copy(), refined_second_closure.copy()]
        np.testing.assert_allclose(starts[0], matched_first_closure)
        return starts

    slsqp_call_count = 0

    def fake_slsqp(problem, starts, *, strict_objective, local_options, agreement_tolerance, allow_singleton_agreement=False):
        nonlocal slsqp_call_count
        slsqp_call_count += 1
        assert len(problem.constraints) == 1
        assert problem.constraints[0].kind == "eq"
        assert allow_singleton_agreement is False
        if slsqp_call_count == 1:
            events.append("matched_total_first")
            np.testing.assert_allclose(starts[0], initial_free_closure)
            score = strict_objective(matched_first_closure)
            return RepeatedSearchResult(matched_first_closure, score, True, (score, score), 0.02, (None, None))
        events.append("fixed_total_second_crosscheck")
        np.testing.assert_allclose(starts[0], matched_first_closure)
        assert problem.constraints[0].function(refined_second_closure) == pytest.approx(0.0, abs=1e-14)
        score = strict_objective(refined_second_closure)
        return RepeatedSearchResult(refined_second_closure, score, True, (score, score + 1e-5), 0.03, (None, "retained valid candidate"))

    monkeypatch.setattr(optimization, "PolicyEvaluator", lambda supplied_context, supplied_settings: evaluator)
    monkeypatch.setattr(optimization, "minimize_de_restarts", fake_de)
    monkeypatch.setattr(optimization, "fixed_total_starts", fake_starts)
    monkeypatch.setattr(optimization, "minimize_slsqp_multistart", fake_slsqp)

    result = optimization.optimize_objective_pair(context, settings, "cumulative_infections", r0_index=10)

    assert events == [
        "free_second",
        "starts_for_first",
        "matched_total_first",
        "starts_for_second_crosscheck",
        "fixed_total_second_crosscheck",
    ]
    second = result["second_opt"]
    matched = result["matched_total_first_opt"]
    tolerance = settings.search.normalized_agreement_tolerance("cumulative_infections", context.total_population)
    assert second["fixed_total_crosscheck_triggered"] is True
    assert second["method"] == "repeated_de_then_slsqp_with_fixed_total_crosscheck"
    assert second["evaluation"]["closure"] == refined_second_closure.tolist()
    assert second["closure_total"] == pytest.approx(shared_total)
    assert matched["closure_total"] == pytest.approx(shared_total)
    assert second["resource_residual"] == pytest.approx(0.0, abs=1e-14)
    second_final = second["evaluation"]["phases"]["second"]["normalized_totals"]["cumulative_infections"]
    matched_final = matched["evaluation"]["phases"]["second"]["normalized_totals"]["cumulative_infections"]
    assert second_final <= matched_final + tolerance
    assert result["qc"] == {"passed": True, "warnings": []}

    assert second["fixed_total_crosscheck_start_count"] == 2
    assert second["initial_free_closure"] == initial_free_closure.tolist()
    assert second["initial_free_normalized_objective"] == pytest.approx(0.50)
    assert second["initial_free_absolute_objective"] == pytest.approx(0.50 * context.total_population)
    assert second["de_repeat_count"] == settings.search.de_repeats
    assert len(second["seeds"]) == settings.search.de_repeats
    assert len(second["run_best_scores"]) == settings.search.de_repeats + 2
    assert second["run_best_scores"][-2:] == pytest.approx([0.35, 0.35001])
    assert len(second["errors"]) == settings.search.de_repeats + 2
    assert second["errors"][-1] == "retained valid candidate"
    assert second["elapsed_seconds"] == pytest.approx(0.04)
    assert second["agreement_absolute_tolerance"] == 1.0
    assert second["agreement_normalized_tolerance"] == pytest.approx(tolerance)
    assert second["search_agreement"] is True
    json.dumps(result, allow_nan=False)
