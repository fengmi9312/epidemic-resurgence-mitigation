"""Fast workflow contracts for the formal free-screening experiment."""

from __future__ import annotations

import copy
import io
import json
import logging
from types import SimpleNamespace

import numpy as np
import pytest

from experiments.free_screening_dynamics import model as free_screening_model
from experiments.free_screening_dynamics import optimization, run, validation
from experiments.free_screening_dynamics.configuration import PROJECT_ROOT, load_settings
from experiments.free_screening_dynamics.model import ExperimentContext, PolicyEvaluation
from experiments.free_screening_dynamics.run import CELL_SCHEMA_VERSION, _age_rows, _identity, _summary_row
from experiments.free_screening_dynamics.validation import validate_cell
from src.data_loaders import EXPECTED_AGE_LABELS
from src.optimizers import RepeatedSearchResult, fixed_total_screening_starts


SCREENING_WEIGHTS = np.array([0.1, 0.2, 0.3, 0.4])
SECOND_RATES = np.array([0.2, 0.4, 0.6, 0.8])
MATCHED_RATES = np.array([0.6, 0.2, 0.6, 0.8])
REFINED_RATES = np.array([0.2, 0.6, 0.6, 0.7])


def _synthetic_context(*, target_r0: float = 2.0) -> ExperimentContext:
    population_counts = np.arange(1.0, 9.0) * 1_000.0
    population_weights = population_counts / population_counts.sum()
    ifr = np.linspace(0.001, 0.08, 8)
    yll = np.linspace(0.02, 1.6, 8)
    return ExperimentContext(
        mixing=SimpleNamespace(region_name="Synthetic United States", contact_variant="reciprocal", age_labels=EXPECTED_AGE_LABELS),
        model=None,
        initial_state=None,
        open_parameters=None,
        population_counts=population_counts,
        population_weights=population_weights,
        ifr=ifr,
        yll_per_infection=yll,
        objective_weights={
            "cumulative_infections": population_weights,
            "deaths": population_weights * ifr,
            "yll": population_weights * yll,
        },
        screening_group_labels=("0-19", "20-39", "40-59", "60+"),
        model_age_to_screening_group=np.array([0, 0, 1, 1, 2, 2, 3, 3]),
        screening_resource_weights=SCREENING_WEIGHTS.copy(),
        screening_weibull_shape=3.0,
        screening_weibull_scale_days=2.6153859309891234,
        target_r0=target_r0,
        achieved_r0=target_r0,
        reference_r0_at_k1=1.25,
        transmission_scale=target_r0 / 1.25,
    )


def _evaluation(context: ExperimentContext, rates, first_fraction: float, second_fraction: float) -> PolicyEvaluation:
    states = (np.full(8, first_fraction), np.full(8, second_fraction))
    normalized = {objective: tuple(float(weights @ state) for state in states) for objective, weights in context.objective_weights.items()}
    absolute = {objective: tuple(context.total_population * value for value in values) for objective, values in normalized.items()}
    return PolicyEvaluation(np.asarray(rates, dtype=float), states, normalized, absolute)


def _policy_payload(context: ExperimentContext, rates, phase: str, first_fraction: float, second_fraction: float) -> dict:
    settings = load_settings()
    evaluation = _evaluation(context, rates, first_fraction, second_fraction)
    phase_index = ("first", "second").index(phase)
    normalized = evaluation.normalized_totals["cumulative_infections"][phase_index]
    return {
        "optimized_objective": "cumulative_infections",
        "optimized_phase": phase,
        "screening_total": float(context.screening_resource_weights @ np.asarray(rates, dtype=float)),
        "resource_residual": 0.0,
        "normalized_objective": normalized,
        "absolute_objective": context.total_population * normalized,
        "search_agreement": True,
        "run_best_scores": [normalized, normalized],
        "errors": [None, None],
        "elapsed_seconds": 0.01,
        "agreement_absolute_tolerance": settings.search.agreement_absolute_tolerances["cumulative_infections"],
        "agreement_normalized_tolerance": settings.search.normalized_agreement_tolerance("cumulative_infections", context.total_population),
        "method": "synthetic",
        "evaluation": evaluation.as_dict(context),
    }


def _valid_result(context: ExperimentContext) -> dict:
    return {
        "objective": "cumulative_infections",
        "second_opt": _policy_payload(context, SECOND_RATES, "second", 0.20, 0.30),
        "matched_total_first_opt": _policy_payload(context, MATCHED_RATES, "first", 0.10, 0.40),
        "qc": {"passed": True, "warnings": []},
        "elapsed_seconds": 0.02,
    }


def _context_payload(context: ExperimentContext) -> dict:
    return {
        "region_name": context.mixing.region_name,
        "contact_variant": context.mixing.contact_variant,
        "age_labels": list(context.mixing.age_labels),
        "population_counts": context.population_counts.tolist(),
        "population_weights": context.population_weights.tolist(),
        "ifr": context.ifr.tolist(),
        "expected_yll_per_infection_years": context.yll_per_infection.tolist(),
        "screening_group_labels": list(context.screening_group_labels),
        "model_age_to_screening_group": context.model_age_to_screening_group.tolist(),
        "screening_resource_weights": context.screening_resource_weights.tolist(),
        "screening_weibull_shape": context.screening_weibull_shape,
        "screening_weibull_scale_days": context.screening_weibull_scale_days,
        "target_r0": context.target_r0,
        "achieved_r0": context.achieved_r0,
        "reference_r0_at_k1": context.reference_r0_at_k1,
        "transmission_scale": context.transmission_scale,
    }


def test_fixed_total_screening_starts_cover_the_four_dimensional_feasible_polytope():
    shared_total = float(SCREENING_WEIGHTS @ SECOND_RATES)

    starts = fixed_total_screening_starts(SCREENING_WEIGHTS, shared_total, initial=MATCHED_RATES, max_starts=32)

    np.testing.assert_allclose(starts[0], MATCHED_RATES)
    assert 2 < len(starts) <= 32
    assert any(np.allclose(start, np.full(4, shared_total)) for start in starts)
    assert all(start.shape == (4,) for start in starts)
    assert all(np.all((start >= 0.0) & (start <= 1.0)) for start in starts)
    assert all(float(SCREENING_WEIGHTS @ start) == pytest.approx(shared_total, abs=1e-9) for start in starts)
    assert len({tuple(np.round(start, 12)) for start in starts}) == len(starts)
    np.testing.assert_array_equal(fixed_total_screening_starts(SCREENING_WEIGHTS, 0.0), [np.zeros(4)])
    np.testing.assert_array_equal(fixed_total_screening_starts(SCREENING_WEIGHTS, 1.0), [np.ones(4)])


def test_free_second_then_matched_total_first_uses_four_controls_and_serializes_full_contract(monkeypatch):
    settings = load_settings()
    context = _synthetic_context()
    shared_total = float(context.screening_resource_weights @ SECOND_RATES)
    assert context.screening_resource_weights @ MATCHED_RATES == pytest.approx(shared_total)
    events: list[str] = []

    class DeterministicEvaluator:
        def evaluate(self, rates, *, strict=False):
            rates = np.asarray(rates, dtype=float)
            if np.allclose(rates, SECOND_RATES):
                return _evaluation(context, rates, 0.20, 0.30)
            if np.allclose(rates, MATCHED_RATES):
                return _evaluation(context, rates, 0.10, 0.40)
            raise AssertionError(f"unexpected screening policy: {rates}")

        def objective(self, objective, phase, *, strict=False):
            phase_index = ("first", "second").index(phase)
            return lambda rates: self.evaluate(rates, strict=strict).normalized_totals[objective][phase_index]

    evaluator = DeterministicEvaluator()

    def fake_de(problem, *, seeds, strict_objective, de_options, local_options, agreement_tolerance):
        events.append("free_second")
        assert problem.initial.shape == (4,)
        np.testing.assert_allclose(problem.initial, np.full(4, 0.5))
        assert tuple(problem.bounds) == optimization.BOUNDS == ((0.0, 1.0),) * 4
        assert problem.constraints == ()
        assert len(seeds) == settings.search.de_repeats
        assert len(set(seeds)) == len(seeds)
        score = strict_objective(SECOND_RATES)
        return RepeatedSearchResult(SECOND_RATES, score, True, (score,) * len(seeds), 0.01, (None,) * len(seeds))

    def fake_starts(weights, total, *, initial, max_starts):
        events.append("matched_starts")
        np.testing.assert_allclose(weights, context.screening_resource_weights)
        np.testing.assert_allclose(initial, SECOND_RATES)
        assert total == pytest.approx(shared_total)
        assert max_starts == settings.search.slsqp_start_count
        return [SECOND_RATES.copy(), MATCHED_RATES.copy()]

    def fake_slsqp(problem, starts, *, strict_objective, local_options, agreement_tolerance, allow_singleton_agreement):
        events.append("matched_first")
        assert len(starts) == 2
        assert len(problem.constraints) == 1
        constraint = problem.constraints[0]
        assert constraint.kind == "eq"
        assert constraint.function(MATCHED_RATES) == pytest.approx(0.0, abs=1e-14)
        np.testing.assert_allclose(constraint.gradient(MATCHED_RATES), context.screening_resource_weights)
        assert allow_singleton_agreement is False
        score = strict_objective(MATCHED_RATES)
        return RepeatedSearchResult(MATCHED_RATES, score, True, (score, score), 0.02, (None, None))

    monkeypatch.setattr(optimization, "PolicyEvaluator", lambda supplied_context, supplied_settings: evaluator)
    monkeypatch.setattr(optimization, "minimize_de_restarts", fake_de)
    monkeypatch.setattr(optimization, "fixed_total_screening_starts", fake_starts)
    monkeypatch.setattr(optimization, "minimize_slsqp_multistart", fake_slsqp)

    result = optimization.optimize_objective_pair(context, settings, "cumulative_infections", r0_index=10)

    assert events == ["free_second", "matched_starts", "matched_first"]
    second = result["second_opt"]
    first = result["matched_total_first_opt"]
    assert second["optimized_phase"] == "second"
    assert first["optimized_phase"] == "first"
    assert second["fixed_total_crosscheck_triggered"] is False
    assert second["screening_total"] == pytest.approx(shared_total)
    assert first["screening_total"] == pytest.approx(shared_total)
    assert first["resource_residual"] == pytest.approx(0.0, abs=1e-14)
    assert second["evaluation"]["screening_rates"] == SECOND_RATES.tolist()
    assert first["evaluation"]["screening_rates"] == MATCHED_RATES.tolist()
    assert tuple(second["evaluation"]["phases"]) == ("first", "second")
    assert result["qc"] == {"passed": True, "warnings": []}
    json.dumps(result, allow_nan=False)


def test_dominating_matched_policy_triggers_same_total_second_refinement(monkeypatch):
    settings = load_settings()
    context = _synthetic_context()
    shared_total = float(context.screening_resource_weights @ SECOND_RATES)
    assert context.screening_resource_weights @ MATCHED_RATES == pytest.approx(shared_total)
    assert context.screening_resource_weights @ REFINED_RATES == pytest.approx(shared_total)
    events: list[str] = []

    class DeterministicEvaluator:
        def evaluate(self, rates, *, strict=False):
            rates = np.asarray(rates, dtype=float)
            if np.allclose(rates, SECOND_RATES):
                return _evaluation(context, rates, 0.20, 0.50)
            if np.allclose(rates, MATCHED_RATES):
                return _evaluation(context, rates, 0.10, 0.40)
            if np.allclose(rates, REFINED_RATES):
                return _evaluation(context, rates, 0.16, 0.35)
            raise AssertionError(f"unexpected screening policy: {rates}")

        def objective(self, objective, phase, *, strict=False):
            phase_index = ("first", "second").index(phase)
            return lambda rates: self.evaluate(rates, strict=strict).normalized_totals[objective][phase_index]

    evaluator = DeterministicEvaluator()

    def fake_de(problem, *, seeds, strict_objective, de_options, local_options, agreement_tolerance):
        events.append("free_second")
        score = strict_objective(SECOND_RATES)
        return RepeatedSearchResult(SECOND_RATES, score, True, (score,) * len(seeds), 0.01, (None,) * len(seeds))

    start_call = 0

    def fake_starts(weights, total, *, initial, max_starts):
        nonlocal start_call
        start_call += 1
        np.testing.assert_allclose(weights, context.screening_resource_weights)
        assert total == pytest.approx(shared_total)
        if start_call == 1:
            events.append("starts_for_first")
            np.testing.assert_allclose(initial, SECOND_RATES)
            return [SECOND_RATES.copy(), MATCHED_RATES.copy()]
        events.append("starts_for_second_crosscheck")
        np.testing.assert_allclose(initial, MATCHED_RATES)
        return [MATCHED_RATES.copy(), REFINED_RATES.copy()]

    slsqp_call = 0

    def fake_slsqp(problem, starts, *, strict_objective, local_options, agreement_tolerance, allow_singleton_agreement):
        nonlocal slsqp_call
        slsqp_call += 1
        assert len(problem.constraints) == 1
        if slsqp_call == 1:
            events.append("matched_first")
            score = strict_objective(MATCHED_RATES)
            return RepeatedSearchResult(MATCHED_RATES, score, True, (score, score), 0.02, (None, None))
        events.append("fixed_total_second_crosscheck")
        assert problem.constraints[0].function(REFINED_RATES) == pytest.approx(0.0, abs=1e-14)
        score = strict_objective(REFINED_RATES)
        return RepeatedSearchResult(REFINED_RATES, score, True, (score, score + 1e-5), 0.03, (None, "retained valid candidate"))

    monkeypatch.setattr(optimization, "PolicyEvaluator", lambda supplied_context, supplied_settings: evaluator)
    monkeypatch.setattr(optimization, "minimize_de_restarts", fake_de)
    monkeypatch.setattr(optimization, "fixed_total_screening_starts", fake_starts)
    monkeypatch.setattr(optimization, "minimize_slsqp_multistart", fake_slsqp)

    result = optimization.optimize_objective_pair(context, settings, "cumulative_infections", r0_index=10)

    assert events == ["free_second", "starts_for_first", "matched_first", "starts_for_second_crosscheck", "fixed_total_second_crosscheck"]
    second = result["second_opt"]
    assert second["fixed_total_crosscheck_triggered"] is True
    assert second["method"] == "repeated_de_then_slsqp_with_fixed_total_crosscheck"
    assert second["evaluation"]["screening_rates"] == REFINED_RATES.tolist()
    assert second["screening_total"] == pytest.approx(shared_total)
    assert second["resource_residual"] == pytest.approx(0.0, abs=1e-14)
    assert second["initial_free_screening_rates"] == SECOND_RATES.tolist()
    assert second["initial_free_normalized_objective"] == pytest.approx(0.50)
    assert second["fixed_total_crosscheck_start_count"] == 2
    assert len(second["run_best_scores"]) == settings.search.de_repeats + 2
    assert second["errors"][-1] == "retained valid candidate"
    assert result["qc"] == {"passed": True, "warnings": []}


def test_aggregate_rows_preserve_both_policies_both_phases_and_all_age_distributions():
    context = _synthetic_context()
    cell = {
        "identity": {"objective": "cumulative_infections", "r0_index": 10, "r0": 2.0},
        "context": _context_payload(context),
        "result": _valid_result(context),
    }

    summary = _summary_row(cell)
    age_rows = _age_rows(cell)

    assert len(summary) == 56
    assert summary["screening_resource_weight_0_19"] == pytest.approx(0.1)
    assert summary["second_opt_screening_60_plus"] == pytest.approx(0.8)
    assert summary["matched_total_first_opt_screening_0_19"] == pytest.approx(0.6)
    assert summary["second_opt_first_cumulative_infections_absolute"] == pytest.approx(0.20 * context.total_population)
    assert summary["second_opt_second_cumulative_infections_absolute"] == pytest.approx(0.30 * context.total_population)
    assert summary["matched_total_first_opt_first_cumulative_infections_absolute"] == pytest.approx(0.10 * context.total_population)
    assert summary["matched_total_first_opt_second_cumulative_infections_absolute"] == pytest.approx(0.40 * context.total_population)
    assert len(age_rows) == 2 * 2 * len(EXPECTED_AGE_LABELS) == 32
    assert set(age_rows[0]) == {
        "objective",
        "r0_index",
        "r0",
        "policy",
        "phase",
        "age_index",
        "age_group",
        "population_count",
        "cumulative_infection_fraction",
        "cumulative_infections",
        "expected_deaths",
        "expected_yll",
    }
    assert {(row["policy"], row["phase"]) for row in age_rows} == {
        ("second_opt", "first"),
        ("second_opt", "second"),
        ("matched_total_first_opt", "first"),
        ("matched_total_first_opt", "second"),
    }


def test_validate_cell_accepts_a_replayable_cell_and_detects_policy_and_outcome_tampering():
    settings = load_settings()
    context = _synthetic_context(target_r0=settings.r0_values[10])
    result = _valid_result(context)
    cell = {
        "schema_version": CELL_SCHEMA_VERSION,
        "status": "complete",
        "identity": _identity(settings, "cumulative_infections", 10),
        "provenance": {"config_sha256": "config", "code_sha256": "code"},
        "context": _context_payload(context),
        "result": result,
        "completed_at_utc": "2026-09-08T00:00:00+00:00",
    }

    class StrictEvaluator:
        def __init__(self):
            self.context = context

        def evaluate(self, rates, *, strict=False):
            rates = np.asarray(rates, dtype=float)
            if np.allclose(rates, SECOND_RATES):
                return _evaluation(context, rates, 0.20, 0.30)
            if np.allclose(rates, MATCHED_RATES):
                return _evaluation(context, rates, 0.10, 0.40)
            raise ValueError("unknown synthetic policy")

    errors, warnings = validate_cell(
        cell,
        settings,
        "cumulative_infections",
        10,
        "config",
        "code",
        expected_context=context,
        strict_evaluator=StrictEvaluator(),
    )
    assert errors == []
    assert warnings == []

    policy_tamper = copy.deepcopy(cell)
    policy_tamper["result"]["second_opt"]["evaluation"]["screening_rates"][0] = 1.2
    errors, _ = validate_cell(policy_tamper, settings, "cumulative_infections", 10, "config", "code", expected_context=context, strict_evaluator=StrictEvaluator())
    assert any("screening_rates leave [0, 1]" in error for error in errors)

    outcome_tamper = copy.deepcopy(cell)
    outcome_tamper["result"]["matched_total_first_opt"]["evaluation"]["phases"]["first"]["cumulative_infection_fraction_by_age"][0] += 0.05
    errors, _ = validate_cell(outcome_tamper, settings, "cumulative_infections", 10, "config", "code", expected_context=context, strict_evaluator=StrictEvaluator())
    assert any("age distribution is inconsistent" in error for error in errors)
    assert any("fails strict scientific replay" in error for error in errors)


def test_partial_runner_returns_nonzero_without_writing_files(monkeypatch):
    settings = SimpleNamespace(
        name="free_screening_dynamics",
        version="v5",
        region_code="840",
        objectives=("cumulative_infections",),
        r0_values=(1.0,),
        expected_cell_count=1,
        default_workers=1,
        thread_environment={},
        output_root=PROJECT_ROOT / "tests",
        log_root=PROJECT_ROOT / "tests",
        config_path=PROJECT_ROOT / "config" / "experiments" / "free_screening_dynamics_v5.json",
        metadata_filename="__free_screening_test_metadata_must_not_exist__.json",
    )
    captured: list[dict] = []

    monkeypatch.setattr(run, "load_settings", lambda path: settings)
    monkeypatch.setattr(run, "sha256_file", lambda path: "config")
    monkeypatch.setattr(run, "code_sha256", lambda path: "code")
    monkeypatch.setattr(run, "_input_manifest", lambda supplied_settings: [])
    monkeypatch.setattr(run, "_runtime_provenance", lambda workers: {"workers": workers})
    monkeypatch.setattr(run, "_run_cell", lambda *args: {"elapsed_seconds": 0.0, "qc_passed": True, "r0": 1.0})
    monkeypatch.setattr(run, "_read_cells", lambda *args: [])
    monkeypatch.setattr(run, "aggregate", lambda supplied_settings, cells: {"summary_rows": 0, "age_distribution_rows": 0})
    monkeypatch.setattr(run, "cell_path", lambda output_root, objective, r0: PROJECT_ROOT / "tests" / "__free_screening_test_cell_must_not_exist__.json")
    monkeypatch.setattr(run, "write_json_atomic", lambda path, value: captured.append(copy.deepcopy(value)))
    monkeypatch.setattr(logging, "FileHandler", lambda *args, **kwargs: logging.NullHandler())

    exit_code = run.main(["--workers", "1"])

    assert exit_code == 1
    assert captured[0]["status"] == "running"
    assert captured[-1]["status"] == "partial"
    assert captured[-1]["compatible_cell_count"] == 0
    assert captured[-1]["expected_cell_count"] == 1


def test_validate_output_reports_a_structurally_invalid_cell_without_crashing(monkeypatch):
    context = _synthetic_context(target_r0=1.0)
    settings = SimpleNamespace(
        name="free_screening_dynamics",
        version="v5",
        region_code="840",
        objectives=("cumulative_infections",),
        r0_values=(1.0,),
        expected_cell_count=1,
        output_root=PROJECT_ROOT / "tests",
        config_path=PROJECT_ROOT / "config" / "experiments" / "free_screening_dynamics_v5.json",
        summary_filename="__free_screening_summary_must_not_exist__.csv",
        age_distribution_filename="__free_screening_age_must_not_exist__.csv",
        metadata_filename="__free_screening_validation_metadata_must_not_exist__.json",
        input_paths={},
        search=load_settings().search,
    )
    malformed_cell = {
        "schema_version": CELL_SCHEMA_VERSION,
        "status": "complete",
        "identity": {
            "study": "free_screening_dynamics",
            "version": "v5",
            "region_code": "840",
            "objective": "cumulative_infections",
            "r0_index": 0,
            "r0_key": 10,
            "r0": 1.0,
        },
        "provenance": {"config_sha256": "config", "code_sha256": "code"},
        "context": _context_payload(context),
        "result": {"objective": "cumulative_infections", "qc": {"passed": True, "warnings": []}},
    }

    class InMemoryCellPath:
        def is_file(self):
            return True

        def open(self, *args, **kwargs):
            return io.StringIO(json.dumps(malformed_cell))

    aggregate_row_counts: list[int] = []

    def fake_validate_csv(path, expected_rows, label, errors):
        aggregate_row_counts.append(len(expected_rows))
        return None

    monkeypatch.setattr(validation, "load_settings", lambda path: settings)
    monkeypatch.setattr(validation, "sha256_file", lambda path: "config")
    monkeypatch.setattr(validation, "code_sha256", lambda path: "code")
    monkeypatch.setattr(validation, "cell_path", lambda output_root, objective, r0: InMemoryCellPath())
    monkeypatch.setattr(validation, "_validate_csv", fake_validate_csv)
    monkeypatch.setattr(free_screening_model, "build_experiment_context", lambda supplied_settings, r0: context)
    monkeypatch.setattr(free_screening_model, "PolicyEvaluator", lambda supplied_context, supplied_settings: object())

    receipt = validation.validate_output(settings.config_path)

    assert receipt["status"] == "invalid"
    assert receipt["cell_count"] == 0
    assert aggregate_row_counts == [0, 0]
    assert any("result.second_opt is missing" in error for error in receipt["errors"])
    assert any("result.matched_total_first_opt is missing" in error for error in receipt["errors"])
