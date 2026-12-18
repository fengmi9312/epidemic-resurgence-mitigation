"""Focused contracts for the formal fixed-total second-opt experiment."""

from __future__ import annotations

from dataclasses import replace
import json
from types import SimpleNamespace

import numpy as np
import pytest

from experiments.second_opt_dynamics import aggregate, optimization, run, validation
from experiments.second_opt_dynamics.configuration import OBJECTIVES, PROJECT_ROOT, load_settings
from experiments.second_opt_dynamics.storage import cell_identity, load_stage_cells, write_stage_shard
from experiments.second_wave_dynamics.model import ExperimentContext, PolicyEvaluation, build_experiment_context
from src.data_loaders import EXPECTED_AGE_LABELS
from src.final_state import EpidemicState, FinalStateParameters
from src.optimizers import RepeatedSearchResult


def _context(*, target_r0: float = 1.0) -> ExperimentContext:
    population_counts = np.arange(1.0, 9.0) * 1_000.0
    population_weights = population_counts / population_counts.sum()
    ifr = np.linspace(0.001, 0.08, 8)
    yll = np.linspace(0.02, 1.6, 8)
    return ExperimentContext(
        mixing=SimpleNamespace(region_name="Synthetic United States", contact_variant="reciprocal", age_labels=EXPECTED_AGE_LABELS),
        model=SimpleNamespace(),
        initial_state=EpidemicState(total=np.ones(8), susceptible=np.full(8, 0.998), removed=np.zeros(8)),
        open_parameters=FinalStateParameters(transmission_matrix=np.eye(8), effective_infectiousness=np.ones(8), memory_term=np.zeros(8)),
        population_counts=population_counts,
        population_weights=population_weights,
        ifr=ifr,
        yll_per_infection=yll,
        objective_weights={
            "cumulative_infections": population_weights,
            "deaths": population_weights * ifr,
            "yll": population_weights * yll,
        },
        resource_weights=np.array([0.2, 0.3, 0.5]),
        target_r0=target_r0,
        achieved_r0=target_r0,
        reference_r0_at_k1=1.25,
        transmission_scale=target_r0 / 1.25,
    )


def _evaluation(context: ExperimentContext, closure, *, offset: float = 0.0) -> PolicyEvaluation:
    closure = np.asarray(closure, dtype=float)
    first = np.linspace(0.01, 0.08, 8) + offset
    second = first + 0.02 + 0.001 * float(np.sum(closure**2))
    normalized = {
        objective: (float(weights @ first), float(weights @ second))
        for objective, weights in context.objective_weights.items()
    }
    absolute = {
        objective: tuple(context.total_population * value for value in values)
        for objective, values in normalized.items()
    }
    return PolicyEvaluation(closure.copy(), (first, second), normalized, absolute)


def _result(context: ExperimentContext, closure, target_total: float, *, objective: str = "cumulative_infections", agreement: bool = True) -> dict:
    evaluation = _evaluation(context, closure)
    closure = np.asarray(closure, dtype=float)
    selected_total = float(context.resource_weights @ closure)
    score = evaluation.normalized_totals[objective][1]
    return {
        "success": True,
        "status": "validated_consensus" if agreement else "validated_unresolved_consensus",
        "optimized_objective": objective,
        "optimized_phase": "second_after_reopening",
        "closure": closure.tolist(),
        "closure_total": selected_total,
        "target_closure_total": target_total,
        "resource_residual": selected_total - target_total,
        "normalized_objective": score,
        "absolute_objective": context.total_population * score,
        "method": "feasible_multistart_slsqp",
        "search_agreement": agreement,
        "agreement_absolute_tolerance": 1.0,
        "agreement_normalized_tolerance": 1.0 / context.total_population,
        "start_count": 2,
        "run_best_scores": [score, score],
        "errors": [None, None],
        "elapsed_seconds": 0.01,
        "phases": evaluation.as_dict(context)["phases"],
    }


def _cell(settings, context: ExperimentContext, result: dict, provenance: dict[str, str], *, total_index: int = 0) -> dict:
    return {
        "schema_version": "1.0",
        "stage": "second_opt",
        "status": "complete",
        "identity": cell_identity(settings, "cumulative_infections", 0, total_index),
        "provenance": provenance,
        "context": run._context_payload(context),
        "second_opt": result,
        "qc": {"passed": result["search_agreement"], "warnings": [] if result["search_agreement"] else ["second_opt_search_disagreement"]},
        "elapsed_seconds": 0.02,
        "completed_at_utc": "2026-09-08T00:00:00+00:00",
    }


def test_configuration_declares_complete_30603_cell_us_grid():
    settings = load_settings()

    assert settings.name == "second_opt_dynamics"
    assert settings.version == "v1"
    assert settings.region_code == "840"
    assert settings.contact_variant == "reciprocal"
    assert settings.objectives == OBJECTIVES == ("cumulative_infections", "deaths", "yll")
    assert settings.r0_values == tuple(round(1.0 + 0.1 * index, 12) for index in range(101))
    assert settings.closure_totals == tuple(round(0.01 * index, 12) for index in range(101))
    assert settings.expected_cell_count == 30_603
    assert settings.search.fixed_slsqp_start_count == 32
    assert settings.cell_block_size == 1
    assert settings.shard_cell_count == 64
    assert settings.output_root == PROJECT_ROOT / "outputs" / "second_opt_dynamics" / "v1"
    assert settings.log_root == PROJECT_ROOT / "logs" / "second_opt_dynamics" / "v1"


@pytest.mark.parametrize(("total_index", "expected"), ((0, np.zeros(3)), (100, np.ones(3))))
def test_endpoints_are_strict_singleton_direct_evaluations(monkeypatch, total_index, expected):
    context = _context(target_r0=1.0)
    settings = load_settings()
    calls = []

    class FakeEvaluator:
        def __init__(self, supplied_context, supplied_settings):
            assert supplied_context is context
            assert supplied_settings is settings

        def evaluate(self, closure, *, strict=False):
            calls.append((np.asarray(closure, dtype=float).copy(), strict))
            return _evaluation(context, closure)

    monkeypatch.setattr(optimization, "PolicyEvaluator", FakeEvaluator)
    result = optimization.optimize_second_opt(context, settings, "cumulative_infections", 0, total_index)

    assert len(calls) == 1
    np.testing.assert_allclose(calls[0][0], expected)
    assert calls[0][1] is True
    np.testing.assert_allclose(result["closure"], expected)
    assert result["closure_total"] == pytest.approx(settings.closure_totals[total_index])
    assert result["resource_residual"] == pytest.approx(0.0)
    assert result["method"] == "singleton_direct_evaluation"
    assert result["search_agreement"] is True
    assert result["start_count"] == 1
    assert tuple(result["phases"]) == ("first", "second")
    json.dumps(result, allow_nan=False)


def test_interior_search_uses_32_fixed_total_starts_and_second_phase_objective(monkeypatch):
    context = _context(target_r0=1.0)
    settings = load_settings()
    target = settings.closure_totals[50]
    solution = np.array([0.0, 0.0, 1.0])
    observed = {"objective_calls": []}

    class FakeEvaluator:
        def __init__(self, supplied_context, supplied_settings):
            assert supplied_context is context
            assert supplied_settings is settings

        def objective(self, objective, phase, *, strict=False):
            observed["objective_calls"].append((objective, phase, strict))
            return lambda closure: float(np.sum((np.asarray(closure) - solution) ** 2))

        def evaluate(self, closure, *, strict=False):
            observed["strict_evaluation"] = strict
            return _evaluation(context, closure)

    def fake_starts(weights, total, *, max_starts):
        np.testing.assert_allclose(weights, context.resource_weights)
        assert total == pytest.approx(target)
        observed["max_starts"] = max_starts
        return [np.full(3, target)] * max_starts

    def fake_minimize(problem, starts, *, strict_objective, local_options, agreement_tolerance, allow_singleton_agreement=False):
        observed["bounds"] = problem.bounds
        observed["constraint"] = problem.constraints[0]
        observed["local_options"] = local_options
        observed["agreement_tolerance"] = agreement_tolerance
        assert len(starts) == 32
        assert allow_singleton_agreement is False
        assert problem.objective(solution) == pytest.approx(0.0)
        assert strict_objective(solution) == pytest.approx(0.0)
        return RepeatedSearchResult(solution, 0.0, True, (0.0,) * 32, 0.01, (None,) * 32)

    monkeypatch.setattr(optimization, "PolicyEvaluator", FakeEvaluator)
    monkeypatch.setattr(optimization, "fixed_total_starts", fake_starts)
    monkeypatch.setattr(optimization, "minimize_slsqp_multistart", fake_minimize)
    result = optimization.optimize_second_opt(context, settings, "cumulative_infections", 0, 50)

    assert observed["max_starts"] == 32
    assert observed["objective_calls"] == [
        ("cumulative_infections", "second", False),
        ("cumulative_infections", "second", True),
    ]
    assert observed["bounds"] == ((0.0, 1.0),) * 3
    assert observed["constraint"].kind == "eq"
    assert observed["constraint"].function(solution) == pytest.approx(0.0)
    np.testing.assert_allclose(observed["constraint"].gradient(solution), context.resource_weights)
    assert observed["local_options"] == {"maxiter": 200, "ftol": 1e-11, "eps": 1e-7}
    assert observed["agreement_tolerance"] == pytest.approx(1.0 / context.total_population)
    assert observed["strict_evaluation"] is True
    assert result["target_closure_total"] == pytest.approx(target)
    assert result["closure_total"] == pytest.approx(target)
    assert result["resource_residual"] == pytest.approx(0.0)
    assert result["start_count"] == 32
    assert result["optimized_phase"] == "second_after_reopening"
    assert tuple(result["phases"]) == ("first", "second")
    json.dumps(result, allow_nan=False)


def test_run_cell_envelope_records_search_disagreement_as_a_warning(monkeypatch):
    settings = load_settings()
    context = _context(target_r0=1.0)
    second_opt = _result(context, [0.0, 0.0, 1.0], 0.5, agreement=False)
    monkeypatch.setattr(run, "_WORKER_SETTINGS", settings)
    monkeypatch.setattr(run, "_CONFIG_SHA256", "config")
    monkeypatch.setattr(run, "_CODE_SHA256", "code")
    monkeypatch.setattr(run, "_context", lambda _index: context)
    monkeypatch.setattr(run, "optimize_second_opt", lambda *_args: second_opt)

    cell = run._compute_second_opt(("cumulative_infections", 0, 50))

    assert cell["schema_version"] == "1.0"
    assert cell["stage"] == "second_opt"
    assert cell["status"] == "complete"
    assert cell["identity"] == cell_identity(settings, "cumulative_infections", 0, 50)
    assert cell["provenance"] == {"config_sha256": "config", "code_sha256": "code"}
    assert cell["second_opt"] is second_opt
    assert cell["qc"] == {"passed": False, "warnings": ["second_opt_search_disagreement"]}
    assert cell["context"]["age_labels"] == list(EXPECTED_AGE_LABELS)
    json.dumps(cell, allow_nan=False)


def test_run_cell_envelope_warns_when_every_local_run_reports_an_error(monkeypatch):
    settings = load_settings()
    context = _context(target_r0=1.0)
    second_opt = _result(context, [0.0, 0.0, 1.0], 0.5)
    second_opt["start_count"] = len(optimization.fixed_total_starts(context.resource_weights, 0.5, max_starts=settings.search.fixed_slsqp_start_count))
    second_opt["run_best_scores"] = [second_opt["normalized_objective"]] * second_opt["start_count"]
    second_opt["errors"] = ["SLSQP did not converge"] * second_opt["start_count"]
    monkeypatch.setattr(run, "_WORKER_SETTINGS", settings)
    monkeypatch.setattr(run, "_CONFIG_SHA256", "config")
    monkeypatch.setattr(run, "_CODE_SHA256", "code")
    monkeypatch.setattr(run, "_context", lambda _index: context)
    monkeypatch.setattr(run, "optimize_second_opt", lambda *_args: second_opt)

    cell = run._compute_second_opt(("cumulative_infections", 0, 50))

    assert cell["qc"] == {"passed": False, "warnings": ["second_opt_all_runs_reported_errors"]}
    monkeypatch.setattr(validation, "_SETTINGS", settings)
    monkeypatch.setattr(validation, "_CONFIG_SHA256", "config")
    monkeypatch.setattr(validation, "_CODE_SHA256", "code")

    class StrictEvaluator:
        def evaluate(self, closure, *, strict=False):
            assert strict is True
            return _evaluation(context, closure)

    errors, warnings = validation._validate_cell(cell, context, StrictEvaluator(), "cumulative_infections", 0, 50)
    assert errors == []
    assert warnings == ["second_opt_all_runs_reported_errors"]


def test_storage_round_trip_rejects_stale_provenance_and_identity(tmp_path):
    settings = replace(load_settings(), output_root=tmp_path / "outputs", log_root=tmp_path / "logs")
    context = _context(target_r0=1.0)
    provenance = {"config_sha256": "config", "code_sha256": "code"}
    result = _result(context, np.zeros(3), 0.0)
    cell = _cell(settings, context, result, provenance)

    path = write_stage_shard(settings, "second_opt", 0, 1, 0, [cell], "config", "code")
    assert path.is_file()
    assert load_stage_cells(settings, "second_opt", "config", "code") == {("cumulative_infections", 0, 0): cell}
    with pytest.raises(ValueError, match="provenance"):
        load_stage_cells(settings, "second_opt", "stale-config", "code")

    invalid_settings = replace(settings, output_root=tmp_path / "invalid")
    invalid_cell = _cell(invalid_settings, context, result, provenance)
    invalid_cell["identity"] = {**invalid_cell["identity"], "r0": 1.1}
    write_stage_shard(invalid_settings, "second_opt", 0, 1, 0, [invalid_cell], "config", "code")
    with pytest.raises(ValueError, match="identity does not match"):
        load_stage_cells(invalid_settings, "second_opt", "config", "code")


def test_cell_validation_gate_binds_the_input_manifest(tmp_path, monkeypatch):
    settings = load_settings()
    receipt_path = tmp_path / "second_opt_validation.json"
    shards = {"file_count": 480, "bytes": 123, "sha256": "shards"}
    inputs = [{"name": "mixing_dataset", "sha256": "inputs"}]
    versions = {"python": "test", "numpy": "test", "scipy": "test"}
    monkeypatch.setattr(aggregate, "_input_manifest", lambda _settings: inputs)
    monkeypatch.setattr(aggregate, "runtime_versions", lambda: versions)
    record = {
        "study": settings.name,
        "version": settings.version,
        "stage": "second_opt",
        "status": "valid",
        "expected_cell_count": settings.expected_cell_count,
        "validated_cell_count": settings.expected_cell_count,
        "error_count": 0,
        "config_sha256": "config",
        "code_sha256": "code",
        "runtime_versions": versions,
        "inputs": inputs,
        "shards": shards,
    }
    receipt_path.write_text(json.dumps(record), encoding="utf-8")

    assert aggregate._validation_record(receipt_path, {"valid"}, settings, "second_opt", "config", "code", shards) == record
    receipt_path.write_text(json.dumps({**record, "inputs": [{"name": "mixing_dataset", "sha256": "stale"}]}), encoding="utf-8")
    with pytest.raises(RuntimeError, match="stale or incompatible"):
        aggregate._validation_record(receipt_path, {"valid"}, settings, "second_opt", "config", "code", shards)


def test_aggregate_rows_have_complete_schema_and_two_eight_age_phases(tmp_path):
    settings = replace(
        load_settings(),
        objectives=("cumulative_infections",),
        r0_values=(1.0,),
        closure_totals=(0.5,),
        output_root=tmp_path / "outputs",
        log_root=tmp_path / "logs",
    )
    context = _context(target_r0=1.0)
    result = _result(context, [0.0, 0.0, 1.0], 0.5)
    cell = _cell(settings, context, result, {"config_sha256": "config", "code_sha256": "code"})
    cells = {("cumulative_infections", 0, 0): cell}

    summary_rows = list(aggregate._summary_rows(settings, cells))
    age_rows = list(aggregate._age_rows(settings, cells))

    assert len(summary_rows) == 1
    assert set(summary_rows[0]) == set(aggregate._summary_fieldnames())
    assert len(age_rows) == 16
    assert {row["phase"] for row in age_rows} == {"first", "second_after_reopening"}
    assert {row["age_group"] for row in age_rows} == set(EXPECTED_AGE_LABELS)
    assert all(set(row) == set(aggregate.AGE_FIELDS) for row in age_rows)


def test_real_us_r0_one_endpoint_and_single_cell_strict_validation(monkeypatch):
    validation = pytest.importorskip("experiments.second_opt_dynamics.validation")
    settings = load_settings()
    missing = [path for path in settings.input_paths.values() if not path.is_file()]
    if missing:
        pytest.skip("formal United States inputs are not present in this checkout")
    context = build_experiment_context(settings, 1.0)
    second_opt = optimization.optimize_second_opt(context, settings, "cumulative_infections", 0, 0)
    provenance = {"config_sha256": "config", "code_sha256": "code"}
    cell = _cell(settings, context, second_opt, provenance)

    assert second_opt["method"] == "singleton_direct_evaluation"
    assert second_opt["closure"] == [0.0, 0.0, 0.0]
    assert second_opt["closure_total"] == 0.0
    monkeypatch.setattr(validation, "_SETTINGS", settings)
    monkeypatch.setattr(validation, "_CONFIG_SHA256", "config")
    monkeypatch.setattr(validation, "_CODE_SHA256", "code")
    evaluator = validation.PolicyEvaluator(context, settings)
    assert validation._validate_cell(cell, context, evaluator, "cumulative_infections", 0, 0) == ([], [])
