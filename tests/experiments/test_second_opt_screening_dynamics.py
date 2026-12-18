"""Focused contracts for fixed-total second-opt screening."""

from __future__ import annotations

from dataclasses import replace
import json
from types import SimpleNamespace

import numpy as np
import pytest

from experiments.free_screening_dynamics.model import ExperimentContext, PolicyEvaluation, build_experiment_context
from experiments.second_opt_screening_dynamics import aggregate, optimization, run, validation
from experiments.second_opt_screening_dynamics.configuration import OBJECTIVES, PROJECT_ROOT, load_settings
from experiments.second_opt_screening_dynamics.storage import cell_identity, load_stage_cells, write_stage_shard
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
        screening_group_labels=("0-19", "20-39", "40-59", "60+"),
        model_age_to_screening_group=np.repeat(np.arange(4), 2),
        screening_resource_weights=np.array([0.2, 0.3, 0.1, 0.4]),
        screening_weibull_shape=3.0,
        screening_weibull_scale_days=2.6153859309891234,
        target_r0=target_r0,
        achieved_r0=target_r0,
        reference_r0_at_k1=1.25,
        transmission_scale=target_r0 / 1.25,
    )


def _evaluation(context: ExperimentContext, rates, *, offset: float = 0.0) -> PolicyEvaluation:
    rates = np.asarray(rates, dtype=float)
    first = np.linspace(0.01, 0.08, 8) + offset
    second = first + 0.02 + 0.001 * float(np.sum(rates**2))
    normalized = {objective: (float(weights @ first), float(weights @ second)) for objective, weights in context.objective_weights.items()}
    absolute = {objective: tuple(context.total_population * value for value in values) for objective, values in normalized.items()}
    return PolicyEvaluation(rates.copy(), (first, second), normalized, absolute)


def _result(context: ExperimentContext, rates, target_total: float, *, agreement: bool = True) -> dict:
    evaluation = _evaluation(context, rates)
    rates = np.asarray(rates, dtype=float)
    selected_total = float(context.screening_resource_weights @ rates)
    score = evaluation.normalized_totals["cumulative_infections"][1]
    return {
        "success": True,
        "status": "validated_consensus" if agreement else "validated_unresolved_consensus",
        "optimized_objective": "cumulative_infections",
        "optimized_phase": "second_after_screening_withdrawal",
        "screening_rates": rates.tolist(),
        "screening_total": selected_total,
        "target_screening_total": target_total,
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


def _cell(settings, context: ExperimentContext, result: dict, provenance: dict[str, str], *, total_index: int = 50) -> dict:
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


def test_configuration_declares_complete_screening_grid_and_weibull_contract():
    settings = load_settings()

    assert settings.name == "second_opt_screening_dynamics"
    assert settings.version == "v5"
    assert settings.r0_values == tuple(round(1.0 + 0.1 * index, 12) for index in range(101))
    assert settings.screening_totals == tuple(round(0.01 * index, 12) for index in range(101))
    assert settings.expected_cell_count == 30_603
    assert settings.search.fixed_slsqp_start_count == 32
    assert settings.screening.group_labels == ("0-19", "20-39", "40-59", "60+")
    assert settings.screening.bounds == ((0.0, 1.0),) * 4
    assert settings.screening.weibull_shape == 3.0
    assert settings.screening.weibull_scale_days == 2.6153859309891234
    assert settings.output_root == PROJECT_ROOT / "outputs" / "second_opt_screening_dynamics" / "v5"
    assert settings.log_root == PROJECT_ROOT / "logs" / "second_opt_screening_dynamics" / "v5"


@pytest.mark.parametrize(("total_index", "expected"), ((0, np.zeros(4)), (100, np.ones(4))))
def test_endpoints_are_singleton_strict_evaluations(monkeypatch, total_index, expected):
    context = _context()
    settings = load_settings()
    calls = []

    class FakeEvaluator:
        def __init__(self, supplied_context, supplied_settings):
            assert supplied_context is context and supplied_settings is settings

        def evaluate(self, rates, *, strict=False):
            calls.append((np.asarray(rates, dtype=float), strict))
            return _evaluation(context, rates)

    monkeypatch.setattr(optimization, "PolicyEvaluator", FakeEvaluator)
    result = optimization.optimize_second_opt(context, settings, "cumulative_infections", 0, total_index)

    assert len(calls) == 1 and calls[0][1] is True
    np.testing.assert_allclose(calls[0][0], expected)
    np.testing.assert_allclose(result["screening_rates"], expected)
    assert result["screening_total"] == pytest.approx(settings.screening_totals[total_index])
    assert result["method"] == "singleton_direct_evaluation"
    assert result["optimized_phase"] == "second_after_screening_withdrawal"
    json.dumps(result, allow_nan=False)


def test_interior_search_uses_32_fixed_total_starts_and_second_phase(monkeypatch):
    context = _context()
    settings = load_settings()
    target = settings.screening_totals[50]
    solution = np.full(4, target)
    observed = {"objective_calls": []}

    class FakeEvaluator:
        def __init__(self, supplied_context, supplied_settings):
            assert supplied_context is context and supplied_settings is settings

        def objective(self, objective, phase, *, strict=False):
            observed["objective_calls"].append((objective, phase, strict))
            return lambda rates: float(np.sum((np.asarray(rates) - solution) ** 2))

        def evaluate(self, rates, *, strict=False):
            observed["strict_evaluation"] = strict
            return _evaluation(context, rates)

    def fake_starts(weights, total, *, max_starts):
        np.testing.assert_allclose(weights, context.screening_resource_weights)
        assert total == pytest.approx(target) and max_starts == 32
        return [solution.copy() for _ in range(max_starts)]

    def fake_minimize(problem, starts, *, strict_objective, local_options, agreement_tolerance, allow_singleton_agreement=False):
        assert len(starts) == 32 and allow_singleton_agreement is False
        assert problem.bounds == ((0.0, 1.0),) * 4
        assert problem.constraints[0].function(solution) == pytest.approx(0.0)
        np.testing.assert_allclose(problem.constraints[0].gradient(solution), context.screening_resource_weights)
        assert problem.objective(solution) == pytest.approx(0.0)
        assert strict_objective(solution) == pytest.approx(0.0)
        assert local_options == {"maxiter": 200, "ftol": 1e-11, "eps": 1e-7}
        assert agreement_tolerance == pytest.approx(1.0 / context.total_population)
        return RepeatedSearchResult(solution, 0.0, True, (0.0,) * 32, 0.01, (None,) * 32)

    monkeypatch.setattr(optimization, "PolicyEvaluator", FakeEvaluator)
    monkeypatch.setattr(optimization, "fixed_total_screening_starts", fake_starts)
    monkeypatch.setattr(optimization, "minimize_slsqp_multistart", fake_minimize)
    result = optimization.optimize_second_opt(context, settings, "cumulative_infections", 0, 50)

    assert observed["objective_calls"] == [("cumulative_infections", "second", False), ("cumulative_infections", "second", True)]
    assert observed["strict_evaluation"] is True
    assert result["screening_total"] == pytest.approx(target)
    assert result["resource_residual"] == pytest.approx(0.0)
    assert result["start_count"] == 32


def test_run_context_and_aggregate_rows_keep_four_screening_controls():
    settings = replace(load_settings(), objectives=("cumulative_infections",), r0_values=(1.0,), screening_totals=(0.5,))
    context = _context()
    result = _result(context, np.full(4, 0.5), 0.5)
    cell = _cell(settings, context, result, {"config_sha256": "config", "code_sha256": "code"}, total_index=0)

    assert cell["context"]["screening_group_labels"] == ["0-19", "20-39", "40-59", "60+"]
    assert cell["context"]["screening_weibull_shape"] == 3.0
    summary_rows = list(aggregate._summary_rows(settings, {("cumulative_infections", 0, 0): cell}))
    age_rows = list(aggregate._age_rows(settings, {("cumulative_infections", 0, 0): cell}))
    assert len(summary_rows) == 1 and set(summary_rows[0]) == set(aggregate._summary_fieldnames())
    assert summary_rows[0]["second_opt_screening_60_plus"] == pytest.approx(0.5)
    assert len(age_rows) == 16 and {row["phase"] for row in age_rows} == {"first", "second_after_screening_withdrawal"}
    assert all(set(row) == set(aggregate.AGE_FIELDS) for row in age_rows)


def test_storage_round_trip_rejects_stale_provenance(tmp_path):
    settings = replace(load_settings(), output_root=tmp_path / "outputs", log_root=tmp_path / "logs")
    context = _context()
    provenance = {"config_sha256": "config", "code_sha256": "code"}
    cell = _cell(settings, context, _result(context, np.full(4, 0.5), 0.5), provenance)

    path = write_stage_shard(settings, "second_opt", 0, 1, 0, [cell], "config", "code")
    assert path.is_file()
    assert load_stage_cells(settings, "second_opt", "config", "code") == {("cumulative_infections", 0, 50): cell}
    with pytest.raises(ValueError, match="provenance"):
        load_stage_cells(settings, "second_opt", "stale", "code")


def test_slurm_launchers_accept_one_to_twenty_chunks_and_submit_complete_hard_gate_dag():
    slurm_root = PROJECT_ROOT / "experiments" / "second_opt_screening_dynamics" / "slurm"
    compute = (slurm_root / "compute.sbatch").read_text(encoding="utf-8")
    postprocess = (slurm_root / "postprocess.sbatch").read_text(encoding="utf-8")
    submit = (slurm_root / "submit.sh").read_text(encoding="utf-8")

    assert "CHUNK_COUNT != 20" not in compute
    assert "CHUNK_INDEX >= CHUNK_COUNT" in compute
    assert 'CHUNK_COUNT="${1:-${SECOND_OPT_SCREENING_CHUNK_COUNT:-20}}"' in submit
    assert submit.count('="$(submit_id \\') == 4
    assert submit.count('--dependency="afterok:${') == 3
    assert submit.count("--kill-on-invalid-dep=yes") == 3
    assert "--array=\"0-$((CHUNK_COUNT - 1))%${MAX_ACTIVE}\"" in submit
    for stage in ("compute", "cellval", "aggregate", "aggval"):
        assert f'--job-name="soscr-${{RUN_VERSION}}-{stage}"' in submit
    for launcher in (compute, postprocess, submit):
        assert 'RUN_VERSION="${SECOND_OPT_SCREENING_RUN_VERSION:-v5}"' in launcher
        assert "v5|v6|v7) ;;" in launcher
    assert "second_opt_screening_dynamics_${RUN_VERSION}.json" in submit
    assert "--partition=\"${PARTITION}\"" in submit
    assert 'VERSION_LOG_ROOT="$(realpath -m "${RESOLVED_ROOT}/logs/second_opt_screening_dynamics/${RUN_VERSION}")"' in submit
    assert 'LOG_ROOT="$(realpath -m "${VERSION_LOG_ROOT}/slurm")"' in submit
    assert submit.count("--time=04:00:00") == 2
    assert submit.count("--time=01:00:00") == 2
    assert submit.index("CONFIG_SHA256=") < submit.index("COMPUTE_ID=")
    assert submit.index("CODE_SHA256=") < submit.index("COMPUTE_ID=")
    assert submit.index("INPUT_MANIFEST_SHA256=") < submit.index("COMPUTE_ID=")
    assert '(( CHUNK_COUNT > 20 ))' in submit
    for field in ("dependency_edges", "output_root", "shard_root", "input_manifest_sha256", "runtime_versions", "shard_files_clean_run", "output_files_clean_run", "output_size_upper_bound_bytes", "requested_node_hours_upper_bound", "estimate_basis", "automatic_followup_and_local_sync_requested"):
        assert f'"{field}"' in submit
    assert '"status": "submitting"' in submit
    assert '"status": "submitted"' in submit
    assert 'RECEIPT="${RECEIPT_ROOT}/${STAGE}_${JOB_TOKEN}.json"' in compute
    assert '.cache/second_opt_screening_dynamics/${RUN_VERSION}/${STAGE}/${JOB_TOKEN}' in compute
    assert '.cache/second_opt_screening_dynamics/${RUN_VERSION}/${STAGE}/${JOB_TOKEN}' in postprocess
    assert '.cache/second_opt_screening_dynamics/${RUN_VERSION}' in submit
    assert '"${RECEIPT}"' in compute.split("for path in", 1)[1].split("; do", 1)[0]
    assert "export PYTHONDONTWRITEBYTECODE=1" in compute
    assert "export PYTHONDONTWRITEBYTECODE=1" in postprocess
    for final_path in ("STAGE_VALIDATION", "SUMMARY", "AGE_DISTRIBUTIONS", "RUN_METADATA", "FINAL_VALIDATION"):
        assert f'"${{{final_path}}}"' in postprocess.split("for path in", 1)[1].split("; do", 1)[0]
    for path_variable in ("OUTPUT_ROOT", "SHARD_ROOT", "CACHE_ROOT", "RUNTIME_CONFIG_ROOT", "DATA_ROOT", "TMP_ROOT"):
        assert f'{path_variable}="$(realpath -m ' in submit
        assert f'"${{{path_variable}}}"' in submit.split("for path in", 1)[1].split("; do", 1)[0]


def test_real_us_endpoint_builds_weibull_screening_and_strictly_validates(monkeypatch):
    settings = load_settings()
    if any(not path.is_file() for path in settings.input_paths.values()):
        pytest.skip("formal United States inputs are not present in this checkout")
    context = build_experiment_context(settings, 1.0)
    result = optimization.optimize_second_opt(context, settings, "cumulative_infections", 0, 0)
    cell = _cell(settings, context, result, {"config_sha256": "config", "code_sha256": "code"}, total_index=0)
    monkeypatch.setattr(validation, "_SETTINGS", settings)
    monkeypatch.setattr(validation, "_CONFIG_SHA256", "config")
    monkeypatch.setattr(validation, "_CODE_SHA256", "code")

    assert context.screening_weibull_shape == 3.0
    assert context.screening_weibull_scale_days == settings.screening.weibull_scale_days
    assert result["screening_rates"] == [0.0, 0.0, 0.0, 0.0]
    evaluator = validation.PolicyEvaluator(context, settings)
    assert validation._validate_cell(cell, context, evaluator, "cumulative_infections", 0, 0) == ([], [])
