"""Focused contracts for fixed-total first-opt screening and continuation."""

from __future__ import annotations

from dataclasses import replace
import json
from types import SimpleNamespace

import numpy as np
import pytest

from experiments.first_opt_screening_dynamics import aggregate, model, optimization, run, validation
from experiments.first_opt_screening_dynamics.configuration import OBJECTIVES, PROJECT_ROOT, load_settings
from experiments.first_opt_screening_dynamics.model import ExperimentContext
from experiments.first_opt_screening_dynamics.storage import all_coordinates, canonical_sha256, cell_identity
from src.data_loaders import EXPECTED_AGE_LABELS
from src.final_state import EpidemicState, FinalStateParameters
from src.optimizers import RepeatedSearchResult


def _context(*, target_r0: float = 2.0, transmission: float = 0.5) -> ExperimentContext:
    population_counts = np.arange(1.0, 9.0) * 1_000.0
    population_weights = population_counts / population_counts.sum()
    ifr = np.linspace(0.001, 0.08, 8)
    yll = np.linspace(0.02, 1.6, 8)
    return ExperimentContext(
        mixing=SimpleNamespace(region_name="Synthetic United States", contact_variant="reciprocal", age_labels=EXPECTED_AGE_LABELS),
        model=SimpleNamespace(),
        initial_state=EpidemicState(total=np.ones(8), susceptible=np.full(8, 0.998), removed=np.zeros(8)),
        open_parameters=FinalStateParameters(transmission_matrix=np.eye(8) * transmission, effective_infectiousness=np.ones(8), memory_term=np.zeros(8)),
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
        screening_resource_weights=np.array([3.0, 7.0, 11.0, 15.0]) / 36.0,
        screening_weibull_shape=3.0,
        screening_weibull_scale_days=2.6153859309891234,
        target_r0=target_r0,
        achieved_r0=target_r0,
        reference_r0_at_k1=1.25,
        transmission_scale=target_r0 / 1.25,
    )


def test_configuration_declares_complete_fixed_total_screening_grid():
    settings = load_settings()

    assert settings.name == "first_opt_screening_dynamics"
    assert settings.version == "v5"
    assert settings.objectives == OBJECTIVES == ("cumulative_infections", "deaths", "yll")
    assert settings.r0_values == tuple(round(1.0 + 0.1 * index, 12) for index in range(101))
    assert settings.screening_totals == tuple(round(0.01 * index, 12) for index in range(101))
    assert settings.expected_cell_count == 30_603
    assert settings.screening.group_labels == ("0-19", "20-39", "40-59", "60+")
    assert settings.screening.model_age_to_screening_group == (0, 0, 1, 1, 2, 2, 3, 3)
    assert settings.screening.bounds == ((0.0, 1.0),) * 4
    assert settings.screening.weibull_shape == 3.0
    assert settings.screening.weibull_scale_days == 2.6153859309891234
    assert settings.output_root == PROJECT_ROOT / "outputs" / "first_opt_screening_dynamics" / "v5"
    assert settings.log_root == PROJECT_ROOT / "logs" / "first_opt_screening_dynamics" / "v5"


def test_slurm_launchers_default_to_v5_allow_active_profiles_and_keep_the_complete_hard_gate_dag():
    slurm_root = PROJECT_ROOT / "experiments" / "first_opt_screening_dynamics" / "slurm"
    compute = (slurm_root / "compute.sbatch").read_text(encoding="utf-8")
    postprocess = (slurm_root / "postprocess.sbatch").read_text(encoding="utf-8")
    submit = (slurm_root / "submit.sh").read_text(encoding="utf-8")

    for launcher in (compute, postprocess, submit):
        assert 'RUN_VERSION="${FIRST_OPT_SCREENING_RUN_VERSION:-v5}"' in launcher
        assert "v5|v6|v7) ;;" in launcher
    assert "first_opt_screening_dynamics_${RUN_VERSION}.json" in submit
    assert submit.count("--kill-on-invalid-dep=yes") == 5
    assert '"dependency_edges"' in submit
    for stage in ("fixed", "fixed-val", "cont", "cont-val", "aggregate", "aggregate-val"):
        assert f'--job-name="fos-${{RUN_VERSION}}-{stage}"' in submit
    assert "FIRST_OPT_SCREENING_CONFIG=${CONFIG_PATH}" in submit
    assert '.cache/first_opt_screening_dynamics/${RUN_VERSION}/${STAGE}/${JOB_TOKEN}' in compute
    assert '.cache/first_opt_screening_dynamics/${RUN_VERSION}/${STAGE}/${JOB_TOKEN}' in postprocess
    assert '.cache/first_opt_screening_dynamics/${RUN_VERSION}' in submit


def test_fixed_endpoint_is_four_group_direct_evaluation(monkeypatch):
    context = _context(target_r0=1.0)
    settings = load_settings()
    first = np.linspace(0.01, 0.08, 8)
    second = first + 0.02
    calls = []

    def fake_states(_context, _settings, screening, *, strict=False):
        calls.append((np.asarray(screening).copy(), strict))
        return first.copy(), second.copy()

    monkeypatch.setattr(optimization, "evaluate_fixed_states", fake_states)
    result = optimization.optimize_fixed(context, settings, "cumulative_infections", 0, 0)

    assert len(calls) == 1
    np.testing.assert_allclose(calls[0][0], np.zeros(4))
    assert calls[0][1] is True
    assert result["screening_rates"] == [0.0] * 4
    assert result["screening_total"] == 0.0
    assert result["method"] == "singleton_direct_evaluation"
    assert result["search_agreement"] is True
    np.testing.assert_allclose(result["phases"]["first"]["cumulative_infection_fraction_by_age"], first)
    np.testing.assert_allclose(result["phases"]["second"]["cumulative_infection_fraction_by_age"], second)


def test_fixed_interior_uses_screening_weights_and_exact_total(monkeypatch):
    context = _context(target_r0=2.0)
    settings = load_settings()
    selected = np.full(4, 0.5)
    observed = {}

    def fake_starts(weights, total, *, max_starts):
        observed["weights"] = np.asarray(weights).copy()
        observed["total"] = total
        observed["max_starts"] = max_starts
        return [selected.copy(), selected.copy()]

    def fake_slsqp(problem, starts, *, strict_objective, local_options, agreement_tolerance, allow_singleton_agreement=False):
        assert problem.constraints[0].function(selected) == pytest.approx(0.0)
        score = strict_objective(selected)
        return RepeatedSearchResult(selected, score, True, (score, score), 0.01, (None, None))

    first = np.full(8, 0.1)
    second = np.full(8, 0.2)
    monkeypatch.setattr(optimization, "fixed_total_screening_starts", fake_starts)
    monkeypatch.setattr(optimization, "minimize_slsqp_multistart", fake_slsqp)
    monkeypatch.setattr(optimization, "evaluate_fixed_first_state", lambda *_args, **_kwargs: first.copy())
    monkeypatch.setattr(optimization, "evaluate_fixed_states", lambda *_args, **_kwargs: (first.copy(), second.copy()))

    result = optimization.optimize_fixed(context, settings, "cumulative_infections", 10, 50)

    np.testing.assert_allclose(observed["weights"], context.screening_resource_weights)
    assert observed["total"] == 0.5
    assert observed["max_starts"] == 32
    assert result["screening_rates"] == pytest.approx(selected)
    assert result["screening_total"] == pytest.approx(0.5)
    assert result["resource_residual"] == pytest.approx(0.0)


def test_buffer_screening_secondary_rule_can_select_lower_total(monkeypatch):
    context = _context(transmission=2.0)
    settings = load_settings()
    first = np.full(8, 0.2)
    primary_rates = np.full(4, 0.8)
    secondary_rates = np.full(4, 0.2)

    class FakeBufferEvaluator:
        def __init__(self, _context, _settings, _objective, first_final):
            self.first = np.asarray(first_final, dtype=float)

        def objective(self, rates, *, strict):
            return 0.4 if np.allclose(rates, primary_rates) else 0.4 + 1e-10

        def evaluate(self, rates, *, strict):
            score = self.objective(rates, strict=strict)
            return optimization._BufferEvaluation(np.full(8, 0.3), np.full(8, score), score)

    def fake_de(problem, *, seeds, strict_objective, de_options, local_options, agreement_tolerance):
        score = strict_objective(primary_rates)
        return RepeatedSearchResult(primary_rates, score, True, (score,) * len(seeds), 0.01, (None,) * len(seeds))

    def fake_secondary(*_args, **_kwargs):
        scores = (float(context.screening_resource_weights @ secondary_rates),) * 2
        result = RepeatedSearchResult(secondary_rates, scores[0], True, scores, 0.01, (None, None))
        return secondary_rates, result, True

    monkeypatch.setattr(optimization, "_BufferEvaluator", FakeBufferEvaluator)
    monkeypatch.setattr(optimization, "minimize_de_restarts", fake_de)
    monkeypatch.setattr(optimization, "_minimum_total_within_buffer_tie", fake_secondary)
    monkeypatch.setattr(optimization, "reopened_rt_after_first", lambda _context, state: 1.2 if np.allclose(state, first) else 0.8)

    result = optimization.optimize_buffer_screening(context, settings, "cumulative_infections", 10, 20, first)

    assert result["screening_rates"] == pytest.approx(secondary_rates)
    assert result["screening_total"] == pytest.approx(float(context.screening_resource_weights @ secondary_rates))
    assert result["optimized_phase"] == "third_after_buffer_withdrawal"
    assert result["secondary_selection_applied"] is True


def test_aggregate_schema_uses_four_age_screening_groups():
    fields = aggregate._summary_fieldnames()

    for label in ("0_19", "20_39", "40_59", "60_plus"):
        assert f"screening_resource_weight_{label}" in fields
        assert f"first_opt_screening_{label}" in fields
        assert f"buffer_screening_{label}" in fields
    assert "first_opt_screening_school" not in fields
    assert "screening_60_plus" in aggregate.AGE_FIELDS


def test_fixed_restart_disagreement_is_a_warning_after_strict_replay(monkeypatch):
    settings = load_settings()
    context = _context(target_r0=2.0)
    screening = np.full(4, 0.5)
    first = np.full(8, 0.1)
    second = np.full(8, 0.2)
    first_payload = model.terminal_state_payload(context, first)
    second_payload = model.terminal_state_payload(context, second)
    score = first_payload["normalized_totals"]["cumulative_infections"]
    result = {
        "success": True,
        "status": "validated_unresolved_consensus",
        "optimized_objective": "cumulative_infections",
        "optimized_phase": "first",
        "screening_rates": screening.tolist(),
        "screening_total": 0.5,
        "target_screening_total": 0.5,
        "resource_residual": 0.0,
        "normalized_objective": score,
        "absolute_objective": context.total_population * score,
        "method": "feasible_multistart_slsqp",
        "search_agreement": False,
        "run_best_scores": [score, score + 2.0 / context.total_population],
        "errors": [None, None],
        "elapsed_seconds": 0.01,
        "phases": {"first": first_payload, "second": second_payload},
    }
    fixed = {
        "schema_version": "1.0",
        "stage": "fixed",
        "status": "complete",
        "identity": cell_identity(settings, "cumulative_infections", 10, 50),
        "provenance": {"config_sha256": "config", "code_sha256": "code"},
        "context": run._context_payload(context),
        "first_opt": result,
        "qc": {"passed": False, "warnings": ["fixed_search_disagreement"]},
        "elapsed_seconds": 0.01,
    }
    monkeypatch.setattr(validation, "_SETTINGS", settings)
    monkeypatch.setattr(validation, "_CONFIG_SHA256", "config")
    monkeypatch.setattr(validation, "_CODE_SHA256", "code")
    monkeypatch.setattr(validation, "reevaluate_fixed_strict", lambda *_args, **_kwargs: {"phases": {"first": first_payload, "second": second_payload}})

    errors, warnings = validation._validate_fixed_cell(fixed, context, "cumulative_infections", 10, 50)

    assert errors == []
    assert warnings == ["fixed_search_disagreement"]
    key = ("cumulative_infections", 10, 50)
    prepared = run._continuation_blocks([(key,)], {key: fixed})
    assert prepared[0][0][:3] == key


def test_strictly_certified_vaccination_infeasibility_is_a_warning(monkeypatch):
    settings = load_settings()
    context = _context(target_r0=11.0, transmission=11.0)
    first = np.full(8, 0.002)
    vaccination = optimization.optimize_vaccination(context, settings, "cumulative_infections", 100, 100, first)
    monkeypatch.setattr(validation, "_SETTINGS", settings)

    assert vaccination["success"] is False
    assert vaccination["status"] == "infeasible_with_configured_efficacy"
    assert vaccination["rt_at_coverage_equivalent_upper_bounds"] > settings.vaccination.rt_target
    assert validation._validate_vaccination(vaccination, context, first) == ([], ["vaccination_infeasible"])

    invalid = json.loads(json.dumps(vaccination))
    invalid["rt_at_coverage_equivalent_upper_bounds"] = settings.vaccination.rt_target
    errors, warnings = validation._validate_vaccination(invalid, context, first)
    assert "minimum_vaccination infeasibility certificate is invalid" in errors
    assert warnings == ["vaccination_infeasible"]


def test_continuation_validation_accepts_warning_only_fixed_gate(monkeypatch, tmp_path):
    settings = SimpleNamespace(
        config_path=tmp_path / "config.json",
        output_root=tmp_path,
        expected_cell_count=0,
        objectives=(),
        r0_values=(),
        screening_totals=(),
        name="first_opt_screening_dynamics",
        version="v5",
    )
    observed = {}
    written = {}

    def fake_validation_record(_path, allowed_statuses, *_args):
        observed["allowed_statuses"] = allowed_statuses
        if "valid_with_warnings" not in allowed_statuses:
            raise RuntimeError("warning-only fixed validation was rejected")
        return {"status": "valid_with_warnings"}

    monkeypatch.setattr(validation, "load_settings", lambda _path: settings)
    monkeypatch.setattr(validation, "sha256_file", lambda _path: "config")
    monkeypatch.setattr(validation, "code_sha256", lambda _path: "code")
    monkeypatch.setattr(validation, "stage_shard_manifest", lambda *_args: {"file_count": 0, "bytes": 0, "sha256": "empty"})
    monkeypatch.setattr(validation, "load_stage_cells", lambda *_args: {})
    monkeypatch.setattr(validation, "all_coordinates", lambda _settings: ())
    monkeypatch.setattr(validation, "runtime_versions", lambda: {})
    monkeypatch.setattr(validation, "_validation_record", fake_validation_record)
    monkeypatch.setattr(validation, "write_json_atomic", lambda path, record: written.update(path=path, record=record))

    record = validation.validate_stage("unused.json", "continuation", 1)

    assert observed["allowed_statuses"] == {"valid", "valid_with_warnings"}
    assert record["status"] == "valid"
    assert record["errors"] == []
    assert written == {"path": tmp_path / "continuation_validation.json", "record": record}


def test_warning_only_validation_receipt_still_requires_zero_hard_errors(monkeypatch, tmp_path):
    settings = SimpleNamespace(name="first_opt_screening_dynamics", version="v5", expected_cell_count=3)
    shards = {"file_count": 1, "bytes": 123, "sha256": "shards"}
    path = tmp_path / "fixed_validation.json"
    record = {
        "study": settings.name,
        "version": settings.version,
        "stage": "fixed",
        "status": "valid_with_warnings",
        "error_count": 0,
        "expected_cell_count": 3,
        "validated_cell_count": 3,
        "config_sha256": "config",
        "code_sha256": "code",
        "runtime_versions": {},
        "shards": shards,
    }
    monkeypatch.setattr(aggregate, "runtime_versions", lambda: {})
    path.write_text(json.dumps(record), encoding="utf-8")

    assert aggregate._validation_record(path, {"valid", "valid_with_warnings"}, settings, "fixed", "config", "code", shards) == record

    record["error_count"] = 1
    path.write_text(json.dumps(record), encoding="utf-8")
    with pytest.raises(RuntimeError, match="validation gate did not pass"):
        aggregate._validation_record(path, {"valid", "valid_with_warnings"}, settings, "fixed", "config", "code", shards)


def test_complete_grid_partitions_once_across_twenty_chunks():
    settings = load_settings()
    selected = set(all_coordinates(settings))
    assigned = []
    for chunk_index in range(20):
        blocks = run._partition_blocks(settings, selected, set(), settings.cell_block_size, chunk_index, 20)
        assigned.extend(key for block in blocks for key in block)

    assert len(assigned) == settings.expected_cell_count == 30_603
    assert len(set(assigned)) == settings.expected_cell_count
    with pytest.raises(ValueError, match="chunk coordinates"):
        run._partition_blocks(settings, selected, set(), settings.cell_block_size, 0, 21)


def test_real_us_r0_one_cell_passes_strict_fixed_and_continuation_validation(monkeypatch):
    settings = load_settings()
    if any(not path.is_file() for path in settings.input_paths.values()):
        pytest.skip("formal United States inputs are not present in this checkout")
    context = model.build_experiment_context(settings, 1.0)

    result = optimization.optimize_fixed(context, settings, "cumulative_infections", 0, 0)

    assert result["screening_rates"] == [0.0] * 4
    assert tuple(result["phases"]) == ("first", "second")
    first = np.asarray(result["phases"]["first"]["cumulative_infection_fraction_by_age"])
    second = np.asarray(result["phases"]["second"]["cumulative_infection_fraction_by_age"])
    assert np.all(second >= first - 1e-12)

    vaccination = optimization.optimize_vaccination(context, settings, "cumulative_infections", 0, 0, first)
    buffer = optimization.optimize_buffer_screening(context, settings, "cumulative_infections", 0, 0, first)
    provenance = {"config_sha256": "config", "code_sha256": "code"}
    identity = cell_identity(settings, "cumulative_infections", 0, 0)
    fixed = {
        "schema_version": "1.0", "stage": "fixed", "status": "complete", "identity": identity,
        "provenance": provenance, "context": run._context_payload(context), "first_opt": result,
        "qc": {"passed": True, "warnings": []}, "elapsed_seconds": result["elapsed_seconds"],
    }
    continuation = {
        "schema_version": "1.0", "stage": "continuation", "status": "complete", "identity": identity,
        "provenance": provenance, "fixed_cell_sha256": canonical_sha256(fixed),
        "minimum_vaccination": vaccination, "buffer_screening": buffer,
        "qc": {"passed": True, "warnings": []}, "elapsed_seconds": vaccination["elapsed_seconds"] + buffer["elapsed_seconds"],
    }
    monkeypatch.setattr(validation, "_SETTINGS", settings)
    monkeypatch.setattr(validation, "_CONFIG_SHA256", "config")
    monkeypatch.setattr(validation, "_CODE_SHA256", "code")

    assert validation._validate_fixed_cell(fixed, context, "cumulative_infections", 0, 0) == ([], [])
    assert validation._validate_continuation_cell(continuation, fixed, context, "cumulative_infections", 0, 0) == ([], [])
    summary = aggregate._summary_row(fixed, continuation)
    tiny_settings = replace(settings, objectives=("cumulative_infections",), r0_values=(1.0,), screening_totals=(0.0,))
    age_rows = list(aggregate._age_rows(tiny_settings, {("cumulative_infections", 0, 0): fixed}, {("cumulative_infections", 0, 0): continuation}))
    assert set(summary) == set(aggregate._summary_fieldnames())
    assert len(age_rows) == 40
    assert all(set(row) == set(aggregate.AGE_FIELDS) for row in age_rows)
