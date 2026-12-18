"""Focused contracts for the formal first-opt experiment core."""

from __future__ import annotations

import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from experiments.first_opt_dynamics.configuration import OBJECTIVES, PROJECT_ROOT, code_sha256, load_settings
from experiments.first_opt_dynamics import configuration
from experiments.first_opt_dynamics.io import sha256_file
from experiments.first_opt_dynamics.model import ExperimentContext, evaluate_vaccination_state, terminal_state_payload
from experiments.first_opt_dynamics import model, optimization, run, validation
from experiments.first_opt_dynamics.storage import canonical_sha256, cell_identity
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
        resource_weights=np.array([0.2, 0.3, 0.5]),
        target_r0=target_r0,
        achieved_r0=target_r0,
        reference_r0_at_k1=1.25,
        transmission_scale=target_r0 / 1.25,
    )


def test_configuration_declares_complete_30603_cell_us_grid():
    settings = load_settings()

    assert settings.version == "v2"
    assert settings.region_code == "840"
    assert settings.contact_variant == "reciprocal"
    assert settings.objectives == OBJECTIVES == ("cumulative_infections", "deaths", "yll")
    assert settings.r0_values == tuple(round(1.0 + 0.1 * index, 12) for index in range(101))
    assert settings.closure_totals == tuple(round(0.01 * index, 12) for index in range(101))
    assert settings.expected_cell_count == 30_603
    assert settings.vaccination.efficacy == 0.9
    assert settings.vaccination.rt_target == 0.999999
    assert settings.vaccination.allocation_interpretation == "susceptible_targeted_coverage_equivalent"
    assert settings.search.buffer_rt_threshold_tolerance == 1e-10
    assert settings.search.fixed_slsqp_start_count == 32
    assert settings.search.buffer_secondary_slsqp_start_count == 16
    assert settings.shard_cell_count == 64
    assert settings.output_root == PROJECT_ROOT / "outputs" / "first_opt_dynamics" / "v2"
    assert settings.log_root == PROJECT_ROOT / "logs" / "first_opt_dynamics" / "v2"

    v1 = json.loads((PROJECT_ROOT / "config" / "experiments" / "first_opt_dynamics.json").read_text(encoding="utf-8"))
    assert v1["study"]["version"] == "v1"
    assert v1["search"]["slsqp_start_count"] == 8
    assert v1["artifacts"]["output_root"] == "outputs/first_opt_dynamics/v1"


def test_code_digest_covers_shared_model_dependencies_and_runtime_versions(monkeypatch):
    visited = []
    monkeypatch.setattr(configuration, "sha256_file", lambda path: visited.append(Path(path).resolve()) or "0" * 64)
    monkeypatch.setattr(configuration, "runtime_versions", lambda: {"python": "one", "numpy": "one", "scipy": "one"})
    first_digest = configuration.code_sha256(configuration.DEFAULT_CONFIG_PATH)

    assert PROJECT_ROOT / "experiments" / "second_wave_dynamics" / "model.py" in visited
    assert PROJECT_ROOT / "experiments" / "second_wave_dynamics" / "configuration.py" in visited
    monkeypatch.setattr(configuration, "runtime_versions", lambda: {"python": "two", "numpy": "one", "scipy": "one"})
    assert configuration.code_sha256(configuration.DEFAULT_CONFIG_PATH) != first_digest


def test_terminal_payload_contains_all_age_distributions_and_objective_totals():
    context = _context()
    cumulative = np.linspace(0.05, 0.40, 8)

    payload = terminal_state_payload(context, cumulative)

    infections = context.population_counts * cumulative
    np.testing.assert_allclose(payload["cumulative_infection_fraction_by_age"], cumulative)
    np.testing.assert_allclose(payload["cumulative_infections_by_age"], infections)
    np.testing.assert_allclose(payload["expected_deaths_by_age"], infections * context.ifr)
    np.testing.assert_allclose(payload["expected_yll_by_age"], infections * context.yll_per_infection)
    assert payload["absolute_totals"]["cumulative_infections"] == pytest.approx(infections.sum())
    json.dumps(payload, allow_nan=False)


def test_fixed_endpoint_is_direct_and_records_strict_first_and_second(monkeypatch):
    context = _context(target_r0=1.0)
    settings = load_settings()
    first = np.linspace(0.01, 0.08, 8)
    second = first + 0.02
    calls = []

    def fake_states(supplied_context, supplied_settings, closure, *, strict=False):
        calls.append((np.asarray(closure).copy(), strict))
        return first.copy(), second.copy()

    monkeypatch.setattr(optimization, "evaluate_fixed_states", fake_states)
    result = optimization.optimize_fixed(context, settings, "cumulative_infections", 0, 0)

    assert calls == [(pytest.approx(np.zeros(3)), True)]
    assert result["closure"] == [0.0, 0.0, 0.0]
    assert result["closure_total"] == 0.0
    assert result["method"] == "singleton_direct_evaluation"
    assert result["search_agreement"] is True
    np.testing.assert_allclose(result["phases"]["first"]["cumulative_infection_fraction_by_age"], first)
    np.testing.assert_allclose(result["phases"]["second"]["cumulative_infection_fraction_by_age"], second)
    json.dumps(result, allow_nan=False)


def test_vaccination_prediction_uses_reduced_total_and_preserves_prior_removed(monkeypatch):
    context = _context()
    settings = load_settings()
    first = np.full(8, 0.2)
    coverage = np.full(8, 0.1)
    observed = {}

    def fake_predict(state, parameters, *, ctol, max_iter):
        observed["state"] = state
        observed["memory"] = np.asarray(parameters.memory_term)
        observed["ctol"] = ctol
        return np.full(8, 0.21)

    monkeypatch.setattr(model, "predict_final_state", fake_predict)
    second, _, effective_protection = evaluate_vaccination_state(context, settings, first, coverage, 0.9, strict=True)

    np.testing.assert_allclose(effective_protection, 0.09)
    np.testing.assert_allclose(observed["state"].total, 0.91)
    np.testing.assert_allclose(observed["state"].susceptible, 0.71)
    np.testing.assert_allclose(observed["state"].removed, first)
    np.testing.assert_allclose(observed["memory"], 0.0)
    assert observed["ctol"] == settings.model.strict_ctol
    np.testing.assert_allclose(second, 0.21)


def test_zero_vaccination_branch_is_json_ready_and_predicts_second_final():
    context = _context(transmission=0.5)
    settings = load_settings()
    first = np.full(8, 0.2)

    result = optimization.optimize_vaccination(context, settings, "cumulative_infections", 10, 20, first)

    assert result["status"] == "already_below_target"
    assert result["allocation_interpretation"] == "susceptible_targeted_coverage_equivalent"
    assert result["coverage_equivalent_by_age"] == [0.0] * 8
    assert result["total_coverage_equivalent"] == 0.0
    assert result["total_equivalent_dose_count"] == 0.0
    assert result["rt_after_vaccination"] <= settings.vaccination.rt_target
    assert tuple(result["phases"]) == ("first", "second")
    json.dumps(result, allow_nan=False)


def test_buffer_disagreement_retries_and_secondary_rule_selects_lower_total(monkeypatch):
    context = _context(transmission=2.0)
    settings = load_settings()
    first = np.full(8, 0.2)
    de_calls = []

    class FakeBufferEvaluator:
        def __init__(self, supplied_context, supplied_settings, supplied_objective, first_final):
            self.first = np.asarray(first_final, dtype=float)

        def objective(self, closure, *, strict):
            closure = np.asarray(closure, dtype=float)
            return float(0.4 + 1e-8 * np.sum((closure - 0.8) ** 2))

        def evaluate(self, closure, *, strict):
            score = self.objective(closure, strict=strict)
            return optimization._BufferEvaluation(np.full(8, 0.3), np.full(8, score), score)

    def fake_de(problem, *, seeds, strict_objective, de_options, local_options, agreement_tolerance):
        de_calls.append((tuple(seeds), de_options["maxiter"]))
        solution = np.full(3, 0.8)
        score = strict_objective(solution)
        agreement = len(de_calls) == 2
        return RepeatedSearchResult(solution, score, agreement, (score,) * len(seeds), 0.01, (None,) * len(seeds))

    def fake_slsqp(problem, starts, *, strict_objective, local_options, agreement_tolerance, allow_singleton_agreement=False):
        solution = np.zeros(3)
        return RepeatedSearchResult(solution, strict_objective(solution), True, (0.0, 0.0), 0.01, (None, None))

    monkeypatch.setattr(optimization, "_BufferEvaluator", FakeBufferEvaluator)
    monkeypatch.setattr(optimization, "minimize_de_restarts", fake_de)
    monkeypatch.setattr(optimization, "minimize_slsqp_multistart", fake_slsqp)
    monkeypatch.setattr(optimization, "reopened_rt_after_first", lambda _context, state: 1.2 if np.allclose(state, first) else 0.8)

    result = optimization.optimize_buffer(context, settings, "cumulative_infections", 10, 20, first)

    assert len(de_calls) == 2
    assert de_calls[0][1] == settings.search.buffer_de_max_iterations
    assert de_calls[1][1] == settings.search.buffer_retry_max_iterations
    assert result["retry_used"] is True
    assert result["search_agreement"] is True
    assert result["secondary_selection_agreement"] is True
    assert result["selection_agreement"] is True
    assert result["closure"] == [0.0, 0.0, 0.0]
    assert result["closure_total"] == 0.0
    assert -1e-12 <= result["selected_primary_gap_normalized"] <= result["primary_tie_normalized_tolerance"] + 1e-12
    assert tuple(result["phases"]) == ("second", "third")
    json.dumps(result, allow_nan=False)


def test_buffer_secondary_primary_improvement_becomes_the_new_best_found_baseline(monkeypatch):
    context = _context(transmission=2.0)
    settings = load_settings()
    first = np.full(8, 0.2)
    primary_closure = np.full(3, 0.8)
    secondary_closure = np.full(3, 0.2)

    class FakeBufferEvaluator:
        def __init__(self, supplied_context, supplied_settings, supplied_objective, first_final):
            self.first = np.asarray(first_final, dtype=float)

        def objective(self, closure, *, strict):
            closure = np.asarray(closure, dtype=float)
            if np.allclose(closure, secondary_closure):
                return 0.39
            if np.allclose(closure, primary_closure):
                return 0.40
            return 0.50

        def evaluate(self, closure, *, strict):
            score = self.objective(closure, strict=strict)
            return optimization._BufferEvaluation(np.full(8, 0.3), np.full(8, score), score)

    def fake_de(problem, *, seeds, strict_objective, de_options, local_options, agreement_tolerance):
        score = strict_objective(primary_closure)
        return RepeatedSearchResult(primary_closure, score, True, (score,) * len(seeds), 0.01, (None,) * len(seeds))

    def fake_slsqp(problem, starts, *, strict_objective, local_options, agreement_tolerance, allow_singleton_agreement=False):
        return RepeatedSearchResult(secondary_closure, strict_objective(secondary_closure), True, (0.2, 0.2), 0.01, (None, None))

    monkeypatch.setattr(optimization, "_BufferEvaluator", FakeBufferEvaluator)
    monkeypatch.setattr(optimization, "minimize_de_restarts", fake_de)
    monkeypatch.setattr(optimization, "minimize_slsqp_multistart", fake_slsqp)
    monkeypatch.setattr(optimization, "reopened_rt_after_first", lambda _context, state: 1.2 if np.allclose(state, first) else 0.8)

    result = optimization.optimize_buffer(context, settings, "cumulative_infections", 10, 20, first)

    assert result["closure"] == pytest.approx(secondary_closure)
    assert result["strict_best_normalized_objective"] == pytest.approx(0.39)
    assert result["normalized_objective"] == pytest.approx(0.39)
    assert result["selected_primary_gap_normalized"] == pytest.approx(0.0)
    assert result["primary_search_agreement"] is False
    assert result["search_agreement"] is False
    assert result["selection_agreement"] is False
    assert result["status"] == "validated_unresolved_primary_consensus"


def test_real_us_r0_one_endpoints_require_no_continuation_control():
    settings = load_settings()
    missing = [path for path in settings.input_paths.values() if not path.is_file()]
    if missing:
        pytest.skip("formal United States inputs are not present in this checkout")
    context = model.build_experiment_context(settings, 1.0)

    for total_index, expected_closure in ((0, np.zeros(3)), (100, np.ones(3))):
        fixed = optimization.optimize_fixed(context, settings, "cumulative_infections", 0, total_index)
        first = fixed["phases"]["first"]["cumulative_infection_fraction_by_age"]
        vaccination = optimization.optimize_vaccination(context, settings, "cumulative_infections", 0, total_index, first)
        buffer = optimization.optimize_buffer(context, settings, "cumulative_infections", 0, total_index, first)

        np.testing.assert_allclose(fixed["closure"], expected_closure)
        assert vaccination["status"] == "already_below_target"
        assert vaccination["total_coverage_equivalent"] == 0.0
        assert buffer["status"] == "not_required_reopened_rt_at_most_one"
        assert buffer["closure_total"] == 0.0
        assert buffer["selection_agreement"] is True


def test_real_us_r0_one_cell_passes_independent_strict_validation(monkeypatch):
    settings = load_settings()
    missing = [path for path in settings.input_paths.values() if not path.is_file()]
    if missing:
        pytest.skip("formal United States inputs are not present in this checkout")
    context = model.build_experiment_context(settings, 1.0)
    first_opt = optimization.optimize_fixed(context, settings, "cumulative_infections", 0, 0)
    first_final = first_opt["phases"]["first"]["cumulative_infection_fraction_by_age"]
    vaccination = optimization.optimize_vaccination(context, settings, "cumulative_infections", 0, 0, first_final)
    buffer = optimization.optimize_buffer(context, settings, "cumulative_infections", 0, 0, first_final)
    config_digest = sha256_file(settings.config_path)
    source_digest = code_sha256(settings.config_path)
    provenance = {"config_sha256": config_digest, "code_sha256": source_digest}
    identity = cell_identity(settings, "cumulative_infections", 0, 0)
    fixed = {
        "schema_version": "1.0", "stage": "fixed", "status": "complete", "identity": identity,
        "provenance": provenance, "context": run._context_payload(context), "first_opt": first_opt,
        "qc": {"passed": True, "warnings": []},
    }
    continuation = {
        "schema_version": "1.0", "stage": "continuation", "status": "complete", "identity": identity,
        "provenance": provenance, "fixed_cell_sha256": canonical_sha256(fixed),
        "minimum_vaccination": vaccination, "buffer_closure": buffer,
        "qc": {"passed": True, "warnings": []},
    }
    monkeypatch.setattr(validation, "_SETTINGS", settings)
    monkeypatch.setattr(validation, "_CONFIG_SHA256", config_digest)
    monkeypatch.setattr(validation, "_CODE_SHA256", source_digest)

    assert validation._validate_fixed_cell(fixed, context, "cumulative_infections", 0, 0) == ([], [])
    assert validation._validate_continuation_cell(continuation, fixed, context, "cumulative_infections", 0, 0) == ([], [])
