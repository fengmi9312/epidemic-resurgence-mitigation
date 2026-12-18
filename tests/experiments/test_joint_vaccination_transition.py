"""Independent scientific contracts for finite-vaccine joint optimization."""
from __future__ import annotations

from copy import deepcopy
import gzip
import json
from types import SimpleNamespace
import weakref

import numpy as np
import pandas as pd
import pytest

from experiments.first_opt_screening_dynamics.model import evaluate_buffer_states, evaluate_vaccination_state
from experiments.joint_vaccination_transition import validation
from src.epidemiology import effective_reproduction_number
from src.final_state import EpidemicState, FinalStateParameters
from src.prevaccination import prevaccination_coverage_upper_bounds


@pytest.fixture
def inputs():
    weights = np.full(8, 0.125)
    context = SimpleNamespace(
        population_counts=np.full(8, 1000.0), population_weights=weights,
        total_population=8000.0, screening_resource_weights=np.full(4, 0.25),
        mixing=SimpleNamespace(total_contact_rates=np.full((8, 8), 1.0)),
        objective_weights={"cumulative_infections": weights, "deaths": weights * np.linspace(0.001, 0.04, 8), "yll": weights * np.linspace(0.03, 0.3, 8)},
        initial_state=EpidemicState(total=np.ones(8), susceptible=np.ones(8), removed=np.zeros(8)),
        open_parameters=FinalStateParameters(transmission_matrix=np.full((8, 8), 3.0 / 8), effective_infectiousness=np.ones(8), memory_term=np.zeros(8)),
        model=SimpleNamespace(effective_infectiousness_for_screening=lambda p: 1.0 / (1.0 + 4.0 * np.repeat(p, 2))),
    )
    settings = SimpleNamespace(vaccination=SimpleNamespace(efficacy=0.9, rt_target=0.999999, inequality_tolerance=1e-8), model=SimpleNamespace(search_ctol=1e-9, strict_ctol=1e-12, max_final_state_iterations=100000))
    return context, settings, {"first8": np.full(8, 0.2).tolist(), "objective": "deaths"}


def method_record(context, settings, source, coverage, screening):
    from experiments.joint_vaccination_transition.engine import joint_terminal

    second, third, protected = joint_terminal(context, settings, source["first8"], coverage, screening, strict=True)
    totals = {name: float(weights @ third) for name, weights in context.objective_weights.items()}
    return {"coverage8": np.asarray(coverage).tolist(), "screening4": np.asarray(screening).tolist(), "second8": second.tolist(), "third8": third.tolist(), "protected8": protected.tolist(), "objective_per_capita": totals[source["objective"]], "objective_absolute": totals[source["objective"]] * context.total_population, "totals_per_capita": totals, "totals_absolute": {name: value * context.total_population for name, value in totals.items()}, "vaccine_used": float(context.population_weights @ coverage), "npi_total": float(context.screening_resource_weights @ screening), "rt_after_transition": float(effective_reproduction_number(1 - protected - second, context.open_parameters.transmission_matrix, context.open_parameters.effective_infectiousness))}


@pytest.mark.parametrize("objective", validation.OBJECTIVES)
def test_each_burden_uses_its_own_weights_but_budget_uses_population(inputs, objective):
    context, settings, source = inputs
    source["objective"] = objective
    record = method_record(context, settings, source, np.linspace(0.01, 0.3, 8), np.array([0.05, 0.1, 0.2, 0.4]))
    result = validation.validate_method(context, settings, source, 0.2, record)
    assert result["maximum_equation_residual"] < 1e-10
    assert record["vaccine_used"] == pytest.approx(0.155)


def test_death_objective_cannot_silently_use_infection_weights(inputs):
    context, settings, source = inputs
    record = method_record(context, settings, source, np.full(8, 0.1), np.full(4, 0.2))
    record["objective_per_capita"] = record["totals_per_capita"]["cumulative_infections"]
    with pytest.raises(ValueError, match="selected objective"):
        validation.validate_method(context, settings, source, 0.1, record)


def test_budget_constraint_does_not_use_death_objective_weights(inputs):
    context, settings, source = inputs
    record = method_record(context, settings, source, np.full(8, 0.1), np.zeros(4))
    assert context.objective_weights["deaths"] @ np.full(8, 0.1) < 0.01
    with pytest.raises(ValueError, match="budget"):
        validation.validate_method(context, settings, source, 0.01, record)


def test_unused_supply_is_valid_when_budget_exceeds_eligible_population(inputs):
    context, settings, source = inputs
    source["first8"] = np.full(8, 0.9).tolist()
    coverage = np.full(8, 0.1 / 0.9)
    record = method_record(context, settings, source, coverage, np.zeros(4))
    validation.validate_method(context, settings, source, 1.0, record)
    assert record["vaccine_used"] < 0.12
    np.testing.assert_allclose(record["third8"], source["first8"], atol=1e-10)
    np.testing.assert_allclose(np.array(record["third8"]) + record["protected8"], 1.0, atol=1e-10)


def test_production_zero_vaccine_matches_unvaccinated_transition(inputs):
    from experiments.joint_vaccination_transition.engine import joint_terminal

    context, settings, source = inputs
    screening = np.array([0.03, 0.1, 0.4, 0.8])
    second, third, protected = joint_terminal(context, settings, source["first8"], np.zeros(8), screening, strict=True)
    expected = evaluate_buffer_states(context, settings, source["first8"], screening, strict=True)
    np.testing.assert_allclose(second, expected[0], atol=1e-10)
    np.testing.assert_allclose(third, expected[1], atol=1e-10)
    np.testing.assert_array_equal(protected, np.zeros(8))


def test_production_zero_transition_matches_vaccination_only(inputs):
    from experiments.joint_vaccination_transition.engine import joint_terminal

    context, settings, source = inputs
    coverage = np.linspace(0.05, 0.4, 8)
    second, third, protected = joint_terminal(context, settings, source["first8"], coverage, np.zeros(4), strict=True)
    expected, _, protection = evaluate_vaccination_state(context, settings, source["first8"], coverage, 0.9, strict=True)
    np.testing.assert_allclose(second, expected, atol=1e-9)
    np.testing.assert_allclose(third, expected, atol=1e-9)
    np.testing.assert_allclose(protected, protection, atol=1e-12)


def test_screening_candidates_accept_roundoff_at_full_eligible_vaccination(inputs):
    from experiments.joint_vaccination_transition.engine import JointEvaluation, screening_candidates

    context, settings, source = inputs
    source["first8"] = np.full(8, 0.507).tolist()
    ev = JointEvaluation(context, settings, source, 1.0, {})
    coverage = ev.upper[:8].copy()
    assert np.any(1 - ev.first - settings.vaccination.efficacy * coverage < 0)
    screening_candidates(ev, coverage, np.zeros(4))
    record = ev.record()
    np.testing.assert_allclose(record["second8"], source["first8"], atol=1e-12)
    np.testing.assert_allclose(record["third8"], source["first8"], atol=1e-12)
    assert record["rt_after_transition"] >= 0


def test_screening_candidates_still_reject_material_overvaccination(inputs):
    from experiments.joint_vaccination_transition.engine import JointEvaluation, screening_candidates

    context, settings, source = inputs
    ev = JointEvaluation(context, settings, source, 1.0, {})
    with pytest.raises(ValueError, match="cannot exceed susceptible"):
        screening_candidates(ev, ev.upper[:8] + 0.001, np.zeros(4))


def test_completed_search_and_refinement_release_arrays_without_changing_results(inputs, monkeypatch):
    from experiments.joint_vaccination_transition import engine

    context, settings, source = inputs
    source.update(minimum_coverage8=np.full(8, 0.8 / 0.9).tolist(), buffer_policy4=np.full(4, 0.2).tolist(), vmin=None, chunk_index=0, total_index=0)
    search = {"seed": 123, "de_repeats": 1, "de_maxiter": 1, "de_population": 8, "de_tol": 1e-8, "de_atol": 1e-10, "local_starts": 1, "local_maxiter": 3, "local_ftol": 1e-11, "local_eps": 1e-7, "agreement_scaled_tolerance": 1e-6, "retry_repeats": 1, "retry_maxiter": 1, "neighbor_local_starts": 1}
    retained, terminal_arrays = [], []
    original_evaluation = engine.JointEvaluation

    class RetainedCache(dict):
        def clear(self):
            pass

    class TrackedEvaluation(original_evaluation):
        retain_cache = True

        def __init__(self, *args, **kwargs):
            super().__init__(*args, **kwargs)
            if self.retain_cache:
                self.cache = RetainedCache()
            retained.append(self)

        def evaluate(self, *args, **kwargs):
            result = super().evaluate(*args, **kwargs)
            terminal_arrays.append(weakref.ref(result[1]))
            return result

    monkeypatch.setattr(engine, "JointEvaluation", TrackedEvaluation)
    expected_raw = engine.solve_cell(context, settings, source, 10, search)
    expected_final = engine.refine_cell(context, settings, source, expected_raw, [], search)
    assert all(ev.cache for ev in retained)
    retained.clear()
    terminal_arrays.clear()
    TrackedEvaluation.retain_cache = False
    actual_raw = engine.solve_cell(context, settings, source, 10, search)
    actual_final = engine.refine_cell(context, settings, source, actual_raw, [], search)
    assert len(retained) == 2
    assert all(not ev.cache and ev.calls > 1 for ev in retained)
    assert terminal_arrays and all(reference() is None for reference in terminal_arrays)
    for expected, actual in ((expected_raw, actual_raw), (expected_final, actual_final)):
        for record in (expected, actual):
            record.pop("elapsed_seconds")
            record.pop("cpu_seconds")
        assert actual == expected


@pytest.mark.parametrize("mutation", ["vaccinations_counted_as_infections", "protection_disappears", "nonfinite", "wrong_absolute"])
def test_invalid_saved_state_or_burden_is_a_hard_failure(inputs, mutation):
    context, settings, source = inputs
    record = method_record(context, settings, source, np.full(8, 0.4), np.full(4, 0.0625))
    if mutation == "vaccinations_counted_as_infections":
        record["third8"] = (np.array(record["third8"]) + record["protected8"]).tolist()
    elif mutation == "protection_disappears":
        record["protected8"] = np.zeros(8).tolist()
    elif mutation == "nonfinite":
        record["coverage8"][0] = float("nan")
    else:
        record["totals_absolute"]["deaths"] *= 2
    with pytest.raises(ValueError):
        validation.validate_method(context, settings, source, 0.4, record)


def test_infeasible_high_r0_requires_null_vmin_and_full_bound_certificate(inputs, monkeypatch):
    context, settings, source = inputs
    context.open_parameters = context.open_parameters.updated(transmission_matrix=np.full((8, 8), 11.0 / 8))
    first = np.full(8, 0.002)
    upper = prevaccination_coverage_upper_bounds(1 - first, 0.9)
    source.update(first8=first.tolist(), initial_policy4=np.zeros(4).tolist(), initial_intensity=0.0, minimum_coverage8=upper.tolist(), eligible_upper8=upper.tolist(), minimum_rt=11 * (0.998 - 0.9), vmin=None, vmin_status="infeasible_with_configured_efficacy", population_weights8=context.population_weights.tolist(), screening_weights4=context.screening_resource_weights.tolist(), total_population=context.total_population, contacts8=np.full(8, 8.0).tolist(), contacts4=np.full(4, 8.0).tolist(), first_totals_per_capita={name: float(weights @ first) for name, weights in context.objective_weights.items()})
    monkeypatch.setattr(validation, "evaluate_fixed_first_state", lambda *args, **kwargs: first)
    validation._validate_source(context, settings, source)
    source["vmin"] = 1.0
    with pytest.raises(ValueError, match="infeasible Vmin"):
        validation._validate_source(context, settings, source)


@pytest.fixture
def source_at_vaccination_bound(inputs, monkeypatch):
    context, settings, source = inputs
    first = np.full(8, 0.507)
    upper = prevaccination_coverage_upper_bounds(1 - first, settings.vaccination.efficacy)
    source.update(first8=first.tolist(), initial_policy4=np.zeros(4).tolist(), initial_intensity=0.0, minimum_coverage8=upper.tolist(), eligible_upper8=upper.tolist(), minimum_rt=0.0, vmin=float(context.population_weights @ upper), vmin_status="validated_minimum", population_weights8=context.population_weights.tolist(), screening_weights4=context.screening_resource_weights.tolist(), total_population=context.total_population, contacts8=np.full(8, 8.0).tolist(), contacts4=np.full(4, 8.0).tolist(), first_totals_per_capita={name: float(weights @ first) for name, weights in context.objective_weights.items()})
    monkeypatch.setattr(validation, "evaluate_fixed_first_state", lambda *args, **kwargs: first)
    return context, settings, source


def test_source_vaccination_rt_accepts_roundoff_at_eligible_bound(source_at_vaccination_bound):
    context, settings, source = source_at_vaccination_bound
    raw_susceptible = np.asarray(context.initial_state.total) - source["first8"] - settings.vaccination.efficacy * np.asarray(source["minimum_coverage8"])
    assert -1e-12 < raw_susceptible.min() < 0
    validation._validate_source(context, settings, source)


@pytest.mark.parametrize("excess,message", [(1e-10, "cannot exceed susceptible"), (1e-5, "allocation is infeasible")])
def test_source_vaccination_rt_rejects_material_overvaccination(source_at_vaccination_bound, excess, message):
    context, settings, source = source_at_vaccination_bound
    source["minimum_coverage8"][0] += excess
    with pytest.raises(ValueError, match=message):
        validation._validate_source(context, settings, source)


def test_source_vaccination_rt_still_checks_saved_certificate(source_at_vaccination_bound):
    context, settings, source = source_at_vaccination_bound
    source["minimum_rt"] = 0.01
    with pytest.raises(ValueError, match="minimum-vaccine Rt"):
        validation._validate_source(context, settings, source)


def test_row_gate_rejects_duplicate_budget_before_accepting_any_cells(inputs, monkeypatch):
    from experiments.joint_vaccination_transition import engine

    context, settings, source = inputs
    source.update(row_id="example", profile="v6", r0=3.0)
    monkeypatch.setattr(engine, "source_context", lambda *args: (settings, context))
    monkeypatch.setattr(validation, "_validate_source", lambda *args: None)
    record = {"schema_version": "1.0", "row_id": "example", "source": deepcopy(source), "stage": "final", "manifest_sha256": "digest", "cells": [{"budget_index": 0}, {"budget_index": 0}]}
    with pytest.raises(ValueError, match="budget coordinates"):
        validation.validate_row(record, source, (0.0, 0.01), "digest")


@pytest.mark.parametrize("corruption", [None, "summary_content", "duplicate_coordinate", "validated_row"])
def test_aggregate_gate_checks_content_and_digest_without_writing(inputs, monkeypatch, tmp_path, corruption):
    from experiments.joint_vaccination_transition import configuration, run

    context, settings, source = inputs
    source.update(row_id="example", profile="v6", r0_index=20, r0=3.0, total_index=50, initial_intensity=0.5, vmin=None, vmin_status="infeasible_with_configured_efficacy", first_totals_per_capita={name: float(weights @ source["first8"]) for name, weights in context.objective_weights.items()}, total_population=context.total_population, contacts8=np.arange(1, 9).tolist(), contacts4=np.arange(1, 5).tolist(), population_weights8=context.population_weights.tolist(), screening_weights4=context.screening_resource_weights.tolist())
    policy = method_record(context, settings, source, np.zeros(8), np.zeros(4))
    cells = [{"budget_index": i, "vaccine_budget": i / 100, "chosen_method": "zero_budget" if i == 0 else "joint_search", "joint": policy, "vaccine_only": policy, "sequential": policy, "elapsed_seconds": 0.1, "cpu_seconds": 0.1, "evaluations": 1, "search_warnings": [], "repeat_scaled_spread": 0.0} for i in range(2)]
    row_file = tmp_path / "row.json.gz"
    with gzip.open(row_file, "wt", encoding="utf-8") as stream:
        json.dump({"cells": cells}, stream)
    prepared = {"manifest_sha256": "digest", "rows": [source]}
    prepared_file = tmp_path / "prepared.json.gz"
    with gzip.open(prepared_file, "wt", encoding="utf-8") as stream:
        json.dump(prepared, stream)
    gate = {"status": "valid", "error_count": 0, "manifest_sha256": "digest", "row_count": 1, "cell_count": 2, "row_digests": {"example": validation._sha(row_file)}, "branch_counts": {}, "search_warning_count": 0, "maximum_replay_error": 0.0, "maximum_equation_residual": 0.0}
    (tmp_path / "cells_validation.json").write_text(json.dumps(gate), encoding="utf-8")
    (tmp_path / "preflight.json").write_text(json.dumps({"prepared_sha256": validation._sha(prepared_file)}), encoding="utf-8")
    summary = pd.DataFrame([run.summary_record(source, cell) for cell in cells])
    if corruption == "summary_content":
        summary.loc[0, "joint_final"] += 0.01
    elif corruption == "duplicate_coordinate":
        summary.loc[1, "budget_index"] = 0
    summary.to_csv(tmp_path / "summary.csv.gz", index=False)
    metadata = {"manifest_sha256": "digest", "row_count": 1, "cell_count": 2, "summary_rows": 2, "summary_sha256": validation._sha(tmp_path / "summary.csv.gz"), "prepared_sha256": validation._sha(prepared_file), "cells_validation_sha256": validation._sha(tmp_path / "cells_validation.json")}
    (tmp_path / "run_metadata.json").write_text(json.dumps(metadata), encoding="utf-8")
    if corruption == "validated_row":
        with row_file.open("ab") as stream:
            stream.write(b"changed")
    monkeypatch.setattr(configuration, "verify_manifest", lambda *args: None)
    monkeypatch.setattr(run, "load_prepared", lambda *args: prepared)
    monkeypatch.setattr(run, "row_path", lambda *args, **kwargs: row_file)
    study = SimpleNamespace(output_root=tmp_path)
    manifest = {"row_count": 1, "cell_count": 2}
    if corruption is None:
        receipt = validation.validate_aggregate(study, manifest, check_only=True)
        assert receipt["status"] == "valid"
        assert receipt["summary_rows"] == 2
    else:
        with pytest.raises(ValueError):
            validation.validate_aggregate(study, manifest, check_only=True)
    assert not (tmp_path / "validation.json").exists()
