"""Hard provenance and incumbent gates for final-grid continuation."""
import copy
import json

import pytest

from experiments.joint_vaccination_transition import refinement_configuration as config
from experiments.joint_vaccination_transition.refinement_run import check_seed_retention, check_refinement_diagnostics


@pytest.fixture
def policy_cells():
    seed = {"budget_index": 5, "vaccine_budget": .05, "chosen_method": "joint_search", "joint": {"objective_per_capita": .2},
            "sequential": {"objective_per_capita": .21}, "vaccine_only": {"objective_per_capita": .25},
            "repeat_scaled_scores": [.2, .21], "repeat_scaled_spread": .01, "search_warnings": ["historical_limit"]}
    refined = copy.deepcopy(seed)
    refined["joint"]["objective_per_capita"] = .19
    refined["grid_refinement"] = {"seed_objective_per_capita": .2}
    return [refined], [seed]


def test_refinement_accepts_improvement_without_altering_comparators(policy_cells):
    current, seed = policy_cells
    check_seed_retention(current, seed, 1.)


@pytest.mark.parametrize("mutation,match", [
    (lambda c: c["joint"].update(objective_per_capita=.20001), "worsened"),
    (lambda c: c["sequential"].update(objective_per_capita=.19), "comparator"),
    (lambda c: c.update(repeat_scaled_spread=0.), "historical"),
    (lambda c: c.update(search_warnings=[]), "warnings"),
    (lambda c: c.update(budget_index=6), "budget"),
    (lambda c: c["grid_refinement"].update(seed_objective_per_capita=.19), "seed burden"),
])
def test_refinement_hard_gate_rejects_changed_contracts(policy_cells, mutation, match):
    current, seed = policy_cells
    mutation(current[0])
    with pytest.raises(ValueError, match=match):
        check_seed_retention(current, seed, 1.)


def test_analytical_seed_cannot_be_replaced_even_by_smaller_recorded_score(policy_cells):
    current, seed = policy_cells
    current[0]["chosen_method"] = seed[0]["chosen_method"] = "analytic_sufficient"
    with pytest.raises(ValueError, match="analytical"):
        check_seed_retention(current, seed, 1.)


def test_no_regression_tolerance_scales_with_objective_weights(policy_cells):
    current, seed = policy_cells
    current[0]["joint"]["objective_per_capita"] = .2 + 1e-11
    with pytest.raises(ValueError, match="worsened"):
        check_seed_retention(current, seed, .001)


def test_refinement_settings_pin_isolated_source_and_destinations():
    settings = config.load_settings()
    assert settings.output_root != settings.seed_root
    assert settings.row_count == 3636 and settings.cell_count == 367236
    assert settings.refinement["scaled_tolerance"] < settings.refinement["acceptance_scaled_tolerance"]
    assert settings.version == "v3_refinement"
    assert config.seed_binding(settings)["seed_generation_manifest_sha256"] == settings.pins["generation_manifest_sha256"]
    assert config.seed_binding(settings)["lineage_validation_revision_sha256"] == settings.lineage_pins["validation_revision_sha256"]


def test_v2_settings_and_binding_remain_readable_without_mutating_seed():
    settings = config.load_settings(config.ROOT / "config/experiments/joint_vaccination_transition_v2_refinement.json")
    assert settings.version == "v2_refinement"
    assert set(config.seed_binding(settings)) == {"seed_generation_manifest_sha256", "seed_validation_revision_sha256", "seed_summary_sha256"}


def test_manifest_rejects_foreign_record_before_comparing_inventory(tmp_path, monkeypatch):
    settings = config.load_settings()
    monkeypatch.setattr(config, "manifest_sha256", lambda _: "a" * 64)
    monkeypatch.setenv("JOINT_REFINEMENT_MANIFEST_SHA256", "b" * 64)
    with pytest.raises(ValueError, match="fingerprint"):
        config.load_manifest(settings)


def test_new_solver_warning_cannot_be_hidden(policy_cells):
    current, _ = policy_cells
    current[0]["grid_refinement"].update(solver_trace=[{"mode": "joint_de", "success": False}], search_limit_count=1, local_unsuccessful_count=0,
        global_optimality_certified=False, strong_search_runs=[], strong_repeat_scaled_spread=0., evaluation_failure_count=0, evaluation_failure_messages=[], warnings=[], total_scaled_improvement=.01)
    with pytest.raises(ValueError, match="warnings"):
        check_refinement_diagnostics(current[0], 1., 1e-6)
    current[0]["grid_refinement"]["warnings"] = ["grid_refinement_DE_search_limit"]
    check_refinement_diagnostics(current[0], 1., 1e-6)
