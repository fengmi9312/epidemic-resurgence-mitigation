"""Analysis selects explicit generations and preserves objective units under spawn."""
from concurrent.futures import ProcessPoolExecutor
import gzip
import json
import multiprocessing

import pandas as pd
import pytest

from analysis_pipeline.script_tmp import analyze_joint_vaccination_transition_refined as analysis


def test_default_and_legacy_analysis_select_the_correct_predecessors():
    current = analysis.load_settings()
    legacy = analysis.load_settings(analysis.ROOT / "config/experiments/joint_vaccination_transition_v2_refinement.json")
    assert current.version == "v3_refinement" and current.seed_root.name == "v2_refinement"
    assert current.seed_revision_root == current.seed_root
    assert legacy.seed_root.name == "v1_recovery1" and legacy.seed_revision_root.name == "r1"


def test_physical_outcomes_keep_their_own_units_and_do_not_assume_all_improve():
    row = {"profile": "v6", "objective": "cumulative_infections", "r0": 5, "total_index": 68, "budget_index": 31,
           "chosen_method": "joint_search", "joint_final": .2, "old_joint_final": .21, "sequential_final": .22, "old_sequential_final": .22,
           "warning_count": 0, "old_warning_count": 0, "refinement_warning_count": 0, "old_refinement_warning_count": 1,
           "final_neighbor_scaled_gap": 0., "final_policy_jump": .2, "npi_total": .5, "old_npi_total": .6,
           "vaccine_used": .31, "old_vaccine_used": .31, "vaccine_preference_pp": 5., "old_vaccine_preference_pp": 9.,
           "npi_preference_pp": -8., "old_npi_preference_pp": -12., "final_local_scaled_gap": 0.,
           "final_local_expected_starts": 5, "final_local_starts_attempted": 5, "final_local_unsuccessful_count": 1,
           "joint_cumulative_infections_per_capita": .2, "old_joint_cumulative_infections_per_capita": .21,
           "joint_deaths_per_capita": .002, "old_joint_deaths_per_capita": .001,
           "joint_yll_per_capita": .01, "old_joint_yll_per_capita": .011}
    result = analysis.summarize_group(pd.DataFrame([row]), "cumulative_infections")
    assert result["old_minus_new"]["max"] == pytest.approx(1.)
    assert result["physical_outcome_changes"]["deaths"]["old_minus_new"]["min"] == pytest.approx(-100.)
    assert result["physical_outcome_changes"]["yll"]["old_minus_new"]["max"] == pytest.approx(100.)
    assert result["physical_outcome_changes"]["deaths"]["increased_gt_1e_minus_6_units"] == 1
    assert result["local_audit"]["expected_distinct_starts"] == 5
    assert result["seed_refinement_warning_cells"] == 1


def write_row(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt", encoding="utf-8") as stream:
        json.dump(value, stream)


@pytest.fixture
def row_task(tmp_path):
    new_root, old_root = tmp_path / "new", tmp_path / "old"
    source = {"row_id": "v6_infections_i068", "chunk_index": 0, "profile": "v6", "objective": "cumulative_infections", "r0": 5, "total_index": 68}
    joint = {"coverage8": [.1] * 8, "screening4": [.2] * 4, "npi_total": .2, "vaccine_used": .1,
             "rt_after_transition": 1., "totals_per_capita": {"cumulative_infections": .2, "deaths": .001, "yll": .01}}
    cells = [{"budget_index": i, "chosen_method": "joint_search", "joint": joint, "sequential": {"objective_per_capita": .21},
              "search_warnings": ["historical"], "grid_refinement": {"warnings": ["new_limit"], "final_local_expected_starts": 1,
              "final_local_starts_attempted": 1, "final_local_unsuccessful_count": 0, "final_local_scaled_gap": 0.},
              "seed_refinement_diagnostics": {"version": "v2_refinement", "generation_manifest_sha256": "seed",
              "grid_refinement": {"warnings": ["seed_limit"], "visits": 7}}} for i in range(101)]
    relative = "rows/chunk_00/v6_infections_i068.json.gz"
    old_path, new_path = old_root / relative, new_root / relative
    write_row(old_path, {"row_id": source["row_id"], "manifest_sha256": "seed", "source": source, "cells": cells})
    old_hash = analysis.digest(old_path)
    write_row(new_path, {"row_id": source["row_id"], "manifest_sha256": "new", "seed_generation_manifest_sha256": "seed",
                        "seed_row_sha256": old_hash, "source": source, "cells": cells})
    return (source, str(new_root), str(old_root), "new", "seed", analysis.digest(new_path), old_hash, "v3_refinement")


def test_spawn_uses_explicit_roots_and_pins_and_reports_preserved_warnings(row_task):
    with ProcessPoolExecutor(max_workers=1, mp_context=multiprocessing.get_context("spawn")) as pool:
        historical, seed, new, counts, known = pool.submit(analysis.row_details, row_task).result()
    assert historical == {"historical": 101} and seed == {"seed_limit": 101} and new == {"new_limit": 101}
    assert counts["local_audit_coverage_count"] == 101
    assert counts["local_audit_expected_distinct_starts"] == counts["local_audit_attempted_distinct_starts"] == 101
    assert [(r["total_index"], r["budget_index"]) for r in known] == [(68, 31)]


def test_row_analysis_rejects_changed_pinned_identity(row_task):
    task = list(row_task)
    task[4] = "wrong_seed"
    with pytest.raises(ValueError, match="identity mismatch"):
        analysis.row_details(task)


def test_legacy_row_analysis_has_no_current_version_global(row_task):
    task = (*row_task[:-1], "v2_refinement")
    historical, seed, new, counts, known = analysis.row_details(task)
    assert seed == {} and counts["local_audit_coverage_count"] == 0
    assert known[0]["budget_index"] == 31


def test_known_patch_coordinates_include_the_newly_diagnosed_examples():
    assert analysis.KNOWN == {(68, 31), (85, 29), (83, 40), (83, 43)}
