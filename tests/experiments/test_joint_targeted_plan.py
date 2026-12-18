"""Metadata-only scope and ownership checks for the isolated joint restart."""
import copy

import pytest

from experiments.joint_vaccination_transition import targeted_plan as plan


def receipt(chunk=12):
    cells = [{"row_index": x, "total_index": x, "budget_column": b, "budget_index": b, "policy_jump": 0., "scaled_gap": 0., "evaluation_failure_count": 0, "local_starts_attempted": 5, "local_expected_starts": 5} for x in range(8, 13) for b in range(10, 15)]
    return {"chunk_index": chunk, "manifest_sha256": plan.MANIFEST_SHA256, "cell_count": 10201, "row_count": 101, "local_audit": {"cells": cells, "coverage_count": len(cells), "evaluation_failure_count": 0}}


def test_requested_band_has_one_orthogonal_halo_without_analytic_expansion():
    selected, counts = plan.select_coordinates(receipt(), 12)
    selected = set(map(tuple, selected))
    assert (10, 12) in selected and (9, 12) in selected and (10, 11) in selected
    assert (9, 11) not in selected and (8, 12) not in selected and (13, 12) not in selected
    assert counts["explicit_region_count"] == 9 and counts["selected_count"] == 15


def test_inclusive_jump_threshold_and_unselected_regions():
    value = receipt(1)
    value["local_audit"]["cells"][12]["policy_jump"] = .2
    selected, counts = plan.select_coordinates(value, 1)
    assert set(map(tuple, selected)) == {(10, 12), (9, 12), (11, 12), (10, 11), (10, 13)}
    assert counts["jump_core_count"] == 1 and counts["explicit_region_count"] == 0


@pytest.mark.parametrize("field,value", [("policy_jump", float("nan")), ("scaled_gap", 1.1e-6), ("evaluation_failure_count", 1), ("local_starts_attempted", 4), ("row_index", True), ("budget_index", 17)])
def test_invalid_or_unaccepted_saved_metadata_is_rejected(field, value):
    original = receipt()
    original["local_audit"]["cells"][0][field] = value
    with pytest.raises(ValueError):
        plan.select_coordinates(original, 12)


def test_duplicate_coordinates_and_wrong_source_identity_rejected():
    original = receipt()
    original["local_audit"]["cells"].append(copy.deepcopy(original["local_audit"]["cells"][0]))
    with pytest.raises(ValueError):
        plan.select_coordinates(original, 12)
    original = receipt()
    original["manifest_sha256"] = "0" * 64
    with pytest.raises(ValueError):
        plan.select_coordinates(original, 12)


def test_row_runs_are_lossless_and_preserve_holes():
    coordinates = [(5, 9), (5, 10), (5, 12), (6, 0), (6, 1)]
    runs = plan.row_runs(coordinates)
    assert runs == [[5, 9, 10], [5, 12, 12], [6, 0, 1]]
    assert [(x, b) for x, lo, hi in runs for b in range(lo, hi + 1)] == coordinates


@pytest.mark.parametrize("path", ["../outside.json", "AnalysisData/plan.json", "ExperimentalDataTmp/plan.json", ".git/plan.json"])
def test_plan_owner_does_not_write_protected_paths(path):
    with pytest.raises(ValueError):
        plan.owned(path)


def test_verified_bytes_rejects_changed_metadata(tmp_path):
    path = tmp_path / "receipt.json"
    path.write_bytes(b"{}")
    with pytest.raises(ValueError):
        plan.verified_bytes(path, {"bytes": 2, "sha256": "0" * 64})
