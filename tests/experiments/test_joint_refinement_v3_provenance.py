"""Independent seed identities and complete v3 local-search acceptance gates."""
import copy
import hashlib
import json
from types import SimpleNamespace

import pytest

from experiments.joint_vaccination_transition import refinement_configuration as config
from experiments.joint_vaccination_transition.refinement_run import check_local_audit, check_local_gate, check_seed_retention, check_strong_coverage, initialize_seed_cells


def test_v3_starts_fresh_diagnostics_and_preserves_v2_bytes():
    source = {"budget_index": 5, "vaccine_budget": .05, "chosen_method": "joint_search", "joint": {"objective_per_capita": .2},
              "sequential": {"objective_per_capita": .22}, "vaccine_only": {"objective_per_capita": .25},
              "repeat_scaled_scores": [.2, .21], "repeat_scaled_spread": .01, "search_warnings": ["old_limit"],
              "grid_refinement": {"seed_objective_per_capita": .3, "total_scaled_improvement": .1, "solver_trace": [{"success": False}]}}
    rows = [{"cells": [source]}]
    original = copy.deepcopy(rows)
    settings = SimpleNamespace(version="v3_refinement", pins={"generation_manifest_sha256": "a" * 64})
    current = initialize_seed_cells(settings, rows)[0]
    assert rows == original and "grid_refinement" not in current[0]
    current[0]["grid_refinement"] = {"seed_objective_per_capita": .2, "total_scaled_improvement": .01}
    current[0]["joint"]["objective_per_capita"] = .19
    check_seed_retention(current, [source], 1., "a" * 64)
    current[0]["seed_refinement_diagnostics"]["grid_refinement"]["total_scaled_improvement"] = 0.
    with pytest.raises(ValueError, match="historical v2"):
        check_seed_retention(current, [source], 1., "a" * 64)


@pytest.fixture
def local_audit():
    cells = [[{"chosen_method": "joint_search"}, {"chosen_method": "analytic_sufficient"}]]
    audit = {"cells": [{"row_index": 0, "budget_column": 0, "scaled_gap": 0., "local_starts_attempted": 2,
                        "local_expected_starts": 2,
                        "evaluation_failure_count": 0, "local_unsuccessful_count": 1, "comparisons": 1}],
             "max_scaled_gap": 0., "coverage_count": 1, "skipped_sufficient_count": 1, "comparison_count": 1,
             "local_optimization": True, "evaluation_failure_count": 0}
    return audit, cells


def test_complete_local_audit_discloses_unsuccessful_search_without_hiding_coverage(local_audit):
    audit, cells = local_audit
    checked = check_local_audit(audit, cells, 1e-6)
    assert checked[(0, 0)]["local_unsuccessful_count"] == 1


@pytest.mark.parametrize("mutation,match", [
    (lambda a: a.update(cells=[]), "cover every shortage"),
    (lambda a: a["cells"].append(copy.deepcopy(a["cells"][0])), "cover every shortage"),
    (lambda a: a.update(local_optimization=False), "cover every shortage"),
    (lambda a: a["cells"][0].update(local_starts_attempted=0), "omitted optimization"),
    (lambda a: a["cells"][0].update(local_starts_attempted=1), "omitted optimization"),
    (lambda a: a["cells"][0].pop("local_expected_starts"), "distinct-start coverage"),
    (lambda a: a["cells"][0].update(comparisons=0), "adjacent policy start"),
    (lambda a: a["cells"][0].update(evaluation_failure_count=1), "numerical failures"),
    (lambda a: a["cells"][0].update(scaled_gap=1.01e-6), "improving reoptimized"),
    (lambda a: a["cells"][0].update(scaled_gap=float("nan")), "improving reoptimized"),
    (lambda a: a.update(max_scaled_gap=1e-7), "summary"),
])
def test_local_audit_is_a_hard_complete_gate(local_audit, mutation, match):
    audit, cells = local_audit
    mutation(audit)
    with pytest.raises(ValueError, match=match):
        check_local_audit(audit, cells, 1e-6)


def test_all_analytic_grid_is_explicitly_skipped():
    audit = {"cells": [], "max_scaled_gap": 0., "coverage_count": 0, "skipped_sufficient_count": 1,
             "comparison_count": 0, "local_optimization": True, "evaluation_failure_count": 0}
    assert check_local_audit(audit, [[{"chosen_method": "analytic_sufficient"}]], 1e-6) == {}


def test_aggregate_gate_requires_complete_local_counts():
    gate = {"max_local_scaled_gap": 0., "local_audit_coverage_count": 3, "local_audit_expected_count": 3,
            "local_audit_comparison_count": 10, "local_audit_skipped_sufficient_count": 7,
            "local_audit_unsuccessful_count": 1, "local_audit_evaluation_failure_count": 0}
    check_local_gate(gate, 10, 1e-6)
    gate["local_audit_expected_count"] = 4
    with pytest.raises(ValueError, match="complete numerical coverage"):
        check_local_gate(gate, 10, 1e-6)


def test_strong_search_budget_cannot_hide_unvisited_suspicious_cells():
    diagnostics = {"strong_search_coverage_complete": True, "suspicious_cell_count": 2,
                   "strong_search_coordinates": [{"row_index": 0, "budget_column": 1}]}
    with pytest.raises(ValueError, match="all suspicious"):
        check_strong_coverage(diagnostics)
    diagnostics["strong_search_coordinates"].append({"row_index": 0, "budget_column": 2})
    check_strong_coverage(diagnostics)


def test_snapshot_checks_old_source_bytes_without_requiring_current_code_identity(tmp_path, monkeypatch):
    monkeypatch.setattr(config, "ROOT", tmp_path)
    log = tmp_path / "logs/joint_vaccination_transition/v3_refinement"
    old = log / "source_snapshots/v2/experiments/model.py"
    old.parent.mkdir(parents=True)
    old.write_text("v2", encoding="utf-8")
    current = tmp_path / "experiments/model.py"
    current.parent.mkdir()
    current.write_text("v3", encoding="utf-8")
    old_hash = hashlib.sha256(old.read_bytes()).hexdigest()
    ledger = {"manifest_sha256": "a" * 64, "records": [{"source": "experiments/model.py", "snapshot": old.relative_to(tmp_path).as_posix(), "sha256": old_hash}]}
    ledger_path = log / "v2_source_snapshot.json"
    ledger_path.write_text(json.dumps(ledger), encoding="utf-8")
    settings = SimpleNamespace(log_root=log, pins={"generation_manifest_sha256": "a" * 64},
                               snapshot_record={"path": ledger_path.relative_to(tmp_path).as_posix(), "sha256": config.sha256_file(ledger_path)})
    manifest = {"scientific_code_records": [{"path": "experiments/model.py", "sha256": old_hash, "bytes": 2}]}
    assert config.verify_source_snapshot(settings, manifest) == ledger
    old.write_text("tampered", encoding="utf-8")
    with pytest.raises(ValueError, match="preserved v2 source changed"):
        config.verify_source_snapshot(settings, manifest)


def test_original_lineage_uses_preserved_validation_code_not_current_v3_code(tmp_path):
    root = tmp_path / "v1"
    revision = root / "validation_revisions/r1"
    revision.mkdir(parents=True)
    for path in (root / "input_manifest.json", root / "prepared.json.gz", revision / "cells_validation.json", revision / "summary.csv.gz"):
        path.write_bytes(b"immutable")
    digest = config.sha256_file
    preserved = {"path": "experiments/shared_submit.py", "sha256": "a" * 64, "bytes": 100}
    record = {"revision": "r1", "generation_manifest_sha256": digest(root / "input_manifest.json"), "current_code_records": [preserved]}
    (revision / "revision.json").write_text(json.dumps(record), encoding="utf-8")
    final = {"status": "valid", "error_count": 0, "manifest_sha256": record["generation_manifest_sha256"],
             "validation_revision_sha256": digest(revision / "revision.json"), "row_count": 3636, "cell_count": 367236,
             "cells_validation_sha256": digest(revision / "cells_validation.json"), "summary_sha256": digest(revision / "summary.csv.gz"),
             "prepared_sha256": digest(root / "prepared.json.gz")}
    (revision / "validation.json").write_text(json.dumps(final), encoding="utf-8")
    settings = SimpleNamespace(lineage_pins={"generation_manifest_sha256": record["generation_manifest_sha256"],
        "validation_revision_sha256": final["validation_revision_sha256"], "validation_sha256": digest(revision / "validation.json"), "summary_sha256": final["summary_sha256"]})
    seed_settings = SimpleNamespace(seed_root=root, seed_revision_root=revision)
    manifest = {"scientific_code_records": [preserved.copy()]}
    config.verify_original_lineage(settings, seed_settings, manifest)
    manifest["scientific_code_records"][0]["sha256"] = "b" * 64
    with pytest.raises(ValueError, match="validation code was not preserved"):
        config.verify_original_lineage(settings, seed_settings, manifest)


@pytest.mark.parametrize("field,value", [("local_starts", 4), ("strong_max_cells", 24), ("strong_min_separation", 3), ("local_improvement_trigger", 1e-6)])
def test_v3_cannot_silently_restore_conditional_or_sparse_search(monkeypatch, field, value):
    original = config.json.loads
    def altered(text):
        raw = original(text)
        if raw.get("version") == "v3_refinement":
            raw["refinement"][field] = value
        return raw
    monkeypatch.setattr(config.json, "loads", altered)
    with pytest.raises(ValueError, match="v3"):
        config.load_settings()
