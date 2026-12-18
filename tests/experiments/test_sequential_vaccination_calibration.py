"""Calibration must not cross the B barrier or conceal failed processes."""
from types import SimpleNamespace
from pathlib import Path
import copy
import hashlib
import json
import subprocess
import time

import pytest

from exploration_pipeline.prototypes import sequential_vaccination_transition_calibration as calibration
from experiments.sequential_vaccination_transition import artifacts


def valid(audit=False):
    result = {"status": "valid_with_warnings", "error_count": 0, "errors": [], "numerical_evaluation_failure_count": 0}
    if audit:
        result.update(expected_distinct_starts=3, attempted_distinct_starts=3, scaled_gap=0.0, direct_reuse_scaled_gap=0.0)
    return result


@pytest.mark.parametrize("field,value", [("scaled_gap", float("nan")), ("scaled_gap", 1.01e-6), ("direct_reuse_scaled_gap", 2e-6), ("expected_distinct_starts", True), ("attempted_distinct_starts", 2), ("attempted_distinct_starts", True), ("numerical_evaluation_failure_count", 1), ("numerical_evaluation_failure_count", False), ("error_count", 1), ("error_count", False), ("numerical_failures", [{"hidden": True}])])
def test_bad_audit_cannot_enter_B_freeze(field, value):
    result = valid(True)
    result[field] = value
    assert not calibration.accepted(result, True)


def test_complete_fixed_sample_plan_has_all_profile_R0_pairs_and_three_histories():
    thresholds = (.35, .69, .70, .41, .35, .43, .16, .06, .35, .15, .02, 0.)
    rows = {}
    for (chunk, initial, _), threshold in zip(calibration.BASE_CASES, thresholds):
        rows[(chunk, initial)] = {"row_id": f"row_{chunk}_{initial}", "profile": ("v5", "v6", "v7")[chunk // 12], "r0": (2, 5, 8, 11)[chunk % 12 // 3], "objective": ("cumulative_infections", "deaths", "yll")[chunk % 3], "vmin": threshold}
    cases = calibration.cases_for_sources(SimpleNamespace(rows=rows))
    assert len(cases) == len({c["name"] for c in cases}) == 29
    assert len({(c["profile"], c["r0"]) for c in cases}) == 12
    assert sum(c["compare_history_audit"] for c in cases) == 3
    assert sum(c["category"] == "first_sufficient_budget" for c in cases) == 11


@pytest.mark.parametrize("outcomes", [[], [{"case_name": "a", "phase": "B_search", "exit_code": 0}], [{"case_name": "a", "phase": "B_search", "exit_code": 0}, {"case_name": "a", "phase": "B_audit", "exit_code": 1}], [{"case_name": "a", "phase": "B_search", "exit_code": 0}] * 2])
def test_failed_incomplete_duplicate_B_cannot_publish_barrier(monkeypatch, tmp_path, outcomes):
    monkeypatch.setattr(calibration, "publish_json", lambda *a, **k: pytest.fail("must not publish an incomplete B freeze"))
    with pytest.raises(ValueError, match="all sampled B"):
        calibration.freeze_sample_B(tmp_path, "a" * 64, [{"name": "a"}], outcomes)


def test_timeout_has_no_retry(monkeypatch, tmp_path):
    case = {"name": "K00_I000_B000"}
    (tmp_path / case["name"]).mkdir()
    monkeypatch.setattr(calibration, "calibration_owner", Path)
    commands = []
    receipts = []
    def execute(command, **kwargs):
        commands.append(command)
        raise subprocess.TimeoutExpired(command, kwargs["timeout"])
    monkeypatch.setattr(calibration.subprocess, "run", execute)
    monkeypatch.setattr(calibration, "publish_json", lambda root, path, value: receipts.append(value))
    result = calibration.dispatch_phase(tmp_path, "a" * 64, case, "B_search", time.monotonic() + 10)
    assert len(commands) == len(receipts) == 1
    assert result["status"] == "phase_wall_limit"
    assert result["exit_code"] is None


def test_expired_dispatch_does_not_start_process(monkeypatch, tmp_path):
    monkeypatch.setattr(calibration, "calibration_owner", Path)
    monkeypatch.setattr(calibration.subprocess, "run", lambda *a, **k: pytest.fail("expired dispatcher must not create a worker"))
    result = calibration.dispatch_phase(tmp_path, "a" * 64, {"name": "K00_I000_B000"}, "C_search", time.monotonic() - 1)
    assert result["status"] == "not_run_total_wall_limit"


def test_two_worker_bound_enforced_before_source_loading():
    with pytest.raises(ValueError, match="two"):
        calibration.run("unused", workers=3)


@pytest.fixture
def case():
    return {"name": "K12_I074_B025", "row_id": "v6_infections_i074", "chunk_index": 12, "initial_index": 74, "budget_index": 25, "source_sha256": "b" * 64, "compare_history_audit": True}


def bound_result(case, phase, audit=False):
    return {**valid(audit), "stage": phase[0], "source_coordinates": {k: case[k] for k in ("row_id", "chunk_index", "initial_index", "budget_index")}, "source_sha256": case["source_sha256"], "vaccine_budget": .25,
            "calibration": {"manifest_sha256": "a" * 64, "case_name": case["name"], "phase": phase, "full_grid_acceptance": False, "neighbor_scope": "accepted_v2_baselines", "propagation_rounds": 0, "source_binding": {}, "sample_B_freeze": None, "search_record": None},
            "policy": {"coverage8": [0.] * 8, "screening4": [0.] * 4}}


@pytest.mark.parametrize("change", [lambda r: r["source_coordinates"].update(budget_index=26), lambda r: r.update(stage="C"), lambda r: r.update(source_sha256="f" * 64), lambda r: r["calibration"].update(phase="B_audit"), lambda r: r["calibration"].update(manifest_sha256="e" * 64), lambda r: r["calibration"].update(propagation_rounds=1)])
def test_same_case_name_cannot_mask_wrong_scientific_coordinate_or_phase(case, change):
    result = bound_result(case, "B_search")
    change(result)
    with pytest.raises(ValueError):
        calibration.validate_result_binding(result, case, "a" * 64, "B_search")


def test_freeze_rejects_other_B_coordinate_despite_same_case_label(monkeypatch, tmp_path, case):
    search, audit = bound_result(case, "B_search"), bound_result(case, "B_audit", True)
    search["source_coordinates"]["initial_index"] = 75
    search_pin, audit_pin = {"name": "search"}, {"name": "audit"}
    audit["calibration"]["search_record"] = search_pin
    monkeypatch.setattr(calibration, "read_record", lambda owner, record: search if record == search_pin else audit)
    monkeypatch.setattr(calibration, "publish_json", lambda *a, **k: pytest.fail("wrong target must not be frozen"))
    outcomes = [{"case_name": case["name"], "phase": phase, "exit_code": 0, "record": record} for phase, record in (("B_search", search_pin), ("B_audit", audit_pin))]
    with pytest.raises(ValueError, match="coordinate/stage/source"):
        calibration.freeze_sample_B(tmp_path, "a" * 64, [case], outcomes)


@pytest.fixture
def calibration_root(tmp_path, monkeypatch):
    monkeypatch.setattr(calibration, "ROOT", tmp_path)
    monkeypatch.setattr(artifacts.configuration, "ROOT", tmp_path)
    owner = tmp_path / calibration.OWNER / "v1/test"
    owner.mkdir(parents=True)
    return owner


def test_worker_rejects_duplicate_manifest_keys_before_loading_sources(calibration_root, monkeypatch):
    payload = b'{"config":"x","config":"y"}'
    path = calibration_root / "run_manifest.json"
    path.write_bytes(payload)
    monkeypatch.setattr(calibration, "load_config", lambda *a: pytest.fail("strict JSON must reject before source loading"))
    with pytest.raises(ValueError, match="duplicate"):
        calibration.worker(path, hashlib.sha256(payload).hexdigest(), "K12_I074_B025", "B_search")


def test_worker_rejects_arbitrary_phase_and_formal_output_owner(calibration_root):
    with pytest.raises(ValueError, match="phase"):
        calibration.worker(calibration_root / "run_manifest.json", "a" * 64, "K12_I074_B025", "shell")
    with pytest.raises(ValueError, match="exploration owner"):
        calibration.worker(calibration.ROOT / artifacts.FORMAL_ROOTS[0] / "run_manifest.json", "a" * 64, "K12_I074_B025", "B_search")


def test_C_dispatch_requires_saved_freeze_pin_before_subprocess(calibration_root, monkeypatch, case):
    monkeypatch.setattr(calibration.subprocess, "run", lambda *a, **k: pytest.fail("C must not run before a pinned B freeze"))
    with pytest.raises(ValueError, match="freeze pin"):
        calibration.dispatch_phase(calibration_root, "a" * 64, case, "C_search", time.monotonic() + 10)


def test_certificate_audit_strips_only_wrapper_without_changing_source_file(calibration_root, monkeypatch, case):
    manifest = {"config": "config.json", "cases": [case], "code_records": [], "search_limits": calibration.SearchLimits().__dict__}
    manifest_record = artifacts.publish_json(calibration_root, "run_manifest.json", manifest)
    manifest_sha = manifest_record["sha256"]
    search = bound_result(case, "B_search")
    search["certificate_kind"] = "unique_zero_budget_vaccination"
    search["calibration"]["manifest_sha256"] = manifest_sha
    search_record = artifacts.publish_json(calibration_root, case["name"] + "/B_search.json", search)
    point = {"source": {"profile": "v6", "r0": 2}, "cell": {}, "neighbors": [], "binding": {}}
    monkeypatch.setattr(calibration, "load_config", lambda *a: {})
    monkeypatch.setattr(calibration, "load_sources", lambda *a: SimpleNamespace())
    monkeypatch.setattr(calibration, "validate_manifest", lambda *a: None)
    monkeypatch.setattr(calibration, "verify_code", lambda *a: None)
    monkeypatch.setattr(calibration, "load_case", lambda *a: point)
    monkeypatch.setattr(calibration, "source_context", lambda *a: (object(), object()))
    received = []
    def validate(context, settings, source, cell, certificate, fixed=None):
        received.append(certificate)
        assert "calibration" not in certificate
        assert set(certificate) == set(search) - {"calibration"}
        return bound_result(case, "B_audit", True)
    monkeypatch.setattr(calibration, "validate_certificate", validate)
    assert calibration.worker(calibration_root / "run_manifest.json", manifest_sha, case["name"], "B_audit") == 0
    assert len(received) == 1
    assert artifacts.read_record(calibration_root, search_record) == search


def test_manifest_refuses_changed_limits_before_code_execution(monkeypatch):
    config = {"config_path": "config.json", "search": {"local_maxiter": 400}}
    manifest = {"schema_version": "1.0", "config": "config.json", "search_limits": {"local_maxiter": 9999999}, "source_identity": {}}
    with pytest.raises(ValueError, match="search manifest"):
        calibration.validate_manifest(manifest, config, SimpleNamespace(identity={}))


def test_manifest_cannot_omit_current_code_inventory():
    with pytest.raises(ValueError, match="exact code/config inventory"):
        calibration.verify_code({"config": "config.json", "code_records": []})
