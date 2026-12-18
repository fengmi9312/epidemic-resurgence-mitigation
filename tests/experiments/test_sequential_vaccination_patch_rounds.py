"""Mock-only phase barriers, immutable inputs and bounded-process contracts."""
from copy import deepcopy
import json
from pathlib import Path
import subprocess
import time
from types import SimpleNamespace

import pytest

from exploration_pipeline.prototypes import sequential_vaccination_transition_patch_rounds as runner


def numerical(i=74, b=24, **extra):
    value = {"stage": "C", "source_coordinates": {"chunk_index": 12, "initial_index": i, "budget_index": b},
             "policy": {"coverage8": [.1] * 8, "screening4": [.2] * 4}, "fixed_coverage_sha256": runner.opt.array_sha256([.1] * 8),
             "status": "valid_with_warnings", "error_count": 0, "errors": [], "warnings": [], "numerical_evaluation_failure_count": 0,
             "numerical_failures": [], "scaled_improvement": 0., "direct_reuse_scaled_gap": 0., "scaled_gap": 0.,
             "expected_distinct_starts": 5, "attempted_distinct_starts": 5, "wall_seconds": .2, "cpu_seconds": .1}
    value.update(extra)
    return value


def write(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value), encoding="utf-8")
    return runner.file_record(path)


@pytest.fixture
def patch(tmp_path):
    cases = []
    for i, b in sorted(runner.CASES):
        name = f"I{i:03d}_B{b:03d}"
        initial = write(tmp_path / (name + "_initial.json"), numerical(i, b))
        fixed = runner.opt.array_sha256([.1] * 8)
        cases.append({"name": name, "initial_index": i, "budget_index": b, "initial_search": initial,
                      "pilot_B": write(tmp_path / (name + "_B.json"), {"policy": {"coverage8": [.1] * 8}}), "fixed_coverage_sha256": fixed})
    return cases


@pytest.fixture
def calibration(monkeypatch):
    phase = numerical()
    outcomes = [{"case_name": str(i), "phase": p, "status": "completed", "exit_code": 0, "record": {"path": "phase"}} for i in range(29) for p in ("B_search", "B_audit", "C_search", "C_audit")]
    outcomes += [{"case_name": str(i), "phase": "C_history", "status": "completed", "exit_code": 0, "record": {"path": "phase"}} for i in range(3)]
    result = {"status": "valid_with_warnings", "expected_phases": 119, "completed_phases": 119, "outcomes": outcomes,
              "source_and_code_unchanged": True, "full_grid_acceptance": False, "production_ready": False, "server_job_ids": [], "failure": None}
    review = {"status": "valid_with_warnings", "error_count": 0, "complete_bounded_calibration_review": True, "calibration_result": {"path": "result"}, "active_exec_session": None, "production_ready": False}
    records = {"review": review, "result": result, "phase": phase}
    monkeypatch.setattr(runner, "read_pin", lambda record: deepcopy(records[record["path"]]))
    return review, result, phase


def test_complete_calibration_only(calibration):
    assert runner.calibration_gate({"path": "review"})["complete_bounded_calibration_review"]


@pytest.mark.parametrize("mutation", ("running", "missing", "duplicate", "failed", "NaN", "notreviewed", "production"))
def test_incomplete_calibration_cannot_unlock(calibration, mutation):
    review, result, phase = calibration
    if mutation == "running": review["active_exec_session"] = 12
    if mutation == "missing": result["outcomes"].pop()
    if mutation == "duplicate": result["outcomes"][-1] = result["outcomes"][-2]
    if mutation == "failed": result["outcomes"][0]["exit_code"] = 1
    if mutation == "NaN": phase["scaled_gap"] = float("nan")
    if mutation == "notreviewed": review["complete_bounded_calibration_review"] = False
    if mutation == "production": result["production_ready"] = True
    with pytest.raises(ValueError): runner.calibration_gate({"path": "review"})


@pytest.mark.parametrize("args", ((3, 1200, 5400), (True, 1200, 5400), (2, 1201, 5400), (2, 1200, 5401), (2, float("nan"), 5400), (2, 0, 5400)))
def test_process_and_wall_limits(args):
    with pytest.raises(ValueError): runner.check_limits(*args)


def test_changed_fixed_B_and_coordinate_rejected(patch):
    case = patch[0]
    value = runner.read_pin(case["initial_search"])
    value["policy"]["coverage8"][0] += .001
    with pytest.raises(ValueError, match="fixed B"): runner.checked_policy(value, case)
    value = runner.read_pin(case["initial_search"])
    value["source_coordinates"]["initial_index"] = 73
    with pytest.raises(ValueError, match="coordinate"): runner.checked_policy(value, case)


def test_pin_replacement_rejected(patch):
    record = patch[0]["initial_search"]
    (runner.ROOT / record["path"]).write_text("{}", encoding="utf-8")
    with pytest.raises(ValueError, match="hash mismatch"): runner.read_pin(record)


def test_epoch_complete_and_target_neighbors(tmp_path, patch):
    manifest = {"cases": patch}
    histories = {c["name"]: [] for c in patch}
    with pytest.raises(ValueError, match="missing"): runner.freeze_epoch(tmp_path, manifest, "a" * 64, "bad", {patch[0]["name"]: []})
    assert not (tmp_path / "bad.epoch.json").exists()
    record = runner.freeze_epoch(tmp_path, manifest, "a" * 64, "initial", histories)
    point = {"source": {"total_index": 74}, "cell": {"budget_index": 24}, "neighbors": []}
    for i, b in ((73, 24), (75, 24), (74, 23), (74, 25)):
        point["neighbors"].append({"source": {"total_index": i}, "cell": {"budget_index": b, "sequential": {"coverage8": [.3] * 8, "screening4": [.8] * 4}}})
    current = runner.policy_vector(numerical()["policy"])
    epoch = runner.target_epoch(manifest, "a" * 64, record, point, current, "propagation_0", tmp_path)
    assert len(epoch["neighbors"]) == 4
    assert [p["policy"][-1] for p in epoch["neighbors"]] == [.8, .2, .8, .2]
    assert epoch["grid_sha256"] == record["sha256"]
    point["neighbors"].pop()
    with pytest.raises(ValueError, match="exact four"): runner.target_epoch(manifest, "a" * 64, record, point, current, "propagation_0", tmp_path)
    with pytest.raises(ValueError, match="epoch owner/path"): runner.target_epoch(manifest, "a" * 64, record, point, current, "propagation_1", tmp_path)


def test_epoch_failed_policy_prevents_publish(tmp_path, patch):
    histories = {c["name"]: [] for c in patch}
    value = numerical(error_count=1, status="failed", errors=["audit failed"])
    histories[patch[0]["name"]] = [write(tmp_path / "failed.json", {"numerical": value})]
    with pytest.raises(ValueError): runner.freeze_epoch(tmp_path, {"cases": patch}, "a" * 64, "failed_epoch", histories)
    assert not (tmp_path / "failed_epoch.epoch.json").exists()


def test_rescue_trigger_and_one_hop_only(patch):
    polish = {c["name"]: {"scaled_improvement": 0.} for c in patch}
    direct = {c["name"]: {"direct_reuse_scaled_gap": 0.} for c in patch}
    polish["I074_B024"]["scaled_improvement"] = 1e-8
    assert runner.select_rescue(patch, polish, direct)["selected"] == []
    polish["I074_B024"]["scaled_improvement"] = 1.01e-8
    selected = runner.select_rescue(patch, polish, direct)
    assert selected["selected"] == ["I074_B024", "I074_B025", "I075_B024"]
    assert "I075_B025" not in selected["selected"]
    direct["I076_B026"]["direct_reuse_scaled_gap"] = 1.01e-6
    assert len(runner.select_rescue(patch, polish, direct)["selected"]) == 6


@pytest.mark.parametrize("mutation", ("missing", "failed", "phase", "duplicate", "bool_exit"))
def test_barrier_rejects_incomplete_or_failed_epoch(patch, mutation):
    outcomes = [{"case_name": c["name"], "phase": "polish_0", "status": "completed", "exit_code": 0, "record": c["initial_search"]} for c in patch]
    if mutation == "missing": outcomes.pop()
    if mutation == "failed": outcomes[0]["exit_code"] = 1
    if mutation == "phase": outcomes[0]["phase"] = "propagation_0"
    if mutation == "duplicate": outcomes[0] = outcomes[1]
    if mutation == "bool_exit": outcomes[0]["exit_code"] = False
    with pytest.raises(ValueError, match="barrier"): runner.require_barrier(patch, "polish_0", outcomes)


def test_timeout_is_once_and_no_retry(tmp_path, patch, monkeypatch):
    case = patch[0]
    (tmp_path / case["name"]).mkdir()
    calls = []
    def timeout(*args, **kwargs):
        calls.append((args, kwargs))
        raise subprocess.TimeoutExpired(args[0], kwargs["timeout"])
    monkeypatch.setattr(runner.subprocess, "run", timeout)
    outcome = runner.dispatch_phase(tmp_path, {"path": "manifest", "sha256": "a" * 64}, case, "propagation_0", {}, [], 1200, time.monotonic() + 60)
    assert outcome["status"] == "phase_wall_limit" and outcome["retry_count"] == 0
    assert len(calls) == 1 and 0 < calls[0][1]["timeout"] <= 60
    assert not (tmp_path / case["name"] / "propagation_0.json").exists()


@pytest.mark.parametrize("fail", (True, False))
def test_run_barriers_no_initial_solve_or_B(tmp_path, patch, monkeypatch, fail):
    old = {"config": "mock.json", "source_identity": {}, "search_limits": {}, "code_records": []}
    monkeypatch.setattr(runner, "initial_inputs", lambda: (old, {"input_file_pins": []}, deepcopy(patch)))
    gate = write(tmp_path / "gate.json", {"review": True})
    cal_result = write(tmp_path / "cal.json", {"cal": True})
    monkeypatch.setattr(runner, "calibration_gate", lambda *a, **k: {"calibration_result": cal_result})
    monkeypatch.setattr(runner, "load_config", lambda *a: {"seed": 10})
    monkeypatch.setattr(runner, "load_sources", lambda *a: SimpleNamespace(identity={}))
    monkeypatch.setattr(runner, "OWNER", tmp_path.relative_to(runner.ROOT).as_posix())
    calls = []
    def dispatch(owner, manifest, case, phase, epoch, history, timeout, deadline, rescue_selection=None):
        calls.append((case["name"], phase, deepcopy(history)))
        if fail:
            return {"case_name": case["name"], "phase": phase, "status": "phase_wall_limit", "exit_code": None}
        i, b = case["initial_index"], case["budget_index"]
        value = numerical(i, b)
        if phase in runner.LOCAL_PHASES or phase == "rescue_0":
            value.update(phase=phase.rsplit("_", 1)[0], round_index=int(phase[-1]))
        saved = {"numerical": value, "preparation_including_input_IO_timing": {"wall_seconds": .01, "cpu_seconds": .001}}
        record = write(owner / case["name"] / (phase + ".json"), saved)
        io = write(owner / case["name"] / (phase + ".io.json"), {"wall_seconds": .001, "cpu_seconds": 0.})
        return {"case_name": case["name"], "phase": phase, "status": "completed", "exit_code": 0, "record": record, "artifact_IO": io}
    monkeypatch.setattr(runner, "dispatch_phase", dispatch)
    result = runner.run(tmp_path / "new_run", gate)
    if fail:
        assert len(calls) == 9 and {p for _, p, _ in calls} == {"propagation_0"}
        assert result["status"] == "failed"
        assert len(result["epochs"]) == 1
    else:
        assert result["status"] == "valid_with_warnings"
        assert len(calls) == 45 and result["rescue_selection"]["selected"] == []
        assert [p for _, p, _ in calls][::9] == [*runner.LOCAL_PHASES, "post_polish_direct", "audit_final"]
        assert all(len(history) == 3 for _, phase, history in calls if phase == "audit_final")
    assert result["initial_search_recomputed"] is False and result["B_recomputed"] is False
    assert result["full_grid_acceptance"] is False and result["production_ready"] is False


@pytest.fixture
def completed_polish(tmp_path, patch):
    manifest, manifest_sha = {"cases": patch}, "a" * 64
    histories = {c["name"]: [] for c in patch}
    for case in patch:
        numericals = []
        for index, phase in enumerate(runner.LOCAL_PHASES):
            value = numerical(case["initial_index"], case["budget_index"], phase=phase.rsplit("_", 1)[0], round_index=int(phase[-1]), sequence_index=index,
                              initial_search_sha256=runner.rnd.payload_sha256(runner.read_pin(case["initial_search"])), prior_round_sha256=[runner.rnd.payload_sha256(n) for n in numericals])
            numericals.append(value)
            envelope = {"manifest_sha256": manifest_sha, "case_name": case["name"], "phase": phase, "initial_search": case["initial_search"], "pilot_B": case["pilot_B"], "fixed_coverage_sha256": case["fixed_coverage_sha256"], "numerical": value}
            histories[case["name"]].append(write(tmp_path / case["name"] / (phase + ".json"), envelope))
    epoch = runner.freeze_epoch(tmp_path, manifest, manifest_sha, "polish_0", histories)
    polish = {c["name"]: histories[c["name"]][-1] for c in patch}
    directs = {}
    for case in patch:
        history = [runner.read_numeric(r) for r in histories[case["name"]]]
        value = numerical(case["initial_index"], case["budget_index"], frozen_epoch={"epoch_id": "polish_0", "grid_sha256": epoch["sha256"]},
                          initial_search_sha256=runner.rnd.payload_sha256(runner.read_pin(case["initial_search"])), round_sha256=[runner.rnd.payload_sha256(r) for r in history])
        envelope = {"manifest_sha256": manifest_sha, "case_name": case["name"], "phase": "post_polish_direct", "initial_search": case["initial_search"], "pilot_B": case["pilot_B"], "fixed_coverage_sha256": case["fixed_coverage_sha256"], "numerical": value}
        directs[case["name"]] = write(tmp_path / case["name"] / "post_polish_direct.json", envelope)
    decision = runner.select_rescue(patch, {n: runner.read_numeric(r) for n, r in polish.items()}, {n: runner.read_numeric(r) for n, r in directs.items()})
    decision.update(frozen_polish_epoch=epoch, seed_offset=runner.RESCUE_SEED_OFFSET, manifest_sha256=manifest_sha, polish_records=polish, direct_records=directs)
    return manifest, histories, decision


@pytest.mark.parametrize("mutation", (None, "selected", "missingdirect", "staleepoch", "otherowner", "prefix"))
def test_rescue_selection_reconstructs_all_nine_inputs(tmp_path, completed_polish, mutation):
    manifest, histories, decision = completed_polish
    if mutation == "selected": decision["selected"] = ["I074_B024"]
    if mutation == "missingdirect": decision["direct_records"].pop("I074_B024")
    if mutation == "staleepoch": decision["frozen_polish_epoch"] = decision["polish_records"]["I074_B024"]
    if mutation == "prefix":
        bad = deepcopy(decision["polish_records"]["I074_B024"])
        decision["polish_records"]["I074_B024"] = histories["I074_B024"][0]
    record = write(tmp_path / ("other" if mutation == "otherowner" else "") / "rescue_selection.json", decision)
    if mutation is None:
        assert runner.validate_rescue_selection(manifest, "a" * 64, record, tmp_path)["selected"] == []
    else:
        with pytest.raises(ValueError): runner.validate_rescue_selection(manifest, "a" * 64, record, tmp_path)


def test_round_producer_prefix_rejects_dropped_or_reordered_phase(tmp_path, completed_polish):
    manifest, histories, _ = completed_polish
    case = manifest["cases"][0]
    records = histories[case["name"]]
    assert len(runner.read_history(tmp_path, "a" * 64, case, records, list(runner.LOCAL_PHASES))) == 3
    for bad in (records[:-1], [records[1], records[0], records[2]]):
        with pytest.raises(ValueError): runner.read_history(tmp_path, "a" * 64, case, bad, list(runner.LOCAL_PHASES))


def test_failed_complete_numeric_receipt_keeps_cost_warning_evidence(tmp_path, patch, monkeypatch):
    case = patch[0]
    (tmp_path / case["name"]).mkdir()
    def failed(command, **kwargs):
        task_sha = command[command.index("--worker-task-sha") + 1]
        saved = {"task_sha256": task_sha, "manifest_sha256": "a" * 64, "case_name": case["name"], "phase": "audit_final", "initial_search": case["initial_search"],
                 "pilot_B": case["pilot_B"], "fixed_coverage_sha256": case["fixed_coverage_sha256"],
                 "numerical": numerical(status="failed", error_count=1, errors=["audit_gap"], warnings=["remaining_improvement"], cpu_seconds=17.5, wall_seconds=18.)}
        write(tmp_path / case["name"] / "audit_final.json", saved)
        write(tmp_path / case["name"] / "audit_final.io.json", {"cpu_seconds": .001, "wall_seconds": .001})
        return SimpleNamespace(returncode=1)
    monkeypatch.setattr(runner.subprocess, "run", failed)
    outcome = runner.dispatch_phase(tmp_path, {"path": "manifest", "sha256": "a" * 64}, case, "audit_final", {}, [], 1200, time.monotonic() + 60)
    assert outcome["exit_code"] == 1 and outcome["status"] == "failed"
    assert outcome["CPU_measurement_available"] is True
    retained = runner.read_pin(outcome["record"])["numerical"]
    assert retained["cpu_seconds"] == 17.5 and retained["warnings"] == ["remaining_improvement"]
    assert "stdout" in outcome and "stderr" in outcome and "artifact_IO" in outcome
    with pytest.raises(ValueError): runner.require_barrier([case], "audit_final", [outcome])
