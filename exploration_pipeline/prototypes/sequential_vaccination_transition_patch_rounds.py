"""Bounded nine-cell C propagation after the independently reviewed calibration.

The existing no-A initial searches and pilot B bytes are immutable inputs. This
diagnostic never calls an initial search, computes B, or accepts a full grid.
Every numerical phase has a fresh process and every patch epoch is complete.
"""
from __future__ import annotations

import os
for _variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_variable] = "1"

import argparse
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import json
import math
from pathlib import Path
import subprocess
import sys
import time

import numpy as np

from experiments.joint_vaccination_transition.engine import policy_vector, source_context
from experiments.joint_vaccination_transition.validation import validate_method
from experiments.sequential_vaccination_transition.configuration import load_config
from experiments.sequential_vaccination_transition.sources import load_case, load_sources
from experiments.sequential_vaccination_transition import optimization as opt, rounds as rnd
from exploration_pipeline.prototypes.sequential_vaccination_transition_regression import ROOT, owned, read_pin, sha256, verify_code, write_exclusive

OWNER = "exploration_pipeline/outputs/sequential_vaccination_transition_preparation"
INITIAL_ROOT = OWNER + "/v1/no_a_c_9cells"
INITIAL_MANIFEST = {"path": INITIAL_ROOT + "/run_manifest.json", "sha256": "50033e65d273655689adbfb0da1b6e79682aff0bb667b533f3715e1773f51ef0"}
INITIAL_RESULT = {"path": INITIAL_ROOT + "/regression_result.json", "sha256": "3450292f0df2c874be6953328a53afba15af1b365d116febca44d47eeb8a93d3"}
INITIAL_REVIEW = {"path": "exploration_pipeline/logs/sequential_vaccination_transition_preparation/v1/completion_review.json", "sha256": "822eadd279a027fdaa962f86be9747241a0221305e0b5a89f1f0ffbf68854756"}
CASES = {(i, b) for i in (74, 75, 76) for b in (24, 25, 26)}
LOCAL_PHASES = ("propagation_0", "propagation_1", "polish_0")
PHASE_EPOCH = {"propagation_0": "initial", "propagation_1": "propagation_0", "polish_0": "propagation_1", "post_polish_direct": "polish_0", "rescue_0": "polish_0", "audit_final": "final"}
RESCUE_SEED_OFFSET = 300000047
MODULE = "exploration_pipeline.prototypes.sequential_vaccination_transition_patch_rounds"
NEW_CODE = ("experiments/sequential_vaccination_transition/rounds.py", "exploration_pipeline/prototypes/sequential_vaccination_transition_patch_rounds.py")


def file_record(path):
    path = owned(path, ROOT)
    return {"path": path.relative_to(ROOT).as_posix(), "sha256": sha256(path), "bytes": path.stat().st_size}


def verify_records(records):
    for record in records:
        path = owned(ROOT / record["path"], ROOT)
        if sha256(path) != record["sha256"] or ("bytes" in record and path.stat().st_size != record["bytes"]):
            raise ValueError("immutable input changed: " + record["path"])


def accepted(value, audit=False):
    if value.get("status") not in ("valid", "valid_with_warnings") or type(value.get("error_count")) is not int or value["error_count"] != 0 or value.get("errors") != [] or type(value.get("numerical_evaluation_failure_count")) is not int or value["numerical_evaluation_failure_count"] != 0 or value.get("numerical_failures", []) != []:
        return False
    if audit:
        expected, attempted = value.get("expected_distinct_starts"), value.get("attempted_distinct_starts")
        if type(expected) is not int or expected < 0 or type(attempted) is not int or expected != attempted:
            return False
        for key in ("scaled_gap", "direct_reuse_scaled_gap"):
            score = value.get(key)
            if isinstance(score, bool) or not isinstance(score, (int, float)) or not math.isfinite(score) or not 0 <= score <= 1e-6:
                return False
    return True


def calibration_gate(record, verify_phase_receipts=True):
    """A reviewed completed run is mandatory; a running result cannot unlock us."""
    review = read_pin(record)
    if review.get("status") != "valid_with_warnings" or type(review.get("error_count")) is not int or review["error_count"] != 0 or review.get("complete_bounded_calibration_review") is not True or "active_exec_session" not in review or review["active_exec_session"] is not None or review.get("production_ready") is not False:
        raise ValueError("completed independent calibration review required; no overlap permitted")
    result = read_pin(review["calibration_result"])
    outcomes = result.get("outcomes", [])
    if result.get("status") != "valid_with_warnings" or result.get("expected_phases") != 119 or result.get("completed_phases") != 119 or len(outcomes) != 119 or result.get("source_and_code_unchanged") is not True or result.get("full_grid_acceptance") is not False or result.get("production_ready") is not False or result.get("server_job_ids") != [] or result.get("failure") is not None:
        raise ValueError("all 119 calibration phases must have succeeded")
    pairs = [(o.get("case_name"), o.get("phase")) for o in outcomes]
    names = {name for name, _ in pairs}
    required = {(n, p) for n in names for p in ("B_search", "B_audit", "C_search", "C_audit")}
    if len(names) != 29 or len(set(pairs)) != 119 or not required <= set(pairs) or sum(p == "C_history" for _, p in pairs) != 3 or any(p not in ("B_search", "B_audit", "C_search", "C_audit", "C_history") for _, p in pairs):
        raise ValueError("calibration phase coverage is incomplete or duplicated")
    for outcome in outcomes:
        if outcome.get("status") != "completed" or type(outcome.get("exit_code")) is not int or outcome["exit_code"] != 0 or "record" not in outcome:
            raise ValueError("calibration phase receipt failed")
        if verify_phase_receipts and not accepted(read_pin(outcome["record"]), not outcome["phase"].endswith("search")):
            raise ValueError("calibration phase receipt failed")
    return review


def check_limits(workers, phase_timeout, total_wall_limit):
    if type(workers) is not int or workers not in (1, 2):
        raise ValueError("at most two single-threaded workers permitted")
    for value, maximum in ((phase_timeout, 1200), (total_wall_limit, 5400)):
        if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value) or not 0 < value <= maximum:
            raise ValueError("phase/run wall-clock bound exceeded")


def check_cases(cases):
    coordinates = [(c["initial_index"], c["budget_index"]) for c in cases]
    if len(cases) != 9 or set(coordinates) != CASES or any(type(x) is not int for pair in coordinates for x in pair) or any(c["name"] != f'I{c["initial_index"]:03d}_B{c["budget_index"]:03d}' for c in cases):
        raise ValueError("the exact nine reviewed patch coordinates are required")


def validate_manifest(manifest):
    old = read_pin(INITIAL_MANIFEST)
    if any(manifest.get(k) != v for k, v in (("initial_manifest", INITIAL_MANIFEST), ("initial_result", INITIAL_RESULT), ("initial_completion_review", INITIAL_REVIEW), ("source_identity", old["source_identity"]), ("config", old["config"]), ("search_limits", old["search_limits"]), ("neighbor_scope", "accepted_v2_or_frozen_patch"), ("round_upper_limits", rnd.ROUND_UPPER_LIMITS), ("rescue_seed_offset", RESCUE_SEED_OFFSET), ("initial_search_recomputed", False), ("B_recomputed", False), ("full_grid_acceptance", False), ("production_ready", False), ("retry_count", 0))):
        raise ValueError("patch manifest contract differs from immutable initial run")
    check_limits(manifest["workers"], manifest["phase_wall_limit_seconds"], manifest["total_wall_limit_seconds"])
    check_cases(manifest["cases"])
    if manifest["code_records"][:len(old["code_records"])] != old["code_records"] or [r["path"] for r in manifest["code_records"][len(old["code_records"]):]] != list(NEW_CODE):
        raise ValueError("the exact old six and new two code pins are required")
    review = read_pin(INITIAL_REVIEW)
    if manifest["immutable_input_records"] != review["input_file_pins"]:
        raise ValueError("immutable input inventory changed")
    pins = {r["path"]: r for r in review["input_file_pins"]}
    original = {c["name"]: c for c in old["cases"]}
    config = load_config(ROOT / manifest["config"])
    for case in manifest["cases"]:
        old_case = original[case["name"]]
        if any(case[k] != old_case[k] for k in ("initial_index", "budget_index", "pilot_B", "fixed_coverage_sha256")) or case["initial_search"] != pins[INITIAL_ROOT + "/" + case["name"] + "/search.json"] or case["rescue_seed"] != config["seed"] + RESCUE_SEED_OFFSET + 12000000 + case["initial_index"] * 1000 + case["budget_index"]:
            raise ValueError("case initial search, fixed B or rescue seed changed")
    review = calibration_gate(manifest["calibration_completion_gate"], verify_phase_receipts=False)
    if manifest["calibration_result"] != review["calibration_result"]:
        raise ValueError("calibration result binding changed")
    verify_code(manifest)


def checked_policy(value, case):
    if not accepted(value) or value.get("stage") != "C" or value.get("fixed_coverage_sha256") != case["fixed_coverage_sha256"] or opt.array_sha256(value["policy"]["coverage8"]) != case["fixed_coverage_sha256"]:
        raise ValueError("saved C policy changed its fixed B or failed a hard gate")
    coordinates = value["source_coordinates"]
    if [coordinates["chunk_index"], coordinates["initial_index"], coordinates["budget_index"]] != [12, case["initial_index"], case["budget_index"]]:
        raise ValueError("saved policy coordinate changed")
    return policy_vector(value["policy"])


def initial_inputs():
    old, result, review = read_pin(INITIAL_MANIFEST), read_pin(INITIAL_RESULT), read_pin(INITIAL_REVIEW)
    if result["status"] != "valid_with_warnings" or review.get("independent_completion_review") is not True or review.get("source_and_code_pins_unchanged") is not True or review.get("full_grid_acceptance") is not False:
        raise ValueError("immutable no-A regression was not independently accepted")
    check_cases(old["cases"])
    verify_records(review["input_file_pins"])
    cases = []
    for original in old["cases"]:
        path = INITIAL_ROOT + "/" + original["name"] + "/search.json"
        expected = next(p for p in review["input_file_pins"] if p["path"] == path)
        search = read_pin(expected)
        checked_policy(search, original)
        cases.append({k: original[k] for k in ("name", "initial_index", "budget_index", "pilot_B", "fixed_coverage_sha256")})
        cases[-1]["initial_search"] = expected
    return old, review, cases


def read_numeric(record, initial=False):
    value = read_pin(record)
    return value if initial else value["numerical"]


def phase_receipt(owner, manifest_sha, case, record, phase):
    expected = owned(owner / case["name"] / (phase + ".json"), owner)
    if owned(ROOT / record["path"], owner) != expected:
        raise ValueError("phase producer path differs from current owner/case/phase")
    saved = read_pin(record)
    if saved["manifest_sha256"] != manifest_sha or saved["case_name"] != case["name"] or saved["phase"] != phase or saved["initial_search"] != case["initial_search"] or saved["pilot_B"] != case["pilot_B"] or saved["fixed_coverage_sha256"] != case["fixed_coverage_sha256"] or not accepted(saved["numerical"]):
        raise ValueError("phase producer identity or hard gate changed")
    return saved["numerical"]


def read_history(owner, manifest_sha, case, records, expected_phases):
    if len(records) != len(expected_phases):
        raise ValueError("incomplete phase history prefix")
    initial = read_pin(case["initial_search"])
    history = []
    for index, (record, phase) in enumerate(zip(records, expected_phases)):
        value = phase_receipt(owner, manifest_sha, case, record, phase)
        if value["phase"] + "_" + str(value["round_index"]) != phase or value["sequence_index"] != index or value["initial_search_sha256"] != rnd.payload_sha256(initial) or value["prior_round_sha256"] != [rnd.payload_sha256(r) for r in history]:
            raise ValueError("round producer history prefix changed")
        checked_policy(value, case)
        history.append(value)
    return history


def freeze_epoch(owner, manifest, manifest_sha, epoch_id, histories):
    """Publish only a complete nine-policy barrier, never a partial checkpoint."""
    check_cases(manifest["cases"])
    if set(histories) != {c["name"] for c in manifest["cases"]}:
        raise ValueError("epoch missing a patch case")
    entries = []
    for case in manifest["cases"]:
        history = histories[case["name"]]
        record = history[-1] if history else case["initial_search"]
        policy = checked_policy(read_numeric(record, not history), case)
        entries.append({"name": case["name"], "coordinate": [12, case["initial_index"], case["budget_index"]], "record": record, "initial": not history,
                        "round_records": list(history), "policy": policy.tolist(), "policy_sha256": opt.array_sha256(policy), "fixed_coverage_sha256": case["fixed_coverage_sha256"]})
    value = {"schema_version": "1.0", "manifest_sha256": manifest_sha, "epoch_id": epoch_id, "stage": "C", "neighbor_scope": "accepted_v2_or_frozen_patch", "cases": entries, "full_grid_acceptance": False}
    path = owned(owner / (epoch_id + ".epoch.json"), owner)
    write_exclusive(path, value, owner)
    return file_record(path)


def target_epoch(manifest, manifest_sha, record, point, current_policy, phase, owner, rescue_selection=None):
    expected_id = PHASE_EPOCH[phase]
    if owned(ROOT / record["path"], owner) != owned(owner / (expected_id + ".epoch.json"), owner):
        raise ValueError("wrong phase epoch owner/path")
    epoch = read_pin(record)
    if epoch.get("epoch_id") != expected_id or epoch.get("manifest_sha256") != manifest_sha or epoch.get("stage") != "C" or epoch.get("neighbor_scope") != "accepted_v2_or_frozen_patch" or epoch.get("full_grid_acceptance") is not False:
        raise ValueError("wrong patch epoch identity")
    cases = {c["name"]: c for c in manifest["cases"]}
    if len(epoch["cases"]) != 9 or {e["name"] for e in epoch["cases"]} != set(cases):
        raise ValueError("incomplete frozen patch epoch")
    by_coordinate = {}
    for entry in epoch["cases"]:
        case = cases[entry["name"]]
        expected_phases = [] if expected_id == "initial" else list(LOCAL_PHASES[:LOCAL_PHASES.index(expected_id) + 1]) if expected_id != "final" else [*LOCAL_PHASES, *(["rescue_0"] if case["name"] in rescue_selection["selected"] else [])]
        history = read_history(owner, manifest_sha, case, entry["round_records"], expected_phases)
        if entry["initial"] is not (not history) or entry["record"] != (entry["round_records"][-1] if history else case["initial_search"]):
            raise ValueError("epoch producer does not match its complete phase prefix")
        policy = checked_policy(read_numeric(entry["record"], entry["initial"]), case)
        coordinate = [12, case["initial_index"], case["budget_index"]]
        if entry["coordinate"] != coordinate or entry["policy_sha256"] != opt.array_sha256(policy) or entry["policy"] != policy.tolist() or entry["fixed_coverage_sha256"] != case["fixed_coverage_sha256"]:
            raise ValueError("frozen patch policy binding changed")
        by_coordinate[tuple(coordinate)] = {k: entry[k] for k in ("coordinate", "policy", "policy_sha256")}
    target = (12, point["source"]["total_index"], point["cell"]["budget_index"])
    if by_coordinate[target]["policy_sha256"] != opt.array_sha256(current_policy):
        raise ValueError("epoch target does not match its current incumbent")
    neighbors = []
    for neighbor in point["neighbors"]:
        coordinate = (12, neighbor["source"]["total_index"], neighbor["cell"]["budget_index"])
        policy = policy_vector(neighbor["cell"]["sequential"])
        neighbors.append(by_coordinate.get(coordinate, {"coordinate": list(coordinate), "policy": policy.tolist(), "policy_sha256": opt.array_sha256(policy)}))
    expected = {(12, i, b) for i, b in ((target[1] - 1, target[2]), (target[1] + 1, target[2]), (target[1], target[2] - 1), (target[1], target[2] + 1))}
    if len(neighbors) != 4 or {tuple(n["coordinate"]) for n in neighbors} != expected:
        raise ValueError("exact four orthogonal neighbors required")
    return {"epoch_id": epoch["epoch_id"], "grid_sha256": record["sha256"], "stage": "C", "neighbor_scope": "accepted_v2_or_frozen_patch", "target": by_coordinate[target], "neighbors": neighbors}


def validate_rescue_selection(manifest, manifest_sha, record, owner):
    if record is None or owned(ROOT / record["path"], owner) != owned(owner / "rescue_selection.json", owner):
        raise ValueError("rescue selection pin under current owner is mandatory")
    plan = read_pin(record)
    if plan.get("manifest_sha256") != manifest_sha or plan.get("seed_offset") != RESCUE_SEED_OFFSET:
        raise ValueError("rescue selection manifest/seed changed")
    epoch_record = plan["frozen_polish_epoch"]
    if owned(ROOT / epoch_record["path"], owner) != owned(owner / "polish_0.epoch.json", owner):
        raise ValueError("rescue selection requires the frozen polish epoch")
    epoch = read_pin(epoch_record)
    cases = {c["name"]: c for c in manifest["cases"]}
    if epoch.get("epoch_id") != "polish_0" or epoch.get("manifest_sha256") != manifest_sha or len(epoch["cases"]) != 9 or {e["name"] for e in epoch["cases"]} != set(cases):
        raise ValueError("rescue selection epoch is incomplete")
    if set(plan["polish_records"]) != set(cases) or set(plan["direct_records"]) != set(cases):
        raise ValueError("rescue decision must bind all nine polish/direct records")
    polish, direct = {}, {}
    for entry in epoch["cases"]:
        name, case = entry["name"], cases[entry["name"]]
        history = read_history(owner, manifest_sha, case, entry["round_records"], list(LOCAL_PHASES))
        if entry["record"] != plan["polish_records"][name] or entry["record"] != entry["round_records"][-1]:
            raise ValueError("rescue decision polish record differs from epoch")
        polish[name] = history[-1]
        direct[name] = phase_receipt(owner, manifest_sha, case, plan["direct_records"][name], "post_polish_direct")
        checked_policy(direct[name], case)
        if direct[name]["frozen_epoch"]["grid_sha256"] != epoch_record["sha256"] or direct[name]["frozen_epoch"]["epoch_id"] != "polish_0" or direct[name]["initial_search_sha256"] != rnd.payload_sha256(read_pin(case["initial_search"])) or direct[name]["round_sha256"] != [rnd.payload_sha256(r) for r in history]:
            raise ValueError("rescue direct replay has stale epoch or history")
    decision = select_rescue(manifest["cases"], polish, direct)
    if any(plan.get(k) != v for k, v in decision.items()):
        raise ValueError("rescue selection differs from declared thresholds and one-hop expansion")
    return plan


def direct_check(context, settings, point, initial, history, epoch, fixed):
    start = opt._clock()
    ev = opt.StrictStageEvaluation(context, settings, point["source"], point["cell"]["vaccine_budget"], "C", fixed)
    policy = policy_vector(history[-1]["policy"])
    neighbors = rnd._epoch(ev, point["source"], point["cell"], epoch, policy)
    scores = [{"coordinate": epoch["target"]["coordinate"], "policy": policy.tolist(), "strict_scaled_score": ev.evaluate(policy, strict=True)[0]}]
    for entry, neighbor in zip(epoch["neighbors"], neighbors):
        repaired = ev.repair(neighbor)
        if not ev.feasible(repaired):
            raise ValueError("repaired direct neighbor is infeasible")
        scores.append({"coordinate": entry["coordinate"], "policy": repaired.tolist(), "strict_scaled_score": ev.evaluate(repaired, strict=True)[0]})
    validate_method(context, settings, point["source"], point["cell"]["vaccine_budget"], history[-1]["policy"])
    return {**opt._identity(point["source"], point["cell"], "C", fixed), "status": "valid_with_warnings", "error_count": 0, "errors": [], "warnings": ["direct_replay_is_not_an_independent_local_audit"],
            "numerical_evaluation_failure_count": len(ev.numerical_failures), "numerical_failures": ev.numerical_failures, "direct_reuse": scores,
            "direct_reuse_scaled_gap": max(0.0, scores[0]["strict_scaled_score"] - min(s["strict_scaled_score"] for s in scores)), "policy": history[-1]["policy"],
            "initial_search_sha256": rnd.payload_sha256(initial), "round_sha256": [rnd.payload_sha256(r) for r in history], "frozen_epoch": epoch, **opt._elapsed(start)}


def worker(task_path, task_sha):
    started = opt._clock()
    task = read_pin({"path": owned(task_path, ROOT).relative_to(ROOT).as_posix(), "sha256": task_sha})
    manifest = read_pin(task["manifest"])
    owner = owned(ROOT / task["manifest"]["path"], ROOT / OWNER).parent
    case = next(c for c in manifest["cases"] if c["name"] == task["case_name"])
    case_owner = owned(owner / case["name"], owner)
    output = case_owner / (task["phase"] + ".json")
    try:
        validate_manifest(manifest)
        config = load_config(ROOT / manifest["config"])
        sources = load_sources(config)
        if sources.identity != manifest["source_identity"]:
            raise ValueError("source identity changed")
        point = load_case(sources, 12, case["initial_index"], case["budget_index"])
        settings, context = source_context(point["source"]["profile"], point["source"]["r0"])
        initial = read_pin(case["initial_search"])
        checked_policy(initial, case)
        b = read_pin(case["pilot_B"])
        fixed = np.asarray(b["policy"]["coverage8"], dtype=float)
        if b["stage"] != "B" or b["error_count"] != 0 or b["freeze_before_stage_C"] is not True or b["source_coordinates"] != {"initial_index": case["initial_index"], "budget_index": case["budget_index"]} or opt.array_sha256(fixed) != case["fixed_coverage_sha256"] or b["frozen_coverage_sha256"] != case["fixed_coverage_sha256"]:
            raise ValueError("pilot B identity or fixed vaccination changed")
        b_validation = validate_method(context, settings, point["source"], point["cell"]["vaccine_budget"], b["policy"])
        selection = validate_rescue_selection(manifest, task["manifest"]["sha256"], task.get("rescue_selection"), owner) if task["phase"] in ("rescue_0", "audit_final") else None
        if task["phase"] == "rescue_0" and case["name"] not in selection["selected"]:
            raise ValueError("unselected case cannot run rescue")
        expected_prefix = list(LOCAL_PHASES[:LOCAL_PHASES.index(task["phase"])]) if task["phase"] in LOCAL_PHASES else list(LOCAL_PHASES)
        if task["phase"] == "audit_final" and case["name"] in selection["selected"]:
            expected_prefix.append("rescue_0")
        history = read_history(owner, task["manifest"]["sha256"], case, task["prior_rounds"], expected_prefix)
        current = checked_policy(history[-1] if history else initial, case)
        epoch = target_epoch(manifest, task["manifest"]["sha256"], task["epoch"], point, current, task["phase"], owner, selection)
        preparation = opt._elapsed(started)
        limits = opt.SearchLimits(**manifest["search_limits"])
        if task["phase"] in LOCAL_PHASES:
            phase, index = task["phase"].rsplit("_", 1)
            numerical = rnd.local_round(context, settings, point["source"], point["cell"], initial, history, epoch, phase, int(index), limits, fixed=fixed)
        elif task["phase"] == "rescue_0":
            numerical = rnd.rescue_round(context, settings, point["source"], point["cell"], initial, history, epoch, case["rescue_seed"], limits, fixed=fixed)
        elif task["phase"] == "post_polish_direct":
            numerical = direct_check(context, settings, point, initial, history, epoch, fixed)
        elif task["phase"] == "audit_final":
            numerical = rnd.audit_final(context, settings, point["source"], point["cell"], initial, history, epoch, limits, fixed=fixed)
        else:
            raise ValueError("undeclared phase")
        verify_code(manifest)
        verify_records([case["initial_search"], case["pilot_B"], task["manifest"], task["epoch"], *task["prior_rounds"], *([task["rescue_selection"]] if selection is not None else [])])
        if load_case(sources, 12, case["initial_index"], case["budget_index"]) != point:
            raise ValueError("source rows changed")
        envelope = {"schema_version": "1.0", "case_name": case["name"], "phase": task["phase"], "task_sha256": task_sha, "manifest_sha256": task["manifest"]["sha256"], "worker_pid": os.getpid(),
                    "initial_search": case["initial_search"], "pilot_B": case["pilot_B"], "source_binding": point["binding"], "fixed_coverage_sha256": case["fixed_coverage_sha256"], "pilot_B_validation": b_validation,
                    "preparation_including_input_IO_timing": preparation, "worker_before_output_timing": opt._elapsed(started), "numerical": numerical, "full_grid_acceptance": False, "production_ready": False}
        io_clock = opt._clock()
        write_exclusive(output, envelope, owner)
        write_exclusive(case_owner / (task["phase"] + ".io.json"), {"scope": "main phase receipt serialization and fsync only; excludes this small timing receipt", **opt._elapsed(io_clock)}, owner)
        return 0 if accepted(numerical, task["phase"] == "audit_final") else 1
    except Exception as exc:
        failure = {"status": "failed", "case_name": case["name"], "phase": task["phase"], "message": str(exc), "exception_type": type(exc).__name__, "task_sha256": task_sha, **opt._elapsed(started)}
        if isinstance(exc, opt.StageExecutionError):
            failure["numerical_diagnostic"] = exc.diagnostic
        write_exclusive(case_owner / (task["phase"] + ".failure.json"), failure, owner)
        return 1


def dispatch_phase(owner, manifest_record, case, phase, epoch, history, timeout, deadline, rescue_selection=None):
    case_owner = owned(owner / case["name"], owner)
    task = {"manifest": manifest_record, "case_name": case["name"], "phase": phase, "epoch": epoch, "prior_rounds": history, "rescue_selection": rescue_selection}
    task_path = case_owner / (phase + ".task.json")
    write_exclusive(task_path, task, owner)
    task_record = file_record(task_path)
    remaining = min(timeout, deadline - time.monotonic())
    outcome = {"case_name": case["name"], "phase": phase, "task": task_record, "status": "not_run_total_wall_limit", "exit_code": None, "retry_count": 0}
    started = time.perf_counter()
    if remaining > 0:
        command = [sys.executable, "-B", "-m", MODULE, "--worker-task", str(task_path), "--worker-task-sha", task_record["sha256"]]
        with (case_owner / (phase + ".stdout.txt")).open("xb") as out, (case_owner / (phase + ".stderr.txt")).open("xb") as err:
            try:
                completed = subprocess.run(command, cwd=ROOT, stdout=out, stderr=err, timeout=remaining, check=False)
                outcome.update(status="completed" if completed.returncode == 0 else "failed", exit_code=completed.returncode)
            except subprocess.TimeoutExpired:
                outcome.update(status="phase_wall_limit", exit_code=None)
        outcome["stdout"] = file_record(case_owner / (phase + ".stdout.txt"))
        outcome["stderr"] = file_record(case_owner / (phase + ".stderr.txt"))
        phase_path = case_owner / (phase + ".json")
        if phase_path.exists():
            record = file_record(phase_path)
            saved = read_pin(record)
            if saved["task_sha256"] != task_record["sha256"] or saved["manifest_sha256"] != manifest_record["sha256"] or saved["case_name"] != case["name"] or saved["phase"] != phase or saved["initial_search"] != case["initial_search"] or saved["pilot_B"] != case["pilot_B"] or saved["fixed_coverage_sha256"] != case["fixed_coverage_sha256"]:
                raise ValueError("saved phase receipt identity differs from its dispatched task")
            if outcome["exit_code"] == 0 and not accepted(saved["numerical"], phase == "audit_final"):
                outcome.update(status="failed_saved_gate", exit_code=1)
            outcome["record"] = record
            if (case_owner / (phase + ".io.json")).exists():
                outcome["artifact_IO"] = file_record(case_owner / (phase + ".io.json"))
        elif outcome["exit_code"] == 0:
            outcome.update(status="missing_success_receipt", exit_code=1)
        failure_path = case_owner / (phase + ".failure.json")
        if failure_path.exists():
            outcome["failure_diagnostic"] = file_record(failure_path)
            diagnostic = read_pin(outcome["failure_diagnostic"])
            if diagnostic["task_sha256"] != task_record["sha256"] or diagnostic["case_name"] != case["name"] or diagnostic["phase"] != phase:
                raise ValueError("failure diagnostic differs from dispatched task")
        outcome["CPU_measurement_available"] = "record" in outcome or "failure_diagnostic" in outcome
        if not outcome["CPU_measurement_available"]:
            outcome["CPU_measurement_note"] = "unavailable after early failure/timeout; not zero and excluded from measured CPU sums"
    outcome["subprocess_wall_seconds_including_startup_and_IO"] = time.perf_counter() - started
    write_exclusive(case_owner / (phase + ".execution.json"), outcome, owner)
    return outcome


def require_barrier(cases, phase, outcomes):
    names = [o["case_name"] for o in outcomes]
    if len(names) != len(cases) or set(names) != {c["name"] for c in cases} or any(o["phase"] != phase or o.get("status") != "completed" or type(o.get("exit_code")) is not int or o["exit_code"] != 0 or "record" not in o for o in outcomes):
        raise ValueError("incomplete or failed epoch barrier: " + phase)


def select_rescue(cases, polish, direct):
    names = {c["name"] for c in cases}
    if set(polish) != names or set(direct) != names:
        raise ValueError("rescue requires all nine polish and direct receipts")
    primary = set()
    reasons = {}
    for case in cases:
        name = case["name"]
        values = (polish[name]["scaled_improvement"], direct[name]["direct_reuse_scaled_gap"])
        if any(isinstance(x, bool) or not isinstance(x, (int, float)) or not math.isfinite(x) or x < 0 for x in values):
            raise ValueError("nonfinite rescue trigger")
        reasons[name] = (["polish_improvement_above_1e_minus8"] if values[0] > 1e-8 else []) + (["direct_neighbor_gap_above_1e_minus6"] if values[1] > 1e-6 else [])
        if reasons[name]:
            primary.add(name)
    selected = set(primary)
    for case in cases:
        for trigger in cases:
            if trigger["name"] in primary and abs(case["initial_index"] - trigger["initial_index"]) + abs(case["budget_index"] - trigger["budget_index"]) == 1:
                selected.add(case["name"])
                reasons[case["name"]].append("neighbor_of_" + trigger["name"])
    return {"primary": sorted(primary), "selected": sorted(selected), "reasons": reasons, "maximum_rescues_per_cell": 1, "independent_audit_candidates_adopted": False}


def run(output, calibration_completion_gate, workers=2, phase_timeout=1200, total_wall_limit=5400):
    check_limits(workers, phase_timeout, total_wall_limit)
    started = time.perf_counter()
    deadline = time.monotonic() + total_wall_limit
    calibration_review = calibration_gate(calibration_completion_gate)
    old, review, cases = initial_inputs()
    config = load_config(ROOT / old["config"])
    sources = load_sources(config)
    if sources.identity != old["source_identity"]:
        raise ValueError("reviewed source identity changed")
    owner = owned(output, ROOT / OWNER)
    if owner == ROOT / OWNER:
        raise ValueError("a new exclusive descendant owner is required")
    for case in cases:
        case["rescue_seed"] = config["seed"] + RESCUE_SEED_OFFSET + 12 * 1000000 + case["initial_index"] * 1000 + case["budget_index"]
    manifest = {"schema_version": "1.0", "purpose": "bounded patch propagation/rescue and final audit timing only; not production or full-grid acceptance", "created_at_utc": datetime.now(timezone.utc).isoformat(),
                "config": old["config"], "source_identity": sources.identity, "search_limits": old["search_limits"], "cases": cases, "initial_manifest": INITIAL_MANIFEST, "initial_result": INITIAL_RESULT,
                "initial_completion_review": INITIAL_REVIEW, "immutable_input_records": review["input_file_pins"], "code_records": [*old["code_records"], *(file_record(ROOT / p) for p in NEW_CODE)],
                "calibration_completion_gate": calibration_completion_gate, "calibration_result": calibration_review["calibration_result"], "workers": workers, "phase_wall_limit_seconds": phase_timeout,
                "total_wall_limit_seconds": total_wall_limit, "round_upper_limits": rnd.ROUND_UPPER_LIMITS, "rescue_seed_offset": RESCUE_SEED_OFFSET, "neighbor_scope": "accepted_v2_or_frozen_patch",
                "initial_search_recomputed": False, "B_recomputed": False, "full_grid_acceptance": False, "production_ready": False, "retry_count": 0}
    owner.mkdir(parents=True, exist_ok=False)
    for case in cases:
        (owner / case["name"]).mkdir(exist_ok=False)
    write_exclusive(owner / "run_manifest.json", manifest, owner)
    manifest_record = file_record(owner / "run_manifest.json")
    histories = {c["name"]: [] for c in cases}
    outcomes, epochs, failure, rescue, selection_record = [], [], None, None, None
    epoch = freeze_epoch(owner, manifest, manifest_record["sha256"], "initial", histories)
    epochs.append(epoch)
    try:
        with ThreadPoolExecutor(max_workers=workers) as pool:
            for phase in (*LOCAL_PHASES, "post_polish_direct"):
                batch = list(pool.map(lambda c: dispatch_phase(owner, manifest_record, c, phase, epoch, histories[c["name"]], phase_timeout, deadline), cases))
                outcomes.extend(batch)
                require_barrier(cases, phase, batch)
                if phase in LOCAL_PHASES:
                    for outcome in batch:
                        histories[outcome["case_name"]].append(outcome["record"])
                    epoch = freeze_epoch(owner, manifest, manifest_record["sha256"], phase, histories)
                    epochs.append(epoch)
            polish = {c["name"]: read_numeric(histories[c["name"]][-1]) for c in cases}
            direct = {o["case_name"]: read_numeric(o["record"]) for o in outcomes if o["phase"] == "post_polish_direct"}
            rescue = select_rescue(cases, polish, direct)
            rescue.update(frozen_polish_epoch=epoch, seed_offset=RESCUE_SEED_OFFSET, manifest_sha256=manifest_record["sha256"],
                          polish_records={c["name"]: histories[c["name"]][-1] for c in cases}, direct_records={o["case_name"]: o["record"] for o in outcomes if o["phase"] == "post_polish_direct"})
            write_exclusive(owner / "rescue_selection.json", rescue, owner)
            selection_record = file_record(owner / "rescue_selection.json")
            selected = [c for c in cases if c["name"] in rescue["selected"]]
            if selected:
                batch = list(pool.map(lambda c: dispatch_phase(owner, manifest_record, c, "rescue_0", epoch, histories[c["name"]], phase_timeout, deadline, selection_record), selected))
                outcomes.extend(batch)
                require_barrier(selected, "rescue_0", batch)
                for outcome in batch:
                    histories[outcome["case_name"]].append(outcome["record"])
            epoch = freeze_epoch(owner, manifest, manifest_record["sha256"], "final", histories)
            epochs.append(epoch)
            batch = list(pool.map(lambda c: dispatch_phase(owner, manifest_record, c, "audit_final", epoch, histories[c["name"]], phase_timeout, deadline, selection_record), cases))
            outcomes.extend(batch)
            require_barrier(cases, "audit_final", batch)
    except Exception as exc:
        failure = {"type": type(exc).__name__, "message": str(exc)}
    unchanged = False
    try:
        verify_records([*manifest["immutable_input_records"], manifest_record, calibration_completion_gate, calibration_review["calibration_result"], *epochs, *([selection_record] if selection_record else [])])
        verify_code(manifest)
        unchanged = load_sources(config).identity == sources.identity
    except Exception as exc:
        failure = {"type": type(exc).__name__, "message": str(exc), "during": "post_run_pin_verification", "previous_failure": failure}
    timings = {name: {"cpu_seconds": 0.0, "wall_seconds_sum": 0.0} for name in ("round_numerical", "post_polish_direct", "final_audit", "receipt_serialization_IO", "input_IO_and_preparation")}
    components = {name: {"cpu_seconds": 0.0, "wall_seconds_sum": 0.0} for name in ("local_round_search", "rescue_search", "strict_replay_and_policy_validation", "independent_audit_local_search_and_direct_reuse")}
    warnings = []
    numerical_records = []
    unsuccessful_total = 0
    incomplete_measurements = []
    exception_worker_CPU_seconds = 0.0
    for outcome in outcomes:
        if "record" not in outcome:
            diagnostic = read_pin(outcome["failure_diagnostic"]) if "failure_diagnostic" in outcome else None
            if diagnostic is not None:
                exception_worker_CPU_seconds += diagnostic["cpu_seconds"]
            incomplete_measurements.append({"case_name": outcome["case_name"], "phase": outcome["phase"], "status": outcome["status"], "worker_CPU_seconds": diagnostic["cpu_seconds"] if diagnostic is not None else None,
                                            "failure_diagnostic": outcome.get("failure_diagnostic"), "scope": "exception CPU has no validated phase split; absent measurements are unknown, not zero"})
            continue
        saved = read_pin(outcome["record"])
        numerical = saved["numerical"]
        traces = numerical.get("trace", [])
        rescue_search = numerical.get("search_result")
        if rescue_search is not None:
            traces = [*traces, *rescue_search["trace"], *rescue_search["DE_repeats"]]
        unsuccessful = sum(t.get("success") is False for t in traces)
        unsuccessful_total += unsuccessful
        numerical_records.append({"case_name": outcome["case_name"], "phase": outcome["phase"], "record": outcome["record"], "timings": numerical.get("timings", {}), "warnings": numerical.get("warnings", []), "unsuccessful_optimizer_reports": unsuccessful})
        warnings.extend({"case_name": outcome["case_name"], "phase": outcome["phase"], "warning": w} for w in numerical.get("warnings", []))
        group = "final_audit" if outcome["phase"] == "audit_final" else "post_polish_direct" if outcome["phase"] == "post_polish_direct" else "round_numerical"
        measured = [(group, numerical), ("input_IO_and_preparation", saved["preparation_including_input_IO_timing"])]
        if "artifact_IO" in outcome:
            measured.append(("receipt_serialization_IO", read_pin(outcome["artifact_IO"])))
        else:
            incomplete_measurements.append({"case_name": outcome["case_name"], "phase": outcome["phase"], "scope": "main receipt available but serialization timing unavailable; not zero"})
        for key, timing in measured:
            timings[key]["cpu_seconds"] += timing["cpu_seconds"]
            timings[key]["wall_seconds_sum"] += timing["wall_seconds"]
        if outcome["phase"] == "post_polish_direct":
            components["strict_replay_and_policy_validation"]["cpu_seconds"] += numerical["cpu_seconds"]
            components["strict_replay_and_policy_validation"]["wall_seconds_sum"] += numerical["wall_seconds"]
        for label, timing in numerical.get("timings", {}).items():
            group = "strict_replay_and_policy_validation"
            if label == "full_rescue_search":
                group = "rescue_search"
            elif outcome["phase"] == "audit_final" and label in ("local_reoptimization", "direct_reuse"):
                group = "independent_audit_local_search_and_direct_reuse"
            elif outcome["phase"] in LOCAL_PHASES and label in ("local_reoptimization", "direct_reuse"):
                group = "local_round_search"
            components[group]["cpu_seconds"] += timing["cpu_seconds"]
            components[group]["wall_seconds_sum"] += timing["wall_seconds"]
    if time.monotonic() > deadline:
        failure = {"type": "TotalWallLimit", "message": "declared total calendar wall limit exceeded; no retries or further numerical work", "previous_failure": failure}
    result = {"schema_version": "1.0", "status": "valid_with_warnings" if failure is None and unchanged else "failed", "failure": failure, "manifest": manifest_record, "outcomes": outcomes,
              "epochs": epochs, "rescue_selection": rescue, "source_and_code_unchanged": unchanged, "calendar_wall_seconds": time.perf_counter() - started, "timings": timings,
              "numerical_timing_components": components, "timing_note": "components partition measured numerical substeps; do not add them to parent numerical totals. wall_seconds_sum is summed stage duration, not calendar duration; input IO includes source/B validation; exact startup/postcheck overhead remains in individual worker/subprocess clocks",
              "phase_numerical_details": numerical_records, "warnings": warnings, "warning_occurrences": len(warnings), "full_grid_acceptance": False, "production_ready": False,
              "unsuccessful_optimizer_reports": unsuccessful_total, "warning_count_scope": "warning-type occurrences per saved phase, including inherited earlier-search warnings; optimizer non-success counts cover newly executed phase traces only",
              "incomplete_timing_measurements": incomplete_measurements, "exception_worker_CPU_seconds_without_phase_split": exception_worker_CPU_seconds,
              "independent_review_complete": False, "global_optimality_certified": False, "initial_search_recomputed": False, "B_recomputed": False, "active_exec_session": None, "retry_count": 0}
    write_exclusive(owner / "patch_rounds_result.json", result, owner)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--calibration-review", type=Path)
    parser.add_argument("--calibration-review-sha")
    parser.add_argument("--workers", type=int, choices=(1, 2), default=2)
    parser.add_argument("--phase-timeout", type=float, default=1200)
    parser.add_argument("--total-wall-limit", type=float, default=5400)
    parser.add_argument("--worker-task", type=Path)
    parser.add_argument("--worker-task-sha")
    args = parser.parse_args()
    if args.worker_task:
        if not args.worker_task_sha:
            parser.error("worker task hash required")
        return worker(args.worker_task, args.worker_task_sha)
    if not all((args.output, args.calibration_review, args.calibration_review_sha)):
        parser.error("new owner and completed independent calibration review with SHA are mandatory")
    gate = {"path": owned(args.calibration_review, ROOT).relative_to(ROOT).as_posix(), "sha256": args.calibration_review_sha}
    return 0 if run(args.output, gate, args.workers, args.phase_timeout, args.total_wall_limit)["status"] == "valid_with_warnings" else 1


if __name__ == "__main__":
    raise SystemExit(main())
