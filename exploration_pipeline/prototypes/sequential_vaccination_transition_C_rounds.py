"""Bounded fixed-B C rounds on the 29 accepted calibration initials.

This is a sampled-epoch experiment, never a production epoch or release. It
preserves old C calibration seeds, uses accepted-v2 sequential exterior neighbors,
and stops if conditional rescue needs any unauthenticated outside initial.
"""
from __future__ import annotations

import os
for _name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_name] = "1"

import argparse
from concurrent.futures import ThreadPoolExecutor
from copy import deepcopy
from datetime import datetime, timezone
import hashlib
import math
from pathlib import Path
import subprocess
import sys
import time

from experiments.joint_vaccination_transition.engine import source_context
from experiments.sequential_vaccination_transition import artifacts, certificates, configuration, grid, optimization as opt, rounds, sources as src

ROOT = configuration.ROOT
LOG = "exploration_pipeline/logs/sequential_vaccination_transition_preparation/v1/"
OWNER = "exploration_pipeline/outputs/sequential_vaccination_transition_preparation/v1"
MODULE = "exploration_pipeline.prototypes.sequential_vaccination_transition_C_rounds"
SELF = "exploration_pipeline/prototypes/sequential_vaccination_transition_C_rounds.py"
TESTS = "tests/experiments/test_sequential_vaccination_C_rounds.py"
PLAN = {"path": LOG + "proposed_C_rounds_plan.json", "sha256": "0de8fda606e11bce2c9640fe5e8c02582b7bb8ea28828c737b59c43f90afc548"}
PLAN_REVIEW = {"path": LOG + "proposed_C_rounds_plan_review.json", "sha256": "9aacc4b349abce89793400278faa05777afc1bcc764d20970364e9156264f5ef"}
GATE = {"path": LOG + "B_rounds_completion_gate.json", "sha256": "54c74dbca3bbf0bbc78a911d5a115b478a17155cb3cc97318d9ad2878bcb3897"}
B_HELPERS = {"path": "exploration_pipeline/prototypes/sequential_vaccination_transition_B_rounds.py", "sha256": "b5cca7868034334fc40f9c2a41d5165c8fa21664e429968e52f40d9f313c93e7"}
# The root-owned admission is created AFTER independent code review. Neither the
# code review nor this module pins that future record, avoiding self-reference.
ADMISSION_FIELDS = frozenset(("schema_version", "status", "error_count", "errors", "approved_for_C_rounds", "B_completion_gate", "plan", "code_review", "case_mapping_sha256", "input_records_sha256", "fixed_B_bridge_sha256", "bounds", "production_ready", "full_grid_acceptance", "server_job_ids"))
from exploration_pipeline.prototypes.sequential_vaccination_transition_B_rounds import file_record, read_pin, verify_pins, coordinate, orthogonal, limits

LOCAL_PHASES = ("propagation_0", "propagation_1", "polish_0")
PHASE_EPOCH = {"propagation_0": "initial", "propagation_1": "propagation_0", "polish_0": "propagation_1", "direct": "polish_0", "rescue_0": "polish_0", "audit_final": "final", "certificate_audit": "initial"}


def checked_owner(path):
    path = artifacts.artifact_root(path, allow_exploration=True)
    if path.parent != ROOT / OWNER or path.name in ("cross_regime_calibration", "no_a_c_9cells", "patch_rounds_9cells", "B_rounds_29cells"):
        raise ValueError("a new isolated C-round owner directly under preparation/v1 is required")
    return path


def scientific_initial(case):
    raw = read_pin(case["initial_record"])
    # Only the explicitly namespaced calibration metadata is removed; raw bytes
    # and their hash remain immutable. Solver traces, seeds and warnings remain.
    value = {k: deepcopy(v) for k, v in raw.items() if k != "calibration"}
    if rounds.payload_sha256(value) != case["scientific_payload_sha256"]:
        raise ValueError("derived C scientific payload changed")
    return value


def fixed_B(case):
    values = case["fixed_B_coverage8"]
    if len(values) != 8 or not all(math.isfinite(float(x)) for x in values) or opt.array_sha256(values) != case["fixed_coverage_sha256"]:
        raise ValueError("own fixed B float64 bytes changed")
    return values


def C_identity(value, case):
    grid.passed(value)
    expected = {"row_id": case["row_id"], "chunk_index": case["chunk_index"], "initial_index": case["initial_index"], "budget_index": case["budget_index"]}
    if value.get("stage") != "C" or value.get("fixed_coverage_sha256") != case["fixed_coverage_sha256"] or value.get("source_coordinates") != expected or value.get("vaccine_budget") != case["budget_index"] / 100 or value.get("source_sha256") != case["source_sha256"]:
        raise ValueError("C coordinate, budget, source or fixed-B identity changed")
    fixed_B(case)


def C_policy(value, case):
    C_identity(value, case)
    p = opt.policy_vector(value["policy"])
    if len(p) != 12 or not all(math.isfinite(float(v)) for v in p) or opt.array_sha256(p[:8]) != case["fixed_coverage_sha256"]:
        raise ValueError("C policy changed own fixed B bytes")
    return p.tolist()


def fixed_bridge(case):
    return {k: case[k] for k in ("fixed_coverage_sha256", "old_B_freeze", "old_B_freeze_entry", "new_B_final_epoch", "new_B_final_entry_policy_sha256")}


def prerequisite_inputs():
    """Metadata-only source bridge; no model context or optimization is created."""
    plan, reviewed, gate = read_pin(PLAN), read_pin(PLAN_REVIEW), read_pin(GATE)
    if reviewed["status"] != "pass_design_only_B_contract_gate_still_required" or reviewed["error_count"] != 0 or reviewed["plan"]["sha256"] != PLAN["sha256"]:
        raise ValueError("independently reviewed C plan missing")
    if gate["status"] != "valid_with_warnings" or gate["error_count"] != 0 or gate["complete_B_rounds_review"] is not True or gate["active_exec_session"] is not None or gate["production_ready"] is not False or gate["proposed_C_plan"]["sha256"] != PLAN["sha256"]:
        raise ValueError("accepted B completion gate required")
    strict, independent, closed = (read_pin(gate[k]) for k in ("strict_completion_review", "independent_contract_review", "wrapper_exit"))
    if strict["status"] != "valid_with_warnings" or strict["error_count"] != 0 or strict["strict_replay_executed"] is not True or independent["status"] != "pass" or independent["error_count"] != 0 or independent["phase_count"] != 85 or independent["case_count"] != 29 or independent["changed_B_float64_coverage_count"] != 0 or closed["status"] != "closed" or closed["child_confirmed_closed"] is not True or type(closed["exit_code"]) is not int or closed["exit_code"] != 0:
        raise ValueError("B independent acceptance or wrapper closure incomplete")
    evidence = plan["new_B_saved_evidence"]
    if any(gate[g] != evidence[p] for g, p in (("run_manifest", "manifest"), ("B_rounds_result", "result"), ("final_B_epoch", "final_epoch"), ("wrapper_exit", "wrapper_exit"))):
        raise ValueError("B completion gate differs from original C byte bridge")
    old = read_pin(plan["old_calibration"]["manifest"])
    old_result = read_pin(plan["old_calibration"]["result"])
    if old_result["status"] != "valid_with_warnings" or old_result["completed_phases"] != 119 or old_result["expected_phases"] != 119 or old_result["failure"] is not None or old_result["source_and_code_unchanged"] is not True or old["source_identity"] != plan["source_identity"]:
        raise ValueError("old C calibration is not accepted and complete")
    outcomes = {(o["case_name"], o["phase"]): o for o in old_result["outcomes"]}
    if len(outcomes) != 119 or len(old_result["outcomes"]) != 119:
        raise ValueError("old calibration phase coverage changed")
    old_freeze = read_pin(plan["old_calibration"]["sample_B_freeze"])
    if old_freeze["manifest_sha256"] != plan["old_calibration"]["manifest"]["sha256"]:
        raise ValueError("old B freeze manifest mismatch")
    old_entries = {e["case_name"]: e for e in old_freeze["cases"]}
    new_epoch = read_pin(gate["final_B_epoch"])
    if new_epoch["stage"] != "B" or new_epoch["epoch_id"] != "final" or new_epoch["manifest_sha256"] != gate["run_manifest"]["sha256"]:
        raise ValueError("new B final epoch identity mismatch")
    new_entries = {e["name"]: e for e in new_epoch["cases"]}
    if len(old_entries) != 29 or len(old_freeze["cases"]) != 29 or len(new_entries) != 29 or len(new_epoch["cases"]) != 29:
        raise ValueError("complete29 B byte bridges required")
    config = configuration.load_config(ROOT / old["config"])
    cases = []
    for mapped in plan["case_mapping"]:
        k, i, b = mapped["coordinate"]
        case = {"name": mapped["case_name"], "chunk_index": k, "initial_index": i, "budget_index": b, "row_id": mapped["row_id"], "kind": mapped["kind"], "source_sha256": mapped["source_sha256"], "source_binding": mapped["source_binding"], "initial_record": mapped["C_initial_record"], "initial_audit_record": mapped["C_initial_audit_record"], "scientific_payload_sha256": mapped["C_scientific_payload_sha256"], "fixed_B_coverage8": mapped["fixed_B_coverage8"], "fixed_coverage_sha256": mapped["fixed_coverage_sha256"], "old_B_freeze": plan["old_calibration"]["sample_B_freeze"], "old_B_freeze_entry": mapped["old_B_freeze_entry"], "new_B_final_epoch": gate["final_B_epoch"], "new_B_final_entry_policy_sha256": mapped["new_B_final_entry_policy_sha256"], "rescue_seed": mapped["C_rescue_seed"]}
        fixed_B(case)
        entry = new_entries[case["name"]]
        before = old_entries[case["name"]]
        old_B = read_pin(before["search"])
        if before != mapped["old_B_freeze_entry"] or entry["coordinate"] != mapped["coordinate"] or entry["policy_sha256"] != mapped["new_B_final_entry_policy_sha256"] or opt.array_sha256(entry["policy"]) != entry["policy_sha256"] or any(x != 0 for x in entry["policy"][8:]) or opt.array_sha256(entry["policy"][:8]) != case["fixed_coverage_sha256"] or opt.array_sha256(old_B["policy"]["coverage8"]) != case["fixed_coverage_sha256"] or before["coverage_sha256"] != case["fixed_coverage_sha256"]:
            raise ValueError("old/new B float64 bridge mismatch")
        raw, checked = read_pin(case["initial_record"]), read_pin(case["initial_audit_record"])
        for value, phase, pin in ((raw, "C_search", case["initial_record"]), (checked, "C_audit", case["initial_audit_record"])):
            C_identity(value, case)
            outcome = outcomes[(case["name"], phase)]
            if outcome["record"] != pin or outcome["status"] != "completed" or type(outcome["exit_code"]) is not int or outcome["exit_code"] != 0:
                raise ValueError("unaccepted original C phase")
            meta = value["calibration"]
            if meta["manifest_sha256"] != plan["old_calibration"]["manifest"]["sha256"] or meta["case_name"] != case["name"] or meta["phase"] != phase or meta["source_binding"] != case["source_binding"] or meta["sample_B_freeze"] != case["old_B_freeze"] or meta["search_record"] != (case["initial_record"] if phase == "C_audit" else None):
                raise ValueError("old C source/freeze/search provenance changed")
        grid.passed(checked, audit=True)
        initial = scientific_initial(case)
        C_policy(initial, case)
        kind = "analytical" if "certificate_kind" in initial else "numerical"
        if kind != case["kind"] or (kind == "numerical" and (initial["seed"] != config["seed"] + k * 1000000 + i * 1000 + b + 200000033 or initial["search_limits"] != old["search_limits"])) or (kind == "analytical" and ("seed" in initial or "search_limits" in initial)) or case["rescue_seed"] != grid._seed(config, k, i, b, rescue=True):
            raise ValueError("original C classification, seed or limits changed")
        cases.append(case)
    if len(cases) != 29 or len({coordinate(c) for c in cases}) != 29 or sum(c["kind"] == "numerical" for c in cases) != 17 or sum(c["kind"] == "analytical" for c in cases) != 12:
        raise ValueError("exact29 C sample with17 numerical and12 analytical required")
    verify_pins(plan["verified_input_records"])
    stage_plan = read_pin(plan["source_plan"])
    code = [*old["code_records"], *stage_plan["production_candidate"], B_HELPERS]
    verify_pins(code)
    return old, cases, code


def admission_contract(review_record, cases):
    plan = read_pin(PLAN)
    return {"schema_version": "1.0", "status": "pass", "error_count": 0, "errors": [], "approved_for_C_rounds": True, "B_completion_gate": GATE, "plan": PLAN, "code_review": review_record, "case_mapping_sha256": artifacts.json_sha256(cases), "input_records_sha256": artifacts.json_sha256(plan["verified_input_records"]), "fixed_B_bridge_sha256": artifacts.json_sha256([{ "name": c["name"], **fixed_bridge(c)} for c in cases]), "bounds": {"workers_max": 2, "phase_seconds_max": 1200, "dispatch_seconds_max": 5400, "retry_count": 0}, "production_ready": False, "full_grid_acceptance": False, "server_job_ids": []}


def verify_manifest(manifest):
    limits(manifest["workers"], manifest["phase_timeout"], manifest["total_wall_limit"])
    old, cases, code = prerequisite_inputs()
    expected = {"stage": "C", "plan": PLAN, "plan_review": PLAN_REVIEW, "B_completion_gate": GATE, "cases": cases, "source_identity": old["source_identity"], "config": old["config"], "search_limits": old["search_limits"], "round_contract": grid.ROUND_CONTRACT, "neighbor_scope": "accepted_v2_or_frozen_patch", "initial_search_recomputed": False, "B_reoptimized": False, "production_ready": False, "full_grid_acceptance": False, "retry_count": 0}
    if any(manifest.get(k) != v for k, v in expected.items()) or manifest["code_records"] != [*code, file_record(ROOT / SELF)]:
        raise ValueError("C sampled manifest changed its declared contract")
    review = read_pin(manifest["code_review"])
    if review.get("status") != "pass" or review.get("error_count") != 0 or review.get("runner") != file_record(ROOT / SELF) or review.get("tests") != file_record(ROOT / TESTS) or review.get("plan", {}).get("sha256") != PLAN["sha256"]:
        raise ValueError("independent runner review must bind this exact code and plan")
    admission_path = artifacts._repo_path(ROOT / manifest["admission"]["path"])
    if admission_path.parent != ROOT / LOG or admission_path.suffix != ".json":
        raise ValueError("C admission must be a separate log-owned immutable JSON")
    admission = read_pin(manifest["admission"])
    if set(admission) != ADMISSION_FIELDS or admission != admission_contract(manifest["code_review"], cases):
        raise ValueError("separately reviewed C admission does not bind this exact run")
    verify_pins(manifest["code_records"])


def phase_task(owner, manifest_sha, case, phase):
    if phase not in PHASE_EPOCH:
        raise ValueError("unknown phase")
    record = file_record(artifacts._destination(owner, case["name"] + "/" + phase + ".task.json"))
    task = read_pin(record)
    manifest_record = file_record(artifacts._destination(owner, "run_manifest.json"))
    manifest = read_pin(manifest_record)
    claim = read_pin(file_record(artifacts._destination(owner, "claim.json")))
    if manifest_record["sha256"] != manifest_sha or claim != {"kind": "exclusive_sampled_C_rounds_claim", "manifest_payload_sha256": artifacts.json_sha256(manifest), "created_at_utc": manifest["created_at_utc"]}:
        raise ValueError("phase manifest or exclusive claim changed")
    if set(task) != {"manifest", "case_name", "phase", "epoch", "history", "selection", "fixed_B_bridge"} or task["manifest"] != manifest_record or task["case_name"] != case["name"] or task["phase"] != phase or task["fixed_B_bridge"] != fixed_bridge(case):
        raise ValueError("task producer identity changed")
    selection = None
    if phase in ("rescue_0", "audit_final"):
        if task["selection"] != file_record(artifacts._destination(owner, "rescue_selection.json")):
            raise ValueError("task selection producer changed")
        selection = read_pin(task["selection"])
        if selection["manifest_sha256"] != manifest_sha or selection["status"] != "closed_scope" or (phase == "rescue_0" and case["name"] not in selection["selected"]):
            raise ValueError("unaccepted or unselected rescue scope")
    elif task["selection"] is not None:
        raise ValueError("unexpected rescue selection")
    if phase == "certificate_audit":
        if case["kind"] != "analytical" or task["history"] or task["epoch"] is not None:
            raise ValueError("analytical proof cannot have numerical history/epoch")
        return task, record, []
    if case["kind"] != "numerical":
        raise ValueError("analytical policy cannot enter optimization")
    prefix = list(LOCAL_PHASES[:LOCAL_PHASES.index(phase)]) if phase in LOCAL_PHASES else list(LOCAL_PHASES)
    if phase == "audit_final" and case["name"] in selection["selected"]:
        prefix.append("rescue_0")
    expected_history = [file_record(artifacts._destination(owner, case["name"] + "/" + p + ".json")) for p in prefix]
    if task["history"] != expected_history or task["epoch"] != file_record(artifacts._destination(owner, PHASE_EPOCH[phase] + ".epoch.json")):
        raise ValueError("task history or epoch differs from exact producer prefix")
    epoch = read_pin(task["epoch"])
    if epoch["manifest_sha256"] != manifest_sha or epoch["epoch_id"] != PHASE_EPOCH[phase] or epoch["stage"] != "C":
        raise ValueError("task epoch identity changed")
    previous = [read_pin(r) for r in task["history"]]
    if any(v["manifest_sha256"] != manifest_sha or v["case_name"] != case["name"] or v["phase"] != p for v, p in zip(previous, prefix, strict=True)):
        raise ValueError("task history receipt identity changed")
    return task, record, [v["numerical"] for v in previous]


def read_phase(owner, manifest_sha, case, phase, record):
    expected = artifacts._destination(owner, case["name"] + "/" + phase + ".json")
    if artifacts._repo_path(ROOT / record["path"]) != expected:
        raise ValueError("phase record outside its exact producer path")
    value = read_pin(record)
    if any(value.get(k) != v for k, v in (("manifest_sha256", manifest_sha), ("case_name", case["name"]), ("phase", phase), ("initial_record", case["initial_record"]), ("scientific_payload_sha256", case["scientific_payload_sha256"]), ("source_binding", case["source_binding"]), ("fixed_B_bridge", fixed_bridge(case)))):
        raise ValueError("phase receipt identity changed")
    task, task_record, history = phase_task(owner, manifest_sha, case, phase)
    if value["task_sha256"] != task_record["sha256"]:
        raise ValueError("phase receipt does not bind its exact task")
    numerical, view = value["numerical"], value["epoch_view"]
    if phase == "certificate_audit":
        if view is not None or value["donors"] or numerical["certificate_sha256"] != case["scientific_payload_sha256"] or numerical["policy"] != scientific_initial(case)["policy"]:
            raise ValueError("certificate producer binding changed")
    else:
        if view["epoch_id"] != PHASE_EPOCH[phase] or view["grid_sha256"] != task["epoch"]["sha256"] or view["stage"] != "C" or view["neighbor_scope"] != "accepted_v2_or_frozen_patch" or view["target"]["coordinate"] != list(coordinate(case)):
            raise ValueError("saved target epoch view changed")
        hashes = [rounds.payload_sha256(r) for r in history]
        if phase in (*LOCAL_PHASES, "rescue_0"):
            if numerical["frozen_epoch"] != view or numerical["epoch_sha256"] != rounds.payload_sha256(view) or numerical["initial_search_sha256"] != case["scientific_payload_sha256"] or numerical["prior_round_sha256"] != hashes:
                raise ValueError("scientific round does not bind its task inputs")
        elif phase == "direct":
            if numerical["epoch_sha256"] != task["epoch"]["sha256"] or numerical["round_sha256"] != hashes:
                raise ValueError("direct check does not bind its task inputs")
        elif numerical["final_epoch"] != view or numerical["final_epoch_sha256"] != rounds.payload_sha256(view) or numerical["initial_search_sha256"] != case["scientific_payload_sha256"] or numerical["round_sha256"] != hashes or numerical["search_epoch_sha256"] != [r["epoch_sha256"] for r in history]:
            raise ValueError("final audit does not bind its task inputs")
    grid.passed(numerical, audit=phase == "audit_final")
    C_identity(numerical, case)
    if phase != "audit_final":
        C_policy(numerical, case)
    return numerical


def read_history(owner, manifest_sha, case, records, phases):
    if len(records) != len(phases) or (case["kind"] == "analytical" and records):
        raise ValueError("incomplete numerical history or analytical optimization")
    initial, history = scientific_initial(case), []
    for index, (record, phase) in enumerate(zip(records, phases, strict=True)):
        value = read_phase(owner, manifest_sha, case, phase, record)
        if value["phase"] + "_" + str(value["round_index"]) != phase or value["sequence_index"] != index or value["initial_search_sha256"] != rounds.payload_sha256(initial) or value["prior_round_sha256"] != [rounds.payload_sha256(x) for x in history]:
            raise ValueError("round history prefix changed")
        predecessor = file_record(artifacts._destination(owner, PHASE_EPOCH[phase] + ".epoch.json"))
        view = value["frozen_epoch"]
        if view["grid_sha256"] != predecessor["sha256"] or view["epoch_id"] != PHASE_EPOCH[phase] or value["epoch_sha256"] != rounds.payload_sha256(view) or (phase == "rescue_0" and value["seed"] != case["rescue_seed"]):
            raise ValueError("round refers to a stale producer epoch or wrong rescue seed")
        history.append(value)
    return history


def epoch_phases(case, epoch_id, selection):
    if case["kind"] == "analytical" or epoch_id == "initial":
        return []
    if epoch_id in LOCAL_PHASES:
        return list(LOCAL_PHASES[:LOCAL_PHASES.index(epoch_id) + 1])
    if epoch_id == "final" and selection is not None and selection["status"] == "closed_scope":
        return [*LOCAL_PHASES, *(["rescue_0"] if case["name"] in selection["selected"] else [])]
    raise ValueError("unknown/incomplete sampled epoch")


def epoch_value(owner, manifest, manifest_sha, epoch_id, histories, proofs, selection=None):
    cases = manifest["cases"]
    if set(histories) != {c["name"] for c in cases} or set(proofs) != {c["name"] for c in cases if c["kind"] == "analytical"}:
        raise ValueError("sampled epoch lacks complete histories or analytical proofs")
    entries = []
    for case in cases:
        if case["kind"] == "analytical":
            proof = read_phase(owner, manifest_sha, case, "certificate_audit", proofs[case["name"]])
            if proof["certificate_sha256"] != case["scientific_payload_sha256"]:
                raise ValueError("analytical proof refers to different original payload")
        history = read_history(owner, manifest_sha, case, histories[case["name"]], epoch_phases(case, epoch_id, selection))
        value = history[-1] if history else scientific_initial(case)
        policy = C_policy(value, case)
        entries.append({"name": case["name"], "coordinate": list(coordinate(case)), "kind": case["kind"], "policy": policy, "policy_sha256": opt.array_sha256(policy), "initial_record": case["initial_record"], "scientific_payload_sha256": case["scientific_payload_sha256"], "round_records": histories[case["name"]], "fixed_B_bridge": fixed_bridge(case)})
    return {"schema_version": "1.0", "epoch_id": epoch_id, "manifest_sha256": manifest_sha, "stage": "C", "neighbor_scope": "accepted_v2_or_frozen_patch", "cases": entries, "analytical_proofs": proofs, "full_grid_acceptance": False}


def read_epoch(owner, manifest, manifest_sha, record, expected_id, selection=None):
    if artifacts._repo_path(ROOT / record["path"]) != artifacts._destination(owner, expected_id + ".epoch.json"):
        raise ValueError("wrong sampled epoch producer/path")
    saved = read_pin(record)
    if len(saved["cases"]) != len(manifest["cases"]) or len({e["name"] for e in saved["cases"]}) != len(manifest["cases"]):
        raise ValueError("duplicate/missing sampled epoch coordinate")
    histories = {e["name"]: e["round_records"] for e in saved["cases"]}
    if saved != epoch_value(owner, manifest, manifest_sha, expected_id, histories, saved["analytical_proofs"], selection):
        raise ValueError("sampled epoch differs from complete authenticated producers")
    return saved


def target_view(epoch, epoch_record, point):
    key = (point["source"]["chunk_index"], point["source"]["total_index"], point["cell"]["budget_index"])
    entries = {tuple(e["coordinate"]): {k: e[k] for k in ("coordinate", "policy", "policy_sha256")} for e in epoch["cases"]}
    if len(entries) != len(epoch["cases"]) or key not in entries:
        raise ValueError("sampled epoch target/coordinate coverage changed")
    neighbors, donors = [], []
    for neighbor in point["neighbors"]:
        nkey = (neighbor["source"]["chunk_index"], neighbor["source"]["total_index"], neighbor["cell"]["budget_index"])
        if nkey in entries:
            value = entries[nkey]
            donor = {"coordinate": list(nkey), "kind": "sampled_epoch", "epoch_sha256": epoch_record["sha256"]}
        else:
            p = opt.policy_vector(neighbor["cell"]["sequential"]).tolist()
            if len(p) != 12 or not all(math.isfinite(float(v)) for v in p):
                raise ValueError("external raw sequential policy is not finite")
            value = {"coordinate": list(nkey), "policy": p, "policy_sha256": opt.array_sha256(p)}
            donor = {"coordinate": list(nkey), "kind": "accepted_v2_sequential", "source_sha256": rounds.payload_sha256(neighbor["source"]), "row_id": neighbor["source"]["row_id"], "row_sha256": point["binding"]["loaded_row_sha256"][neighbor["source"]["row_id"]]}
        neighbors.append(value); donors.append(donor)
    if len(neighbors) != len(orthogonal(key)) or {tuple(n["coordinate"]) for n in neighbors} != set(orthogonal(key)):
        raise ValueError("exact same-chunk orthogonal neighbors required")
    return {"epoch_id": epoch["epoch_id"], "grid_sha256": epoch_record["sha256"], "stage": "C", "neighbor_scope": "accepted_v2_or_frozen_patch", "target": entries[key], "neighbors": neighbors}, donors


def rescue_decision(cases, polish, direct):
    numerical = {c["name"] for c in cases if c["kind"] == "numerical"}
    if set(polish) != numerical or set(direct) != numerical:
        raise ValueError("rescue needs the complete numerical polish/direct barrier")
    by_coordinate = {coordinate(c): c for c in cases}
    triggers = []
    for case in cases:
        if case["name"] not in numerical:
            continue
        values = (polish[case["name"]]["scaled_improvement"], direct[case["name"]]["scaled_gap"])
        if any(type(x) not in (int, float) or not math.isfinite(x) or x < 0 for x in values):
            raise ValueError("invalid rescue criterion")
        if values[0] > 1e-8 or values[1] > 1e-6:
            triggers.append(coordinate(case))
    expanded = set(triggers) | {n for key in triggers for n in orthogonal(key)}
    available = {k for k, c in by_coordinate.items() if c.get("kind") in ("numerical", "analytical")}
    missing = sorted(expanded - available)
    selected = sorted(by_coordinate[k]["name"] for k in expanded & set(by_coordinate) if by_coordinate[k]["kind"] == "numerical")
    return {"status": "blocked_scope" if missing else "closed_scope", "triggers": [list(k) for k in sorted(triggers)], "selected": selected, "unavailable_dependencies": [{"coordinate": list(k), "reason": "outside_sample_numerical_kind_or_accepted_initial_unavailable"} for k in missing], "round_contract": grid.ROUND_CONTRACT, "maximum_rescues_per_cell": 1}


def read_selection(owner, manifest, manifest_sha, record):
    if record is None or artifacts._repo_path(ROOT / record["path"]) != artifacts._destination(owner, "rescue_selection.json"):
        raise ValueError("exact saved rescue selection is required")
    value = read_pin(record)
    epoch = read_epoch(owner, manifest, manifest_sha, value["epoch"], "polish_0")
    numerical = [c for c in manifest["cases"] if c["kind"] == "numerical"]
    if set(value["direct_records"]) != {c["name"] for c in numerical}:
        raise ValueError("rescue omitted a numerical direct record")
    polish, direct = {}, {}
    entries = {e["name"]: e for e in epoch["cases"]}
    for case in numerical:
        history = read_history(owner, manifest_sha, case, entries[case["name"]]["round_records"], list(LOCAL_PHASES))
        polish[case["name"]] = history[-1]
        direct[case["name"]] = read_phase(owner, manifest_sha, case, "direct", value["direct_records"][case["name"]])
        if direct[case["name"]]["epoch_sha256"] != value["epoch"]["sha256"] or direct[case["name"]]["round_sha256"] != [rounds.payload_sha256(r) for r in history]:
            raise ValueError("rescue direct record has stale epoch/history")
    expected = {"manifest_sha256": manifest_sha, "epoch": value["epoch"], "direct_records": value["direct_records"], **rescue_decision(manifest["cases"], polish, direct)}
    if value != expected or value["status"] != "closed_scope":
        raise ValueError("rescue scope is blocked or its declared decision changed")
    return value


def worker(task_path, task_sha):
    started = opt._clock()
    task_record = file_record(task_path)
    if task_record["sha256"] != task_sha:
        raise ValueError("worker task hash changed")
    task = read_pin(task_record)
    owner = checked_owner(artifacts._repo_path(ROOT / task["manifest"]["path"]).parent)
    manifest = read_pin(task["manifest"])
    case = next(c for c in manifest["cases"] if c["name"] == task["case_name"])
    phase = task["phase"]
    if phase not in PHASE_EPOCH or artifacts._repo_path(task_path) != artifacts._destination(owner, case["name"] + "/" + phase + ".task.json"):
        raise ValueError("worker task outside its exact phase owner")
    numerical = None
    try:
        declared_task, producer, _ = phase_task(owner, task["manifest"]["sha256"], case, phase)
        if declared_task != task or producer != task_record:
            raise ValueError("worker task is not the exact declared producer")
        verify_manifest(manifest)
        config = configuration.load_config(ROOT / manifest["config"])
        sources = src.load_sources(config)
        point = src.load_case(sources, *coordinate(case))
        if sources.identity != manifest["source_identity"] or point["binding"] != case["source_binding"]:
            raise ValueError("actual source row binding changed")
        settings, context = source_context(point["source"]["profile"], point["source"]["r0"])
        initial = scientific_initial(case)
        C_policy(initial, case)
        selection = read_selection(owner, manifest, task["manifest"]["sha256"], task["selection"]) if phase in ("rescue_0", "audit_final") else None
        if case["kind"] == "analytical":
            if phase != "certificate_audit" or task["history"] or task["epoch"] is not None:
                raise ValueError("analytical C may only receive a fresh certificate audit")
            preparation = opt._elapsed(started)
            numerical = certificates.validate_certificate(context, settings, point["source"], point["cell"], initial, fixed=fixed_B(case))
            view, donors = None, []
        else:
            if phase == "certificate_audit" or (phase == "rescue_0" and case["name"] not in selection["selected"]):
                raise ValueError("wrong branch or unselected rescue")
            prefix = list(LOCAL_PHASES[:LOCAL_PHASES.index(phase)]) if phase in LOCAL_PHASES else list(LOCAL_PHASES)
            if phase == "audit_final" and case["name"] in selection["selected"]:
                prefix.append("rescue_0")
            history = read_history(owner, task["manifest"]["sha256"], case, task["history"], prefix)
            epoch = read_epoch(owner, manifest, task["manifest"]["sha256"], task["epoch"], PHASE_EPOCH[phase], selection)
            view, donors = target_view(epoch, task["epoch"], point)
            if C_policy(history[-1] if history else initial, case) != view["target"]["policy"]:
                raise ValueError("task history differs from the complete sampled epoch")
            limit = opt.SearchLimits(**manifest["search_limits"])
            preparation = opt._elapsed(started)
            if phase in LOCAL_PHASES:
                name, index = phase.rsplit("_", 1)
                numerical = rounds.local_round(context, settings, point["source"], point["cell"], initial, history, view, name, int(index), limit, fixed=fixed_B(case))
            elif phase == "rescue_0":
                seed = grid._seed(config, *coordinate(case), rescue=True)
                if seed != case["rescue_seed"]:
                    raise ValueError("declared rescue seed differs from the production recipe")
                numerical = rounds.rescue_round(context, settings, point["source"], point["cell"], initial, history, view, seed, limit, fixed=fixed_B(case))
            elif phase == "audit_final":
                numerical = rounds.audit_final(context, settings, point["source"], point["cell"], initial, history, view, limit, fixed=fixed_B(case))
            else:
                clock = opt._clock()
                direct = grid.direct_check(context, settings, point["source"], point["cell"], history[-1]["policy"], [n["policy"] for n in view["neighbors"]], "C", fixed_B(case))
                numerical = {**opt._identity(point["source"], point["cell"], "C", fixed_B(case)), **direct, "status": "valid_with_warnings", "error_count": 0, "errors": [], "numerical_failures": [], "warnings": ["direct_replay_is_not_local_audit"], "policy": history[-1]["policy"], "epoch_sha256": task["epoch"]["sha256"], "round_sha256": [rounds.payload_sha256(r) for r in history], **opt._elapsed(clock)}
        verify_pins([*manifest["code_records"], case["initial_record"], case["initial_audit_record"], task["manifest"], task_record, *task["history"], *([task["epoch"]] if task["epoch"] else []), *([task["selection"]] if task["selection"] else [])])
        if src.load_case(sources, *coordinate(case)) != point:
            raise ValueError("source rows changed during phase")
        saved = {"schema_version": "1.0", "manifest_sha256": task["manifest"]["sha256"], "task_sha256": task_sha, "case_name": case["name"], "phase": phase, "initial_record": case["initial_record"], "scientific_payload_sha256": case["scientific_payload_sha256"], "source_binding": point["binding"], "fixed_B_bridge": fixed_bridge(case), "epoch_view": view, "donors": donors, "numerical": numerical, "preparation_timing": preparation, "worker_before_output_timing": opt._elapsed(started), "production_ready": False, "full_grid_acceptance": False}
        clock = opt._clock()
        artifacts.publish_json(owner, case["name"] + "/" + phase + ".json", saved)
        artifacts.publish_json(owner, case["name"] + "/" + phase + ".io.json", opt._elapsed(clock))
        grid.passed(numerical, audit=phase == "audit_final")
        return 0
    except Exception as exc:
        failure = {"status": "failed", "task_sha256": task_sha, "manifest_sha256": task["manifest"]["sha256"], "case_name": case["name"], "phase": phase, "exception_type": type(exc).__name__, "message": str(exc), "diagnostic": getattr(exc, "diagnostic", None), "complete_numerical_result": numerical, **opt._elapsed(started)}
        artifacts.publish_json(owner, case["name"] + "/" + phase + ".failure.json", failure)
        return 1


def dispatch(owner, manifest_record, case, phase, epoch, history, selection, timeout, deadline):
    task = {"manifest": manifest_record, "case_name": case["name"], "phase": phase, "epoch": epoch, "history": history, "selection": selection, "fixed_B_bridge": fixed_bridge(case)}
    record = artifacts.publish_json(owner, case["name"] + "/" + phase + ".task.json", task)
    outcome = {"case_name": case["name"], "phase": phase, "task": record, "status": "not_run_total_wall_limit", "exit_code": None, "retry_count": 0, "worker_CPU_seconds": None}
    started = time.perf_counter()
    remaining = min(timeout, deadline - time.monotonic())
    if remaining > 0:
        try:
            command = [sys.executable, "-B", "-m", MODULE, "--worker-task", str(ROOT / record["path"]), "--worker-task-sha", record["sha256"]]
            outpath, errpath = [artifacts._repo_path(owner / case["name"] / (phase + suffix)) for suffix in (".stdout.txt", ".stderr.txt")]
            with outpath.open("xb") as out, errpath.open("xb") as err:
                process = subprocess.run(command, cwd=ROOT, stdout=out, stderr=err, timeout=remaining, check=False, creationflags=subprocess.CREATE_NO_WINDOW if os.name == "nt" else 0)
            outcome.update(status="completed" if process.returncode == 0 else "failed", exit_code=process.returncode)
        except subprocess.TimeoutExpired:
            outcome["status"] = "phase_wall_limit"
        except Exception as exc:
            outcome.update(status="launch_or_wait_failed", exception_type=type(exc).__name__, message=str(exc))
        for key, suffix in (("record", ".json"), ("failure_diagnostic", ".failure.json"), ("artifact_IO", ".io.json"), ("stdout", ".stdout.txt"), ("stderr", ".stderr.txt")):
            path = artifacts._repo_path(owner / case["name"] / (phase + suffix))
            if path.exists():
                outcome[key] = file_record(path)
        if "record" in outcome:
            saved = read_pin(outcome["record"])
            if saved["task_sha256"] != record["sha256"] or saved["manifest_sha256"] != manifest_record["sha256"] or saved["case_name"] != case["name"] or saved["phase"] != phase:
                outcome["status"] = "invalid_saved_receipt"
            elif outcome["exit_code"] == 0:
                try:
                    read_phase(owner, manifest_record["sha256"], case, phase, outcome["record"])
                except Exception as exc:
                    outcome.update(status="failed_saved_gate", gate_error=str(exc))
            outcome["worker_CPU_seconds"] = saved.get("worker_before_output_timing", {}).get("cpu_seconds")
        elif outcome["exit_code"] == 0:
            outcome["status"] = "missing_success_receipt"
        if "failure_diagnostic" in outcome and outcome["worker_CPU_seconds"] is None:
            failure = read_pin(outcome["failure_diagnostic"])
            if failure["task_sha256"] == record["sha256"]:
                outcome["worker_CPU_seconds"] = failure.get("cpu_seconds")
    outcome["subprocess_wall_seconds"] = time.perf_counter() - started
    outcome["CPU_measurement_note"] = "worker pre-output CPU only; absent measurement is unknown, never zero"
    artifacts.publish_json(owner, case["name"] + "/" + phase + ".execution.json", outcome)
    return outcome


def barrier(cases, phase, outcomes):
    if len(outcomes) != len(cases) or {x["case_name"] for x in outcomes} != {c["name"] for c in cases} or any(x["phase"] != phase or x["status"] != "completed" or type(x["exit_code"]) is not int or x["exit_code"] != 0 or "record" not in x for x in outcomes):
        raise ValueError("incomplete or failed sampled barrier: " + phase)


def saved_messages(value):
    """Describe new solver reports, including complete/partial rescue searches."""
    warnings, unsuccessful = [], []
    def collect(item, path):
        if not isinstance(item, dict):
            return
        warnings.extend({"path": path, "warning": w} for w in item.get("warnings", []))
        for key in ("trace", "solver_trace", "audit_trace", "DE_repeats"):
            for index, trace in enumerate(item.get(key, [])):
                if trace.get("success") is False:
                    unsuccessful.append({"path": path + "/" + key, "index": index, "message": trace.get("message")})
        for key in ("partial_result", "search_result", "search_failure_diagnostic", "diagnostic"):
            collect(item.get(key), path + "/" + key)
    collect(value, "numerical")
    return warnings, unsuccessful


def saved_DE_reports(value):
    """Keep actual spread/scores from complete or partial saved searches."""
    reports = []
    def collect(item, path):
        if not isinstance(item, dict):
            return
        if any(k in item for k in ("DE_repeat_spread", "DE_repeat_scaled_scores", "DE_repeats")):
            reports.append({"path": path, **{k: deepcopy(item[k]) for k in ("DE_repeat_spread", "DE_repeat_scaled_scores", "DE_repeats") if k in item}})
        for key in ("partial_result", "search_result", "search_failure_diagnostic", "diagnostic"):
            collect(item.get(key), path + "/" + key)
    collect(value, "numerical")
    return reports


def account_attempts(owner, cases, outcomes, failure):
    """Keep successful, failed and unattempted phases without inventing clocks."""
    lookup = {(o["case_name"], o["phase"]): o for o in outcomes}
    details, unattempted, accounting_errors = [], [], []
    for case in cases:
        nominal = ["certificate_audit"] if case["kind"] == "analytical" else [*LOCAL_PHASES, "direct", "audit_final"]
        for phase in [*nominal, *(["rescue_0"] if case["kind"] == "numerical" else [])]:
            key = (case["name"], phase)
            if key not in lookup:
                if phase != "rescue_0":
                    unattempted.append({"case_name": case["name"], "phase": phase, "reason": failure or "phase_not_attempted"})
                continue
            detail = {"case_name": case["name"], "phase": phase, "execution_status": lookup[key]["status"], "records": {}, "worker_cpu_seconds": None, "worker_wall_seconds": None}
            try:
                for name, suffix in (("task", ".task.json"), ("execution", ".execution.json"), ("phase", ".json"), ("failure", ".failure.json"), ("dispatch_failure", ".dispatch_failure.json"), ("artifact_IO", ".io.json"), ("stdout", ".stdout.txt"), ("stderr", ".stderr.txt")):
                    path = artifacts._repo_path(owner / case["name"] / (phase + suffix))
                    if path.exists():
                        detail["records"][name] = file_record(path)
                saved = read_pin(detail["records"]["phase"]) if "phase" in detail["records"] else None
                diagnostic = read_pin(detail["records"]["failure"]) if "failure" in detail["records"] else None
                numerical = saved["numerical"] if saved is not None else (diagnostic.get("complete_numerical_result") or diagnostic.get("diagnostic")) if diagnostic else None
                clocks = diagnostic if diagnostic is not None else saved["worker_before_output_timing"] if saved else {}
                detail.update(worker_cpu_seconds=clocks.get("cpu_seconds"), worker_wall_seconds=clocks.get("wall_seconds"), clock_scope="failed-worker outer clocks" if diagnostic else "worker before main receipt serialization", numerical_cpu_seconds=numerical.get("cpu_seconds") if numerical else None, numerical_wall_seconds=numerical.get("wall_seconds") if numerical else None, numerical_timings=numerical.get("timings", {}) if numerical else {}, preparation_timing=saved.get("preparation_timing") if saved else None)
                detail["warnings"], detail["optimizer_non_success_reports"] = saved_messages(numerical)
                detail["DE_reports"] = saved_DE_reports(numerical)
            except Exception as exc:
                detail["accounting_error"] = {"type": type(exc).__name__, "message": str(exc)}
                accounting_errors.append({"case_name": case["name"], "phase": phase, **detail["accounting_error"]})
            details.append(detail)
    return {"phase_details": details, "unattempted_nominal_phases": unattempted, "nominal_phase_count": sum(1 if c["kind"] == "analytical" else 5 for c in cases), "accounting_errors": accounting_errors, "unknown_CPU_phases": [{"case_name": d["case_name"], "phase": d["phase"]} for d in details if d["worker_cpu_seconds"] is None]}


def run(output, review_record, admission_record, workers=2, phase_timeout=1200, total_wall_limit=5400):
    limits(workers, phase_timeout, total_wall_limit)
    started, deadline = time.perf_counter(), time.monotonic() + total_wall_limit
    owner = checked_owner(output)
    if owner.exists():
        raise FileExistsError("owner already exists; inspect prior evidence, never retry")
    old, cases, code = prerequisite_inputs()
    manifest = {"schema_version": "1.0", "created_at_utc": datetime.now(timezone.utc).isoformat(), "stage": "C", "plan": PLAN, "plan_review": PLAN_REVIEW, "B_completion_gate": GATE, "cases": cases, "source_identity": old["source_identity"], "config": old["config"], "search_limits": old["search_limits"], "code_records": [*code, file_record(ROOT / SELF)], "code_review": review_record, "admission": admission_record, "round_contract": grid.ROUND_CONTRACT, "neighbor_scope": "accepted_v2_or_frozen_patch", "initial_seed_provenance": "calibration C offset200000033 retained; not production epoch0", "workers": workers, "phase_timeout": phase_timeout, "total_wall_limit": total_wall_limit, "initial_search_recomputed": False, "B_reoptimized": False, "production_ready": False, "full_grid_acceptance": False, "retry_count": 0}
    inherited_reports = [{"case_name": c["name"], "initial_record": c["initial_record"], "initial_audit_record": c["initial_audit_record"], "initial_warnings": scientific_initial(c).get("warnings", []), "audit_warnings": read_pin(c["initial_audit_record"]).get("warnings", []), "DE_reports": saved_DE_reports(scientific_initial(c)), "cost_scope": "Inherited initial calibration history; not new C-round CPU or solver-status counts."} for c in cases]
    verify_manifest(manifest)
    artifacts.publish_json(owner, "claim.json", {"kind": "exclusive_sampled_C_rounds_claim", "manifest_payload_sha256": artifacts.json_sha256(manifest), "created_at_utc": manifest["created_at_utc"]})
    manifest_record = artifacts.publish_json(owner, "run_manifest.json", manifest)
    outcomes, epochs, proofs = [], [], {}
    histories = {c["name"]: [] for c in cases}
    numerical = [c for c in cases if c["kind"] == "numerical"]
    analytical = [c for c in cases if c["kind"] == "analytical"]
    failure = selection_record = None
    changed = []

    def phase_batch(selected_cases, phase, epoch, selection=None):
        current = []
        with ThreadPoolExecutor(max_workers=workers) as pool:
            for start in range(0, len(selected_cases), workers):
                batch = selected_cases[start:start + workers]
                pending = []
                for case in batch:
                    try:
                        future = pool.submit(dispatch, owner, manifest_record, case, phase, epoch, histories[case["name"]], selection, phase_timeout, deadline)
                        pending.append((case, future, None))
                    except Exception as exc:
                        pending.append((case, None, exc))
                        break
                for case, future, submission_error in pending:
                    try:
                        if submission_error is not None:
                            raise submission_error
                        value = future.result()
                    except Exception as exc:
                        value = {"case_name": case["name"], "phase": phase, "status": "dispatcher_failure", "exit_code": None, "worker_CPU_seconds": None, "exception_type": type(exc).__name__, "message": str(exc)}
                        artifacts.publish_json(owner, case["name"] + "/" + phase + ".dispatch_failure.json", value)
                    current.append(value); outcomes.append(value)
                if any(x["status"] != "completed" for x in current[-len(batch):]):
                    break
        barrier(selected_cases, phase, current)
        return {x["case_name"]: x["record"] for x in current}

    def freeze(epoch_id, selection=None):
        value = epoch_value(owner, manifest, manifest_record["sha256"], epoch_id, histories, proofs, selection)
        record = artifacts.publish_json(owner, epoch_id + ".epoch.json", value)
        epochs.append(record)
        return record

    try:
        proofs.update(phase_batch(analytical, "certificate_audit", None))
        epoch = freeze("initial")
        for phase in LOCAL_PHASES:
            records = phase_batch(numerical, phase, epoch)
            for name, record in records.items():
                histories[name].append(record)
            epoch = freeze(phase)
        direct = phase_batch(numerical, "direct", epoch)
        polish_values = {c["name"]: read_history(owner, manifest_record["sha256"], c, histories[c["name"]], list(LOCAL_PHASES))[-1] for c in numerical}
        direct_values = {c["name"]: read_phase(owner, manifest_record["sha256"], c, "direct", direct[c["name"]]) for c in numerical}
        selection = {"manifest_sha256": manifest_record["sha256"], "epoch": epoch, "direct_records": direct, **rescue_decision(cases, polish_values, direct_values)}
        selection_record = artifacts.publish_json(owner, "rescue_selection.json", selection)
        if selection["status"] == "blocked_scope":
            failure = {"type": "UnavailableRescueDependencies", "unavailable_dependencies": selection["unavailable_dependencies"], "no_new_initials_generated": True}
        else:
            read_selection(owner, manifest, manifest_record["sha256"], selection_record)
            selected = [c for c in numerical if c["name"] in selection["selected"]]
            if selected:
                records = phase_batch(selected, "rescue_0", epoch, selection_record)
                for name, record in records.items():
                    histories[name].append(record)
            final = freeze("final", selection)
            phase_batch(numerical, "audit_final", final, selection_record)
            final_value = read_epoch(owner, manifest, manifest_record["sha256"], final, "final", selection)
            for case, entry in zip(cases, final_value["cases"], strict=True):
                coverage_sha = opt.array_sha256(entry["policy"][:8])
                changed.append({"case_name": case["name"], "coordinate": list(coordinate(case)), "initial_record": case["initial_record"], "initial_coverage_sha256": case["fixed_coverage_sha256"], "final_coverage_sha256": coverage_sha, "coverage_bytes_changed": coverage_sha != case["fixed_coverage_sha256"], "fixed_B_bridge": fixed_bridge(case), "final_epoch": final})
            if any(c["coverage_bytes_changed"] for c in changed):
                raise ValueError("final C changed own B bytes")
    except Exception as exc:
        failure = {"type": type(exc).__name__, "message": str(exc)}
    unchanged = True
    try:
        verify_manifest(manifest)
    except Exception as exc:
        unchanged = False
        failure = {"type": "PostrunPinsChanged", "message": str(exc), "prior_failure": failure}
    if time.monotonic() > deadline:
        failure = {"type": "TotalWallLimit", "prior_failure": failure}
    accounting = account_attempts(owner, cases, outcomes, failure)
    if accounting["accounting_errors"]:
        failure = {"type": "AccountingIncomplete", "errors": accounting["accounting_errors"], "prior_failure": failure}
    status = "valid_with_warnings" if failure is None else "blocked_scope" if failure["type"] == "UnavailableRescueDependencies" else "failed"
    result = {"schema_version": "1.0", "status": status, "failure": failure, "manifest": manifest_record, "outcomes": outcomes, "epochs": epochs, "rescue_selection": selection_record, "fixed_B_comparison": changed, "inherited_initial_reports": inherited_reports, "source_and_code_unchanged": unchanged, **accounting, "calendar_wall_seconds": time.perf_counter() - started, "cost_note": "Per-phase worker clocks and numerical subclocks overlap; missing measurements are unknown, not zero. Sampled neighbors and histories are not full-stage costs.", "warning_count_scope": "Warning fields are retained by saved phase/subreceipt; optimizer non-success reports count actual new trace entries, including rescue solver_trace and DE_repeats, not inherited warnings.", "independent_review_complete": False, "production_ready": False, "full_grid_acceptance": False, "initial_search_recomputed": False, "B_reoptimized": False, "retry_count": 0, "server_job_ids": []}
    artifacts.publish_json(owner, "C_rounds_result.json", result)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--code-review", type=Path)
    parser.add_argument("--code-review-sha")
    parser.add_argument("--admission", type=Path)
    parser.add_argument("--admission-sha")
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
    if not (args.output and args.code_review and args.code_review_sha and args.admission and args.admission_sha):
        parser.error("fresh output, independently pinned runner review and separate C admission required")
    review = file_record(args.code_review)
    if review["sha256"] != args.code_review_sha:
        raise ValueError("runner review hash changed")
    admission = file_record(args.admission)
    if admission["sha256"] != args.admission_sha:
        raise ValueError("C admission hash changed")
    return 0 if run(args.output, review, admission, args.workers, args.phase_timeout, args.total_wall_limit)["status"] == "valid_with_warnings" else 1


if __name__ == "__main__":
    raise SystemExit(main())
