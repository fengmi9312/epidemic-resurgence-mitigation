"""Bounded IO-only streaming-capacity fixtures; never a scientific grid run.

Default CLI validates pinned metadata only. --measure additionally requires a
fresh independently reviewed admission. Existing scientific files are read-only.
The measurements are synthetic/component observations, not production resources.
"""
from __future__ import annotations

import os
for _key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_key] = "1"
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"

import argparse
from datetime import datetime, timezone
import gc
import gzip
import hashlib
import json
import math
import multiprocessing
from pathlib import Path
import pickle
import select
import socket
import struct
import sys
import time
from types import SimpleNamespace

from experiments.sequential_vaccination_transition import artifacts
from exploration_pipeline.prototypes.sequential_vaccination_transition_capacity import disk_bytes, memory_snapshot, psutil_module, timed

ROOT = Path(__file__).resolve().parents[2]
BASE = "exploration_pipeline/logs/sequential_vaccination_transition_preparation/v1"
PLAN_PATH = BASE + "/streaming_capacity_followup_plan_v2.json"
PLAN_SHA = "55148079a116dc1f3b4fa5f36ed548f161552d84b4b5c04f2f787c9f30ef1b94"
PLAN_REVIEW_SHA = "55ac6cbe3706a84a46c01e6382bd7532868001394f799c0a1633d845748842dd"
SELF = "exploration_pipeline/prototypes/sequential_vaccination_transition_streaming_capacity.py"
TESTS = "tests/experiments/test_sequential_vaccination_streaming_capacity.py"
OLD_HELPER = "exploration_pipeline/prototypes/sequential_vaccination_transition_capacity.py"
OUTPUT = "exploration_pipeline/outputs/sequential_vaccination_transition_preparation/v1/streaming_capacity_v1"
LOGS = BASE + "/streaming_capacity_v1"
MiB = 1024 ** 2
DISK_CAP, META_RESERVE, MEMORY_CAP = 512 * MiB, 8 * MiB, 4096 * MiB
CHILD_RESERVE, WALL, CLEANUP, POLL = 512 * MiB, 900., 15., .02
MAX_DEPTH, MAX_SCALAR, MAX_MESSAGE = 64, 1024 * 1024, 4096


class CapacityDenied(ValueError):
    """A finite conservative admission failed before the requested allocation."""


def require(value, message):
    if not value:
        raise ValueError(message)


def checkpoint(deadline):
    if time.monotonic() >= deadline:
        raise TimeoutError("shared capacity deadline exhausted")


def path_for(value):
    return artifacts._repo_path(ROOT / artifacts._relative(value))


def record(path, deadline=float("inf")):
    path = artifacts._repo_path(path)
    digest, size = hashlib.sha256(), 0
    with path.open("rb") as stream:
        while data := stream.read(65536):
            checkpoint(deadline)
            digest.update(data)
            size += len(data)
    return {"path": path.relative_to(ROOT).as_posix(), "sha256": digest.hexdigest(), "bytes": size}


def verify_record(pin, deadline=float("inf")):
    artifacts._record_shape(pin)
    require(record(path_for(pin["path"]), deadline) == pin, "immutable bytes/SHA changed: " + pin["path"])
    return path_for(pin["path"])


def owners():
    # Check the original lexical path before resolving, including junctions.
    return tuple(artifacts.artifact_root(path_for(p), allow_exploration=True) for p in (OUTPUT, LOGS))


def diagnostic(value, depth=0):
    if depth > 12:
        return {"unsupported_type": type(value).__name__, "reason": "diagnostic_depth_limit"}
    if value is None or type(value) in (str, bool, int):
        return value if not isinstance(value, str) else value[:4096]
    if type(value) is float and math.isfinite(value):
        return value
    if type(value) is dict:
        return {str(k)[:256]: diagnostic(v, depth + 1) for k, v in list(value.items())[:256]}
    if type(value) in (tuple, list):
        return [diagnostic(v, depth + 1) for v in value[:256]]
    return {"unsupported_type": type(value).__name__, "repr": repr(value)[:1024]}


class JSONBounds:
    """Streaming lexical depth/token limits before json.loads allocates graphs."""
    def __init__(self):
        self.depth = self.token = self.string_bytes = 0
        self.in_string = self.escape = False
        self.token_bytes = bytearray()

    def end_token(self):
        if not self.token_bytes:
            return
        value = bytes(self.token_bytes)
        if value not in (b"true", b"false", b"null"):
            try:
                number = float(value)
            except (ValueError, OverflowError) as exc:
                raise CapacityDenied("unsupported JSON scalar token") from exc
            if not math.isfinite(number):
                raise CapacityDenied("nonfinite JSON scalar token")
        self.token_bytes.clear()
        self.token = 0

    def feed(self, data):
        for byte in data:
            if self.in_string:
                self.string_bytes += 1
                if self.string_bytes > MAX_SCALAR:
                    raise CapacityDenied("JSON string assumption exceeded")
                if self.escape:
                    self.escape = False
                elif byte == 92:
                    self.escape = True
                elif byte == 34:
                    self.in_string = False
                continue
            if byte == 34:
                self.end_token()
                self.in_string, self.string_bytes, self.token = True, 0, 0
            elif byte in (91, 123):
                self.end_token()
                self.depth += 1
                self.token = 0
                if self.depth > MAX_DEPTH:
                    raise CapacityDenied("JSON depth assumption exceeded")
            elif byte in (93, 125):
                self.end_token()
                self.depth -= 1
                self.token = 0
                if self.depth < 0:
                    raise ValueError("unbalanced JSON")
            elif byte in b" ,:\r\n\t":
                self.end_token()
            else:
                self.token += 1
                self.token_bytes.append(byte)
                if self.token > 128:
                    raise CapacityDenied("JSON scalar token assumption exceeded")

    def finish(self):
        self.end_token()
        require(not self.in_string and self.depth == 0, "incomplete JSON input")


def sample(psutil, pids):
    require(bool(pids) and all(type(p) is int and p > 0 for p in pids) and len(set(pids)) == len(pids), "explicit unique requested PIDs required")
    value = memory_snapshot(psutil, pids)
    processes = value.get("processes")
    require(type(processes) is list and len(processes) == len(pids) and {p.get("pid") for p in processes} == set(pids), "memory sample omitted/duplicated a requested PID")
    require(all(type(p[k]) is int and p[k] > 0 for p in processes for k in ("rss", "private")), "memory sample unavailable")
    value["combined_max_rss_private"] = sum(max(p["rss"], p["private"]) for p in processes)
    return value


def budget_pids():
    parent = multiprocessing.parent_process()
    return [os.getpid()] if parent is None else [parent.pid, os.getpid()]


def margin(ceiling):
    return max(256 * MiB, math.ceil(ceiling / 10))


def json_stream_info(pin, decoded_limit, deadline):
    path = verify_record(pin, deadline)
    guard, decoded, digest = JSONBounds(), 0, hashlib.sha256()
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rb") as stream:
        while data := stream.read(65536):
            checkpoint(deadline)
            decoded += len(data)
            if decoded > decoded_limit:
                raise CapacityDenied("first-decode byte allowance exceeded")
            digest.update(data)
            guard.feed(data)
    guard.finish()  # gzip read reaches EOF and validates footer/CRC.
    return {"record": pin, "decoded_bytes": decoded, "decoded_sha256": digest.hexdigest(), "depth_limit": MAX_DEPTH, "scalar_byte_limit": MAX_SCALAR}


def first_parse_upper(decoded, raw_bytes=0):
    require(type(decoded) is int and decoded >= 0 and type(raw_bytes) is int and raw_bytes >= 0, "finite decoded/raw byte count required")
    return 518 * decoded + 2 * raw_bytes + 16 * MiB


def read_json(pin, ceiling, deadline, psutil=None):
    psutil = psutil or psutil_module()
    current = sample(psutil, budget_pids())["combined_max_rss_private"]
    allowance = min(ceiling - current - margin(ceiling), psutil.virtual_memory().available - margin(ceiling))
    raw_reserve = 2 * pin["bytes"]
    if allowance <= 16 * MiB + raw_reserve:
        raise CapacityDenied("no first-decode headroom")
    info = json_stream_info(pin, (allowance - 16 * MiB - raw_reserve) // 518, deadline)
    require(first_parse_upper(info["decoded_bytes"], pin["bytes"]) <= allowance, "first-parse forecast changed")
    checkpoint(deadline)
    raw = path_for(pin["path"]).read_bytes()
    require(len(raw) == pin["bytes"] and hashlib.sha256(raw).hexdigest() == pin["sha256"], "input changed between count and decode")
    payload = gzip.decompress(raw) if pin["path"].endswith(".gz") else raw
    require(len(payload) == info["decoded_bytes"] and hashlib.sha256(payload).hexdigest() == info["decoded_sha256"], "decoded bytes changed")
    return artifacts._decode(payload)


def occurrence_bytes(value, depth=0):
    """Count every occurrence, including shared immutable keys/scalars."""
    if depth > MAX_DEPTH:
        raise CapacityDenied("graph depth unsupported")
    total = sys.getsizeof(value)
    if type(value) is dict:
        require(all(type(k) is str for k in value), "JSON keys required")
        return total + sum(occurrence_bytes(k, depth + 1) + occurrence_bytes(v, depth + 1) for k, v in value.items())
    if type(value) is list:
        return total + sum(occurrence_bytes(v, depth + 1) for v in value)
    require(value is None or type(value) in (bool, int, str) or type(value) is float and math.isfinite(value), "unsupported graph scalar")
    require(type(value) is not str or len(value.encode("utf8")) <= MAX_SCALAR, "graph string unsupported")
    require(type(value) is not int or len(str(value)) <= 128, "graph integer unsupported")
    return total


def schedule():
    phases = [{"kind": "compact", "count": 1}, {"kind": "ipc", "count": 1}, {"kind": "ipc", "count": 101}, {"kind": "freeze", "count": 1}]
    phases += [{"kind": "history", "stage": s, "count": 1} for s in ("B", "C")]
    phases += [{"kind": "source", "stage": s, "count": 4} for s in ("B", "C")]
    phases += [{"kind": "freeze", "count": n} for n in (3, 9)]
    phases += [{"kind": "history", "stage": s, "count": n} for n in (3, 9, 27, 101) for s in ("B", "C")]
    return [{"index": i, "name": f'{i:02d}_{p["kind"]}_{p.get("stage", "shared")}_{p["count"]}', **p} for i, p in enumerate(phases)]


def fixture(spec, ceiling, deadline):
    values = []
    for index, pin in enumerate(spec["input_records"]):
        value = read_json(pin, ceiling, deadline)
        n = value if index == 0 else value["numerical"]
        coords = n["source_coordinates"]
        require([coords[k] for k in ("chunk_index", "initial_index", "budget_index")] == spec["coordinate"] and n["stage"] == spec["stage"], "fixture coordinate/stage changed")
        require(n["status"] in ("valid", "valid_with_warnings") and type(n["error_count"]) is int and n["error_count"] == 0 and n["errors"] == [] and type(n["numerical_evaluation_failure_count"]) is int and n["numerical_evaluation_failure_count"] == 0, "fixture failed saved gates")
        if index:
            require(value["case_name"] == spec["case_name"] and value["phase"] == ("propagation_0", "propagation_1", "polish_0", "audit_final")[index - 1], "fixture envelope changed")
        if spec["stage"] == "B" and "policy" in n:
            require(n["policy"]["screening4"] == [0.] * 4, "B fixture contains NPI")
        if index:
            initial = {k: v for k, v in values[0].items() if k != "calibration"}
            require(value["initial_record"] == spec["input_records"][0] and value["manifest_sha256"] == spec["source_manifest_record"]["sha256"], "history source receipt binding changed")
            require(n["initial_search_sha256"] == artifacts.json_sha256(initial) and n["source_sha256"] == initial["source_sha256"] and n["fixed_coverage_sha256"] == initial["fixed_coverage_sha256"], "history scientific payload identity changed")
        if index == 4:
            require(n["round_sha256"] == [artifacts.json_sha256(v["numerical"]) for v in values[1:]], "policyless audit history binding changed")
            require(n["expected_distinct_starts"] == n["attempted_distinct_starts"] and n["history_candidates_expected"] == n["history_candidates_replayed"], "audit saved coverage incomplete")
            require(all(type(n[k]) in (int, float) and math.isfinite(n[k]) and 0 <= n[k] <= 1e-6 for k in ("scaled_gap", "direct_reuse_scaled_gap")), "audit saved hard gap failed")
        elif "policy" not in n:
            raise ValueError("search/round fixture lacks its policy")
        values.append(value)
    require(len(values) == 5, "complete saved history fixture required")
    return {"capacity_only": True, "scientifically_valid_cells": False, "specimen": spec["case_name"], "stage": spec["stage"], "original_records": spec["input_records"], "saved_original_payloads": values}


def codec_upper(length, graph_upper):
    # canonical string(4L)+UTF8(L), raw compressed and BytesIO copies(4L),
    # original bytes retained by read+decoded UTF8(2L), full decoded graph.
    return 16 * length + 3 * (2 * length + 65536) + graph_upper + 16 * MiB


def forecast(phase, facts, parent_memory, available, ceiling, disk_used, disk_free, resident_scope="parent_before_spawn"):
    require(all(type(x) is int and x >= 0 for x in (parent_memory, available, ceiling, disk_used, disk_free)), "finite memory/disk observations required")
    graph, length, originals = facts["graph_upper"], facts["encoded_upper"], facts.get("original_upper", 0)
    require(all(type(x) is int and x > 0 for x in (graph, length)) and type(originals) is int and originals >= 0, "finite positive phase representation required")
    require(resident_scope in ("parent_before_spawn", "parent_child_before_payload"), "unknown resident observation scope")
    resident_key = "parent_observed" if resident_scope == "parent_before_spawn" else "parent_child_observed"
    components = {resident_key: parent_memory, "child_baseline_reserve": CHILD_RESERVE, "live_graphs": graph, "original_inputs": originals, "codec_buffers": codec_upper(length, graph), "monitor_metadata": META_RESERVE, "margin": margin(ceiling)}
    if phase["kind"] == "compact":
        components["codec_buffers"] = 0
    peak = sum(components.values())
    # isolated canonical/gzip files plus actual publish artifact; charge
    # incompressible gzip bound and simultaneous no-replace temporary copy.
    final = 3 * (2 * length + 65536) if phase["kind"] in ("history", "freeze") else 2 * MiB
    temporary = 2 * length + 65536 if phase["kind"] in ("history", "freeze") else 2 * MiB
    extra = peak - parent_memory
    reasons = []
    if peak > ceiling: reasons.append("combined_memory_forecast")
    if extra > available: reasons.append("current_available_headroom")
    if disk_used + final + temporary + META_RESERVE > DISK_CAP: reasons.append("aggregate_disk_with_atomic_overlap")
    if final + temporary + META_RESERVE > disk_free: reasons.append("free_disk_headroom")
    return {"supported": not reasons, "reasons": reasons, "resident_scope": resident_scope, "components": components, "predicted_combined_bytes": peak, "extra_allocation_with_margin": extra, "memory_ceiling": ceiling, "observed_available": available, "disk_current": disk_used, "disk_observed_free": disk_free, "disk_max_new_final": final, "disk_max_temporary": temporary, "disk_metadata_reserve": META_RESERVE, "predicted_owner_disk_bytes": disk_used + final + temporary + META_RESERVE, "representation": facts}


def prepayload_admission(phase, facts, ceiling):
    psutil = psutil_module()
    current = sample(psutil, budget_pids())
    result = forecast(phase, facts, current["combined_max_rss_private"], int(psutil.virtual_memory().available), ceiling, disk_bytes(owners()), int(psutil.disk_usage(str(owners()[0])).free), "parent_child_before_payload")
    result["fresh_memory_sample"] = current
    result["additional_baseline_reserve_is_conservative_not_reused_headroom"] = True
    return result


def disk_admit(new_final, temporary=0):
    output, logs = owners()
    psutil = psutil_module()
    require(all(type(x) is int and x >= 0 for x in (new_final, temporary)), "finite disk bounds required")
    used = disk_bytes((output, logs))
    if used + new_final + temporary + META_RESERVE > DISK_CAP or psutil.disk_usage(str(output.parent)).free < new_final + temporary + META_RESERVE:
        raise CapacityDenied("disk ledger including hidden temporary files exhausted")
    return {"current": used, "new_final": new_final, "temporary": temporary, "reserve": META_RESERVE}


def publish(root, name, value):
    size = len(artifacts.canonical_json_bytes(value))
    upper = 2 * size + 65536 if name.endswith(".gz") else size
    disk_admit(upper, upper)
    return artifacts.publish_json(root, name, value)


def write_raw(root, name, payload):
    disk_admit(len(payload))
    path = artifacts._destination(root, name)
    with path.open("xb") as stream:
        _, write_clock = timed(lambda: stream.write(payload))
        _, fsync_clock = timed(lambda: (stream.flush(), os.fsync(stream.fileno())))
    return record(path), {"write": write_clock, "fsync": fsync_clock}


def codec_measure(value, output, name, deadline, encoded_upper):
    checkpoint(deadline)
    disk_admit(3 * (2 * encoded_upper + 65536), 2 * encoded_upper + 65536)
    raw, encode = timed(lambda: artifacts.canonical_json_bytes(value))
    require(len(raw) <= encoded_upper, "actual canonical bytes exceed admitted bound")
    compressed, compress = timed(lambda: gzip.compress(raw, mtime=0))
    digest, hashing = timed(lambda: hashlib.sha256(compressed).hexdigest())
    raw_record, raw_write = write_raw(output, name + ".isolated.json", raw)
    gzip_record, gzip_write = write_raw(output, name + ".isolated.json.gz", compressed)
    reread, read_clock = timed(lambda: path_for(gzip_record["path"]).read_bytes())
    require(hashlib.sha256(reread).hexdigest() == digest, "isolated artifact hash mismatch")
    decoded, decompress = timed(lambda: gzip.decompress(reread))
    rebuilt, decode = timed(lambda: artifacts._decode(decoded))
    require(rebuilt == value, "isolated codec roundtrip mismatch")
    del rebuilt, reread, decoded, compressed, raw
    checkpoint(deadline)
    published, pub_clock = timed(lambda: publish(output, name + ".artifact.json.gz", value))
    restored, read_mix = timed(lambda: artifacts.read_record(output, published))
    require(restored == value, "actual artifact API roundtrip mismatch")
    return {"records": [raw_record, gzip_record, published], "isolated_components": {"encode": encode, "gzip": compress, "hash": hashing, "raw_file": raw_write, "gzip_file": gzip_write, "read": read_clock, "decompress": decompress, "decode": decode}, "actual_artifact_API_mixed": {"publish": pub_clock, "read_decode_hash": read_mix}, "component_timings_are_separate_trials_not_additive_production_cost": True}


def plan_metadata(pin, ceiling, deadline):
    require(pin["path"] == PLAN_PATH and pin["sha256"] == PLAN_SHA, "only reviewed v2 plan admitted")
    plan = read_json(pin, ceiling, deadline)
    require(plan["revision"] == 2 and plan["output_owner"] == OUTPUT and plan["log_owner"] == LOGS and plan["new_runner"] == SELF, "plan owner/revision mismatch")
    require(plan["execution_limits"] == {"workers": 1, "single_thread_worker": True, "total_wall_seconds": 900, "cleanup_reserve_seconds": 15, "new_disk_bytes_ceiling": DISK_CAP, "metadata_reserve_bytes": META_RESERVE, "memory_bytes_absolute_ceiling": MEMORY_CAP, "memory_fraction_of_launch_available": .25, "combined_parent_child_rss_private_sampling_seconds": .02, "automatic_retries": 0, "one_exclusive_claim": True, "no_parallel_scientific_runs": True}, "fixed capacity limits changed")
    candidate = read_json(plan["software_candidate_record"], ceiling, deadline)
    software = read_json(plan["software_independent_review_record"], ceiling, deadline)
    require(software["status"] == "pass_software_only" and type(software["error_count"]) is int and software["error_count"] == 0 and software["candidate_record"] == plan["software_candidate_record"], "software review absent")
    pins = candidate["code_records"] + candidate["unchanged_old_scientific_dependency_records"] + [candidate["preparation_config_record"]]
    require(len(candidate["code_records"]) == 13 and len(candidate["unchanged_old_scientific_dependency_records"]) == 71, "source inventory incomplete")
    for item in pins:
        verify_record(item, deadline)
    return plan, candidate, pins


def validate_admission(pin, plan_pin, ceiling, deadline):
    gate = read_json(pin, ceiling, deadline)
    require(gate.get("status") == "ready_for_streaming_capacity_only" and type(gate.get("error_count")) is int and gate["error_count"] == 0 and gate.get("errors") == [], "capacity admission not reviewed")
    require(gate.get("plan") == plan_pin and gate.get("production_ready") is False and gate.get("resources_approved") is False and gate.get("active_scientific_or_IO_sessions") == [] and gate.get("server_job_ids") == [], "admission scope changed")
    age = (datetime.now(timezone.utc) - datetime.fromisoformat(gate["created_at_utc"])).total_seconds()
    require(0 <= age <= 600, "quiescence admission not fresh")
    reviewed = read_json(gate["plan_review"], ceiling, deadline)
    require(gate["plan_review"]["sha256"] == PLAN_REVIEW_SHA and reviewed["status"] == "pass_design_only" and type(reviewed["error_count"]) is int and reviewed["error_count"] == 0 and reviewed["plan_record"] == plan_pin, "plan review changed")
    review = read_json(gate["code_review"], ceiling, deadline)
    require(review["status"] in ("pass", "pass_software_only") and type(review["error_count"]) is int and review["error_count"] == 0 and review["errors"] == [], "runner code review missing")
    for key, path in (("runner", SELF), ("tests", TESTS), ("reused_helper", OLD_HELPER)):
        require(review[key] == record(path_for(path), deadline), "reviewed runner/test/helper bytes changed")
    require(review["plan"] == plan_pin and gate["closed_execution_records"], "code plan or closed workload inventory missing")
    for item in gate["closed_execution_records"]:
        closed = read_json(item, ceiling, deadline)
        require(closed.get("exit_code") == 0 and type(closed.get("exit_code")) is int and (closed.get("child_confirmed_closed") is True or closed.get("terminal") is True or closed.get("closed") is True), "unclosed preceding workload")
    return gate


def setup_sources(plan, candidate, ceiling, deadline, known_inputs=None):
    """Pin selected source metadata/rows without decoding scientific row data."""
    known_inputs = [] if known_inputs is None else known_inputs
    def read_known(pin):
        if pin not in known_inputs:
            known_inputs.append(pin)
        return read_json(pin, ceiling, deadline)
    metadata = read_known(plan["fixtures"][0]["source_manifest_record"])
    identity = metadata["source_identity"]
    source_records = {Path(p["path"]).name: p for p in identity["source_artifacts"]}
    for pin in source_records.values():
        if pin not in known_inputs:
            known_inputs.append(pin)
    prepared = read_known(source_records["prepared.json.gz"])
    cells = read_known(source_records["cells_validation.json"])
    origin = read_known(source_records["input_manifest.json"])
    binding = identity["source_binding"]
    require(all(all(d.get(k) == v for k, v in binding.items()) for d in (prepared, cells)), "source metadata binding changed")
    ledger = cells["row_digests"]
    require(hashlib.sha256(json.dumps(ledger, sort_keys=True, separators=(",", ":")).encode()).hexdigest() == identity["final_row_ledger_sha256"] and len(ledger) == 3636, "accepted-v2 row ledger changed")
    require(len(prepared["rows"]) == 3636, "prepared grid incomplete")
    windows = {}
    for spec in plan["fixtures"]:
        chunk, initial, _ = spec["coordinate"]
        rows = [prepared["rows"][chunk * 101 + i] for i in range(initial - 1, initial + 3)]
        pins = []
        for i, row in zip(range(initial - 1, initial + 3), rows):
            require(row["chunk_index"] == chunk and row["total_index"] == i, "prepared source order mismatch")
            path = "outputs/joint_vaccination_transition/v2_refinement/rows/" + f'chunk_{chunk:02d}/' + row["row_id"] + ".json.gz"
            pin = record(path_for(path), deadline)
            if pin not in known_inputs:
                known_inputs.append(pin)
            require(pin["sha256"] == ledger[row["row_id"]], "accepted row bytes changed")
            pins.append(pin)
        windows[spec["stage"]] = {"chunk": chunk, "indices": list(range(initial - 1, initial + 3)), "rows": rows, "row_pins": pins, "binding": binding, "seed_row_digests": {r["row_id"]: origin["seed_row_digests"][r["row_id"]] for r in rows}, "source_metadata_records": [source_records[n] for n in ("prepared.json.gz", "cells_validation.json", "input_manifest.json")]}
    b_gate_pin = next(p for p in candidate["closed_old_science_gates"] if p["path"].endswith("/B_rounds_completion_gate.json"))
    b_gate = read_known(b_gate_pin)
    epoch = read_known(b_gate["final_B_epoch"])
    require(b_gate["complete_B_rounds_review"] is True and b_gate["error_count"] == 0 and epoch["stage"] == "B" and len(epoch["cases"]) == 29 and epoch["manifest_sha256"] == plan["fixtures"][0]["source_manifest_record"]["sha256"], "accepted B coverage inventory mismatch")
    coverages = []
    for case in epoch["cases"]:
        policy = case["policy"]
        require(len(policy) == 12 and all(type(v) in (float, int) and math.isfinite(v) for v in policy) and policy[8:] == [0.] * 4, "B source policy malformed")
        require(hashlib.sha256(struct.pack("<12d", *policy)).hexdigest() == case["policy_sha256"], "B policy bytes changed")
        coverages.append(policy[:8])
    extra = [plan["fixtures"][0]["source_manifest_record"], *source_records.values(), b_gate_pin, b_gate["final_B_epoch"]]
    return windows, coverages, extra


def phase_facts(phase, manifest, ceiling, deadline):
    kind, count = phase["kind"], phase["count"]
    if kind == "history":
        spec = next(s for s in manifest["fixtures"] if s["stage"] == phase["stage"])
        # First-parse bounds apply before original template loading, too.
        input_infos = [json_stream_info(p, ceiling // 518, deadline) for p in spec["input_records"]]
        original_bound = sum(first_parse_upper(info["decoded_bytes"], pin["bytes"]) for info, pin in zip(input_infos, spec["input_records"]))
        if original_bound + CHILD_RESERVE + margin(ceiling) > ceiling:
            raise CapacityDenied("original history preparation forecast")
        template = fixture(spec, ceiling, deadline)
        upper = 2 * occurrence_bytes(template)
        encoding_bound = sum(info["decoded_bytes"] for info in input_infos) + MiB
        extra = 8 * encoding_bound + 16 * MiB
        psutil = psutil_module()
        resident = sample(psutil, budget_pids())["combined_max_rss_private"]
        if resident + extra + margin(ceiling) > ceiling or extra + margin(ceiling) > psutil.virtual_memory().available:
            raise CapacityDenied("template encoding preparation headroom")
        length = len(artifacts.canonical_json_bytes(template))
        require(length <= encoding_bound, "template encoding exceeds pre-admitted bytes")
        return {"graph_upper": 2 * count * upper + 2 * MiB, "encoded_upper": count * (length + 1) + MiB, "original_upper": upper + 5 * length, "template_occurrence_upper": upper, "template_canonical_bytes": length, "previous_and_output_graph_multiplicity": 2 * count}
    if kind == "source":
        window = manifest["windows"][phase["stage"]]
        infos = [json_stream_info(p, ceiling // 518, deadline) for p in window["row_pins"]]
        sizes = [i["decoded_bytes"] for i in infos]
        return {"graph_upper": sum(sorted((first_parse_upper(n, p["bytes"]) for n, p in zip(sizes, window["row_pins"])), reverse=True)[:3]), "encoded_upper": max(sizes), "original_upper": 2 * occurrence_bytes(window), "source_input_infos": infos, "retained_rows": 3, "eviction": "before incoming decode"}
    if kind == "compact":
        return {"graph_upper": 3 * 1071105 + 3 * 663065 + 2 * MiB, "encoded_upper": 1, "original_upper": 0, "raw_policy_index_bytes": 1071105, "own_B_plus_kind_bytes": 663065}
    if kind == "ipc":
        return {"graph_upper": 4 * MAX_MESSAGE, "encoded_upper": MAX_MESSAGE, "original_upper": 0, "maximum_inflight": 1}
    return freeze_facts(manifest["coverages"], count)


def freeze_facts(coverages, rows):
    require(type(rows) is int and rows in (1, 3, 9) and len(coverages) == 29, "small freeze scope")
    # Fixed tiny per-cell schema; never build the target row/cardinality merely
    # to decide whether it fits. Float JSON tokens are bounded conservatively.
    require(all(len(c) == 8 and all(type(v) in (int, float) and math.isfinite(v) and 0 <= v <= 1 for v in c) for c in coverages), "source coverage shape/range")
    cell = {"budget_index": 100, "coverage8": [0.12345678901234567] * 8, "coverage_sha256": "f" * 64, "audit_kind": "synthetic_source_sample"}
    cells = rows * 101
    graph = 2 * (cells * (occurrence_bytes(cell) + 256) + rows * 4096 + 65536)
    encoded = cells * 1024 + rows * 4096 + 65536
    return {"graph_upper": graph, "encoded_upper": encoded, "original_upper": 2 * occurrence_bytes(coverages), "rows": rows, "cell_count": cells, "forecast_target_graph_constructed": False, "per_cell_encoded_upper": 1024}


def small_freeze(coverages, rows):
    require(type(rows) is int and rows in (1, 3, 9) and len(coverages) == 29, "small synthetic freeze scope")
    shaped_rows = []
    for i in range(rows):
        cells = []
        for budget in range(101):
            coverage = list(coverages[(i * 101 + budget) % 29])
            cells.append({"budget_index": budget, "coverage8": coverage, "coverage_sha256": hashlib.sha256(struct.pack("<8d", *coverage)).hexdigest(), "audit_kind": "synthetic_source_sample"})
        shaped_rows.append({"initial_index": i, "record": {"synthetic_label": "no_real_row_record"}, "cells": cells})
    return {"kind": "synthetic_parent_freeze_codec", "capacity_only": True, "scientifically_valid_freeze": False, "not_real_coordinates": True, "sampled_rows": rows, "shape_payload": {"schema_version": "1.0", "kind": "SYNTHETIC_NOT_A_B_FREEZE", "manifest_sha256": None, "stage": "synthetic_only", "chunks": [{"chunk_index": 0, "audit": {"synthetic_label": "no_scientific_audit"}, "rows": shaped_rows}]}, "source_policy_count": 29, "formal_freeze_validation_executed": False}


def validate_task(pin, ceiling, deadline):
    task = read_json(pin, ceiling, deadline)
    require(type(task["phase"]["index"]) is int and 0 <= task["phase"]["index"] < 18 and type(task["phase"]["count"]) is int, "phase coordinates must be explicit integers")
    require(pin["path"] == LOGS + "/" + task["phase"]["name"] + ".task.json", "foreign task owner")
    require(task["manifest"]["path"] == LOGS + "/manifest.json", "foreign manifest")
    manifest = read_json(task["manifest"], ceiling, deadline)
    require(manifest["capacity_only"] is True and manifest["production_ready"] is False and manifest["schedule"] == schedule(), "manifest capacity scope changed")
    require(manifest["resources_approved"] is False, "capacity cannot approve resources")
    require(type(manifest["launch_available"]) is int and manifest["launch_available"] > 0 and type(ceiling) is int and ceiling > 0, "finite launch memory required")
    require(task["phase"] == schedule()[task["phase"]["index"]] and task["ceiling"] == manifest["ceiling"] == min(MEMORY_CAP, manifest["launch_available"] // 4) and task["ceiling"] == ceiling, "task schedule/ceiling mismatch")
    require(manifest["plan"]["path"] == PLAN_PATH and manifest["plan"]["sha256"] == PLAN_SHA and task["forecast"]["supported"] is True, "task plan/forecast not admitted")
    decision = task["forecast"]
    rebuilt = forecast(task["phase"], decision["representation"], decision["components"]["parent_observed"], decision["observed_available"], ceiling, decision["disk_current"], decision["disk_observed_free"])
    require(decision == rebuilt, "task forecast arithmetic changed")
    require(task["forecast_record"]["path"] == LOGS + "/" + task["phase"]["name"] + ".forecast.json", "foreign decision record")
    saved_decision = read_json(task["forecast_record"], ceiling, deadline)
    require(saved_decision["phase"] == task["phase"] and saved_decision["forecast"] == decision, "task differs from saved decision")
    require(manifest["claim"]["path"] == LOGS + "/claim.json", "foreign claim")
    claim = read_json(manifest["claim"], ceiling, deadline)
    require(claim["kind"] == "exclusive_streaming_capacity_claim" and claim["plan"] == manifest["plan"] and claim["admission"] == manifest["admission"] and claim["retry_count"] == 0, "claim differs from manifest")
    actual_parent = multiprocessing.parent_process()
    require(type(claim["pid"]) is int and claim["pid"] == (actual_parent.pid if actual_parent else os.getpid()), "claim parent PID differs from actual spawned parent")
    verify_record(manifest["admission"], deadline)
    plan = read_json(manifest["plan"], ceiling, deadline)
    require(manifest["fixtures"] == plan["fixtures"] and manifest["limits"] == plan["execution_limits"], "manifest fixtures/limits differ from reviewed plan")
    candidate = read_json(plan["software_candidate_record"], ceiling, deadline)
    require(manifest["code_records"][:-3] == candidate["code_records"] and len(manifest["code_records"]) == 16, "exact13+3 code inventory required")
    for code in manifest["code_records"]:
        verify_record(code, deadline)
    require(manifest["code_records"][-3:] == [record(path_for(p), deadline) for p in (SELF, TESTS, OLD_HELPER)], "code inventory changed")
    return task, manifest


def source_measure(window):
    from experiments.sequential_vaccination_transition.streamed_grid import SourceRows
    if sample(psutil_module(), [os.getpid()])["combined_max_rss_private"] > CHILD_RESERVE:
        raise CapacityDenied("source imports/preparation exceeded reserved child baseline")
    source = SimpleNamespace(rows={(r["chunk_index"], r["total_index"]): r for r in window["rows"]}, row_digests={r["row_id"]: p["sha256"] for r, p in zip(window["rows"], window["row_pins"])}, identity={"source_binding": window["binding"]}, manifest={"seed_row_digests": window["seed_row_digests"]})
    cache = SourceRows(source, window["chunk"], 101)
    observations = []
    for index in window["indices"]:
        row, clocks = timed(lambda: cache[index])
        observations.append({"index": index, "retained_cache_count": len(cache._rows), "decoded_row_occurrence_bytes": occurrence_bytes(row), "hash_decode_validation_mixed": clocks})
        del row  # Avoid caller retaining an evicted row on the next access.
    require(len(cache._rows) == 3, "source window did not retain exactly three")
    cache.clear()
    return {"accesses": observations, "actual_frozen_SourceRows_used": True, "model_context_or_solver_executed": False}


def compact_measure():
    import numpy as np
    from experiments.sequential_vaccination_transition.streamed_grid import readonly_array
    if sample(psutil_module(), [os.getpid()])["combined_max_rss_private"] > CHILD_RESERVE:
        raise CapacityDenied("array imports exceeded reserved child baseline")
    def build():
        previous = [np.zeros((101, 101, 12), dtype="<f8"), np.zeros((101, 101), dtype="?"), np.zeros((101, 101), dtype="<f8")]
        builder = [v.copy() for v in previous]
        immutable = [readonly_array(v, v.dtype) for v in builder]
        own_B = [np.zeros((101, 101, 8), dtype="<f8"), np.zeros((101, 101), dtype="?")]
        own_B_copy = [readonly_array(v, v.dtype) for v in own_B]
        return {"previous_payload_bytes": sum(v.nbytes for v in previous), "builder_payload_bytes": sum(v.nbytes for v in builder), "immutable_payload_bytes": sum(v.nbytes for v in immutable), "own_B_kind_payload_bytes": sum(v.nbytes for v in own_B), "own_B_immutable_bytes": sum(v.nbytes for v in own_B_copy), "authenticated_handle_created": False}
    result, clocks = timed(build)
    gc.collect()
    return {**result, "allocation_copy_release_mixed": clocks}


def ready(connection, timeout=0):
    return bool(select.select([connection], [], [], timeout)[0])


def socket_wait(connection, writing, deadline, observer=None):
    checkpoint(deadline)
    if observer is not None:
        observer()
    delay = min(POLL, max(0., deadline - time.monotonic()))
    readers, writers, _ = select.select([] if writing else [connection], [connection] if writing else [], [], delay)
    return bool(writers if writing else readers)


def send(connection, value, deadline, observer=None):
    raw = pickle.dumps(value, protocol=5)
    require(len(raw) + 4 <= MAX_MESSAGE, "descriptor IPC payload too large")
    frame, offset = struct.pack("!I", len(raw)) + raw, 0
    while offset < len(frame):
        if not socket_wait(connection, True, deadline, observer):
            continue
        try:
            sent = connection.send(memoryview(frame)[offset:])
        except BlockingIOError:
            continue
        if not sent:
            raise EOFError("descriptor socket closed during write")
        offset += sent
    return len(raw)


def receive(connection, deadline, observer=None):
    def exact(length):
        result = bytearray()
        while len(result) < length:
            if not socket_wait(connection, False, deadline, observer):
                continue
            try:
                part = connection.recv(length - len(result))
            except BlockingIOError:
                continue
            if not part:
                raise EOFError("descriptor socket closed during frame")
            result.extend(part)
        return bytes(result)
    length = struct.unpack("!I", exact(4))[0]
    require(0 < length <= MAX_MESSAGE - 4, "invalid descriptor frame length")
    raw = exact(length)
    return pickle.loads(raw), len(raw)


def child_main(task_pin, ceiling, deadline, connection, stop):
    connection.setblocking(False)
    started, cpu = time.perf_counter(), time.process_time()
    task = payload_admission = None
    try:
        baseline = sample(psutil_module(), [os.getpid()])["combined_max_rss_private"]
        if baseline > CHILD_RESERVE:
            raise CapacityDenied("child interpreter baseline exceeds admitted reserve")
        send(connection, {"type": "baseline", "bytes": baseline}, deadline)
        task, manifest = validate_task(task_pin, ceiling, deadline)
        phase = task["phase"]
        facts, preparation = timed(lambda: phase_facts(phase, manifest, ceiling, deadline))
        require(facts == task["forecast"]["representation"], "worker facts differ from admitted representation")
        payload_admission = prepayload_admission(phase, facts, ceiling)
        if not payload_admission["supported"]:
            raise CapacityDenied("fresh child prepayload admission denied")
        if stop.is_set(): raise TimeoutError("owned cooperative stop")
        output, logs = owners()
        if phase["kind"] == "compact":
            measured = compact_measure()
        elif phase["kind"] == "source":
            measured = source_measure(manifest["windows"][phase["stage"]])
        elif phase["kind"] == "ipc":
            messages = []
            for index in range(phase["count"]):
                request, length = receive(connection, deadline)
                require(request == {"type": "descriptor", "index": index, "record": task_pin}, "IPC sequence/pin changed")
                messages.append({"index": index, "request_pickle_bytes": length, "reply_pickle_bytes": send(connection, {"type": "descriptor_ack", "index": index, "sha256": task_pin["sha256"]}, deadline)})
            measured = {"messages": messages, "maximum_inflight": 1, "contains_history_or_compact_array_payload": False}
        else:
            if phase["kind"] == "history":
                spec = next(s for s in manifest["fixtures"] if s["stage"] == phase["stage"])
                template = fixture(spec, ceiling, deadline)
                encoded = artifacts.canonical_json_bytes(template)
                # Fresh JSON parses duplicate mutable subobjects and do not use
                # deepcopy's memo to preserve aliases among row slots.
                previous, clone_previous = timed(lambda: [artifacts._decode(encoded) for _ in range(phase["count"])])
                current, clone_output = timed(lambda: [artifacts._decode(encoded) for _ in range(phase["count"])])
                value = {"kind": "synthetic_history_row", "capacity_only": True, "scientifically_valid_cells": False, "slots": phase["count"], "output_row": current}
                measured = codec_measure(value, output, phase["name"], deadline, facts["encoded_upper"])
                measured.update({"independent_previous_and_output_rows": True, "previous_row_slots": len(previous), "clone_previous": clone_previous, "clone_output": clone_output})
            else:
                value = small_freeze(manifest["coverages"], phase["count"])
                measured = codec_measure(value, output, phase["name"], deadline, facts["encoded_upper"])
        for item in manifest["input_records"] + manifest["code_records"]:
            verify_record(item, deadline)
        value = {"task": task_pin, "status": "measured", "baseline_bytes": baseline, "preparation_mixed": preparation, "prepayload_admission": payload_admission, "measurement": measured, "cpu_seconds": time.process_time() - cpu, "wall_seconds": time.perf_counter() - started, "capacity_only": True}
    except BaseException as exc:
        value = {"task": task_pin, "status": "resource_denied" if isinstance(exc, CapacityDenied) else "timeout" if isinstance(exc, TimeoutError) else "failed", "error": diagnostic({"type": type(exc).__name__, "message": str(exc)}), "prepayload_admission": payload_admission, "cpu_seconds": time.process_time() - cpu, "wall_seconds": time.perf_counter() - started, "capacity_only": True}
    try:
        _, logs = owners()
        name = task["phase"]["name"] if task else Path(task_pin["path"]).name.removesuffix(".task.json")
        receipt = publish(logs, name + ".worker.json", value)
        send(connection, {"type": "complete", "record": receipt, "status": value["status"]}, max(deadline, time.monotonic() + 1))
    finally:
        connection.close()


def close_owned(process, connection, stop, deadline):
    stop.set()
    actions, error = [], None
    pid, exit_code, reaped, handle_closed = process.pid, None, False, False
    try:
        if pid is not None:
            for action, seconds in (("cooperative_join", 2), ("terminate", 5), ("kill", 5)):
                if action != "cooperative_join" and not process.is_alive(): break
                if action == "terminate": process.terminate()
                if action == "kill": process.kill()
                wait = min(seconds, max(0., deadline - time.monotonic()))
                process.join(timeout=wait)  # Also reap a child already dead.
                actions.append({"action": action, "wait_allowance": wait})
            reaped = not process.is_alive()
            exit_code = process.exitcode
        else:
            reaped = True  # start failed before assigning any owned PID.
        if reaped:
            process.close()
            handle_closed = True
    except BaseException as exc:
        error = diagnostic({"type": type(exc).__name__, "message": str(exc)})
    finally:
        connection.close()
    closed = reaped and handle_closed
    return {"owned_pid": pid, "child_not_created": pid is None, "exit_code": exit_code, "child_confirmed_closed": closed, "process_handle_closed": handle_closed, "IPC_endpoint_closed": True, "receiver_thread_used": False, "unresolved_owned_process": None if closed else pid, "closure_error": error, "closure_actions": actions}


def supervise(task_pin, task, deadline):
    psutil = psutil_module()
    context = multiprocessing.get_context("spawn")
    parent, child = socket.socketpair()
    parent.setblocking(False)
    child.setblocking(False)
    stop = context.Event()
    worker_deadline = deadline - CLEANUP
    process = context.Process(target=child_main, args=(task_pin, task["ceiling"], worker_deadline, child, stop), name="streaming-capacity-only")
    started, cpu = time.perf_counter(), time.process_time()
    reason = complete = None
    peak = samples = child_samples = 0
    combined_peaks = {"rss": None, "private": None}
    individual_peaks = {}
    last_child_cpu = None
    ipc_index, ipc_pending, ipc_records = 0, False, []
    def observe():
        nonlocal peak, samples, child_samples, last_child_cpu
        pids = [os.getpid(), process.pid] if process.is_alive() else [os.getpid()]
        current = sample(psutil, pids)
        samples += 1
        peak = max(peak, current["combined_max_rss_private"])
        for key in combined_peaks:
            combined_peaks[key] = max(combined_peaks[key] or 0, sum(p[key] for p in current["processes"]))
        for process_sample in current["processes"]:
            name = "parent" if process_sample["pid"] == os.getpid() else "owned_child"
            previous = individual_peaks.setdefault(name, {"rss": 0, "private": 0})
            for key in previous:
                previous[key] = max(previous[key], process_sample[key])
        child_samples += sum(p["pid"] == process.pid for p in current["processes"])
        if process.is_alive():
            try:
                usage = psutil.Process(process.pid).cpu_times()
                last_child_cpu = usage.user + usage.system
            except psutil.NoSuchProcess:
                pass
        if peak > task["ceiling"]: raise CapacityDenied("sampled parent+child memory cap")
        if disk_bytes(owners()) + META_RESERVE > DISK_CAP: raise CapacityDenied("sampled disk ledger cap")
        if psutil.disk_usage(str(owners()[0])).free < META_RESERVE: raise CapacityDenied("disk space unavailable")
    try:
        process.start()
        child.close()
        while process.is_alive() or ready(parent):
            observe()
            checkpoint(worker_deadline)
            if ready(parent, POLL):
                msg, size = receive(parent, worker_deadline, observe)
                if msg["type"] == "baseline":
                    require(type(msg["bytes"]) is int and 0 < msg["bytes"] <= CHILD_RESERVE, "child baseline invalid")
                    if task["phase"]["kind"] == "ipc":
                        n = send(parent, {"type": "descriptor", "index": 0, "record": task_pin}, worker_deadline, observe)
                        ipc_pending = True
                        ipc_records.append({"index": 0, "request_pickle_bytes": n})
                elif msg["type"] == "descriptor_ack":
                    require(ipc_pending and msg == {"type": "descriptor_ack", "index": ipc_index, "sha256": task_pin["sha256"]}, "IPC reply/order changed")
                    ipc_records[-1]["reply_pickle_bytes"] = size
                    ipc_pending = False
                    ipc_index += 1
                    if ipc_index < task["phase"]["count"]:
                        n = send(parent, {"type": "descriptor", "index": ipc_index, "record": task_pin}, worker_deadline, observe)
                        ipc_records.append({"index": ipc_index, "request_pickle_bytes": n})
                        ipc_pending = True
                elif msg["type"] == "complete":
                    require(not ipc_pending, "worker completed with unfinished IPC")
                    complete = msg
                    break
                else:
                    raise ValueError("unknown worker IPC message")
    except BaseException as exc:
        reason = diagnostic({"type": type(exc).__name__, "message": str(exc)})
    finally:
        child.close()
        closure = close_owned(process, parent, stop, deadline)
    logs = owners()[1]
    saved_path = logs / (task["phase"]["name"] + ".worker.json")
    saved_record, saved, receipt_error = None, None, None
    try:
        saved_record = record(saved_path, deadline) if saved_path.exists() else None
        saved = read_json(saved_record, task["ceiling"], deadline) if saved_record else None
    except BaseException as exc:
        receipt_error = diagnostic({"type": type(exc).__name__, "message": str(exc), "owned_worker_path": saved_path.relative_to(ROOT).as_posix()})
        reason = reason or receipt_error
    if complete and complete.get("record") != saved_record:
        reason = reason or {"type": "ProtocolError", "message": "worker receipt/published bytes differ"}
    if saved and saved.get("task") != task_pin:
        reason = reason or {"type": "ProtocolError", "message": "saved worker task mismatch"}
    measured = reason is None and closure["child_confirmed_closed"] and closure["exit_code"] == 0 and saved is not None and saved["status"] == "measured" and complete is not None and child_samples > 0
    return {"task": task_pin, "status": "measured" if measured else "stopped", "stop_reason": reason or (None if measured else {"type": "IncompleteMeasurement", "message": saved["status"] if saved else "missing worker receipt/child sample"}), **closure, "worker_record": saved_record, "worker_receipt_error": receipt_error, "worker_cpu_seconds": saved.get("cpu_seconds") if saved else None, "worker_cpu_scope": "process CPU before worker receipt serialization/publication; final process CPU unknown", "final_process_CPU_seconds": None, "last_sampled_child_cpu_lower_bound": last_child_cpu, "parent_cpu_seconds_including_monitor_and_IPC": time.process_time() - cpu, "wall_seconds": time.perf_counter() - started, "sampled_peak_combined_max_RSS_private": peak if samples else None, "sampled_combined_peaks": combined_peaks, "sampled_individual_peaks": individual_peaks, "sample_count": samples, "child_memory_samples": child_samples, "maximum_IPC_inflight": 1 if ipc_records else 0, "IPC_records": ipc_records, "poll_interval_seconds": POLL, "OS_peak_measured": False, "retry_count": 0, "disk_bytes_including_temporaries": disk_bytes(owners())}


def run(plan_pin, admission_pin, deadline=None, started=None):
    started = time.perf_counter() if started is None else started
    deadline = time.monotonic() + WALL if deadline is None else deadline
    cpu = time.process_time()
    psutil = psutil_module()
    launch_available = int(psutil.virtual_memory().available)
    ceiling = min(MEMORY_CAP, launch_available // 4)
    plan, candidate, source_pins = plan_metadata(plan_pin, ceiling, deadline - CLEANUP)
    gate = validate_admission(admission_pin, plan_pin, ceiling, deadline - CLEANUP)
    output, logs = owners()
    require(not output.exists() and not logs.exists(), "exclusive capacity owner already exists; no retry")
    output.mkdir(parents=True, exist_ok=False)
    logs.mkdir(parents=True, exist_ok=False)
    claim = publish(logs, "claim.json", {"kind": "exclusive_streaming_capacity_claim", "plan": plan_pin, "admission": admission_pin, "pid": os.getpid(), "retry_count": 0})
    executions, stopped, manifest_pin = [], None, None
    # Record known inputs before setup can fail; setup appends newly discovered
    # pinned metadata before reading it. Failure cannot erase this inventory.
    inputs = source_pins + [p for p in (plan_pin, admission_pin, plan.get("software_candidate_record"), plan.get("software_independent_review_record")) if p] + [p for s in plan["fixtures"] for p in [s["source_manifest_record"], *s["input_records"]]]
    code = list(candidate["code_records"])
    unchanged, unavailable_after = [], []
    try:
        code.extend(record(path_for(p), deadline) for p in (SELF, TESTS, OLD_HELPER))
        windows, coverages, extras = setup_sources(plan, candidate, ceiling, deadline - CLEANUP, inputs)
        inputs += extras + [p for w in windows.values() for p in w["row_pins"]]
        inputs = list({p["path"]: p for p in inputs}.values())
        for pin in inputs + code:
            verify_record(pin, deadline - CLEANUP)
        manifest = {"kind": "streaming_capacity_manifest", "capacity_only": True, "production_ready": False, "resources_approved": False, "plan": plan_pin, "admission": admission_pin, "claim": claim, "fixtures": plan["fixtures"], "windows": windows, "coverages": coverages, "input_records": inputs, "code_records": code, "schedule": schedule(), "ceiling": ceiling, "launch_available": launch_available, "limits": plan["execution_limits"]}
        manifest_pin = publish(logs, "manifest.json", manifest)
        for phase in schedule():
            checkpoint(deadline - CLEANUP)
            facts, prep = timed(lambda: phase_facts(phase, manifest, ceiling, deadline - CLEANUP))
            parent_sample = sample(psutil, [os.getpid()])
            decision = forecast(phase, facts, parent_sample["combined_max_rss_private"], int(psutil.virtual_memory().available), ceiling, disk_bytes((output, logs)), int(psutil.disk_usage(str(output)).free))
            decision_pin = publish(logs, phase["name"] + ".forecast.json", {"phase": phase, "forecast": decision, "preparation_mixed": prep, "parent_memory": parent_sample})
            if not decision["supported"]:
                stopped = {"phase": phase, "status": "resource_denied", "forecast": decision_pin}
                break
            task = {"phase": phase, "manifest": manifest_pin, "ceiling": ceiling, "forecast": decision, "forecast_record": decision_pin}
            task_pin = publish(logs, phase["name"] + ".task.json", task)
            result = supervise(task_pin, task, deadline)
            pin = publish(logs, phase["name"] + ".execution.json", result)
            executions.append({"phase": phase, "record": pin, "status": result["status"]})
            if result["status"] != "measured":
                stopped = {"phase": phase, "status": result["status"], "execution": pin}
                break
    except BaseException as exc:
        stopped = {"status": "resource_denied" if isinstance(exc, CapacityDenied) else "timeout" if isinstance(exc, TimeoutError) else "failed", "error": diagnostic({"type": type(exc).__name__, "message": str(exc)}), "phase": locals().get("phase")}
    # A failure never becomes a blanket claim of unchanged sources. Keep a
    # per-record checked/unknown distinction if the common deadline is spent.
    for pin in inputs + code:
        try:
            verify_record(pin, deadline)
            unchanged.append(pin)
        except BaseException as exc:
            unavailable_after.append({"record": pin, "error": diagnostic({"type": type(exc).__name__, "message": str(exc)})})
            stopped = stopped or {"status": "failed", "phase": None, "error": {"type": "FinalInputCheckFailed", "message": str(exc)}}
    attempted = {e["phase"]["name"] for e in executions}
    if stopped and stopped.get("phase"):
        attempted.add(stopped["phase"]["name"])
    value = {"kind": "streaming_capacity_result", "status": "measured_components" if stopped is None else "capacity_limited" if stopped["status"] == "resource_denied" else "stopped", "manifest": manifest_pin, "claim": claim, "executions": executions, "stopped": stopped, "not_attempted": [p for p in schedule() if p["name"] not in attempted], "source_and_code_checked_unchanged": unchanged, "source_and_code_aftercheck_unavailable": unavailable_after, "parent_total_cpu_seconds": time.process_time() - cpu, "total_wall_seconds": time.perf_counter() - started, "ceiling": ceiling, "actual_owner_disk_bytes": disk_bytes((output, logs)), "capacity_only": True, "science_executed": False, "resources_approved": False, "production_ready": False, "full_stage_measured": False, "OS_peak_measured": False, "source_history_sample_is_not_future_solver_upper_bound": True, "limitations": ["Synthetic repeated fixtures may compress unusually well; no compression-ratio extrapolation.", "Sampled combined process memory can miss between-sample peaks.", "Component measurements do not cover solver/context/cache/rescue/remote parallel IO.", "Codec isolated trials and artifact API mixed clocks overlap by design and are not additive production estimates.", "Full36 freeze and candidate cardinality bounds require a separately reviewed arithmetic analysis; not measured here."]}
    return publish(logs, "capacity_result.json", value)


def main(argv=None):
    started, deadline = time.perf_counter(), time.monotonic() + WALL
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plan", default=PLAN_PATH)
    parser.add_argument("--plan-sha256", default=PLAN_SHA)
    parser.add_argument("--measure", action="store_true")
    parser.add_argument("--admission")
    parser.add_argument("--admission-sha256")
    args = parser.parse_args(argv)
    require(args.plan == PLAN_PATH, "only fixed reviewed plan path is supported")
    plan_pin = record(path_for(args.plan), deadline)
    require(plan_pin["sha256"] == args.plan_sha256, "plan CLI digest mismatch")
    if args.measure:
        require(args.admission and args.admission_sha256, "measure requires independent admission")
        pin = record(path_for(args.admission), deadline)
        require(pin["sha256"] == args.admission_sha256, "admission CLI digest mismatch")
        print(json.dumps(run(plan_pin, pin, deadline, started), indent=2))
    else:
        psutil = psutil_module()
        ceiling = min(MEMORY_CAP, int(psutil.virtual_memory().available) // 4)
        plan, _, _ = plan_metadata(plan_pin, ceiling, deadline)
        print(json.dumps({"status": "metadata_preflight_only", "plan": plan_pin, "schedule": schedule(), "measurement_started": False, "owner_created": False, "resources_approved": False}, indent=2))


if __name__ == "__main__":
    main()
