"""Bounded synthetic history capacity measurements, never scientific execution.

Default mode prints the fixed fixture plan and checks psutil availability only.
--measure requires new output/log owners and a fresh, pinned quiescence gate.
Each supported load uses one fresh spawned process; no load is retried. Repeated
payloads are synthetic resource fixtures, not cells, epochs or B-freeze records.
"""
from __future__ import annotations

import os
for _name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_name] = "1"
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"

import argparse
import copy
from datetime import datetime, timezone
import gc
import gzip
import hashlib
import json
import multiprocessing
from pathlib import Path
import pickle
import sys
import threading
import time
import traceback

from experiments.sequential_vaccination_transition import artifacts

ROOT = Path(__file__).resolve().parents[2]
OUTPUT_PREFIX = "exploration_pipeline/outputs/sequential_vaccination_transition_preparation/v1"
LOG_PREFIX = "exploration_pipeline/logs/sequential_vaccination_transition_preparation/v1"
WALL_LIMIT = 900.0
CLEANUP_RESERVE_SECONDS = 15.0
DISK_LIMIT = 512 * 1024 ** 2
METADATA_RESERVE = 8 * 1024 ** 2
MAX_MEMORY = 4 * 1024 ** 3
LOADS = (1, 101, 404, 1616, 10201)
BASE = "exploration_pipeline/outputs/sequential_vaccination_transition_preparation/v1/"
FIXTURES = {
    "B_initial": {"coordinate": [9, 64, 20], "stage": "B", "records": [
        {"role": "initial", "path": BASE + "cross_regime_calibration/K09_I064_B020/B_search.json", "sha256": "c2df26084697c042e903a27e32b1119865053c68e646b492915d43a081b5939b"}]},
    "C_initial": {"coordinate": [18, 74, 15], "stage": "C", "records": [
        {"role": "initial", "path": BASE + "cross_regime_calibration/K18_I074_B015/C_search.json", "sha256": "54eaea80147b6b22cd6c2e215bfc37741fd76d5f4cd13eb7aecc3aa113c24b01"}]},
    "C_patch_history": {"coordinate": [12, 75, 26], "stage": "C", "records": [
        {"role": "initial", "path": BASE + "no_a_c_9cells/I075_B026/search.json", "sha256": "8a62ae1b519f20e2f63438308130d44a1123478f082539401722b59cc2487e5b"},
        {"role": "propagation_0", "path": BASE + "patch_rounds_9cells/I075_B026/propagation_0.json", "sha256": "85c66c4b9eb8b65ed94c8f0f03bee52e4c5e2e867b7890bf248b22cd33254706"},
        {"role": "propagation_1", "path": BASE + "patch_rounds_9cells/I075_B026/propagation_1.json", "sha256": "fd2c18c4c9a3f9d306cff1a07420048f3167577aa43e1802c4fd6cc846b6dce5"},
        {"role": "polish_0", "path": BASE + "patch_rounds_9cells/I075_B026/polish_0.json", "sha256": "8b3255763257e11d0a616c194e393a9f69c90a6d70a1217f61b439294fa534f9"},
        {"role": "audit_final", "path": BASE + "patch_rounds_9cells/I075_B026/audit_final.json", "sha256": "609b4a018f4f035a0e78d03008b36ab4908b3429fd950a54b648a1afa4719c34"}]},
}
CODE_PATHS = ("exploration_pipeline/prototypes/sequential_vaccination_transition_capacity.py", "experiments/sequential_vaccination_transition/artifacts.py", "experiments/sequential_vaccination_transition/configuration.py")


def psutil_module():
    try:
        import psutil
    except ImportError as exc:
        raise RuntimeError("psutil is required; no package installation is permitted") from exc
    return psutil


def require(condition, message):
    if not condition:
        raise ValueError(message)


def file_record(path):
    path = Path(path).resolve()
    require(path.is_relative_to(ROOT.resolve()), "path outside repository")
    data = path.read_bytes()
    return {"path": path.relative_to(ROOT.resolve()).as_posix(), "sha256": hashlib.sha256(data).hexdigest(), "bytes": len(data)}


def read_pin(record):
    path = ROOT / record["path"]
    actual = file_record(path)
    require(actual["sha256"] == record["sha256"] and ("bytes" not in record or actual["bytes"] == record["bytes"]), "immutable input changed")
    return json.loads(path.read_bytes())


def owners(output):
    # Inspect the caller's original path before resolution; resolving first
    # would erase an in-repository symlink/junction alias to a fresh owner.
    output = artifacts._repo_path(output)
    prefix = (ROOT / OUTPUT_PREFIX).resolve()
    require(output.parent == prefix and output.name.startswith("history_capacity_"), "new history_capacity_ owner directly under preparation/v1 required")
    logs = artifacts._repo_path(ROOT / LOG_PREFIX / output.name)
    for path in (output, logs):
        artifacts.artifact_root(path, allow_exploration=True)
    return output, logs


def read_fixture(name):
    spec = FIXTURES[name]
    payloads, records = [], []
    for record in spec["records"]:
        original = read_pin(record)
        numerical = original if record["role"] == "initial" else original["numerical"]
        coordinate = numerical["source_coordinates"]
        require([coordinate[k] for k in ("chunk_index", "initial_index", "budget_index")] == spec["coordinate"] and numerical["stage"] == spec["stage"], "fixture case/stage identity differs")
        require(numerical["status"] in ("valid", "valid_with_warnings") and numerical["error_count"] == 0 and numerical["errors"] == [] and numerical["numerical_evaluation_failure_count"] == 0, "fixture has failed hard gates")
        if record["role"] != "initial":
            require(original["phase"] == record["role"] and original["case_name"] == f'I{spec["coordinate"][1]:03d}_B{spec["coordinate"][2]:03d}', "fixture envelope role differs")
        if spec["stage"] == "B":
            require(numerical["policy"]["screening4"] == [0, 0, 0, 0], "B fixture contains downstream policy")
        records.append({"role": record["role"], **file_record(ROOT / record["path"])})
        payloads.append({"source_role": record["role"], "original_saved_payload": original})
    return {"specimen": name, "original_records": records, "original_payloads": payloads}


def graph_bytes(value):
    """Resident Python graph estimate, deduplicating only actual shared objects."""
    seen, pending, total = set(), [value], 0
    while pending:
        item = pending.pop()
        if id(item) in seen:
            continue
        seen.add(id(item))
        total += sys.getsizeof(item)
        if isinstance(item, dict):
            pending.extend(item.keys())
            pending.extend(item.values())
        elif isinstance(item, (list, tuple)):
            pending.extend(item)
    return total


def schedule():
    return [{"specimen": name, "history_copies": count, "row_equivalents": count / 101} for count in LOADS for name in FIXTURES]


def disk_bytes(paths):
    return sum(path.stat().st_size for owner in paths if owner.exists() for path in owner.rglob("*") if path.is_file())


def memory_snapshot(psutil, pids):
    rss = private = 0
    processes = []
    for pid in pids:
        try:
            process = psutil.Process(pid)
            info = process.memory_info()
            full = process.memory_full_info()
            value = getattr(info, "private", None)
            if value is None:
                value = getattr(full, "uss", None)
            require(value is not None, "private memory measurement unavailable")
            record = {"pid": pid, "rss": int(info.rss), "private": int(value)}
            if hasattr(info, "peak_wset"):
                record["process_lifetime_peak_RSS"] = int(info.peak_wset)
            rss += record["rss"]
            private += record["private"]
            processes.append(record)
        except psutil.NoSuchProcess:
            if pid == os.getpid():
                raise
    require(processes, "process memory measurements unavailable")
    return {"rss": rss, "private": private, "processes": processes}


def estimate_load(template, count, baseline_memory, disk_used, disk_free, memory_ceiling):
    require(type(count) is int and count > 0, "positive copy count required")
    encoded = len(artifacts.canonical_json_bytes(template))
    # Independent JSON decoding builds each graph. Leave headroom for decoded
    # graphs, deepcopy, artifact API temporaries, pickle transfer and parent decode.
    graph = graph_bytes(template)
    encoded_total = count * (encoded + 2) + 65536
    memory_upper = baseline_memory + 64 * 1024 ** 2 + 6 * count * graph + 12 * encoded_total
    # Two actual gzip artifacts; budget by incompressible upper bound, not the
    # artificially favorable compression ratio of repeated identical histories.
    disk_upper = 2 * (encoded_total + encoded_total // 50 + 4096)
    reasons = []
    if memory_upper > memory_ceiling:
        reasons.append("conservative_transient_memory_ceiling")
    if disk_used + disk_upper + METADATA_RESERVE > DISK_LIMIT:
        reasons.append("aggregate_new_disk_ceiling")
    if disk_free < disk_upper + METADATA_RESERVE:
        reasons.append("insufficient_free_disk")
    return {"supported": not reasons, "reasons": reasons, "template_graph_bytes": graph, "template_canonical_bytes": encoded,
            "estimated_encoded_bytes": encoded_total, "conservative_peak_combined_memory_bytes": memory_upper, "conservative_new_disk_bytes": disk_upper,
            "assumption": "6 decoded-graph equivalents plus12 serialized-byte equivalents; not a measured full-grid bound"}


def fixture(template, count):
    encoded = artifacts.canonical_json_bytes(template)
    # Do not use [template] * count or deepcopy of that list: those retain aliases.
    copies = [json.loads(encoded) for _ in range(count)]
    return {"kind": "synthetic_history_capacity_fixture", "capacity_only": True, "scientifically_valid_cells": False,
            "specimen": template["specimen"], "history_copies": count, "row_equivalents": count / 101,
            "source_records": template["original_records"], "independently_decoded_copies": copies}


def timed(function):
    wall, cpu = time.perf_counter(), time.process_time()
    value = function()
    return value, {"wall_seconds": time.perf_counter() - wall, "cpu_seconds": time.process_time() - cpu}


def write_bytes(path, value):
    path = artifacts._destination(path.parent, path.name)
    with path.open("xb") as stream:
        stream.write(value)
        stream.flush()
        os.fsync(stream.fileno())
    return file_record(path)


def check_disk_before_write(output, logs, new_bytes, psutil):
    require(disk_bytes((output, logs)) + new_bytes + METADATA_RESERVE <= DISK_LIMIT, "disk reserve exhausted")
    require(psutil.disk_usage(str(output)).free >= new_bytes + METADATA_RESERVE, "free disk reserve exhausted")


def validate_task(task_record):
    task = read_pin(task_record)
    output, logs = owners(ROOT / task["output"])
    require(task_record["path"] == (logs / (task["load_id"] + ".task.json")).relative_to(ROOT).as_posix(), "task path differs from owned load")
    require(task["manifest"]["path"] == (logs / "manifest.json").relative_to(ROOT).as_posix(), "foreign capacity manifest")
    manifest = read_pin(task["manifest"])
    require(manifest["kind"] == "synthetic_history_capacity_manifest" and manifest["capacity_only"] is True and manifest["production_ready"] is False and manifest["full_grid_acceptance"] is False, "capacity scope changed")
    require(manifest["output"] == task["output"] and manifest["log_root"] == logs.relative_to(ROOT).as_posix(), "capacity manifest owner changed")
    require(manifest["fixtures"] == FIXTURES and manifest["schedule"] == schedule(), "fixed fixture schedule changed")
    expected_code = [file_record(ROOT / path) for path in CODE_PATHS]
    require(manifest["code_records"] == expected_code and task["code_records"] == expected_code, "capacity code inventory changed")
    require(type(manifest["launch_available_memory_bytes"]) is int and manifest["launch_available_memory_bytes"] > 0, "launch memory unavailable")
    ceiling = min(MAX_MEMORY, manifest["launch_available_memory_bytes"] // 4)
    require(manifest["combined_RSS_and_private_ceiling_bytes"] == ceiling and task["memory_ceiling"] == ceiling, "memory ceiling changed")
    require(manifest["wall_limit_seconds"] == WALL_LIMIT and manifest["cleanup_reserve_seconds"] == CLEANUP_RESERVE_SECONDS and manifest["aggregate_new_disk_limit_bytes"] == DISK_LIMIT and manifest["metadata_reserve_bytes"] == METADATA_RESERVE, "capacity bounds changed")
    require(manifest["workers"] == 1 and manifest["no_retry"] is True and manifest["uses_grid_compute_or_read_grid"] is False and task["capacity_only"] is True, "capacity execution scope changed")
    index = task["schedule_index"]
    require(type(index) is int and 0 <= index < len(manifest["schedule"]), "invalid schedule index")
    item = manifest["schedule"][index]
    require(all(task[k] == v for k, v in item.items()) and task["load_id"] == f'{index:02d}_{item["specimen"]}_{item["history_copies"]:05d}', "load differs from fixed schedule")
    records = [{"role": p["role"], **file_record(ROOT / p["path"])} for p in FIXTURES[item["specimen"]]["records"]]
    require(task["source_records"] == records and all(actual["sha256"] == expected["sha256"] for actual, expected in zip(records, FIXTURES[item["specimen"]]["records"])), "load source pins changed")
    require(manifest["claim"]["path"] == (logs / "claim.json").relative_to(ROOT).as_posix(), "foreign capacity claim")
    claim = read_pin(manifest["claim"])
    require(claim["kind"] == "exclusive_capacity_claim" and claim["retry_count"] == 0 and type(claim["pid"]) is int and claim["pid"] in (os.getpid(), os.getppid()), "capacity process owner changed")
    quiescence(manifest["quiescence_gate"])
    return task


def measure_load(task, connection):
    psutil = psutil_module()
    output, logs = owners(ROOT / task["output"])
    for record in task["code_records"]:
        require(file_record(ROOT / record["path"]) == record, "worker code changed")
    template = read_fixture(task["specimen"])
    require(template["original_records"] == task["source_records"], "worker fixture identity changed")
    baseline = memory_snapshot(psutil, [os.getpid(), os.getppid()])
    forecast = estimate_load(template, task["history_copies"], max(baseline["rss"], baseline["private"]), disk_bytes((output, logs)), psutil.disk_usage(str(output)).free, task["memory_ceiling"])
    if not forecast["supported"]:
        return {"status": "unsupported_before_allocation", "forecast": forecast, "measured": False}
    timings = {}
    value, timings["independent_fixture_decode"] = timed(lambda: fixture(template, task["history_copies"]))
    copied, timings["deepcopy"] = timed(lambda: copy.deepcopy(value))
    require(copied == value and copied is not value, "deepcopy changed content")
    del copied
    gc.collect()
    raw, timings["canonical_encode"] = timed(lambda: artifacts.canonical_json_bytes(value))
    zipped, timings["gzip_compress"] = timed(lambda: gzip.compress(raw, mtime=0))
    raw_length = len(raw)
    component_path = output / (task["load_id"] + "_component.json.gz")
    check_disk_before_write(output, logs, len(zipped), psutil)
    component, timings["component_write_and_fsync"] = timed(lambda: write_bytes(component_path, zipped))
    del raw, zipped
    fetched, timings["component_read"] = timed(component_path.read_bytes)
    digest, timings["component_hash"] = timed(lambda: hashlib.sha256(fetched).hexdigest())
    require(digest == component["sha256"], "component bytes changed")
    raw, timings["component_decompress"] = timed(lambda: gzip.decompress(fetched))
    decoded, timings["component_JSON_decode"] = timed(lambda: json.loads(raw))
    require(decoded == value, "component content changed")
    del fetched, raw, decoded
    gc.collect()
    # The actual frozen production artifact API is measured without patching it.
    check_disk_before_write(output, logs, forecast["conservative_new_disk_bytes"] // 2, psutil)
    artifact, timings["artifacts_publish_json"] = timed(lambda: artifacts.publish_json(output, task["load_id"] + "_artifact.json.gz", value))
    decoded, timings["artifacts_read_record"] = timed(lambda: artifacts.read_record(output, artifact))
    require(decoded == value, "artifact API changed fixture")
    del decoded
    gc.collect()
    transport, timings["IPC_pickle_encode"] = timed(lambda: pickle.dumps(value, protocol=5))
    transfer_hash = hashlib.sha256(transport).hexdigest()
    connection.send({"event": "transfer_ready", "bytes": len(transport), "sha256": transfer_hash, "specimen": task["specimen"], "history_copies": task["history_copies"]})
    _, timings["IPC_send_bytes"] = timed(lambda: connection.send_bytes(transport))
    require(connection.recv() == "decoded_and_released", "IPC acknowledgment absent")
    del transport
    require(read_fixture(task["specimen"]) == template, "source fixture changed")
    for record in task["code_records"]:
        require(file_record(ROOT / record["path"]) == record, "worker code changed after measurement")
    return {"status": "measured", "measured": True, "forecast": forecast, "timings": timings, "component_artifact": component, "production_API_artifact": artifact,
            "canonical_bytes": raw_length, "decoded_graph_bytes": graph_bytes(value), "compression_ratio": component["bytes"] / raw_length,
            "deepcopy_scope": "Python deepcopy duplicates mutable containers but shares immutable scalar objects; independent JSON decoding was used to create each fixture copy",
            "IPC_scope": "one fresh worker sends a full protocol5 pickle to its parent; parent receive/decode timings and combined resident memory are separate"}


def child_main(task_record, connection):
    wall, cpu = time.perf_counter(), time.process_time()
    task = validate_task(task_record)
    _, logs = owners(ROOT / task["output"])
    try:
        value = measure_load(task, connection)
        exit_code = 0
    except BaseException as exc:
        value = {"status": "failed", "measured": False, "exception_type": type(exc).__name__, "message": str(exc), "traceback": traceback.format_exc()}
        exit_code = 1
    value.update(task=task_record, capacity_only=True, worker_cpu_seconds=time.process_time() - cpu, worker_wall_seconds=time.perf_counter() - wall)
    try:
        record = artifacts.publish_json(logs, task["load_id"] + ".worker.json", value)
        connection.send({"event": "finished", "record": record})
    finally:
        connection.close()
    raise SystemExit(exit_code)


def receive_worker(connection, received):
    try:
        while True:
            message = connection.recv()
            if message["event"] == "transfer_ready":
                blob, receive = timed(connection.recv_bytes)
                require(len(blob) == message["bytes"] and hashlib.sha256(blob).hexdigest() == message["sha256"], "IPC bytes/hash changed")
                value, decode = timed(lambda: pickle.loads(blob))
                require(value["kind"] == "synthetic_history_capacity_fixture" and value["capacity_only"] is True and value["scientifically_valid_cells"] is False and value["specimen"] == message["specimen"] and value["history_copies"] == message["history_copies"], "IPC fixture identity changed")
                received["transfer"] = {"bytes": len(blob), "sha256": message["sha256"], "receive": receive, "decode": decode}
                del value, blob
                gc.collect()
                connection.send("decoded_and_released")
            elif message["event"] == "finished":
                received["record"] = message["record"]
                return
            else:
                raise ValueError("unexpected worker protocol")
    except BaseException as exc:
        received["protocol_error"] = {"type": type(exc).__name__, "message": str(exc)}


def supervise(task_record, deadline, psutil):
    task = validate_task(task_record)
    output, logs = owners(ROOT / task["output"])
    context = multiprocessing.get_context("spawn")
    parent, child = context.Pipe(duplex=True)
    process = context.Process(target=child_main, args=(task_record, child), name="synthetic-history-capacity")
    received, peaks, stop_reason = {}, {"rss": None, "private": None}, None
    process_peaks, child_samples = {}, 0
    wall, cpu = time.perf_counter(), time.process_time()
    process.start()
    child.close()
    reader = threading.Thread(target=receive_worker, args=(parent, received), daemon=True)
    reader.start()
    try:
        while process.is_alive():
            try:
                sample = memory_snapshot(psutil, [os.getpid(), process.pid])
                for key in peaks:
                    peaks[key] = max(peaks[key] or 0, sample[key])
                for item in sample["processes"]:
                    label = "parent" if item["pid"] == os.getpid() else "child"
                    previous = process_peaks.setdefault(label, {"rss": 0, "private": 0})
                    for key in previous:
                        previous[key] = max(previous[key], item[key])
                    child_samples += int(label == "child")
                used = disk_bytes((output, logs))
                if max(sample["rss"], sample["private"]) > task["memory_ceiling"]:
                    stop_reason = "combined_parent_child_memory_ceiling"
                elif used > DISK_LIMIT - METADATA_RESERVE:
                    stop_reason = "aggregate_new_disk_ceiling"
                elif psutil.disk_usage(str(output)).free < METADATA_RESERVE:
                    stop_reason = "free_disk_reserve"
                elif time.monotonic() >= deadline:
                    stop_reason = "total_wall_limit"
                elif "protocol_error" in received:
                    stop_reason = "IPC_protocol_failure"
            except BaseException as exc:
                stop_reason = "memory_or_disk_measurement_unavailable"
                received["watchdog_error"] = {"type": type(exc).__name__, "message": str(exc)}
            if stop_reason:
                process.terminate()
                break
            process.join(timeout=0.02)
    finally:
        process.join(timeout=5)
        if process.is_alive():
            process.kill()
            process.join(timeout=5)
        require(not process.is_alive(), "worker could not be reaped")
        reader.join(timeout=2)
        parent.close()
        reader.join(timeout=1)
        if reader.is_alive():
            stop_reason = stop_reason or "IPC_receiver_not_closed"
    worker_path = logs / (task["load_id"] + ".worker.json")
    worker_record = file_record(worker_path) if worker_path.exists() else None
    worker = read_pin(worker_record) if worker_record else None
    if worker is not None:
        require(worker["task"] == task_record, "saved worker receipt changed task")
    if received.get("record") is not None:
        require(received["record"] == worker_record, "worker completion record differs from saved bytes")
    if worker is not None and worker["status"] == "measured":
        if received.get("record") != worker_record or received.get("transfer") is None:
            stop_reason = stop_reason or "IPC_measurement_incomplete"
        if child_samples == 0:
            stop_reason = stop_reason or "child_memory_measurement_unavailable"
    complete = stop_reason is None and process.exitcode == 0 and not received.get("protocol_error") and worker is not None and worker["status"] == "measured"
    result = {"task": task_record, "status": "measured" if complete else "stopped", "stop_reason": None if complete else stop_reason or (worker["status"] if worker else "worker_receipt_missing"),
              "exit_code": process.exitcode, "child_pid": process.pid, "child_confirmed_closed": True, "parent_receiver_confirmed_closed": not reader.is_alive(), "whole_owned_workload_confirmed_closed": not reader.is_alive(), "retry_count": 0, "worker_record": worker_record,
              "worker_cpu_seconds": worker.get("worker_cpu_seconds") if worker else None, "worker_CPU_measurement_available": worker is not None,
              "parent_cpu_seconds_including_watchdog_and_IPC": time.process_time() - cpu, "subprocess_wall_seconds": time.perf_counter() - wall,
              "sampled_peak_combined_parent_child_memory_bytes": peaks, "memory_sampling_interval_seconds": 0.02,
              "sampled_peak_individual_process_memory_bytes": process_peaks, "child_memory_sample_count": child_samples,
              "memory_sampling_limit": "20ms polling may miss a transient spike; conservative allocation forecast is also enforced before materialization",
              "parent_IPC": received.get("transfer"), "protocol_error": received.get("protocol_error"), "watchdog_error": received.get("watchdog_error"), "actual_owner_disk_bytes": disk_bytes((output, logs))}
    record = artifacts.publish_json(logs, task["load_id"] + ".execution.json", result)
    return result, record


def quiescence(record, now=None):
    gate = read_pin(record)
    require(gate.get("status") == "ready_for_capacity_only" and gate.get("capacity_only") is True and gate.get("active_scientific_sessions") == [], "explicit idle scientific state required")
    created = datetime.fromisoformat(gate["created_at_utc"])
    age = ((now or datetime.now(timezone.utc)) - created).total_seconds()
    require(0 <= age <= 900, "quiescence gate is stale")
    prior = read_pin(gate["preceding_scientific_exit"])
    require(prior.get("status") == "closed" and prior.get("child_confirmed_closed") is True and type(prior.get("exit_code")) is int, "preceding scientific child is not confirmed closed")
    return gate


def run(output, gate_record):
    started = time.perf_counter(), time.process_time()
    deadline = time.monotonic() + WALL_LIMIT - CLEANUP_RESERVE_SECONDS
    psutil = psutil_module()
    gate = quiescence(gate_record)
    output, logs = owners(output)
    require(not output.exists() and not logs.exists(), "capacity owner/claim may not be reused")
    available = int(psutil.virtual_memory().available)
    ceiling = min(MAX_MEMORY, available // 4)
    require(ceiling > max(memory_snapshot(psutil, [os.getpid()])[k] for k in ("rss", "private")), "insufficient launch memory")
    code = [file_record(ROOT / p) for p in CODE_PATHS]
    output.mkdir()
    logs.mkdir()
    claim = artifacts.publish_json(logs, "claim.json", {"kind": "exclusive_capacity_claim", "created_at_utc": datetime.now(timezone.utc).isoformat(), "pid": os.getpid(), "retry_count": 0})
    manifest = {"kind": "synthetic_history_capacity_manifest", "capacity_only": True, "production_ready": False, "full_grid_acceptance": False, "output": output.relative_to(ROOT).as_posix(),
                "log_root": logs.relative_to(ROOT).as_posix(), "claim": claim, "quiescence_gate": gate_record, "fixtures": FIXTURES, "schedule": schedule(), "code_records": code,
                "wall_limit_seconds": WALL_LIMIT, "cleanup_reserve_seconds": CLEANUP_RESERVE_SECONDS, "aggregate_new_disk_limit_bytes": DISK_LIMIT, "metadata_reserve_bytes": METADATA_RESERVE, "launch_available_memory_bytes": available,
                "combined_RSS_and_private_ceiling_bytes": ceiling, "workers": 1, "no_retry": True, "uses_grid_compute_or_read_grid": False}
    manifest_record = artifacts.publish_json(logs, "manifest.json", manifest)
    outcomes, stopped, failure = [], None, None
    try:
        for index, item in enumerate(manifest["schedule"]):
            if time.monotonic() >= deadline:
                stopped = {"index": index, "reason": "total_wall_limit_before_next_load"}
                break
            template = read_fixture(item["specimen"])
            resident = memory_snapshot(psutil, [os.getpid()])
            estimate = estimate_load(template, item["history_copies"], max(resident["rss"], resident["private"]), disk_bytes((output, logs)), psutil.disk_usage(str(output)).free, ceiling)
            if not estimate["supported"]:
                stopped = {"index": index, "reason": "unsupported_preflight", "load": item, "estimate": estimate}
                break
            load_id = f'{index:02d}_{item["specimen"]}_{item["history_copies"]:05d}'
            task = {**item, "schedule_index": index, "load_id": load_id, "output": output.relative_to(ROOT).as_posix(), "manifest": manifest_record, "memory_ceiling": ceiling,
                    "source_records": template["original_records"], "code_records": code, "preflight": estimate, "capacity_only": True}
            task_record = artifacts.publish_json(logs, load_id + ".task.json", task)
            del template
            gc.collect()
            result, record = supervise(task_record, deadline, psutil)
            outcomes.append({"load": item, "execution": record, "status": result["status"]})
            if result["status"] != "measured":
                stopped = {"index": index, "reason": "worker_stopped", "execution": record}
                break
        for name in FIXTURES:
            read_fixture(name)
        for record in code:
            require(file_record(ROOT / record["path"]) == record, "code changed during capacity run")
        read_pin(gate_record)
    except BaseException as exc:
        failure = {"type": type(exc).__name__, "message": str(exc), "traceback": traceback.format_exc()}
    if time.perf_counter() - started[0] > WALL_LIMIT:
        failure = {"type": "TotalWallLimit", "message": "cleanup exceeded the declared total wall bound", "previous_failure": failure}
    unmeasured_from = stopped["index"] if stopped is not None else len(outcomes)
    result = {"status": "failed" if failure else "stopped_at_bound" if stopped else "completed_declared_synthetic_loads", "manifest": manifest_record, "failure": failure,
              "stopped": stopped, "executions": outcomes, "remaining_loads_unmeasured": manifest["schedule"][unmeasured_from:] if stopped or failure else [],
              "wall_seconds": time.perf_counter() - started[0], "parent_cpu_seconds": time.process_time() - started[1], "actual_aggregate_new_disk_bytes_before_this_receipt": disk_bytes((output, logs)),
              "capacity_only": True, "scientific_computation_executed": False, "production_ready": False, "resources_approved": False, "full_grid_acceptance": False,
              "no_automatic_retry": True, "server_job_ids": [], "limitations": ["Repeated histories are explicitly synthetic and unusually compressible, not scientific cells or a complete grid epoch.",
              "No grid.compute_chunk/read_grid/audit_chunk invocation or SIDE mutation. Full production recursive resident histories and server shared filesystem remain unmeasured.",
              "A stopped load and all larger loads are unmeasured; do not infer successful full-chunk capacity. Private/RSS polling may miss brief peaks.",
              "Component clocks overlap actual artifact API clocks; report each separately. IPC receiver clocks include parent-process watchdog CPU."]}
    return artifacts.publish_json(logs, "capacity_result.json", result)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--measure", action="store_true")
    parser.add_argument("--output", type=Path)
    parser.add_argument("--quiescence-gate", type=Path)
    parser.add_argument("--quiescence-gate-sha")
    args = parser.parse_args()
    if not args.measure:
        psutil_module()
        print(json.dumps({"status": "plan_only", "fixtures": FIXTURES, "schedule": schedule(), "maximum_wall_seconds": WALL_LIMIT, "maximum_new_disk_bytes": DISK_LIMIT, "measurement_executed": False}))
        return
    require(args.output is not None and args.quiescence_gate is not None and args.quiescence_gate_sha is not None, "explicit owners and pinned quiescence gate required")
    record = file_record(args.quiescence_gate)
    require(record["sha256"] == args.quiescence_gate_sha, "quiescence SHA mismatch")
    print(json.dumps(run(args.output, record)))


if __name__ == "__main__":
    main()
