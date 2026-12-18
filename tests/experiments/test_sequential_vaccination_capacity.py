"""Tiny synthetic fixtures only; no real history/capacity/scientific workloads."""
import copy
from datetime import datetime, timedelta, timezone
import hashlib
import json
from pathlib import Path
from types import SimpleNamespace

import pytest

from exploration_pipeline.prototypes import sequential_vaccination_transition_capacity as c


class FakePsutil:
    class NoSuchProcess(Exception):
        pass

    @staticmethod
    def disk_usage(path):
        return SimpleNamespace(free=10 * 1024 ** 3)

    @staticmethod
    def virtual_memory():
        return SimpleNamespace(available=32 * 1024 ** 3)


@pytest.fixture
def tiny(tmp_path, monkeypatch):
    monkeypatch.setattr(c, "ROOT", tmp_path)
    monkeypatch.setattr(c.artifacts.configuration, "ROOT", tmp_path)
    monkeypatch.setattr(c, "CODE_PATHS", ())
    monkeypatch.setattr(c, "psutil_module", lambda: FakePsutil)
    monkeypatch.setattr(c, "memory_snapshot", lambda module, pids: {"rss": 100000, "private": 90000, "processes": [{"pid": p, "rss": 50000, "private": 45000} for p in pids]})
    source = tmp_path / "tiny_source.json"
    value = {"stage": "B", "source_coordinates": {"chunk_index": 1, "initial_index": 2, "budget_index": 3}, "status": "valid_with_warnings",
             "error_count": 0, "errors": [], "numerical_evaluation_failure_count": 0, "policy": {"screening4": [0, 0, 0, 0]}, "mutable_history": [{"values": [0.1, 0.2]}]}
    source.write_text(json.dumps(value))
    record = {"role": "initial", **c.file_record(source)}
    monkeypatch.setattr(c, "FIXTURES", {"mock_B": {"coordinate": [1, 2, 3], "stage": "B", "records": [record]}})
    output, logs = c.owners(tmp_path / c.OUTPUT_PREFIX / "history_capacity_mock")
    output.mkdir(parents=True)
    logs.mkdir(parents=True)
    return output, logs, source


def task(tiny):
    output, logs, _ = tiny
    template = c.read_fixture("mock_B")
    manifest_path = logs / "manifest.json"
    if not manifest_path.exists():
        prior = c.artifacts.publish_json(logs, "closed.json", {"status": "closed", "child_confirmed_closed": True, "exit_code": 0})
        gate = c.artifacts.publish_json(logs, "gate.json", {"status": "ready_for_capacity_only", "capacity_only": True, "active_scientific_sessions": [], "created_at_utc": datetime.now(timezone.utc).isoformat(), "preceding_scientific_exit": prior})
        claim = c.artifacts.publish_json(logs, "claim.json", {"kind": "exclusive_capacity_claim", "retry_count": 0, "pid": c.os.getpid()})
        c.artifacts.publish_json(logs, "manifest.json", {"kind": "synthetic_history_capacity_manifest", "capacity_only": True, "production_ready": False, "full_grid_acceptance": False,
            "output": output.relative_to(c.ROOT).as_posix(), "log_root": logs.relative_to(c.ROOT).as_posix(), "fixtures": c.FIXTURES, "schedule": c.schedule(), "code_records": [],
            "launch_available_memory_bytes": 32 * 1024 ** 3, "combined_RSS_and_private_ceiling_bytes": c.MAX_MEMORY, "wall_limit_seconds": c.WALL_LIMIT,
            "cleanup_reserve_seconds": c.CLEANUP_RESERVE_SECONDS, "aggregate_new_disk_limit_bytes": c.DISK_LIMIT, "metadata_reserve_bytes": c.METADATA_RESERVE,
            "workers": 1, "no_retry": True, "uses_grid_compute_or_read_grid": False, "claim": claim, "quiescence_gate": gate})
    value = {"specimen": "mock_B", "history_copies": 1, "row_equivalents": 1 / 101, "schedule_index": 0, "load_id": "00_mock_B_00001", "output": output.relative_to(c.ROOT).as_posix(),
             "source_records": template["original_records"], "code_records": [], "memory_ceiling": c.MAX_MEMORY, "capacity_only": True, "manifest": c.file_record(manifest_path)}
    return value


def test_schedule_has_no_duplicate_one_row_load():
    values = c.schedule()
    assert len(values) == 15
    assert len({(v["specimen"], v["history_copies"]) for v in values}) == 15
    assert [v["history_copies"] for v in values[::3]] == [1, 101, 404, 1616, 10201]


def test_each_copy_has_independent_mutable_subobjects(tiny):
    value = c.fixture(c.read_fixture("mock_B"), 3)
    copies = value["independently_decoded_copies"]
    assert copies[0] == copies[1] and copies[0] is not copies[1]
    first = copies[0]["original_payloads"][0]["original_saved_payload"]["mutable_history"]
    other = copies[1]["original_payloads"][0]["original_saved_payload"]["mutable_history"]
    first[0]["values"][0] = 7
    assert other[0]["values"][0] == 0.1
    assert value["capacity_only"] and not value["scientifically_valid_cells"]


@pytest.mark.parametrize("field,wrong", [("stage", "C"), ("chunk_index", 2), ("initial_index", 3), ("budget_index", 4)])
def test_hash_matching_foreign_case_or_stage_is_rejected(tiny, field, wrong):
    _, _, source = tiny
    value = json.loads(source.read_text())
    if field == "stage":
        value[field] = wrong
    else:
        value["source_coordinates"][field] = wrong
    source.write_text(json.dumps(value))
    c.FIXTURES["mock_B"]["records"][0].update(c.file_record(source))
    with pytest.raises(ValueError, match="case/stage"):
        c.read_fixture("mock_B")


def test_input_hash_change_rejected(tiny):
    tiny[2].write_text("{}")
    with pytest.raises(ValueError, match="immutable input"):
        c.read_fixture("mock_B")


def test_B_with_downstream_NPI_is_rejected(tiny):
    value = json.loads(tiny[2].read_text())
    value["policy"]["screening4"][0] = 0.1
    tiny[2].write_text(json.dumps(value))
    c.FIXTURES["mock_B"]["records"][0].update(c.file_record(tiny[2]))
    with pytest.raises(ValueError, match="downstream"):
        c.read_fixture("mock_B")


@pytest.mark.parametrize("condition", ["memory", "aggregate_disk", "free_disk"])
def test_preflight_stops_before_allocating(tiny, condition):
    values = dict(baseline_memory=1000, disk_used=0, disk_free=10 * c.DISK_LIMIT, memory_ceiling=c.MAX_MEMORY)
    if condition == "memory":
        values["memory_ceiling"] = 1
    elif condition == "aggregate_disk":
        values["disk_used"] = c.DISK_LIMIT
    else:
        values["disk_free"] = 1
    result = c.estimate_load(c.read_fixture("mock_B"), 1, **values)
    assert result["supported"] is False and result["reasons"]


def test_forecast_counts_graph_and_transient_not_compressed_size(tiny):
    template = c.read_fixture("mock_B")
    forecast = c.estimate_load(template, 101, 1000, 0, 10 * c.DISK_LIMIT, c.MAX_MEMORY)
    assert forecast["conservative_peak_combined_memory_bytes"] > 6 * 101 * c.graph_bytes(template)
    assert forecast["conservative_new_disk_bytes"] > 2 * 101 * len(c.artifacts.canonical_json_bytes(template))


def test_disk_inventory_includes_temporary_and_failed_artifacts(tiny):
    output, logs, _ = tiny
    (output / ".incomplete.tmp").write_bytes(b"abc")
    (logs / "failure.json").write_bytes(b"{}")
    assert c.disk_bytes((output, logs)) == 5


def test_actual_artifact_APIs_run_only_on_tiny_fixture(tiny):
    class Connection:
        def send(self, value):
            self.message = value
        def send_bytes(self, value):
            assert len(value) == self.message["bytes"]
            assert hashlib.sha256(value).hexdigest() == self.message["sha256"]
        def recv(self):
            return "decoded_and_released"
    before = c.file_record(tiny[2])
    result = c.measure_load(task(tiny), Connection())
    assert result["status"] == "measured"
    assert result["canonical_bytes"] < 10000
    assert {"deepcopy", "canonical_encode", "gzip_compress", "component_write_and_fsync", "component_read", "component_hash", "component_decompress", "artifacts_publish_json", "artifacts_read_record", "IPC_pickle_encode", "IPC_send_bytes"} <= set(result["timings"])
    assert c.file_record(tiny[2]) == before
    with pytest.raises(FileExistsError):
        c.measure_load(task(tiny), Connection())


def test_worker_actual_preflight_does_not_write_payload(tiny):
    value = task(tiny)
    value["memory_ceiling"] = 1
    result = c.measure_load(value, None)
    assert result["status"] == "unsupported_before_allocation"
    assert list(tiny[0].iterdir()) == []


def test_quiescence_requires_closed_child_and_fresh_gate(tiny):
    now = datetime.now(timezone.utc)
    prior = c.ROOT / "closed.json"
    prior.write_text(json.dumps({"status": "closed", "child_confirmed_closed": True, "exit_code": 1}))
    gate = c.ROOT / "gate.json"
    value = {"status": "ready_for_capacity_only", "capacity_only": True, "active_scientific_sessions": [], "created_at_utc": now.isoformat(), "preceding_scientific_exit": c.file_record(prior)}
    gate.write_text(json.dumps(value))
    assert c.quiescence(c.file_record(gate), now=now) == value
    with pytest.raises(ValueError, match="stale"):
        c.quiescence(c.file_record(gate), now=now + timedelta(seconds=901))
    value["active_scientific_sessions"] = [42]
    gate.write_text(json.dumps(value))
    with pytest.raises(ValueError, match="idle"):
        c.quiescence(c.file_record(gate), now=now)


def test_one_preflight_stop_prevents_all_later_loads(tiny, monkeypatch):
    monkeypatch.setattr(c, "quiescence", lambda rec: {})
    monkeypatch.setattr(c, "read_pin", lambda rec: {} if rec.get("path") == "fake_gate" else json.loads((c.ROOT / rec["path"]).read_bytes()))
    monkeypatch.setattr(c, "estimate_load", lambda *args: {"supported": False, "reasons": ["test_ceiling"]})
    monkeypatch.setattr(c, "supervise", lambda *args: pytest.fail("unsupported load spawned child"))
    output = tiny[0].parent / "history_capacity_stop"
    record = c.run(output, {"path": "fake_gate", "sha256": "a" * 64})
    value = json.loads((c.ROOT / record["path"]).read_bytes())
    assert value["status"] == "stopped_at_bound" and value["executions"] == []
    assert len(value["remaining_loads_unmeasured"]) == 5


@pytest.mark.parametrize("bad", ["other", "history_capacity_bad/child", "../history_capacity_bad"])
def test_owner_namespace_is_exact(tiny, bad):
    with pytest.raises(ValueError):
        c.owners(tiny[0].parent / bad)


def test_owner_checks_original_path_before_normalization(tiny):
    ambiguous = tiny[0].parent / "alias" / ".." / "history_capacity_new"
    with pytest.raises(ValueError, match="ambiguous"):
        c.owners(ambiguous)


def test_owner_rejects_internal_symbolic_link_if_supported(tiny):
    target = tiny[0].parent / "history_capacity_fresh"
    alias = tiny[0].parent / "history_capacity_alias"
    try:
        alias.symlink_to(target, target_is_directory=True)
    except OSError:
        pytest.skip("host does not permit unprivileged symbolic links")
    with pytest.raises(ValueError, match="symbolic link|resolved"):
        c.owners(alias)


def test_existing_owner_cannot_be_reused(tiny, monkeypatch):
    monkeypatch.setattr(c, "quiescence", lambda rec: {})
    with pytest.raises(ValueError, match="reused"):
        c.run(tiny[0], {})


class FakeConnection:
    def close(self):
        pass


class FakeThread:
    def __init__(self, **kwargs):
        pass
    def start(self):
        pass
    def join(self, timeout=None):
        pass
    def is_alive(self):
        return False


class FakeProcess:
    pid = 54321
    exitcode = None
    alive = True
    def start(self):
        pass
    def is_alive(self):
        return self.alive
    def terminate(self):
        self.alive = False
        self.exitcode = -15
    def kill(self):
        self.terminate()
    def join(self, timeout=None):
        pass


@pytest.mark.parametrize("stop", ["memory", "timeout", "unavailable", "disk"])
def test_watchdog_reaps_child_and_missing_CPU_is_unknown(tiny, monkeypatch, stop):
    output, logs, _ = tiny
    value = task(tiny)
    task_record = c.artifacts.publish_json(logs, value["load_id"] + ".task.json", value)
    process = FakeProcess()
    monkeypatch.setattr(c.multiprocessing, "get_context", lambda name: SimpleNamespace(Pipe=lambda duplex: (FakeConnection(), FakeConnection()), Process=lambda **kwargs: process))
    monkeypatch.setattr(c.threading, "Thread", FakeThread)
    if stop == "memory":
        monkeypatch.setattr(c, "memory_snapshot", lambda *args: {"rss": c.MAX_MEMORY + 1, "private": 0, "processes": []})
    elif stop == "unavailable":
        def unavailable(*args):
            raise PermissionError("unavailable")
        monkeypatch.setattr(c, "memory_snapshot", unavailable)
    elif stop == "disk":
        monkeypatch.setattr(c, "disk_bytes", lambda paths: c.DISK_LIMIT)
    deadline = c.time.monotonic() - 1 if stop == "timeout" else c.time.monotonic() + 100
    result, _ = c.supervise(task_record, deadline, FakePsutil)
    assert result["status"] == "stopped" and result["child_confirmed_closed"]
    assert result["worker_cpu_seconds"] is None and result["worker_CPU_measurement_available"] is False
    assert result["exit_code"] == -15 and not process.is_alive()


@pytest.mark.parametrize("field,wrong", [("history_copies", 2), ("memory_ceiling", c.MAX_MEMORY + 1), ("schedule_index", True), ("code_records", [{"path": "fake"}]), ("capacity_only", False)])
def test_worker_rejects_task_changes_against_manifest(tiny, field, wrong):
    value = task(tiny)
    value[field] = wrong
    record = c.artifacts.publish_json(tiny[1], value["load_id"] + ".task.json", value)
    with pytest.raises(ValueError):
        c.validate_task(record)


def test_valid_task_contract_uses_fixed_pins_and_schedule(tiny):
    value = task(tiny)
    record = c.artifacts.publish_json(tiny[1], value["load_id"] + ".task.json", value)
    assert c.validate_task(record) == value


def test_manifest_cannot_raise_memory_limit_even_with_matching_task(tiny):
    value = task(tiny)
    path = c.ROOT / value["manifest"]["path"]
    manifest = json.loads(path.read_bytes())
    manifest["combined_RSS_and_private_ceiling_bytes"] = c.MAX_MEMORY + 1
    path.write_text(json.dumps(manifest))
    value.update(manifest=c.file_record(path), memory_ceiling=c.MAX_MEMORY + 1)
    record = c.artifacts.publish_json(tiny[1], value["load_id"] + ".task.json", value)
    with pytest.raises(ValueError, match="memory ceiling"):
        c.validate_task(record)


@pytest.mark.parametrize("variant", ["success", "child_memory_missing", "receiver_unclosed", "failure_receipt"])
def test_saved_receipt_and_memory_coverage_control_success(tiny, monkeypatch, variant):
    value = task(tiny)
    task_record = c.artifacts.publish_json(tiny[1], value["load_id"] + ".task.json", value)
    worker = {"task": task_record, "status": "failed" if variant == "failure_receipt" else "measured", "worker_cpu_seconds": 0.125, "worker_wall_seconds": 0.2}
    worker_record = c.artifacts.publish_json(tiny[1], value["load_id"] + ".worker.json", worker)

    class CompletedProcess(FakeProcess):
        def join(self, timeout=None):
            self.alive = False
            self.exitcode = 1 if variant == "failure_receipt" else 0

    class CompletedThread(FakeThread):
        def __init__(self, **kwargs):
            self.received = kwargs["args"][1]
        def start(self):
            self.received.update(record=worker_record, transfer={"bytes": 10})
        def is_alive(self):
            return variant == "receiver_unclosed"

    process = CompletedProcess()
    monkeypatch.setattr(c.multiprocessing, "get_context", lambda name: SimpleNamespace(Pipe=lambda duplex: (FakeConnection(), FakeConnection()), Process=lambda **kwargs: process))
    monkeypatch.setattr(c.threading, "Thread", CompletedThread)
    if variant == "child_memory_missing":
        monkeypatch.setattr(c, "memory_snapshot", lambda module, pids: {"rss": 100000, "private": 90000, "processes": [{"pid": c.os.getpid(), "rss": 100000, "private": 90000}]})
    result, _ = c.supervise(task_record, c.time.monotonic() + 100, FakePsutil)
    assert result["status"] == ("measured" if variant == "success" else "stopped")
    assert (result["stop_reason"] is None) == (variant == "success")
    assert result["worker_cpu_seconds"] == 0.125 and result["worker_CPU_measurement_available"]
    assert result["whole_owned_workload_confirmed_closed"] == (variant != "receiver_unclosed")
    if variant == "child_memory_missing":
        assert result["stop_reason"] == "child_memory_measurement_unavailable"
    if variant == "failure_receipt":
        assert result["exit_code"] == 1 and result["worker_record"] == worker_record


def test_no_scientific_optimization_imports_or_entrypoints():
    import ast
    module = ast.parse(Path(c.__file__).read_text())
    imports = [node.module for node in ast.walk(module) if isinstance(node, ast.ImportFrom)]
    assert not any(name and any(part in name for part in ("optimization", "grid", "rounds", "engine", "certificates")) for name in imports)
    assert not any(isinstance(n, ast.Attribute) and n.attr in ("solve_stage", "audit_stage", "local_round", "rescue_round", "compute_chunk", "read_grid", "audit_chunk") for n in ast.walk(module))
