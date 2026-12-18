"""Independent tiny contracts only: no capacity dispatch, solver, or real child."""
import copy
import hashlib
import json
import struct
from types import SimpleNamespace

import pytest

from exploration_pipeline.prototypes import sequential_vaccination_transition_streaming_capacity as c


@pytest.mark.parametrize("processes", [[], [{"pid": 11, "rss": 1, "private": 1}], [{"pid": 11, "rss": 1, "private": 1}] * 2, [{"pid": 11, "rss": 1, "private": 1}, {"pid": 13, "rss": 1, "private": 1}]], ids=["empty", "missing_child", "duplicate_parent", "foreign_child"])
def test_memory_inventory_requires_exact_requested_processes(monkeypatch, processes):
    monkeypatch.setattr(c, "memory_snapshot", lambda *_: {"processes": processes})
    with pytest.raises((ValueError, c.CapacityDenied)):
        c.sample(None, [11, 12])


@pytest.mark.parametrize("invalid", [False, None, 0, -1, 1.5])
def test_private_memory_unknown_or_invalid_never_becomes_zero(monkeypatch, invalid):
    monkeypatch.setattr(c, "memory_snapshot", lambda *_: {"processes": [{"pid": 11, "rss": 1, "private": invalid}]})
    with pytest.raises((ValueError, c.CapacityDenied)):
        c.sample(None, [11])


def test_memory_combined_counts_max_for_each_process(monkeypatch):
    monkeypatch.setattr(c, "memory_snapshot", lambda *_: {"processes": [{"pid": 11, "rss": 100, "private": 80}, {"pid": 12, "rss": 10, "private": 90}]})
    assert c.sample(None, [11, 12])["combined_max_rss_private"] == 190


def test_compressed_raw_bytes_are_admitted_before_materialization(monkeypatch):
    # A legal gzip can contain large headers/empty blocks despite tiny decoded JSON.
    ps = SimpleNamespace(virtual_memory=lambda: SimpleNamespace(available=10 ** 12))
    monkeypatch.setattr(c, "sample", lambda *_: {"combined_max_rss_private": c.MEMORY_CAP - c.margin(c.MEMORY_CAP) - 20 * c.MiB})
    monkeypatch.setattr(c, "json_stream_info", lambda *_: {"decoded_bytes": 2, "decoded_sha256": hashlib.sha256(b"{}").hexdigest()})
    monkeypatch.setattr(c, "path_for", lambda *_: SimpleNamespace(read_bytes=lambda: pytest.fail("oversized compressed raw materialized")))
    pin = {"path": "tiny_decoded.json.gz", "sha256": "a" * 64, "bytes": 100 * c.MiB}
    with pytest.raises((ValueError, c.CapacityDenied)):
        c.read_json(pin, c.MEMORY_CAP, float("inf"), ps)


def test_child_decode_budget_includes_parent(monkeypatch):
    monkeypatch.setattr(c.multiprocessing, "parent_process", lambda: SimpleNamespace(pid=101))
    monkeypatch.setattr(c.os, "getpid", lambda: 202)
    assert c.budget_pids() == [101, 202]
    observed = []

    def snapshot(_ps, pids):
        observed.append(pids)
        return {"combined_max_rss_private": c.MEMORY_CAP}

    monkeypatch.setattr(c, "sample", snapshot)
    monkeypatch.setattr(c, "json_stream_info", lambda *_: pytest.fail("must reject before raw scan/decode"))
    ps = SimpleNamespace(virtual_memory=lambda: SimpleNamespace(available=10 ** 12))
    with pytest.raises(c.CapacityDenied):
        c.read_json({"bytes": 1}, c.MEMORY_CAP, float("inf"), ps)
    assert observed == [[101, 202]]


def test_IPC_partial_frame_cannot_bypass_shared_deadline(monkeypatch):
    ticks = iter([0.0, 0.0, 0.01, 0.01, 1.1])
    monkeypatch.setattr(c.time, "monotonic", lambda: next(ticks))
    monkeypatch.setattr(c.select, "select", lambda *args: ([args[0][0]], [], []))

    class Partial:
        calls = 0
        def recv(self, _length):
            self.calls += 1
            if self.calls == 1: return struct.pack("!I", 20)[:2]
            raise BlockingIOError()

    with pytest.raises(TimeoutError):
        c.receive(Partial(), 1.0)


def test_IPC_backpressure_cannot_bypass_shared_deadline(monkeypatch):
    ticks = iter([0.0, 0.0, 0.1, 0.1, 1.1])
    monkeypatch.setattr(c.time, "monotonic", lambda: next(ticks))
    monkeypatch.setattr(c.select, "select", lambda *args: ([], [args[1][0]], []))

    class Full:
        def send(self, _payload): raise BlockingIOError()

    with pytest.raises(TimeoutError):
        c.send(Full(), {"index": 0}, 1.0)


def test_IPC_frame_length_rejected_before_payload_read(monkeypatch):
    monkeypatch.setattr(c, "socket_wait", lambda *_: True)

    class BadLength:
        calls = 0
        def recv(self, _length):
            self.calls += 1
            assert self.calls == 1
            return struct.pack("!I", c.MAX_MESSAGE)

    with pytest.raises(ValueError, match="frame length"):
        c.receive(BadLength(), float("inf"))


def test_real_saved_B_history_is_policyless_at_final_audit(monkeypatch):
    # Original immutable bytes only (118808 bytes); no model/terminal replay.
    plan = json.loads((c.ROOT / c.PLAN_PATH).read_bytes())
    spec = next(item for item in plan["fixtures"] if item["stage"] == "B")
    values = {}
    for pin in spec["input_records"]:
        raw = (c.ROOT / pin["path"]).read_bytes()
        assert len(raw) == pin["bytes"] and hashlib.sha256(raw).hexdigest() == pin["sha256"]
        values[pin["path"]] = json.loads(raw)
    assert "policy" not in values[spec["input_records"][-1]["path"]]["numerical"]
    monkeypatch.setattr(c, "read_json", lambda pin, *_args, **_kwargs: copy.deepcopy(values[pin["path"]]))
    result = c.fixture(spec, c.MEMORY_CAP, float("inf"))
    assert result["saved_original_payloads"] == list(values.values())
    assert result["original_records"] == spec["input_records"]
    assert result["scientifically_valid_cells"] is False


@pytest.mark.parametrize("count", [1, 3, 9])
def test_freeze_forecast_does_not_construct_target_fixture(monkeypatch, count):
    monkeypatch.setattr(c, "small_freeze", lambda *_: pytest.fail("target graph allocated before admission"))
    result = c.phase_facts({"kind": "freeze", "count": count}, {"coverages": [[0.0] * 8] * 29}, c.MEMORY_CAP, float("inf"))
    assert result["graph_upper"] > 0 and result["encoded_upper"] > 0


def test_actual_source_cache_evicts_before_fourth_load(monkeypatch):
    from experiments.sequential_vaccination_transition import streamed_grid as sg
    seen = []
    sources = SimpleNamespace(rows={(0, i): {"index": i} for i in range(4)})
    cache = sg.SourceRows(sources, 0, 101)

    def read(_sources, row):
        seen.append((row["index"], tuple(cache._rows)))
        assert len(cache._rows) <= 2
        return {"cells": [None] * 101}

    monkeypatch.setattr(sg.src, "load_row", read)
    for i in range(4):
        value = cache[i]
        del value
    assert seen == [(0, ()), (1, (0,)), (2, (0, 1)), (3, (1, 2))]
    assert tuple(cache._rows) == (1, 2, 3)


def test_disk_forecast_includes_old_files_new_final_and_atomic_tmp():
    facts = {"graph_upper": 1000, "encoded_upper": 20 * c.MiB}
    phase = {"kind": "history", "count": 1}
    value = c.forecast(phase, facts, 100000, 32 * 1024 ** 3, c.MEMORY_CAP, 400 * c.MiB, 32 * 1024 ** 3)
    assert value["supported"] is False
    assert any("disk" in reason for reason in value["reasons"])


def test_setup_failure_preserves_all_known_aftercheck_records(tmp_path, monkeypatch):
    # This writes only tiny mocked records beneath pytest's repository-owned temp.
    monkeypatch.setattr(c, "ROOT", tmp_path)
    monkeypatch.setattr(c.artifacts.configuration, "ROOT", tmp_path)
    ps = SimpleNamespace(virtual_memory=lambda: SimpleNamespace(available=32 * 1024 ** 3), disk_usage=lambda _: SimpleNamespace(free=32 * 1024 ** 3))
    monkeypatch.setattr(c, "psutil_module", lambda: ps)
    known = [{"path": f"pin/{i}.json", "sha256": f"{i:064x}", "bytes": i + 1} for i in range(300)]
    plan = {"fixtures": [], "execution_limits": {}}
    monkeypatch.setattr(c, "plan_metadata", lambda *_: (plan, {"code_records": []}, known))
    monkeypatch.setattr(c, "validate_admission", lambda *_: {})
    monkeypatch.setattr(c, "setup_sources", lambda *_: (_ for _ in ()).throw(ValueError("controlled setup failure")))
    monkeypatch.setattr(c, "verify_record", lambda pin, *_: tmp_path / pin["path"])
    monkeypatch.setattr(c, "record", lambda path, *_: {"path": path.relative_to(tmp_path).as_posix(), "sha256": "a" * 64, "bytes": 1})
    published = {}

    def publish(root, name, value):
        published[name] = copy.deepcopy(value)
        return {"path": (root / name).relative_to(tmp_path).as_posix(), "sha256": "b" * 64, "bytes": 1}

    monkeypatch.setattr(c, "publish", publish)
    c.run({"path": "plan.json", "sha256": "c" * 64, "bytes": 1}, {"path": "admission.json", "sha256": "d" * 64, "bytes": 1})
    result = published["capacity_result.json"]
    returned = result["source_and_code_checked_unchanged"]
    assert {p["path"] for p in known} <= {p["path"] for p in returned}
    assert len(returned) >= 300
    assert result["science_executed"] is False and result["full_stage_measured"] is False


def test_closed_child_receives_join_and_process_close():
    actions = []

    class Closed:
        pid = 999
        exitcode = 0
        def is_alive(self): return False
        def join(self, timeout): actions.append(("join", timeout))
        def close(self): actions.append(("close",))

    connection = SimpleNamespace(close=lambda: actions.append(("pipe_close",)))
    result = c.close_owned(Closed(), connection, SimpleNamespace(set=lambda: None), c.time.monotonic() + 15)
    assert result["child_confirmed_closed"] is True
    assert any(a[0] == "join" for a in actions)
    assert any(a[0] == "close" for a in actions)


def test_start_failure_closes_both_endpoints_and_retains_unknown_CPU(tmp_path, monkeypatch):
    actions = []

    class Endpoint:
        def __init__(self, name): self.name = name
        def setblocking(self, value): assert value is False
        def close(self): actions.append(self.name + "_closed")

    class NotStarted:
        pid = None
        exitcode = None
        def start(self): raise OSError("controlled start failure")
        def is_alive(self): return False
        def close(self): actions.append("process_closed")

    context = SimpleNamespace(Event=lambda: SimpleNamespace(set=lambda: None), Process=lambda **_: NotStarted())
    monkeypatch.setattr(c.multiprocessing, "get_context", lambda name: context)
    monkeypatch.setattr(c.socket, "socketpair", lambda: (Endpoint("parent"), Endpoint("child")))
    monkeypatch.setattr(c, "psutil_module", lambda: SimpleNamespace())
    monkeypatch.setattr(c, "owners", lambda: (tmp_path / "output", tmp_path / "logs"))
    task = {"ceiling": c.MEMORY_CAP, "phase": {"name": "00_compact_shared_1", "kind": "compact"}}
    result = c.supervise({"path": "unused_task.json", "sha256": "a" * 64, "bytes": 1}, task, c.time.monotonic() + 15)
    assert result["status"] == "stopped" and result["child_not_created"] is True
    assert result["worker_cpu_seconds"] is None and result["final_process_CPU_seconds"] is None
    assert result["exit_code"] is None and result["child_confirmed_closed"] is True
    assert "parent_closed" in actions and "child_closed" in actions and "process_closed" in actions
    assert result["parent_cpu_seconds_including_monitor_and_IPC"] >= 0
