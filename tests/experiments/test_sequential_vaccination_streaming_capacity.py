"""Tiny mocked IO only; no scientific/capacity launch or real subprocess."""
import ast
import copy
from datetime import datetime, timezone, timedelta
import gzip
import hashlib
import json
from pathlib import Path
import pickle
from types import SimpleNamespace

import pytest

from exploration_pipeline.prototypes import sequential_vaccination_transition_streaming_capacity as c


class FakePsutil:
    class NoSuchProcess(Exception):
        pass

    @staticmethod
    def virtual_memory():
        return SimpleNamespace(available=32 * 1024 ** 3)

    @staticmethod
    def disk_usage(path):
        return SimpleNamespace(free=32 * 1024 ** 3)


@pytest.fixture
def sandbox(tmp_path, monkeypatch):
    monkeypatch.setattr(c, "ROOT", tmp_path)
    monkeypatch.setattr(c.artifacts.configuration, "ROOT", tmp_path)
    monkeypatch.setattr(c, "psutil_module", lambda: FakePsutil)
    monkeypatch.setattr(c, "memory_snapshot", lambda p, pids: {"rss": 200000, "private": 160000, "processes": [{"pid": pid, "rss": 200000, "private": 160000} for pid in pids]})
    return tmp_path


def save(root, name, value, compressed=False):
    path = root / name
    path.parent.mkdir(parents=True, exist_ok=True)
    raw = json.dumps(value).encode()
    path.write_bytes(gzip.compress(raw) if compressed else raw)
    return c.record(path)


def sample_fixture(root, stage="B"):
    records = []
    numericals = []
    manifest_pin = {"path": "source_manifest.json", "sha256": "f" * 64, "bytes": 1}
    for index, phase in enumerate(("initial", "propagation_0", "propagation_1", "polish_0", "audit_final")):
        numerical = {"source_coordinates": {"chunk_index": 9, "initial_index": 64, "budget_index": 20}, "stage": stage, "status": "valid_with_warnings", "error_count": 0, "errors": [], "numerical_evaluation_failure_count": 0, "policy": {"coverage8": [.2] * 8, "screening4": [0.] * 4}, "mutable": [{"values": [1., 2.]}], "source_sha256": "a" * 64, "fixed_coverage_sha256": None}
        if index:
            numerical["initial_search_sha256"] = c.artifacts.json_sha256(numericals[0])
        if index == 4:
            numerical.pop("policy")
            numerical.update({"round_sha256": [c.artifacts.json_sha256(v) for v in numericals[1:]], "expected_distinct_starts": 1, "attempted_distinct_starts": 1, "history_candidates_expected": 3, "history_candidates_replayed": 3, "scaled_gap": 0., "direct_reuse_scaled_gap": 0.})
        value = numerical if index == 0 else {"numerical": numerical, "case_name": "K09_I064_B020", "phase": phase, "initial_record": records[0], "manifest_sha256": manifest_pin["sha256"]}
        records.append(save(root, phase + ".json", value))
        numericals.append(numerical)
    return {"stage": stage, "coordinate": [9, 64, 20], "case_name": "K09_I064_B020", "input_records": records, "source_manifest_record": manifest_pin}


def test_exact_18_phase_order_and_unique_loads():
    values = c.schedule()
    assert len(values) == len({p["name"] for p in values}) == 18
    assert [(p["kind"], p.get("stage"), p["count"]) for p in values[:10]] == [
        ("compact", None, 1), ("ipc", None, 1), ("ipc", None, 101), ("freeze", None, 1), ("history", "B", 1), ("history", "C", 1), ("source", "B", 4), ("source", "C", 4), ("freeze", None, 3), ("freeze", None, 9)]
    assert [(p["stage"], p["count"]) for p in values[10:]] == [(s, n) for n in (3, 9, 27, 101) for s in ("B", "C")]


@pytest.mark.parametrize("compressed", [False, True])
def test_stream_hash_count_then_guarded_decode(sandbox, compressed):
    value = {"a": [1, 2, "中文"], "b": 0.25}
    pin = save(sandbox, "in.json.gz" if compressed else "in.json", value, compressed)
    info = c.json_stream_info(pin, 10000, float("inf"))
    assert info["decoded_bytes"] == len(json.dumps(value).encode())
    assert c.read_json(pin, c.MEMORY_CAP, float("inf")) == value


def test_changed_hash_rejected_before_decode(sandbox, monkeypatch):
    pin = save(sandbox, "in.json", {"x": 1})
    (sandbox / "in.json").write_text('{"x":2}')
    monkeypatch.setattr(c.artifacts, "_decode", lambda _: pytest.fail("must not decode changed input"))
    with pytest.raises(ValueError, match="immutable"):
        c.read_json(pin, c.MEMORY_CAP, float("inf"))


@pytest.mark.parametrize("payload", [b"[" * 65 + b"]" * 65, b'{"x":' + b"1" * 129 + b"}", b'{"x":"' + b"x" * (c.MAX_SCALAR + 1) + b'"}'], ids=["depth", "integer", "string"])
def test_lexical_assumptions_fail_before_json_load(sandbox, monkeypatch, payload):
    path = sandbox / "bad.json"
    path.write_bytes(payload)
    monkeypatch.setattr(c.artifacts, "_decode", lambda _: pytest.fail("unsupported input must not decode"))
    with pytest.raises(c.CapacityDenied):
        c.read_json(c.record(path), c.MEMORY_CAP, float("inf"))


def test_escaped_quote_split_across_stream_chunks():
    guard = c.JSONBounds()
    guard.feed(b'{"x":"a\\')
    guard.feed(b'"b"}')
    guard.finish()


def test_gzip_footer_corruption_rejected(sandbox):
    path = sandbox / "bad.json.gz"
    raw = bytearray(gzip.compress(b'{"x":1}'))
    raw[-5] ^= 4
    path.write_bytes(raw)
    with pytest.raises((OSError, EOFError)):
        c.json_stream_info(c.record(path), 1000, float("inf"))


@pytest.mark.parametrize("token", [b"NaN", b"Infinity", b"1e999", b"undefined"])
def test_nonfinite_or_unknown_scalar_rejected_before_decode(sandbox, monkeypatch, token):
    path = sandbox / "nonfinite.json"
    path.write_bytes(b'{"value":' + token + b'}')
    monkeypatch.setattr(c.artifacts, "_decode", lambda _: pytest.fail("must reject token before json graph"))
    with pytest.raises(c.CapacityDenied, match="scalar token"):
        c.read_json(c.record(path), c.MEMORY_CAP, float("inf"))


def test_gzip_size_denial_is_streamed(sandbox, monkeypatch):
    pin = save(sandbox, "big.json.gz", {"x": "a" * 200000}, True)
    monkeypatch.setattr(c.artifacts, "_decode", lambda _: pytest.fail("no JSON graph"))
    with pytest.raises(c.CapacityDenied, match="byte allowance"):
        c.json_stream_info(pin, 1000, float("inf"))


def test_first_parse_no_headroom_never_reads_payload(sandbox, monkeypatch):
    pin = save(sandbox, "tiny.json", {})
    monkeypatch.setattr(c, "json_stream_info", lambda *a: pytest.fail("no admitted parse"))
    with pytest.raises(c.CapacityDenied, match="headroom"):
        c.read_json(pin, 1024, float("inf"))


@pytest.mark.parametrize("field,value", [("stage", "C"), ("chunk_index", 8), ("budget_index", 21), ("initial_index", 65)])
def test_matching_hash_wrong_fixture_identity_rejected(sandbox, field, value):
    spec = sample_fixture(sandbox)
    pin = spec["input_records"][0]
    original = json.loads((sandbox / pin["path"]).read_bytes())
    if field == "stage": original[field] = value
    else: original["source_coordinates"][field] = value
    spec["input_records"][0] = save(sandbox, pin["path"], original)
    with pytest.raises(ValueError, match="identity|coordinate/stage"):
        c.fixture(spec, c.MEMORY_CAP, float("inf"))


def test_fixture_all_history_preserved_independent_mutable_graphs(sandbox):
    template = c.fixture(sample_fixture(sandbox), c.MEMORY_CAP, float("inf"))
    raw = c.artifacts.canonical_json_bytes(template)
    previous = [c.artifacts._decode(raw) for _ in range(2)]
    output = [c.artifacts._decode(raw) for _ in range(2)]
    previous[0]["saved_original_payloads"][0]["mutable"][0]["values"][0] = 99
    assert previous[1] == output[0] == output[1] == template
    assert len(template["saved_original_payloads"]) == 5
    assert template["scientifically_valid_cells"] is False


def test_occurrence_inventory_counts_aliases_and_shared_scalars():
    shared = {"long_key": [1., 2.]}
    expected = c.sys.getsizeof([shared, shared]) + 2 * c.occurrence_bytes(shared)
    assert c.occurrence_bytes([shared, shared]) == expected


@pytest.mark.parametrize("value", [float("nan"), object(), {1: "bad"}, (1, 2)])
def test_unsupported_graph_rejected(value):
    with pytest.raises(ValueError):
        c.occurrence_bytes(value)


def test_sample_uses_sum_of_process_maxima(monkeypatch):
    monkeypatch.setattr(c, "memory_snapshot", lambda *a: {"rss": 101, "private": 101, "processes": [{"pid": 1, "rss": 100, "private": 1}, {"pid": 2, "rss": 1, "private": 100}]})
    assert c.sample(FakePsutil, [1, 2])["combined_max_rss_private"] == 200


def test_unknown_private_never_zero(monkeypatch):
    monkeypatch.setattr(c, "memory_snapshot", lambda *a: {"processes": [{"pid": 1, "rss": 10, "private": 0}]})
    with pytest.raises(ValueError, match="unavailable"):
        c.sample(FakePsutil, [1])


def test_forecast_enumerates_live_graph_codec_and_atomic_disk():
    facts = {"graph_upper": 1000, "encoded_upper": 100, "original_upper": 2000}
    result = c.forecast({"kind": "history"}, facts, 10000, 10 ** 10, c.MEMORY_CAP, 100, 10 ** 10)
    assert result["supported"]
    assert result["components"]["original_inputs"] == 2000
    assert result["components"]["child_baseline_reserve"] == 512 * c.MiB
    assert result["predicted_combined_bytes"] == sum(result["components"].values())
    assert result["predicted_owner_disk_bytes"] == 100 + result["disk_max_new_final"] + result["disk_max_temporary"] + c.META_RESERVE


@pytest.mark.parametrize("which", ["memory", "available", "disk", "free"])
def test_forecast_first_denial(which):
    args = [10000, 10 ** 10, c.MEMORY_CAP, 0, 10 ** 10]
    if which == "memory": args[2] = 100
    if which == "available": args[1] = 100
    if which == "disk": args[3] = c.DISK_CAP
    if which == "free": args[4] = 100
    result = c.forecast({"kind": "history"}, {"graph_upper": 1000, "encoded_upper": 100}, *args)
    assert not result["supported"] and result["reasons"]


@pytest.mark.parametrize("bad", [float("nan"), None, True, -1])
def test_unknown_forecast_component_rejected(bad):
    with pytest.raises(ValueError):
        c.forecast({"kind": "history"}, {"graph_upper": bad, "encoded_upper": 100}, 1000, 10 ** 10, c.MEMORY_CAP, 0, 10 ** 10)


def test_hidden_temporary_and_failed_files_charge_disk(sandbox, monkeypatch):
    out, logs = c.owners()
    out.mkdir(parents=True)
    logs.mkdir(parents=True)
    (out / ".pending.tmp").write_bytes(b"a" * 13)
    (logs / "failed.json").write_bytes(b"b" * 17)
    assert c.disk_bytes((out, logs)) == 30
    monkeypatch.setattr(c, "DISK_CAP", c.META_RESERVE + 39)
    with pytest.raises(c.CapacityDenied):
        c.disk_admit(5, 5)
    assert (out / ".pending.tmp").exists()


def test_tiny_actual_artifact_apis_keep_separate_timings(sandbox):
    out, logs = c.owners()
    out.mkdir(parents=True)
    logs.mkdir(parents=True)
    result = c.codec_measure({"capacity_only": True, "fixture": [1, 2, 3]}, out, "tiny", float("inf"), 1000)
    assert len(result["records"]) == 3
    assert result["component_timings_are_separate_trials_not_additive_production_cost"]
    for pin in result["records"]:
        assert c.record(sandbox / pin["path"]) == pin
    with pytest.raises(FileExistsError):
        c.codec_measure({}, out, "tiny", float("inf"), 1000)


def test_synthetic_freeze_never_has_formal_identity():
    value = c.small_freeze([[.2] * 8 for _ in range(29)], 1)
    assert value["capacity_only"] and not value["scientifically_valid_freeze"]
    shape = value["shape_payload"]
    assert shape["kind"] != "B_freeze" and shape["manifest_sha256"] is None
    cells = shape["chunks"][0]["rows"][0]["cells"]
    assert len(cells) == 101 and cells[0]["coverage8"] == [.2] * 8
    cells[0]["coverage8"][0] = .9
    assert cells[1]["coverage8"][0] == .2


def test_source_cache_evicts_before_loading_and_drops_caller_reference(sandbox, monkeypatch):
    from experiments.sequential_vaccination_transition import streamed_grid as sg
    calls = []
    cache_seen = []
    real = sg.SourceRows
    class Seen(real):
        def __init__(self, *args):
            super().__init__(*args)
            cache_seen.append(self)
    def load(source, row):
        calls.append((row["total_index"], len(cache_seen[0]._rows)))
        return {"cells": [{} for _ in range(101)]}
    monkeypatch.setattr(sg, "SourceRows", Seen)
    monkeypatch.setattr(sg.src, "load_row", load)
    rows = [{"chunk_index": 1, "total_index": i, "row_id": str(i)} for i in (4, 5, 6, 7)]
    result = c.source_measure({"rows": rows, "chunk": 1, "indices": [4, 5, 6, 7], "row_pins": [{"sha256": "a" * 64}] * 4, "binding": {}, "seed_row_digests": {}})
    assert calls == [(4, 0), (5, 1), (6, 2), (7, 2)]
    assert [p["retained_cache_count"] for p in result["accesses"]] == [1, 2, 3, 3]
    assert cache_seen[0]._rows == {}


class FakeConnection:
    def __init__(self, incoming=()):
        self.incoming = list(incoming)
        self.sent = []
        self.closed = False
    def send_bytes(self, value): self.sent.append(value)
    def poll(self, timeout=0): return bool(self.incoming)
    def recv_bytes(self, limit):
        value = self.incoming.pop(0)
        assert len(value) <= limit
        return value
    def close(self): self.closed = True


class FakeSocket(FakeConnection):
    def __init__(self, incoming=b"", fragments=2):
        super().__init__()
        self.incoming = bytearray(incoming)
        self.fragments = fragments
        self.output = bytearray()
    def send(self, value):
        count = min(self.fragments, len(value))
        self.output.extend(value[:count])
        return count
    def setblocking(self, value): assert value is False
    def recv(self, count):
        count = min(count, self.fragments)
        value = bytes(self.incoming[:count])
        del self.incoming[:count]
        return value


def test_ipc_only_small_pin_payload_and_limit(monkeypatch):
    monkeypatch.setattr(c.select, "select", lambda r, w, e, t: (r, w, []))
    pipe = FakeSocket()
    size = c.send(pipe, {"type": "descriptor", "record": {"path": "small.json", "sha256": "a" * 64, "bytes": 12}}, float("inf"))
    assert size + 4 <= c.MAX_MESSAGE and len(pipe.output) == size + 4
    with pytest.raises(ValueError, match="too large"):
        c.send(pipe, {"history": "x" * (c.MAX_MESSAGE + 1)}, float("inf"))


def test_receive_shares_deadline():
    with pytest.raises(TimeoutError):
        c.receive(FakeConnection(), c.time.monotonic() - 1)


@pytest.mark.parametrize("reaps", [True, False])
def test_closure_owned_only_bounded_and_unknown_preserved(reaps):
    class Process:
        pid = 987
        alive = True
        exitcode = 0 if reaps else None
        actions = []
        def is_alive(self): return self.alive
        def join(self, timeout): self.actions.append(("join", timeout))
        def terminate(self): self.actions.append(("terminate",))
        def kill(self):
            self.actions.append(("kill",))
            self.alive = not reaps
        def close(self): self.actions.append(("close",))
    process, pipe = Process(), FakeConnection()
    stop = SimpleNamespace(set=lambda: None)
    result = c.close_owned(process, pipe, stop, c.time.monotonic() + 15)
    assert pipe.closed
    assert result["child_confirmed_closed"] is reaps
    assert result["unresolved_owned_process"] == (None if reaps else 987)
    assert len(result["closure_actions"]) == 3
    assert [a["wait_allowance"] for a in result["closure_actions"]] == [2, 5, 5]


def test_nonfinite_diagnostic_preserves_marker():
    result = c.diagnostic({"nan": float("nan"), "weird": object()})
    assert result["nan"]["unsupported_type"] == "float"
    assert result["weird"]["unsupported_type"] == "object"
    c.artifacts.canonical_json_bytes(result)


def test_existing_owner_fails_before_any_dispatch(sandbox, monkeypatch):
    out, logs = c.owners()
    out.mkdir(parents=True)
    monkeypatch.setattr(c, "plan_metadata", lambda *a: ({}, {}, []))
    monkeypatch.setattr(c, "validate_admission", lambda *a: {})
    monkeypatch.setattr(c, "supervise", lambda *a: pytest.fail("must never dispatch"))
    with pytest.raises(ValueError, match="already exists"):
        c.run({}, {})


def test_first_denial_stops_all_18_without_worker(sandbox, monkeypatch):
    plan = {"fixtures": [], "execution_limits": {}}
    monkeypatch.setattr(c, "plan_metadata", lambda *a: (plan, {"code_records": []}, []))
    monkeypatch.setattr(c, "validate_admission", lambda *a: {})
    monkeypatch.setattr(c, "setup_sources", lambda *a: ({}, [], []))
    for path in (c.SELF, c.TESTS, c.OLD_HELPER):
        file = sandbox / path
        file.parent.mkdir(parents=True, exist_ok=True)
        file.write_text("# tiny")
    monkeypatch.setattr(c, "phase_facts", lambda *a: {"graph_upper": c.MEMORY_CAP * 2, "encoded_upper": 10})
    monkeypatch.setattr(c, "supervise", lambda *a: pytest.fail("first forecast must deny"))
    pin = c.run({}, {})
    result = json.loads((sandbox / pin["path"]).read_bytes())
    assert result["status"] == "capacity_limited"
    assert result["executions"] == [] and len(result["not_attempted"]) == 17
    assert result["stopped"]["phase"]["index"] == 0


def test_no_numerical_or_old_capacity_entrypoint_calls():
    tree = ast.parse(Path(c.__file__).read_text())
    forbidden = {"minimize", "differential_evolution", "solve_stage", "audit_stage", "audit_final", "local_round", "rescue_round", "compute_chunk", "read_grid", "audit_chunk", "validate_B_freeze_inventory", "measure_load", "source_context", "StrictStage", "StrictEvaluation", "joint_terminal"}
    for node in ast.walk(tree):
        if isinstance(node, ast.Call):
            name = node.func.attr if isinstance(node.func, ast.Attribute) else node.func.id if isinstance(node.func, ast.Name) else None
            assert name not in forbidden
    assert "EpochBuilder" not in Path(c.__file__).read_text()


def admission(sandbox, monkeypatch):
    plan_pin = save(sandbox, c.PLAN_PATH, {"tiny": True})
    code = {}
    for key, path in (("runner", c.SELF), ("tests", c.TESTS), ("reused_helper", c.OLD_HELPER)):
        file = sandbox / path
        file.parent.mkdir(parents=True, exist_ok=True)
        file.write_text("# tiny mock source")
        code[key] = c.record(file)
    plan_review = save(sandbox, "plan_review.json", {"status": "pass_design_only", "error_count": 0, "plan_record": plan_pin})
    monkeypatch.setattr(c, "PLAN_REVIEW_SHA", plan_review["sha256"])
    code_review = save(sandbox, "code_review.json", {"status": "pass_software_only", "error_count": 0, "errors": [], "plan": plan_pin, **code})
    closed = save(sandbox, "closed.json", {"exit_code": 0, "closed": True})
    value = {"status": "ready_for_streaming_capacity_only", "error_count": 0, "errors": [], "plan": plan_pin, "production_ready": False, "resources_approved": False, "active_scientific_or_IO_sessions": [], "server_job_ids": [], "created_at_utc": datetime.now(timezone.utc).isoformat(), "plan_review": plan_review, "code_review": code_review, "closed_execution_records": [closed]}
    return plan_pin, value


def test_valid_tiny_admission_has_no_execution(sandbox, monkeypatch):
    plan, value = admission(sandbox, monkeypatch)
    pin = save(sandbox, "admission.json", value)
    assert c.validate_admission(pin, plan, c.MEMORY_CAP, float("inf")) == value
    assert not c.owners()[0].exists() and not c.owners()[1].exists()


@pytest.mark.parametrize("field,value", [("error_count", False), ("production_ready", True), ("resources_approved", True), ("active_scientific_or_IO_sessions", [123]), ("server_job_ids", [1]), ("closed_execution_records", []), ("created_at_utc", (datetime.now(timezone.utc) - timedelta(hours=1)).isoformat())])
def test_admission_rejects_scope_unknown_or_active(sandbox, monkeypatch, field, value):
    plan, gate = admission(sandbox, monkeypatch)
    gate[field] = value
    with pytest.raises(ValueError):
        c.validate_admission(save(sandbox, "admission.json", gate), plan, c.MEMORY_CAP, float("inf"))


def task_fixture(sandbox, monkeypatch):
    out, logs = c.owners()
    out.mkdir(parents=True)
    logs.mkdir(parents=True)
    code = []
    for i in range(13):
        code.append(save(sandbox, f"fake_code_{i}.json", {"i": i}))
    extras = []
    for path in (c.SELF, c.TESTS, c.OLD_HELPER):
        file = sandbox / path
        file.parent.mkdir(parents=True, exist_ok=True)
        file.write_text("# tiny")
        extras.append(c.record(file))
    candidate = save(sandbox, "candidate.json", {"code_records": code})
    plan_pin = save(sandbox, c.PLAN_PATH, {"fixtures": [], "execution_limits": {}, "software_candidate_record": candidate})
    monkeypatch.setattr(c, "PLAN_SHA", plan_pin["sha256"])
    admission_pin = save(sandbox, "admission.json", {"tiny": True})
    claim = save(sandbox, c.LOGS + "/claim.json", {"kind": "exclusive_streaming_capacity_claim", "plan": plan_pin, "admission": admission_pin, "retry_count": 0, "pid": c.os.getpid()})
    manifest = {"capacity_only": True, "production_ready": False, "resources_approved": False, "schedule": c.schedule(), "plan": plan_pin, "fixtures": [], "limits": {}, "launch_available": 32 * 1024 ** 3, "ceiling": c.MEMORY_CAP, "code_records": code + extras, "claim": claim, "admission": admission_pin}
    manifest_pin = save(sandbox, c.LOGS + "/manifest.json", manifest)
    phase = c.schedule()[0]
    forecast = c.forecast(phase, {"graph_upper": 1000, "encoded_upper": 1}, 10000, 10 ** 10, c.MEMORY_CAP, 0, 10 ** 10)
    fp = save(sandbox, c.LOGS + "/" + phase["name"] + ".forecast.json", {"phase": phase, "forecast": forecast})
    task = {"phase": phase, "manifest": manifest_pin, "ceiling": c.MEMORY_CAP, "forecast": forecast, "forecast_record": fp}
    return task


def test_task_exact_saved_forecast_and_manifest(sandbox, monkeypatch):
    task = task_fixture(sandbox, monkeypatch)
    pin = save(sandbox, c.LOGS + "/" + task["phase"]["name"] + ".task.json", task)
    assert c.validate_task(pin, c.MEMORY_CAP, float("inf"))[0] == task


@pytest.mark.parametrize("defect", ["arithmetic", "supported", "index_bool", "ceiling", "count", "foreign_forecast"])
def test_task_tampering_rejected(sandbox, monkeypatch, defect):
    task = task_fixture(sandbox, monkeypatch)
    if defect == "arithmetic": task["forecast"]["predicted_combined_bytes"] = 1
    if defect == "supported": task["forecast"]["supported"] = False
    if defect == "index_bool": task["phase"]["index"] = False
    if defect == "ceiling": task["ceiling"] += 1
    if defect == "count": task["phase"]["count"] = 2
    if defect == "foreign_forecast": task["forecast_record"] = task["manifest"]
    pin = save(sandbox, c.LOGS + "/" + task["phase"]["name"] + ".task.json", task)
    with pytest.raises(ValueError):
        c.validate_task(pin, c.MEMORY_CAP, float("inf"))


def test_fragmented_header_body_and_observer(monkeypatch):
    monkeypatch.setattr(c.select, "select", lambda r, w, e, t: (r, w, []))
    value = {"type": "descriptor", "index": 1}
    payload = pickle.dumps(value, protocol=5)
    sock = FakeSocket(c.struct.pack("!I", len(payload)) + payload, 1)
    observed = []
    actual, size = c.receive(sock, float("inf"), lambda: observed.append(1))
    assert actual == value and size == len(payload) and len(observed) == size + 4


@pytest.mark.parametrize("raw", [b"", b"\x00\x00", c.struct.pack("!I", 20) + b"ab"])
def test_partial_frame_eof_is_bounded(monkeypatch, raw):
    monkeypatch.setattr(c.select, "select", lambda r, w, e, t: (r, w, []))
    with pytest.raises(EOFError):
        c.receive(FakeSocket(raw), float("inf"))


def test_receive_oversized_frame_rejected_before_body(monkeypatch):
    monkeypatch.setattr(c.select, "select", lambda r, w, e, t: (r, w, []))
    with pytest.raises(ValueError, match="length"):
        c.receive(FakeSocket(c.struct.pack("!I", c.MAX_MESSAGE)), float("inf"))


def test_ipc_observer_exception_propagates_before_IO(monkeypatch):
    monkeypatch.setattr(c.select, "select", lambda *a: pytest.fail("observer should stop before I/O"))
    def fail(): raise c.CapacityDenied("observed cap")
    with pytest.raises(c.CapacityDenied):
        c.send(FakeSocket(), {}, float("inf"), fail)


def test_already_dead_child_is_joined_then_handle_closed():
    calls = []
    process = SimpleNamespace(pid=44, exitcode=0, is_alive=lambda: False, join=lambda timeout: calls.append("join"), close=lambda: calls.append("close"))
    result = c.close_owned(process, FakeSocket(), SimpleNamespace(set=lambda: None), c.time.monotonic() + 15)
    assert calls == ["join", "close"] and result["child_confirmed_closed"] and result["exit_code"] == 0


def test_no_started_pid_closed_without_fake_cpu_or_reap():
    calls = []
    process = SimpleNamespace(pid=None, close=lambda: calls.append("close"))
    result = c.close_owned(process, FakeSocket(), SimpleNamespace(set=lambda: None), c.time.monotonic() + 15)
    assert result["child_not_created"] and result["exit_code"] is None and result["owned_pid"] is None and calls == ["close"]


def test_child_parse_includes_parent_residency(sandbox, monkeypatch):
    monkeypatch.setattr(c.multiprocessing, "parent_process", lambda: SimpleNamespace(pid=88))
    seen = []
    def snapshot(psutil, pids):
        seen.append(pids)
        return {"processes": [{"pid": p, "rss": 900 * c.MiB, "private": 900 * c.MiB} for p in pids]}
    monkeypatch.setattr(c, "memory_snapshot", snapshot)
    pin = save(sandbox, "small.json", {})
    with pytest.raises(c.CapacityDenied):
        c.read_json(pin, 2 * 1024 ** 3, float("inf"))
    assert seen == [[88, c.os.getpid()]]


def test_compressed_raw_bound_before_stream_or_materialization(sandbox, monkeypatch):
    pin = {"path": "not_read.gz", "sha256": "a" * 64, "bytes": c.MEMORY_CAP}
    monkeypatch.setattr(c, "json_stream_info", lambda *a: pytest.fail("raw buffer already cannot fit"))
    with pytest.raises(c.CapacityDenied):
        c.read_json(pin, c.MEMORY_CAP, float("inf"))


def test_freeze_forecast_does_not_construct_target(monkeypatch):
    monkeypatch.setattr(c, "small_freeze", lambda *a: pytest.fail("forecast cannot allocate target"))
    value = c.phase_facts({"kind": "freeze", "count": 9}, {"coverages": [[.2] * 8 for _ in range(29)]}, c.MEMORY_CAP, float("inf"))
    assert value["cell_count"] == 909 and value["forecast_target_graph_constructed"] is False


def test_send_backpressure_obeys_same_deadline(monkeypatch):
    clock = [0.]
    def advance():
        clock[0] += .5
        return clock[0]
    monkeypatch.setattr(c.time, "monotonic", advance)
    monkeypatch.setattr(c.select, "select", lambda *a: ([], [], []))
    with pytest.raises(TimeoutError):
        c.send(FakeSocket(), {}, 2.)


def fake_supervisor(sandbox, monkeypatch, fails_start=False):
    out, logs = c.owners()
    out.mkdir(parents=True)
    logs.mkdir(parents=True)
    sockets = (FakeSocket(), FakeSocket())
    calls = []
    class Process:
        pid = None
        exitcode = 0
        def start(self):
            if fails_start: raise OSError("mock spawn failed")
            self.pid = 125
        def is_alive(self): return False
        def join(self, timeout): calls.append("join")
        def close(self): calls.append("close")
    context = SimpleNamespace(Event=lambda: SimpleNamespace(set=lambda: None), Process=lambda **kwargs: Process())
    monkeypatch.setattr(c.multiprocessing, "get_context", lambda name: context)
    monkeypatch.setattr(c.socket, "socketpair", lambda: sockets)
    monkeypatch.setattr(c, "ready", lambda *a: False)
    return logs, sockets, calls


def test_start_failure_retains_closed_handles_and_unknown_CPU(sandbox, monkeypatch):
    _, sockets, calls = fake_supervisor(sandbox, monkeypatch, True)
    result = c.supervise({"path": "mock"}, {"phase": c.schedule()[0], "ceiling": c.MEMORY_CAP}, c.time.monotonic() + 900)
    assert result["status"] == "stopped" and result["child_not_created"]
    assert result["worker_cpu_seconds"] is None and result["last_sampled_child_cpu_lower_bound"] is None
    assert result["process_handle_closed"] and all(s.closed for s in sockets) and calls == ["close"]


def test_corrupt_worker_receipt_keeps_execution_closure_and_costs(sandbox, monkeypatch):
    logs, sockets, calls = fake_supervisor(sandbox, monkeypatch)
    path = logs / (c.schedule()[0]["name"] + ".worker.json")
    path.write_text('{"incomplete":')
    result = c.supervise({"path": "mock"}, {"phase": c.schedule()[0], "ceiling": c.MEMORY_CAP}, c.time.monotonic() + 900)
    assert result["status"] == "stopped" and result["child_confirmed_closed"]
    assert result["worker_record"] == c.record(path) and result["worker_receipt_error"]
    assert result["worker_cpu_seconds"] is None and result["parent_cpu_seconds_including_monitor_and_IPC"] >= 0
    assert all(s.closed for s in sockets) and calls == ["join", "close"]


def test_fresh_prepayload_rechecks_available_not_saved_forecast(sandbox, monkeypatch):
    monkeypatch.setattr(FakePsutil, "virtual_memory", lambda: SimpleNamespace(available=100))
    result = c.prepayload_admission({"kind": "history"}, {"graph_upper": 100, "encoded_upper": 100}, c.MEMORY_CAP)
    assert not result["supported"] and "current_available_headroom" in result["reasons"]
    assert result["resident_scope"] == "parent_child_before_payload" and result["fresh_memory_sample"]
