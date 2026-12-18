"""Pure mocks for the separately admitted, owner-local inspection artifact."""
import base64
import datetime
from copy import deepcopy
import importlib.util
import io
import json
import os
from pathlib import Path
from types import SimpleNamespace

import pytest

REPO = Path(__file__).resolve().parents[1]
OWNER = REPO / "exploration_pipeline/logs/sequential_vaccination_transition_preparation/v1/target_facts_v1"
if not (OWNER / "collect.py").is_file():
    pytest.skip("optional owner-local inspection artifact is absent", allow_module_level=True)
spec = importlib.util.spec_from_file_location("target_facts_test_collector", OWNER / "collect.py")
c = importlib.util.module_from_spec(spec)
spec.loader.exec_module(c)
p = c.payload
launcher_spec = importlib.util.spec_from_file_location("target_facts_test_launcher", OWNER / "launch_admitted.py")
l = importlib.util.module_from_spec(launcher_spec)
launcher_spec.loader.exec_module(l)
SHA, PSHA = "a" * 64, "b" * 64
FACTS = [
    p.encoded({"uid": 21735, "euid": 21735, "gid": 1003, "egid": 1003, "supplementary_gids": [1003, 2000]}) + b"\n",
    p.encoded({"requested_name": "bscc-t6_all", "resolved_name": "bscc-t6_all", "gid": 2000}) + b"\n",
    b"normal||\n",
]


@pytest.fixture(autouse=True)
def deny_real_processes(monkeypatch):
    monkeypatch.setattr(c.subprocess, "Popen", lambda *a, **k: pytest.fail("real process prohibited"))
    monkeypatch.setattr(p, "ABORT_REQUESTED", False)
    monkeypatch.setattr(l.threading, "Timer", lambda *a, **k: pytest.fail("real timer prohibited"))


def result(raw, **changes):
    return {"status": "complete", "returncode": 0, "output_complete": True, "overflow": False, "owned_group_closed": True, "observed_at_utc": "2026-11-02T07:00:00+00:00", "elapsed_seconds": 0.01, "stdout": raw, "stderr": b"", **changes}


def envelope(rows=None, request_sha=SHA, payload_sha=PSHA):
    rows = rows or [result(raw) for raw in FACTS]
    return p.run_batch(request_sha, payload_sha, lambda argv, deadline: rows[[a for _, a in p.QUERIES].index(argv)])


def transport(value=None, **changes):
    raw = p.serialize_final(value or envelope())
    return {"status": "complete", "returncode": 0, "output_complete": True, "overflow": False, "local_client_handle_closed": True, "observed_at_utc": "2026-11-02T07:00:00+00:00", "elapsed_seconds": 1, "stdout": p.FRAME.encode() + raw + b"\n", "stderr": b"", **changes}


def test_queries_and_budgets_exactly_match_reviewed_plan():
    request = c.make_request()
    assert request["remote_calls_max"] == 1
    assert request["queries"] == [{"id": key, "argv": argv} for key, argv in p.QUERIES]
    assert request["budgets"]["per_command_termination_grace_seconds"] == 1
    assert request["budgets"]["normal_final_json_budget_sum_bytes"] == 45080
    assert request["local_capture_seconds"] + request["local_cleanup_seconds_reserved"] == 35
    assert request["source_records"][0] == c.record(OWNER / "collect.py")


def test_request_template_is_acyclic_and_fixed_transport():
    raw = c.bounded_read(OWNER / "remote_payload.py", c.SOURCE_CAP)
    argv = c.client_argv(SHA, raw)
    assert argv[:6] == c.CLIENT_PREFIX and len(argv) == 7
    assert argv[6].startswith("timeout --signal=TERM --kill-after=2s 24s /bin/sh -c ")
    assert "REQUEST_SHA256" in c.client_argv("REQUEST_SHA256", raw)[6]
    assert SHA in argv[6] and c.digest(raw) in argv[6]
    assert "base64.b64decode" in argv[6] and " && exec " in argv[6]
    assert len(c.subprocess.list2cmdline(argv)) <= 30000


@pytest.mark.parametrize("raw", [b"normal|cpu=1,cpu=2|\n", b"normal|bogus=2|\n", b"other||\n", b"normal|||\n", b"normal||\nnormal||\n", b"normal|cpu=1K|\n", b"normal|mem=|\n"])
def test_qos_unknown_or_ambiguous_never_becomes_blank(raw):
    with pytest.raises(ValueError):
        p.parse_fact("normal_qos_per_node_limit", raw)


def test_qos_nonempty_is_observed_not_admitted():
    fact = p.parse_fact("normal_qos_per_node_limit", b"normal|cpu=12,mem=4G,gres/gpu:a100=1|\n")
    assert fact["max_tres_per_node"]["mem"] == "4G"
    assert fact["effective_resources_unlimited"] is False


@pytest.mark.parametrize("changes", [{"supplementary_gids": [1, 1]}, {"supplementary_gids": list(range(65))}, {"uid": True}, {"gid": -1}])
def test_identity_strict_integers_and_cardinality(changes):
    value = json.loads(FACTS[0]); value.update(changes)
    with pytest.raises(ValueError):
        p.parse_fact("numeric_login_identity", p.encoded(value))


def test_uid_mismatch_stops_batch_without_fallback():
    bad = json.loads(FACTS[0]); bad["uid"] = 999
    calls = []
    value = p.run_batch(SHA, PSHA, lambda argv, deadline: (calls.append(argv) or result(p.encoded(bad))))
    assert len(calls) == 1 and len(value["rows"]) == 1
    assert value["stop_reason"] == "unexpected_login_identity" and value["rows"][0]["fact"] is None
    c.validate_rows(value)


def test_group_closure_unknown_stops_remaining_queries():
    rows = [result(FACTS[0], status="closure_unknown", output_complete=False, owned_group_closed=False)]
    value = envelope(rows)
    assert len(value["rows"]) == 1 and value["remote_owned_commands_closed"] is False
    assert value["stop_reason"] == "owned_command_closure_unknown"
    c.validate_rows(value)


def test_failed_independent_row_does_not_invent_fact_or_retry():
    value = envelope([result(FACTS[0]), result(b"", returncode=1, stderr=b"RPC unavailable"), result(FACTS[2])])
    assert len(value["rows"]) == 3 and value["rows"][1]["fact"] is None
    assert value["login_membership_witness"] is None
    c.validate_rows(value)


def test_complete_bound_frame_and_client_warning_preserved():
    cap = transport()
    cap["stdout"] = b"Warning: Permanently added target to known hosts.\n" + cap["stdout"]
    value, notes = c.validate_transport(cap, SHA, PSHA)
    assert value["login_membership_witness"] is True
    assert value["controller_membership_proven"] is False
    assert notes["existing_client_known_host_warning_observed"] is True
    assert notes["raw_transport_preserved"] is True


@pytest.mark.parametrize("warning", [b"E402", b"E304", b"Please login", b"Are you sure you want to continue connecting (yes/no)?", b"Host key verification failed"])
def test_auth_or_manual_host_prompt_rejects_even_complete_frame(warning):
    with pytest.raises(ValueError, match="authentication"):
        c.validate_transport(transport(stderr=warning), SHA, PSHA)


@pytest.mark.parametrize("change", ["missing", "duplicate", "partial", "wrongpin", "overflow", "nonzero"])
def test_missing_or_unbound_final_never_implies_remote_closure(change):
    cap = transport()
    if change == "missing": cap["stdout"] = b"client ended\n"
    if change == "duplicate": cap["stdout"] *= 2
    if change == "partial": cap["stdout"] = cap["stdout"][:-1]
    if change == "wrongpin": cap = transport(envelope(request_sha="c"*64))
    if change == "overflow": cap.update(status="overflow", overflow=True, output_complete=False)
    if change == "nonzero": cap["returncode"] = 1
    with pytest.raises(ValueError):
        c.validate_transport(cap, SHA, PSHA)


@pytest.mark.parametrize("change", ["hash", "argv", "fact", "bool", "duplicatekey", "base64", "timestamp", "elapsed", "overtime"])
def test_remote_raw_and_control_are_verified_not_trusted(change):
    value = envelope()
    row = value["rows"][0]
    if change == "hash": row["stdout_sha256"] = "0"*64
    if change == "argv": row["argv"] = ["id", "-Gn"]
    if change == "fact": row["fact"]["gid"] = 888
    if change == "bool": row["output_complete"] = 1
    if change == "base64": row["stdout_b64"] += "!"
    if change == "timestamp": row["observed_at_utc"] = "2026-11-02T07:00:00"
    if change == "elapsed": row["elapsed_seconds"] = -1
    if change == "overtime": row["elapsed_seconds"] = 7.001
    cap = transport(value)
    if change == "duplicatekey": cap["stdout"] = cap["stdout"].replace(b'"batch_complete":true', b'"batch_complete":true,"batch_complete":true')
    with pytest.raises((ValueError, TypeError)):
        c.validate_transport(cap, SHA, PSHA)


def test_component_failure_uses_small_no_fact_envelope():
    value = envelope()
    value["rows"][0]["fact"] = "x" * 9000
    raw = p.serialize_final(value)
    failure = p.strict_json(raw)
    assert len(raw) <= 4096 and failure["complete"] is False
    assert failure["accepted_facts"] == [] and failure["raw_evidence_available"] is False
    checked, _ = c.validate_transport(transport(stdout=p.FRAME.encode()+raw+b"\n"), SHA, PSHA)
    assert checked == failure


class Clock:
    now = 0.0
    def monotonic(self): return self.now
    def sleep(self, seconds): self.now += seconds


class Pipe:
    def __init__(self, number): self.number, self.closed = number, False
    def fileno(self): return self.number
    def close(self): self.closed = True


class Process:
    def __init__(self, clock, wait_times_out=False):
        self.pid, self.returncode, self.clock, self.wait_times_out = 421, None, clock, wait_times_out
        self.stdout, self.stderr, self.actions = Pipe(1), Pipe(2), []
    def wait(self, timeout):
        self.actions.append(("wait", timeout))
        if self.wait_times_out:
            self.clock.sleep(timeout)
            raise c.subprocess.TimeoutExpired("mock", timeout)
        self.returncode = 0 if not any(a[0] in ("terminate", "kill") for a in self.actions) else -15
        return self.returncode
    def terminate(self): self.actions.append(("terminate",))
    def kill(self): self.actions.append(("kill",))


class Selector:
    def __init__(self): self.items = {}
    def register(self, pipe, event, name): self.items[pipe] = SimpleNamespace(fileobj=pipe, data=name)
    def unregister(self, pipe): del self.items[pipe]
    def get_map(self): return self.items
    def select(self, timeout): return [(item, 1) for item in list(self.items.values())]
    def close(self): pass


def setup_remote(monkeypatch, stdout=b"", stderr=b"", timeout=False):
    clock, buffers = Clock(), {1: bytearray(stdout), 2: bytearray(stderr)}
    process = Process(clock, timeout)
    monkeypatch.setattr(p.time, "monotonic", clock.monotonic)
    monkeypatch.setattr(p.time, "sleep", clock.sleep)
    monkeypatch.setattr(p.subprocess, "Popen", lambda *a, **k: process)
    monkeypatch.setattr(p.selectors, "DefaultSelector", Selector)
    monkeypatch.setattr(p.os, "set_blocking", lambda *a: None)
    monkeypatch.setattr(p, "group_exists", lambda proc: False)
    monkeypatch.setattr(p.os, "killpg", lambda pid, sig: process.actions.append(("signal", sig)), raising=False)
    monkeypatch.setattr(p.signal, "SIGKILL", 9, raising=False)
    def read(fd, count):
        value = bytes(buffers[fd][:count]); del buffers[fd][:count]; return value
    monkeypatch.setattr(p.os, "read", read)
    return clock, process


def test_remote_capture_before_append_combined_cap_and_cleanup(monkeypatch):
    clock, process = setup_remote(monkeypatch, b"x"*8192, b"z")
    value = p.capture(["mock"], 24)
    assert len(value["stdout"])+len(value["stderr"]) == 8192
    assert value["overflow"] is True and value["output_complete"] is False
    assert value["returncode"] == 0 and value["owned_group_closed"] is True
    assert any(action[0] == "signal" for action in process.actions)


def test_remote_timeout_and_total_cleanup_reserve(monkeypatch):
    clock, process = setup_remote(monkeypatch, timeout=True)
    value = p.capture(["mock"], 24)
    assert value["status"] == "timeout" and value["owned_group_closed"] is False
    assert 6 <= clock.now <= 7.000001
    assert [a[1] for a in process.actions if a[0] == "signal"] == [p.signal.SIGTERM, p.signal.SIGKILL]
    assert value["elapsed_seconds"] == clock.now and value["observed_at_utc"].endswith("+00:00")


def test_selector_setup_failure_still_cleans_owned_child(monkeypatch):
    clock, process = setup_remote(monkeypatch)
    monkeypatch.setattr(p.selectors, "DefaultSelector", lambda: (_ for _ in ()).throw(OSError("mock descriptor exhaustion")))
    value = p.capture(["mock"], 24)
    assert value["status"] == "capture_failure" and value["owned_group_closed"] is True
    assert any(a[0] == "signal" for a in process.actions)


def test_reaped_group_unknown_is_never_signalled(monkeypatch):
    clock, process = setup_remote(monkeypatch)
    monkeypatch.setattr(p, "group_exists", lambda proc: True)
    value = p.capture(["mock"], 24)
    assert value["status"] == "closure_unknown"
    assert not any(a[0] == "signal" for a in process.actions)
    assert p.close_owned(process, 10, 0.5) is False
    assert not any(a[0] == "signal" for a in process.actions)


def test_sigterm_flag_safe_before_capture_setup_and_after_wait(monkeypatch):
    clock, process = setup_remote(monkeypatch)
    p.request_abort(p.signal.SIGTERM, None)
    value = p.capture(["mock"], 24)
    assert value["status"] == "batch_aborted" and value["owned_group_closed"] is True
    assert process.returncode is not None


@pytest.mark.parametrize("when", ["creation", "selector", "reaped_wait"])
def test_sigterm_at_process_setup_or_reaping_never_signals_reused_id(monkeypatch, when):
    clock, process = setup_remote(monkeypatch, FACTS[0])
    if when == "creation":
        def spawn(*a, **k): p.request_abort(15, None); return process
        monkeypatch.setattr(p.subprocess, "Popen", spawn)
    if when == "selector":
        def select(): p.request_abort(15, None); return Selector()
        monkeypatch.setattr(p.selectors, "DefaultSelector", select)
    if when == "reaped_wait":
        original = process.wait
        def wait(timeout):
            returned = original(timeout)
            p.request_abort(15, None)
            return returned
        monkeypatch.setattr(process, "wait", wait)
    value = p.run_batch(SHA, PSHA, p.capture)
    assert value["stop_reason"] == "batch_aborted" and len(value["rows"]) == 1
    if when == "reaped_wait": assert not any(a[0] == "signal" for a in process.actions)


def test_sigterm_during_final_encoding_never_emits_complete_batch(monkeypatch):
    value, output = envelope(), io.BytesIO()
    original = p.serialize_final
    def serialize(value):
        p.request_abort(15, None)
        return original(value)
    monkeypatch.setattr(p.signal, "signal", lambda *a: None)
    monkeypatch.setattr(p.os, "getcwd", lambda: p.ROOT)
    monkeypatch.setattr(p.sys, "argv", ["mock", SHA, PSHA])
    monkeypatch.setattr(p.sys, "stdout", SimpleNamespace(buffer=output))
    monkeypatch.setattr(p, "run_batch", lambda *a: value)
    monkeypatch.setattr(p, "serialize_final", serialize)
    p.main()
    raw = output.getvalue()
    emitted = p.strict_json(raw[len(p.FRAME):-1])
    assert emitted["batch_complete"] is False and emitted["stop_reason"] == "batch_aborted"


def setup_local(monkeypatch, pieces, timeout=False):
    clock, process = Clock(), None
    process = Process(clock, timeout)
    monkeypatch.setattr(c.time, "monotonic", clock.monotonic)
    monkeypatch.setattr(c.time, "sleep", clock.sleep)
    calls = []
    def popen(argv, **kwargs): calls.append((argv, kwargs)); return process
    monkeypatch.setattr(c.subprocess, "Popen", popen)
    def read(pipe, cap):
        data = pieces[pipe.number]
        if data is None: return None
        value = data[:cap]; pieces[pipe.number] = data[cap:]; return value
    monkeypatch.setattr(c, "read_available", read)
    return clock, process, calls


def test_local_capture_is_binary_single_handle_and_bounded(monkeypatch):
    clock, process, calls = setup_local(monkeypatch, {1: b"x"*c.LOCAL_CAP, 2: b"y"})
    value = c.capture_client(["mock"])
    assert value["status"] == "overflow" and len(value["stdout"])+len(value["stderr"]) == c.LOCAL_CAP
    assert value["local_client_handle_closed"] is True and len(calls) == 1
    assert calls[0][1]["bufsize"] == 0 and calls[0][1]["stdin"] == c.subprocess.DEVNULL


def test_local_35s_includes_cleanup_and_does_not_claim_remote(monkeypatch):
    clock, process, calls = setup_local(monkeypatch, {1: None, 2: None}, timeout=True)
    value = c.capture_client(["mock"])
    assert 33 <= clock.now <= 35.000001 and value["local_client_handle_closed"] is False
    assert [a[0] for a in process.actions if a[0] != "wait"] == ["terminate", "kill"]
    assert "remote_closure" not in value and len(calls) == 1


def test_local_peek_uses_64bit_handle_and_never_reads_unavailable_bytes(monkeypatch):
    import ctypes
    import msvcrt
    from ctypes import wintypes
    calls = []
    class Peek:
        def __call__(self, handle, data, size, read, available, remaining):
            assert handle.value == 2**40+7
            ctypes.cast(available, ctypes.POINTER(wintypes.DWORD))[0] = 3
            calls.append((self.argtypes, self.restype))
            return 1
    peek = Peek()
    monkeypatch.setattr(c.ctypes, "WinDLL", lambda *a, **k: SimpleNamespace(PeekNamedPipe=peek))
    monkeypatch.setattr(msvcrt, "get_osfhandle", lambda fd: 2**40+7)
    monkeypatch.setattr(c.os, "read", lambda fd, count: (calls.append(count) or b"abc"[:count]))
    assert c.read_available(Pipe(1), 4096) == b"abc"
    assert calls[-1] == 3 and peek.argtypes[0] is wintypes.HANDLE


def test_blocking_process_creation_is_detected_not_claimed_within_35s(monkeypatch):
    clock, process, calls = setup_local(monkeypatch, {1: b"", 2: b""})
    def late_spawn(*args, **kwargs): clock.sleep(40); return process
    monkeypatch.setattr(c.subprocess, "Popen", late_spawn)
    value = c.capture_client(["mock"])
    assert value["elapsed_seconds"] == 40 and value["status"] == "timeout"
    assert value["local_client_handle_closed"] is False
    with pytest.raises(ValueError): c.validate_transport(value, SHA, PSHA)


def local_fixture(monkeypatch, tmp_path):
    repo = tmp_path / "repo"
    owner = repo / c.OWNER_REL; owner.mkdir(parents=True)
    monkeypatch.setattr(c, "REPO", repo); monkeypatch.setattr(c, "OWNER", owner)
    (owner / "collect.py").write_bytes(b"collector fixture")
    (owner / "remote_payload.py").write_bytes(b"payload fixture")
    (owner / "launch_admitted.py").write_bytes(b"launcher fixture")
    request = {"source_records": [c.record(owner / "collect.py"), c.record(owner / "remote_payload.py"), c.record(owner / "launch_admitted.py")]}
    monkeypatch.setattr(c, "make_request", lambda: deepcopy(request))
    (owner / "request.candidate.json").write_bytes(p.encoded(request)+b"\n")
    rr = c.record(owner / "request.candidate.json")
    review = {"kind": "sequential_target_fact_collector_review", "status": "pass", "error_count": 0, "request_record": rr, "source_records": request["source_records"]}
    (owner / "independent_review.json").write_bytes(p.encoded(review))
    admission = {"kind": "sequential_target_fact_execution_admission", "status": "admitted_once", "root_admission": True, "remote_calls_max": 1, "request_record": rr, "independent_review_record": c.record(owner / "independent_review.json"), "client_argv_sha256": c.digest(p.encoded(c.client_argv(rr["sha256"], b"payload fixture"))), "host_fallback_launcher_record": request["source_records"][2]}
    (owner / "admission.json").write_bytes(p.encoded(admission))
    return owner, request, rr, admission


def write_arm(owner, rr, admission, **changes):
    now = datetime.datetime.now(datetime.timezone.utc)
    value = {"kind": "target_fact_host_fallback", "status": "armed", "deadline_seconds": 45, "collector_pid": os.getpid(), "request_record": rr, "admission_record": c.record(owner / "admission.json"), "launcher_record": admission["host_fallback_launcher_record"], "armed_at_utc": now.isoformat(), "deadline_at_utc": (now+datetime.timedelta(seconds=45)).isoformat(), **changes}
    (owner / "host_fallback_armed.json").write_bytes(p.encoded(value))


def test_single_exclusive_owner_claim_precedes_launch_and_prevents_retry(monkeypatch, tmp_path):
    owner, request, rr, admission = local_fixture(monkeypatch, tmp_path)
    write_arm(owner, rr, admission)
    calls = []
    def capture(argv):
        assert (owner / "execution.claim.json").is_file()
        calls.append(argv)
        return transport(envelope(request_sha=rr["sha256"], payload_sha=request["source_records"][1]["sha256"]))
    monkeypatch.setattr(c, "capture_client", capture)
    closure = c.execute_once()
    assert len(calls) == 1 and closure["path"].endswith("closure.json")
    saved = p.strict_json((owner / "result.json").read_bytes())
    assert len(saved["accepted_facts"]) == 3 and saved["resource_admission"] is False
    with pytest.raises(FileExistsError): c.execute_once()
    assert len(calls) == 1


def test_transport_failure_persists_unknown_no_retry(monkeypatch, tmp_path):
    owner, request, rr, admission = local_fixture(monkeypatch, tmp_path)
    write_arm(owner, rr, admission)
    calls = []
    monkeypatch.setattr(c, "capture_client", lambda argv: (calls.append(argv) or transport(stdout=b"E402 login required\n", returncode=1)))
    c.execute_once()
    saved = p.strict_json((owner / "result.json").read_bytes())
    assert saved["accepted_facts"] == [] and saved["remote_closure"] == "unknown"
    assert len(calls) == 1 and (owner / "client.stdout.bin").read_bytes() == b"E402 login required\n"


@pytest.mark.parametrize("field", ["request_record", "client_argv_sha256", "root_admission", "review"])
def test_stale_or_missing_separate_admission_refuses_before_claim(monkeypatch, tmp_path, field):
    owner, request, rr, admission = local_fixture(monkeypatch, tmp_path)
    if field == "request_record": admission[field] = {**rr, "sha256": "0"*64}
    if field == "client_argv_sha256": admission[field] = "0"*64
    if field == "root_admission": admission[field] = False
    if field == "review": (owner / "independent_review.json").write_bytes(b"{}")
    (owner / "admission.json").write_bytes(p.encoded(admission))
    with pytest.raises(ValueError): c.execute_once()
    assert not (owner / "execution.claim.json").exists()


def test_persisted_claim_readback_failure_does_not_launch(monkeypatch, tmp_path):
    owner, request, rr, admission = local_fixture(monkeypatch, tmp_path)
    write_arm(owner, rr, admission)
    original = c.bounded_read
    def read(path, cap): return b"bad" if path.name == "execution.claim.json" else original(path, cap)
    monkeypatch.setattr(c, "bounded_read", read)
    monkeypatch.setattr(c, "capture_client", lambda argv: pytest.fail("must not launch"))
    with pytest.raises(ValueError, match="persisted"): c.execute_once()
    assert (owner / "execution.claim.json").exists()


def test_direct_collector_without_arm_exits_after_five_seconds_without_connection(monkeypatch, tmp_path):
    owner, request, rr, admission = local_fixture(monkeypatch, tmp_path)
    clock = Clock()
    monkeypatch.setattr(c.time, "monotonic", clock.monotonic)
    monkeypatch.setattr(c.time, "sleep", clock.sleep)
    with pytest.raises(ValueError, match="not armed"): c.execute_once()
    assert clock.now == pytest.approx(5) and not (owner / "execution.claim.json").exists()


@pytest.mark.parametrize("change", ["pid", "request", "launcher", "admission", "stale", "future"])
def test_arm_must_be_current_exact_owner_and_have_35_seconds_remaining(monkeypatch, tmp_path, change):
    owner, request, rr, admission = local_fixture(monkeypatch, tmp_path)
    changes = {}
    if change == "pid": changes["collector_pid"] = os.getpid()+1
    if change == "request": changes["request_record"] = {**rr, "sha256": "c"*64}
    if change == "launcher": changes["launcher_record"] = {**request["source_records"][2], "sha256": "c"*64}
    if change == "admission": changes["admission_record"] = {"sha256": "c"*64}
    if change in ("stale", "future"):
        now = datetime.datetime.now(datetime.timezone.utc)+datetime.timedelta(seconds=-11 if change == "stale" else 2)
        changes.update(armed_at_utc=now.isoformat(), deadline_at_utc=(now+datetime.timedelta(seconds=45)).isoformat())
    write_arm(owner, rr, admission, **changes)
    with pytest.raises(ValueError): c.execute_once()
    assert not (owner / "execution.claim.json").exists()


def test_launcher_arms_owned_handle_timer_before_atomic_arm_publication(monkeypatch, tmp_path):
    owner, request, rr, admission = local_fixture(monkeypatch, tmp_path)
    monkeypatch.setattr(l, "c", c); monkeypatch.setattr(l, "OWNER", owner)
    monkeypatch.setattr(l, "sys", SimpleNamespace(executable=str(c.REPO / ".conda-env/python.exe")))
    # Exact-path link semantics are mocked; no installed filesystem capability probe.
    def link(source, destination):
        assert not destination.exists()
        ready = p.strict_json(source.read_bytes())
        assert ready["status"] == "armed" and ready["collector_pid"] == 421
        with destination.open("xb") as stream: stream.write(source.read_bytes())
    monkeypatch.setattr(l.os, "link", link)
    events, timers = [], []
    class Timer:
        def __init__(self, seconds, action): self.action = action; assert seconds == 45; timers.append(self)
        def start(self): events.append("timer_started")
        def cancel(self): events.append("timer_cancelled")
        def join(self, timeout): assert timeout == 1
        def is_alive(self): return False
    monkeypatch.setattr(l.threading, "Timer", Timer)
    process = Process(Clock())
    def capture(argv, **options):
        assert (owner / "launcher.claim.json").is_file()
        assert options["seconds"] == 50 and options["cleanup_seconds"] == 2
        options["created_callback"](process)
        assert events == ["timer_started"]
        assert (owner / "host_fallback_armed.json").read_bytes() == (owner / ".host_fallback_armed.json.publishing.tmp").read_bytes()
        timers[0].action()
        assert process.actions == [("kill",)]
        return transport(stdout=b"", returncode=1)
    monkeypatch.setattr(c, "capture_client", capture)
    result = l.launch_once()
    saved = p.strict_json((owner / "launcher.closure.json").read_bytes())
    assert saved["fallback_timer_fired"] is True and saved["remote_closure"] == "unknown"
    assert result["path"].endswith("launcher.closure.json") and events[-1] == "timer_cancelled"
    with pytest.raises(FileExistsError): l.launch_once()


@pytest.mark.parametrize("raises", [False, True])
def test_early_launcher_capture_failure_keeps_already_armed_fallback(monkeypatch, tmp_path, raises):
    owner, request, rr, admission = local_fixture(monkeypatch, tmp_path)
    monkeypatch.setattr(l, "c", c); monkeypatch.setattr(l, "OWNER", owner)
    monkeypatch.setattr(l, "sys", SimpleNamespace(executable=str(c.REPO / ".conda-env/python.exe")))
    monkeypatch.setattr(l.os, "link", lambda source, destination: destination.write_bytes(source.read_bytes()))
    events = []
    class Timer:
        def __init__(self, seconds, action): self.action = action
        def start(self): events.append("start")
        def cancel(self): pytest.fail("unknown collector must retain fallback")
        def join(self, timeout):
            assert 40 < timeout <= 50
            events.append("join_original_deadline"); self.action()
        def is_alive(self): return False
    monkeypatch.setattr(l.threading, "Timer", Timer)
    process = Process(Clock())
    def capture(argv, **options):
        options["created_callback"](process)
        if raises: raise OSError("mock cleanup failure")
        return transport(status="capture_failure", stdout=b"", local_client_handle_closed=False)
    monkeypatch.setattr(c, "capture_client", capture)
    l.launch_once()
    value = p.strict_json((owner / "launcher.closure.json").read_bytes())
    assert events == ["start", "join_original_deadline"] and process.actions == [("kill",)]
    assert value["fallback_timer_fired"] and value["remote_closure"] == "unknown"
    assert value["capture_evidence_available"] is not raises


def test_late_process_creation_never_arms_or_connects(monkeypatch, tmp_path):
    owner, request, rr, admission = local_fixture(monkeypatch, tmp_path)
    monkeypatch.setattr(l, "c", c); monkeypatch.setattr(l, "OWNER", owner)
    monkeypatch.setattr(l, "sys", SimpleNamespace(executable=str(c.REPO / ".conda-env/python.exe")))
    clock = Clock(); monkeypatch.setattr(l.time, "monotonic", clock.monotonic)
    def capture(argv, **options):
        clock.sleep(6)
        options["created_callback"](Process(clock))
        pytest.fail("late handle must refuse arm")
    monkeypatch.setattr(c, "capture_client", capture)
    l.launch_once()
    assert not (owner / "host_fallback_armed.json").exists()
    assert not (owner / "execution.claim.json").exists()
    value = p.strict_json((owner / "launcher.closure.json").read_bytes())
    assert value["remote_closure"] == "unknown" and value["capture_evidence_available"] is False


def test_uncompleted_timer_stays_unknown_and_is_not_disarmed(monkeypatch, tmp_path):
    owner, request, rr, admission = local_fixture(monkeypatch, tmp_path)
    monkeypatch.setattr(l, "c", c); monkeypatch.setattr(l, "OWNER", owner)
    monkeypatch.setattr(l, "sys", SimpleNamespace(executable=str(c.REPO / ".conda-env/python.exe")))
    monkeypatch.setattr(l.os, "link", lambda source, destination: destination.write_bytes(source.read_bytes()))
    class Timer:
        def __init__(self, seconds, action): pass
        def start(self): assert self.daemon is False
        def cancel(self): pytest.fail("must retain timer")
        def join(self, timeout): assert timeout <= 50
        def is_alive(self): return True
    monkeypatch.setattr(l.threading, "Timer", Timer)
    def capture(argv, **options):
        options["created_callback"](Process(Clock()))
        return transport(stdout=b"", local_client_handle_closed=False, status="capture_failure")
    monkeypatch.setattr(c, "capture_client", capture)
    l.launch_once()
    value = p.strict_json((owner / "launcher.closure.json").read_bytes())
    assert value["exceptional_host_timing_unknown"] and not value["fallback_thread_completion_observed"]
    assert value["collector_closure_record"] is None and value["remote_closure"] == "unknown"


def test_mock_launcher_to_collector_to_validated_final_chain(monkeypatch, tmp_path):
    owner, request, rr, admission = local_fixture(monkeypatch, tmp_path)
    monkeypatch.setattr(l, "c", c); monkeypatch.setattr(l, "OWNER", owner)
    monkeypatch.setattr(l, "sys", SimpleNamespace(executable=str(c.REPO / ".conda-env/python.exe")))
    monkeypatch.setattr(l.os, "link", lambda source, destination: destination.write_bytes(source.read_bytes()))
    actions = []
    class Timer:
        def __init__(self, seconds, action): assert seconds == 45
        def start(self): actions.append("armed")
        def cancel(self): actions.append("cancelled_after_closure")
        def join(self, timeout): assert timeout == 1
        def is_alive(self): return False
    monkeypatch.setattr(l.threading, "Timer", Timer)
    process = Process(Clock()); process.pid = os.getpid()
    def capture(argv, **options):
        options["created_callback"](process)
        with monkeypatch.context() as inner:
            inner.setattr(c, "capture_client", lambda argv: transport(envelope(request_sha=rr["sha256"], payload_sha=request["source_records"][1]["sha256"])))
            c.execute_once()
        return transport(stdout=b"collector closure record\n")
    monkeypatch.setattr(c, "capture_client", capture)
    l.launch_once()
    value = p.strict_json((owner / "launcher.closure.json").read_bytes())
    assert actions == ["armed", "cancelled_after_closure"]
    assert value["collector_closure_record"] == c.record(owner / "closure.json")
    assert value["remote_closure"] == "see_verified_collector_closure"
