"""Independent C launcher gates using tiny owned files and mocked processes only."""
from copy import deepcopy
import importlib.util
from pathlib import Path
from types import SimpleNamespace

import pytest

from experiments.sequential_vaccination_transition import artifacts, configuration

REAL_ROOT = configuration.ROOT
WRAPPER = REAL_ROOT / "exploration_pipeline/logs/sequential_vaccination_transition_preparation/v1/launch_C_rounds_29cells.py"
LOG_REL = "exploration_pipeline/logs/sequential_vaccination_transition_preparation/v1"
OUT_REL = "exploration_pipeline/outputs/sequential_vaccination_transition_preparation/v1/C_rounds_29cells"


@pytest.fixture
def launch(tmp_path, monkeypatch):
    spec = importlib.util.spec_from_file_location("_C_launch_independent_review", WRAPPER)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    root = tmp_path / "repo"
    log = root / LOG_REL
    log.mkdir(parents=True)
    wrapper = log / WRAPPER.name
    wrapper.write_bytes(WRAPPER.read_bytes())
    python = root / ".conda-env/python.exe"
    python.parent.mkdir()
    python.write_bytes(b"mock interpreter; never executed")
    monkeypatch.setattr(configuration, "ROOT", root)
    for key, value in {"ROOT": root, "LOG": log, "OUTPUT": root / OUT_REL, "REVIEW": log / "C_rounds_launch_wrapper_review.json", "__file__": str(wrapper)}.items():
        monkeypatch.setattr(module, key, value)
    monkeypatch.setattr(module.sys, "executable", str(python))
    monkeypatch.setattr(module, "active_studies", lambda: [])
    state = SimpleNamespace(calls=[], result=0, popen_failure=None, wait_failure=None, poll_result=None, module=module, root=root, log=log)
    code_path = root / "exploration_pipeline/prototypes/fake_C.py"
    code_path.parent.mkdir(parents=True)
    code_path.write_bytes(b"# mocked code identity\n")
    state.code_pin = module.file_record(code_path)
    state.code = {"status": "pass", "error_count": 0, "errors": [], "runner": state.code_pin}
    state.code_record = artifacts.publish_json(log, "code.json", state.code)
    state.admission = {"status": "pass", "error_count": 0, "errors": [], "approved_for_C_rounds": True, "code_review": state.code_record, "production_ready": False, "full_grid_acceptance": False, "server_job_ids": []}
    state.admission_record = artifacts.publish_json(log, "admission.json", state.admission)
    state.closure = {"status": "closed", "exit_code": 0, "child_confirmed_closed": True, "failure": None}
    state.closure_record = artifacts.publish_json(log, "closed.json", state.closure)
    state.review = {"status": "pass", "error_count": 0, "errors": [], "wrapper": module.file_record(wrapper), "code_review": state.code_record, "admission": state.admission_record, "unchanged_code_records": [state.code_pin], "closed_execution_records": [state.closure_record]}

    class Process:
        pid = 12345

        def wait(self):
            if state.wait_failure is not None:
                raise state.wait_failure
            return state.result

        def poll(self):
            return state.poll_result

    def popen(command, **kwargs):
        state.calls.append((command, kwargs))
        if state.popen_failure is not None:
            raise state.popen_failure
        return Process()

    monkeypatch.setattr(module.subprocess, "Popen", popen)

    def prepare():
        record = artifacts.publish_json(log, "C_rounds_launch_wrapper_review.json", state.review)
        monkeypatch.setattr(module.sys, "argv", [str(wrapper), "--review-sha", record["sha256"]])
        return record

    state.prepare = prepare
    state.read = lambda suffix: artifacts.read_record(log, module.file_record(log / (module.PREFIX + suffix)))
    return state


@pytest.mark.parametrize("suffix", [None, "_claim.json", "_launch.json", "_exit.json", ".stdout.txt", ".stderr.txt"])
def test_any_prior_owner_or_log_blocks_without_process(launch, suffix):
    launch.prepare()
    path = launch.module.OUTPUT if suffix is None else launch.log / (launch.module.PREFIX + suffix)
    path.parent.mkdir(parents=True, exist_ok=True)
    if suffix is None:
        path.mkdir()
    else:
        path.write_bytes(b"existing evidence")
    with pytest.raises(FileExistsError):
        launch.module.main()
    assert launch.calls == []


def test_active_study_blocks_before_claim(launch, monkeypatch):
    launch.prepare()
    monkeypatch.setattr(launch.module, "active_studies", lambda: [123])
    with pytest.raises(ValueError, match="remains active"):
        launch.module.main()
    assert not (launch.log / (launch.module.PREFIX + "_claim.json")).exists()
    assert launch.calls == []


@pytest.mark.parametrize("field", ["wrapper", "unchanged_code", "code_review", "admission", "closure", "review_sha"])
def test_tampered_input_bytes_block_before_claim(launch, field, monkeypatch):
    launch.prepare()
    selected = {"wrapper": launch.review["wrapper"], "unchanged_code": launch.code_pin, "code_review": launch.code_record, "admission": launch.admission_record, "closure": launch.closure_record}
    if field == "review_sha":
        monkeypatch.setattr(launch.module.sys, "argv", ["wrapper", "--review-sha", "0" * 64])
    else:
        path = launch.root / selected[field]["path"]
        path.write_bytes(path.read_bytes() + b" ")
    with pytest.raises(ValueError):
        launch.module.main()
    assert launch.calls == []


@pytest.mark.parametrize("change", [{"status": "running"}, {"exit_code": 1}, {"exit_code": False}, {"child_confirmed_closed": False}, {"failure": {"message": "unresolved"}}])
def test_inconsistent_closure_is_not_success(launch, change):
    closed = {**launch.closure, **change}
    record = artifacts.publish_json(launch.log, "changed_closed.json", closed)
    launch.review["closed_execution_records"] = [record]
    launch.prepare()
    with pytest.raises(ValueError):
        launch.module.main()
    assert launch.calls == []


@pytest.mark.parametrize("target,change", [("code", {"status": "failed"}), ("code", {"errors": ["hidden"]}), ("admission", {"approved_for_C_rounds": False}), ("admission", {"errors": ["hidden"]}), ("admission", {"code_review": {"path": "different.json", "sha256": "f" * 64, "bytes": 1}}), ("admission", {"production_ready": True}), ("admission", {"full_grid_acceptance": True}), ("admission", {"server_job_ids": [123]})])
def test_inconsistent_code_or_admission_blocks_before_claim(launch, target, change):
    value = {**deepcopy(getattr(launch, target)), **change}
    record = artifacts.publish_json(launch.log, "changed_" + target + ".json", value)
    launch.review["code_review" if target == "code" else "admission"] = record
    if target == "code":
        new_admission = {**launch.admission, "code_review": record}
        launch.review["admission"] = artifacts.publish_json(launch.log, "matching_admission.json", new_admission)
    launch.prepare()
    with pytest.raises(ValueError):
        launch.module.main()
    assert launch.calls == []


def test_success_is_one_mock_process_with_explicit_bounds_and_receipt(launch):
    launch.prepare()
    assert launch.module.main() == 0
    assert len(launch.calls) == 1
    command, kwargs = launch.calls[0]
    for flag, value in (("--workers", "2"), ("--phase-timeout", "1200"), ("--total-wall-limit", "5400")):
        assert command[command.index(flag) + 1] == value
    assert kwargs["cwd"] == launch.root
    receipt = launch.read("_exit.json")
    assert receipt["status"] == "closed" and receipt["exit_code"] == 0 and receipt["child_confirmed_closed"] is True
    assert receipt["failure"] is None and receipt["no_automatic_retry"] is True
    with pytest.raises(FileExistsError):
        launch.module.main()
    assert len(launch.calls) == 1


def test_popen_failure_preserves_claim_and_unknown_cpu(launch):
    launch.prepare()
    launch.popen_failure = OSError("mock start failure")
    assert launch.module.main() == 1
    receipt = launch.read("_exit.json")
    assert receipt["status"] == "launch_failed" and receipt["exit_code"] is None
    assert receipt["child_pid"] is None and receipt["child_confirmed_closed"] is False
    assert receipt["failure"]["worker_CPU_seconds"] is None
    assert launch.read("_claim.json")["retry_count"] == 0


def test_unresolved_mock_child_is_not_reported_closed(launch):
    launch.prepare()
    launch.wait_failure = RuntimeError("mock interrupted wait")
    assert launch.module.main() == 1
    receipt = launch.read("_exit.json")
    assert receipt["status"] == "child_state_unresolved" and receipt["exit_code"] is None
    assert receipt["child_pid"] == 12345 and receipt["child_confirmed_closed"] is False
    assert receipt["failure"]["worker_CPU_seconds"] is None


def test_nonzero_exit_is_closed_failure_and_not_retry(launch):
    launch.prepare()
    launch.result = 3
    assert launch.module.main() == 3
    receipt = launch.read("_exit.json")
    assert receipt["status"] == "closed" and receipt["exit_code"] == 3
    assert receipt["child_confirmed_closed"] is True and len(launch.calls) == 1


def test_active_detection_matches_modules_and_review_script_only(launch, monkeypatch):
    module = launch.module
    original = importlib.util.spec_from_file_location("_C_launch_active_review", WRAPPER)
    loaded = importlib.util.module_from_spec(original)
    original.loader.exec_module(loaded)
    processes = [SimpleNamespace(info={"pid": 1, "cmdline": ["python", "-m", module.MODULE]}), SimpleNamespace(info={"pid": 2, "cmdline": ["python", "path/review_B_rounds.py"]}), SimpleNamespace(info={"pid": 3, "cmdline": ["python", "unrelated.py"]}), SimpleNamespace(info={"pid": 4, "cmdline": []})]
    monkeypatch.setattr(loaded.psutil, "process_iter", lambda fields: processes)
    monkeypatch.setattr(loaded.psutil, "Process", lambda: SimpleNamespace(pid=99))
    assert loaded.active_studies() == [1, 2]
