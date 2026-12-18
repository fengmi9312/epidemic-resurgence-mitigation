"""Validation retries inherit successful computation without reopening its gates."""
import hashlib
import json
from pathlib import Path
from types import SimpleNamespace

import pytest

from experiments.joint_vaccination_transition.slurm import submit_validation_retry as retry


def generation():
    stages = ("preflight", "compute", *retry.STAGES)
    return {"status": "submitted", "jobs": [{"stage": stage, "id": str(100 + i), "depends_on": str(99 + i) if i else None} for i, stage in enumerate(stages)]}


def accounting():
    return "\n".join(["100|COMPLETED|0:0", "102|FAILED|1:0", "103|CANCELLED|0:0", "104|CANCELLED|0:0", *[f"101_{i}|COMPLETED|0:0" for i in range(36)]])


def test_retry_accepts_only_successful_original_compute_and_preflight():
    assert retry.verify_generation_jobs(generation(), accounting()) == {"preflight": "100", "compute": "101"}


@pytest.mark.parametrize("change", ["missing_child", "failed_child", "failed_parent", "failed_preflight", "downstream_running", "missing_downstream", "extra_child"])
def test_retry_cannot_bypass_inherited_scheduler_gates(change):
    text = accounting()
    if change == "missing_child":
        text = text.replace("101_35|COMPLETED|0:0", "")
    elif change == "failed_child":
        text = text.replace("101_35|COMPLETED|0:0", "101_35|FAILED|1:0")
    elif change == "failed_parent":
        text += "\n101|FAILED|1:0"
    elif change == "failed_preflight":
        text = text.replace("100|COMPLETED|0:0", "100|FAILED|1:0")
    elif change == "downstream_running":
        text = text.replace("102|FAILED|1:0", "102|RUNNING|0:0")
    elif change == "missing_downstream":
        text = text.replace("102|FAILED|1:0", "")
    else:
        text += "\n101_36|COMPLETED|0:0"
    with pytest.raises(RuntimeError):
        retry.verify_generation_jobs(generation(), text)


@pytest.mark.parametrize("submitted,slots,headroom,allowed", [(47, 50, 1920, True), (48, 50, 1920, False), (0, 50, 16, False)])
def test_retry_checks_three_submission_slots_and_current_headroom(monkeypatch, submitted, slots, headroom, allowed):
    def command(*args):
        if args[0] == "sinfo":
            return "v6_384*|up|96|384000"
        if args[0] == "sacctmgr":
            return f"bscc|account|t6s009077||1920|{slots}|"
        return "\n".join(str(i) for i in range(submitted)) if "-u" in args else str(1920 - headroom)
    monkeypatch.setattr(retry, "command", command)
    if allowed:
        assert retry.scheduler_capacity()["partition"] == "v6_384"
    else:
        with pytest.raises(RuntimeError):
            retry.scheduler_capacity()


def test_retry_requires_independent_first_gate_and_linked_later_gates(monkeypatch, tmp_path):
    monkeypatch.setattr(retry, "ROOT", tmp_path)
    jobs = [{"id": "201", "stage": "validate-cells", "depends_on": None, "cpus": 24, "memory_gib": 64}]
    retry.verify_acceptance(jobs, f"201|RUNNING|node|(null)|24|64G|{tmp_path}")
    with pytest.raises(RuntimeError, match="dependency"):
        retry.verify_acceptance(jobs, f"201|PENDING|Dependency|afterok:101|24|64G|{tmp_path}")
    jobs[0].update(stage="aggregate", depends_on="200")
    with pytest.raises(RuntimeError, match="dependency"):
        retry.verify_acceptance(jobs, f"201|PENDING|Dependency|(null)|24|64G|{tmp_path}")


def test_retry_submits_only_three_new_stages_and_preserves_original_claim(monkeypatch, tmp_path):
    from experiments.joint_vaccination_transition import configuration, validation_revision
    from experiments.joint_vaccination_transition.slurm import submit as original
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(retry, "ROOT", tmp_path)
    monkeypatch.setattr(original, "ROOT", tmp_path)
    config = "config/experiments/joint_vaccination_transition_v1_recovery1.json"
    settings = SimpleNamespace(output_root=tmp_path / "outputs/joint_vaccination_transition/v1_recovery1", log_root=tmp_path / "logs/joint_vaccination_transition/v1_recovery1")
    settings.output_root.mkdir(parents=True)
    settings.log_root.mkdir(parents=True)
    (settings.output_root / "input_manifest.json").write_bytes(b"{}\n")
    digest = hashlib.sha256(b"{}\n").hexdigest()
    record = {**generation(), "config": config, "manifest_sha256": digest, "output_root": settings.output_root.relative_to(tmp_path).as_posix(), "log_root": settings.log_root.relative_to(tmp_path).as_posix()}
    original_receipt = settings.log_root / "original_receipt.json"
    original_receipt.write_text(json.dumps(record))
    claim = settings.log_root / "submission_claim.json"
    claim.write_text(json.dumps({"receipt": str(original_receipt), "manifest_sha256": digest}))
    before = claim.read_bytes(), original_receipt.read_bytes()
    monkeypatch.setattr(retry.sys, "executable", str(tmp_path / ".conda-env/bin/python"))
    monkeypatch.setattr(retry.sys, "argv", ["retry.py", "--config", config, "--validation-revision", "r1", "--expected-generation-manifest", digest, "--expected-validation-revision", "a" * 64])
    monkeypatch.setattr(configuration, "load_settings", lambda path: settings)
    monkeypatch.setattr(configuration, "load_manifest", lambda settings: {})
    monkeypatch.setattr(validation_revision, "verify_validation_revision", lambda *args: None)
    monkeypatch.setattr(validation_revision, "revision_binding", lambda *args: {"validation_revision": "r1", "validation_revision_sha256": "a" * 64})
    monkeypatch.setattr(retry, "scheduler_capacity", lambda *args: {"partition": "v6_384", "account": "account", "cpu_limit": 1920})
    calls = []
    inspected = []
    def command(*args):
        inspected.append(args[0])
        if args[0] == "realpath":
            return args[-1]
        if args[0] == "id":
            return "t6s009077"
        if args[0] == "bash":
            return ""
        if args[0] == "sacct":
            return accounting()
        if args[0] == "sbatch":
            calls.append(args)
            return str(200 + len(calls))
        if args[0] == "squeue":
            return "\n".join(f"{201 + i}|PENDING|Dependency|{'(null)' if i == 0 else 'afterok:' + str(200 + i)}|{cpus}|64G|{tmp_path}" for i, cpus in enumerate((24, 4, 8)))
        raise AssertionError(args)
    monkeypatch.setattr(retry, "command", command)
    monkeypatch.setattr(original, "command", command)
    assert retry.main() == 0
    assert len(calls) == 3
    assert "sacct" in inspected and "scontrol" not in inspected
    for i, args in enumerate(calls):
        if i:
            assert f"--dependency=afterok:{200 + i}" in args
            assert "--kill-on-invalid-dep=yes" in args
        else:
            assert not any(arg.startswith("--dependency=") for arg in args)
            assert "--kill-on-invalid-dep=yes" not in args
        assert not any(arg.startswith("--array") for arg in args)
        assert any("JOINT_TRANSITION_VALIDATION_REVISION_SHA256=" in arg for arg in args)
    assert (claim.read_bytes(), original_receipt.read_bytes()) == before
    retry_claim = settings.log_root / "validation_revisions/r1/submission_claim.json"
    accepted = json.loads(Path(json.loads(retry_claim.read_text())["receipt"]).read_text())
    assert accepted["status"] == "submitted" and accepted["inherited_jobs"] == {"preflight": "100", "compute": "101"}
    with pytest.raises(RuntimeError, match="already claimed"):
        retry.main()
    assert len(calls) == 3


def test_plot_revision_reads_new_summary_but_keeps_original_preflight_gate(monkeypatch, tmp_path):
    from analysis_pipeline.script_tmp import plot_joint_vaccination_transition as plot
    from experiments.joint_vaccination_transition import configuration, validation_revision
    root = tmp_path / "outputs/joint_vaccination_transition/v1_recovery1"
    revised = root / "validation_revisions/r1"
    revised.mkdir(parents=True)
    settings = SimpleNamespace(output_root=root, recovery=None)
    monkeypatch.setattr(configuration, "load_settings", lambda path: settings)
    monkeypatch.setattr(configuration, "load_manifest", lambda settings: {})
    monkeypatch.setattr(validation_revision, "verify_validation_revision", lambda *args: None)
    monkeypatch.setattr(validation_revision, "revision_root", lambda *args: revised)
    binding = {"validation_revision": "r1", "validation_revision_sha256": "a" * 64}
    monkeypatch.setattr(validation_revision, "revision_binding", lambda *args: binding)
    def check_binding(settings, record, revision):
        assert revision == "r1" and all(record.get(k) == v for k, v in binding.items())
    monkeypatch.setattr(validation_revision, "verify_revision_binding", check_binding)
    (root / "input_manifest.json").write_bytes(b"{}\n")
    gate = {"status": "valid", "error_count": 0, "manifest_sha256": plot.sha256(root / "input_manifest.json")}
    (root / "preflight.json").write_text(json.dumps({**gate, "error_count": 1}))
    (root / "cells_validation.json").write_text('{"status":"invalid","error_count":95}')
    (revised / "summary.csv.gz").write_bytes(b"read only after gates")
    (revised / "cells_validation.json").write_text(json.dumps({**gate, **binding}))
    final = {**gate, **binding, "summary_sha256": plot.sha256(revised / "summary.csv.gz"), "cells_validation_sha256": plot.sha256(revised / "cells_validation.json")}
    (revised / "validation.json").write_text(json.dumps(final))
    with pytest.raises(ValueError, match="preflight"):
        plot.render(72, "config.json", "r1")
    (root / "preflight.json").write_text(json.dumps(gate))
    def read_csv(path):
        assert path == revised / "summary.csv.gz"
        raise RuntimeError("correct revised summary")
    monkeypatch.setattr(plot.pd, "read_csv", read_csv)
    with pytest.raises(RuntimeError, match="correct revised summary"):
        plot.render(72, "config.json", "r1")
