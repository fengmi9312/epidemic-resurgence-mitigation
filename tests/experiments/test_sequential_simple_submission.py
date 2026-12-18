"""Mock scheduler checks: no server access and no scientific computation."""
import hashlib
import json
from pathlib import Path
import subprocess
from types import SimpleNamespace

import pytest

from experiments.sequential_vaccination_transition.slurm import submit_simple as submit


def configuration():
    return {"study": "sequential_vaccination_transition", "version": "v2_restart", "partition": "v6_384", "array_concurrency": 12,
            "resources": {"preflight": {"cpus": 4, "memory_gib": 16, "hours": 2},
                          "compute": {"cpus": 32, "memory_gib": 120, "hours": 120},
                          "validate-cells": {"cpus": 8, "memory_gib": 32, "hours": 12},
                          "aggregate": {"cpus": 4, "memory_gib": 16, "hours": 2},
                          "validate-aggregate": {"cpus": 4, "memory_gib": 16, "hours": 2}}}


def capacity():
    return {"partition": "v6_384", "account": "bscc-t6", "node_cpus": 96, "node_memory_mib": 384000,
            "cpu_limit": 1920, "max_submit": 50, "max_active_chunks": 12, "current_account_running_cpus": 0}


def scheduler_snapshots(jobs):
    queue, details = [], {}
    for job in jobs:
        compute = job["stage"] == "compute"
        dependency = f"afterok:{job['depends_on']}" if job["depends_on"] else "(null)"
        reason = "Dependency" if job["depends_on"] else "JobHeldUser"
        for index in range(36) if compute else [None]:
            identifier = f"{job['id']}_{index}" if compute else job["id"]
            queue.append(f"{identifier}|PENDING|{reason}|{dependency}|96|{job['memory_gib']}G|{submit.ROOT}|{job['time_hours']}:00:00|v6_384")
        details[job["id"]] = f"JobId={job['id']} JobName={job['name']} Account=bscc-t6 JobState=PENDING Reason={reason} NumNodes=1 NumTasks=1 WorkDir={submit.ROOT} Command={submit.ROOT / submit.SCRIPT} StdOut={job['stdout']} StdErr={job['stderr']}"
        if compute:
            details[job["id"]] += f" ArrayJobId={job['id']} ArrayTaskId=0-35%12"
    return "\n".join(queue), details


def jobs():
    result = []
    for i, stage in enumerate(submit.STAGES):
        request = configuration()["resources"][stage]
        result.append({"id": str(100 + i), "stage": stage, "name": f"seq-v2-restart-{stage}", "depends_on": str(99 + i) if i else None,
                       "cpus": request["cpus"], "memory_gib": request["memory_gib"], "time_hours": request["hours"],
                       "stdout": str(submit.ROOT / submit.LOG / "slurm" / f"{stage}_%A_%a.out"),
                       "stderr": str(submit.ROOT / submit.LOG / "slurm" / f"{stage}_%A_%a.err")})
    return result


def test_all_40_tasks_actual_cpu_rounding_and_resource_bounds():
    planned = jobs()
    queue, details = scheduler_snapshots(planned)
    submit.verify_acceptance(planned, queue, details, capacity())
    assert sum(len(job["accepted_allocations"]) for job in planned) == 40
    assert planned[1]["cpus"] == 32
    assert all(row["cpus"] == 96 for row in planned[1]["accepted_allocations"])
    assert sum(row["cpus"] * job["time_hours"] for job in planned for row in job["accepted_allocations"]) == 416448


@pytest.mark.parametrize("change", ["missing", "extra", "cpu", "memory", "time", "dependency", "hold", "output", "array", "command"])
def test_rejects_incomplete_or_inconsistent_scheduler_acceptance(change):
    planned = jobs()
    queue, details = scheduler_snapshots(planned)
    if change == "missing":
        queue = "\n".join(queue.splitlines()[:-1])
    elif change == "extra":
        queue += "\n999|PENDING|JobHeldUser|(null)|96|16G|" + str(submit.ROOT) + "|2:00:00|v6_384"
    elif change == "cpu":
        queue = queue.replace("|96|120G|", "|31|120G|")
    elif change == "memory":
        queue = queue.replace("|120G|", "|119G|")
    elif change == "time":
        queue = queue.replace("|120:00:00|", "|UNLIMITED|")
    elif change == "dependency":
        queue = queue.replace("afterok:100", "afterok:1000")
    elif change == "hold":
        queue = queue.replace("JobHeldUser", "Resources")
    elif change == "output":
        details["100"] = details["100"].replace("StdOut=", "StdOut=/outside/")
    elif change == "array":
        details["101"] = details["101"].replace("0-35%12", "0-35%13")
    else:
        details["102"] = details["102"].replace("Command=", "Command=/outside/")
    with pytest.raises((RuntimeError, ValueError)):
        submit.verify_acceptance(planned, queue, details, capacity())


def test_direct_association_grptres_and_finite_requests(monkeypatch):
    def command(*args):
        if args[0] == "sinfo":
            return "v6_384*|up|96|384000"
        if args[0] == "scontrol":
            return "PartitionName=v6_384 State=UP MaxMemPerCPU=4096 MaxTime=UNLIMITED"
        if args[0] == "sacctmgr":
            assert args[-1].endswith("GrpTRES,MaxSubmitJobs")
            return "bscc-t6|bscc-t6|t6s009077||cpu=1920|50|"
        if args[0] == "squeue":
            return ""
        raise AssertionError(args)
    monkeypatch.setattr(submit, "command", command)
    result = submit.scheduler_capacity(configuration())
    assert result["max_active_chunks"] == 12 and result["cpu_limit"] == 1920
    changed = configuration()
    changed["resources"]["compute"]["memory_gib"] = 129
    with pytest.raises(RuntimeError, match="MaxMemPerCPU"):
        submit.scheduler_capacity(changed)


@pytest.mark.parametrize("bad", ["similar_prefix", "symlink_escape"])
def test_exact_remote_path_boundary(monkeypatch, bad):
    escaped = str(submit.ROOT) + ("-backup/result" if bad == "similar_prefix" else "/../outside")
    escaped = str(Path(escaped).resolve())
    monkeypatch.setattr(submit, "command", lambda *args: escaped)
    with pytest.raises(ValueError, match="escapes"):
        submit.checked(submit.ROOT / "safe-looking")


def setup_local_submission(monkeypatch, tmp_path):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(submit, "ROOT", tmp_path)
    monkeypatch.setattr(submit, "checked", lambda path: path)
    monkeypatch.setattr(submit, "COMMANDS", [])
    monkeypatch.setattr(submit.sys, "executable", str(tmp_path / ".conda-env/bin/python"))
    monkeypatch.setattr(submit.sys, "argv", ["submit_simple.py", "--manifest-sha256", "a" * 64])
    monkeypatch.setattr(submit, "verify_manifest", lambda digest: {"version": "v2_restart"})
    monkeypatch.setattr(submit, "scheduler_capacity", lambda config: capacity())
    config = tmp_path / submit.CONFIG
    config.parent.mkdir(parents=True)
    config.write_text(json.dumps(configuration()), encoding="utf-8")
    policy = tmp_path / "docs/ServerSubmissionPolicy.md"
    policy.parent.mkdir()
    policy.write_text("test policy", encoding="utf-8")
    events = []
    def command(*args):
        events.append(args)
        if args[0] == "id":
            return "t6s009077"
        if args[0] in ("bash", "scontrol") and args[1] in ("-n", "release"):
            if args[1] == "release":
                assert receipt()["status"] == "held_verified"
            return ""
        if args[0] == "sbatch":
            return str(99 + sum(item[0] == "sbatch" for item in events))
        current = receipt()
        queue, details = scheduler_snapshots(current["jobs"])
        if args[0] == "squeue":
            return queue
        if args[0] == "scontrol" and args[1:3] == ("show", "job"):
            return details[args[3]]
        raise AssertionError(args)
    def receipt():
        claim = json.loads((tmp_path / submit.LOG / "submission_claim.json").read_text())
        return json.loads(Path(claim["receipt"]).read_text())
    monkeypatch.setattr(submit, "command", command)
    return events, receipt, command


def test_complete_chain_held_before_release_and_duplicate_refused(monkeypatch, tmp_path):
    events, receipt, _ = setup_local_submission(monkeypatch, tmp_path)
    assert submit.main() == 0
    submissions = [item for item in events if item[0] == "sbatch"]
    assert len(submissions) == 5 and "--hold" in submissions[0]
    assert "--array=0-35%12" in submissions[1]
    for i, args in enumerate(submissions[1:]):
        assert f"--dependency=afterok:{100 + i}" in args and "--kill-on-invalid-dep=yes" in args
    result = receipt()
    assert result["status"] == "released"
    assert result["estimate"]["node_hours_limit"] == 4338
    assert result["estimate"]["requested_cpu_hours_limit"] == 138360
    assert result["estimate"]["critical_path_hours_at_full_concurrency"] == 378
    assert sum(item[:2] == ("scontrol", "release") for item in events) == 1
    with pytest.raises(RuntimeError, match="already claimed"):
        submit.main()
    assert sum(item[0] == "sbatch" for item in events) == 5


def test_partial_submission_never_releases_or_retries(monkeypatch, tmp_path):
    events, receipt, ordinary = setup_local_submission(monkeypatch, tmp_path)
    def command(*args):
        if args[0] == "sbatch" and sum(item[0] == "sbatch" for item in events) == 2:
            events.append(args)
            raise RuntimeError("unknown submission outcome")
        return ordinary(*args)
    monkeypatch.setattr(submit, "command", command)
    with pytest.raises(RuntimeError, match="unknown"):
        submit.main()
    assert receipt()["status"] == "stopped_no_retry" and len(receipt()["jobs"]) == 2
    assert not any(item[:2] == ("scontrol", "release") or item[0] == "scancel" for item in events)


def test_bad_acceptance_preserves_all_jobs_and_hold(monkeypatch, tmp_path):
    events, receipt, ordinary = setup_local_submission(monkeypatch, tmp_path)
    def command(*args):
        result = ordinary(*args)
        return result.replace("|120G|", "|64G|") if args[0] == "squeue" else result
    monkeypatch.setattr(submit, "command", command)
    with pytest.raises(RuntimeError, match="memory/time/partition"):
        submit.main()
    assert receipt()["status"] == "stopped_no_retry" and len(receipt()["jobs"]) == 5
    assert not any(item[:2] == ("scontrol", "release") for item in events)


def test_raw_command_receipt_preserves_stderr_and_timeout_uncertainty(monkeypatch):
    monkeypatch.setattr(submit, "COMMANDS", [])
    monkeypatch.setattr(submit.subprocess, "run", lambda *args, **kwargs: SimpleNamespace(stdout="12345;bscc-t6\n", stderr="warning\n", returncode=0))
    assert submit.command("sbatch", "--parsable") == "12345;bscc-t6"
    assert submit.COMMANDS[0]["stdout"] == "12345;bscc-t6\n" and submit.COMMANDS[0]["stderr"] == "warning\n"
    def timeout(*args, **kwargs):
        raise subprocess.TimeoutExpired(args[0], 45, output=b"partial", stderr=b"detail")
    monkeypatch.setattr(submit.subprocess, "run", timeout)
    with pytest.raises(RuntimeError, match="outcome unknown, do not retry"):
        submit.command("sbatch", "--parsable")
    assert submit.COMMANDS[1]["outcome"] == "unknown_timeout_no_retry" and submit.COMMANDS[1]["returncode"] is None


def test_manifest_raw_digest_and_each_file_checked(monkeypatch, tmp_path):
    monkeypatch.setattr(submit, "ROOT", tmp_path)
    monkeypatch.setattr(submit, "checked", lambda path: path)
    paths = [submit.CONFIG, "config/experiments/sequential_vaccination_transition_v1.json", submit.SCRIPT,
             "experiments/sequential_vaccination_transition/slurm/submit_simple.py", "experiments/sequential_vaccination_transition/simple_run.py", "experiments/sequential_vaccination_transition/simple_grid.py"]
    records = []
    for relative in paths:
        path = tmp_path / relative
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(b"test")
        records.append({"path": relative, "bytes": 4, "sha256": hashlib.sha256(b"test").hexdigest()})
    manifest = {"version": "v2_restart", "study": "sequential_vaccination_transition", "config_record": records[0], "source_recipe_record": records[1], "code_records": records[2:]}
    payload = json.dumps(manifest).encode()
    (tmp_path / submit.MANIFEST).write_bytes(payload)
    digest = hashlib.sha256(payload).hexdigest()
    assert submit.verify_manifest(digest) == manifest
    (tmp_path / paths[-1]).write_bytes(b"changed")
    with pytest.raises(ValueError, match="file mismatch"):
        submit.verify_manifest(digest)
    with pytest.raises(ValueError, match="raw-byte"):
        submit.verify_manifest("b" * 64)
