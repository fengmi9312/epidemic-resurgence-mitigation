"""Bounded refinement orchestration checks; no cluster access or source writes."""
import json
from pathlib import Path
import shutil
import subprocess
from types import SimpleNamespace

import pytest

from experiments.joint_vaccination_transition.slurm import submit, submit_refinement as refinement


def arguments(*extra):
    return ["submit_refinement.py", "--expected-manifest", "a" * 64,
            "--estimated-cpu-hours-min", "10", "--estimated-cpu-hours-max", "20", *extra]


@pytest.fixture
def isolated_launcher(monkeypatch, tmp_path):
    from experiments.joint_vaccination_transition import refinement_configuration
    monkeypatch.chdir(tmp_path)
    for module in (submit, refinement):
        monkeypatch.setattr(module, "ROOT", tmp_path)
        monkeypatch.setattr(module, "checked", lambda path: path)
    monkeypatch.setattr(refinement.sys, "executable", str(tmp_path / ".conda-env/bin/python"))
    monkeypatch.setattr(refinement.sys, "argv", arguments())
    settings = SimpleNamespace(version="v2_refinement", log_root=tmp_path / "logs/joint_vaccination_transition/v2_refinement",
                               output_root=tmp_path / "outputs/joint_vaccination_transition/v2_refinement")
    monkeypatch.setattr(refinement_configuration, "load_settings", lambda path: settings)
    manifest_calls = []

    def build(config, *, write):
        manifest_calls.append(write)
        return {"sha256": "a" * 64}

    monkeypatch.setattr(refinement_configuration, "build_manifest", build)
    monkeypatch.setattr(refinement, "scheduler_capacity", lambda *args: {
        "max_active_chunks": 20, "partition": "v6_384", "account": "test",
        "cpu_limit": 1920, "current_account_running_cpus": 0})
    script = tmp_path / "experiments/joint_vaccination_transition/slurm/refinement.sbatch"
    script.parent.mkdir(parents=True)
    script.write_text("#!/bin/bash\n", encoding="utf-8")
    original = tmp_path / "outputs/joint_vaccination_transition/v1_recovery1/input_manifest.json"
    original.parent.mkdir(parents=True)
    original.write_text('{"immutable": true}\n', encoding="utf-8")
    submitted, inspected = [], []

    def command(*args):
        inspected.append(args)
        if args[0] == "id":
            return "t6s009077"
        if args[0] == "bash":
            return ""
        if args[0] == "sbatch":
            submitted.append(args)
            return str(100 + len(submitted))
        if args[0] == "squeue":
            claim = json.loads((settings.log_root / "submission_claim.json").read_text())
            receipt = json.loads(Path(claim["receipt"]).read_text())
            lines = []
            for job in receipt["jobs"]:
                identifiers = [f"{job['id']}_{i}" for i in range(36)] if job["stage"] == "compute" else [job["id"]]
                for identifier in identifiers:
                    dep = f"afterok:{job['depends_on']}" if job["depends_on"] else ""
                    if job["stage"] == "validate-cells":
                        dep += "_*(unfulfilled)"
                    lines.append(f"{identifier}|PENDING|Dependency|{dep}|{max(16,job['cpus'])}|{job['memory_gib']}G|{tmp_path}")
            return "\n".join(lines)
        raise AssertionError(args)

    monkeypatch.setattr(refinement, "command", command)
    return SimpleNamespace(settings=settings, original=original, submitted=submitted, inspected=inspected,
                           manifest_calls=manifest_calls, configuration=refinement_configuration)


def test_refinement_submits_complete_dag_and_keeps_seed_identity(isolated_launcher):
    state = isolated_launcher
    assert refinement.main() == 0
    assert len(state.submitted) == 5
    assert sum(cmd[0] == "squeue" for cmd in state.inspected) == 1
    assert state.manifest_calls == [False, True]
    assert state.original.read_text() == '{"immutable": true}\n'
    for index, args in enumerate(state.submitted):
        assert any("JOINT_REFINEMENT_MANIFEST_SHA256=" + "a" * 64 in arg for arg in args)
        assert any("v2_refinement/slurm" in arg.replace("\\", "/") for arg in args)
        if index:
            assert f"--dependency=afterok:{100+index}" in args
            assert "--kill-on-invalid-dep=yes" in args
        if index != 1:
            assert any("%A_serial.err" in arg for arg in args)
    assert "--cpus-per-task=8" in state.submitted[1]
    assert "--array=0-35%20" in state.submitted[1]
    claim = json.loads((state.settings.log_root / "submission_claim.json").read_text())
    receipt = json.loads(Path(claim["receipt"]).read_text())
    assert receipt["status"] == "submitted"
    assert len(receipt["jobs"][1]["accepted_allocations"]) == 36
    assert receipt["jobs"][1]["accepted_allocations"][0]["cpus"] == 16
    assert receipt["estimate"]["accepted_allocated_cpu_hours_limit"] > receipt["estimate"]["requested_cpu_hours_limit"]


def test_manifest_mismatch_stops_before_submission_writes(isolated_launcher, monkeypatch):
    state = isolated_launcher
    monkeypatch.setattr(state.configuration, "build_manifest", lambda *args, **kwargs: {"sha256": "b" * 64})
    monkeypatch.setattr(refinement, "scheduler_capacity", lambda *args: pytest.fail("scheduler reached with wrong source pin"))
    with pytest.raises(RuntimeError, match="frozen local SHA-256"):
        refinement.main()
    assert not state.settings.log_root.exists()
    assert state.submitted == []


def test_duplicate_claim_is_never_replaced(isolated_launcher):
    state = isolated_launcher
    state.settings.log_root.mkdir(parents=True)
    claim = state.settings.log_root / "submission_claim.json"
    claim.write_text('{"previous": true}\n')
    with pytest.raises(RuntimeError, match="already claimed"):
        refinement.main()
    assert claim.read_text() == '{"previous": true}\n'
    assert state.submitted == []


def test_mid_submission_failure_keeps_prior_ids_without_cancelling(isolated_launcher, monkeypatch):
    state = isolated_launcher
    original = refinement.command

    def fail_third(*args):
        if args[0] == "sbatch" and len(state.submitted) == 2:
            raise RuntimeError("scheduler rejected validator")
        return original(*args)

    monkeypatch.setattr(refinement, "command", fail_third)
    with pytest.raises(RuntimeError, match="rejected validator"):
        refinement.main()
    claim = json.loads((state.settings.log_root / "submission_claim.json").read_text())
    receipt = json.loads(Path(claim["receipt"]).read_text())
    assert receipt["status"] == "submission_failed"
    assert [job["id"] for job in receipt["jobs"]] == ["101", "102"]
    assert all(cmd[0] != "scancel" for cmd in state.inspected)


@pytest.mark.parametrize("extra", [["--chunks", "35"], ["--workers", "0"], ["--max-active", "21"], ["--expected-manifest", "X" * 64], ["--validation-hours", "0"], ["--validation-hours", "25"], ["--validation-workers", "97"], ["--validation-memory-gib", "376"]])
def test_invalid_request_is_rejected_before_any_job(isolated_launcher, monkeypatch, extra):
    monkeypatch.setattr(refinement.sys, "argv", arguments(*extra))
    with pytest.raises(SystemExit):
        refinement.main()
    assert isolated_launcher.submitted == []


@pytest.mark.parametrize("ids", [("x", "2", "3", "4", "5"), ("1", "1", "3", "4", "5")])
def test_result_pull_rejects_bad_job_ids_before_connection(ids):
    shell = shutil.which("pwsh") or shutil.which("powershell")
    if shell is None:
        pytest.skip("PowerShell unavailable")
    root = Path(__file__).resolve().parents[2]
    script = root / "experiments/joint_vaccination_transition/sync_refinement_from_server.ps1"
    command = [shell, "-NoProfile", "-NonInteractive", "-File", str(script)]
    for key, value in zip(("PreflightJobId", "ComputeJobId", "CellsValidationJobId", "AggregateJobId", "AggregateValidationJobId"), ids):
        command.extend(("-" + key, value))
    result = subprocess.run(command, capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=20)
    assert result.returncode != 0
    assert "must be numeric" in result.stderr or "Five distinct job IDs" in result.stderr


def test_v3_submission_records_explicit_local_audit_resources(isolated_launcher, monkeypatch):
    state = isolated_launcher
    state.settings.version = "v3_refinement"
    state.settings.log_root = state.settings.log_root.with_name("v3_refinement")
    state.settings.output_root = state.settings.output_root.with_name("v3_refinement")
    monkeypatch.setattr(refinement.sys, "argv", arguments("--config", "config/experiments/joint_vaccination_transition_v3_refinement.json", "--workers", "16", "--validation-workers", "32", "--validation-memory-gib", "96", "--validation-hours", "16"))
    capacity_calls = []
    capacity = refinement.scheduler_capacity
    monkeypatch.setattr(refinement, "scheduler_capacity", lambda *args: capacity_calls.append(args) or capacity(*args))
    assert refinement.main() == 0
    assert capacity_calls == [(32, None, 96)]
    assert "--cpus-per-task=16" in state.submitted[1]
    assert "--cpus-per-task=32" in state.submitted[2]
    assert "--mem=96G" in state.submitted[2]
    assert "--time=16:00:00" in state.submitted[2]
    assert any("JOINT_REFINEMENT_WORKERS=32" in arg for arg in state.submitted[2])
    claim = json.loads((state.settings.log_root / "submission_claim.json").read_text())
    receipt = json.loads(Path(claim["receipt"]).read_text())
    assert receipt["version"] == "v3_refinement"
    assert receipt["validation_hours"] == 16
    assert receipt["jobs"][2]["accepted_allocations"][0]["dependency"] == "afterok:102_*(unfulfilled)"
    assert receipt["estimate"]["critical_path_requested_hours_upper_bound"] == 2 * 8 + 2 + 16 + 1 + 1


@pytest.mark.parametrize("dependency,accepted", [("afterok:10_*(unfulfilled)", True), ("afterok:10(unfulfilled)", True), ("afterok:100_*(unfulfilled)", False), ("afterok:10_0(unfulfilled)", False), ("afterany:10_*(unfulfilled)", False)])
def test_array_parent_dependency_requires_exact_afterok_id(monkeypatch, tmp_path, dependency, accepted):
    monkeypatch.setattr(submit, "ROOT", tmp_path)
    job = {"stage": "validate-cells", "id": "11", "depends_on": "10", "cpus": 8, "memory_gib": 64}
    snapshot = f"11|PENDING|Dependency|{dependency}|16|64G|{tmp_path}"
    if accepted:
        submit.verify_acceptance([job], snapshot)
        assert job["accepted_allocations"][0]["cpus"] == 16
    else:
        with pytest.raises(RuntimeError, match="dependency missing"):
            submit.verify_acceptance([job], snapshot)


@pytest.mark.parametrize("change,accepted", [({}, True), ({"max_local_scaled_gap": 2e-6}, False), ({"max_neighbor_scaled_gap": 2e-6}, False), ({"max_local_scaled_gap": None}, False), ({"local_audit_coverage_count": 99}, False), ({"local_audit_expected_count": 101}, False), ({"local_audit_comparison_count": 99}, False), ({"local_audit_skipped_sufficient_count": 367235}, False), ({"local_audit_coverage_count": 100.5}, False), ({"local_audit_evaluation_failure_count": 1}, False)])
def test_sync_local_search_audit_is_a_hard_gate(change, accepted):
    shell = shutil.which("pwsh") or shutil.which("powershell")
    if shell is None:
        pytest.skip("PowerShell unavailable")
    script = Path(__file__).resolve().parents[2] / "experiments/joint_vaccination_transition/sync_refinement_from_server.ps1"
    gate = {"max_neighbor_scaled_gap": 0, "max_local_scaled_gap": 0, "local_audit_coverage_count": 100,
            "local_audit_expected_count": 100, "local_audit_comparison_count": 500, "local_audit_skipped_sufficient_count": 367136,
            "local_audit_evaluation_failure_count": 0, "local_audit_unsuccessful_count": 0, **change}
    # Extract only the pure gate definition; never invoke the result-pull body or a connection.
    code = "$ErrorActionPreference='Stop'; Set-StrictMode -Version Latest; $tokens=$null; $errors=$null; "
    code += "$ast=[System.Management.Automation.Language.Parser]::ParseFile('" + str(script).replace("'", "''") + "',[ref]$tokens,[ref]$errors); if($errors.Count){throw 'syntax error'}; "
    code += "$definition=$ast.Find({param($n) $n -is [System.Management.Automation.Language.FunctionDefinitionAst] -and $n.Name -eq 'Assert-RefinementAudit'},$true); . ([scriptblock]::Create($definition.Extent.Text)); "
    code += "$gate='" + json.dumps(gate).replace("'", "''") + "' | ConvertFrom-Json; Assert-RefinementAudit $gate 'v3_refinement' 0.000001"
    result = subprocess.run([shell, "-NoProfile", "-NonInteractive", "-Command", code], capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=20)
    assert (result.returncode == 0) is accepted, result.stderr


def test_result_transfer_uses_one_client_exclusion_and_preserves_local_receipts():
    shell = shutil.which("pwsh") or shutil.which("powershell")
    if shell is None:
        pytest.skip("PowerShell unavailable")
    root = Path(__file__).resolve().parents[2]
    script = root / "experiments/joint_vaccination_transition/sync_refinement_from_server.ps1"
    source = script.read_text(encoding="utf-8")
    # Only evaluate transfer argv construction, with read-only path resolvers replaced locally.
    code = "$ErrorActionPreference='Stop'; Set-StrictMode -Version Latest; $tokens=$null; $errors=$null; "
    code += "$ast=[System.Management.Automation.Language.Parser]::ParseFile('" + str(script).replace("'", "''") + "',[ref]$tokens,[ref]$errors); "
    code += "$definition=$ast.Find({param($n) $n -is [System.Management.Automation.Language.AssignmentStatementAst] -and $n.Left.Extent.Text -eq '$transfers'},$true); "
    code += "$relativeOutput='outputs/joint_vaccination_transition/v3_refinement'; $relativeLogs='logs/joint_vaccination_transition/v3_refinement'; "
    code += "$remoteRoot='/authorized/root'; $remoteTarget='test@target'; $projectRoot='" + str(root).replace("'", "''") + "'; "
    code += "function Resolve-RemotePath([string]$Path){return $Path}; function Assert-LocalPath([string]$Path){return $Path}; "
    code += ". ([scriptblock]::Create($definition.Extent.Text)); $transfers | ConvertTo-Json -Depth 5"
    result = subprocess.run([shell, "-NoProfile", "-NonInteractive", "-Command", code], capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=20)
    assert result.returncode == 0, result.stderr
    transfers = json.loads(result.stdout)
    for transfer, excluded in zip(transfers, ("/checkpoints/", "/runtime/")):
        assert transfer["Arguments"].count("--exclude") == 1
        assert transfer["Arguments"][:2] == ["--exclude", excluded]
        assert "--delete" not in transfer["Arguments"]
        assert "/v3_refinement/" in transfer["Arguments"][-2]
    assert "--delete" not in source
    guard = "Invoke-Papp @('ssh', $remoteTarget, '--', 'test', '!', '-e', $remoteSyncPath)"
    assert source.index('$remoteSyncPath = Resolve-RemotePath') < source.index(guard) < source.index('$transfers = foreach')


@pytest.mark.parametrize("change,accepted", [("none", True), ("value", False), ("missing", False), ("hash", False)])
def test_sync_checks_nested_build_manifest_binding(change, accepted):
    shell = shutil.which("pwsh") or shutil.which("powershell")
    if shell is None:
        pytest.skip("PowerShell unavailable")
    script = Path(__file__).resolve().parents[2] / "experiments/joint_vaccination_transition/sync_refinement_from_server.ps1"
    source = script.read_text(encoding="utf-8")
    checks = source[source.index('    if ($manifestHash -ne $localManifest.sha256)'):source.index('    # The existing client accepts one exclusion')]
    binding = {"seed_generation_manifest_sha256": "a" * 64, "lineage_generation_manifest_sha256": "b" * 64}
    # Match the real build_manifest return shape: the scientific object is nested.
    wrapper = {"sha256": "c" * 64, "manifest": {"seed_binding": dict(binding)}, "path": "outputs/unused/input_manifest.json"}
    if change == "value": wrapper["manifest"]["seed_binding"]["seed_generation_manifest_sha256"] = "d" * 64
    if change == "missing": del wrapper["manifest"]["seed_binding"]["lineage_generation_manifest_sha256"]
    if change == "hash": wrapper["sha256"] = "e" * 64
    code = "$ErrorActionPreference='Stop'; Set-StrictMode -Version Latest; $manifestHash='" + "c" * 64 + "'; "
    code += "$localManifest='" + json.dumps(wrapper) + "' | ConvertFrom-Json; "
    code += "$seedKeys=@('seed_generation_manifest_sha256','lineage_generation_manifest_sha256'); $seedBinding=@{seed_generation_manifest_sha256='" + "a" * 64 + "'; lineage_generation_manifest_sha256='" + "b" * 64 + "'}; " + checks
    result = subprocess.run([shell, "-NoProfile", "-NonInteractive", "-Command", code], capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=20)
    assert (result.returncode == 0) is accepted, result.stderr
