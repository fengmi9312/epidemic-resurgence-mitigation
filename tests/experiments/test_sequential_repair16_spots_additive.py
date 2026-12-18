"""The spot repair is add-only and protects every concurrently active lineage."""
import importlib.util
import json
from pathlib import Path

import pytest


spec = importlib.util.spec_from_file_location("pair_deploy_fixtures", Path(__file__).with_name("test_sequential_repair_pair_additive.py"))
fixtures = importlib.util.module_from_spec(spec)
spec.loader.exec_module(fixtures)
deploy = fixtures.deploy


def spot_request(tmp_path, monkeypatch):
    fixtures.pair_request(tmp_path, monkeypatch)

    def write(path, value):
        destination = tmp_path / path
        destination.parent.mkdir(parents=True, exist_ok=True)
        destination.write_text(json.dumps(value), encoding="utf-8")
        return deploy.file_record(path)

    pair_code = deploy.file_record("experiments/sequential_vaccination_transition/repair_pair_run.py")
    pair = write(deploy.PAIR_MANIFEST, {
        "config_record": write("config/pair.json", {}),
        "code_records": [pair_code],
        "dependency_records": [write("docs/SequentialRepairPair.md", {"unchanged": True})],
    })
    monkeypatch.setattr(deploy, "PAIR_MANIFEST_SHA", pair["sha256"])
    receipt = write(deploy.PAIR_SUBMISSION, {
        "status": "released",
        "manifest_sha256": pair["sha256"],
        "jobs": [{"id": str(value)} for value in range(38551099, 38551105)],
    })
    monkeypatch.setattr(deploy, "PAIR_SUBMISSION_SHA", receipt["sha256"])
    addition = write("experiments/sequential_vaccination_transition/repair16_spots.py", {"chunk": 16})
    write("request.json", {"schema_version": 2, "scope": deploy.SPOT_SCOPE, "files": [addition]})


def test_spot_scope_protects_pair_and_uses_its_own_owner(tmp_path, monkeypatch):
    spot_request(tmp_path, monkeypatch)
    request = deploy.prepare_request("request.json")
    paths = {record["path"] for record in request["protected"]}
    assert {deploy.PAIR_MANIFEST, deploy.PAIR_SUBMISSION, "config/pair.json", "docs/SequentialRepairPair.md"} <= paths
    assert request["deployment_owner"] == deploy.SPOT_OWNER
    assert all(str(value) in request["allowed_task_ids"] for value in range(38551099, 38551105))
    assert "38551105" not in request["allowed_task_ids"]
    assert deploy.SPOT_OWNER in deploy.REMOTE_PROGRAM
    compile(deploy.REMOTE_PROGRAM, "remote_additive", "exec")


@pytest.mark.parametrize("path", [
    "experiments/sequential_vaccination_transition/repair16_spots.py",
    "experiments/sequential_vaccination_transition/repair16_spots_run.py",
    "experiments/sequential_vaccination_transition/slurm/submit_repair16_spots.py",
    "experiments/sequential_vaccination_transition/slurm/run_repair16_spots.sbatch",
    "config/experiments/sequential_vaccination_transition_v2_restart_repair16_spots_r1.json",
    "config/experiments/sequential_vaccination_transition_v2_restart_repair16_spots_r1.manifest.json",
    "docs/SequentialRepair16Spots.md",
])
def test_only_exact_spot_files_are_allowlisted(path):
    assert deploy.allowed_addition(path, deploy.SPOT_SCOPE)
    changed = path.replace("spots", "spots_other")
    if changed == path:
        changed += ".other"
    assert not deploy.allowed_addition(changed, deploy.SPOT_SCOPE)


def test_spot_cannot_overwrite_pair_or_original_files():
    for path in (deploy.PAIR_MANIFEST, deploy.PAIR_SUBMISSION, deploy.MANIFEST, deploy.SUBMISSION,
                 "experiments/sequential_vaccination_transition/repair_pair.py"):
        assert not deploy.allowed_addition(path, deploy.SPOT_SCOPE)
