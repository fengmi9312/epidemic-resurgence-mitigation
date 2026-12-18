"""Validation revisions cannot rewrite generation identity or weaken provenance."""
from copy import deepcopy
import json
import sys
from types import SimpleNamespace

import pytest

from experiments.joint_vaccination_transition import configuration, run, validation_revision as revision
from experiments.joint_vaccination_transition.io import write_json_atomic
from test_joint_vaccination_transition import inputs
from test_joint_vaccination_transition_recovery import saved_run


@pytest.fixture
def revision_files(tmp_path, monkeypatch):
    monkeypatch.setattr(revision, "ROOT", tmp_path)
    monkeypatch.setattr(configuration, "ROOT", tmp_path)
    settings = SimpleNamespace(output_root=tmp_path / "outputs/run", log_root=tmp_path / "logs/run")
    names = sorted(revision.ALLOWED_CHANGED_FILES | {revision.PREFIX + "engine.py", "config/study.json"})
    for name in names + list(revision.REVISION_EXECUTION_FILES) + ["input/population.json"]:
        path = tmp_path / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("original\n")
    manifest = {"scientific_code_records": [revision._file_record(tmp_path / name) for name in names], "source_records": [revision._file_record(tmp_path / "input/population.json")]}
    changed = tmp_path / (revision.PREFIX + "validation.py")
    snapshot = settings.log_root / "validation_repair_sources/validation.py"
    snapshot.parent.mkdir(parents=True)
    snapshot.write_bytes(changed.read_bytes())
    changed.write_text("reviewed boundary correction\n")
    for name in revision.PRESERVED_ARTIFACTS:
        write_json_atomic(settings.output_root / name, {"example": name})
    write_json_atomic(settings.output_root / "input_manifest.json", manifest)
    write_json_atomic(settings.output_root / "cells_validation.json", {"status": "invalid", "error_count": 95, "manifest_sha256": revision._manifest_digest(manifest)})
    monkeypatch.setattr(configuration, "load_manifest", lambda settings: manifest)
    return settings, manifest


def test_revision_is_explicit_and_preserves_generation_and_failed_gate(revision_files):
    settings, manifest = revision_files
    originals = {name: (settings.output_root / name).read_bytes() for name in revision.PRESERVED_ARTIFACTS}
    with pytest.raises(RuntimeError, match="dependency changed"):
        configuration.verify_manifest(settings, manifest)
    binding = revision.prepare_validation_revision(settings, manifest)
    configuration.verify_manifest(settings, manifest, validation_revision="r1")
    assert binding["validation_revision"] == "r1"
    assert len(binding["validation_revision_sha256"]) == 64
    assert all((settings.output_root / name).read_bytes() == contents for name, contents in originals.items())
    with pytest.raises(FileExistsError):
        revision.prepare_validation_revision(settings, manifest)


@pytest.mark.parametrize("name", ["engine.py", "config", "input", "snapshot", "new_code"])
def test_revision_rejects_unreviewed_changes(revision_files, name):
    settings, manifest = revision_files
    revision.prepare_validation_revision(settings, manifest)
    target = {"engine.py": revision.ROOT / (revision.PREFIX + "engine.py"), "config": revision.ROOT / "config/study.json", "input": revision.ROOT / "input/population.json", "snapshot": settings.log_root / "validation_repair_sources/validation.py", "new_code": revision.ROOT / revision.REVISION_EXECUTION_FILES[0]}[name]
    target.write_text("tampered")
    with pytest.raises(ValueError, match="changed"):
        revision.verify_validation_revision(settings, manifest, "r1")


def test_payload_check_cannot_expand_allowlist_or_drop_execution_code(revision_files):
    settings, manifest = revision_files
    revision.prepare_validation_revision(settings, manifest)
    record = json.loads((revision.revision_root(settings, "r1") / "revision.json").read_text())
    bad = deepcopy(record)
    bad["current_code_records"].pop()
    with pytest.raises(ValueError, match="inventory"):
        revision.verify_validation_revision_payload(settings, manifest, bad)
    bad = deepcopy(record)
    engine = revision.ROOT / (revision.PREFIX + "engine.py")
    engine.write_text("new scientific model")
    for index, item in enumerate(bad["current_code_records"]):
        if item["path"] == revision.PREFIX + "engine.py":
            bad["current_code_records"][index] = revision._file_record(engine)
    with pytest.raises(ValueError, match="unauthorized"):
        revision.verify_validation_revision_payload(settings, manifest, bad)


def test_revision_requires_submitted_hash_and_unchanged_failed_gate(revision_files, monkeypatch):
    settings, manifest = revision_files
    revision.prepare_validation_revision(settings, manifest)
    monkeypatch.setenv("JOINT_TRANSITION_VALIDATION_REVISION_SHA256", "0" * 64)
    with pytest.raises(ValueError, match="submitted fingerprint"):
        revision.verify_validation_revision(settings, manifest, "r1")
    monkeypatch.delenv("JOINT_TRANSITION_VALIDATION_REVISION_SHA256")
    (settings.output_root / "cells_validation.json").write_text("overwritten failed gate")
    with pytest.raises(ValueError, match="dependency changed"):
        revision.verify_validation_revision(settings, manifest, "r1")


@pytest.mark.parametrize("stage", ["manifest", "preflight", "compute", "benchmark"])
def test_scientific_stages_cannot_use_validation_revision(stage, monkeypatch):
    monkeypatch.setattr(sys, "argv", ["run", "--stage", stage, "--validation-revision", "r1"])
    monkeypatch.setattr(run, "load_settings", lambda *args: pytest.fail("must reject before loading execution settings"))
    with pytest.raises(SystemExit) as error:
        run.main()
    assert error.value.code == 2


def test_revision_receipt_binding_rejects_missing_or_wrong_identity(revision_files):
    settings, manifest = revision_files
    binding = revision.prepare_validation_revision(settings, manifest)
    revision.verify_revision_binding(settings, binding, "r1")
    for bad in ({}, {**binding, "validation_revision_sha256": "0" * 64}):
        with pytest.raises(ValueError, match="binding mismatch"):
            revision.verify_revision_binding(settings, bad, "r1")
    with pytest.raises(ValueError, match="binding mismatch"):
        revision.verify_revision_binding(settings, binding)


@pytest.mark.parametrize("value", ["../r1", "r0", "r1/x", "", "/tmp/r1"])
def test_revision_paths_are_bounded(revision_files, value):
    settings, _ = revision_files
    with pytest.raises(ValueError, match="revision must"):
        revision.revision_root(settings, value)


def test_full_revision_gate_aggregate_check_keeps_rows_and_failed_gate(saved_run, monkeypatch):
    from experiments.joint_vaccination_transition import recovery, validation
    from experiments.joint_vaccination_transition.io import write_json_gz_atomic
    from experiments.first_opt_screening_dynamics.io import sha256_file

    settings, manifest, source, raw, old_root = saved_run
    source["r0_index"] = 10
    write_json_gz_atomic(old_root / "prepared.json.gz", {"manifest_sha256": raw["manifest_sha256"], "rows": [source]})
    write_json_atomic(old_root / "preflight.json", {"status": "valid", "error_count": 0, "manifest_sha256": raw["manifest_sha256"], "prepared_sha256": sha256_file(old_root / "prepared.json.gz")})
    raw_relative = recovery._relative_row(source, "raw")
    final_relative = recovery._relative_row(source, "final")
    write_json_gz_atomic(old_root / raw_relative, raw)
    final = {**raw, "stage": "final", "raw_sha256": sha256_file(old_root / raw_relative), "neighbor_raw_sha256": {}}
    write_json_gz_atomic(old_root / final_relative, final)
    binding = recovery.adopt_original_outputs(settings, manifest, [source], workers=1)
    digest = configuration.manifest_sha256(settings)
    prepared = {"manifest_sha256": digest, "rows": [source]}
    write_json_gz_atomic(settings.output_root / "prepared.json.gz", prepared)
    write_json_atomic(settings.output_root / "preflight.json", {"prepared_sha256": sha256_file(settings.output_root / "prepared.json.gz"), **binding})
    failed = settings.output_root / "cells_validation.json"
    write_json_atomic(failed, {"status": "invalid", "error_count": 95})
    target = revision.revision_root(settings, "r1")
    write_json_atomic(target / "revision.json", {"revision": "r1"})
    snapshots = {path: path.read_bytes() for path in (failed, settings.output_root / raw_relative, settings.output_root / final_relative, settings.output_root / "input_manifest.json")}
    checked = []
    def verify(settings, manifest, *, validation_revision=None):
        checked.append(validation_revision)
    monkeypatch.setattr(configuration, "verify_manifest", verify)
    monkeypatch.setattr(run, "verify_manifest", verify)
    monkeypatch.setattr(configuration, "load_settings", lambda path: settings)
    monkeypatch.setattr(run, "load_prepared", lambda settings: prepared)
    cells = validation.validate_cells(settings, manifest, 1, validation_revision="r1")
    metadata = run.aggregate(settings, manifest, validation_revision="r1")
    final_gate = validation.validate_aggregate(settings, manifest, validation_revision="r1")
    validation.validate_aggregate(settings, manifest, validation_revision="r1", check_only=True)
    assert checked == ["r1"] * 4
    for record in (cells, metadata, final_gate):
        assert record["manifest_sha256"] == digest
        revision.verify_revision_binding(settings, record, "r1")
    assert all(path.read_bytes() == payload for path, payload in snapshots.items())
    assert (target / "summary.csv.gz").exists()
    assert not (settings.output_root / "summary.csv.gz").exists()
    changed = json.loads((target / "validation.json").read_text())
    changed["validation_revision_sha256"] = "0" * 64
    write_json_atomic(target / "validation.json", changed)
    with pytest.raises(ValueError, match="binding mismatch"):
        validation.validate_aggregate(settings, manifest, validation_revision="r1", check_only=True)
