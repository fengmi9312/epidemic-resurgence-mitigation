"""Recovery preserves old bytes, audits science, and resumes exact prefixes."""
from copy import deepcopy
import os
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from experiments.first_opt_screening_dynamics.io import read_json_gz, sha256_file
from experiments.joint_vaccination_transition import configuration, engine, recovery, run, validation
from experiments.joint_vaccination_transition.io import write_json_atomic, write_json_gz_atomic
from test_joint_vaccination_transition import inputs


@pytest.fixture
def saved_run(inputs, tmp_path, monkeypatch):
    context, model_settings, source = inputs
    context.open_parameters = context.open_parameters.updated(transmission_matrix=np.full((8, 8), 0.5 / 8))
    first = np.asarray(source["first8"])
    source.update(row_id="example", profile="v6", r0=2.0, chunk_index=0, total_index=0, initial_intensity=0.0, initial_policy4=[0.0] * 4, buffer_policy4=[0.0] * 4, minimum_coverage8=[0.0] * 8, eligible_upper8=((1 - first) / 0.9).tolist(), minimum_rt=0.4, vmin=0.0, vmin_status="already_below_target", population_weights8=context.population_weights.tolist(), screening_weights4=context.screening_resource_weights.tolist(), total_population=context.total_population, contacts8=[8.0] * 8, contacts4=[8.0] * 4, first_totals_per_capita={name: float(w @ first) for name, w in context.objective_weights.items()})
    monkeypatch.setattr(engine, "source_context", lambda *args: (model_settings, context))
    monkeypatch.setattr(run, "source_context", lambda *args: (model_settings, context))
    monkeypatch.setattr(validation, "evaluate_fixed_first_state", lambda *args, **kwargs: first)
    search = configuration.load_settings().search
    cells = [engine.solve_cell(context, model_settings, source, index, search) for index in range(101)]
    old_root, new_root, snapshot = tmp_path / "original", tmp_path / "recovery", tmp_path / "snapshot"
    original_config = snapshot / "config/experiments/joint_vaccination_transition_v1.json"
    write_json_atomic(original_config, {"search": search})
    original = {"schema_version": "1.0", "row_count": 1, "cell_count": 101, "profiles": ["v6"], "objectives": ["deaths"], "r0_values": [2.0], "budgets": [i / 100 for i in range(101)], "expected_row_ids": ["example"], "source_records": [], "scientific_code_records": [{"path": "config/experiments/joint_vaccination_transition_v1.json", "sha256": sha256_file(original_config), "bytes": original_config.stat().st_size}]}
    write_json_atomic(old_root / "input_manifest.json", original)
    old_digest = sha256_file(old_root / "input_manifest.json")
    original_copy = tmp_path / "old_manifest.json"
    write_json_atomic(original_copy, {"manifest": original, "sha256": old_digest})
    relative = lambda path: path.relative_to(configuration.ROOT).as_posix()
    settings = SimpleNamespace(config_path=tmp_path / "config.json", output_root=new_root, log_root=tmp_path / "logs", budgets=tuple(original["budgets"]), search=search, recovery={"original_output_root": relative(old_root), "original_manifest_path": relative(original_copy), "original_manifest_sha256": old_digest, "original_tree_root": relative(snapshot)})
    manifest = {**original, "recovery": settings.recovery}
    write_json_atomic(new_root / "input_manifest.json", manifest)
    write_json_gz_atomic(old_root / "prepared.json.gz", {"manifest_sha256": old_digest, "rows": [source]})
    write_json_atomic(old_root / "preflight.json", {"status": "valid", "error_count": 0, "manifest_sha256": old_digest, "prepared_sha256": sha256_file(old_root / "prepared.json.gz")})
    raw = {"schema_version": "1.0", "manifest_sha256": old_digest, "row_id": "example", "stage": "raw", "source": source, "cells": cells}
    monkeypatch.setattr(recovery, "load_settings", lambda *args: settings)
    monkeypatch.setattr(run, "load_settings", lambda *args: settings)
    return settings, manifest, source, raw, old_root


def test_adoption_replays_and_keeps_original_raw_and_final_bytes(saved_run):
    settings, manifest, source, raw, old_root = saved_run
    raw_relative, final_relative = recovery._relative_row(source, "raw"), recovery._relative_row(source, "final")
    write_json_gz_atomic(old_root / raw_relative, raw)
    final = {**raw, "stage": "final", "raw_sha256": sha256_file(old_root / raw_relative), "neighbor_raw_sha256": {}}
    write_json_gz_atomic(old_root / final_relative, final)
    binding = recovery.adopt_original_outputs(settings, manifest, [source], workers=1)
    receipt, _ = recovery.load_recovery(settings)
    assert receipt["adopted_counts"] == {"raw": 1, "checkpoint": 0, "final": 1}
    for relative in (raw_relative, final_relative):
        assert (old_root / relative).read_bytes() == (settings.output_root / relative).read_bytes()
    recovery.verify_recovery_binding(settings, binding)
    assert run._compute_row((str(settings.config_path), source, configuration.manifest_sha256(settings))) == "example"
    assert run._refine_row((str(settings.config_path), source, [], configuration.manifest_sha256(settings))) == "example"
    # The synchronized copy proves its lineage without the original output tree.
    settings.recovery["original_output_root"] = "missing_original_output"
    recovery.verify_adopted_files(settings)
    assert recovery.accepted_manifest(settings, settings.output_root / final_relative, final) == raw["manifest_sha256"]


def test_missing_neighbor_prevents_final_adoption_but_preserves_valid_raw(saved_run):
    settings, manifest, source, raw, old_root = saved_run
    raw_relative = recovery._relative_row(source, "raw")
    write_json_gz_atomic(old_root / raw_relative, raw)
    final = {**raw, "stage": "final", "raw_sha256": sha256_file(old_root / raw_relative), "neighbor_raw_sha256": {"missing_neighbor": "unavailable"}}
    write_json_gz_atomic(old_root / recovery._relative_row(source, "final"), final)
    recovery.adopt_original_outputs(settings, manifest, [source], workers=1)
    receipt, _ = recovery.load_recovery(settings)
    assert receipt["adopted_counts"]["raw"] == 1
    assert receipt["adopted_counts"]["final"] == 0
    assert "raw/neighbor" in receipt["rejected"][0]["reason"]


@pytest.mark.parametrize("corruption", ["bytes", "relabel", "unlisted_path", "receipt_binding"])
def test_adopted_rows_require_exact_hash_path_manifest_and_gate(saved_run, corruption):
    settings, manifest, source, raw, old_root = saved_run
    relative = recovery._relative_row(source, "raw")
    write_json_gz_atomic(old_root / relative, raw)
    binding = recovery.adopt_original_outputs(settings, manifest, [source], workers=1)
    target = settings.output_root / relative
    changed = deepcopy(raw)
    if corruption == "bytes":
        changed["cells"][0]["joint"]["third8"][0] += 0.1
        write_json_gz_atomic(target, changed)
    elif corruption == "relabel":
        changed["manifest_sha256"] = configuration.manifest_sha256(settings)
    elif corruption == "unlisted_path":
        target = settings.output_root / "unlisted.json.gz"
        write_json_gz_atomic(target, changed)
    else:
        binding["recovery_adoption_sha256"] = "wrong"
        with pytest.raises(ValueError, match="pinned gate"):
            recovery.verify_recovery_binding(settings, binding)
        return
    with pytest.raises(ValueError, match="adoption|relabeled"):
        recovery.accepted_manifest(settings, target, changed)


def test_checkpoint_resume_only_solves_missing_suffix_and_records_lineage(saved_run, monkeypatch):
    settings, manifest, source, raw, old_root = saved_run
    checkpoint = {"manifest_sha256": raw["manifest_sha256"], "source": source, "cells": raw["cells"][:99]}
    write_json_gz_atomic(old_root / "checkpoints/example.json.gz", checkpoint)
    recovery.adopt_original_outputs(settings, manifest, [source], workers=1)
    original_bytes = (old_root / "checkpoints/example.json.gz").read_bytes()
    calls = []
    def solve(context, model, source, index, search, previous=None):
        calls.append(index)
        assert previous["budget_index"] == index - 1
        return deepcopy(raw["cells"][index])
    monkeypatch.setattr(run, "solve_cell", solve)
    run._compute_row((str(settings.config_path), source, configuration.manifest_sha256(settings)))
    assert calls == [99, 100]
    result_path = run.row_path(settings, source, raw=True)
    result = read_json_gz(result_path)
    assert result["manifest_sha256"] != raw["manifest_sha256"]
    assert result["cells"][:99] == checkpoint["cells"]
    assert result["recovery_lineage"][0]["original_manifest_sha256"] == raw["manifest_sha256"]
    assert (settings.output_root / "provenance/checkpoints/example.json.gz").read_bytes() == original_bytes
    recovery.accepted_manifest(settings, result_path, result)
    result["recovery_lineage"] = []
    with pytest.raises(ValueError, match="lineage"):
        recovery.accepted_manifest(settings, result_path, result)


@pytest.mark.parametrize("corruption", ["budget_index", "budget_value", "state", "too_long"])
def test_original_checkpoint_prefix_is_strictly_audited(saved_run, corruption):
    settings, _, source, raw, _ = saved_run
    checkpoint = {"manifest_sha256": raw["manifest_sha256"], "source": source, "cells": deepcopy(raw["cells"][:2])}
    if corruption == "budget_index":
        checkpoint["cells"][1]["budget_index"] = 2
    elif corruption == "budget_value":
        checkpoint["cells"][1]["vaccine_budget"] = 0.2
    elif corruption == "state":
        checkpoint["cells"][1]["joint"]["third8"][0] += 0.1
    else:
        checkpoint["cells"] *= 52
    with pytest.raises(ValueError):
        recovery._validate_saved(checkpoint, source, settings.budgets, raw["manifest_sha256"], "checkpoint")


def test_refining_adopted_raw_stamps_new_manifest_and_preserves_raw_lineage(saved_run):
    settings, manifest, source, raw, old_root = saved_run
    relative = recovery._relative_row(source, "raw")
    write_json_gz_atomic(old_root / relative, raw)
    recovery.adopt_original_outputs(settings, manifest, [source], workers=1)
    run._refine_row((str(settings.config_path), source, [], configuration.manifest_sha256(settings)))
    final_path = run.row_path(settings, source)
    final = read_json_gz(final_path)
    assert final["manifest_sha256"] == configuration.manifest_sha256(settings)
    assert final["recovery_lineage"] == [{"path": relative, "sha256": sha256_file(old_root / relative), "original_manifest_sha256": raw["manifest_sha256"]}]
    assert final["raw_sha256"] == sha256_file(settings.output_root / relative)
    recovery.accepted_manifest(settings, final_path, final)
    validation.validate_row(final, source, settings.budgets, final["manifest_sha256"])
    assert read_json_gz(settings.output_root / relative)["manifest_sha256"] == raw["manifest_sha256"]


def test_recovery_config_preserves_science_and_original_default():
    original = configuration.load_settings()
    recovered = configuration.load_settings(configuration.ROOT / "config/experiments/joint_vaccination_transition_v1_recovery1.json")
    assert original.recovery is None
    assert original.search == recovered.search
    assert original.budgets == recovered.budgets
    assert original.output_root != recovered.output_root
    assert recovery.original_manifest(recovered)["cell_count"] == 367236


def test_mixed_original_raw_and_new_final_pass_every_gate_and_reject_changed_receipt(saved_run, monkeypatch):
    settings, manifest, source, raw, old_root = saved_run
    source["r0_index"] = 10
    write_json_gz_atomic(old_root / "prepared.json.gz", {"manifest_sha256": raw["manifest_sha256"], "rows": [source]})
    write_json_atomic(old_root / "preflight.json", {"status": "valid", "error_count": 0, "manifest_sha256": raw["manifest_sha256"], "prepared_sha256": sha256_file(old_root / "prepared.json.gz")})
    write_json_gz_atomic(old_root / recovery._relative_row(source, "raw"), raw)
    binding = recovery.adopt_original_outputs(settings, manifest, [source], workers=1)
    digest = configuration.manifest_sha256(settings)
    prepared = {"manifest_sha256": digest, "rows": [source]}
    write_json_gz_atomic(settings.output_root / "prepared.json.gz", prepared)
    write_json_atomic(settings.output_root / "preflight.json", {**binding, "prepared_sha256": sha256_file(settings.output_root / "prepared.json.gz")})
    monkeypatch.setattr(run, "load_prepared", lambda *args: prepared)
    monkeypatch.setattr(configuration, "verify_manifest", lambda *args: None)
    monkeypatch.setattr(run, "verify_manifest", lambda *args: None)
    monkeypatch.setattr(configuration, "load_settings", lambda *args: settings)
    run._refine_row((str(settings.config_path), source, [], digest))
    gate = validation.validate_cells(settings, manifest, workers=1)
    assert gate["error_count"] == 0 and gate["cell_count"] == 101
    metadata = run.aggregate(settings, manifest)
    assert metadata["recovery_adoption_sha256"] == binding["recovery_adoption_sha256"]
    validation.validate_aggregate(settings, manifest)
    assert validation.validate_aggregate(settings, manifest, check_only=True)["cell_count"] == 101
    receipt, _ = recovery.load_recovery(settings)
    receipt = deepcopy(receipt)
    receipt["rejected"].append({"reason": "changed after gates"})
    write_json_atomic(settings.output_root / "recovery_adoption.json", receipt)
    with pytest.raises(ValueError, match="pinned gate"):
        validation.validate_aggregate(settings, manifest, check_only=True)


@pytest.mark.parametrize("nested", ["outputs/recovery/rows_raw/chunk_03", "outputs/recovery/checkpoints", "outputs/recovery/provenance", "logs/recovery/chunks"])
def test_nested_write_alias_cannot_mutate_original_run(tmp_path, monkeypatch, nested):
    original = configuration.safe_write_path(tmp_path / "original")
    original.mkdir()
    sentinel = original / "existing.json"
    sentinel.write_bytes(b"original immutable bytes")
    alias = configuration.safe_write_path(tmp_path / nested)
    alias.parent.mkdir(parents=True, exist_ok=True)
    if os.name == "nt":
        # The Windows sandbox disallows creating reparse points. Supply the
        # exact resolve result a directory junction would return; retain real
        # file writes so a missing boundary check would overwrite the sentinel.
        resolve = Path.resolve
        def resolve_alias(path, *args, **kwargs):
            absolute = Path(os.path.abspath(path))
            return original / absolute.relative_to(alias) if absolute.is_relative_to(alias) else resolve(path, *args, **kwargs)
        monkeypatch.setattr(Path, "resolve", resolve_alias)
    else:
        alias.symlink_to(original, target_is_directory=True)
    try:
        for filename in ("existing.json", "missing.json"):
            with pytest.raises(ValueError, match="alias or symbolic link"):
                write_json_atomic(alias / filename, {"replacement": True})
        assert sentinel.read_bytes() == b"original immutable bytes"
        assert not (original / "missing.json").exists()
    finally:
        # Remove only the link itself; never recurse into its target.
        if os.name != "nt":
            alias.unlink()
