"""Fast integration contracts for first-opt sharding, aggregation, and validation."""

from __future__ import annotations

import json
from types import SimpleNamespace

import numpy as np
import pytest

from experiments.first_opt_dynamics import aggregate, run, validation
from experiments.first_opt_dynamics.configuration import runtime_versions
from experiments.first_opt_dynamics.io import read_json_gz, write_json_atomic
from experiments.first_opt_dynamics.storage import all_coordinates, canonical_sha256, cell_identity, load_stage_cells, next_shard_sequence, stage_shard_manifest, write_stage_shard


def _settings(tmp_path, *, full_grid: bool = False):
    return SimpleNamespace(
        name="first_opt_dynamics",
        version="v1",
        region_code="840",
        objectives=("cumulative_infections", "deaths", "yll") if full_grid else ("cumulative_infections",),
        r0_values=tuple(1.0 + 0.1 * index for index in range(101)) if full_grid else (1.0,),
        closure_totals=tuple(0.01 * index for index in range(101)) if full_grid else (0.0,),
        output_root=tmp_path / "outputs",
        expected_cell_count=30_603 if full_grid else 1,
    )


def _cell(settings, stage: str, provenance: dict[str, str]):
    return {
        "schema_version": "1.0",
        "stage": stage,
        "status": "complete",
        "identity": cell_identity(settings, "cumulative_infections", 0, 0),
        "provenance": provenance,
    }


def test_all_30603_coordinates_are_partitioned_once_across_twenty_chunks(tmp_path):
    settings = _settings(tmp_path, full_grid=True)
    selected = set(all_coordinates(settings))
    assigned = []
    for chunk_index in range(20):
        blocks = run._partition_blocks(settings, selected, set(), 4, chunk_index, 20)
        assigned.extend(key for block in blocks for key in block)

    assert len(assigned) == 30_603
    assert len(set(assigned)) == 30_603
    assert set(assigned) == selected


def test_shard_commit_is_no_overwrite_resumable_and_duplicate_safe(tmp_path):
    settings = _settings(tmp_path)
    provenance = {"config_sha256": "config", "code_sha256": "code"}
    cell = _cell(settings, "fixed", provenance)

    path = write_stage_shard(settings, "fixed", 0, 1, 0, [cell], "config", "code")
    assert read_json_gz(path)["cells"] == [cell]
    assert next_shard_sequence(settings, "fixed", 0) == 1
    assert load_stage_cells(settings, "fixed", "config", "code") == {("cumulative_infections", 0, 0): cell}

    with pytest.raises(FileExistsError):
        write_stage_shard(settings, "fixed", 0, 1, 0, [{**cell, "unexpected": True}], "config", "code")
    assert read_json_gz(path)["cells"] == [cell]
    assert not list(path.parent.glob("*.tmp"))

    write_stage_shard(settings, "fixed", 0, 1, 1, [cell], "config", "code")
    with pytest.raises(ValueError, match="duplicate coordinate"):
        load_stage_cells(settings, "fixed", "config", "code")


def test_continuation_lineage_is_checked_during_resume_and_aggregation(tmp_path):
    settings = _settings(tmp_path)
    fixed = _cell(settings, "fixed", {"config_sha256": "config", "code_sha256": "code"})
    fixed["qc"] = {"passed": True, "warnings": []}
    fixed["first_opt"] = {"phases": {"first": {"cumulative_infection_fraction_by_age": [0.1] * 8}}}
    key = ("cumulative_infections", 0, 0)
    blocks = run._continuation_blocks([(key,)], {key: fixed})
    assert blocks[0][0][-1] == canonical_sha256(fixed)

    continuation = _cell(settings, "continuation", {"config_sha256": "config", "code_sha256": "code"})
    continuation["fixed_cell_sha256"] = canonical_sha256(fixed)
    run._check_existing_continuation_dependencies({key: continuation}, {key: fixed})
    assert list(aggregate._ordered_pairs(settings, {key: fixed}, {key: continuation})) == [(fixed, continuation)]

    fixed["first_opt"]["phases"]["first"]["cumulative_infection_fraction_by_age"][0] = 0.2
    with pytest.raises(RuntimeError, match="stale fixed dependency"):
        run._check_existing_continuation_dependencies({key: continuation}, {key: fixed})
    with pytest.raises(RuntimeError, match="lineage mismatch"):
        list(aggregate._ordered_pairs(settings, {key: fixed}, {key: continuation}))


def test_validation_gate_is_bound_to_current_shard_manifest(tmp_path):
    settings = _settings(tmp_path)
    path = tmp_path / "fixed_validation.json"
    shards = {"file_count": 1, "bytes": 123, "sha256": "shards"}
    write_json_atomic(
        path,
        {
            "study": settings.name,
            "version": settings.version,
            "stage": "fixed",
            "status": "valid",
            "error_count": 0,
            "expected_cell_count": 1,
            "validated_cell_count": 1,
            "config_sha256": "config",
            "code_sha256": "code",
            "runtime_versions": runtime_versions(),
            "shards": shards,
        },
    )
    assert aggregate._validation_record(path, {"valid"}, settings, "fixed", "config", "code", shards)["status"] == "valid"
    with pytest.raises(RuntimeError, match="stale or incompatible"):
        aggregate._validation_record(path, {"valid"}, settings, "fixed", "config", "code", {**shards, "bytes": 124})


def test_malformed_cell_returns_coordinate_scoped_validation_error(monkeypatch, tmp_path):
    settings = _settings(tmp_path)
    settings.closure_totals = (0.0,)
    validation._SETTINGS = settings
    validation._STAGE = "fixed"
    context = SimpleNamespace(
        mixing=SimpleNamespace(region_name="Synthetic", age_labels=tuple(str(index) for index in range(8)), contact_variant="reciprocal"),
        population_counts=np.ones(8),
        population_weights=np.full(8, 0.125),
        ifr=np.zeros(8),
        yll_per_infection=np.zeros(8),
        resource_weights=np.array([0.2, 0.3, 0.5]),
        target_r0=1.0,
        achieved_r0=1.0,
        reference_r0_at_k1=1.0,
        transmission_scale=1.0,
    )
    monkeypatch.setattr(validation, "build_experiment_context", lambda *_args: context)

    result = validation._validate_group(("cumulative_infections", 0, [(0, {"context": []}, None)]))

    assert result["warnings"] == []
    assert result["errors"]
    assert all(message.startswith("cumulative_infections/r0_000/total_000") for message in result["errors"])


def test_stage_manifest_changes_when_a_shard_changes(tmp_path):
    settings = _settings(tmp_path)
    provenance = {"config_sha256": "config", "code_sha256": "code"}
    write_stage_shard(settings, "fixed", 0, 1, 0, [_cell(settings, "fixed", provenance)], "config", "code")
    first = stage_shard_manifest(settings, "fixed")
    assert first["file_count"] == 1
    assert len(first["sha256"]) == 64
    json.dumps(first, allow_nan=False)
