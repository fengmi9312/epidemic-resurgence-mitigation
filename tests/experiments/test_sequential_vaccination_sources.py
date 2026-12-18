"""Read-only source provenance and isolated sequential-configuration boundaries."""
import copy
import gzip
import hashlib
import json
from pathlib import Path

import pytest

from experiments.sequential_vaccination_transition import configuration as config
from experiments.sequential_vaccination_transition import sources


@pytest.fixture
def raw_config():
    return json.loads(config.DEFAULT_CONFIG.read_text(encoding="utf-8"))


def write_config(tmp_path, monkeypatch, raw):
    monkeypatch.setattr(config, "ROOT", tmp_path)
    path = tmp_path / "config.json"
    path.write_text(json.dumps(raw), encoding="utf-8")
    return path


def test_config_keeps_new_identity_and_uncalibrated_resources(raw_config, tmp_path, monkeypatch):
    loaded = config.load_config(write_config(tmp_path, monkeypatch, raw_config))
    assert loaded["study"] == "sequential_vaccination_transition"
    assert loaded["production_ready"] is False
    assert all(v is None for v in loaded["resources"].values())
    assert loaded["search"]["acceptance_scaled_tolerance"] == 1e-6
    assert loaded["config_sha256"] != loaded["source"]["frozen_dependencies"]["sha256"]


@pytest.mark.parametrize("mutate,match", [
    (lambda d: d.update(study="joint_vaccination_transition"), "independent sequential"),
    (lambda d: d.update(production_ready=True), "readiness"),
    (lambda d: d["artifacts"].update(output_root="outputs/joint_vaccination_transition/v2_refinement"), "isolated"),
    (lambda d: d["artifacts"].update(log_root="../outside"), "isolated"),
    (lambda d: d["source"].update(root="outputs/joint_vaccination_transition/v3_partial_preview_p1"), "accepted v2"),
    (lambda d: d["source"]["pins"].pop("prepared_sha256"), "complete source"),
    (lambda d: d["source"]["lineage_pins"].update(validation_sha256="bad"), "complete source"),
    (lambda d: d["source"]["frozen_dependencies"].update(path="../manifest.json"), "dependency"),
    (lambda d: d["grid"].update(cell_count=316231), "fixed36"),
    (lambda d: d["search"].update(de_repeats=1), "two DE"),
    (lambda d: d["search"].update(de_population=4), "iteration"),
    (lambda d: d["search"].update(local_maxiter=True), "iteration"),
    (lambda d: d["search"].update(local_ftol=float("nan")), "finite"),
    (lambda d: d["search"].update(acceptance_scaled_tolerance=1.1e-6), "tolerances"),
    (lambda d: d["search"].update(distinct_start_tolerance=1e-5), "tolerances"),
    (lambda d: d["resources"].update(cpus_per_job=32), "uncalibrated"),
])
def test_config_rejects_identity_scope_threshold_or_resource_changes(raw_config, tmp_path, monkeypatch, mutate, match):
    mutate(raw_config)
    with pytest.raises(ValueError, match=match):
        config.load_config(write_config(tmp_path, monkeypatch, raw_config))


def test_owned_rejects_similar_prefix_and_parent_escape(tmp_path, monkeypatch):
    monkeypatch.setattr(config, "ROOT", tmp_path)
    with pytest.raises(ValueError, match="escapes"):
        config.owned(tmp_path.with_name(tmp_path.name + "-backup") / "data.json")
    with pytest.raises(ValueError, match="escapes"):
        config.owned("../outside.json")


@pytest.fixture
def row_fixture(tmp_path, monkeypatch):
    monkeypatch.setattr(config, "ROOT", tmp_path)
    expected = sources.expected_sources()
    chosen = [s for s in expected if s["chunk_index"] == 12 and 73 <= s["total_index"] <= 75]
    binding = {"manifest_sha256": "a" * 64, "seed_generation_manifest_sha256": "b" * 64, "seed_summary_sha256": "c" * 64, "seed_validation_revision_sha256": "d" * 64}
    rows, digests, original, files = {}, {}, {}, {}
    policy = {"coverage8": [0.] * 8, "screening4": [0.] * 4}
    for source in chosen:
        row_id = source["row_id"]
        original[row_id] = "e" * 64
        row = {"schema_version": "1.0", "stage": "final", "row_id": row_id, "source": source, "seed_row_sha256": original[row_id], **binding,
               "cells": [{"budget_index": b, "vaccine_budget": b / 100, "vaccine_only": copy.deepcopy(policy), "sequential": copy.deepcopy(policy)} for b in range(101)]}
        path = tmp_path / config.SEED_ROOT / "rows/chunk_12" / f"{row_id}.json.gz"
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(gzip.compress(json.dumps(row).encode(), mtime=0))
        rows[(12, source["total_index"])] = source
        digests[row_id] = hashlib.sha256(path.read_bytes()).hexdigest()
        files[row_id] = path
    loaded = sources.Sources({"config_sha256": "f" * 64}, {}, {"seed_row_digests": original}, rows, digests, {"source_binding": binding})
    return loaded, files


def test_case_reads_only_three_rows_and_four_ordered_neighbors(row_fixture, monkeypatch):
    loaded, files = row_fixture
    calls = []
    real_read = sources.read_json
    def tracked(path, expected=None):
        calls.append(Path(path))
        return real_read(path, expected)
    monkeypatch.setattr(sources, "read_json", tracked)
    case = sources.load_case(loaded, 12, 74, 25)
    assert len(calls) == 3 and set(calls) == set(files.values())
    assert [(n["coordinate"]["initial_index"], n["coordinate"]["budget_index"]) for n in case["neighbors"]] == [(73, 25), (75, 25), (74, 24), (74, 26)]
    assert case["cell"]["budget_index"] == 25
    assert len(case["binding"]["loaded_row_sha256"]) == 3


def test_case_drops_out_of_grid_budget_neighbor(row_fixture):
    loaded, _ = row_fixture
    case = sources.load_case(loaded, 12, 74, 0)
    assert len(case["neighbors"]) == 3
    assert all(n["coordinate"]["budget_index"] >= 0 for n in case["neighbors"])


@pytest.mark.parametrize("coordinates", [(36, 74, 25), (12, -1, 25), (12, 74, 101), (12, True, 25), (12, 74, 25.)])
def test_case_rejects_invalid_coordinates_before_io(row_fixture, coordinates):
    loaded, _ = row_fixture
    with pytest.raises(ValueError, match="coordinate"):
        sources.load_case(loaded, *coordinates)


def test_row_hash_fails_before_decoding(row_fixture):
    loaded, files = row_fixture
    source = loaded.rows[(12, 74)]
    files[source["row_id"]].write_bytes(b"corrupted gzip")
    with pytest.raises(ValueError, match="SHA-256"):
        sources.load_row(loaded, source)


@pytest.mark.parametrize("mutate,match", [
    (lambda row: row.update(manifest_sha256="0" * 64), "identity"),
    (lambda row: row.update(seed_row_sha256="0" * 64), "original-row"),
    (lambda row: row.update(stage="intermediate"), "final v2"),
    (lambda row: row["source"].update(total_index=72), "source"),
    (lambda row: row["cells"].pop(), "101 budgets"),
    (lambda row: row["cells"][25].update(budget_index=26), "budget coordinate"),
    (lambda row: row["cells"][25]["sequential"].update(screening4=[0.] * 3), "finite dimensions"),
    (lambda row: row["cells"][25]["vaccine_only"].update(coverage8=[float("nan")] * 8), "finite dimensions"),
])
def test_even_rehashed_row_must_preserve_source_and_coordinates(row_fixture, mutate, match):
    loaded, files = row_fixture
    source = loaded.rows[(12, 74)]
    row_id = source["row_id"]
    path = files[row_id]
    row = json.loads(gzip.decompress(path.read_bytes()))
    mutate(row)
    path.write_bytes(gzip.compress(json.dumps(row).encode(), mtime=0))
    loaded.row_digests[row_id] = hashlib.sha256(path.read_bytes()).hexdigest()
    with pytest.raises(ValueError, match=match):
        sources.load_row(loaded, source)


@pytest.mark.parametrize("change", [{"status": "invalid"}, {"error_count": 1}, {"errors": ["hidden"]}, {"row_count": 3535}, {"cell_count": 316231}, {"manifest_sha256": "b" * 64}])
def test_complete_source_gate_cannot_be_replaced_with_partial_or_wrong_identity(change):
    binding = {"manifest_sha256": "a" * 64}
    gate = {**binding, "status": "valid_with_warnings", "error_count": 0, "errors": [], "row_count": 3636, "cell_count": 367236, **change}
    with pytest.raises(ValueError):
        sources.check_gate(gate, binding)


def test_complete_mapping_is_not_the31_combination_preview():
    rows = sources.expected_sources()
    assert len(rows) == 3636 and len({r["row_id"] for r in rows}) == 3636
    assert [r["chunk_index"] for r in rows[::101]] == list(range(36))
    assert rows[12 * 101]["profile"] == "v6"
    assert rows[12 * 101]["r0"] == 2.
    assert rows[-1]["objective"] == "yll" and rows[-1]["initial_intensity"] == 1.


def test_modified_config_dictionary_is_not_silently_reloaded(raw_config, tmp_path, monkeypatch):
    loaded = config.load_config(write_config(tmp_path, monkeypatch, raw_config))
    loaded["search"]["local_maxiter"] += 1
    with pytest.raises(ValueError, match="configuration changed"):
        sources.load_sources(loaded)
