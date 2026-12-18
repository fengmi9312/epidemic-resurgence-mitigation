"""Restart metadata and final summary gates without numerical execution."""
import gzip
import hashlib
import json
from pathlib import Path

import pytest

from experiments.sequential_vaccination_transition import simple_run as run


def test_restart_configuration_is_explicit():
    value = run.load_config()
    assert value['version'] == 'v2_restart'
    assert value['resources']['compute'] == {'cpus': 32, 'memory_gib': 120, 'hours': 120}
    assert value['search']['de_repeats'] == 2
    assert value['search']['acceptance_scaled_tolerance'] == 1e-6


def test_old_configuration_is_not_a_restart():
    with pytest.raises(ValueError):
        run.load_config('config/experiments/sequential_vaccination_transition_v1.json')


def test_preference_has_zero_uniform_and_signed_contact_bias():
    assert run.preference([.5, .5], [1, 4], [.5, .5]) == 0
    assert run.preference([0, 1], [1, 4], [.5, .5]) == pytest.approx(30)


@pytest.mark.parametrize('value', [0, -1, None, True, 1.5])
def test_resource_requests_are_finite_positive_integers(monkeypatch, value):
    original = run.read_json(run.CONFIG)
    original['resources']['compute']['hours'] = value
    monkeypatch.setattr(run, 'read_json', lambda path: original)
    with pytest.raises(ValueError, match='finite positive'):
        run.load_config()


def test_manifest_requires_explicit_hash(monkeypatch):
    monkeypatch.setattr(run, 'record', lambda path: {'sha256': 'a'*64})
    with pytest.raises(ValueError, match='explicit deployed'):
        run.verify_manifest({}, None)
    with pytest.raises(ValueError, match='explicit deployed'):
        run.verify_manifest({}, 'b'*64)


def test_record_rejects_path_outside_repo():
    with pytest.raises(ValueError, match='escapes'):
        run.record(Path(run.ROOT).parent / 'foreign.json')


def test_run_does_not_import_retired_runtime():
    import ast
    tree = ast.parse(Path(run.__file__).read_text())
    imports = [node for node in ast.walk(tree) if isinstance(node, (ast.Import, ast.ImportFrom))]
    names = [alias.name for node in imports for alias in node.names]
    assert not {'runtime', 'artifacts', 'grid', 'solve_cell'} & set(names)


def test_summary_consumes_the_accepted_chunk_pin(monkeypatch):
    from experiments.sequential_vaccination_transition import simple_grid as grid
    accepted = {'path': 'accepted-chunk.json', 'sha256': 'a'*64, 'bytes': 1}
    monkeypatch.setattr(run, 'read_gate', lambda *args: ({}, {'chunks': [{'record': accepted}] * 36}))
    seen = []
    def changed(item):
        seen.append(item)
        raise ValueError('artifact hash mismatch')
    monkeypatch.setattr(grid, 'read_record', changed)
    with pytest.raises(ValueError, match='hash mismatch'):
        next(run.iter_summary({'manifest_sha256': 'b'*64}, None))
    assert seen == [accepted]


def test_gate_rejects_changed_accepted_bytes(monkeypatch):
    monkeypatch.setattr(run, 'record', lambda *args: {'sha256': 'changed'})
    with pytest.raises(ValueError, match='bytes changed'):
        run.read_gate({'output_root': 'outputs/sequential_vaccination_transition/v2_restart'}, 'cells_validation', {'sha256': 'accepted'})


def test_summary_rejects_extra_columns(monkeypatch, tmp_path):
    monkeypatch.setattr(run, 'ROOT', tmp_path)
    with gzip.open(tmp_path / 'summary.csv.gz', 'wt') as stream:
        stream.write('value,unexpected\n1,extra\n')
    item = run.record('summary.csv.gz')
    monkeypatch.setattr(run, 'read_gate', lambda *args: ({}, {'summary': item, 'cells_validation': {}}))
    monkeypatch.setattr(run, 'iter_summary', lambda *args: iter([{'value': 1}]))
    with pytest.raises(ValueError, match='columns'):
        run.validate_aggregate({}, None, check_only=True)
