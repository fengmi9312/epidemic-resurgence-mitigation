"""Mixed-source gates reject missing, failed or substituted scheduler/science inputs."""
from copy import deepcopy
from types import SimpleNamespace

import pytest

from experiments.sequential_vaccination_transition import repair24_run as run


def test_finite_configuration_keeps_old_limits():
    config = run.load_config()
    original = run.base.load_config()
    assert config['search'] == {**original['search'], 'local_maxiter': 800}
    assert config['repair_rounds'] == 2
    assert config['chunk_index'] == 24
    assert config['output_root'] != original['output_root']
    assert run.scientific_contract(config)['failed_audit_candidate_adoption'] is False


def test_mixed_inventory_has_exactly_one_repair():
    contract = run.scientific_contract(run.load_config())
    sources = contract['mixed_sources']
    assert sources['repair_chunks'] == [24]
    assert len(sources['original_chunks']) == 35
    assert sorted(sources['original_chunks'] + sources['repair_chunks']) == list(range(36))


def scheduler_fixture(monkeypatch):
    config = {**run.load_config(), 'manifest_sha256': 'a' * 64}
    receipt = run.ROOT / config['log_root'] / 'submissions' / 'test.json'
    jobs = [{'stage': stage, 'id': str(500 + i)} for i, stage in enumerate(run.STAGES)]
    submission = {'status': 'released', 'version': run.VERSION, 'manifest_sha256': config['manifest_sha256'], 'jobs': jobs}
    monkeypatch.setattr(run.base, 'read_json', lambda path: submission if str(path) == str(receipt) else {'receipt': str(receipt)})
    monkeypatch.setattr(run, 'record', lambda path: {'path': str(path), 'sha256': 'b' * 64, 'bytes': 1})
    identifiers = ['38504770', '500', '501', *(f'38504771_{i}' for i in range(36) if i != 24)]
    return config, submission, identifiers


def test_scheduler_requires_each_accepted_source(monkeypatch):
    config, _, identifiers = scheduler_fixture(monkeypatch)
    raw = ''.join(f'{identifier}|COMPLETED|0:0|\n' for identifier in identifiers)
    monkeypatch.setattr(run.subprocess, 'run', lambda *a, **kw: SimpleNamespace(stdout=raw, stderr=''))
    evidence = run.validate_source_jobs(config)
    assert len(evidence['allocations']) == 38
    assert '38504771_24' not in evidence['allocations']
    assert evidence['old_failed_chunk24_claimed_success'] is False


@pytest.mark.parametrize('fault', ['missing', 'failed', 'nonzero', 'duplicate', 'old24', 'foreign', 'malformed'])
def test_scheduler_rejects_bad_mixed_sources(monkeypatch, fault):
    config, _, identifiers = scheduler_fixture(monkeypatch)
    lines = [f'{identifier}|COMPLETED|0:0|' for identifier in identifiers]
    if fault == 'missing':
        lines.pop()
    elif fault == 'failed':
        lines[-1] = lines[-1].replace('COMPLETED', 'FAILED')
    elif fault == 'nonzero':
        lines[-1] = lines[-1].replace('0:0', '1:0')
    elif fault == 'duplicate':
        lines.append(lines[0])
    elif fault == 'old24':
        lines.append('38504771_24|COMPLETED|0:0|')
    elif fault == 'foreign':
        lines.append('123456|COMPLETED|0:0|')
    else:
        lines.append('not accounting')
    monkeypatch.setattr(run.subprocess, 'run', lambda *a, **kw: SimpleNamespace(stdout='\n'.join(lines), stderr=''))
    with pytest.raises(ValueError):
        run.validate_source_jobs(config)


@pytest.mark.parametrize('fault', ['status', 'version', 'manifest', 'duplicate_job'])
def test_source_accounting_requires_complete_released_receipt(monkeypatch, fault):
    config, submission, _ = scheduler_fixture(monkeypatch)
    if fault == 'status':
        submission['status'] = 'submitted'
    elif fault == 'version':
        submission['version'] = 'v2_restart'
    elif fault == 'manifest':
        submission['manifest_sha256'] = 'c' * 64
    else:
        submission['jobs'][-1]['id'] = submission['jobs'][0]['id']
    monkeypatch.setattr(run.subprocess, 'run', lambda *a, **kw: pytest.fail('must reject before scheduler query'))
    with pytest.raises(ValueError):
        run.validate_source_jobs(config)


def accepted_fixture(monkeypatch):
    config = {**run.load_config(), 'manifest_sha256': 'a' * 64}
    entries = [{'chunk_index': i, 'source_version': run.VERSION if i == 24 else 'v2_restart',
                'source_manifest_sha256': config['manifest_sha256'] if i == 24 else run.BASE_MANIFEST_SHA,
                'record': {'path': f'outputs/sequential_vaccination_transition/{run.VERSION if i == 24 else "v2_restart"}/chunks/chunk_{i:02d}/chunk.json'}} for i in range(36)]
    accepted = {'chunks': entries, 'base_manifest_sha256': run.BASE_MANIFEST_SHA}
    monkeypatch.setattr(run.base, 'read_gate', lambda *a: ({}, accepted))
    return config, accepted


@pytest.mark.parametrize('fault', ['missing', 'base_manifest', 'wrong_version', 'wrong_chunk', 'wrong_manifest', 'wrong_path'])
def test_summary_rejects_substituted_source_mapping(monkeypatch, fault):
    config, accepted = accepted_fixture(monkeypatch)
    if fault == 'missing':
        accepted['chunks'].pop()
    elif fault == 'base_manifest':
        accepted['base_manifest_sha256'] = 'd' * 64
    elif fault == 'wrong_path':
        accepted['chunks'][0]['record']['path'] = 'outputs/foreign/chunk.json'
    else:
        key, value = {'wrong_version': ('source_version', run.VERSION), 'wrong_chunk': ('chunk_index', 24), 'wrong_manifest': ('source_manifest_sha256', config['manifest_sha256'])}[fault]
        accepted['chunks'][0][key] = value
    monkeypatch.setattr(run, 'read_record', lambda item: {'binding': {'chunk_index': 0, 'manifest_sha256': run.BASE_MANIFEST_SHA}, 'final_rows': [{}]*101})
    with pytest.raises(ValueError):
        next(run.iter_summary(config, SimpleNamespace(rows={})))
