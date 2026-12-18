"""Mixed-source synchronization checks without remote calls or epidemic execution."""
from copy import deepcopy

import pytest

from experiments.sequential_vaccination_transition import repair24_sync as sync


def submission():
    jobs = []
    ids = [str(990001 + i) for i in range(5)]
    for i, stage in enumerate(sync.transport.STAGES):
        dependencies = [ids[i-1]] if i else []
        if i == 2:
            dependencies += ['38504771_0', '38504771_3', '38504771_12']
        jobs.append({'stage': stage, 'id': ids[i], 'depends_on': ids[i-1] if i else None, 'dependency_ids': dependencies})
    return {'status': 'released', 'version': sync.VERSION, 'manifest_sha256': 'a'*64, 'jobs': jobs}


def accounting_line(identifier, state='COMPLETED', exit_code='0:0', used='00:30:00'):
    return '|'.join([identifier, identifier, state, exit_code, '2026-11-03T12:00:00', '2026-11-03T12:30:00', '2026-11-03T13:30:00', '3600', '32', '1', used, '115200', '120G', '']) + '|'


def complete_accounting(value):
    ids = ['38504770', *(f'38504771_{i}' for i in range(36) if i != 24), *(j['id'] for j in value['jobs'])]
    return '\n'.join([*(accounting_line(i) for i in ids), accounting_line('38504771_24', 'FAILED', '1:0'), accounting_line('38504772', 'PENDING')])


def ledger(value):
    entries, chunks = [], {}
    for i in range(36):
        version, identity = (sync.VERSION, value['manifest_sha256']) if i == 24 else ('v2_restart', sync.BASE_MANIFEST_SHA)
        prefix = f'outputs/sequential_vaccination_transition/{version}/chunks/chunk_{i:02d}/'
        old = sync.transport.OUTPUT + f'/chunks/chunk_{i:02d}/'
        entries.append({'chunk_index': i, 'source_version': version, 'source_manifest_sha256': identity, 'record': {'path': prefix + 'chunk.json'}})
        chunks[prefix + 'chunk.json'] = {'binding': {'chunk_index': i, 'manifest_sha256': identity},
            'B_freeze': {'path': old + 'frozen_B.json.gz'}, 'B_validation': {'path': old + 'B/validation.json'},
            'C_validation': {'path': prefix + 'C/validation.json'},
            'final_rows': [{'path': prefix + f'rows/row_{r:03d}.json.gz'} for r in range(101)]}
    return {'base_manifest_sha256': sync.BASE_MANIFEST_SHA, 'chunks': entries}, chunks


def test_mixed_success_preserves_original_failure_and_pending_old_posts():
    value = submission()
    result = sync.accounting_status(value, complete_accounting(value))
    assert result['status'] == 'completed'
    assert result['required_task_count'] == 41
    assert result['historical_failed_chunk24']['State'] == 'FAILED'
    assert result['failed'] == {}
    assert result['original_post_stages_reused'] is False


def test_failed_original_is_not_relabelled_as_repair_success():
    value = submission()
    raw = complete_accounting(value).replace(accounting_line('38504771_24', 'FAILED', '1:0'), accounting_line('38504771_24'))
    with pytest.raises(ValueError, match='original failed'):
        sync.accounting_status(value, raw)


@pytest.mark.parametrize('identifier', ['38504771_0', '990002', '990005'])
def test_any_required_source_or_new_stage_failure_blocks_sync(identifier):
    value = submission()
    raw = complete_accounting(value).replace(accounting_line(identifier), accounting_line(identifier, 'FAILED', '1:0'))
    result = sync.accounting_status(value, raw)
    assert result['status'] == 'terminal_failure'
    assert identifier in result['failed']


def test_missing_repair_completion_does_not_pass():
    value = submission()
    raw = complete_accounting(value).replace(accounting_line('990005')+'\n', '')
    assert sync.accounting_status(value, raw)['status'] == 'accounting_incomplete'


def test_dependency_on_failed_parent_is_rejected():
    value = submission()
    value['jobs'][2]['dependency_ids'].append('38504771')
    with pytest.raises(ValueError, match='unfinished original'):
        sync.validate_submission(value)


def test_joint_job_cannot_be_adopted_as_repair_job():
    value = submission()
    value['jobs'][0]['id'] = '38517402'
    with pytest.raises(ValueError, match='new serial'):
        sync.validate_submission(value)


def test_duplicate_or_unexpected_allocations_rejected():
    value = submission()
    for extra in (accounting_line('990001'), accounting_line('999999')):
        with pytest.raises(ValueError, match='unexpected, duplicate'):
            sync.accounting_status(value, complete_accounting(value)+'\n'+extra)


def test_selected_files_are_exact_and_exclude_failed_original_c_outputs():
    value = submission()
    cells, chunks = ledger(value)
    names = sync.selected_files(value, cells, chunks.__getitem__)
    assert names == sync.expected_files(value)
    assert len(names) == len(set(names)) == 3876
    old = sync.transport.OUTPUT + '/chunks/chunk_24/'
    assert old+'failed.json' in names
    assert old+'frozen_B.json.gz' in names
    assert old+'B/validation.json' in names
    assert not any(name.startswith(old+'C/') or name.startswith(old+'rows/') for name in names)
    assert not any('/epoch_' in name or '/audit/' in name for name in names)


@pytest.mark.parametrize('kind', ['source', 'row', 'freeze'])
def test_foreign_mixed_mapping_or_paths_rejected(kind):
    value = submission()
    cells, chunks = ledger(value)
    item = cells['chunks'][24]
    if kind == 'source':
        item['source_version'] = 'v2_restart'
    elif kind == 'row':
        chunks[item['record']['path']]['final_rows'][0]['path'] = sync.OUTPUT + '/../../outsider.json'
    else:
        chunks[item['record']['path']]['B_freeze']['path'] = sync.OUTPUT + '/chunks/chunk_24/frozen_B.json.gz'
    with pytest.raises(ValueError):
        sync.selected_files(value, cells, chunks.__getitem__)


def test_costs_count_failed_predecessor_once_and_preserve_unknown():
    value = submission()
    result = sync.accounting_status(value, complete_accounting(value))
    report = sync.costs(result)
    assert len(report['allocations']) == 42
    assert report['totals'] == {'allocated_cpu_hours': 42*32, 'used_cpu_hours': 21, 'node_hours': 42}
    assert all(item['queue_seconds'] == 1800 for item in report['allocations'])
    result = deepcopy(result)
    result['allocations']['38504771_24']['TotalCPU'] = ''
    assert sync.costs(result)['totals']['used_cpu_hours'] is None


@pytest.mark.parametrize('used,seconds', [('00:48.438', 48.438), ('16-10:11:58', 16*86400+10*3600+11*60+58)])
def test_real_slurm_short_and_day_cpu_formats(used, seconds):
    value = submission()
    result = sync.accounting_status(value, complete_accounting(value))
    result['allocations']['38504770']['TotalCPU'] = used
    report = sync.costs(result)
    first = next(r for r in report['allocations'] if r['job_id'] == '38504770')
    assert first['used_cpu_hours'] == seconds/3600
    assert report['totals']['used_cpu_hours'] == pytest.approx(41/2+seconds/3600)


def test_plot_uses_new_receipts_but_requested_final_figure_owner():
    from analysis_pipeline.script_tmp import plot_sequential_vaccination_transition_repair24 as plot
    assert plot.DATA.name == sync.VERSION
    assert plot.LOG.name == sync.VERSION
    assert plot.DESTINATION.name == 'sequential_vaccination_transition_v2_restart'
    with pytest.raises(ValueError, match='dpi240'):
        plot.render(120)
