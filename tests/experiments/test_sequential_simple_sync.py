"""Pure local synchronization gates; never invoke WSL, ParaCloud or science."""
import json
import io
import shlex
import tarfile

import pytest

from experiments.sequential_vaccination_transition import simple_sync as sync


def submission():
    return {'status': 'released', 'version': 'v2_restart', 'manifest_sha256': 'a'*64,
            'jobs': [{'id': str(100+i), 'stage': stage, 'depends_on': str(99+i) if i else None} for i, stage in enumerate(sync.STAGES)]}


def accounting(state='COMPLETED', missing=None, parent=False):
    ids = ['100', '102', '103', '104', *[f'101_{i}' for i in range(36)]] + (['101'] if parent else [])
    return '\n'.join('|'.join([identifier, identifier, state, '0:0', 'submit', 'start', 'end', '123', '96', '1', '', '11808', '120Gn', '', '']) for identifier in ids if identifier != missing)


def test_completed_exact40_and_unknown_accounting_fields_preserved():
    result = sync.accounting_status(submission(), accounting(parent=True))
    assert result['status'] == 'completed' and result['required_task_count'] == 40
    assert result['allocations']['101_0']['MaxRSS'] == ''
    assert result['allocations']['101_0']['TotalCPU'] == ''


@pytest.mark.parametrize('raw,expected', [(accounting('RUNNING'), 'waiting'), (accounting('FAILED'), 'terminal_failure'), (accounting(missing='101_35'), 'accounting_incomplete'), ('', 'accounting_incomplete')])
def test_no_transfer_gate_before_complete(raw, expected):
    assert sync.accounting_status(submission(), raw)['status'] == expected


def test_failed_parent_blocks_and_duplicate_records_refused():
    raw = accounting(parent=True).replace('101|101|COMPLETED', '101|101|CANCELLED')
    assert sync.accounting_status(submission(), raw)['status'] == 'terminal_failure'
    with pytest.raises(ValueError, match='duplicate'):
        sync.accounting_status(submission(), accounting() + '\n' + accounting().splitlines()[0])


def pending_row(identifier='101_[12-35%12]', state='PENDING', raw_id='101'):
    return '|'.join([identifier, raw_id, state, '0:0', 'submit', 'Unknown', 'Unknown', '0', '0', '1', '00:00:00', '0', '120G', ''])


def test_actual_saved_pending_range_preserves_raw_evidence_without_inventing_allocations():
    fixture = sync.ROOT / 'logs/sequential_vaccination_transition/v2_restart/sync/20261102T091420_35580/receipt.json'
    raw = json.loads(fixture.read_text(encoding='utf-8'))['accounting_raw']
    saved = submission()
    for index, job in enumerate(saved['jobs']):
        job.update(id=str(38504770 + index), depends_on=str(38504769 + index) if index else None)
    result = sync.accounting_status(saved, raw)
    assert result['status'] == 'waiting' and result['observed_logical_task_count'] == 40 and result['missing'] == []
    assert len(result['allocations']) == 16 and result['failed'] == {}
    pending = result['pending_ranges'][0]
    assert pending['raw_record']['JobID'] == '38504771_[12-35%12]'
    assert pending['raw_record']['JobIDRaw'] == '38504771' and pending['physical_job_ids'] is None
    assert pending['logical_task_ids'] == [f'38504771_{i}' for i in range(12, 36)]
    assert not any(identifier in result['allocations'] for identifier in pending['logical_task_ids'])
    assert result['allocations']['38504771_0']['JobIDRaw'] == '38504884'


@pytest.mark.parametrize('identifier,state,raw_id', [
    ('101_[12-35', 'PENDING', '101'), ('101_[12-36%12]', 'PENDING', '101'), ('101_[-1-35]', 'PENDING', '101'),
    ('101_[35-12]', 'PENDING', '101'), ('101_[12-35%0]', 'PENDING', '101'), ('101_[12-35%37]', 'PENDING', '101'),
    ('101_[12-35:2]', 'PENDING', '101'), ('999_[12-35%12]', 'PENDING', '999'), ('101_[12-35%12]', 'PENDING', '999'),
    ('101_[12.35]', 'PENDING', '101'), ('101_[' + '0,' * 80 + '1]', 'PENDING', '101'),
    ('101_[12-35%12]', 'RUNNING', '101'), ('101_[12-35%12]', 'COMPLETED', '101'), ('101_[12-35%12]', 'FAILED', '101'),
    ('101_[12-20,20-35]', 'PENDING', '101'),
])
def test_rejects_invalid_or_nonpending_merged_ranges(identifier, state, raw_id):
    with pytest.raises(ValueError):
        sync.accounting_status(submission(), pending_row(identifier, state, raw_id))


@pytest.mark.parametrize('group_first', [False, True])
def test_merged_range_cannot_overlap_individual_allocation_in_either_order(group_first):
    individual = next(line for line in accounting('RUNNING').splitlines() if line.startswith('101_12|'))
    records = [pending_row(), individual] if group_first else [individual, pending_row()]
    with pytest.raises(ValueError, match='duplicate|overlapping'):
        sync.accounting_status(submission(), '\n'.join(records))


def test_overlapping_merged_groups_rejected_and_disjoint_groups_remain_pending():
    with pytest.raises(ValueError, match='duplicate|overlapping'):
        sync.accounting_status(submission(), pending_row('101_[0-20]') + '\n' + pending_row('101_[20-35]'))
    result = sync.accounting_status(submission(), pending_row('101_[0-11]') + '\n' + pending_row('101_[12-20,21-35%12]'))
    assert result['status'] == 'waiting' and result['observed_logical_task_count'] == 36
    assert result['allocations'] == {} and len(result['pending_ranges']) == 2


def test_all_logical_tasks_observed_does_not_replace_individual_completion_evidence():
    serial = [line for line in accounting().splitlines() if '_' not in line.split('|')[0]]
    result = sync.accounting_status(submission(), '\n'.join([*serial, pending_row('101_[0-35%12]')]))
    assert result['status'] == 'waiting' and result['missing'] == [] and len(result['allocations']) == 4
    assert sync.accounting_status(submission(), accounting())['status'] == 'completed'


def test_final_subset_is_exact_and_has_no_epoch_or_audit_payloads():
    names = sync.output_files()
    assert len(names) == 3786 and len(set(names)) == len(names)
    assert 'chunks/chunk_35/rows/row_100.json.gz' in names
    assert not any('epoch' in name or '/audit/' in name for name in names)
    assert len(sync.log_files(submission())) == 81


def test_local_boundary_and_hash_mismatch(monkeypatch, tmp_path):
    monkeypatch.setattr(sync, 'ROOT', tmp_path)
    with pytest.raises(ValueError, match='ownership'):
        sync.local('../escape')
    with pytest.raises(ValueError, match='ownership'):
        sync.local('AnalysisData/result.json')
    artifact = tmp_path / 'artifact.json'
    artifact.write_text('{}', encoding='utf-8')
    record = sync.file_record(artifact)
    assert sync.checked_record(record) == {}
    artifact.write_text('{"changed":true}', encoding='utf-8')
    with pytest.raises(ValueError, match='accepted hash'):
        sync.checked_record(record)


def test_transfer_uses_supported_options_and_refuses_overwrite(monkeypatch, tmp_path):
    monkeypatch.setattr(sync, 'ROOT', tmp_path)
    monkeypatch.setattr(sync, 'wsl_path', lambda path: '/mnt/e/project/' + str(path).replace('\\', '/').split('/')[-1])
    record = {'path': sync.LOG + '/sync/20261102T120000_123/accepted_subset.tar'}
    destination = tmp_path / 'accepted_subset.tar'
    arguments = sync.transfer_args(record, destination)
    assert arguments == ['rsync', '-z', f"{sync.TARGET}:{sync.REMOTE}/{record['path']}", '/mnt/e/project/accepted_subset.tar']
    destination.write_bytes(b'preserved')
    with pytest.raises(FileExistsError, match='overwrite'):
        sync.transfer_args(record, destination)
    assert destination.read_bytes() == b'preserved'


def make_archive(path, entries):
    with tarfile.open(path, 'w:') as archive:
        for name, data in entries:
            info = tarfile.TarInfo(name)
            if data is None:
                info.type = tarfile.SYMTYPE
                info.linkname = 'escape'
                archive.addfile(info)
            else:
                info.size = len(data)
                archive.addfile(info, io.BytesIO(data))


def test_exact_archive_extract_and_identical_reuse(monkeypatch, tmp_path):
    monkeypatch.setattr(sync, 'ROOT', tmp_path)
    archive = tmp_path / 'accepted_subset.tar'
    names = ['outputs/run/a.json', 'logs/run/a.err']
    make_archive(archive, [(names[0], b'{}'), (names[1], b'')])
    assert sync.extract_selected(archive, names) == {'selected_files': 2, 'copied_files': 2, 'identical_files_reused': 0}
    assert sync.extract_selected(archive, names) == {'selected_files': 2, 'copied_files': 0, 'identical_files_reused': 2}
    (tmp_path / names[0]).write_bytes(b'xx')
    with pytest.raises(ValueError, match='differs'):
        sync.extract_selected(archive, names)
    assert (tmp_path / names[0]).read_bytes() == b'xx'


@pytest.mark.parametrize('entries,names', [
    ([('../escape', b'x')], ['../escape']),
    ([('outputs/link', None)], ['outputs/link']),
    ([('outputs/a', b'a'), ('outputs/a', b'b')], ['outputs/a']),
    ([('outputs/a', b'a'), ('outputs/extra', b'b')], ['outputs/a']),
])
def test_archive_rejects_links_traversal_duplicates_and_extras(monkeypatch, tmp_path, entries, names):
    monkeypatch.setattr(sync, 'ROOT', tmp_path)
    archive = tmp_path / 'invalid.tar'
    make_archive(archive, entries)
    with pytest.raises(ValueError):
        sync.extract_selected(archive, names)
    assert not (tmp_path / 'outputs').exists()


def test_archive_script_is_bounded_and_scope_matches_client_without_execution():
    compile(sync.REMOTE_ARCHIVE_SCRIPT, '<remote archive>', 'exec')
    assert len(sync.selected_files(submission())) == 3867
    for required in ('realpath', 'RLIMIT_CPU', 'RLIMIT_AS', 'RLIMIT_FSIZE', 'signal.alarm(7200)', "temporary.open('xb')", 'os.link(temporary, destination)'):
        assert required in sync.REMOTE_ARCHIVE_SCRIPT
    for forbidden in ('sbatch', 'scancel', 'simple_run', 'rglob', 'os.walk', 'gzip', 'file_digest'):
        assert forbidden not in sync.REMOTE_ARCHIVE_SCRIPT


def test_archive_command_preserves_script_and_json_through_papp_shell():
    owner = '20261102T120000_123'
    arguments = sync.archive_args(submission(), owner)
    assert arguments[:3] == ['ssh', sync.TARGET, '--'] and len(arguments) == 4
    remote = shlex.split(arguments[3])
    assert remote[:4] == ['timeout', '--signal=TERM', '--kill-after=30s', '7200s']
    assert remote[remote.index('-c') + 1] == sync.REMOTE_ARCHIVE_SCRIPT
    assert remote[-2] == owner
    assert json.loads(remote[-1]) == [{'stage': job['stage'], 'id': job['id']} for job in submission()['jobs']]


def test_waiting_main_invokes_one_accounting_call_only(monkeypatch, tmp_path):
    monkeypatch.setattr(sync, 'ROOT', tmp_path)
    receipt = tmp_path / 'submission.json'
    receipt.write_text(json.dumps(submission()), encoding='utf-8')
    monkeypatch.setattr(sync.sys, 'argv', ['simple_sync', '--receipt', str(receipt)])
    calls = []
    class Result:
        stdout, stderr, returncode = accounting('RUNNING'), '', 0
    def run(arguments, **kwargs):
        calls.append(arguments)
        assert 'sacct' in arguments and arguments[:3] == ['wsl.exe', '--exec', '/usr/local/bin/papp_cloud']
        assert kwargs['timeout'] == 90
        assert kwargs['encoding'] == 'utf-8' and kwargs['errors'] == 'replace'
        return Result()
    monkeypatch.setattr(sync.subprocess, 'run', run)
    result = sync.main()
    assert result['status'] == 'waiting' and len(calls) == 1
    assert len(list((tmp_path / sync.LOG / 'sync').glob('*/receipt.json'))) == 1
