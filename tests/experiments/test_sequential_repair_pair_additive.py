"""The pair repair deploys additions without changing any predecessor bytes."""
import importlib.util
import json
from pathlib import Path

import pytest

spec = importlib.util.spec_from_file_location('repair24_deploy_fixtures', Path(__file__).with_name('test_sequential_repair24_additive.py'))
fixtures = importlib.util.module_from_spec(spec)
spec.loader.exec_module(fixtures)
deploy = fixtures.deploy


def pair_request(tmp_path, monkeypatch):
    fixtures.fixture_request(tmp_path, monkeypatch)
    def write(path, value):
        destination = tmp_path / path
        destination.parent.mkdir(parents=True, exist_ok=True)
        destination.write_text(json.dumps(value), encoding='utf-8')
        return deploy.file_record(path)
    prior_code = deploy.file_record('experiments/sequential_vaccination_transition/repair24_run.py')
    prior = write(deploy.REPAIR_MANIFEST, {'config_record': write('config/repair24.json', {}), 'code_records': [prior_code],
                                        'dependency_records': [write('docs/SequentialRepair24.md', {'unchanged': True})]})
    monkeypatch.setattr(deploy, 'REPAIR_MANIFEST_SHA', prior['sha256'])
    receipt = write(deploy.REPAIR_SUBMISSION, {'status':'released','manifest_sha256':prior['sha256'],
                                              'jobs':[{'id':str(i)} for i in range(38540141,38540146)]})
    monkeypatch.setattr(deploy, 'REPAIR_SUBMISSION_SHA', receipt['sha256'])
    addition = write('experiments/sequential_vaccination_transition/repair_pair_run.py', {'pair': [0,12]})
    request = {'schema_version':2,'scope':deploy.PAIR_SCOPE,'files':[addition]}
    write('request.json', request)
    return request


def test_pair_protects_all_three_frozen_lineages(tmp_path, monkeypatch):
    pair_request(tmp_path, monkeypatch)
    request = deploy.prepare_request('request.json')
    paths = [r['path'] for r in request['protected']]
    assert len(paths) == len(set(paths))
    assert {deploy.MANIFEST,deploy.JOINT_MANIFEST,deploy.REPAIR_MANIFEST,deploy.REPAIR_SUBMISSION,
            deploy.SUBMISSION,deploy.JOINT_RELEASE,'experiments/sequential_vaccination_transition/repair24_run.py',
            'config/repair24.json','docs/SequentialRepair24.md'} <= set(paths)
    assert request['deployment_owner'] == deploy.PAIR_OWNER
    assert all(str(i) in request['allowed_task_ids'] for i in range(38540141,38540146))
    assert '38540146' not in request['allowed_task_ids']
    assert '38504771_36' not in request['allowed_task_ids']


@pytest.mark.parametrize('path', [deploy.REPAIR_MANIFEST,deploy.REPAIR_SUBMISSION,'config/repair24.json',
                                'experiments/sequential_vaccination_transition/repair24_run.py','docs/SequentialRepair24.md'])
def test_changed_predecessor_blocks_before_transport(tmp_path, monkeypatch, path):
    pair_request(tmp_path, monkeypatch)
    (tmp_path / path).write_text('changed', encoding='utf-8')
    with pytest.raises(ValueError, match='identity'):
        deploy.prepare_request('request.json')


@pytest.mark.parametrize('path', ['experiments/sequential_vaccination_transition/repair24.py',
                                'experiments/sequential_vaccination_transition/repair_pair_other.py',
                                'outputs/sequential_vaccination_transition/v2_restart/chunks/chunk_00/frozen_B.json.gz',
                                'docs/SequentialRepair24.md',deploy.REPAIR_SUBMISSION])
def test_pair_cannot_publish_old_files_or_unlisted_helpers(path):
    assert not deploy.allowed_addition(path, deploy.PAIR_SCOPE)


def test_pair_scope_cannot_relabel_a_new_file_as_old_scope(tmp_path, monkeypatch):
    request = pair_request(tmp_path, monkeypatch)
    request['scope'] = deploy.REPAIR_SCOPE
    (tmp_path / 'request.json').write_text(json.dumps(request), encoding='utf-8')
    with pytest.raises(ValueError, match='scope'):
        deploy.prepare_request('request.json')


def test_wire_owner_allowed_and_program_parses(tmp_path, monkeypatch):
    pair_request(tmp_path, monkeypatch)
    request = deploy.prepare_request('request.json')
    assert deploy.PAIR_OWNER in deploy.REMOTE_PROGRAM
    assert len(' '.join(deploy.remote_arguments('inspect',request,'20261104T000000_1'))) < 30000
    compile(deploy.REMOTE_PROGRAM,'remote_additive','exec')
