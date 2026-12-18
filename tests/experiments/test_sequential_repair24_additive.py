"""Exact additional-file scope protects both already running scientific identities."""
import importlib.util
import json
from pathlib import Path

import pytest

SOURCE = Path(__file__).resolve().parents[2] / 'environment_setup/deploy_additive.py'
spec = importlib.util.spec_from_file_location('sequential_repair24_deploy_test', SOURCE)
deploy = importlib.util.module_from_spec(spec)
spec.loader.exec_module(deploy)


def fixture_request(tmp_path, monkeypatch):
    monkeypatch.setattr(deploy, 'ROOT', tmp_path)
    def write(path, value):
        target = tmp_path / path
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(json.dumps(value), encoding='utf-8')
        return deploy.file_record(path)
    common = write('src/common.py', {'shared': 1})
    seq = write(deploy.MANIFEST, {'config_record': write('config/seq.json', {}), 'source_recipe_record': write('config/recipe.json', {}), 'code_records': [common]})
    monkeypatch.setattr(deploy, 'MANIFEST_SHA', seq['sha256'])
    submission = write(deploy.SUBMISSION, {'status': 'released', 'manifest_sha256': seq['sha256'], 'jobs': [{'id': str(i)} for i in range(38504770, 38504775)]})
    monkeypatch.setattr(deploy, 'SUBMISSION_SHA', submission['sha256'])
    joint = write(deploy.JOINT_MANIFEST, {'config_record': write('config/joint.json', {}), 'code_records': [common, write('src/joint.py', {})], 'plan_record': write('config/plan.json', {}), 'seed_manifest_record': write('outputs/joint/seed.json', {})})
    monkeypatch.setattr(deploy, 'JOINT_MANIFEST_SHA', joint['sha256'])
    released = write(deploy.JOINT_RELEASE, {'status': 'released', 'manifest_sha256': joint['sha256'], 'jobs': [{'id': str(i)} for i in range(38517402, 38517407)]})
    monkeypatch.setattr(deploy, 'JOINT_RELEASE_SHA', released['sha256'])
    addition = write('experiments/sequential_vaccination_transition/repair24_run.py', {'new': 1})
    request = {'schema_version': 2, 'scope': deploy.REPAIR_SCOPE, 'files': [addition, submission, released]}
    write('request.json', request)
    return request


def test_both_frozen_identities_and_exact_task_scope(tmp_path, monkeypatch):
    fixture_request(tmp_path, monkeypatch)
    request = deploy.prepare_request('request.json')
    paths = [r['path'] for r in request['protected']]
    assert len(paths) == len(set(paths)) and paths.count('src/common.py') == 1
    assert {'src/joint.py', 'config/seq.json', 'config/joint.json', 'config/plan.json', 'outputs/joint/seed.json', deploy.MANIFEST, deploy.JOINT_MANIFEST} <= set(paths)
    assert request['deployment_owner'] == deploy.REPAIR_OWNER
    assert len(request['allowed_task_ids']) == 59
    assert '38504771_35' in request['allowed_task_ids'] and '38517403_12' in request['allowed_task_ids']
    assert '38517403_13' not in request['allowed_task_ids'] and '99999999' not in request['allowed_task_ids']
    assert {deploy.SUBMISSION, deploy.JOINT_RELEASE} <= {r['path'] for r in request['files']}


@pytest.mark.parametrize('path', ['src/common.py', 'src/joint.py', 'config/plan.json', 'outputs/joint/seed.json', deploy.SUBMISSION, deploy.JOINT_RELEASE])
def test_tampered_frozen_source_or_receipt_blocks(tmp_path, monkeypatch, path):
    fixture_request(tmp_path, monkeypatch)
    (tmp_path / path).write_text('changed', encoding='utf-8')
    with pytest.raises(ValueError, match='identity'):
        deploy.prepare_request('request.json')


@pytest.mark.parametrize('path', ['experiments/sequential_vaccination_transition/simple_run.py', 'experiments/sequential_vaccination_transition/simple_sync.py', 'experiments/sequential_vaccination_transition/repair25_run.py', 'experiments/joint_vaccination_transition/targeted_run.py', 'config/experiments/sequential_vaccination_transition_v2_restart.json', 'logs/sequential_vaccination_transition/v2_restart/submissions/other.json', 'analysis_pipeline/script_tmp/plot_sequential_vaccination_transition_repair25.py', 'analysis_pipeline/script_tmp/plot_sequential_vaccination_transition_restart.py'])
def test_repair_scope_is_not_a_prefix_allowlist(path):
    assert not deploy.allowed_addition(path, deploy.REPAIR_SCOPE)


@pytest.mark.parametrize('path', ['experiments/sequential_vaccination_transition/repair24_transport.py', 'analysis_pipeline/script_tmp/sequential_repair24_plot_support.py'])
def test_only_two_named_client_support_additions_are_allowed(path):
    assert deploy.allowed_addition(path, deploy.REPAIR_SCOPE)
    assert not deploy.allowed_addition(path.replace('.py', '_other.py'), deploy.REPAIR_SCOPE)


def test_unknown_scope_rejected(tmp_path, monkeypatch):
    request = fixture_request(tmp_path, monkeypatch)
    request['scope'] = 'another_repair'
    (tmp_path / 'request.json').write_text(json.dumps(request), encoding='utf-8')
    with pytest.raises(ValueError, match='scope'):
        deploy.prepare_request('request.json')


def test_repair_wire_program_uses_expanded_task_ids(tmp_path, monkeypatch):
    fixture_request(tmp_path, monkeypatch)
    request = deploy.prepare_request('request.json')
    args = deploy.remote_arguments('inspect', request, '20261103T000000_1')
    assert len(' '.join(args)) < 30000
    assert "identifier not in request['allowed_task_ids']" in deploy.REMOTE_PROGRAM
    compile(deploy.REMOTE_PROGRAM, 'remote_additive', 'exec')
