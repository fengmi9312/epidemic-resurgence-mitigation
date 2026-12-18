"""Pure metadata checks for adding files without changing running code."""
import hashlib
import importlib.util
import json
import subprocess
from pathlib import Path

import pytest

SOURCE = Path(__file__).resolve().parents[2] / 'environment_setup/deploy_additive.py'
spec = importlib.util.spec_from_file_location('joint_additive_deploy_test', SOURCE)
deploy = importlib.util.module_from_spec(spec)
spec.loader.exec_module(deploy)


def test_additive_timeout_retains_partial_diagnostics(monkeypatch, tmp_path):
    monkeypatch.setattr(deploy, 'ROOT', tmp_path)
    monkeypatch.setattr(deploy, 'OWNER', 'test-owner')
    monkeypatch.setattr(deploy, 'prepare_request', lambda path: {})
    monkeypatch.setattr(deploy, 'file_record', lambda path: {'path':'fixture','sha256':'a'*64,'bytes':0})
    monkeypatch.setattr(deploy, 'remote_arguments', lambda *args: ['mock-remote-inspect'])
    monkeypatch.setattr(deploy.sys, 'argv', ['deploy_additive', '--manifest', 'fixture.json'])
    calls = []
    def timed_out(*args, **kwargs):
        calls.append(args)
        raise subprocess.TimeoutExpired(args[0],120,output=b'partial out',stderr=b'partial err')
    monkeypatch.setattr(deploy.subprocess,'run',timed_out)
    with pytest.raises(RuntimeError,match='timed out'):
        deploy.main()
    owners = list((tmp_path/'test-owner').iterdir())
    assert len(calls)==1 and len(owners)==1
    receipt = json.loads((owners[0]/'receipt.json').read_text())
    command = receipt['commands'][0]
    assert command['stdout']=='partial out' and command['stderr']=='partial err'
    assert command['remote_termination_verified'] is False
    assert command['diagnostic_completeness'] is False and receipt['status']=='failed'


@pytest.mark.parametrize('path', ['experiments/joint_vaccination_transition/targeted_run.py', 'experiments/joint_vaccination_transition/slurm/targeted_submit.py', 'experiments/joint_vaccination_transition/slurm/targeted.sbatch', 'config/experiments/joint_vaccination_transition_v4_targeted.json', 'config/experiments/joint_vaccination_transition_v4_targeted.manifest.json'])
def test_new_scoped_names(path):
    assert deploy.allowed_addition(path)


@pytest.mark.parametrize('path', ['experiments/joint_vaccination_transition/engine.py', 'experiments/sequential_vaccination_transition/targeted_run.py', 'experiments/joint_vaccination_transition/../targeted_run.py', '/experiments/joint_vaccination_transition/targeted_run.py', 'docs/ServerSubmissionPolicy.md', 'experiments/joint_vaccination_transition/__init__.py', 'config/experiments/joint_vaccination_transition_v3_refinement.json'])
def test_protected_or_ambiguous_names(path):
    assert not deploy.allowed_addition(path)


def setup_request(tmp_path, monkeypatch):
    monkeypatch.setattr(deploy, 'ROOT', tmp_path)
    def write(path, value):
        p=tmp_path/path; p.parent.mkdir(parents=True,exist_ok=True); p.write_text(json.dumps(value))
        return deploy.file_record(path)
    records=[write('config/old.json', {'old':1}),write('config/source.json',{'source':1}),write('src/old.py',{})]
    m=write(deploy.MANIFEST, {'config_record':records[0],'source_recipe_record':records[1],'code_records':[records[2]]})
    monkeypatch.setattr(deploy,'MANIFEST_SHA',m['sha256'])
    s=write(deploy.SUBMISSION,{'status':'released','manifest_sha256':m['sha256'],'jobs':[{'id':'123'}]})
    monkeypatch.setattr(deploy,'SUBMISSION_SHA',s['sha256'])
    new=write('experiments/joint_vaccination_transition/targeted_run.py',{'new':1})
    write('request.json',{'schema_version':1,'files':[new]})
    return new


def test_valid_request_binds_running_inputs(tmp_path,monkeypatch):
    setup_request(tmp_path,monkeypatch)
    r=deploy.prepare_request('request.json')
    assert len(r['protected'])==4 and r['allowed_jobs']==['123']


def test_tampered_running_code_blocks_before_transport(tmp_path,monkeypatch):
    setup_request(tmp_path,monkeypatch)
    (tmp_path/'src/old.py').write_text('changed')
    with pytest.raises(ValueError,match='identity'): deploy.prepare_request('request.json')


def test_tampered_addition_blocks_before_transport(tmp_path,monkeypatch):
    new=setup_request(tmp_path,monkeypatch)
    (tmp_path/new['path']).write_text('changed')
    with pytest.raises(ValueError,match='mismatch'): deploy.prepare_request('request.json')


def test_duplicate_addition_rejected(tmp_path,monkeypatch):
    new=setup_request(tmp_path,monkeypatch)
    (tmp_path/'request.json').write_text(json.dumps({'schema_version':1,'files':[new,new]}))
    with pytest.raises(ValueError,match='duplicate'): deploy.prepare_request('request.json')


def test_wire_command_fits_windows_limit():
    args=deploy.remote_arguments('inspect',{'files':[],'protected':[],'allowed_jobs':[]},'20261103T000000_1')
    assert len(' '.join(args))<30000 and args[:6]==['wsl.exe','--exec','/usr/local/bin/papp_cloud','ssh',deploy.TARGET,'--']
    compile(deploy.REMOTE_PROGRAM,'remote_additive','exec')
