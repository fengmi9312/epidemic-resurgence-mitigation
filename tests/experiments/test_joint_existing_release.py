"""Mocks for one exact already-submitted chain; no scheduler or science calls."""
from copy import deepcopy
import importlib.util
import json
from pathlib import Path, PurePosixPath

import pytest

ROOT = Path(__file__).resolve().parents[2]
def module(name,path):
    spec=importlib.util.spec_from_file_location(name,ROOT/path)
    result=importlib.util.module_from_spec(spec);spec.loader.exec_module(result);return result
r=module('joint_existing_release','logs/joint_vaccination_transition/v4_targeted/preparation/release_existing.py')
s=module('joint_existing_release_verifier','experiments/joint_vaccination_transition/slurm/targeted_submit.py')
s.ROOT=PurePosixPath('/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics')
SAVED=(ROOT/r.ORIGINAL).read_bytes()
ORIGINAL=r.verify_original(SAVED)


def test_exact_saved_snapshot_changes_only_reason():
    raw=ORIGINAL['acceptance_snapshot']; new=r.normalize_held_reason(raw)
    assert new==raw.replace('38517402|PENDING|(JobHeldUser)|','38517402|PENDING|JobHeldUser|')
    jobs=deepcopy(ORIGINAL['jobs'])
    s.verify_acceptance(jobs,new,ORIGINAL['acceptance_details'],ORIGINAL['scheduler_capacity'])
    assert sum(len(job['accepted_allocations']) for job in jobs)==17


@pytest.mark.parametrize('reason',['Dependency','(JobHeldAdmin)','JobHeldUser','(JobHeldUserExtra)'])
def test_no_other_hold_reason_is_normalized(reason):
    with pytest.raises(ValueError):
        r.normalize_held_reason(ORIGINAL['acceptance_snapshot'].replace('(JobHeldUser)',reason))


class Fake:
    def __init__(self,tmp_path,failure=None):
        self.root=tmp_path;self.COMMANDS=[];self.failure=failure
        path=self.checked(r.ROOT/r.ORIGINAL);path.parent.mkdir(parents=True);path.write_bytes(SAVED)
    def checked(self,path):
        path=Path(path)
        return path if path.is_relative_to(self.root) else self.root/path.relative_to(r.ROOT)
    def mkdir(self,path):path.mkdir(parents=True,exist_ok=True)
    def save(self,path,value):path.write_text(json.dumps(value))
    def now(self):return 'fixture'
    def verify_manifest(self,digest):
        assert digest==r.MANIFEST_SHA
        return {},{'scheduler':{'resources':{'compute':{'cpus':96},'preflight':{'cpus':4}}}}
    def validate_scheduler(self,settings):pass
    def verify_acceptance(self,*args):s.verify_acceptance(*args)
    def command(self,*args):
        self.COMMANDS.append({'argv':list(args)})
        if args==('scontrol','release','38517402'):
            if self.failure=='release':raise RuntimeError('unknown release outcome')
            return ''
        if args[0]=='scontrol':return ORIGINAL['acceptance_details'][args[3]]
        if args[0]=='sacctmgr':return 'bscc-t6|bscc-t6|t6s009077||cpu=1920|50|'
        if '-j' in args:
            raw=ORIGINAL['acceptance_snapshot']
            return raw.replace('96|360G','96|1G',1) if self.failure=='acceptance' else raw
        assert args[args.index('-u')+1]=='t6s009077' and '-A' not in args
        if '-t' in args:return '\n'.join(['32']*(22 if self.failure=='headroom' else 16))
        return '\n'.join([line.split('|')[0] for line in ORIGINAL['acceptance_snapshot'].splitlines()]+[str(900+i) for i in range(19)])


def test_releases_existing_chain_once_then_claim_blocks(tmp_path):
    fake=Fake(tmp_path);record=r.release(fake)
    assert record['status']=='released' and record['scheduler_capacity']['current_submitted']==36
    assert [x['argv'] for x in fake.COMMANDS].count(['scontrol','release','38517402'])==1
    assert not any(x['argv'][0] in ('sbatch','scancel') for x in fake.COMMANDS)
    assert fake.checked(r.ROOT/r.ORIGINAL).read_bytes()==SAVED
    count=len(fake.COMMANDS)
    with pytest.raises(FileExistsError):r.release(fake)
    assert len(fake.COMMANDS)==count


@pytest.mark.parametrize('failure',['acceptance','headroom','release'])
def test_failed_checks_or_unknown_release_never_retry(tmp_path,failure):
    fake=Fake(tmp_path,failure)
    with pytest.raises((RuntimeError,ValueError)):r.release(fake)
    releases=[x for x in fake.COMMANDS if x['argv']==['scontrol','release','38517402']]
    assert len(releases)==(1 if failure=='release' else 0)
    if failure=='release':
        receipt=json.loads(fake.checked(r.ROOT/r.RECEIPT).read_text())
        assert receipt['status']=='release_failed_or_unknown_no_retry'
        with pytest.raises(FileExistsError):r.release(fake)
