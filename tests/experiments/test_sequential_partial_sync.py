"""Local-only partial-preview gates; no scheduler, client or scientific calls."""
import ast
import copy
import gzip
import hashlib
import io
import json
import tarfile

import pytest

from experiments.sequential_vaccination_transition import partial_sync as partial


def submission():
    return {'status':'released','version':'v2_restart','manifest_sha256':partial.MANIFEST_SHA256,
            'jobs':[{'id':str(38504770+i),'stage':stage,'depends_on':str(38504769+i) if i else None} for i,stage in enumerate(partial.sync.STAGES)]}


def accounting():
    values={}
    for identifier in ['38504770','38504772','38504773','38504774',*[f'38504771_{i}' for i in range(36)]]:
        state='COMPLETED' if identifier in ('38504770','38504771_0') else 'RUNNING' if identifier.startswith('38504771_') else 'PENDING'
        values[identifier]={'State':state,'ExitCode':'0:0'}
    return {'missing':[],'failed':{},'allocations':values}


def audit():
    return {'status':'valid','error_count':0,'numerical_evaluation_failure_count':0,'expected_distinct_starts':0,
            'attempted_distinct_starts':0,'scaled_gap':0.,'direct_reuse_scaled_gap':0.,'warnings':[]}


@pytest.mark.parametrize('indices',[[0],[10,11,18],[*range(36)]])
def test_exact_bounded_inventory(indices):
    names=partial.selected_files(indices)
    assert len(names)==5+107*len(indices)==len(set(names))
    assert not any('/epoch_' in n or '/audit/' in n or n.endswith('/validation.json') and '/chunks/' not in n for n in names)
    assert all('/chunk_' not in n or int(n.split('/chunk_')[1][:2]) in indices for n in names)


@pytest.mark.parametrize('indices',[[],[1,1],[2,1],[-1],[36],[True]])
def test_invalid_selection_rejected(indices):
    with pytest.raises(ValueError): partial.selected_files(indices)


def test_selection_uses_individual_success_only():
    value=accounting()
    assert partial.select_completed(submission(),value)==[0]
    value['allocations']['38504771_1']={'State':'COMPLETED','ExitCode':'1:0'}
    assert partial.select_completed(submission(),value)==[0]
    value['failed']['38504771_1']=value['allocations']['38504771_1']
    with pytest.raises(ValueError): partial.select_completed(submission(),value)


@pytest.mark.parametrize('field,value',[('status','failed'),('error_count',1),('numerical_evaluation_failure_count',1),('attempted_distinct_starts',1),('scaled_gap',1.01e-6),('scaled_gap',float('nan')),('direct_reuse_scaled_gap',-1),('expected_distinct_starts',True),('warnings','warning')])
def test_audit_rejects_errors_incomplete_starts_and_gaps(field,value):
    valid=audit(); partial.check_audit(valid)
    valid[field]=value
    with pytest.raises(ValueError): partial.check_audit(valid)


@pytest.mark.parametrize('path',['../escape','/etc/passwd',partial.sync.OUTPUT+'/../outside','outputs/sequential_vaccination_transition/v2_restart_lookalike/chunk.json'])
def test_mapping_rejects_escape(path):
    with pytest.raises(ValueError): partial.mapped_path(path)


def test_remote_program_parses_and_contains_no_scheduler_mutation():
    ast.parse(partial.REMOTE_ARCHIVE)
    assert all(word not in partial.REMOTE_ARCHIVE for word in ('sbatch','scancel','scontrol','rglob','os.walk'))
    assert 'realpath' in partial.REMOTE_ARCHIVE and "temporary.open('xb')" in partial.REMOTE_ARCHIVE


def test_archive_exact_members_no_links_or_overwrites(tmp_path,monkeypatch):
    monkeypatch.setattr(partial.sync,'ROOT',tmp_path)
    name=partial.sync.OUTPUT+'/preflight.json'
    archive=tmp_path/'archive.tar'
    with tarfile.open(archive,'w') as t:
        info=tarfile.TarInfo(name); info.size=2; t.addfile(info,io.BytesIO(b'{}'))
    copied=partial.extract_selected(archive,[name])
    assert len(copied)==1 and partial.mapped_path(name).read_bytes()==b'{}'
    with pytest.raises(FileExistsError): partial.extract_selected(archive,[name])
    with pytest.raises(ValueError): partial.extract_selected(archive,[name,'missing'])
    with tarfile.open(archive,'w') as t:
        info=tarfile.TarInfo(name); info.type=tarfile.SYMTYPE; info.linkname='/outside'; t.addfile(info)
    with pytest.raises(ValueError): partial.extract_selected(archive,[name])


@pytest.fixture
def snapshot(tmp_path,monkeypatch):
    monkeypatch.setattr(partial.sync,'ROOT',tmp_path)
    def write(path,value):
        path=partial.sync.local(path); path.parent.mkdir(parents=True,exist_ok=True)
        raw=json.dumps(value,sort_keys=True,separators=(',',':')).encode()
        path.write_bytes(gzip.compress(raw,mtime=0) if path.suffix=='.gz' else raw)
        return partial.sync.file_record(path)
    sources=[{'chunk_index':c,'total_index':i,'initial_intensity':i/100,'profile':'v5','r0':2.,'objective':'deaths'} for c in range(36) for i in range(101)]
    prepared=write('outputs/original/prepared.json.gz',{'rows':sources})
    manifest={'config_record':{'sha256':'a'*64},'source_binding':{'root':'outputs/original','pins':{'prepared_sha256':prepared['sha256']}}}
    mr=write(partial.sync.MANIFEST,manifest); monkeypatch.setattr(partial,'MANIFEST_SHA256',mr['sha256'])
    sr=write('logs/released.json',submission()); monkeypatch.setattr(partial,'RECEIPT_SHA256',sr['sha256'])
    source_identity={'test':'identity'}
    source_hash=hashlib.sha256(json.dumps(source_identity,sort_keys=True,separators=(',',':')).encode()).hexdigest()
    binding={'version':'v2_restart','config_sha256':'a'*64,'manifest_sha256':mr['sha256'],'source_identity_sha256':source_hash,'chunk_index':0}
    def copied(source,value):
        rec=write(partial.mapped_path(source),value)
        return {'path':source,'sha256':rec['sha256'],'bytes':rec['bytes']}
    copied(partial.sync.OUTPUT+'/input_manifest.json',manifest)
    copied(partial.sync.OUTPUT+'/preflight.json',{'status':'valid','error_count':0,'errors':[],'manifest_sha256':mr['sha256'],'row_count':3636,'cell_count':367236,'source_identity':source_identity})
    prefix=partial.sync.OUTPUT+'/chunks/chunk_00/'
    common={'binding':binding,'status':'valid_with_warnings','error_count':0,'errors':[],'row_count':101,'cell_count':10201,'global_optimality_certified':False,'visual_smoothing':False}
    dummy=lambda path:{'path':path,'sha256':'0'*64,'bytes':1}
    stage_records={}
    stages={}
    for stage in ('B','C'):
        epochs=[dummy(prefix+stage+f'/epoch_{e}.json') for e in range(5)]
        stages[stage]={**common,'stage':stage,'epochs':epochs,'final_epoch':epochs[-1],'audit_rows':[dummy(prefix+stage+f'/audit/row_{i:03d}.json.gz') for i in range(101)],'candidate_adopted_by_audit':False,'max_scaled_gap':0.,'max_direct_reuse_scaled_gap':0.,'warning_counts':{},'analytical_cell_count':10201,'numerical_cell_count':0,'B_freeze':None}
    stage_records['B']=copied(prefix+'B/validation.json',stages['B'])
    fixed=[[[0.]*8 for b in range(101)] for i in range(101)]
    freeze=copied(prefix+'frozen_B.json.gz',{'binding':binding,'B_validation':stage_records['B'],'coverage8':fixed,'coverage_sha256':hashlib.sha256(bytes(101*101*8*8)).hexdigest()})
    stages['C']['B_freeze']=freeze
    stage_records['C']=copied(prefix+'C/validation.json',stages['C'])
    rows=[]
    policy={'coverage8':[0.]*8,'screening4':[0.]*4,'objective_per_capita':0.,'vaccine_used':0.,'npi_total':0.}
    for i in range(101):
        cells=[{'budget_index':b,'vaccine_budget':b/100,'vaccine_only':policy,'sequential':policy,'B_kind':'analytical','C_kind':'analytical','B_audit':audit(),'C_audit':audit()} for b in range(101)]
        row={'binding':binding,'source':sources[i],'cells':cells}
        for stage in ('B','C'): row.update({stage+'_audit_row':stages[stage]['audit_rows'][i],stage+'_row':dummy(prefix+stage+f'/epoch_4/row_{i:03d}.json.gz')})
        rows.append(copied(prefix+f'rows/row_{i:03d}.json.gz',row))
    copied(prefix+'chunk.json',{**common,'B_validation':stage_records['B'],'C_validation':stage_records['C'],'B_freeze':freeze,'final_rows':rows})
    for name in partial.selected_files([0]):
        if name.startswith(partial.sync.LOG+'/'):
            path=partial.mapped_path(name); path.parent.mkdir(parents=True,exist_ok=True); path.write_bytes(b'{}' if name.endswith('.json') else b'')
    return {'status':'verified_partial_preview','submission':sr,'manifest_sha256':mr['sha256'],'selected_chunks':[0],'accounting':accounting(),'copied_files':[{'source_path':name,**partial.sync.file_record(partial.mapped_path(name))} for name in partial.selected_files([0])],'full_grid_validation':False,'detailed_history_downloaded':False}


def test_complete_compact_subset_verifies_without_global_gate(snapshot):
    result=partial.verify_snapshot(snapshot)
    assert result['cell_count']==10201 and result['row_count']==101
    assert not result['numerical_replay_performed'] and not result['global_optimality_certified']


def test_pending_stderr_and_changed_bytes_refused(snapshot):
    pending=copy.deepcopy(snapshot); pending['status']='needs_stderr_review'
    with pytest.raises(ValueError,match='scope mismatch'): partial.verify_snapshot(pending)
    row=partial.mapped_path(partial.sync.OUTPUT+'/chunks/chunk_00/rows/row_000.json.gz')
    row.write_bytes(b'changed')
    with pytest.raises(ValueError,match='copied file changed'): partial.verify_snapshot(snapshot)
