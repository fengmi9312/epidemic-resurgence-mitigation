"""Pure-mock checks of targeted ownership, scope and adoption, without science."""
from copy import deepcopy
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from experiments.joint_vaccination_transition import targeted as t
from experiments.joint_vaccination_transition import targeted_run as r


class Evaluation:
    upper = np.ones(12)
    budget = 1.
    population_weights = np.ones(8)/8
    def repair(self, p):
        return np.clip(np.array(p,dtype=float),0,1)
    def feasible(self,p):
        return bool(np.isfinite(p).all() and np.all(np.array(p)>=0) and np.all(np.array(p)<=1))
    def evaluate(self,p,strict=True):
        assert strict is True
        return (float(np.sum(p)),)
    def record(self,item):
        score,p,method=item
        return {"coverage8":p[:8].tolist(),"screening4":p[8:].tolist(),"objective_per_capita":score,"selected_method":method}


def incumbent(value=0.5):
    return {"coverage8":[value]*8,"screening4":[value]*4,"objective_per_capita":12*value,"selected_method":"old"}


def test_donors_are_bounded_unique_and_wide():
    assert len(t.donor_coordinates(50,50))==16
    assert len(t.donor_coordinates(0,0))==8
    assert t.donor_coordinates(50,50,(1,))==[(49,50),(50,49),(50,51),(51,50)]


def test_branch_crossovers_include_competing_blocks():
    ev=Evaluation()
    old=np.r_[np.zeros(8),np.ones(4)]
    donor=np.r_[np.ones(8),np.zeros(4)]
    starts=t.branch_starts(ev,old,[donor])
    assert any(np.array_equal(p,np.ones(12)) for p in starts)
    assert any(np.array_equal(p,np.zeros(12)) for p in starts)
    assert len(starts)==len(t.distinct(starts))


def test_exact_tie_retains_original_record_identity():
    old=incumbent()
    chosen,before,after=t.choose_strict_improvement(Evaluation(),old,[(np.full(12,.5),"tie")])
    assert chosen is old and before==after


def test_worse_candidate_retains_incumbent():
    old=incumbent()
    assert t.choose_strict_improvement(Evaluation(),old,[(np.ones(12),"worse")])[0] is old


def test_improvement_changes_only_on_lower_primary_score():
    old=incumbent()
    chosen,before,after=t.choose_strict_improvement(Evaluation(),old,[(np.zeros(12),"better")])
    assert before==6 and after==0 and chosen["selected_method"]=="better"


def test_invalid_candidate_fails():
    with pytest.raises(ValueError,match="infeasible"):
        t.choose_strict_improvement(Evaluation(),incumbent(),[(np.full(12,2.),"bad")])


def test_stored_objective_is_independent_adoption_check():
    old=incumbent()
    old["objective_per_capita"]=-1
    assert t.choose_strict_improvement(Evaluation(),old,[(np.zeros(12),"candidate")])[0] is old


def test_strict_evaluator_never_uses_loose_terminal(monkeypatch):
    calls=[]
    def evaluate(self,p,strict=False):
        calls.append(strict)
        return (1.,)
    monkeypatch.setattr(t.JointEvaluation,"evaluate",evaluate)
    obj=t.StrictEvaluation.__new__(t.StrictEvaluation)
    obj.cache={}; obj.failures=[]
    assert obj.objective(np.zeros(12))==1
    assert calls==[True]


def test_numerical_failure_is_not_converted_to_good_score(monkeypatch):
    def bad(self,p,strict=False):
        raise RuntimeError("failed terminal solve")
    monkeypatch.setattr(t.JointEvaluation,"evaluate",bad)
    obj=t.StrictEvaluation.__new__(t.StrictEvaluation)
    obj.cache={}; obj.failures=[]
    with pytest.raises(RuntimeError): obj.objective(np.zeros(12))
    assert obj.failures==["failed terminal solve"]


def cell():
    return {"chosen_method":"joint_search","joint":incumbent(),"vaccine_only":{"fixed":1},"sequential":{"fixed":2},"elapsed_seconds":1.,"cpu_seconds":1.,"evaluations":1}


def history():
    return [{"strong":k==0,"evaluation_failure_count":0,"DE_repeats":[{},{}] if k==0 else [],"local_attempts":[{}, {}, {}] if k==0 else [{}],"distinct_branch_starts":1,
             "initial_strict_scaled_score":1.,"final_strict_scaled_score":.9,"secondary_selection_applied":False,"global_optimality_certified":False} for k in range(3)]


def test_unselected_cells_are_exact_copies():
    old=cell(); changed=deepcopy(old); changed["joint"]["screening4"][0]=0
    with pytest.raises(ValueError,match="unselected"):
        r.check_retention([[changed]],[[old]],[])
    r.check_retention([[old]],[[old]],[])


def test_selected_comparator_and_original_diagnostics_are_immutable():
    old=cell(); new=deepcopy(old); new["targeted_search"]=history()
    r.check_retention([[new]],[[old]],[(0,0)])
    new["vaccine_only"]["fixed"]=3
    with pytest.raises(ValueError,match="immutable"):
        r.check_retention([[new]],[[old]],[(0,0)])


@pytest.mark.parametrize("mutate",[
    lambda c:c["targeted_search"][0].update(evaluation_failure_count=1),
    lambda c:c["targeted_search"][0].update(DE_repeats=[]),
    lambda c:c["targeted_search"][1].update(strong=True),
    lambda c:c["targeted_search"][1].update(final_strict_scaled_score=float("nan")),
    lambda c:c["targeted_search"][1].update(secondary_selection_applied=True),
    lambda c:c["joint"].update(objective_per_capita=7.),
])
def test_bad_search_certificate_rejected(mutate):
    old=cell(); new=deepcopy(old); new["targeted_search"]=history(); mutate(new)
    with pytest.raises(ValueError): r.check_retention([[new]],[[old]],[(0,0)])


def test_checkpoint_may_be_partial_but_final_may_not():
    old=cell(); new=deepcopy(old); new["targeted_search"]=history()[:1]
    r.check_retention([[new]],[[old]],[(0,0)],final=False)
    with pytest.raises(ValueError,match="pass coverage"):
        r.check_retention([[new]],[[old]],[(0,0)])


def test_final_publication_never_overwrites_existing_file(tmp_path,monkeypatch):
    path=tmp_path/"final.json"; path.write_text("original")
    run=SimpleNamespace(output=tmp_path,logs=tmp_path/"logs")
    monkeypatch.setattr(r,"safe_write_path",lambda p:Path(p))
    with pytest.raises(FileExistsError):r.publish(run,path,{"overwrite":True})
    assert path.read_text()=="original"


def test_write_cannot_escape_new_owners(tmp_path,monkeypatch):
    run=SimpleNamespace(output=tmp_path/"output",logs=tmp_path/"logs")
    monkeypatch.setattr(r,"safe_write_path",lambda p:Path(p))
    with pytest.raises(ValueError,match="escapes"):
        r.owned(run,tmp_path/"old"/"result.json")


def test_failed_audit_preserves_both_evidence_sets(monkeypatch):
    neighbor={"evaluation_failure_count":0,"max_scaled_gap":2e-6}
    local={"cells":["evidence"]}
    monkeypatch.setattr(t,"source_context",lambda *a:(None,None))
    monkeypatch.setattr(t,"audit_grid_neighbors",lambda *a,**k:neighbor)
    monkeypatch.setattr(t,"audit_grid_local_search",lambda *a,**k:local)
    with pytest.raises(t.AuditFailure) as caught:
        t.audit_grid([{"profile":"v5","r0":2}],[[cell()]],{},1)
    assert caught.value.audits=={"neighbor_audit":neighbor,"local_audit":local}


def test_passes_have_wide_then_immediate_donors(monkeypatch):
    recorded=[]; completed=[]
    class Pool:
        def __init__(self,**kw):pass
        def __enter__(self):return self
        def __exit__(self,*a):pass
        def map(self,fn,tasks,**kw):
            for source,old,donors,strong in tasks:
                recorded.append((len(donors),strong))
                yield old
    monkeypatch.setattr(t,"ProcessPoolExecutor",Pool)
    sources=[{"profile":"v5","r0":2}]*101
    grid=[[cell() for j in range(101)] for i in range(101)]
    result=t.refine_selected(sources,grid,[(50,50)],{"de_repeats":2},1,lambda g,p:completed.append(p))
    assert recorded==[(16,True),(4,False),(4,False)] and completed==[1,2,3]
    assert result[0][0] is grid[0][0]


@pytest.mark.parametrize("strong",[True,False])
def test_search_cell_uses_exact_two_de_only_on_first_pass(monkeypatch,strong):
    class MockEvaluation(Evaluation):
        def __init__(self,*a):
            self.cache={};self.failures=[];self.calls=0
    de_calls=[]
    def fake_de(fun,bounds,**kwargs):
        de_calls.append(kwargs)
        assert kwargs['maxiter']==2 and kwargs['polish'] is False and kwargs['workers']==1
        return SimpleNamespace(x=np.zeros(12),success=False,nit=2,message='finite search limit')
    monkeypatch.setattr(t,'StrictEvaluation',MockEvaluation)
    monkeypatch.setattr(t,'differential_evolution',fake_de)
    monkeypatch.setattr(t,'_local',lambda ev,p,s:(p,{'success':True,'start':p.tolist(),'endpoint':p.tolist()}))
    search={'seed':3,'de_population':24,'de_repeats':2,'de_maxiter':2,'de_tol':1e-6,'de_atol':1e-9}
    old=cell();old['vaccine_budget']=.5;old['budget_index']=50
    updated=t.search_cell(None,None,{'chunk_index':1,'total_index':7},old,[np.zeros(12)],search,strong=strong)
    assert len(de_calls)==(2 if strong else 0)
    assert len(updated['targeted_search'])==1
    assert updated['joint']['objective_per_capita']<=old['joint']['objective_per_capita']
    if strong:
        assert de_calls[0]['seed']!=de_calls[1]['seed']
        assert 'DE_search_limit' in updated['targeted_search'][0]['warnings']
    else:
        assert updated['targeted_search'][0]['distinct_branch_starts']==2


def test_failure_starts_no_later_batch(monkeypatch):
    batches=[]
    class Pool:
        def __init__(self,**kw):pass
        def __enter__(self):return self
        def __exit__(self,*a):pass
        def map(self,fn,tasks,**kw):
            batches.append(len(tasks))
            raise RuntimeError('owned batch failed')
    monkeypatch.setattr(t,'ProcessPoolExecutor',Pool)
    sources=[{'profile':'v5','r0':2}]*101
    grid=[[cell() for j in range(101)] for i in range(101)]
    with pytest.raises(RuntimeError):t.refine_selected(sources,grid,[(50,50),(50,51),(50,52)],{'de_repeats':2},2)
    assert batches==[2]
