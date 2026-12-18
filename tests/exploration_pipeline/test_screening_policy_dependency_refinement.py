"""Exact-resource geometry and scope boundaries for the dependency refinement."""
import numpy as np
import pandas as pd
import pytest

from exploration_pipeline.prototypes.screening_policy_dependency_refinement import feasible_cube, scope


def grid():
    return pd.DataFrame({"r0_index": np.tile(np.arange(101), 101), "total_index": np.repeat(np.arange(101), 101)})


def test_every_cube_candidate_is_feasible_at_extreme_and_interior_budgets():
    weights = np.array([.259, .272, .264, .205])
    for total in (0., .01, .64, .9, .9999, 1.):
        for x in np.random.default_rng(31).random((100, 3)):
            policy = feasible_cube(x, weights, total)
            assert np.all((policy >= 0) & (policy <= 1))
            assert abs(weights @ policy - total) < 1e-12


def test_cube_reaches_all_exact_budget_vertices():
    from src.optimizers import fixed_total_screening_starts
    weights = np.array([.259, .272, .264, .205])
    total = .75
    for policy in fixed_total_screening_starts(weights, total, max_starts=32):
        remaining, x = total, []
        for i in range(3):
            low, high = max(0., remaining - weights[i+1:].sum()), min(weights[i], remaining)
            x.append(0. if high-low < 1e-12 else (weights[i]*policy[i]-low)/(high-low))
            remaining -= weights[i]*policy[i]
        assert np.allclose(feasible_cube(np.clip(x,0,1), weights, total), policy, atol=1e-12, rtol=0)


def test_v5_points_include_exactly_one_eight_neighbor_ring():
    selected = scope(grid(), "v5_c")
    assert len(selected) == 18
    assert selected.region.eq("core").sum() == 2
    for r, t in ((47,21), (85,32)):
        assert len(selected[(selected.r0_index-r).abs().le(1) & (selected.total_index-t).abs().le(1)]) == 9


def test_v6_scope_contains_closed_rectangle_and_one_boundary_ring():
    selected = scope(grid(), "v6_d")
    assert len(selected) == 814
    assert selected.region.eq("core").sum() == 21*36
    assert selected.r0_index.between(0,21).all()
    assert selected.total_index.between(64,100).all()


def test_invalid_cube_and_case_are_rejected():
    with pytest.raises(ValueError):
        feasible_cube([-1,0,0], np.ones(4)/4, .8)
    with pytest.raises(ValueError):
        scope(grid(), "v6_y")


def test_threshold_candidate_at_saturated_control_survives_unbracketed_radial_root(monkeypatch):
    from types import SimpleNamespace
    from exploration_pipeline.prototypes import screening_policy_dependency_refinement as search
    endpoint=np.array([.2,.3,.4,1.])
    parameters=SimpleNamespace(transmission_matrix=None,effective_infectiousness=None,updated=lambda **kw:SimpleNamespace(policy=kw["effective_infectiousness"]))
    context=SimpleNamespace(initial_state=SimpleNamespace(total=np.ones(8)),open_parameters=parameters,model=SimpleNamespace(effective_infectiousness_for_screening=lambda x:np.asarray(x)))
    settings=SimpleNamespace(model=SimpleNamespace(strict_ctol=1e-11,max_final_state_iterations=100000))
    monkeypatch.setattr(search,"predict_final_state",lambda initial,params,**kw:np.array([sum(params.policy),0,0,0,0,0,0,0]))
    monkeypatch.setattr(search,"effective_reproduction_number",lambda susceptible,*args:.5+(1-susceptible[0])/3.8-1e-14)
    monkeypatch.setattr(search,"minimize",lambda *args,**kw:SimpleNamespace(x=endpoint,success=True,nit=4,message="converged"))
    monkeypatch.setattr(search,"evaluate_buffer_states",lambda *args,**kw:(np.ones(8)*.1,np.ones(8)*.2))
    candidates,records=search.threshold_candidates(context,settings,np.zeros(8),np.ones(8)/8,[{"policy":endpoint.tolist(),"objective_normalized":.3}])
    assert records[0]["constraint_residual"]<0
    assert len(candidates)==1
    assert np.array_equal(candidates[0]["policy"],endpoint)
    assert candidates[0]["objective_normalized"]==pytest.approx(.2)


def test_dependent_vaccine_loader_replaces_exactly_the_changed_eight_age_cell(tmp_path,monkeypatch):
    import json
    from analysis_pipeline.scripts import screening_policy_dependency_refinement as consumer
    from experiments.screening_transition_examples.run import record
    coverage=np.linspace(.1,.8,8)
    raw=tmp_path/"cell.json"
    raw.write_text(json.dumps({"vaccination":{"coverage_equivalent_by_age":coverage.tolist()}}))
    entries=[{"r0_index":3,"total_index":95,"initial_changed":True,"raw":record(raw)}, {"r0_index":4,"total_index":96,"initial_changed":False,"raw":record(raw)}]
    (tmp_path/"cell_manifest.json").write_text(json.dumps(entries))
    monkeypatch.setattr(consumer,"companion",lambda case:tmp_path)
    old=np.zeros((101,101,8))
    new=consumer.replace_vaccine_allocations(old,"v6_d")
    assert np.array_equal(new[95,3],coverage)
    assert np.count_nonzero(new)==8
    assert not old.any()


def test_dependent_vaccine_loader_rejects_changed_raw_evidence(tmp_path,monkeypatch):
    import json
    from analysis_pipeline.scripts import screening_policy_dependency_refinement as consumer
    from experiments.screening_transition_examples.run import record
    raw=tmp_path/"cell.json"
    raw.write_text(json.dumps({"vaccination":{"coverage_equivalent_by_age":[0.]*8}}))
    entry={"r0_index":3,"total_index":95,"initial_changed":True,"raw":record(raw)}
    (tmp_path/"cell_manifest.json").write_text(json.dumps([entry]))
    raw.write_text("{}")
    monkeypatch.setattr(consumer,"companion",lambda case:tmp_path)
    with pytest.raises(ValueError,match="vaccination source changed"):
        consumer.replace_vaccine_allocations(np.zeros((101,101,8)),"v6_d")
