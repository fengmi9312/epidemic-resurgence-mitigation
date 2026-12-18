"""Focused numerical-proof, target-isolation and immutable-certificate checks."""
from copy import deepcopy
from types import SimpleNamespace

import numpy as np
import pytest

from experiments.sequential_vaccination_transition import certificates as cert
from experiments.sequential_vaccination_transition import optimization as opt


@pytest.fixture
def model(monkeypatch):
    context = SimpleNamespace(initial_state=SimpleNamespace(total=np.ones(8)), population_weights=np.full(8, .125),
                              objective_weights={name: np.full(8, .125) for name in cert.OBJECTIVES}, total_population=1000.,
                              screening_resource_weights=np.full(4, .25), open_parameters=SimpleNamespace(transmission_matrix=np.zeros((8, 8)), effective_infectiousness=np.ones(8)),
                              model=SimpleNamespace(effective_infectiousness_for_screening=lambda n: np.ones(8)))
    settings = SimpleNamespace(vaccination=SimpleNamespace(efficacy=.9))
    source = {"row_id":"test_i074", "chunk_index":12, "total_index":74, "first8":[.2]*8, "objective":"cumulative_infections", "vmin":.1, "minimum_coverage8":[.1]*8}
    cell = {"budget_index":50, "vaccine_budget":.5, "vaccine_only":{"coverage8":[.2]*8, "screening4":[0.]*4}, "sequential":{"coverage8":[.2]*8, "screening4":[0.]*4}}
    state = SimpleNamespace(fail=False, growth=0., positive_npi_growth=0., source_checks=0, validation_calls=0)
    def source_check(context, settings, source):
        state.source_checks += 1
        if source["vmin"] is not None and abs(source["vmin"]-context.population_weights @ source["minimum_coverage8"])>1e-10:
            raise ValueError("forged Vmin")
    def terminal(context, settings, first, coverage, screening, *, strict):
        assert strict is True
        if state.fail:
            raise RuntimeError("strict terminal numeric failure")
        growth = state.growth + (state.positive_npi_growth if np.any(screening) else 0.)
        return first+growth, first+growth, .9*coverage
    def validate(*args):
        state.validation_calls += 1
        return {"maximum_replay_error":0., "maximum_equation_residual":0.}
    monkeypatch.setattr(cert,"_validate_source",source_check)
    monkeypatch.setattr(cert,"validate_method",validate)
    monkeypatch.setattr(opt,"joint_terminal",terminal)
    def forbidden(*args, **kwargs):
        pytest.fail("certificate attempted numerical optimization")
    monkeypatch.setattr(opt,"minimize",forbidden)
    monkeypatch.setattr(opt,"differential_evolution",forbidden)
    return SimpleNamespace(context=context,settings=settings,source=source,cell=cell,state=state)


def attempt(model, stage="B", fixed=None):
    return cert.try_certificate(model.context,model.settings,model.source,model.cell,stage,fixed)


def verify(model, receipt, fixed=None):
    return cert.validate_certificate(model.context,model.settings,model.source,model.cell,receipt,fixed)


def test_zero_B_is_unique_only_with_strictly_positive_population_weights(model):
    model.cell.update(budget_index=0,vaccine_budget=0.)
    receipt=attempt(model)
    assert receipt["certificate_kind"]=="unique_zero_budget_vaccination"
    assert receipt["policy"]["coverage8"]==[0.]*8 and receipt["policy"]["screening4"]==[0.]*4
    gate=verify(model,receipt)
    assert gate["expected_distinct_starts"]==gate["attempted_distinct_starts"]==0
    assert gate["scaled_gap"]==0 and gate["optimizer_executed"] is False
    model.context.population_weights[0]=0.
    model.source["vmin"]=float(model.context.population_weights @ model.source["minimum_coverage8"])
    assert attempt(model) is None


def test_zero_budget_C_is_not_an_automatic_certificate(model):
    model.source["vmin"]=None
    model.cell.update(budget_index=0,vaccine_budget=0.)
    assert attempt(model,"C",np.zeros(8)) is None


def test_B_retains_original_repaired_baseline_instead_of_equivalent_Vmin(model):
    receipt=attempt(model)
    assert receipt["certificate_kind"]=="initial_burden_lower_bound"
    assert receipt["policy"]["coverage8"]==[.2]*8
    assert receipt["policy"]["coverage8"] != model.source["minimum_coverage8"]
    assert receipt["lower_bound"]["attained_within_tolerances"] is True
    assert "baseline_replay" in receipt["timings"]
    assert verify(model,receipt)["status"]=="valid_with_warnings"
    assert model.state.source_checks==2 and model.state.validation_calls==3


def test_valid_but_unattained_lower_bound_returns_normal_search(model):
    model.state.growth=.05
    susceptible=1-.9*.2
    k=-np.log((susceptible-.25)/(susceptible-.2))/.05
    model.context.open_parameters.transmission_matrix=np.eye(8)*k
    assert attempt(model) is None


def test_C_preserves_exact_fixed_B_at_budget_roundoff(model):
    model.cell.update(budget_index=25,vaccine_budget=.25)
    fixed=np.full(8,np.nextafter(.25,1.))
    receipt=attempt(model,"C",fixed)
    assert cert.array_sha256(receipt["policy"]["coverage8"])==cert.array_sha256(fixed)
    assert verify(model,receipt,fixed)["fixed_coverage_sha256"]==cert.array_sha256(fixed)


def test_C_does_not_displace_exact_tie_nonzero_baseline(model):
    model.cell["sequential"]["screening4"]=[.3]*4
    assert attempt(model,"C",np.full(8,.2)) is None


def test_C_zero_candidate_can_certify_when_baseline_is_strictly_worse(model):
    model.cell["sequential"]["screening4"]=[.3]*4
    model.state.positive_npi_growth=.01
    receipt=attempt(model,"C",np.full(8,.2))
    assert receipt["initial_strict_scaled_score"]>receipt["final_strict_scaled_score"]
    assert receipt["policy"]["screening4"]==[0.]*4
    assert verify(model,receipt,np.full(8,.2))["scaled_gap"]==0


def test_numerical_failure_is_retained_and_never_silent_fallback(model):
    model.state.fail=True
    with pytest.raises(cert.CertificateError,match="strict terminal numeric failure") as caught:
        attempt(model)
    assert caught.value.diagnostic["phase"]=="baseline_replay"
    assert len(caught.value.diagnostic["numerical_failures"])==1


def test_failed_independent_equation_check_is_hard_failure(model):
    model.state.growth=.05
    with pytest.raises(cert.CertificateError,match="equation residual"):
        attempt(model)


def test_forged_Vmin_is_rejected_before_using_trigger(model):
    model.source["vmin"]=0.
    with pytest.raises(cert.CertificateError,match="forged Vmin"):
        attempt(model)


@pytest.mark.parametrize("field,value",[("source_sha256","0"*64),("source_cell_sha256","0"*64),("fixed_coverage_sha256","0"*64),("source_vmin",0.),("global_optimality_certified",True),("secondary_selection_applied",True),("error_count",1),("certificate_kind","unique_zero_budget_vaccination")])
def test_certificate_rejects_forged_binding_or_claim(model,field,value):
    receipt=attempt(model)
    receipt[field]=value
    with pytest.raises(cert.CertificateError):
        verify(model,receipt)


@pytest.mark.parametrize("mutation",["source_coordinate","cell_budget","cell_baseline","fixed_B","weakened_tolerance","forged_metrics","record_objective","nan_timing","extra_schema"])
def test_certificate_rejects_source_policy_metric_or_schema_changes(model,mutation):
    fixed=np.full(8,.2)
    receipt=attempt(model,"C",fixed)
    if mutation=="source_coordinate": model.source["total_index"]=75
    elif mutation=="cell_budget": model.cell["budget_index"]=51
    elif mutation=="cell_baseline": model.cell["sequential"]["coverage8"][0]=.21
    elif mutation=="fixed_B": fixed[0]=np.nextafter(fixed[0],1.)
    elif mutation=="weakened_tolerance": receipt["tolerances"]["state_atol"]=.1
    elif mutation=="forged_metrics": receipt["metrics"]["transition_equation_residual"]=.001
    elif mutation=="record_objective": receipt["policy"]["objective_per_capita"]+=1e-6
    elif mutation=="nan_timing": receipt["cpu_seconds"]=float("nan")
    elif mutation=="extra_schema": receipt["calibration"]={}
    with pytest.raises(cert.CertificateError):
        verify(model,receipt,fixed)


def test_negative_objective_weights_do_not_support_monotonic_lower_bound(model):
    model.context.objective_weights["deaths"][0]=-.1
    assert attempt(model) is None


def test_high_reproduction_number_prevents_unstable_lower_bound_claim(model):
    model.context.open_parameters.transmission_matrix=np.eye(8)*10
    assert attempt(model) is None


def test_B_rejects_downstream_fixed_allocation(model):
    with pytest.raises(cert.CertificateError,match="downstream"):
        attempt(model,"B",np.full(8,.2))


@pytest.mark.parametrize("chunk,initial,budget,stage",[(0,0,0,"B"),(0,0,50,"B"),(0,0,50,"C"),(12,75,0,"B")])
def test_actual_saved_sources_strict_certificate_replay_without_optimization(chunk,initial,budget,stage):
    from experiments.joint_vaccination_transition.engine import source_context
    from experiments.sequential_vaccination_transition.configuration import load_config
    from experiments.sequential_vaccination_transition.sources import load_case,load_sources
    point=load_case(load_sources(load_config()),chunk,initial,budget)
    settings,context=source_context(point["source"]["profile"],point["source"]["r0"])
    fixed=np.asarray(point["cell"]["vaccine_only"]["coverage8"]) if stage=="C" else None
    result=cert.try_certificate(context,settings,point["source"],point["cell"],stage,fixed)
    assert result is not None
    gate=cert.validate_certificate(context,settings,point["source"],point["cell"],result,fixed)
    assert gate["error_count"]==gate["numerical_evaluation_failure_count"]==0
    assert gate["scaled_gap"]<=1e-6 and gate["global_optimality_certified"] is False
    if (chunk,initial,budget)==(12,75,0):
        assert result["certificate_kind"]=="unique_zero_budget_vaccination"
        assert result["lower_bound"]["attained_within_tolerances"] is False
