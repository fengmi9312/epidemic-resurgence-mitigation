"""Replay, audit and publish the initial-policy/dependent-path companion."""
from __future__ import annotations

import argparse
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
from dataclasses import replace
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import time

for _name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_name] = "1"

import numpy as np
import pandas as pd

from experiments.first_opt_screening_dynamics.optimization import optimize_vaccination
from experiments.screening_transition_examples.run import ROOT, owned, record
from exploration_pipeline.prototypes.screening_policy_dependency_refinement import AUDIT_GAP, BANDS, FIXED_GAIN, OWNER, SEED, all_rows, context_for, fixed_search, load_current, settings_for, transition_search, write_exact
from src.epidemiology import effective_reproduction_number
from src.final_state import EpidemicState, final_state_parameters_after_terminal, predict_final_state, predict_final_state_sequence

WARNING = "finite_policy_dependency_refinement_has_no_global_optimum_certificate"


def companion(case):
    version, goal = ("v5", "cumulative_infections") if case == "v5_c" else ("v6", "deaths")
    if case not in ("v5_c", "v6_d"):
        raise ValueError("unsupported refinement")
    return owned(f"outputs/first_opt_screening_dynamics/{version}/policy_dependency_refinement_{goal}_v1")


def replay(job):
    row, cell = job
    started, cpu = time.perf_counter(), time.process_time()
    case = cell["case"]
    version = "v5" if case == "v5_c" else "v6"
    goal = "cumulative_infections" if case == "v5_c" else "deaths"
    settings, context = settings_for(version), context_for(version, float(row["r0"]))
    parameters = context.open_parameters
    pop = np.asarray(context.population_counts)
    p = pop / pop.sum()
    weights = {"cumulative_infections":p, "deaths":p*context.ifr, "yll":p*context.yll_per_infection}
    risk = weights[goal]
    policy = np.asarray(cell["initial_policy"])
    old = np.array([row[f"first_opt_screening_{b}"] for b in BANDS])
    if not np.array_equal(old, cell["old_initial_policy"]) or (cell["r0_index"],cell["total_index"]) != (row["r0_index"],row["total_index"]):
        raise ValueError("candidate initial identity differs")

    def controlled(u):
        u = np.asarray(u)
        if u.shape != (4,) or not np.isfinite(u).all() or np.any((u<0)|(u>1)):
            raise ValueError("invalid screening allocation")
        return parameters.updated(effective_infectiousness=context.model.effective_infectiousness_for_screening(u))

    fixed = predict_final_state_sequence(context.initial_state, (controlled(policy),parameters), ctol=settings.model.strict_ctol, max_iter=settings.model.max_final_state_iterations)
    first, withdrawal = [np.asarray(x) for x in fixed.cumulative]
    states = {"first_opt_first":first, "first_opt_second":withdrawal}
    errors = [float(np.max(abs(first-cell["first_by_age"]))),float(np.max(abs(withdrawal-cell["withdrawal_by_age"])))]
    resource = float(p.reshape(4,2).sum(axis=1) @ policy)
    if abs(resource-row["target_screening_total"]) > 1e-9:
        raise ValueError("fixed resource total changed")
    fixed_gap, old_scaled, new_scaled = None, None, None
    if case == "v6_d":
        tighter = replace(settings,model=replace(settings.model,strict_ctol=1e-13))
        old_first = np.asarray(predict_final_state(context.initial_state,controlled(old),ctol=1e-13,max_iter=settings.model.max_final_state_iterations))
        new_first = np.asarray(predict_final_state(context.initial_state,controlled(policy),ctol=1e-13,max_iter=settings.model.max_final_state_iterations))
        old_scaled, new_scaled = float(risk@old_first/risk.sum()),float(risk@new_first/risk.sum())
        if cell["initial_changed"]:
            if old_scaled-new_scaled <= FIXED_GAIN:
                raise ValueError("initial adoption has no genuine replayed death improvement")
        elif not np.array_equal(old,policy):
            raise ValueError("unadopted initial policy changed")
        audit = fixed_search(context,tighter,float(row["target_screening_total"]),policy,SEED+90000000+int(row["r0_index"])*101+int(row["total_index"]),audit=True)
        fixed_gap = max(0.,new_scaled-audit["scaled_score"])
        if fixed_gap > 1e-9:
            raise ValueError(f"initial independent search gap {fixed_gap} exceeds 1e-9")
    elif not np.array_equal(old,policy):
        raise ValueError("v5 initial policy must remain unchanged")

    transition_gap, vaccination_gap, transition_gain = None,None,None
    audit_details = {}
    updated_row = dict(row)
    updated_row.update({f"first_opt_screening_{b}":float(x) for b,x in zip(BANDS,policy)})
    if cell["transition"] is not None:
        result = cell["transition"]
        current = EpidemicState(total=context.initial_state.total,susceptible=np.asarray(context.initial_state.total)-first,removed=first)
        prediction = predict_final_state_sequence(current,(controlled(result["policy"]),parameters),ctol=settings.model.strict_ctol,max_iter=settings.model.max_final_state_iterations)
        second,third = [np.asarray(x) for x in prediction.cumulative]
        states.update(buffer_second=second,buffer_third=third)
        errors += [float(np.max(abs(second-result["second_by_age"]))),float(np.max(abs(third-result["third_by_age"])))]
        old_c = [row[f"buffer_screening_{b}"] for b in BANDS]
        old_third = np.asarray(predict_final_state_sequence(current,(controlled(old_c),parameters),ctol=settings.model.strict_ctol,max_iter=settings.model.max_final_state_iterations).cumulative[1])
        transition_gain = float(risk@(old_third-third))
        if transition_gain < -1e-12 or (case=="v5_c" and cell["adopted"] and transition_gain <= 1e-9):
            raise ValueError("transition adoption worsens the true objective")
        if np.any(second<first-1e-12) or np.any(third<second-1e-12):
            raise ValueError("transition cumulative state decreases")
        updated_row.update({f"buffer_screening_{b}":float(x) for b,x in zip(BANDS,result["policy"])})
        audit = transition_search(updated_row,first,seed_offset=300000000,audit=True)
        transition_gap = max(0.,float(risk@third-audit["objective_normalized"])/float(risk.sum()))
        audit_details["transition"] = audit
        if transition_gap > AUDIT_GAP:
            write_exact(owned(f"exploration_pipeline/logs/{OWNER}/audit_failures/{case}_r{int(row['r0_index']):03d}_i{int(row['total_index']):03d}.json"),{"stage":"transition_search","scaled_gap":transition_gap,"audit":audit,"auditor":record(Path(__file__))})
            raise ValueError(f"transition independent search gap {transition_gap} exceeds {AUDIT_GAP}")
    if cell["vaccination"] is not None:
        vaccine = cell["vaccination"]
        coverage = np.asarray(vaccine["coverage_equivalent_by_age"])
        susceptible = np.asarray(context.initial_state.total)-first
        if coverage.shape != (8,) or not np.isfinite(coverage).all() or np.any(coverage<0) or np.any(coverage>np.minimum(1,susceptible/settings.vaccination.efficacy)+1e-10):
            raise ValueError("vaccination coverage violates age-susceptible bounds")
        protection = settings.vaccination.efficacy*coverage
        if not np.allclose(protection,vaccine["effective_protection_by_age"],rtol=0,atol=1e-12):
            raise ValueError("vaccination protection differs")
        vaccinated = EpidemicState(total=np.asarray(context.initial_state.total)-protection,susceptible=susceptible-protection,removed=first)
        reopened = final_state_parameters_after_terminal(parameters)
        second = np.asarray(predict_final_state(vaccinated,reopened,ctol=settings.model.strict_ctol,max_iter=settings.model.max_final_state_iterations))
        states["vaccination_second"] = second
        errors.append(float(np.max(abs(second-vaccine["phases"]["second"]["cumulative_infection_fraction_by_age"]))))
        rt = float(effective_reproduction_number(susceptible-protection,reopened.transmission_matrix,reopened.effective_infectiousness))
        feasible = vaccine["status"] != "infeasible_with_configured_efficacy"
        if feasible and rt>settings.vaccination.rt_target+settings.vaccination.inequality_tolerance:
            raise ValueError("vaccination Rt target not achieved")
        audit_settings = replace(settings,search=replace(settings.search,base_seed=settings.search.base_seed+987654),vaccination=replace(settings.vaccination,local_start_count=16,slsqp_max_iterations=800,slsqp_ftol=1e-13))
        audit = optimize_vaccination(context,audit_settings,goal,int(row["r0_index"]),int(row["total_index"]),first)
        if (audit["status"]=="infeasible_with_configured_efficacy") != (not feasible):
            raise ValueError("vaccination feasibility disagrees")
        vaccination_gap = max(0.,float(p@coverage)-audit["total_coverage_equivalent"]) if feasible else None
        if feasible and vaccination_gap>settings.vaccination.agreement_total_coverage_tolerance:
            raise ValueError(f"vaccination independent coverage gap {vaccination_gap} exceeds original tolerance")
        audit_details["vaccination"] = audit
    if max(errors)>1e-9 or any(not np.isfinite(s).all() or np.any((s<0)|(s>1+1e-12)) for s in states.values()):
        raise ValueError("terminal-state replay failed")
    if np.any(withdrawal<first-1e-12):
        raise ValueError("withdrawal cumulative state decreases")
    return {"case":case,"r0_index":int(row["r0_index"]),"total_index":int(row["total_index"]),"accepted":bool(cell["adopted"]),"initial_changed":bool(cell["initial_changed"]),"state_error":max(errors),"fixed_scaled_gap":fixed_gap,"transition_scaled_gap":transition_gap,"vaccination_coverage_gap":vaccination_gap,"initial_old_scaled_score":old_scaled,"initial_new_scaled_score":new_scaled,"transition_gain_normalized":transition_gain,"totals":{phase:{goal:float(w@state) for goal,w in weights.items()} for phase,state in states.items()},"population":float(pop.sum()),"audit_candidates_adopted":False,"audit_details":audit_details,"wall_seconds":time.perf_counter()-started,"cpu_seconds":time.process_time()-cpu}


def patch_row(row,cell,review):
    values = {"r0_index":int(row["r0_index"]),"total_index":int(row["total_index"]),"qc_passed":False}
    warnings = json.loads(row["qc_warnings"])
    values["qc_warnings"] = json.dumps(warnings+[WARNING],separators=(",",":"))
    if cell["initial_changed"]:
        values.update({f"first_opt_screening_{b}":x for b,x in zip(BANDS,cell["initial_policy"])})
        values.update(first_opt_screening_total=cell["initial_intensity"],first_opt_method="risk_normalized_de_multistart_slsqp",first_opt_search_agreement=False,first_opt_elapsed_seconds=np.nan,fixed_cell_elapsed_seconds=np.nan,continuation_cell_elapsed_seconds=np.nan)
        v=cell["vaccination"]
        values.update(vaccination_status=v["status"],vaccination_allocation_interpretation=v["allocation_interpretation"],vaccination_total_coverage_equivalent=v["total_coverage_equivalent"],vaccination_total_equivalent_dose_count=v["total_equivalent_dose_count"],vaccination_rt_before=v["rt_before_vaccination"],vaccination_rt_after=v["rt_after_vaccination"],vaccination_search_agreement=v["search_agreement"],vaccination_elapsed_seconds=v["elapsed_seconds"])
    if cell["transition"] is not None:
        c=cell["transition"]
        values.update({f"buffer_screening_{b}":x for b,x in zip(BANDS,c["policy"])})
        values.update(buffer_screening_total=c["total"],buffer_rt_before=c["rt_before"],buffer_rt_after=c["rt_after"],buffer_search_agreement=False,buffer_secondary_selection_agreement=False,buffer_selection_agreement=False,buffer_retry_used=False,buffer_selected_primary_gap_normalized=review["transition_scaled_gap"]*sum(context_for("v5" if cell["case"]=="v5_c" else "v6",cell["r0"]).objective_weights[cell["objective"]]),buffer_method="threshold_rays_de_multistart_with_independent_search",buffer_elapsed_seconds=np.nan)
    for phase,metrics in review["totals"].items():
        if phase.startswith("first_opt") and not cell["initial_changed"]:
            continue
        for goal,value in metrics.items():
            values[f"{phase}_{goal}_normalized"]=value
            values[f"{phase}_{goal}_absolute"]=value*review["population"]
    return values


def review_path(cell):
    return owned(f"exploration_pipeline/logs/{OWNER}/reviews/{cell['case']}/r{cell['r0_index']:03d}_i{cell['total_index']:03d}.json")


def replay_job(job):
    row,cell=job
    try:
        result=replay(job)
        result.update(fingerprint=cell["fingerprint"],auditor=record(Path(__file__)))
        write_exact(review_path(cell),result)
        return result
    except BaseException as error:
        write_exact(owned(f"exploration_pipeline/logs/{OWNER}/audit_failures/{cell['case']}_r{cell['r0_index']:03d}_i{cell['total_index']:03d}_error.json"),{"error":repr(error),"fingerprint":cell["fingerprint"],"auditor":record(Path(__file__))})
        raise


def audit(pilot=False,workers=8):
    started=time.perf_counter()
    log=owned(f"exploration_pipeline/logs/{OWNER}")
    output=owned(f"exploration_pipeline/outputs/{OWNER}")
    request=json.loads((log/"request.json").read_text())
    receipt=json.loads((log/("pilot.json" if pilot else "completion.json")).read_text())
    if receipt["status"]!="complete" or receipt["fingerprint"]!=request["fingerprint"] or record(ROOT/request["algorithm"]["path"])!=request["algorithm"]:
        raise ValueError("search completion or source identity differs")
    rows,_=all_rows()
    jobs=[]
    for row in rows:
        path=output/row["case"]/f"r{int(row['r0_index']):03d}_i{int(row['total_index']):03d}.json"
        if path.exists():
            cell=json.loads(path.read_text())
            if cell["fingerprint"]!=request["fingerprint"]:
                raise ValueError("cell identity differs")
            jobs.append((row,cell))
    if len(jobs)!=receipt["cells"]:
        raise ValueError("exact completed scope missing")
    results,missing=[],[]
    for job in jobs:
        path=review_path(job[1])
        if path.exists():
            saved=json.loads(path.read_text())
            if saved["fingerprint"]!=request["fingerprint"] or saved["auditor"]!=record(Path(__file__)):
                raise ValueError("cached review differs from current sources")
            results.append(saved)
        else:
            missing.append(job)
    cached=len(results)
    pool=ProcessPoolExecutor(max_workers=workers)
    iterator,pending=iter(missing),{}
    def dispatch():
        job=next(iterator,None)
        if job is not None:
            pending[pool.submit(replay_job,job)]=job
    try:
        for _ in range(min(workers,len(missing))):
            dispatch()
        while pending:
            done,_=wait(pending,return_when=FIRST_COMPLETED)
            for future in done:
                pending.pop(future)
                result=future.result()
                results.append(result)
                dispatch()
                if pilot or len(results)%25==0:
                    print(json.dumps({"audited":len(results),"of":len(jobs),"case":result["case"],"wall_seconds":time.perf_counter()-started}),flush=True)
    finally:
        pool.shutdown(wait=True,cancel_futures=True)
    results.sort(key=lambda r:(r["case"],r["r0_index"],r["total_index"]))
    jobs.sort(key=lambda j:(j[1]["case"],j[1]["r0_index"],j[1]["total_index"]))
    review={"status":"passed","error_count":0,"fingerprint":request["fingerprint"],"auditor":record(Path(__file__)),"cells":len(results),"accepted":sum(r["accepted"] for r in results),"wall_seconds":time.perf_counter()-started,"cached_cells":cached,"all_review_worker_cpu_seconds":sum(r["cpu_seconds"] for r in results),"maximum_state_error":max(r["state_error"] for r in results),"maximum_fixed_scaled_gap":max((r["fixed_scaled_gap"] or 0) for r in results),"maximum_transition_scaled_gap":max((r["transition_scaled_gap"] or 0) for r in results),"maximum_vaccination_coverage_gap":max((r["vaccination_coverage_gap"] or 0) for r in results),"global_optimality_certified":False,"audit_candidates_adopted":False}
    # Detailed independent candidates remain in a separate immutable review file.
    details_path=log/("pilot_independent_cells.json" if pilot else "independent_cells.json")
    write_exact(details_path,results)
    review["details"]=record(details_path)
    write_exact(log/("pilot_review.json" if pilot else "independent_review.json"),review)
    if not pilot:
        for case in ("v5_c","v6_d"):
            accepted=[(row,cell,r) for (row,cell),r in zip(jobs,results) if r["case"]==case and r["accepted"]]
            folder=companion(case)
            patches=pd.DataFrame([patch_row(row,cell,r) for row,cell,r in accepted])
            summary_path=owned(folder/"summary.csv")
            content=patches.to_csv(index=False,float_format="%.17g",lineterminator="\n").encode()
            owned(folder).mkdir(parents=True,exist_ok=True)
            if summary_path.exists():
                raise ValueError("companion already exists; refusing overwrite")
            with summary_path.open("xb") as stream:
                stream.write(content)
            manifest=[]
            for row,cell,r in accepted:
                raw=output/case/f"r{cell['r0_index']:03d}_i{cell['total_index']:03d}.json"
                manifest.append({"r0_index":cell["r0_index"],"total_index":cell["total_index"],"initial_changed":cell["initial_changed"],"raw":record(raw)})
            write_exact(folder/"cell_manifest.json",manifest)
            write_exact(folder/"validation.json",review)
            write_exact(folder/"run_metadata.json",{"case":case,"source_request":record(log/"request.json"),"base":next(c for c in request["cases"] if c["case"]==case),"summary":record(summary_path),"manifest":record(folder/"cell_manifest.json"),"independent_review":record(log/"independent_review.json"),"auditor":record(Path(__file__)),"patch_rows":len(patches),"warning":WARNING,"smoothing":False,"created_at_utc":datetime.now(timezone.utc).isoformat()})
    print(json.dumps(review),flush=True)


def apply_latest(rows,case):
    folder=companion(case)
    metadata=json.loads((folder/"run_metadata.json").read_text())
    gate=json.loads((folder/"validation.json").read_text())
    if gate["status"]!="passed" or gate["error_count"]!=0 or metadata["case"]!=case or metadata["auditor"]!=record(Path(__file__)):
        raise ValueError("latest refinement gate or identity differs")
    for name in ("summary","manifest","independent_review","source_request"):
        item=metadata[name]
        if record(ROOT/item["path"])!=item:
            raise ValueError("latest refinement evidence changed")
    base,_=load_current(case)
    if not rows.equals(base):
        raise ValueError("latest patch requires its complete preceding accepted layer")
    manifest=json.loads((folder/"cell_manifest.json").read_text())
    for entry in manifest:
        if record(ROOT/entry["raw"]["path"])!=entry["raw"]:
            raise ValueError("raw refined cell changed")
    patches=pd.read_csv(folder/"summary.csv",float_precision="round_trip")
    if len(patches)!=metadata["patch_rows"] or patches.duplicated(["r0_index","total_index"]).any():
        raise ValueError("duplicate or incomplete latest patch")
    result=rows.copy()
    for patch in patches.to_dict("records"):
        index=int(patch["total_index"])*101+int(patch["r0_index"])
        for field,value in patch.items():
            if field not in ("r0_index","total_index"):
                result.at[index,field]=value
    return result,metadata


def replace_vaccine_allocations(allocation,case):
    values=np.array(allocation,copy=True)
    folder=companion(case)
    for entry in json.loads((folder/"cell_manifest.json").read_text()):
        if entry["initial_changed"]:
            if record(ROOT/entry["raw"]["path"])!=entry["raw"]:
                raise ValueError("vaccination source changed")
            cell=json.loads((ROOT/entry["raw"]["path"]).read_text())
            values[entry["total_index"],entry["r0_index"]]=cell["vaccination"]["coverage_equivalent_by_age"]
    return values


def main(argv=None):
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pilot",action="store_true")
    parser.add_argument("--workers",type=int,default=8)
    args=parser.parse_args(argv)
    if not 1<=args.workers<=16:
        raise ValueError("finite workers required")
    audit(args.pilot,args.workers)


if __name__=="__main__":
    main()
