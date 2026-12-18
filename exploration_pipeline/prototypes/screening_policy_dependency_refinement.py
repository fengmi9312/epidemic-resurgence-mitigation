"""Refine isolated v5_c transitions and v6_d initial policies with fresh descendants."""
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
from scipy.optimize import brentq, differential_evolution, minimize

from analysis_pipeline.scripts.screening_transition_objective_refinement import apply_refinement, revision_path
from experiments.first_opt_screening_dynamics.model import evaluate_buffer_states, evaluate_fixed_states, evaluate_fixed_first_state, reopened_rt_after_first, terminal_state_payload
from experiments.first_opt_screening_dynamics.optimization import optimize_vaccination
from experiments.screening_transition_examples.run import ROOT, owned, record
from exploration_pipeline.prototypes.screening_transition_objective_refinement import BANDS, context_for, load_case, refine_cell, settings_for, write_exact
from src.optimizers import fixed_total_screening_starts
from src.final_state import EpidemicState, predict_final_state
from src.epidemiology import effective_reproduction_number

OWNER = "screening_policy_dependency_refinement/v3"
SEED = 2026110709
FIXED_GAIN = 1e-10
AUDIT_GAP = 1e-6
CENTERS = ((47, 21), (85, 32))


def scope(rows, case):
    if case == "v5_c":
        core = np.logical_or.reduce([(rows.r0_index.eq(r) & rows.total_index.eq(t)).to_numpy() for r, t in CENTERS])
    elif case == "v6_d":
        core = (rows.r0_index.le(20) & rows.total_index.ge(65)).to_numpy()
    else:
        raise ValueError("unsupported case")
    padded = np.pad(core.reshape(101, 101), 1)
    expanded = np.logical_or.reduce([padded[i:i + 101, j:j + 101] for i in range(3) for j in range(3)]).ravel()
    selected = rows.loc[expanded].copy()
    selected["region"] = np.where(core[expanded], "core", "boundary")
    selected["case"] = case
    return selected


def load_current(case):
    rows, sources = load_case(case)
    rows, previous = apply_refinement(rows, case)
    folder = revision_path(case)
    sources["previous_companion"] = [record(folder / name) for name in ("summary.csv", "run_metadata.json", "validation.json", "cell_manifest.json", "independent_review.json")]
    sources["previous_quality_warning"] = previous["quality_warning"]
    return rows, sources


def feasible_cube(x, weights, total):
    """Map a unit cube onto the complete exact-total four-control polytope."""
    x, weights = np.asarray(x, float), np.asarray(weights, float)
    if x.shape != (3,) or np.any((x < 0) | (x > 1)):
        raise ValueError("cube coordinates outside [0,1]")
    remaining = float(total)
    mass = np.empty(4)
    for i in range(3):
        low = max(0., remaining - float(weights[i + 1:].sum()))
        high = min(float(weights[i]), remaining)
        mass[i] = low + x[i] * max(0., high - low)
        remaining -= mass[i]
    mass[3] = remaining
    policy = np.clip(mass / weights, 0, 1)
    if abs(float(weights @ policy) - total) > 1e-12:
        raise ValueError("cube map violates exact budget")
    return policy


def fixed_search(context, settings, total, incumbent, seed, audit=False):
    weights = context.screening_resource_weights
    risk = context.objective_weights["deaths"]
    cache, candidates, searches = {}, [], []

    def objective(policy):
        policy = np.clip(np.asarray(policy, float), 0, 1)
        key = policy.tobytes()
        if key not in cache:
            cache[key] = float(risk @ evaluate_fixed_first_state(context, settings, policy, strict=True) / risk.sum())
        return cache[key]

    def retain(policy, method):
        policy = np.clip(np.asarray(policy, float), 0, 1)
        if abs(float(weights @ policy) - total) <= 1e-9:
            candidates.append({"policy": policy.tolist(), "scaled_score": objective(policy), "method": method})

    retain(incumbent, "incumbent")
    if 0 < total < 1:
        de = differential_evolution(lambda x: objective(feasible_cube(x, weights, total)), [(0, 1)] * 3, seed=seed, maxiter=80 if audit else 100, popsize=8, tol=1e-10, atol=1e-14, polish=False, workers=1)
        global_policy = feasible_cube(de.x, weights, total)
        retain(global_policy, "differential_evolution")
        searches.append({"method": "de", "success": bool(de.success), "message": str(de.message), "iterations": int(de.nit), "evaluations": int(de.nfev)})
        if audit:
            rng = np.random.default_rng(seed)
            starts = [incumbent, global_policy, *[feasible_cube(x, weights, total) for x in rng.random((8, 3))]]
        else:
            starts = [global_policy, *fixed_total_screening_starts(weights, total, initial=incumbent, max_starts=32)]
        for start in starts:
            result = minimize(objective, start, method="SLSQP", bounds=[(0, 1)] * 4, constraints=[{"type": "eq", "fun": lambda x: float(weights @ x - total), "jac": lambda x: weights}], options={"maxiter": 600, "ftol": 1e-14, "eps": 1e-7})
            if np.isfinite(result.x).all():
                retain(result.x, "normalized_slsqp")
            searches.append({"method": "slsqp", "success": bool(result.success), "message": str(result.message), "iterations": int(result.nit)})
    best = min(candidates, key=lambda item: item["scaled_score"])
    return {**best, "candidates": candidates, "searches": searches, "evaluations": len(cache), "seed": seed, "old_scaled_score": objective(incumbent)}


def threshold_candidates(context, settings, first, risk, candidates, audit=False):
    """Optimize the smooth second-final objective on the post-withdrawal Rt=1 surface."""
    initial = EpidemicState(total=context.initial_state.total, susceptible=np.asarray(context.initial_state.total)-first, removed=first)
    cache, records, extra = {}, [], []
    def evaluate(policy):
        policy = np.clip(np.asarray(policy),0,1)
        key=policy.tobytes()
        if key not in cache:
            parameters=context.open_parameters.updated(effective_infectiousness=context.model.effective_infectiousness_for_screening(policy))
            second=np.asarray(predict_final_state(initial,parameters,ctol=settings.model.strict_ctol,max_iter=settings.model.max_final_state_iterations))
            rt=effective_reproduction_number(np.asarray(context.initial_state.total)-second,context.open_parameters.transmission_matrix,context.open_parameters.effective_infectiousness)
            cache[key]=(float(risk@second/risk.sum()),float(rt))
        return cache[key]
    if evaluate(np.zeros(4))[1]>=1 or evaluate(np.ones(4))[1]<=1:
        return extra,records
    starts=[]
    for item in sorted(candidates,key=lambda x:x["objective_normalized"]):
        policy=np.asarray(item["policy"])
        if np.max(policy)>0 and not any(np.max(abs(policy-x))<.005 for x in starts):
            starts.append(policy)
        if len(starts)>=(4 if audit else 8):
            break
    for start in starts:
        result=minimize(lambda x:evaluate(x)[0],start,method="SLSQP",bounds=[(0,1)]*4,constraints=[{"type":"eq","fun":lambda x:evaluate(x)[1]-1}],options={"maxiter":400,"ftol":1e-13,"eps":1e-7})
        policy=np.clip(result.x,0,1)
        if np.isfinite(policy).all():
            _,third=evaluate_buffer_states(context,settings,first,policy,strict=True)
            extra.append({"policy":policy.tolist(),"objective_normalized":float(risk@third),"method":"post_rt_one_constrained_slsqp"})
        # Re-bracket the finite-precision endpoint along its direction and retain the epidemic side.
        direction=policy/max(float(policy.max()),1e-30)
        if np.isfinite(policy).all() and evaluate(direction)[1]>1:
            alpha=brentq(lambda a:evaluate(a*direction)[1]-1,0,1,xtol=1e-13)
            policy=max(0.,alpha-1e-10)*direction
            _,third=evaluate_buffer_states(context,settings,first,policy,strict=True)
            extra.append({"policy":policy.tolist(),"objective_normalized":float(risk@third),"method":"post_rt_one_constrained_slsqp"})
        records.append({"success":bool(result.success),"iterations":int(result.nit),"message":str(result.message),"constraint_residual":evaluate(policy)[1]-1})
    return extra,records


def transition_search(row, first, seed_offset=0, audit=False):
    case = row["case"]
    version, objective = ("v5", "cumulative_infections") if case == "v5_c" else ("v6", "deaths")
    settings, context = settings_for(version), context_for(version, float(row["r0"]))
    risk = context.objective_weights[objective]
    proxy = dict(row)
    for metric, value in terminal_state_payload(context, first)["normalized_totals"].items():
        proxy[f"first_opt_first_{metric}_normalized"] = value
    proxy["buffer_rt_before"] = reopened_rt_after_first(context, first)
    old = np.array([row[f"buffer_screening_{band}"] for band in BANDS])
    _, old_third = evaluate_buffer_states(context, settings, first, old, strict=True)
    proxy[f"buffer_third_{objective}_normalized"] = float(risk @ old_third)
    rays = refine_cell(proxy, extra_directions=24 if audit else 48, seed_offset=seed_offset)
    candidates = list(rays["candidates"])
    de_record = None
    if rays["rt_before"] > 1 + 1e-10:
        def fun(policy):
            _, third = evaluate_buffer_states(context, settings, first, policy, strict=True)
            return float(risk @ third / risk.sum())
        de = differential_evolution(fun, [(0, 1)] * 4, seed=SEED + seed_offset + int(row["r0_index"]) * 101 + int(row["total_index"]), maxiter=80 if audit else 120, popsize=8, tol=1e-9, atol=1e-12, polish=False, workers=1)
        candidates.append({"policy": de.x.tolist(), "objective_normalized": float(de.fun * risk.sum()), "method": "differential_evolution"})
        local = minimize(fun, de.x, method="SLSQP", bounds=[(0, 1)] * 4, options={"maxiter": 300, "ftol": 1e-12, "eps": 1e-7})
        candidates.append({"policy": np.clip(local.x, 0, 1).tolist(), "objective_normalized": fun(np.clip(local.x, 0, 1)) * float(risk.sum()), "method": "global_then_local"})
        de_record = {"success": bool(de.success), "iterations": int(de.nit), "message": str(de.message), "local_success": bool(local.success), "local_message": str(local.message)}
    constrained, constrained_records = threshold_candidates(context,settings,first,risk,candidates,audit)
    candidates.extend(constrained)
    selected = min(candidates, key=lambda item: item["objective_normalized"])
    policy = np.array(selected["policy"])
    second, third = evaluate_buffer_states(context, settings, first, policy, strict=True)
    return {"policy": policy.tolist(), "first_by_age": first.tolist(), "second_by_age": second.tolist(), "third_by_age": third.tolist(), "objective_normalized": float(risk @ third), "old_objective_on_current_first": float(risk @ old_third), "rt_before": reopened_rt_after_first(context, first), "rt_after": reopened_rt_after_first(context, second), "total": float(context.screening_resource_weights @ policy), "rays": rays, "global_search": de_record, "post_rt_one_searches":constrained_records, "candidates": candidates}


def refine(row):
    wall, cpu = time.perf_counter(), time.process_time()
    case, r0, ri, ti = row["case"], float(row["r0"]), int(row["r0_index"]), int(row["total_index"])
    version = "v5" if case == "v5_c" else "v6"
    settings, context = settings_for(version), context_for(version, r0)
    old_policy = np.array([row[f"first_opt_screening_{band}"] for band in BANDS])
    first, withdrawal = evaluate_fixed_states(context, settings, old_policy, strict=True)
    objective = "cumulative_infections" if case == "v5_c" else "deaths"
    risk = context.objective_weights[objective]
    if abs(float(risk @ first) - row[f"first_opt_first_{objective}_normalized"]) > 1e-10:
        raise ValueError("source initial state failed replay")
    fixed = None
    changed = False
    policy = old_policy.copy()
    if case == "v6_d":
        tighter = replace(settings, model=replace(settings.model, strict_ctol=1e-13))
        fixed = fixed_search(context, tighter, float(row["target_screening_total"]), old_policy, SEED + ri * 101 + ti)
        changed = fixed["old_scaled_score"] - fixed["scaled_score"] > FIXED_GAIN
        if changed:
            policy = np.array(fixed["policy"])
            first, withdrawal = evaluate_fixed_states(context, settings, policy, strict=True)
    current_row = dict(row)
    current_row.update({f"first_opt_screening_{band}": float(x) for band, x in zip(BANDS, policy)})
    vaccination, transition = None, None
    if changed:
        vaccine_settings = replace(settings, vaccination=replace(settings.vaccination, local_start_count=24, slsqp_max_iterations=800, slsqp_ftol=1e-13))
        vaccination = optimize_vaccination(context, vaccine_settings, objective, ri, ti, first)
    if changed or case == "v5_c":
        transition = transition_search(current_row, first)
    adopted = changed
    if case == "v5_c":
        adopted = (row["buffer_third_cumulative_infections_normalized"] - transition["objective_normalized"]) > 1e-9
    return {"case": case, "r0_index": ri, "total_index": ti, "r0": r0, "initial_intensity": float(row["target_screening_total"]), "region": row["region"], "objective": objective, "old_initial_policy": old_policy.tolist(), "initial_policy": policy.tolist(), "first_by_age": first.tolist(), "withdrawal_by_age": withdrawal.tolist(), "initial_changed": changed, "adopted": bool(adopted), "fixed_search": fixed, "vaccination": vaccination, "transition": transition, "wall_seconds": time.perf_counter() - wall, "cpu_seconds": time.process_time() - cpu, "global_optimality_certified": False}


def all_rows():
    selected, sources = [], []
    for case in ("v5_c", "v6_d"):
        current, provenance = load_current(case)
        chosen = scope(current, case)
        selected.extend(chosen.sort_values(["r0_index", "total_index"]).to_dict("records"))
        sources.append({**provenance, "scope": {"core": int(chosen.region.eq("core").sum()), "boundary": int(chosen.region.eq("boundary").sum()), "total": len(chosen)}})
    return selected, sources


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pilot", action="store_true")
    parser.add_argument("--workers", type=int, default=12)
    args = parser.parse_args(argv)
    if not 1 <= args.workers <= 16:
        raise ValueError("finite local worker count required")
    started = time.perf_counter()
    selected, sources = all_rows()
    log, output = owned(f"exploration_pipeline/logs/{OWNER}"), owned(f"exploration_pipeline/outputs/{OWNER}")
    request = {"algorithm": record(Path(__file__)), "dependencies": [record(ROOT / p) for p in ("exploration_pipeline/prototypes/screening_transition_objective_refinement.py", "exploration_pipeline/prototypes/screening_transition_threshold_refinement.py", "analysis_pipeline/scripts/screening_transition_objective_refinement.py")], "cases": sources, "v5_centers": CENTERS, "v6_core": {"r0_indices": [0,20], "total_indices": [65,100]}, "ring": 1, "fixed_gain_scaled": FIXED_GAIN, "audit_scaled_gap_limit": AUDIT_GAP, "seed": SEED, "descendants": ["withdrawal", "minimum_vaccination", "transition_second", "transition_third"], "smoothing": False}
    fingerprint = hashlib.sha256(json.dumps(request, sort_keys=True).encode()).hexdigest()
    write_exact(log / "request.json", {**request, "fingerprint": fingerprint})
    if args.pilot:
        keys = {("v5_c",47,21),("v5_c",85,32),("v5_c",46,20),("v5_c",86,33),("v6_d",3,95),("v6_d",8,90),("v6_d",10,85),("v6_d",15,80),("v6_d",5,72),("v6_d",20,90),("v6_d",21,64),("v6_d",0,100)}
        selected = [row for row in selected if (row["case"], int(row["r0_index"]), int(row["total_index"])) in keys]
    completion_path = log / ("pilot.json" if args.pilot else "completion.json")
    if completion_path.exists():
        saved = json.loads(completion_path.read_text())
        if saved["fingerprint"] != fingerprint or saved["status"] != "complete":
            raise ValueError("existing completion differs")
        print(json.dumps({"status":"already_complete", "receipt":record(completion_path)}), flush=True)
        return
    jobs, results = [], []
    for row in selected:
        path = output / row["case"] / f"r{int(row['r0_index']):03d}_i{int(row['total_index']):03d}.json"
        if path.exists():
            cell = json.loads(path.read_text())
            if cell["fingerprint"] != fingerprint:
                raise ValueError("checkpoint source differs")
            results.append(cell)
        else:
            jobs.append((row, path))
    print(json.dumps({"mode":"pilot" if args.pilot else "full", "cells":len(selected), "cached":len(results), "workers":args.workers}), flush=True)
    new_cpu = 0.
    pool = ProcessPoolExecutor(max_workers=args.workers)
    iterator, pending = iter(jobs), {}
    def dispatch():
        item = next(iterator, None)
        if item:
            row, path = item
            pending[pool.submit(refine, row)] = (row, path)
    try:
        for _ in range(min(args.workers, len(jobs))):
            dispatch()
        while pending:
            done, _ = wait(pending, return_when=FIRST_COMPLETED)
            for future in done:
                row, path = pending.pop(future)
                result = {**future.result(), "fingerprint": fingerprint}
                write_exact(path, result)
                results.append(result)
                new_cpu += result["cpu_seconds"]
                dispatch()
                if args.pilot or len(results) % 25 == 0:
                    print(json.dumps({"completed":len(results), "of":len(selected), "case":row["case"], "last_seconds":result["wall_seconds"], "wall_seconds":time.perf_counter()-started}), flush=True)
    except BaseException as error:
        for future in pending:
            future.cancel()
        write_exact(log / f"failure_{datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S%fZ')}.json", {"error":repr(error), "completed":len(results), "fingerprint":fingerprint})
        raise
    finally:
        pool.shutdown(wait=True, cancel_futures=True)
    completion = {"status":"complete", "fingerprint":fingerprint, "cells":len(results), "workers":args.workers, "cached":len(results)-len(jobs), "wall_seconds":time.perf_counter()-started, "new_worker_cpu_seconds":new_cpu, "initial_changed":sum(r["initial_changed"] for r in results), "adopted":sum(r["adopted"] for r in results), "completed_at_utc":datetime.now(timezone.utc).isoformat()}
    write_exact(completion_path, completion)
    print(json.dumps(completion), flush=True)


if __name__ == "__main__":
    main()
