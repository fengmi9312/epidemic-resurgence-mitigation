"""Ten exact-strength on-intervention optima over the accepted post-loss range."""
from __future__ import annotations

import os
for _name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_name] = "1"

from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import replace
from pathlib import Path
import csv
import time

import numpy as np

from experiments.free_screening_dynamics.configuration import load_settings
from experiments.free_screening_dynamics.model import PolicyEvaluator, build_experiment_context
from experiments.free_screening_dynamics.optimization import optimize_matched_first
from experiments.screening_boundary_grid.full_space import ROOT, MANIFEST, OUTPUT as GRID_OUTPUT, checked, publish_json, publish_temporary, read_json, record, verify_manifest
from src.optimizers import OptimizationConstraint, OptimizationProblem, fixed_total_screening_starts, minimize_slsqp_multistart

OUTPUT = ROOT / "outputs/screening_boundary_grid/v6_r0_3_on_strength_grid_v1"
LOG = ROOT / "logs/screening_boundary_grid/v6_r0_3_on_strength_grid_v1"


def solve_strength(task):
    index, total, identity = task
    path = OUTPUT / "points" / f"point_{index:02d}.json"
    if path.exists():
        previous = read_json(path)
        if previous["identity"] != identity or previous["index"] != index or previous["target_strength"] != total:
            raise ValueError("existing strength point has a different identity")
        return record(path)
    settings = load_settings(ROOT / "config/experiments/free_screening_dynamics_v6.json")
    settings = replace(settings, search=replace(settings.search, slsqp_start_count=32, slsqp_max_iterations=500))
    context = build_experiment_context(settings, 3.)
    weights = context.screening_resource_weights
    initial = np.full(4, total)
    started, cpu_started = time.monotonic(), time.process_time()
    evaluator = PolicyEvaluator(context, settings)
    production = optimize_matched_first(context, evaluator, settings, "cumulative_infections", total, initial)
    starts = fixed_total_screening_starts(weights, total, initial=initial, max_starts=32)
    vertices = np.asarray([p for p in starts if np.count_nonzero(np.minimum(abs(p), abs(p - 1)) < 1e-12) >= 3])
    if len(vertices) < 4:
        raise ValueError("incomplete fixed-strength feasible vertices")
    seed = 20261110 + index
    audit_starts = np.random.default_rng(seed).dirichlet(np.full(len(vertices), .25), size=16) @ vertices
    if any(np.allclose(a, p, atol=1e-12, rtol=0) for a in audit_starts for p in starts):
        raise ValueError("audit start overlaps a production start")
    audit_evaluator = PolicyEvaluator(build_experiment_context(settings, 3.), settings)
    constraint = OptimizationConstraint("eq", lambda u: float(weights @ u - total), gradient=lambda u: weights.copy())
    problem = OptimizationProblem(initial=audit_starts[0], objective=audit_evaluator.objective("cumulative_infections", "first"), bounds=((0., 1.),) * 4, constraints=(constraint,))
    audit = minimize_slsqp_multistart(problem, audit_starts, strict_objective=audit_evaluator.objective("cumulative_infections", "first", strict=True), local_options={"maxiter": 500, "ftol": 1e-11, "eps": 1e-7}, agreement_tolerance=1e-8)
    publish_json(LOG / "search" / f"point_{index:02d}.json", {"index": index, "target_strength": total, "identity": identity, "production": production, "production_starts": [p.tolist() for p in starts], "audit_starts": audit_starts.tolist(), "audit_seed": seed, "audit_solution": audit.solution.tolist(), "audit_best_score": audit.fun, "audit_run_scores": list(audit.run_best_scores), "audit_errors": list(audit.errors), "audit_candidates_adopted": False})
    if any(error is not None for error in (*production["errors"], *audit.errors)):
        raise RuntimeError(f"point {index}: local-search failure retained in its search record")
    scores = np.asarray([*production["run_best_scores"], *audit.run_best_scores], dtype=float)
    rates = np.asarray(production["evaluation"]["screening_rates"])
    value = audit_evaluator.evaluate(rates, strict=True)
    first, post = value.normalized_totals["cumulative_infections"]
    s = 1 - value.cumulative_states[0]
    residual = float(weights @ rates - total)
    gap = float(np.max(abs(scores - first)))
    if len(scores) != 48 or not np.isfinite(scores).all() or gap > 1e-8 or abs(residual) > 1e-10 or not np.isfinite(s).all() or np.any((s < 0) | (s > 1)):
        raise RuntimeError(f"point {index}: strength, physical-state or distinct-start agreement gate failed")
    np.testing.assert_allclose(first, production["normalized_objective"], atol=1e-10, rtol=0)
    payload = {"status": "valid", "error_count": 0, "index": index, "target_strength": total, "achieved_strength": float(weights @ rates), "resource_residual": residual, "screening_rates": rates.tolist(), "susceptible_on_by_age": s.tolist(), "susceptible_on_total": float(s @ context.population_weights), "on_cumulative_infections": float(first), "post_cumulative_infections": float(post), "distinct_successful_starts": 48, "maximum_objective_disagreement": gap, "audit_candidates_adopted": False, "global_optimality_certified": False, "elapsed_seconds": time.monotonic() - started, "process_cpu_seconds": time.process_time() - cpu_started, "identity": identity}
    publish_json(path, payload)
    return record(path)


def main():
    if (OUTPUT / "validation.json").exists():
        raise FileExistsError("preserve the completed ten-strength computation")
    manifest = verify_manifest(MANIFEST)
    gate = read_json(GRID_OUTPUT / "validation.json")
    aggregate = read_json(GRID_OUTPUT / "aggregate.json")
    if gate["status"] != "valid" or gate["error_count"] or gate["manifest_sha256"] != record(MANIFEST)["sha256"] or record(GRID_OUTPUT / "aggregate.json") != gate["aggregate"] or record(GRID_OUTPUT / "feasible.npz") != aggregate["feasible"]:
        raise ValueError("accepted full-space data are required")
    settings = load_settings(ROOT / manifest["base_config"])
    context = build_experiment_context(settings, 3.)
    with np.load(GRID_OUTPUT / "feasible.npz", allow_pickle=False) as arrays:
        strengths = (arrays["indices"].astype(float) / 100) @ context.screening_resource_weights
        final = arrays["post_final"]
    ranges = []
    for cap, count in zip((.01, .02, .05), gate["counts"], strict=True):
        selected = strengths[final <= (1 + cap) * manifest["reference_score"]]
        if len(selected) != count:
            raise ValueError("source tolerance count changed")
        ranges.append({"tolerance": cap, "count": count, "minimum_strength": float(selected.min()), "median_strength": float(np.median(selected)), "maximum_strength": float(selected.max())})
    grid = np.linspace(strengths.min(), strengths.max(), 10)
    identity = {"manifest": record(MANIFEST), "source_feasible": record(GRID_OUTPUT / "feasible.npz"), "module": record(__file__), "optimizer": record(ROOT / "experiments/free_screening_dynamics/optimization.py")}
    publish_json(OUTPUT / "design.json", {"status": "defined", "scope": "union of the existing nested 1%,2%,5% post-loss tolerance sets", "ranges": ranges, "strength_grid": grid.tolist(), "spacing": float(grid[1] - grid[0]), "screening_resource_weights": context.screening_resource_weights.tolist(), "population_weights": context.population_weights.tolist(), "age_labels": manifest["age_labels"], "identity": identity, "workers": 8})
    checked(LOG).mkdir(parents=True, exist_ok=True)
    with checked(LOG / "run_claim.json").open("x", encoding="utf-8") as stream:
        import json
        json.dump({"pid": os.getpid(), "identity": identity}, stream)
    started = time.monotonic()
    results, failures = [], []
    with ProcessPoolExecutor(max_workers=8) as pool:
        pending = {pool.submit(solve_strength, (i, float(q), identity)): i for i, q in enumerate(grid)}
        for future in as_completed(pending):
            index = pending[future]
            try:
                item = future.result()
                results.append(item)
                print({"completed_strength_index": index, "record": item}, flush=True)
            except Exception as error:
                failures.append({"index": index, "error": str(error)})
    if failures:
        publish_json(LOG / "failed_points.json", {"failures": failures, "completed": results})
        raise RuntimeError("one or more strengths failed; preserve evidence and inspect exact points")
    points = [read_json(OUTPUT / "points" / f"point_{i:02d}.json") for i in range(10)]
    if len(points) != 10 or any(p["index"] != i or p["target_strength"] != grid[i] or p["identity"] != identity for i, p in enumerate(points)):
        raise ValueError("ten-strength coverage or identity mismatch")
    if np.any(np.diff([p["susceptible_on_total"] for p in points]) < -1e-8):
        raise ValueError("overall susceptibility is not monotone with additional screening resource")
    path = checked(OUTPUT / "susceptible.csv")
    temporary = checked(path.with_suffix(".csv.part"))
    fields = ["index", "strength", "susceptible_overall_percent", *[f"susceptible_{age}_percent" for age in manifest["age_labels"]], *[f"screening_{group}" for group in context.screening_group_labels]]
    with temporary.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(fields)
        for p in points:
            writer.writerow([p["index"], p["target_strength"], 100 * p["susceptible_on_total"], *[100 * x for x in p["susceptible_on_by_age"]], *p["screening_rates"]])
    publish_temporary(temporary, path)
    publish_json(OUTPUT / "validation.json", {"status": "valid", "error_count": 0, "point_count": 10, "successful_search_starts": 480, "points": [record(OUTPUT / "points" / f"point_{i:02d}.json") for i in range(10)], "csv": record(path), "design": record(OUTPUT / "design.json"), "identity": identity, "maximum_resource_residual": max(abs(p["resource_residual"]) for p in points), "maximum_objective_disagreement": max(p["maximum_objective_disagreement"] for p in points), "overall_monotonicity_passed": True, "compute_calendar_seconds": time.monotonic() - started, "summed_process_cpu_seconds": sum(p["process_cpu_seconds"] for p in points), "global_optimality_certified": False})
    print({"status": "valid", "validation": record(OUTPUT / "validation.json")}, flush=True)


if __name__ == "__main__":
    main()
