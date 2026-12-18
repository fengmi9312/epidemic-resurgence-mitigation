"""One exact-strength on-intervention reference for the accepted full-space scan."""
from __future__ import annotations

import os
for _name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_name] = "1"

from dataclasses import replace
import time

import numpy as np

from experiments.free_screening_dynamics.configuration import load_settings
from experiments.free_screening_dynamics.model import PolicyEvaluator, build_experiment_context
from experiments.free_screening_dynamics.optimization import optimize_matched_first
from experiments.screening_boundary_grid.full_space import ROOT, MANIFEST, checked, publish_json, record, verify_manifest
from src.optimizers import OptimizationConstraint, OptimizationProblem, fixed_total_screening_starts, minimize_slsqp_multistart

OUTPUT = ROOT / "outputs/screening_boundary_grid/v6_r0_3_matched_on_reference_v1"
LOG = ROOT / "logs/screening_boundary_grid/v6_r0_3_matched_on_reference_v1"


def main():
    if (OUTPUT / "validation.json").exists():
        raise FileExistsError("preserve the completed matched-strength reference")
    manifest = verify_manifest(MANIFEST)
    settings = load_settings(ROOT / manifest["base_config"])
    settings = replace(settings, search=replace(settings.search, slsqp_start_count=32, slsqp_max_iterations=500))
    context = build_experiment_context(settings, manifest["r0"])
    weights = context.screening_resource_weights
    reference_rates = np.asarray(manifest["reference_rates"])
    total = float(weights @ reference_rates)
    evaluator = PolicyEvaluator(context, settings)
    original = evaluator.evaluate(reference_rates, strict=True)
    np.testing.assert_allclose(1 - original.cumulative_states[0], manifest["reference_s_on"], atol=1e-10, rtol=0)
    np.testing.assert_allclose(original.normalized_totals["cumulative_infections"][1], manifest["reference_score"], atol=1e-10, rtol=0)
    started, cpu_started = time.monotonic(), time.process_time()
    production = optimize_matched_first(context, evaluator, settings, "cumulative_infections", total, reference_rates)
    starts = fixed_total_screening_starts(weights, total, initial=reference_rates, max_starts=32)
    vertices = np.asarray([p for p in starts if np.count_nonzero(np.minimum(abs(p), abs(p - 1)) < 1e-12) >= 3])
    if len(vertices) < 4:
        raise ValueError("fixed-strength feasible polytope vertices are incomplete")
    rng = np.random.default_rng(20261110)
    audit_starts = rng.dirichlet(np.full(len(vertices), .25), size=16) @ vertices
    if any(np.allclose(a, p, atol=1e-12, rtol=0) for a in audit_starts for p in starts):
        raise ValueError("audit starts must be independent of production starts")
    audit_evaluator = PolicyEvaluator(build_experiment_context(settings, manifest["r0"]), settings)
    constraint = OptimizationConstraint("eq", lambda u: float(weights @ u - total), gradient=lambda u: weights.copy())
    problem = OptimizationProblem(initial=audit_starts[0], objective=audit_evaluator.objective("cumulative_infections", "first"), bounds=((0., 1.),) * 4, constraints=(constraint,))
    audit = minimize_slsqp_multistart(problem, audit_starts, strict_objective=audit_evaluator.objective("cumulative_infections", "first", strict=True), local_options={"maxiter": 500, "ftol": 1e-11, "eps": 1e-7}, agreement_tolerance=1e-8)
    diagnostic = {"target_screening_total": total, "production": production, "production_starts": [p.tolist() for p in starts], "audit_starts": audit_starts.tolist(), "audit_seed": 20261110, "audit_best_rates": audit.solution.tolist(), "audit_best_objective": audit.fun, "audit_run_scores": list(audit.run_best_scores), "audit_errors": list(audit.errors), "audit_candidates_adopted": False}
    publish_json(LOG / "search.json", diagnostic)
    if any(error is not None for error in (*production["errors"], *audit.errors)):
        raise RuntimeError("a local-search failure was retained; inspect the search record")
    scores = np.asarray([*production["run_best_scores"], *audit.run_best_scores], dtype=float)
    if len(scores) != 48 or not np.isfinite(scores).all() or np.max(abs(scores - production["normalized_objective"])) > 1e-8:
        raise RuntimeError("distinct-start on-intervention objectives disagree")
    rates = np.asarray(production["evaluation"]["screening_rates"])
    value = audit_evaluator.evaluate(rates, strict=True)
    first, post = value.normalized_totals["cumulative_infections"]
    susceptible = 1 - value.cumulative_states[0]
    residual = float(weights @ rates - total)
    if abs(residual) > 1e-10 or not np.isfinite(susceptible).all() or np.any((susceptible < 0) | (susceptible > 1)) or first > original.normalized_totals["cumulative_infections"][0] + 1e-10:
        raise RuntimeError("matched-strength reference failed strict feasibility/replay")
    np.testing.assert_allclose(first, production["normalized_objective"], atol=1e-10, rtol=0)
    identity = {"manifest": record(MANIFEST), "new_source": record(__file__), "optimizer_source": record(ROOT / "experiments/free_screening_dynamics/optimization.py")}
    payload = {"status": "valid", "r0": manifest["r0"], "optimized_phase": "on_intervention", "objective": "cumulative_infections", "target_screening_total": total, "screening_resource_weights": weights.tolist(), "screening_rates": rates.tolist(), "resource_residual": residual, "susceptible_on_by_age": susceptible.tolist(), "susceptible_on_total": float(susceptible @ context.population_weights), "on_cumulative_infections": float(first), "post_cumulative_infections": float(post), "reference_post_rates": reference_rates.tolist(), "reference_post_susceptible_by_age": manifest["reference_s_on"], "identity": identity, "finite_search_global_optimality_certified": False}
    publish_json(OUTPUT / "policy.json", payload)
    publish_json(OUTPUT / "validation.json", {"status": "valid", "error_count": 0, "policy": record(OUTPUT / "policy.json"), "search": record(LOG / "search.json"), "identity": identity, "distinct_successful_starts": 48, "maximum_objective_disagreement": float(np.max(abs(scores - first))), "resource_residual": residual, "audit_candidates_adopted": False, "strict_replay_passed": True, "elapsed_seconds": time.monotonic() - started, "process_cpu_seconds": time.process_time() - cpu_started})
    print({"policy": record(OUTPUT / "policy.json"), "total": total, "susceptible_percent": 100 * payload["susceptible_on_total"], "post_cumulative_infections": post}, flush=True)


if __name__ == "__main__":
    main()
