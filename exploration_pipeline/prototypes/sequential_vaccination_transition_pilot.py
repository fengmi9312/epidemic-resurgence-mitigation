"""Bounded A/B/C sequential-search diagnosis; never a full-grid optimality claim."""
from __future__ import annotations

import os
for _thread_variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_thread_variable] = "1"

import argparse
from dataclasses import asdict, dataclass
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import re
import time
import uuid

import numpy as np
from scipy.optimize import LinearConstraint, differential_evolution, minimize

from analysis_pipeline.script_tmp import plot_joint_vaccination_transition_partial_preview as partial
from experiments.joint_vaccination_transition.engine import JointEvaluation, policy_vector, screening_candidates, source_context, vaccine_starts
from experiments.joint_vaccination_transition.validation import validate_method

ROOT = partial.ROOT


@dataclass(frozen=True)
class SearchLimits:
    de_repeats: int = 2
    de_population: int = 48
    de_maxiter: int = 128
    local_maxiter: int = 400
    local_eps: float = 1e-7
    local_ftol: float = 1e-12
    de_tol: float = 1e-8
    de_atol: float = 1e-10
    acceptance_scaled_tolerance: float = 1e-6
    distinct_start_tolerance: float = 1e-6


def array_sha256(values):
    return hashlib.sha256(np.asarray(values, dtype="<f8").tobytes()).hexdigest()


def atomic_exclusive_json(path, value):
    path = partial.owned(path, ROOT)
    temporary = path.with_name(path.name + "." + uuid.uuid4().hex + ".tmp")
    try:
        with temporary.open("x", encoding="utf-8") as stream:
            json.dump(value, stream, ensure_ascii=False, indent=2, allow_nan=False)
            stream.write("\n")
            stream.flush()
            os.fsync(stream.fileno())
        if os.name == "nt":
            os.rename(temporary, path)  # Windows rename fails if the target exists.
        else:
            os.link(temporary, path)
    finally:
        if temporary.exists():
            temporary.unlink()


class StrictStageEvaluation(JointEvaluation):
    """Use the unchanged model with strict terminal solves and a fixed stage contract."""
    def __init__(self, context, settings, source, budget, mode, fixed_coverage=None):
        super().__init__(context, settings, source, budget, {})
        if mode not in ("vaccine", "screening"):
            raise ValueError("stage must optimize vaccine alone or screening at a frozen vaccine")
        self.mode = mode
        self.fixed = None if fixed_coverage is None else np.asarray(fixed_coverage, dtype=float).copy()
        if mode == "screening" and (self.fixed is None or not self.feasible(np.r_[self.fixed, np.zeros(4)])):
            raise ValueError("frozen stage vaccine is infeasible")
        self.numerical_failures = []
        self.cache_clears = 0
        self.saved_solver_trace = []
        self.saved_candidate_records = []
        self.saved_audit_trace = []

    def repair(self, policy):
        policy = np.asarray(policy, dtype=float)
        if self.mode == "screening":
            if policy.shape != (12,) or not np.isfinite(policy).all():
                raise ValueError("invalid stage policy")
            return np.r_[self.fixed, np.clip(policy[8:], 0, 1)]
        return super().repair(np.r_[policy[:8], np.zeros(4)])

    def expand(self, variables):
        return np.r_[variables, np.zeros(4)] if self.mode == "vaccine" else np.r_[self.fixed, variables]

    def variables(self, policy):
        return np.asarray(policy[:8] if self.mode == "vaccine" else policy[8:]).copy()

    def evaluate(self, policy, *, strict=False):
        policy = np.asarray(policy, dtype=float)
        if self.mode == "screening" and not np.array_equal(policy[:8], self.fixed):
            raise ValueError("screening stage attempted to alter frozen vaccination")
        if self.mode == "vaccine" and np.any(policy[8:] != 0):
            raise ValueError("vaccine stage attempted to use downstream NPI")
        if len(self.cache) >= 256:
            self.cache.clear()
            self.cache_clears += 1
        try:
            value = super().evaluate(policy, strict=True)
            if not np.isfinite(value[0]):
                raise RuntimeError("strict stage objective is non-finite")
            return value
        except RuntimeError as exc:
            self.numerical_failures.append({"message": str(exc), "policy": policy.tolist()})
            raise

    def objective(self, policy):
        try:
            return self.evaluate(policy, strict=True)[0]
        except RuntimeError:
            return 1000.0


def distinct_policies(ev, policies, tolerance):
    unique = []
    for policy in policies:
        candidate = ev.repair(policy)
        if not any(np.max(np.abs(candidate - prior)) < tolerance for prior in unique):
            unique.append(candidate)
    return unique


def structural_starts(ev, incumbent, neighbors, seed, extras=()):
    starts = [incumbent, *neighbors, *extras]
    if ev.mode == "vaccine":
        starts.extend(np.r_[coverage, np.zeros(4)] for coverage in vaccine_starts(ev, np.random.default_rng(seed)))
    else:
        starts.append(np.r_[ev.fixed, ev.source["buffer_policy4"]])
        screening_candidates(ev, ev.fixed, np.asarray(incumbent)[8:])
        starts.extend(policy for _, policy, _ in ev.candidates)
        ev.candidates.clear()
    return starts


def local_attempt(ev, initial, limits, phase):
    upper = ev.upper[:8] if ev.mode == "vaccine" else np.ones(4)
    constraints = {"type": "ineq", "fun": lambda x: ev.budget - ev.population_weights @ x, "jac": lambda x: -ev.population_weights} if ev.mode == "vaccine" else ()
    result = minimize(lambda x: ev.objective(ev.expand(x)), ev.variables(initial), method="SLSQP", bounds=list(zip(np.zeros_like(upper), upper)), constraints=constraints,
                      options={"maxiter": limits.local_maxiter, "ftol": limits.local_ftol, "eps": limits.local_eps})
    policy = ev.expand(result.x)
    feasible = ev.feasible(policy)
    score = ev.objective(policy) if feasible else None
    trace = {"phase": phase, "start_policy": np.asarray(initial).tolist(), "end_policy": policy.tolist(), "success": bool(result.success), "status": int(result.status),
             "iterations": int(result.nit), "nfev": int(result.nfev), "message": str(result.message), "candidate_feasible": feasible, "strict_scaled_score": score}
    return policy if feasible and score is not None and score < 1000 else None, score, trace


def search_stage(ev, incumbent, starts, neighbors, seed, limits):
    wall, cpu = time.perf_counter(), time.process_time()
    incumbent = np.asarray(incumbent, dtype=float).copy()
    if not ev.feasible(incumbent):
        raise ValueError("strict incumbent is infeasible")
    initial_score = ev.evaluate(incumbent, strict=True)[0]
    best_policy, best_score = incumbent.copy(), initial_score
    candidates, traces, repeat_scores = [], [], []
    ev.saved_candidate_records, ev.saved_solver_trace = candidates, traces
    unique = distinct_policies(ev, [incumbent, *starts], limits.distinct_start_tolerance)

    def consider(policy, label):
        nonlocal best_policy, best_score
        score = ev.objective(policy)
        candidates.append({"method": label, "policy": np.asarray(policy).tolist(), "strict_scaled_score": score})
        if score < best_score:
            best_policy, best_score = np.asarray(policy).copy(), score
        return score

    if ev.mode == "vaccine" and ev.budget == 0:
        unique = [incumbent]
        consider(incumbent, "unique_zero_budget_vaccine")
        search_attempted = 0
    else:
        for policy in unique:
            consider(policy, "direct_start")
        for policy in unique:
            endpoint, _, trace = local_attempt(ev, policy, limits, "search")
            traces.append(trace)
            if endpoint is not None:
                consider(endpoint, "search_local_endpoint")
        search_attempted = len(traces)
        de_seed_candidates = list(candidates)
        for repeat in range(limits.de_repeats):
            repeat_seed = seed + (repeat + 1) * 104729
            rng = np.random.default_rng(repeat_seed)
            ranked = sorted(de_seed_candidates, key=lambda item: item["strict_scaled_score"])
            pool = [ev.variables(np.asarray(item["policy"])) for item in ranked[:min(24, limits.de_population // 2)]]
            upper = ev.upper[:8] if ev.mode == "vaccine" else np.ones(4)
            while len(pool) < limits.de_population:
                policy = ev.repair(ev.expand(rng.random(len(upper)) * upper))
                if ev.mode == "vaccine":
                    policy[:8] *= 1 - 1e-12
                pool.append(ev.variables(policy))
            if ev.mode == "vaccine":
                pool = [value * (1 - 1e-12) for value in pool]
            constraint = LinearConstraint(ev.population_weights[None, :], -np.inf, ev.budget) if ev.mode == "vaccine" else ()
            result = differential_evolution(lambda x: ev.objective(ev.expand(x)), list(zip(np.zeros_like(upper), upper)), constraints=constraint, init=np.asarray(pool),
                                            maxiter=limits.de_maxiter, tol=limits.de_tol, atol=limits.de_atol, polish=False, seed=repeat_seed, workers=1)
            policy = ev.expand(result.x)
            feasible = ev.feasible(policy)
            score = consider(policy, "DE_endpoint") if feasible else None
            traces.append({"phase": "DE", "repeat": repeat, "seed": repeat_seed, "success": bool(result.success), "iterations": int(result.nit), "nfev": int(result.nfev),
                           "message": str(result.message), "candidate_feasible": feasible, "end_policy": policy.tolist(), "strict_scaled_score": score})
            if feasible:
                endpoint, polished, trace = local_attempt(ev, policy, limits, "DE_polish")
                traces.append(trace)
                if endpoint is not None:
                    consider(endpoint, "DE_polished_endpoint")
                    score = min(score, polished)
            repeat_scores.append(score)
    final_policy, final_score = best_policy.copy(), best_score
    audit_starts = distinct_policies(ev, [final_policy, incumbent, *neighbors, *(item["policy"] for item in candidates)], limits.distinct_start_tolerance)
    audit_candidates, audit_trace = [], []
    ev.saved_audit_trace = audit_trace
    if not (ev.mode == "vaccine" and ev.budget == 0):
        for policy in audit_starts:
            direct = ev.objective(policy)
            audit_candidates.append(direct)
            endpoint, score, trace = local_attempt(ev, policy, limits, "independent_local_audit")
            audit_trace.append(trace)
            if endpoint is not None:
                audit_candidates.append(score)
    audit_best = min([final_score, *audit_candidates])
    gap = max(0.0, final_score - audit_best)
    expected = 0 if ev.mode == "vaccine" and ev.budget == 0 else len(audit_starts)
    valid_repeats = [score for score in repeat_scores if score is not None and score < 1000]
    spread = max(valid_repeats) - min(valid_repeats) if valid_repeats else 0.0
    policy_record = ev.record((final_score, final_policy, "sequential_pilot_" + ev.mode))
    failures = list(ev.numerical_failures)
    errors = []
    if failures:
        errors.append("numerical_evaluation_failures")
    if expected != len(audit_trace) or search_attempted != (0 if ev.mode == "vaccine" and ev.budget == 0 else len(unique)):
        errors.append("distinct_start_coverage_mismatch")
    if gap > limits.acceptance_scaled_tolerance:
        errors.append("independent_local_audit_gap_exceeds_hard_gate")
    if final_score > initial_score:
        errors.append("strict_incumbent_retention_failed")
    if any(score is None or score >= 1000 for score in repeat_scores):
        errors.append("DE_repeat_has_no_valid_feasible_result")
    warnings = ["finite_search_does_not_certify_global_optimality"]
    if any(not trace["success"] for trace in [*traces, *audit_trace]):
        warnings.append("one_or_more_optimizers_did_not_report_success")
    if spread > limits.acceptance_scaled_tolerance:
        warnings.append("independent_DE_repeat_disagreement")
    if gap > 0:
        warnings.append("independent_local_audit_found_remaining_improvement")
    return {"status": "failed" if errors else "valid_with_warnings", "error_count": len(errors), "errors": errors, "warnings": warnings,
            "mode": ev.mode, "policy": policy_record, "initial_strict_scaled_score": initial_score, "final_strict_scaled_score": final_score,
            "scaled_improvement": initial_score - final_score, "exact_tie_policy": "retain_first_incumbent", "seed_candidate_count": len(unique),
            "search_starts_expected": 0 if ev.mode == "vaccine" and ev.budget == 0 else len(unique), "search_starts_attempted": search_attempted,
            "zero_budget_unique_vaccine": ev.mode == "vaccine" and ev.budget == 0, "candidates": candidates, "solver_trace": traces,
            "DE_repeat_scaled_scores": repeat_scores, "DE_repeat_spread": spread, "numerical_evaluation_failure_count": len(failures), "numerical_failures": failures,
            "independent_audit": {"expected_distinct_starts": expected, "attempted_distinct_starts": len(audit_trace), "best_strict_scaled_score": audit_best, "scaled_gap": gap,
                                  "trace": audit_trace, "candidate_adopted": False},
            "fixed_coverage_sha256": array_sha256(ev.fixed) if ev.fixed is not None else None,
            "evaluations": ev.calls, "cache_clears": ev.cache_clears, "wall_seconds": time.perf_counter() - wall, "cpu_seconds": time.process_time() - cpu,
            "global_optimality_certified": False, "secondary_selection_applied": False}


class StageExecutionError(RuntimeError):
    def __init__(self, diagnostic):
        super().__init__(diagnostic["message"])
        self.diagnostic = diagnostic


def solve_stage(context, settings, source, cell, neighbors, stage, seed, limits, fixed=None, extra_policies=()):
    wall, cpu = time.perf_counter(), time.process_time()
    mode = "vaccine" if stage == "B" else "screening"
    ev = StrictStageEvaluation(context, settings, source, cell["vaccine_budget"], mode, fixed)
    method = "vaccine_only" if stage == "B" else "sequential"
    incumbent = policy_vector(cell[method]) if stage == "B" else ev.repair(policy_vector(cell[method]))
    adjacent = [ev.repair(policy_vector(other[method])) for other in neighbors]
    result = None
    try:
        starts = structural_starts(ev, incumbent, adjacent, seed, extra_policies)
        result = search_stage(ev, incumbent, starts, adjacent, seed, limits)
        result["stage"] = stage
        result["source_coordinates"] = {"initial_index": source["total_index"], "budget_index": cell["budget_index"]}
        result["strict_policy_validation"] = validate_method(context, settings, source, cell["vaccine_budget"], result["policy"])
        if fixed is not None and array_sha256(result["policy"]["coverage8"]) != array_sha256(fixed):
            raise ValueError("recorded stage policy changed frozen vaccination bytes")
        result["optimizer_and_audit_wall_seconds"] = result["wall_seconds"]
        result["wall_seconds"], result["cpu_seconds"] = time.perf_counter() - wall, time.process_time() - cpu
        return result
    except Exception as exc:
        diagnostic = {"stage": stage, "status": "failed", "exception_type": type(exc).__name__, "message": str(exc), "partial_result": result,
                      "numerical_failures": ev.numerical_failures, "solver_trace": ev.saved_solver_trace, "audit_trace": ev.saved_audit_trace, "candidates": ev.saved_candidate_records,
                      "evaluations": ev.calls, "wall_seconds": time.perf_counter() - wall, "cpu_seconds": time.process_time() - cpu,
                      "fixed_coverage_sha256": array_sha256(fixed) if fixed is not None else None}
        raise StageExecutionError(diagnostic) from exc
    finally:
        ev.cache.clear()


def parse_cases(text):
    values = []
    for item in text.split(","):
        match = re.fullmatch(r"I?(\d+):B?(\d+)", item.strip(), flags=re.IGNORECASE)
        if not match:
            raise ValueError("cases must look like I74:B25,I75:B25")
        values.append(tuple(map(int, match.groups())))
    if not 1 <= len(values) <= 20 or len(values) != len(set(values)) or any(not 0 <= value <= 100 for pair in values for value in pair):
        raise ValueError("pilot requires 1-20 distinct in-grid cases")
    return values


def run(snapshot_path, chunk_index, cases, output, seed, limits):
    snapshot, data, _, inventory, manifest, binding, sources = partial.verify_snapshot(snapshot_path)
    snapshot_path = partial.owned(snapshot_path, ROOT / "logs")
    source_pins = {snapshot_path: partial.plot.sha256(snapshot_path)}
    for record in manifest["scientific_code_records"]:
        path = partial.owned(ROOT / record["path"], ROOT)
        if partial.plot.sha256(path) != record["sha256"]:
            raise ValueError("frozen scientific source changed: " + record["path"])
        source_pins[path] = record["sha256"]
    chunk = next((chunk for chunk in snapshot["selected_chunks"] if chunk["chunk_index"] == chunk_index), None)
    if chunk is None:
        raise ValueError("requested chunk is not in the immutable successful p1 snapshot")
    partial.chunk_frame(chunk, data, inventory, manifest, binding, sources)
    row_sources = {source["total_index"]: source for source in sources if source["chunk_index"] == chunk_index}
    needed_rows = {i for center, _ in cases for i in (center - 1, center, center + 1) if 0 <= i <= 100}
    rows = {i: partial.read(data / f"rows/chunk_{chunk_index:02d}/{row_sources[i]['row_id']}.json.gz") for i in needed_rows}
    output = partial.owned(output, ROOT / "exploration_pipeline/outputs")
    output.mkdir(parents=True, exist_ok=False)
    header = {"study": "sequential_vaccination_transition_pilot", "created_at_utc": datetime.now(timezone.utc).isoformat(), "snapshot": snapshot_path.relative_to(ROOT).as_posix(),
              "snapshot_sha256": source_pins[snapshot_path], "scientific_manifest_sha256": partial.MANIFEST, "binding": binding, "chunk": chunk,
              "cases": cases, "seed": seed, "search_limits": asdict(limits), "workers": 1, "blas_threads": 1, "full_scientific_acceptance": False,
              "stage_contract": "A fixes old vaccination and improves NPI; B optimizes vaccination with zero NPI only; B is written and frozen before C optimizes NPI. Downstream C never selects B vaccination; new sequential burden need not beat the old sequential burden.",
              "source_sha256": {path.relative_to(ROOT).as_posix(): digest for path, digest in source_pins.items()},
              "snapshot_file_sha256": inventory, "prototype_sha256": partial.plot.sha256(Path(__file__))}
    atomic_exclusive_json(output / "run_manifest.json", header)
    settings, context = source_context(chunk["profile"], chunk["r0"])
    summaries = []
    for initial, budget in cases:
        source, cell = row_sources[initial], rows[initial]["cells"][budget]
        adjacent = [rows[i]["cells"][j] for i, j in ((initial - 1, budget), (initial + 1, budget), (initial, budget - 1), (initial, budget + 1)) if 0 <= i <= 100 and 0 <= j <= 100]
        owner = partial.owned(output / f"I{initial:03d}_B{budget:03d}", output)
        owner.mkdir(exist_ok=False)
        case_seed = seed + chunk_index * 1000000 + initial * 1000 + budget
        try:
            a = solve_stage(context, settings, source, cell, adjacent, "A", case_seed, limits, np.asarray(cell["vaccine_only"]["coverage8"]))
            atomic_exclusive_json(owner / "stage_A.json", a)
            b = solve_stage(context, settings, source, cell, adjacent, "B", case_seed + 100000003, limits)
            b["freeze_before_stage_C"] = True
            b["frozen_coverage_sha256"] = array_sha256(b["policy"]["coverage8"])
            atomic_exclusive_json(owner / "stage_B.json", b)
            frozen_record_sha = partial.plot.sha256(owner / "stage_B.json")
            c = None
            if b["error_count"] == 0:
                fixed = np.asarray(b["policy"]["coverage8"])
                c = solve_stage(context, settings, source, cell, adjacent, "C", case_seed + 200000033, limits, fixed, [policy_vector(a["policy"])] if a["error_count"] == 0 else [])
                c["stage_B_record_sha256"] = frozen_record_sha
                if partial.plot.sha256(owner / "stage_B.json") != frozen_record_sha or array_sha256(c["policy"]["coverage8"]) != b["frozen_coverage_sha256"]:
                    raise ValueError("stage C violated frozen stage B")
                atomic_exclusive_json(owner / "stage_C.json", c)
            summary = {"initial_index": initial, "budget_index": budget, "status": "valid_with_warnings" if all(stage is not None and stage["error_count"] == 0 for stage in (a, b, c)) else "failed",
                       "stage_status": {"A": a["status"], "B": b["status"], "C": c["status"] if c else "not_run_stage_B_failed"},
                       "old_sequential_burden": cell["sequential"]["objective_per_capita"], "old_vaccine_only_burden": cell["vaccine_only"]["objective_per_capita"],
                       "A_burden": a["policy"]["objective_per_capita"], "B_vaccine_only_burden": b["policy"]["objective_per_capita"],
                       "C_burden": c["policy"]["objective_per_capita"] if c else None, "stage_B_record_sha256": frozen_record_sha, "full_scientific_acceptance": False}
            atomic_exclusive_json(owner / "cell_result.json", summary)
        except Exception as exc:
            summary = {"initial_index": initial, "budget_index": budget, "status": "failed", "exception_type": type(exc).__name__, "message": str(exc), "full_scientific_acceptance": False}
            if isinstance(exc, StageExecutionError):
                summary["stage_failure"] = exc.diagnostic
            atomic_exclusive_json(owner / "failure_diagnostic.json", summary)
        summaries.append(summary)
        print(json.dumps(summary, ensure_ascii=False), flush=True)
    unchanged = all(partial.plot.sha256(path) == digest for path, digest in source_pins.items()) and all(partial.plot.sha256(partial.owned(data / path, data)) == digest for path, digest in inventory.items())
    result = {"status": "valid_with_warnings" if unchanged and all(item["status"] == "valid_with_warnings" for item in summaries) else "failed", "cases": summaries,
              "source_data_and_frozen_code_unchanged": unchanged, "full_scientific_acceptance": False, "global_optimality_certified": False}
    atomic_exclusive_json(output / "pilot_result.json", result)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--snapshot", type=Path, required=True)
    parser.add_argument("--chunk-index", type=int, required=True)
    parser.add_argument("--cases", required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--seed", type=int, required=True)
    parser.add_argument("--de-repeats", type=int, default=2)
    parser.add_argument("--de-population", type=int, default=48)
    parser.add_argument("--de-maxiter", type=int, default=128)
    parser.add_argument("--local-maxiter", type=int, default=400)
    args = parser.parse_args()
    if not 1 <= args.de_repeats <= 8 or not 8 <= args.de_population <= 256 or not 1 <= args.de_maxiter <= 1024 or not 1 <= args.local_maxiter <= 2000 or not 0 <= args.seed < 2**31 - 300000000:
        parser.error("pilot search limits or seed are outside the explicit bounded ranges")
    limits = SearchLimits(de_repeats=args.de_repeats, de_population=args.de_population, de_maxiter=args.de_maxiter, local_maxiter=args.local_maxiter)
    result = run(args.snapshot, args.chunk_index, parse_cases(args.cases), args.output, args.seed, limits)
    raise SystemExit(0 if result["status"] == "valid_with_warnings" else 1)


if __name__ == "__main__":
    main()
