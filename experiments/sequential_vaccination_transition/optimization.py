"""Strict vaccination-first search and separately executed NPI audits.

This numerical module performs no file or scheduler operations. Stage B never
uses an NPI objective; stage C receives an already frozen target vaccination.
Finite searches and bounded audits do not certify global optimality.
"""
from __future__ import annotations

from dataclasses import asdict, dataclass
import hashlib
import json
import time

import numpy as np
from scipy.optimize import LinearConstraint, differential_evolution, minimize

from experiments.joint_vaccination_transition.engine import JointEvaluation, joint_terminal, policy_vector, screening_candidates, vaccine_starts
from experiments.joint_vaccination_transition.validation import validate_method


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

    def __post_init__(self):
        if self.de_repeats != 2 or any(type(x) is not int or x < 1 for x in (self.de_population, self.de_maxiter, self.local_maxiter)) or self.de_population < 5:
            raise ValueError("require two DE repeats, population >=5, and positive integer iteration limits")
        values = (self.local_eps, self.local_ftol, self.de_tol, self.de_atol, self.acceptance_scaled_tolerance, self.distinct_start_tolerance)
        if not all(np.isfinite(x) and x > 0 for x in values) or self.acceptance_scaled_tolerance > 1e-6 or self.distinct_start_tolerance > 1e-6:
            raise ValueError("invalid tolerances or a weakened hard gate")


def array_sha256(values):
    return hashlib.sha256(np.asarray(values, dtype="<f8").tobytes()).hexdigest()


def _clock():
    return time.perf_counter(), time.process_time()


def _elapsed(start):
    return {"wall_seconds": time.perf_counter() - start[0], "cpu_seconds": time.process_time() - start[1]}


class StageExecutionError(RuntimeError):
    """An exceptional failure with all candidates/traces accumulated so far."""
    def __init__(self, diagnostic):
        super().__init__(diagnostic["message"])
        self.diagnostic = diagnostic


class StrictStageEvaluation(JointEvaluation):
    def __init__(self, context, settings, source, budget, stage, fixed=None):
        if stage not in ("B", "C") or not np.isfinite(budget) or not 0 <= budget <= 1:
            raise ValueError("stage must be B or C and vaccine budget must lie in [0,1]")
        super().__init__(context, settings, source, budget, {})
        self.stage = stage
        self.fixed = None if fixed is None else np.asarray(fixed, dtype=float).copy()
        if stage == "B" and fixed is not None:
            raise ValueError("B cannot receive downstream fixed vaccination")
        if stage == "C" and (self.fixed is None or self.fixed.shape != (8,) or not self.feasible(np.r_[self.fixed, np.zeros(4)])):
            raise ValueError("C requires feasible frozen target vaccination")
        self.numerical_failures, self.cache_clears = [], 0

    def check_stage(self, policy):
        policy = np.asarray(policy, dtype=float)
        if policy.shape != (12,) or not np.isfinite(policy).all():
            raise ValueError("policy must contain twelve finite values")
        if self.stage == "B" and np.any(policy[8:] != 0):
            raise ValueError("B attempted to use downstream NPI")
        if self.stage == "C" and array_sha256(policy[:8]) != array_sha256(self.fixed):
            raise ValueError("C attempted to alter frozen vaccination bytes")
        return policy

    def repair(self, policy):
        policy = np.asarray(policy, dtype=float)
        if policy.shape != (12,) or not np.isfinite(policy).all():
            raise ValueError("policy must contain twelve finite values")
        if self.stage == "C":
            return np.r_[self.fixed, np.clip(policy[8:], 0, 1)]
        return super().repair(np.r_[policy[:8], np.zeros(4)])

    def variables(self, policy):
        return np.asarray(policy[:8] if self.stage == "B" else policy[8:], dtype=float).copy()

    def expand(self, variables):
        return np.r_[variables, np.zeros(4)] if self.stage == "B" else np.r_[self.fixed, variables]

    def evaluate(self, policy, *, strict=False):
        policy = self.check_stage(policy)
        key = policy.tobytes()
        if key not in self.cache:
            if len(self.cache) >= 256:
                self.cache.clear()
                self.cache_clears += 1
            self.calls += 1
            try:
                # Do not call the inherited clipping evaluator: C vaccination
                # must remain exactly fixed even at a roundoff boundary.
                second, third, protected = joint_terminal(self.context, self.settings, self.first, policy[:8], policy[8:], strict=True)
                score = float(self.objective_weights @ third) / self.score_scale
                if not np.isfinite(score) or any(not np.isfinite(v).all() for v in (second, third, protected)):
                    raise RuntimeError("strict terminal result is non-finite")
                self.cache[key] = score, second, third, protected
            except (RuntimeError, ValueError, ArithmeticError) as exc:
                self.numerical_failures.append({"message": str(exc), "policy": policy.tolist()})
                raise
        return self.cache[key]

    def objective(self, policy):
        before = len(self.numerical_failures)
        try:
            return self.evaluate(policy, strict=True)[0]
        except (RuntimeError, ValueError, ArithmeticError):
            if len(self.numerical_failures) == before:
                raise  # A stage-contract violation is not a numerical penalty.
            return 1000.0


def distinct_policies(ev, policies, tolerance):
    unique = []
    for policy in policies:
        candidate = ev.repair(policy)
        if not any(np.max(np.abs(candidate - prior)) < tolerance for prior in unique):
            unique.append(candidate)
    return unique


def _ranked_DE_seed_variables(ev, candidates, limits):
    ranked = sorted(candidates, key=lambda item: item["strict_scaled_score"])
    unique = distinct_policies(ev, [item["policy"] for item in ranked], limits.distinct_start_tolerance)
    return [ev.variables(policy) for policy in unique[:min(24, limits.de_population // 2)]]


def _baseline(ev, cell):
    if type(cell["budget_index"]) is not int or not 0 <= cell["budget_index"] <= 100 or abs(cell["vaccine_budget"] - cell["budget_index"] / 100) > 1e-12:
        raise ValueError("budget coordinate differs from its vaccine budget")
    return ev.repair(policy_vector(cell["vaccine_only" if ev.stage == "B" else "sequential"]))


def _structural_starts(ev, incumbent, neighbors, seed):
    starts = [incumbent, *neighbors]
    if ev.stage == "B":
        starts.extend(np.r_[v, np.zeros(4)] for v in vaccine_starts(ev, np.random.default_rng(seed)))
    else:
        starts.append(np.r_[ev.fixed, ev.source["buffer_policy4"]])
        screening_candidates(ev, ev.fixed, incumbent[8:])
        starts.extend(p for _, p, _ in ev.candidates)
    return starts


def _local_attempt(ev, initial, limits, phase):
    upper = ev.upper[:8] if ev.stage == "B" else np.ones(4)
    constraints = {"type": "ineq", "fun": lambda x: ev.budget - ev.population_weights @ x, "jac": lambda x: -ev.population_weights} if ev.stage == "B" else ()
    result = minimize(lambda x: ev.objective(ev.expand(x)), ev.variables(initial), method="SLSQP", bounds=list(zip(np.zeros_like(upper), upper)), constraints=constraints,
                      options={"maxiter": limits.local_maxiter, "ftol": limits.local_ftol, "eps": limits.local_eps})
    raw = ev.expand(result.x)
    if not np.isfinite(raw).all():
        ev.numerical_failures.append({"message": "local optimizer returned non-finite policy", "policy": [float(x) if np.isfinite(x) else None for x in raw]})
        raise RuntimeError("local optimizer returned non-finite policy")
    feasible = ev.feasible(raw)
    policy = ev.repair(raw) if feasible else None
    score = ev.objective(policy) if policy is not None else None
    trace = {"phase": phase, "start_policy": np.asarray(initial).tolist(), "raw_end_policy": raw.tolist(), "end_policy": None if policy is None else policy.tolist(),
             "success": bool(result.success), "status": int(result.status), "iterations": int(result.nit), "nfev": int(result.nfev), "message": str(result.message),
             "candidate_feasible": feasible, "strict_scaled_score": score}
    return policy if score is not None and score < 1000 else None, score, trace


def _identity(source, cell, stage, fixed):
    return {"stage": stage, "source_coordinates": {"row_id": source["row_id"], "chunk_index": source["chunk_index"], "initial_index": source["total_index"], "budget_index": cell["budget_index"]},
            "source_sha256": hashlib.sha256(json.dumps(source, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()).hexdigest(),
            "vaccine_budget": float(cell["vaccine_budget"]), "fixed_coverage_sha256": array_sha256(fixed) if fixed is not None else None}


def _warnings(traces, spread=0.0, tolerance=1e-6):
    warnings = ["finite_search_does_not_certify_global_optimality"]
    if any(not item["success"] for item in traces):
        warnings.append("one_or_more_optimizers_did_not_report_success")
    if any(not item["candidate_feasible"] for item in traces):
        warnings.append("one_or_more_optimizer_endpoints_were_infeasible")
    if spread > tolerance:
        warnings.append("independent_DE_repeat_disagreement")
    return warnings


def solve_stage(context, settings, source, cell, neighbor_policies, stage, seed, limits, fixed=None):
    """Search B or C only. Independent acceptance requires audit_stage later."""
    started = _clock()
    candidates, traces, repeats, timings = [], [], [], {}
    ev = None
    try:
        ev = StrictStageEvaluation(context, settings, source, cell["vaccine_budget"], stage, fixed)
        if len(neighbor_policies) > 4:
            raise ValueError("at most four orthogonal neighbor policies are allowed")
        incumbent = _baseline(ev, cell)
        initial = ev.evaluate(incumbent, strict=True)[0]
        best_policy, best_score = incumbent.copy(), initial
        timings["setup_and_baseline_replay"] = _elapsed(started)

        def consider(policy, method):
            nonlocal best_policy, best_score
            ev.check_stage(policy)
            if not ev.feasible(policy):
                raise ValueError("attempted to retain infeasible stage candidate")
            score = ev.objective(policy)
            candidates.append({"method": method, "policy": np.asarray(policy).tolist(), "strict_scaled_score": score})
            if score < best_score:
                best_policy, best_score = np.asarray(policy).copy(), score
            return score

        phase = _clock()
        starts = distinct_policies(ev, _structural_starts(ev, incumbent, neighbor_policies, seed), limits.distinct_start_tolerance)
        for _, policy, label in ev.candidates:
            consider(policy, label)
        ev.candidates.clear()
        timings["structural_starts"] = _elapsed(phase)
        phase = _clock()
        for policy in starts:
            consider(policy, "direct_start")
        for policy in starts:
            endpoint, _, trace = _local_attempt(ev, policy, limits, "search")
            traces.append(trace)
            if endpoint is not None:
                consider(endpoint, "search_local_endpoint")
        timings["local_search"] = _elapsed(phase)
        phase = _clock()
        seed_candidates = list(candidates)  # Neither DE repeat can seed the other.
        upper = ev.upper[:8] if stage == "B" else np.ones(4)
        for repeat in range(limits.de_repeats):
            repeat_seed = int(seed + (repeat + 1) * 104729)
            rng = np.random.default_rng(repeat_seed)
            pool = _ranked_DE_seed_variables(ev, seed_candidates, limits)
            while len(pool) < limits.de_population:
                pool.append(ev.variables(ev.repair(ev.expand(rng.random(len(upper)) * upper))))
            if stage == "B":
                pool = [value * (1 - 1e-12) for value in pool]
            constraint = LinearConstraint(ev.population_weights[None, :], -np.inf, ev.budget) if stage == "B" else ()
            result = differential_evolution(lambda x: ev.objective(ev.expand(x)), list(zip(np.zeros_like(upper), upper)), constraints=constraint, init=np.asarray(pool),
                                            maxiter=limits.de_maxiter, tol=limits.de_tol, atol=limits.de_atol, polish=False, seed=repeat_seed, workers=1)
            raw = ev.expand(result.x)
            if not np.isfinite(raw).all():
                ev.numerical_failures.append({"message": "DE returned non-finite policy", "policy": [float(x) if np.isfinite(x) else None for x in raw]})
                raise RuntimeError("DE returned non-finite policy")
            feasible = ev.feasible(raw)
            policy = ev.repair(raw) if feasible else None
            score = consider(policy, "DE_endpoint") if policy is not None else None
            trace = {"phase": "DE", "repeat": repeat, "seed": repeat_seed, "success": bool(result.success), "iterations": int(result.nit), "nfev": int(result.nfev),
                     "message": str(result.message), "candidate_feasible": feasible, "raw_end_policy": raw.tolist(), "end_policy": None if policy is None else policy.tolist(), "strict_scaled_score": score}
            traces.append(trace)
            entry = {"repeat": repeat, "seed": repeat_seed, "endpoint_policy": None if policy is None else policy.tolist(), "endpoint_scaled_score": score,
                     "audit_endpoint_policy": None if policy is None else policy.tolist(), "best_scaled_score": score, "polished_policy": None, "initial_population": np.asarray(pool).tolist()}
            repeats.append(entry)
            if policy is not None:
                endpoint, polished, trace = _local_attempt(ev, policy, limits, "DE_polish")
                traces.append(trace)
                if endpoint is not None:
                    consider(endpoint, "DE_polished_endpoint")
                    entry["polished_policy"] = endpoint.tolist()
                    if polished < score:
                        entry.update(audit_endpoint_policy=endpoint.tolist(), best_scaled_score=polished)
        timings["DE_search_and_polish"] = _elapsed(phase)
        phase = _clock()
        record = ev.record((best_score, best_policy, "sequential_" + stage))
        validation = validate_method(context, settings, source, ev.budget, record)
        timings["final_policy_validation"] = _elapsed(phase)
        scores = [r["best_scaled_score"] for r in repeats if r["best_scaled_score"] is not None and r["best_scaled_score"] < 1000]
        spread = max(scores) - min(scores) if scores else 0.0
        errors = []
        if ev.numerical_failures:
            errors.append("numerical_evaluation_failures")
        if len(scores) != limits.de_repeats:
            errors.append("DE_repeat_has_no_valid_feasible_result")
        attempted = sum(t["phase"] == "search" for t in traces)
        if attempted != len(starts):
            errors.append("distinct_search_start_coverage_mismatch")
        if best_score > initial:
            errors.append("strict_incumbent_retention_failed")
        return {**_identity(source, cell, stage, fixed), "status": "failed" if errors else "valid_with_warnings", "error_count": len(errors), "errors": errors,
                "warnings": _warnings(traces, spread, limits.acceptance_scaled_tolerance), "seed": int(seed), "search_limits": asdict(limits), "policy": record,
                "baseline_policy": incumbent.tolist(), "initial_strict_scaled_score": initial, "final_strict_scaled_score": best_score, "scaled_improvement": initial - best_score,
                "search_neighbor_policies": [np.asarray(p, dtype=float).tolist() for p in neighbor_policies],
                "search_starts": [p.tolist() for p in starts], "search_starts_expected": len(starts), "search_starts_attempted": attempted,
                "candidates": candidates, "solver_trace": traces, "DE_repeats": repeats, "DE_repeat_scaled_scores": scores, "DE_repeat_spread": spread,
                "numerical_evaluation_failure_count": len(ev.numerical_failures), "numerical_failures": ev.numerical_failures, "strict_policy_validation": validation,
                "evaluations": ev.calls, "cache_clears": ev.cache_clears, "timings": timings, **_elapsed(started), "independent_audit_performed": False,
                "exact_tie_policy": "retain_first_incumbent", "global_optimality_certified": False, "secondary_selection_applied": False}
    except Exception as exc:
        raise StageExecutionError({"status": "failed", "stage": stage, "operation": "search", "exception_type": type(exc).__name__, "message": str(exc),
                                   "candidates": candidates, "solver_trace": traces, "DE_repeats": repeats, "numerical_failures": [] if ev is None else ev.numerical_failures,
                                   "structural_candidates": [] if ev is None else [{"strict_scaled_score": score, "policy": p.tolist(), "method": label} for score, p, label in ev.candidates],
                                   "timings": timings, **_elapsed(started)}) from exc
    finally:
        if ev is not None:
            ev.cache.clear()


def _verify_search_history(ev, cell, result, limits):
    """Reconstruct required starts and the complete retained candidate sequence."""
    scalar_fields = ("initial_strict_scaled_score", "final_strict_scaled_score", "scaled_improvement", "DE_repeat_spread")
    if not all(np.isfinite(result[k]) for k in scalar_fields):
        raise ValueError("non-finite search summary score")
    baseline = _baseline(ev, cell)
    if not np.array_equal(baseline, result["baseline_policy"]):
        raise ValueError("search baseline differs from target source baseline")
    neighbors = result["search_neighbor_policies"]
    if len(neighbors) > 4:
        raise ValueError("too many saved search neighbors")
    starts = distinct_policies(ev, _structural_starts(ev, baseline, neighbors, result["seed"]), limits.distinct_start_tolerance)
    expected = [(label, p, score) for score, p, label in ev.candidates]
    ev.candidates.clear()
    expected.extend(("direct_start", p, None) for p in starts)
    if not np.array_equal(starts, result["search_starts"]) or result["search_starts_expected"] != len(starts) or result["search_starts_attempted"] != len(starts):
        raise ValueError("reconstructed search distinct-start coverage mismatch")
    traces = iter(result["solver_trace"])

    def endpoint(trace, phase, initial=None):
        if trace["phase"] != phase or (initial is not None and not np.array_equal(initial, trace["start_policy"])):
            raise ValueError("search trace phase or start sequence mismatch")
        raw = ev.check_stage(trace["raw_end_policy"])
        feasible = ev.feasible(raw)
        if trace["candidate_feasible"] != feasible:
            raise ValueError("trace feasibility flag mismatch")
        if not feasible:
            if trace["end_policy"] is not None or trace["strict_scaled_score"] is not None:
                raise ValueError("infeasible trace endpoint was retained")
            return None
        p = ev.repair(raw)
        if not np.array_equal(p, trace["end_policy"]) or not np.isfinite(trace["strict_scaled_score"]) or trace["strict_scaled_score"] >= 1000:
            raise ValueError("invalid repaired trace endpoint or score")
        return p

    for p in starts:
        t = next(traces)
        end = endpoint(t, "search", p)
        if end is not None:
            expected.append(("search_local_endpoint", end, t["strict_scaled_score"]))
    seed_count = len(expected)
    repeats = result["DE_repeats"]
    if len(repeats) != limits.de_repeats or [r["repeat"] for r in repeats] != list(range(limits.de_repeats)):
        raise ValueError("DE repeat coverage mismatch")
    for repeat, entry in enumerate(repeats):
        t = next(traces)
        end = endpoint(t, "DE")
        repeat_seed = int(result["seed"] + (repeat + 1) * 104729)
        if end is None or t["repeat"] != repeat or t["seed"] != repeat_seed or entry["seed"] != repeat_seed:
            raise ValueError("DE repeat identity or endpoint mismatch")
        expected.append(("DE_endpoint", end, t["strict_scaled_score"]))
        if not np.array_equal(entry["endpoint_policy"], end) or entry["endpoint_scaled_score"] != t["strict_scaled_score"]:
            raise ValueError("DE endpoint entry differs from its trace")
        best_end, best_score = end, t["strict_scaled_score"]
        polished_trace = next(traces)
        polished = endpoint(polished_trace, "DE_polish", end)
        if (polished is None) != (entry["polished_policy"] is None) or (polished is not None and not np.array_equal(polished, entry["polished_policy"])):
            raise ValueError("DE polished endpoint entry differs from its trace")
        if polished is not None:
            expected.append(("DE_polished_endpoint", polished, polished_trace["strict_scaled_score"]))
            if polished_trace["strict_scaled_score"] < best_score:
                best_end, best_score = polished, polished_trace["strict_scaled_score"]
        if not np.array_equal(best_end, entry["audit_endpoint_policy"]) or best_score != entry["best_scaled_score"]:
            raise ValueError("DE audit endpoint does not match repeat selection")
    if next(traces, None) is not None:
        raise ValueError("unexpected trailing optimizer traces")
    candidates = result["candidates"]
    if len(candidates) != len(expected):
        raise ValueError("retained candidate inventory is incomplete")
    for item, (method, policy, score) in zip(candidates, expected):
        if item["method"] != method or not np.array_equal(item["policy"], policy) or not np.isfinite(item["strict_scaled_score"]):
            raise ValueError("retained candidate identity, sequence or score is invalid")
        if score is not None and abs(item["strict_scaled_score"] - score) > 1e-10:
            raise ValueError("candidate score differs from structural replay or trace")
    # Rebuild both populations from the same pre-DE candidate inventory.
    upper = ev.upper[:8] if ev.stage == "B" else np.ones(4)
    for entry in repeats:
        rng = np.random.default_rng(entry["seed"])
        pool = _ranked_DE_seed_variables(ev, candidates[:seed_count], limits)
        while len(pool) < limits.de_population:
            pool.append(ev.variables(ev.repair(ev.expand(rng.random(len(upper)) * upper))))
        if ev.stage == "B":
            pool = [p * (1 - 1e-12) for p in pool]
        if not np.array_equal(pool, entry["initial_population"]):
            raise ValueError("DE population differs from independent deterministic seed pool")
    scores = [r["best_scaled_score"] for r in repeats]
    if scores != result["DE_repeat_scaled_scores"] or max(scores) - min(scores) != result["DE_repeat_spread"]:
        raise ValueError("DE repeat score summary mismatch")
    if result["warnings"] != _warnings(result["solver_trace"], result["DE_repeat_spread"], limits.acceptance_scaled_tolerance):
        raise ValueError("saved search warnings differ from optimizer traces")
    if result.get("global_optimality_certified") is not False or result.get("secondary_selection_applied") is not False or result.get("independent_audit_performed") is not False or result.get("exact_tie_policy") != "retain_first_incumbent":
        raise ValueError("search scope or selection contract mismatch")
    best, score = baseline, result["initial_strict_scaled_score"]
    for item in candidates:
        if item["strict_scaled_score"] < score:
            best, score = np.asarray(item["policy"]), item["strict_scaled_score"]
    if not np.array_equal(best, policy_vector(result["policy"])) or score != result["final_strict_scaled_score"] or result["scaled_improvement"] != result["initial_strict_scaled_score"] - score:
        raise ValueError("final candidate selection or exact-tie incumbent rule mismatch")
    return baseline, repeats


def audit_stage(context, settings, source, cell, search_result, neighbor_policies, limits, fixed=None, all_history=False):
    """Fresh strict replay and independent local audit; never adopts discoveries.

The default local set is final, four target-repaired neighbors, baseline and
the best endpoint of each independent DE repeat. all_history additionally
reoptimizes every saved search candidate for bounded regression comparisons.
"""
    started = _clock()
    stage = search_result.get("stage")
    history, direct, traces, timings, errors = [], [], [], {}, []
    ev = None
    try:
        if type(all_history) is not bool:
            raise ValueError("all_history must be an explicit boolean")
        ev = StrictStageEvaluation(context, settings, source, cell["vaccine_budget"], stage, fixed)
        if len(neighbor_policies) > 4:
            raise ValueError("at most four orthogonal neighbor policies are allowed")
        if any(search_result.get(k) != v for k, v in _identity(source, cell, stage, fixed).items()) or search_result.get("search_limits") != asdict(limits):
            raise ValueError("search source, frozen vaccination or limits binding mismatch")
        if search_result.get("error_count") != 0 or search_result.get("errors") or search_result.get("status") not in ("valid", "valid_with_warnings") or search_result.get("numerical_evaluation_failure_count") != 0 or search_result.get("numerical_failures"):
            raise ValueError("search hard gates did not pass")
        final = ev.check_stage(policy_vector(search_result["policy"]))
        timings["setup_and_binding"] = _elapsed(started)
        phase = _clock()
        baseline, repeats = _verify_search_history(ev, cell, search_result, limits)
        timings["search_contract_reconstruction"] = _elapsed(phase)
        phase = _clock()
        final_score = ev.evaluate(final, strict=True)[0]
        baseline_score = ev.evaluate(baseline, strict=True)[0]
        if abs(final_score - search_result["final_strict_scaled_score"]) > 1e-10 or abs(baseline_score - search_result["initial_strict_scaled_score"]) > 1e-10:
            errors.append("final_or_baseline_score_replay_mismatch")
        for index, candidate in enumerate(search_result["candidates"]):
            p = ev.check_stage(candidate["policy"])
            if not ev.feasible(p):
                raise ValueError("saved search candidate is infeasible")
            score = ev.evaluate(p, strict=True)[0]
            if not np.isfinite(candidate["strict_scaled_score"]) or abs(score - candidate["strict_scaled_score"]) > 1e-10:
                errors.append("history_score_replay_mismatch")
            history.append({"candidate_index": index, "strict_scaled_score": score})
        timings["history_replay"] = _elapsed(phase)
        policies = [final, *neighbor_policies, baseline, *(r["audit_endpoint_policy"] for r in repeats)]
        if all_history:
            policies.extend(c["policy"] for c in search_result["candidates"])
        audit_starts = distinct_policies(ev, policies, limits.distinct_start_tolerance)
        phase = _clock()
        for p in audit_starts:
            direct.append({"policy": p.tolist(), "strict_scaled_score": ev.evaluate(p, strict=True)[0]})
        timings["direct_reuse"] = _elapsed(phase)
        phase = _clock()
        for p in audit_starts:
            _, _, trace = _local_attempt(ev, p, limits, "independent_local_audit")
            traces.append(trace)
        timings["local_reoptimization"] = _elapsed(phase)
        phase = _clock()
        validation = validate_method(context, settings, source, ev.budget, search_result["policy"])
        timings["final_policy_validation"] = _elapsed(phase)
        scores = [final_score, *(h["strict_scaled_score"] for h in history), *(x["strict_scaled_score"] for x in direct)]
        scores.extend(t["strict_scaled_score"] for t in traces if t["candidate_feasible"] and t["strict_scaled_score"] is not None and t["strict_scaled_score"] < 1000)
        best = min(scores)
        gap = max(0.0, final_score - best)
        direct_gap = max(0.0, final_score - min(x["strict_scaled_score"] for x in direct))
        if gap > limits.acceptance_scaled_tolerance:
            errors.append("independent_local_audit_gap_exceeds_hard_gate")
        if direct_gap > limits.acceptance_scaled_tolerance:
            errors.append("direct_reuse_gap_exceeds_hard_gate")
        if ev.numerical_failures:
            errors.append("numerical_evaluation_failures")
        if len(traces) != len(audit_starts):
            errors.append("distinct_audit_start_coverage_mismatch")
        if final_score > baseline_score + 1e-10:
            errors.append("strict_incumbent_retention_failed")
        warnings = list(dict.fromkeys([*search_result["warnings"], *_warnings(traces)]))
        if gap > 0:
            warnings.append("independent_local_audit_found_remaining_improvement")
        errors = list(dict.fromkeys(errors))
        return {**_identity(source, cell, stage, fixed), "status": "failed" if errors else "valid_with_warnings", "error_count": len(errors), "errors": errors, "warnings": warnings,
                "audit_contract": "all_saved_history_comparison" if all_history else "final_neighbors_baseline_two_DE_endpoints", "all_history": bool(all_history),
                "expected_distinct_starts": len(audit_starts), "attempted_distinct_starts": len(traces), "starts": [p.tolist() for p in audit_starts], "trace": traces,
                "history_candidates_expected": len(search_result["candidates"]), "history_candidates_replayed": len(history), "history_replay": history, "direct_reuse": direct,
                "final_strict_scaled_score": final_score, "best_strict_scaled_score": best, "scaled_gap": gap, "direct_reuse_scaled_gap": direct_gap,
                "candidate_adopted": False, "numerical_evaluation_failure_count": len(ev.numerical_failures), "numerical_failures": ev.numerical_failures,
                "strict_policy_validation": validation, "evaluations": ev.calls, "cache_clears": ev.cache_clears, "timings": timings, **_elapsed(started),
                "fresh_evaluator": True, "global_optimality_certified": False, "secondary_selection_applied": False}
    except Exception as exc:
        raise StageExecutionError({"status": "failed", "stage": stage, "operation": "audit", "exception_type": type(exc).__name__, "message": str(exc),
                                   "history_replay": history, "direct_reuse": direct, "audit_trace": traces, "numerical_failures": [] if ev is None else ev.numerical_failures,
                                   "timings": timings, **_elapsed(started)}) from exc
    finally:
        if ev is not None:
            ev.cache.clear()
