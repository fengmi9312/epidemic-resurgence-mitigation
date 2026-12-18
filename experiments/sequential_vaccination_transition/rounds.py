"""Finite same-stage propagation and independent final-grid acceptance.

No file or scheduler operations occur here. The caller authenticates each
external grid hash; this module verifies the exact target/neighbor identities
and records which frozen search epoch differs from the final audit epoch.
"""
from __future__ import annotations

from copy import deepcopy
from dataclasses import asdict
import hashlib
import json

import numpy as np

from . import optimization as opt

PROPAGATION_LIMIT = 2
POLISH_LIMIT = 1
RESCUE_LIMIT = 1
ROUND_UPPER_LIMITS = {"propagation": PROPAGATION_LIMIT, "polish": POLISH_LIMIT, "rescue": RESCUE_LIMIT}
REPLAY_SCALED_TOLERANCE = 1e-10


def payload_sha256(value):
    """Canonical JSON payload hash, distinct from an artifact file-byte hash."""
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()).hexdigest()


def _close_score(actual, saved):
    if not np.isfinite(actual) or not np.isfinite(saved) or abs(actual - saved) > REPLAY_SCALED_TOLERANCE:
        raise ValueError("strict scaled score replay mismatch")


def _coordinate(source, cell):
    value = [source["chunk_index"], source["total_index"], cell["budget_index"]]
    if any(type(v) is not int or not 0 <= v <= maximum for v, maximum in zip(value, (35, 100, 100))):
        raise ValueError("coordinates require in-grid integers, not booleans")
    return value


def _epoch(ev, source, cell, value, incumbent):
    target = _coordinate(source, cell)
    if value["stage"] != ev.stage or not isinstance(value["epoch_id"], str) or not value["epoch_id"]:
        raise ValueError("frozen epoch identity is invalid")
    if value.get("neighbor_scope") not in ("full_grid", "accepted_v2_or_frozen_patch"):
        raise ValueError("frozen epoch must declare its neighbor scope")
    digest = value["grid_sha256"]
    if not isinstance(digest, str) or len(digest) != 64 or any(c not in "0123456789abcdef" for c in digest):
        raise ValueError("frozen epoch requires an authenticated grid SHA-256")
    chunk, i, b = target
    expected = {(chunk, x, y) for x, y in ((i - 1, b), (i + 1, b), (i, b - 1), (i, b + 1)) if 0 <= x <= 100 and 0 <= y <= 100}
    seen, policies = set(), []
    for item in [value["target"], *value["neighbors"]]:
        coordinate = item["coordinate"]
        if not isinstance(coordinate, list) or len(coordinate) != 3 or any(type(x) is not int for x in coordinate):
            raise ValueError("epoch coordinates require three integer entries")
        policy = np.asarray(item["policy"], dtype=float)
        if policy.shape != (12,) or not np.isfinite(policy).all() or opt.array_sha256(policy) != item["policy_sha256"]:
            raise ValueError("frozen epoch policy hash or dimensions mismatch")
        if ev.stage == "B" and np.any(policy[8:] != 0):
            raise ValueError("a B-stage frozen epoch cannot contain downstream NPI")
        if item is value["target"]:
            if coordinate != target or opt.array_sha256(policy) != opt.array_sha256(incumbent):
                raise ValueError("epoch target does not match the current incumbent")
        else:
            key = tuple(coordinate)
            if key not in expected or key in seen:
                raise ValueError("duplicate, cross-chunk or non-orthogonal epoch neighbor")
            seen.add(key)
            policies.append(policy)
    if seen != expected:
        raise ValueError("frozen epoch omits an in-grid orthogonal neighbor")
    return policies


def _search_binding(ev, source, cell, result, limits, replay):
    if any(result.get(k) != v for k, v in opt._identity(source, cell, ev.stage, ev.fixed).items()) or result["search_limits"] != asdict(limits):
        raise ValueError("original search identity, source or limits changed")
    if result["status"] not in ("valid", "valid_with_warnings") or result["error_count"] != 0 or result["errors"] or result["numerical_evaluation_failure_count"] != 0 or result["numerical_failures"]:
        raise ValueError("original search has failed hard gates")
    policy = ev.check_stage(opt.policy_vector(result["policy"]))
    score = result["final_strict_scaled_score"]
    if not ev.feasible(policy) or not np.isfinite(score):
        raise ValueError("original search final candidate is invalid")
    if replay:
        opt._verify_search_history(ev, cell, result, limits)
        opt.validate_method(ev.context, ev.settings, source, ev.budget, result["policy"])
        _close_score(ev.evaluate(policy, strict=True)[0], score)
    return policy, score


def _round_position(prior, phase, index):
    if phase not in ROUND_UPPER_LIMITS or type(index) is not int:
        raise ValueError("unknown round phase or noninteger round index")
    order = {"propagation": 0, "polish": 1, "rescue": 2}
    if prior and order[phase] < order[prior[-1]["phase"]]:
        raise ValueError("round phases cannot move backwards")
    count = sum(r["phase"] == phase for r in prior)
    if index != count or count >= ROUND_UPPER_LIMITS[phase]:
        raise ValueError("round limit exceeded or round index skipped")


def _local_endpoint(ev, trace, start, phase):
    if trace["phase"] != "round_" + phase or not np.array_equal(trace["start_policy"], start):
        raise ValueError("round trace phase or ordered start mismatch")
    raw = ev.check_stage(trace["raw_end_policy"])
    feasible = ev.feasible(raw)
    if trace["candidate_feasible"] != feasible:
        raise ValueError("round trace feasibility mismatch")
    if not feasible:
        if trace["end_policy"] is not None or trace["strict_scaled_score"] is not None:
            raise ValueError("infeasible local endpoint was retained")
        return None
    policy = ev.repair(raw)
    if not np.array_equal(trace["end_policy"], policy) or not np.isfinite(trace["strict_scaled_score"]) or trace["strict_scaled_score"] >= 1000:
        raise ValueError("round trace endpoint or score is invalid")
    return policy


def _history(ev, source, cell, initial, rounds, limits, replay=False):
    """Reconstruct the monotone winner chain; replay every saved candidate if asked."""
    current, score = _search_binding(ev, source, cell, initial, limits, replay)
    searches, candidates, checked = [initial], [], []
    initial_sha = payload_sha256(initial)
    for index, record in enumerate(rounds):
        _round_position(rounds[:index], record["phase"], record["round_index"])
        if any(record.get(k) != v for k, v in opt._identity(source, cell, ev.stage, ev.fixed).items()) or record["search_limits"] != asdict(limits):
            raise ValueError("round source, stage, fixed vaccine or limits mismatch")
        if record["initial_search_sha256"] != initial_sha or record["prior_round_sha256"] != [payload_sha256(r) for r in rounds[:index]] or record["sequence_index"] != index:
            raise ValueError("round history chain changed")
        if record["round_upper_limits"] != ROUND_UPPER_LIMITS or record["epoch_sha256"] != payload_sha256(record["frozen_epoch"]):
            raise ValueError("round limits or epoch payload changed")
        if record["status"] not in ("valid", "valid_with_warnings") or record["error_count"] or record["errors"] or record["numerical_evaluation_failure_count"] or record["numerical_failures"]:
            raise ValueError("failed round cannot enter the winner chain")
        if record.get("independent_audit_performed") is not False or record.get("secondary_selection_applied") is not False or record.get("global_optimality_certified") is not False:
            raise ValueError("round scope falsely claims acceptance or secondary selection")
        neighbors = _epoch(ev, source, cell, record["frozen_epoch"], current)
        _close_score(score, record["initial_strict_scaled_score"])
        score = record["initial_strict_scaled_score"]
        best, best_score = current.copy(), score
        if record["phase"] == "rescue":
            rescued = record["search_result"]
            policy, rescued_score = _search_binding(ev, source, cell, rescued, limits, replay)
            if rescued["search_neighbor_policies"] != [p.tolist() for p in neighbors] or rescued["seed"] != record["seed"] or record["search_result_sha256"] != payload_sha256(rescued):
                raise ValueError("rescue search does not bind its frozen search epoch")
            searches.append(rescued)
            if record["rescue_candidate_adopted"] is not (rescued_score < best_score):
                raise ValueError("rescue adoption flag differs from strict winner comparison")
            if rescued_score < best_score:
                best, best_score = policy, rescued_score
            if record["warnings"] != rescued["warnings"]:
                raise ValueError("rescue warnings were changed")
        else:
            starts = opt.distinct_policies(ev, [current, *neighbors], limits.distinct_start_tolerance)
            if not np.array_equal(record["starts"], starts) or record["expected_distinct_starts"] != len(starts) or record["attempted_distinct_starts"] != len(starts) or len(record["trace"]) != len(starts):
                raise ValueError("round distinct-start coverage mismatch")
            expected = [("direct_start", p, None) for p in starts]
            for p, trace in zip(starts, record["trace"]):
                endpoint = _local_endpoint(ev, trace, p, record["phase"])
                if endpoint is not None:
                    expected.append(("local_endpoint", endpoint, trace["strict_scaled_score"]))
            if len(record["candidates"]) != len(expected):
                raise ValueError("round candidate inventory is incomplete")
            for candidate, (label, p, saved_score) in zip(record["candidates"], expected):
                candidate_score = candidate["strict_scaled_score"]
                if candidate["method"] != label or not np.array_equal(candidate["policy"], p) or not np.isfinite(candidate_score):
                    raise ValueError("round candidate sequence or score mismatch")
                if saved_score is not None:
                    _close_score(candidate_score, saved_score)
                candidates.append({"origin": f"round_{index}", **candidate})
                if candidate_score < best_score:
                    best, best_score = p.copy(), candidate_score
            if record["warnings"] != opt._warnings(record["trace"]):
                raise ValueError("round optimizer warnings were omitted")
        if not np.array_equal(opt.policy_vector(record["policy"]), best) or record["final_strict_scaled_score"] != best_score or record["scaled_improvement"] != score - best_score:
            raise ValueError("round winner changed, regressed, or violated exact-tie retention")
        if record["exact_tie_policy"] != "retain_previous_incumbent":
            raise ValueError("round tie rule changed")
        if replay:
            opt.validate_method(ev.context, ev.settings, source, ev.budget, record["policy"])
            _close_score(ev.evaluate(best, strict=True)[0], best_score)
        current, score = best, best_score
    for search_index, search in enumerate(searches):
        candidates.extend({"origin": f"search_{search_index}", **candidate} for candidate in search["candidates"])
    if replay:
        for index, candidate in enumerate(candidates):
            policy = ev.check_stage(candidate["policy"])
            if not ev.feasible(policy):
                raise ValueError("saved candidate violates target stage constraints")
            actual = ev.evaluate(policy, strict=True)[0]
            _close_score(actual, candidate["strict_scaled_score"])
            checked.append({"candidate_index": index, "origin": candidate["origin"], "strict_scaled_score": actual})
    return current, score, searches, candidates, checked


def _base(ev, source, cell, initial, prior, epoch, phase, index, limits):
    return {**opt._identity(source, cell, ev.stage, ev.fixed), "schema_version": "1.0", "phase": phase, "round_index": index, "sequence_index": len(prior),
            "round_upper_limits": dict(ROUND_UPPER_LIMITS), "initial_search_sha256": payload_sha256(initial), "prior_round_sha256": [payload_sha256(r) for r in prior],
            "frozen_epoch": deepcopy(epoch), "epoch_sha256": payload_sha256(epoch), "search_limits": asdict(limits), "exact_tie_policy": "retain_previous_incumbent",
            "independent_audit_performed": False, "global_optimality_certified": False, "secondary_selection_applied": False}


def _failure(operation, exc, ev, partial, started):
    return opt.StageExecutionError({"status": "failed", "operation": operation, "exception_type": type(exc).__name__, "message": str(exc), "partial_result": partial,
                                    "numerical_failures": [] if ev is None else ev.numerical_failures, **opt._elapsed(started)})


def local_round(context, settings, source, cell, initial_search, prior_rounds, frozen_epoch, phase, round_index, limits, fixed=None):
    """Unconditionally optimize all distinct current/four-neighbor starts."""
    started, ev, result = opt._clock(), None, {}
    try:
        if phase not in ("propagation", "polish"):
            raise ValueError("local phase must be propagation or polish")
        _round_position(prior_rounds, phase, round_index)
        ev = opt.StrictStageEvaluation(context, settings, source, cell["vaccine_budget"], initial_search["stage"], fixed)
        current, saved_score, _, _, _ = _history(ev, source, cell, initial_search, prior_rounds, limits)
        neighbors = _epoch(ev, source, cell, frozen_epoch, current)
        score = ev.evaluate(current, strict=True)[0]
        _close_score(score, saved_score)
        result = _base(ev, source, cell, initial_search, prior_rounds, frozen_epoch, phase, round_index, limits)
        starts = opt.distinct_policies(ev, [current, *neighbors], limits.distinct_start_tolerance)
        candidates, traces = [], []
        result.update(starts=[p.tolist() for p in starts], candidates=candidates, trace=traces, timings={"setup_and_incumbent_replay": opt._elapsed(started)})
        best, best_score = current.copy(), score
        def consider(p, label):
            nonlocal best, best_score
            value = ev.objective(p)
            candidates.append({"method": label, "policy": p.tolist(), "strict_scaled_score": value})
            if value < best_score:
                best, best_score = p.copy(), value
        clock = opt._clock()
        for p in starts:
            consider(p, "direct_start")
        result["timings"]["direct_reuse"] = opt._elapsed(clock)
        clock = opt._clock()
        for p in starts:
            end, _, trace = opt._local_attempt(ev, p, limits, "round_" + phase)
            traces.append(trace)
            if end is not None:
                consider(end, "local_endpoint")
        result["timings"]["local_reoptimization"] = opt._elapsed(clock)
        clock = opt._clock()
        record = ev.record((best_score, best, "sequential_" + phase)) if best_score < score else deepcopy((prior_rounds[-1] if prior_rounds else initial_search)["policy"])
        validation = opt.validate_method(context, settings, source, ev.budget, record)
        result["timings"]["final_policy_validation"] = opt._elapsed(clock)
        errors = ["numerical_evaluation_failures"] if ev.numerical_failures else []
        result.update(status="failed" if errors else "valid_with_warnings", error_count=len(errors), errors=errors, warnings=opt._warnings(traces), policy=record,
                      expected_distinct_starts=len(starts), attempted_distinct_starts=len(traces), initial_strict_scaled_score=score, final_strict_scaled_score=best_score,
                      scaled_improvement=score - best_score, numerical_evaluation_failure_count=len(ev.numerical_failures), numerical_failures=ev.numerical_failures,
                      strict_policy_validation=validation, evaluations=ev.calls, **opt._elapsed(started))
        return result
    except Exception as exc:
        raise _failure("local_round", exc, ev, result, started) from exc
    finally:
        if ev is not None:
            ev.cache.clear()


def rescue_round(context, settings, source, cell, initial_search, prior_rounds, frozen_epoch, seed, limits, fixed=None):
    """One new full search against the original baseline; hold old winner aside."""
    started, ev, result = opt._clock(), None, {}
    try:
        _round_position(prior_rounds, "rescue", 0)
        if type(seed) is not int or seed < 0:
            raise ValueError("rescue seed must be an explicit nonnegative integer")
        ev = opt.StrictStageEvaluation(context, settings, source, cell["vaccine_budget"], initial_search["stage"], fixed)
        current, saved_score, _, _, _ = _history(ev, source, cell, initial_search, prior_rounds, limits)
        neighbors = _epoch(ev, source, cell, frozen_epoch, current)
        score = ev.evaluate(current, strict=True)[0]
        _close_score(score, saved_score)
        result = _base(ev, source, cell, initial_search, prior_rounds, frozen_epoch, "rescue", 0, limits)
        result.update(seed=seed, timings={"setup_and_incumbent_replay": opt._elapsed(started)})
        clock = opt._clock()
        searched = opt.solve_stage(context, settings, source, cell, neighbors, ev.stage, seed, limits, fixed)
        result.update(search_result=searched, search_result_sha256=payload_sha256(searched))
        result["timings"]["full_rescue_search"] = opt._elapsed(clock)
        clock = opt._clock()
        candidate = ev.check_stage(opt.policy_vector(searched["policy"]))
        candidate_score = ev.evaluate(candidate, strict=True)[0]
        _close_score(candidate_score, searched["final_strict_scaled_score"])
        accepted = searched["error_count"] == 0 and candidate_score < score
        best_score = candidate_score if accepted else score
        record = deepcopy(searched["policy"] if accepted else (prior_rounds[-1] if prior_rounds else initial_search)["policy"])
        validation = opt.validate_method(context, settings, source, ev.budget, record)
        result["timings"]["final_policy_validation"] = opt._elapsed(clock)
        failures = [*ev.numerical_failures, *searched["numerical_failures"]]
        errors = list(searched["errors"])
        if ev.numerical_failures:
            errors.append("numerical_evaluation_failures")
        errors = list(dict.fromkeys(errors))
        result.update(status="failed" if errors else "valid_with_warnings", error_count=len(errors), errors=errors, warnings=list(searched["warnings"]), policy=record,
                      initial_strict_scaled_score=score, final_strict_scaled_score=best_score, scaled_improvement=score - best_score,
                      numerical_evaluation_failure_count=len(failures), numerical_failures=failures, strict_policy_validation=validation, rescue_candidate_adopted=accepted, **opt._elapsed(started))
        return result
    except Exception as exc:
        if isinstance(exc, opt.StageExecutionError):
            result["search_failure_diagnostic"] = exc.diagnostic
        raise _failure("rescue_round", exc, ev, result, started) from exc
    finally:
        if ev is not None:
            ev.cache.clear()


def audit_final(context, settings, source, cell, initial_search, rounds, final_epoch, limits, fixed=None, *, allow_initial_only=False):
    """Replay history, then audit final neighbors and every saved DE endpoint."""
    started, ev, result = opt._clock(), None, {}
    try:
        if type(allow_initial_only) is not bool or (not rounds and not allow_initial_only):
            raise ValueError("an initial-only audit requires explicit declaration")
        ev = opt.StrictStageEvaluation(context, settings, source, cell["vaccine_budget"], initial_search["stage"], fixed)
        clock = opt._clock()
        final, final_score, searches, history, checked = _history(ev, source, cell, initial_search, rounds, limits, replay=True)
        neighbors = _epoch(ev, source, cell, final_epoch, final)
        baseline = opt._baseline(ev, cell)
        endpoints = []
        for search in searches:
            for repeat in search["DE_repeats"]:
                endpoints.append(repeat["endpoint_policy"])
                if repeat["polished_policy"] is not None:
                    endpoints.append(repeat["polished_policy"])
        starts = opt.distinct_policies(ev, [final, *neighbors, baseline, *endpoints], limits.distinct_start_tolerance)
        direct, traces = [], []
        result = {**opt._identity(source, cell, ev.stage, ev.fixed), "schema_version": "1.0", "initial_search_sha256": payload_sha256(initial_search),
                  "round_sha256": [payload_sha256(r) for r in rounds], "final_epoch": deepcopy(final_epoch), "final_epoch_sha256": payload_sha256(final_epoch),
                  "search_epoch_sha256": [r["epoch_sha256"] for r in rounds], "history_replay": checked, "history_candidates_expected": len(history),
                  "history_candidates_replayed": len(checked), "saved_DE_endpoint_count": len(endpoints), "starts": [p.tolist() for p in starts], "direct_reuse": direct,
                  "trace": traces, "timings": {"history_reconstruction_and_replay": opt._elapsed(clock)}, "allow_initial_only": allow_initial_only,
                  "neighbor_scope": final_epoch["neighbor_scope"], "full_grid_acceptance": False, "fresh_evaluator": True, "candidate_adopted": False,
                  "global_optimality_certified": False, "secondary_selection_applied": False}
        clock = opt._clock()
        for p in starts:
            direct.append({"policy": p.tolist(), "strict_scaled_score": ev.evaluate(p, strict=True)[0]})
        result["timings"]["direct_reuse"] = opt._elapsed(clock)
        clock = opt._clock()
        for p in starts:
            _, _, trace = opt._local_attempt(ev, p, limits, "independent_final_audit")
            traces.append(trace)
        result["timings"]["local_reoptimization"] = opt._elapsed(clock)
        clock = opt._clock()
        record = (rounds[-1] if rounds else initial_search)["policy"]
        validation = opt.validate_method(context, settings, source, ev.budget, record)
        result["timings"]["final_policy_validation"] = opt._elapsed(clock)
        scores = [final_score, *(c["strict_scaled_score"] for c in checked), *(c["strict_scaled_score"] for c in direct)]
        scores.extend(t["strict_scaled_score"] for t in traces if t["candidate_feasible"] and t["strict_scaled_score"] is not None and t["strict_scaled_score"] < 1000)
        best = min(scores)
        gap = max(0.0, final_score - best)
        errors = []
        if gap > limits.acceptance_scaled_tolerance:
            errors.append("independent_final_audit_gap_exceeds_hard_gate")
        if ev.numerical_failures:
            errors.append("numerical_evaluation_failures")
        if len(traces) != len(starts) or len(checked) != len(history):
            errors.append("independent_audit_coverage_mismatch")
        warnings = list(dict.fromkeys([*initial_search["warnings"], *(w for r in rounds for w in r["warnings"]), *opt._warnings(traces)]))
        if gap > 0:
            warnings.append("independent_final_audit_found_remaining_improvement")
        result.update(status="failed" if errors else "valid_with_warnings", error_count=len(errors), errors=errors, warnings=warnings,
                      expected_distinct_starts=len(starts), attempted_distinct_starts=len(traces), final_strict_scaled_score=final_score, best_strict_scaled_score=best,
                      scaled_gap=gap, direct_reuse_scaled_gap=max(0.0, final_score - min(x["strict_scaled_score"] for x in direct)),
                      numerical_evaluation_failure_count=len(ev.numerical_failures), numerical_failures=ev.numerical_failures, strict_policy_validation=validation,
                      evaluations=ev.calls, **opt._elapsed(started))
        return result
    except Exception as exc:
        raise _failure("audit_final", exc, ev, result, started) from exc
    finally:
        if ev is not None:
            ev.cache.clear()
