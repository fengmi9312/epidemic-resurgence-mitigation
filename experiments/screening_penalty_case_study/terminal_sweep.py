"""Terminal-state-only screening-penalty optimization at an arbitrary positive R0.

The public entry points in this module perform no file I/O.  Imported policies
are accepted only as screening-rate proposals and every proposal is evaluated
again with the strict evaluator for the supplied experiment context.
"""

from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass, field
import hashlib
import multiprocessing
import time

import numpy as np
from scipy.optimize import minimize

from experiments.free_screening_dynamics.configuration import ExperimentSettings, OBJECTIVES
from experiments.free_screening_dynamics.model import ExperimentContext, PolicyEvaluator
from experiments.screening_penalty_r0_sweep.configuration import Settings as SweepSettings
from .optimization import (
    BOUNDS,
    AGE_PRIORITY,
    FEASIBILITY_TOLERANCE,
    MINIMUM_TOTAL,
    PENALTIES,
    PENALTY_TIE_TOLERANCE,
    _baseline_search,
    _local_candidate,
    _penalty_gradient,
    _penalty_search,
    _restore_roundoff_feasibility,
    _unique_rates,
    penalty_values,
)


FIRST_FINAL = "first_final"
TERMINAL_PENALTIES = (*PENALTIES, FIRST_FINAL)
DEFAULT_LOSS_CAPS = (0.001, 0.005, 0.01, 0.02, 0.05)
BASELINE_STABILIZATION_TOLERANCE = 1e-8
MAX_SAVED_CANDIDATES_PER_CELL = 10_000
MAX_EVALUATOR_CACHE_ENTRIES = 50_000


def _rates_key(rates) -> bytes:
    return np.asarray(rates, dtype=float).reshape(4).tobytes()


def _validated_rates(rates, *, label: str) -> np.ndarray:
    array = np.asarray(rates, dtype=float)
    if array.shape != (4,) or not np.all(np.isfinite(array)) or np.any((array < 0.0) | (array > 1.0)):
        raise ValueError(f"{label} must contain four finite screening rates in [0,1]")
    return array.copy()


def _validated_proposals(proposal_rates) -> np.ndarray:
    try:
        array = np.asarray(proposal_rates, dtype=float)
    except (TypeError, ValueError) as error:
        raise ValueError("proposal_rates must be a finite N-by-4 array in [0,1]") from error
    if array.size == 0:
        return np.empty((0, 4), dtype=float)
    if array.ndim != 2 or array.shape[1] != 4 or not np.all(np.isfinite(array)) or np.any((array < 0.0) | (array > 1.0)):
        raise ValueError("proposal_rates must be a finite N-by-4 array in [0,1]")
    unique = {}
    for rates in array:
        candidate = np.asarray(rates, dtype=float).copy()
        candidate[candidate == 0.0] = 0.0
        unique.setdefault(candidate.tobytes(), candidate)
    return np.asarray(list(unique.values()), dtype=float).reshape(-1, 4)


def _candidate_rates_sha256(rates) -> str:
    array = np.asarray(rates, dtype="<f8").reshape(-1, 4)
    return hashlib.sha256(array.tobytes()).hexdigest()


def _strict_evaluate(evaluator, rates):
    evaluation = evaluator.evaluate(rates, strict=True)
    cache = getattr(evaluator, "_cache", None)
    if isinstance(cache, dict) and len(cache) > MAX_EVALUATOR_CACHE_ENTRIES:
        cache.clear()
    return evaluation


def _consume_candidate_rates(result: dict) -> list:
    rates = result.pop("candidate_screening_rates")
    result["shared_candidate_count"] = len(rates)
    result["shared_candidate_sha256"] = _candidate_rates_sha256(rates)
    return rates


def _validated_caps(loss_caps) -> tuple[float, ...]:
    caps = tuple(float(cap) for cap in loss_caps)
    if not caps or any(not np.isfinite(cap) or cap <= 0.0 for cap in caps) or tuple(sorted(set(caps))) != caps:
        raise ValueError("loss caps must be distinct increasing finite positive fractions")
    return caps


def _validate_search_inputs(context, settings, objective, counts) -> None:
    if objective not in OBJECTIVES:
        raise ValueError(f"unknown objective: {objective}")
    if settings.version != "v6":
        raise ValueError("terminal penalty sweeps require v6 settings")
    if not np.isfinite(context.target_r0) or context.target_r0 <= 0.0:
        raise ValueError("target R0 must be finite and positive")
    if any(isinstance(value, bool) or not isinstance(value, int) or value < 1 for value in counts):
        raise ValueError("all optimization search counts must be positive integers")


def _current_r0_penalty_starts(proposals, proposal_scores, baseline_score, cap, weights, penalty, count):
    """Shortlist proposals using scores computed by the current-R0 evaluator."""
    if proposals.size == 0:
        return []
    feasible = proposals[proposal_scores <= baseline_score * (1.0 + cap)]
    if not feasible.size:
        return []
    totals = feasible @ weights
    if penalty == "total":
        values = totals
    else:
        positive = totals > MINIMUM_TOTAL
        feasible, totals = feasible[positive], totals[positive]
        if not feasible.size:
            return []
        shares = feasible * weights / totals[:, None]
        values = np.sum((shares - weights) ** 2 / weights, axis=1) if penalty == "fairness" else 1.0 - shares @ AGE_PRIORITY
    selected = []
    for index in np.argsort(values, kind="stable"):
        candidate = feasible[index]
        if not any(np.max(np.abs(candidate - previous)) < 0.03 for previous in selected):
            selected.append(candidate.copy())
        if len(selected) >= count:
            break
    return selected


def optimize_terminal_objective(
    context: ExperimentContext,
    settings: ExperimentSettings,
    objective: str,
    proposal_rates=(),
    *,
    loss_caps=DEFAULT_LOSS_CAPS,
    baseline_repeats: int = 5,
    de_maxiter: int = 240,
    de_popsize: int = 12,
    penalty_starts: int = 20,
    local_maxiter: int = 300,
    seed: int = 20260915,
) -> dict:
    """Run one independent baseline and allocation-penalty search.

    This top-level function is process-pool safe.  Its returned candidate rates
    are a bounded set of imported proposals, selected endpoints, and the best
    second-final point encountered. Internal finite-difference evaluations are
    counted but are not serialized into the shared pool.
    """
    _validate_search_inputs(context, settings, objective, (baseline_repeats, de_maxiter, de_popsize, penalty_starts, local_maxiter))
    caps = _validated_caps(loss_caps)
    proposals = _validated_proposals(proposal_rates)
    started = time.perf_counter()
    evaluator = PolicyEvaluator(context, settings)
    shared_candidates: dict[bytes, np.ndarray] = {}
    minimum_seen = [np.inf, None]
    strict_objective_evaluation_count = 0

    def retain(rates):
        candidate = _validated_rates(rates, label="shared objective candidate")
        shared_candidates.setdefault(_rates_key(candidate), candidate)

    def score(rates):
        nonlocal strict_objective_evaluation_count
        candidate = _validated_rates(rates, label="optimizer candidate")
        strict_objective_evaluation_count += 1
        value = float(_strict_evaluate(evaluator, candidate).normalized_totals[objective][1])
        if value < minimum_seen[0]:
            minimum_seen[:] = [value, candidate.copy()]
        return value

    for rates in proposals:
        retain(rates)

    # These are the only proposal scores used below.  They are deliberately
    # recomputed here, even when the rates originated from another R0 cell.
    proposal_scores = np.asarray([score(rates) for rates in proposals], dtype=float)
    rng = np.random.default_rng(seed + 1000 * OBJECTIVES.index(objective))
    baseline, baseline_search = _baseline_search(
        score,
        proposals,
        rng,
        baseline_repeats,
        de_maxiter,
        de_popsize,
        local_maxiter,
        min(caps) / 10.0,
    )
    score(baseline)
    baseline = min((np.asarray(baseline, dtype=float), minimum_seen[1]), key=score).copy()
    repairs, selected_rows = [], []
    for pass_index in range(3):
        baseline_score = score(baseline)
        selected_rows = [{"kind": "baseline", "loss_cap": None, "screening_rates": baseline.tolist(), "search": baseline_search}]
        for penalty_index, penalty in enumerate(PENALTIES):
            previous = baseline.copy()
            for cap_index, cap in enumerate(caps):
                independent_seed = seed + 1000 * OBJECTIVES.index(objective) + 100 * penalty_index + cap_index + 1
                independent_rng = np.random.default_rng(independent_seed)
                shortlisted = _current_r0_penalty_starts(
                    proposals,
                    proposal_scores,
                    baseline_score,
                    cap,
                    context.screening_resource_weights,
                    penalty,
                    max(2, penalty_starts // 4),
                )
                starts = _unique_rates([baseline, previous, *shortlisted, *independent_rng.uniform(size=(penalty_starts, 4))])[:penalty_starts]
                selected, diagnostic = _penalty_search(
                    score,
                    baseline,
                    baseline_score,
                    cap,
                    penalty,
                    context.screening_resource_weights,
                    starts,
                    local_maxiter,
                )
                diagnostic["seed"] = independent_seed
                selected_rows.append({"kind": penalty, "loss_cap": cap, "screening_rates": selected.tolist(), "search": diagnostic})
                retain(selected)
                previous = selected
        if minimum_seen[0] >= baseline_score * (1.0 - BASELINE_STABILIZATION_TOLERANCE):
            break
        improved, diagnostic = _local_candidate(lambda rates: score(rates) / baseline_score, minimum_seen[1], local_maxiter)
        baseline = min((improved, minimum_seen[1]), key=score).copy()
        retain(improved)
        retain(minimum_seen[1])
        repairs.append(
            {
                "pass": pass_index + 1,
                "previous_normalized_objective": baseline_score,
                "repaired_normalized_objective": score(baseline),
                "local": diagnostic,
            }
        )
    else:
        raise RuntimeError("baseline kept improving after three allocation-penalty sweeps")

    baseline_score = score(baseline)
    baseline_search["repairs"] = repairs
    baseline_search["independent_relative_gaps"] = [max(0.0, run["normalized_objective"] / baseline_score - 1.0) for run in baseline_search["de_runs"]]
    baseline_search["all_de_restarts_agree"] = all(
        gap <= baseline_search["relative_agreement_tolerance"] for gap in baseline_search["independent_relative_gaps"]
    )
    selected_rows[0]["screening_rates"] = baseline.tolist()
    retain(baseline)
    retain(minimum_seen[1])
    return {
        "objective": objective,
        "r0": float(context.target_r0),
        "loss_caps": list(caps),
        "baseline_normalized_objective": baseline_score,
        "policies": selected_rows,
        "candidate_screening_rates": [rates.tolist() for rates in shared_candidates.values()],
        "shared_candidate_count": len(shared_candidates),
        "strict_objective_evaluation_count": strict_objective_evaluation_count,
        "proposal_count": len(proposals),
        "proposal_scores_at_current_r0": proposal_scores.tolist(),
        "candidate_contract": "rates proposals only; every proposal and optimizer candidate strictly evaluated at this result's R0",
        "elapsed_seconds": time.perf_counter() - started,
    }


def _diverse_first_final_starts(rates, first, second, baseline_second, cap, count):
    eligible = np.flatnonzero(second <= baseline_second * (1.0 + cap) + FEASIBILITY_TOLERANCE * baseline_second)
    order = eligible[np.argsort(first[eligible], kind="stable")]
    selected = []
    for index in order:
        candidate = rates[index]
        if not any(np.max(np.abs(candidate - previous)) < 0.025 for previous in selected):
            selected.append(candidate.copy())
        if len(selected) >= count:
            break
    return selected


def _search_first_final(evaluator, objective, baseline_rates, cap, starts, maxiter, record):
    baseline_rates = _validated_rates(baseline_rates, label="baseline rates")
    baseline_first, baseline_second = map(float, _strict_evaluate(evaluator, baseline_rates).normalized_totals[objective])
    diagnostics = []
    minimum_second = [baseline_second, baseline_rates.copy()]
    best_feasible = [(baseline_first, baseline_second), baseline_rates.copy()]
    last = [None, None]
    strict_evaluation_count = 1
    feasible_evaluation_count = 1

    def totals(rates):
        nonlocal strict_evaluation_count, feasible_evaluation_count
        candidate = _validated_rates(rates, label="first-final optimizer candidate")
        key = _rates_key(candidate)
        if key != last[0]:
            last[:] = [key, tuple(map(float, _strict_evaluate(evaluator, candidate).normalized_totals[objective]))]
            strict_evaluation_count += 1
        first, second = last[1]
        if second < minimum_second[0]:
            minimum_second[:] = [second, candidate.copy()]
        if second / baseline_second - 1.0 <= cap + FEASIBILITY_TOLERANCE:
            feasible_evaluation_count += 1
            if (first, second) < best_feasible[0]:
                best_feasible[:] = [(first, second), candidate.copy()]
        return first, second

    first_ratio = lambda rates: totals(rates)[0] / baseline_first
    second_ratio = lambda rates: totals(rates)[1] / baseline_second
    constraints = [{"type": "ineq", "fun": lambda rates: 1.0 + cap - second_ratio(rates)}]
    for initial in _unique_rates([baseline_rates, *starts]):
        totals(initial)
        candidate, diagnostic = _local_candidate(first_ratio, initial, maxiter, constraints=constraints)
        record(candidate)
        retained = _restore_roundoff_feasibility(candidate, baseline_rates, second_ratio, cap)
        if retained is not None:
            record(retained)
            totals(retained)
        diagnostics.append(
            {
                **diagnostic,
                "initial_rates": initial.tolist(),
                "candidate_rates": candidate.tolist(),
                "retained_feasible": retained is not None,
                "first_relative_value": first_ratio(candidate),
                "second_relative_loss": second_ratio(candidate) - 1.0,
            }
        )
    selected = best_feasible[1]
    selected_first, selected_second = totals(selected)
    record(selected)
    record(minimum_second[1])
    return selected, {
        "method": "strict_current_r0_shared_candidates_multistart_slsqp",
        "runs": diagnostics,
        "start_count": len(diagnostics),
        "successful_local_runs": sum(row["success"] for row in diagnostics),
        "feasible_evaluation_count": feasible_evaluation_count,
        "global_optimality_certified": False,
        "minimum_second_seen_relative_to_baseline": minimum_second[0] / baseline_second - 1.0,
        "strict_evaluation_count": strict_evaluation_count,
        "baseline_first_normalized": baseline_first,
        "baseline_second_normalized": baseline_second,
        "first_relative_value": selected_first / baseline_first,
        "second_relative_loss": selected_second / baseline_second - 1.0,
    }


def optimize_terminal_first_final(
    context: ExperimentContext,
    settings: ExperimentSettings,
    objective: str,
    baseline_rates,
    candidate_rates,
    *,
    loss_caps=DEFAULT_LOSS_CAPS,
    penalty_starts: int = 20,
    local_maxiter: int = 300,
    seed: int = 20260915,
) -> dict:
    """Optimize the first terminal state under same-objective second-state caps."""
    _validate_search_inputs(context, settings, objective, (penalty_starts, local_maxiter))
    caps = _validated_caps(loss_caps)
    baseline = _validated_rates(baseline_rates, label="baseline_rates")
    proposals = _validated_proposals(candidate_rates)
    started = time.perf_counter()
    evaluator = PolicyEvaluator(context, settings)
    visited: dict[bytes, np.ndarray] = {}

    def record(rates):
        candidate = _validated_rates(rates, label="first-final candidate")
        visited.setdefault(_rates_key(candidate), candidate)

    record(baseline)
    scored = np.asarray([_strict_evaluate(evaluator, rates).normalized_totals[objective] for rates in proposals], dtype=float)
    baseline_first, baseline_second = map(float, _strict_evaluate(evaluator, baseline).normalized_totals[objective])
    policies, previous = [], baseline.copy()
    for cap_index, cap in enumerate(caps):
        shortlisted = (
            _diverse_first_final_starts(proposals, scored[:, 0], scored[:, 1], baseline_second, cap, penalty_starts)
            if len(proposals)
            else []
        )
        independent_seed = seed + 50000 + 1000 * OBJECTIVES.index(objective) + cap_index
        rng = np.random.default_rng(independent_seed)
        selected, diagnostic = _search_first_final(
            evaluator,
            objective,
            baseline,
            cap,
            [previous, *shortlisted, *rng.uniform(size=(4, 4))],
            local_maxiter,
            record,
        )
        diagnostic["seed"] = independent_seed
        first, second = map(float, _strict_evaluate(evaluator, selected).normalized_totals[objective])
        policies.append(
            {
                "kind": FIRST_FINAL,
                "loss_cap": cap,
                "screening_rates": selected.tolist(),
                "first_relative_value": first / baseline_first,
                "second_relative_loss": second / baseline_second - 1.0,
                "search": diagnostic,
            }
        )
        previous = selected
    return {
        "objective": objective,
        "r0": float(context.target_r0),
        "loss_caps": list(caps),
        "baseline_screening_rates": baseline.tolist(),
        "baseline_first_normalized": baseline_first,
        "baseline_second_normalized": baseline_second,
        "policies": policies,
        "candidate_screening_rates": [rates.tolist() for rates in visited.values()],
        "shared_candidate_count": len(visited),
        "strict_objective_evaluation_count": len(proposals) + 1 + len(caps) + sum(row["search"]["strict_evaluation_count"] for row in policies),
        "input_candidate_count": len(proposals),
        "candidate_contract": "current-R0 strict replay followed by same-objective first/second constrained search",
        "elapsed_seconds": time.perf_counter() - started,
    }


@dataclass
class TerminalCandidate:
    rates: np.ndarray
    evaluation: object
    allocation_penalties: dict[str, float | None]
    origins: list[dict] = field(default_factory=list)

    def score(self, objective: str, phase_index: int = 1) -> float:
        return float(self.evaluation.normalized_totals[objective][phase_index])


class _CandidatePool:
    def __init__(self, context, settings):
        self.context = context
        self.weights = np.asarray(context.screening_resource_weights, dtype=float)
        self.evaluator = PolicyEvaluator(context, settings)
        self.candidates: dict[bytes, TerminalCandidate] = {}

    def add(self, rates, origin) -> TerminalCandidate:
        candidate_rates = _validated_rates(rates, label="shared candidate")
        key = _rates_key(candidate_rates)
        if key not in self.candidates:
            self.candidates[key] = TerminalCandidate(
                candidate_rates,
                _strict_evaluate(self.evaluator, candidate_rates),
                penalty_values(candidate_rates, self.weights),
            )
        candidate = self.candidates[key]
        if origin not in candidate.origins:
            candidate.origins.append(origin)
        return candidate


def rescore_terminal_candidates(context: ExperimentContext, settings: ExperimentSettings, proposal_rates) -> list[TerminalCandidate]:
    """Strictly score rate proposals at ``context.target_r0`` and return them."""
    proposals = _validated_proposals(proposal_rates)
    pool = _CandidatePool(context, settings)
    for index, rates in enumerate(proposals):
        pool.add(rates, {"type": "imported_rate_proposal", "proposal_index": index, "r0": float(context.target_r0)})
    return list(pool.candidates.values())


def _best_baseline(candidates, objective):
    return min(candidates, key=lambda candidate: candidate.score(objective, 1))


def _candidate_penalty(candidate, baseline, objective, kind):
    if kind == FIRST_FINAL:
        return candidate.score(objective, 0) / baseline.score(objective, 0)
    return candidate.allocation_penalties[kind]


def _best_policy_candidate(candidates, objective, baseline, cap, kind):
    baseline_second = baseline.score(objective, 1)
    feasible = []
    for candidate in candidates:
        value = _candidate_penalty(candidate, baseline, objective, kind)
        loss = candidate.score(objective, 1) / baseline_second - 1.0
        if value is not None and loss <= cap + FEASIBILITY_TOLERANCE:
            feasible.append((candidate, float(value)))
    if not feasible:
        raise RuntimeError(f"no shared candidate satisfies {objective}/{kind}/{cap}")
    best_value = min(value for _, value in feasible)
    tied = [(candidate, value) for candidate, value in feasible if value <= best_value + PENALTY_TIE_TOLERANCE]
    return min(tied, key=lambda item: (item[0].score(objective, 1), item[1]))[0]


def _refine_shared_candidate(pool, initial, objective, baseline, cap, kind, maxiter):
    baseline_first = baseline.score(objective, 0)
    baseline_second = baseline.score(objective, 1)
    origin = {
        "type": "shared_pool_local_refinement",
        "objective": objective,
        "kind": kind,
        "loss_cap": cap,
        "initial_screening_rates": initial.rates.tolist(),
    }
    best_second = [initial.score(objective, 1), initial.rates.copy()]
    initial_target = initial.score(objective, 1) if kind == "baseline" else _candidate_penalty(initial, baseline, objective, kind)
    best_feasible = [float(initial_target), initial.score(objective, 1), initial.rates.copy()]
    last = [None, None]
    strict_evaluation_count = 0

    def consider(candidate):
        second = candidate.score(objective, 1)
        if second < best_second[0]:
            best_second[:] = [second, candidate.rates.copy()]
        if kind == "baseline":
            target_value, eligible = second, True
        else:
            target = _candidate_penalty(candidate, baseline, objective, kind)
            loss = second / baseline_second - 1.0
            positive = kind not in ("fairness", "age") or candidate.allocation_penalties["total"] >= 10.0 * MINIMUM_TOTAL
            target_value, eligible = target, target is not None and loss <= cap + FEASIBILITY_TOLERANCE and positive
        if eligible and (
            target_value < best_feasible[0] - PENALTY_TIE_TOLERANCE
            or (target_value <= best_feasible[0] + PENALTY_TIE_TOLERANCE and second < best_feasible[1])
        ):
            best_feasible[:] = [float(target_value), second, candidate.rates.copy()]

    def evaluate_candidate(rates):
        nonlocal strict_evaluation_count
        candidate_rates = _validated_rates(rates, label="shared refinement candidate")
        key = _rates_key(candidate_rates)
        if key in pool.candidates:
            candidate = pool.candidates[key]
        elif key == last[0]:
            candidate = last[1]
        else:
            candidate = TerminalCandidate(
                candidate_rates,
                _strict_evaluate(pool.evaluator, candidate_rates),
                penalty_values(candidate_rates, pool.weights),
            )
            last[:] = [key, candidate]
            strict_evaluation_count += 1
        consider(candidate)
        return candidate

    def second_ratio(rates):
        candidate = evaluate_candidate(rates)
        return candidate.score(objective, 1) / baseline_second

    if kind == "baseline":
        result = minimize(
            second_ratio,
            initial.rates,
            method="SLSQP",
            bounds=BOUNDS,
            options={"maxiter": maxiter, "ftol": 1e-12, "eps": 1e-7},
        )
        retained = np.clip(result.x, 0.0, 1.0)
    else:
        def target(rates):
            candidate = evaluate_candidate(rates)
            if kind == FIRST_FINAL:
                return candidate.score(objective, 0) / baseline_first
            value = candidate.allocation_penalties[kind]
            return 1e6 if value is None else value

        constraints = [{"type": "ineq", "fun": lambda rates: 1.0 + cap - second_ratio(rates)}]
        if kind in ("fairness", "age"):
            constraints.append(
                {
                    "type": "ineq",
                    "fun": lambda rates: float(pool.weights @ rates) - 10.0 * MINIMUM_TOTAL,
                    "jac": lambda _rates: pool.weights,
                }
            )
        gradient = None if kind == FIRST_FINAL else lambda rates: _penalty_gradient(rates, pool.weights, kind)
        result = minimize(
            target,
            initial.rates,
            method="SLSQP",
            jac=gradient,
            bounds=BOUNDS,
            constraints=constraints,
            options={"maxiter": maxiter, "ftol": 1e-12, "eps": 1e-7},
        )
        retained = _restore_roundoff_feasibility(np.clip(result.x, 0.0, 1.0), baseline.rates, second_ratio, cap)
    pool.add(best_second[1], {**origin, "type": "shared_pool_best_second_endpoint"})
    best_feasible_candidate = pool.add(best_feasible[2], {**origin, "type": "shared_pool_best_feasible_endpoint"})
    candidate = None if retained is None else pool.add(retained, origin)
    return {
        **origin,
        "success": bool(result.success),
        "status": int(result.status),
        "message": str(result.message),
        "iterations": int(result.nit),
        "evaluations": int(result.nfev),
        "strict_evaluation_count": strict_evaluation_count,
        "retained_feasible": candidate is not None,
        "candidate_screening_rates": None if candidate is None else candidate.rates.tolist(),
        "initial_second_normalized": initial.score(objective, 1),
        "candidate_second_normalized": None if candidate is None else candidate.score(objective, 1),
        "initial_penalty": None if kind == "baseline" else _candidate_penalty(initial, baseline, objective, kind),
        "candidate_penalty": None if candidate is None or kind == "baseline" else _candidate_penalty(candidate, baseline, objective, kind),
        "best_feasible_screening_rates": best_feasible_candidate.rates.tolist(),
        "best_feasible_second_normalized": best_feasible_candidate.score(objective, 1),
        "best_feasible_penalty": None if kind == "baseline" else _candidate_penalty(best_feasible_candidate, baseline, objective, kind),
    }


def _policy_id(objective, kind, cap):
    return f"{objective}__baseline" if cap is None else f"{objective}__{kind}__loss_{int(round(cap * 1e6)):06d}ppm"


def select_terminal_policies(context: ExperimentContext, candidates, loss_caps=DEFAULT_LOSS_CAPS) -> list[dict]:
    """Select the complete 63-policy identity set from one strict shared pool."""
    caps = _validated_caps(loss_caps)
    candidates = list(candidates)
    if not candidates:
        raise ValueError("at least one strictly evaluated candidate is required")
    selected = []
    for objective in OBJECTIVES:
        baseline = _best_baseline(candidates, objective)
        baseline_second = baseline.score(objective, 1)
        baseline_penalties = {**baseline.allocation_penalties, FIRST_FINAL: 1.0}
        identities = [("baseline", None), *((kind, cap) for kind in TERMINAL_PENALTIES for cap in caps)]
        for kind, cap in identities:
            candidate = baseline if cap is None else _best_policy_candidate(candidates, objective, baseline, cap, kind)
            loss = candidate.score(objective, 1) / baseline_second - 1.0
            residual = 0.0 if cap is None else loss - cap
            penalties = {
                **candidate.allocation_penalties,
                FIRST_FINAL: candidate.score(objective, 0) / baseline.score(objective, 0),
            }
            improvements = {}
            for penalty in TERMINAL_PENALTIES:
                reference, value = baseline_penalties[penalty], penalties[penalty]
                reduction = None if reference is None or value is None else reference - value
                improvements[penalty] = {
                    "absolute_reduction": reduction,
                    "relative_reduction": None if reduction is None or reference == 0.0 else reduction / reference,
                }
            selected.append(
                {
                    "policy_id": _policy_id(objective, kind, cap),
                    "objective": objective,
                    "kind": kind,
                    "loss_cap": cap,
                    "screening_rates": candidate.rates.tolist(),
                    "evaluation": candidate.evaluation.as_dict(context),
                    "penalties": penalties,
                    "penalty_improvements": improvements,
                    "actual_relative_loss": float(loss),
                    "constraint_residual": float(residual),
                    "feasible": bool(residual <= FEASIBILITY_TOLERANCE),
                    "search_strict_relative_difference": 0.0,
                    "search": {"method": "strict_shared_candidate_pool_with_bounded_local_refinement", "global_optimality_certified": False},
                    "selection_origin": {"candidate_key": _rates_key(candidate.rates).hex(), "origins": candidate.origins},
                }
            )
    return selected


def _run_parallel(function, arguments, workers):
    if workers == 1:
        return [function(*args) for args in arguments]
    with ProcessPoolExecutor(max_workers=min(workers, len(arguments)), mp_context=multiprocessing.get_context("spawn")) as executor:
        futures = [executor.submit(function, *args) for args in arguments]
        return [future.result() for future in futures]


def _terminal_objective_worker(context, settings, objective, proposals, options):
    return optimize_terminal_objective(context, settings, objective, proposals, **options)


def _terminal_first_final_worker(context, settings, objective, baseline, candidates, options):
    return optimize_terminal_first_final(context, settings, objective, baseline, candidates, **options)


def _search_warnings(raw, first_final, main_refinements, final_refinements):
    warnings = []
    for result in raw:
        objective = result["objective"]
        baseline = next(row for row in result["policies"] if row["kind"] == "baseline")
        if not baseline.get("search", {}).get("all_de_restarts_agree", True):
            warnings.append(f"{objective}__baseline:independent_de_restarts_do_not_agree_at_declared_tolerance")
        for row in result["policies"]:
            if row["kind"] != "baseline" and row.get("search", {}).get("successful_local_runs") == 0:
                warnings.append(f"{_policy_id(objective, row['kind'], row['loss_cap'])}:no_successful_local_runs_feasible_candidate_retained")
    for result in first_final:
        objective = result["objective"]
        for row in result["policies"]:
            if row.get("search", {}).get("successful_local_runs") == 0:
                warnings.append(f"{_policy_id(objective, FIRST_FINAL, row['loss_cap'])}:no_successful_local_runs_feasible_candidate_retained")
    for stage, refinements in (("main", main_refinements), ("final", final_refinements)):
        for index, diagnostic in enumerate(refinements):
            if not diagnostic.get("retained_feasible", True):
                warnings.append(
                    f"shared_{stage}_refinement_{index:04d}:{diagnostic['objective']}/{diagnostic['kind']}/{diagnostic['loss_cap']}:candidate_not_retained"
                )
    return list(dict.fromkeys(warnings))


def run_terminal_sweep(
    context: ExperimentContext,
    settings: SweepSettings,
    proposal_rates=(),
    *,
    shared_local_maxiter: int | None = None,
    shared_refinement_rounds: int | None = None,
    workers: int | None = None,
) -> dict:
    """Run the complete terminal-only 63-policy study for one R0 in memory."""
    caps = _validated_caps(settings.loss_caps)
    proposals = _validated_proposals(proposal_rates)
    if settings.version != "v6" or settings.base.version != "v6" or tuple(settings.objectives) != OBJECTIVES or tuple(settings.penalties) != TERMINAL_PENALTIES:
        raise ValueError("sweep settings must declare v6 and the complete objective/penalty identities")
    if not np.isfinite(context.target_r0) or context.target_r0 <= 0.0 or not any(np.isclose(context.target_r0, value, rtol=0.0, atol=1e-12) for value in settings.r0_values):
        raise ValueError("terminal sweeps require v6 settings and a finite positive target R0")
    workers = settings.default_workers if workers is None else workers
    shared_local_maxiter = settings.shared_local_maxiter if shared_local_maxiter is None else shared_local_maxiter
    shared_refinement_rounds = settings.shared_refinement_rounds if shared_refinement_rounds is None else shared_refinement_rounds
    if isinstance(workers, bool) or not isinstance(workers, int) or workers < 1:
        raise ValueError("workers must be a positive integer")
    if isinstance(shared_local_maxiter, bool) or not isinstance(shared_local_maxiter, int) or shared_local_maxiter < 0:
        raise ValueError("shared_local_maxiter must be a nonnegative integer")
    if isinstance(shared_refinement_rounds, bool) or not isinstance(shared_refinement_rounds, int) or shared_refinement_rounds < 0:
        raise ValueError("shared_refinement_rounds must be a nonnegative integer")
    started = time.perf_counter()
    main_options = {
        "loss_caps": caps,
        "baseline_repeats": settings.baseline_repeats,
        "de_maxiter": settings.de_maxiter,
        "de_popsize": settings.de_popsize,
        "penalty_starts": settings.penalty_starts,
        "local_maxiter": settings.local_maxiter,
        "seed": settings.seed,
    }
    raw = _run_parallel(
        _terminal_objective_worker,
        [(context, settings.base, objective, proposals, main_options) for objective in OBJECTIVES],
        workers,
    )
    raw_by_objective = {result["objective"]: result for result in raw}
    pool = _CandidatePool(context, settings.base)
    for proposal_index, rates in enumerate(proposals):
        pool.add(rates, {"type": "imported_rate_proposal", "proposal_index": proposal_index, "r0": float(context.target_r0)})
    for result in raw:
        for rates in _consume_candidate_rates(result):
            pool.add(rates, {"type": "independent_main_search", "objective": result["objective"]})
        for row in result["policies"]:
            pool.add(
                row["screening_rates"],
                {
                    "type": "independent_main_policy",
                    "objective": result["objective"],
                    "kind": row["kind"],
                    "loss_cap": row["loss_cap"],
                },
            )
    raw_pool_count = len(pool.candidates)
    if raw_pool_count > MAX_SAVED_CANDIDATES_PER_CELL:
        raise RuntimeError(f"bounded main candidate pool exceeded {MAX_SAVED_CANDIDATES_PER_CELL} rates")

    main_refinements, main_baseline_stabilized = [], True
    if shared_local_maxiter and shared_refinement_rounds:
        main_baseline_stabilized = False
        for round_index in range(shared_refinement_rounds + 2):
            before = {objective: _best_baseline(pool.candidates.values(), objective).score(objective, 1) for objective in OBJECTIVES}
            for objective in OBJECTIVES:
                baseline = _best_baseline(pool.candidates.values(), objective)
                if baseline.score(objective, 1) < raw_by_objective[objective]["baseline_normalized_objective"] * (1.0 - BASELINE_STABILIZATION_TOLERANCE):
                    main_refinements.append(
                        {"round": round_index + 1, **_refine_shared_candidate(pool, baseline, objective, baseline, None, "baseline", shared_local_maxiter)}
                    )
                for kind in PENALTIES:
                    for cap in caps:
                        baseline = _best_baseline(pool.candidates.values(), objective)
                        initial = _best_policy_candidate(pool.candidates.values(), objective, baseline, cap, kind)
                        main_refinements.append(
                            {"round": round_index + 1, **_refine_shared_candidate(pool, initial, objective, baseline, cap, kind, shared_local_maxiter)}
                        )
            after = {objective: _best_baseline(pool.candidates.values(), objective).score(objective, 1) for objective in OBJECTIVES}
            stable_this_round = all(after[objective] >= before[objective] * (1.0 - BASELINE_STABILIZATION_TOLERANCE) for objective in OBJECTIVES)
            if round_index + 1 >= shared_refinement_rounds and stable_this_round:
                main_baseline_stabilized = True
                break
        if not main_baseline_stabilized:
            raise RuntimeError("shared main-search baseline kept improving after stabilization refinements")

    first_final_input_count = len(pool.candidates)
    baseline_candidates_before_first_final = {objective: _best_baseline(pool.candidates.values(), objective) for objective in OBJECTIVES}
    baselines_before_first_final = {objective: candidate.rates.tolist() for objective, candidate in baseline_candidates_before_first_final.items()}
    baseline_scores_before_first_final = {objective: candidate.score(objective, 1) for objective, candidate in baseline_candidates_before_first_final.items()}
    first_final_options = {"loss_caps": caps, "penalty_starts": settings.penalty_starts, "local_maxiter": settings.local_maxiter, "seed": settings.seed}
    first_final = _run_parallel(
        _terminal_first_final_worker,
        [
            (context, settings.base, objective, baselines_before_first_final[objective], [candidate.rates.tolist() for candidate in pool.candidates.values()], first_final_options)
            for objective in OBJECTIVES
        ],
        workers,
    )
    for result in first_final:
        for rates in _consume_candidate_rates(result):
            pool.add(rates, {"type": "independent_first_final_search", "objective": result["objective"]})
        for row in result["policies"]:
            pool.add(
                row["screening_rates"],
                {
                    "type": "independent_first_final_policy",
                    "objective": result["objective"],
                    "kind": FIRST_FINAL,
                    "loss_cap": row["loss_cap"],
                },
            )

    final_refinements = []
    baseline_improved_during_first_final = any(
        _best_baseline(pool.candidates.values(), objective).score(objective, 1)
        < baseline_scores_before_first_final[objective] * (1.0 - BASELINE_STABILIZATION_TOLERANCE)
        for objective in OBJECTIVES
    )
    stabilized = not baseline_improved_during_first_final
    if shared_local_maxiter and shared_refinement_rounds:
        required_rounds = shared_refinement_rounds
        stabilized = False
        for round_index in range(required_rounds + 2):
            before = {objective: _best_baseline(pool.candidates.values(), objective).score(objective, 1) for objective in OBJECTIVES}
            for objective in OBJECTIVES:
                baseline = _best_baseline(pool.candidates.values(), objective)
                final_refinements.append(
                    {"round": round_index + 1, **_refine_shared_candidate(pool, baseline, objective, baseline, None, "baseline", shared_local_maxiter)}
                )
                for kind in TERMINAL_PENALTIES:
                    for cap in caps:
                        baseline = _best_baseline(pool.candidates.values(), objective)
                        initial = _best_policy_candidate(pool.candidates.values(), objective, baseline, cap, kind)
                        final_refinements.append(
                            {"round": round_index + 1, **_refine_shared_candidate(pool, initial, objective, baseline, cap, kind, shared_local_maxiter)}
                        )
            after = {objective: _best_baseline(pool.candidates.values(), objective).score(objective, 1) for objective in OBJECTIVES}
            stable_this_round = all(after[objective] >= before[objective] * (1.0 - BASELINE_STABILIZATION_TOLERANCE) for objective in OBJECTIVES)
            if round_index + 1 >= required_rounds and stable_this_round:
                stabilized = True
                break
        if not stabilized:
            raise RuntimeError("shared candidate baseline kept improving after stabilization refinements")
    elif baseline_improved_during_first_final:
        raise RuntimeError("first-final search improved the baseline while shared refinement was disabled")

    policies = select_terminal_policies(context, pool.candidates.values(), caps)
    if len(pool.candidates) > MAX_SAVED_CANDIDATES_PER_CELL:
        raise RuntimeError(f"bounded final candidate pool exceeded {MAX_SAVED_CANDIDATES_PER_CELL} rates")
    expected_count = len(OBJECTIVES) * (1 + len(TERMINAL_PENALTIES) * len(caps))
    identities = {(row["objective"], row["kind"], row["loss_cap"]) for row in policies}
    if len(policies) != expected_count or len(identities) != expected_count or not all(row["feasible"] for row in policies):
        raise RuntimeError("terminal sweep did not produce one feasible policy for every required identity")
    baselines = {objective: _best_baseline(pool.candidates.values(), objective) for objective in OBJECTIVES}
    warnings = _search_warnings(raw, first_final, main_refinements, final_refinements)
    return {
        "schema_version": "1.0",
        "r0": float(context.target_r0),
        "objectives": list(OBJECTIVES),
        "penalties": list(TERMINAL_PENALTIES),
        "loss_caps": list(caps),
        "policy_count": len(policies),
        "policies": policies,
        "candidate_screening_rates": [candidate.rates.tolist() for candidate in pool.candidates.values()],
        "candidate_count": len(pool.candidates),
        "candidate_storage_contract": f"one deduplicated endpoint-only pool with at most {MAX_SAVED_CANDIDATES_PER_CELL} rates; raw optimizer records contain counts and SHA-256 digests instead of duplicate pools",
        "baseline_normalized_objectives": {objective: baselines[objective].score(objective, 1) for objective in OBJECTIVES},
        "baseline_screening_rates": {objective: baselines[objective].rates.tolist() for objective in OBJECTIVES},
        "raw_optimizations": raw_by_objective,
        "first_final_optimizations": {result["objective"]: result for result in first_final},
        "candidate_contract": "all imported data are rate proposals only and are strictly rescored at this R0; no external scores or trajectories are consumed",
        "warnings": warnings,
        "selection_diagnostics": {
            "proposal_count": len(proposals),
            "raw_shared_candidate_count": raw_pool_count,
            "first_final_input_candidate_count": first_final_input_count,
            "final_candidate_count": len(pool.candidates),
            "main_shared_refinements": main_refinements,
            "final_shared_refinements": final_refinements,
            "shared_refinement_local_maxiter": shared_local_maxiter,
            "shared_refinement_rounds": shared_refinement_rounds,
            "main_baseline_stabilized": main_baseline_stabilized,
            "baseline_improved_during_first_final": baseline_improved_during_first_final,
            "baseline_stabilized": stabilized,
            "feasibility_tolerance": FEASIBILITY_TOLERANCE,
            "penalty_tie_tolerance": PENALTY_TIE_TOLERANCE,
            "global_optimality_certified": False,
            "elapsed_seconds": time.perf_counter() - started,
        },
    }


__all__ = [
    "DEFAULT_LOSS_CAPS",
    "FIRST_FINAL",
    "TERMINAL_PENALTIES",
    "TerminalCandidate",
    "optimize_terminal_first_final",
    "optimize_terminal_objective",
    "rescore_terminal_candidates",
    "run_terminal_sweep",
    "select_terminal_policies",
]
