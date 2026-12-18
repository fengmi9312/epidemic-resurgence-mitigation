"""Joint vaccine/screening search with persistent vaccinated protection.

The finite search returns replayable best-found policies, not a certificate of
global optimality or minimum screening among equally effective policies.
"""
from __future__ import annotations

import time
from functools import lru_cache
import numpy as np
from scipy.optimize import LinearConstraint, brentq, differential_evolution, minimize

from experiments.first_opt_screening_dynamics.model import build_experiment_context
from src.epidemiology import effective_reproduction_number
from src.final_state import EpidemicState, final_state_parameters_after_terminal, predict_final_state_sequence
from src.prevaccination import prevaccination_coverage_upper_bounds, susceptible_after_prevaccination
from .configuration import source_settings


@lru_cache(maxsize=12)
def source_context(profile, r0):
    settings = source_settings(profile)
    return settings, build_experiment_context(settings, float(r0))


def joint_terminal(context, settings, first, coverage, screening, *, strict=False):
    """Return two later cumulative infection states and protected mass by age."""
    first, coverage, screening = (np.asarray(v, dtype=float) for v in (first, coverage, screening))
    total = np.asarray(context.initial_state.total, dtype=float)
    if first.shape != total.shape or coverage.shape != total.shape or screening.shape != (4,):
        raise ValueError("joint state requires eight ages and four screening bands")
    if any(not np.isfinite(v).all() for v in (first, coverage, screening)) or np.any(first < 0) or np.any(first > total):
        raise ValueError("invalid joint initial state or policy")
    if np.any((screening < 0) | (screening > 1)):
        raise ValueError("screening must lie in [0,1]")
    susceptible = total - first
    after = susceptible_after_prevaccination(susceptible, coverage, settings.vaccination.efficacy)
    protection = susceptible - after
    reduced_total = total - protection
    state = EpidemicState(total=reduced_total, susceptible=after, removed=first)
    reopened = final_state_parameters_after_terminal(context.open_parameters)
    screened = reopened.updated(effective_infectiousness=context.model.effective_infectiousness_for_screening(screening))
    result = predict_final_state_sequence(state, (screened, reopened), ctol=settings.model.strict_ctol if strict else settings.model.search_ctol, max_iter=settings.model.max_final_state_iterations)
    second, third = (np.asarray(x, dtype=float) for x in result.cumulative)
    if np.any(second < first - 2e-12) or np.any(third < second - 2e-12) or np.any(third > reduced_total + 2e-12):
        raise RuntimeError("joint predictions violate cumulative/protected-mass bounds")
    return second, third, protection


def policy_vector(record):
    return np.r_[record["coverage8"], record["screening4"]]


class JointEvaluation:
    def __init__(self, context, settings, source, budget, search):
        self.context, self.settings, self.source = context, settings, source
        self.first, self.budget, self.search = np.asarray(source["first8"]), float(budget), search
        self.upper = np.r_[prevaccination_coverage_upper_bounds(np.asarray(context.initial_state.total) - self.first, settings.vaccination.efficacy), np.ones(4)]
        self.population_weights = np.asarray(context.population_weights)
        self.objective_weights = np.asarray(context.objective_weights[source["objective"]])
        self.score_scale = float(self.objective_weights.sum())
        if self.score_scale <= 0:
            raise ValueError("objective weights must have a positive sum")
        self.cache, self.candidates, self.trace, self.failures = {}, [], [], []
        self.calls = 0

    def repair(self, policy):
        policy = np.asarray(policy, dtype=float)
        if policy.shape != (12,) or not np.isfinite(policy).all():
            raise ValueError("policy must contain 12 finite intensities")
        result = np.clip(policy, 0, self.upper)
        used = self.population_weights @ result[:8]
        if used > self.budget:
            result[:8] *= self.budget / used
        return result

    def feasible(self, policy):
        policy = np.asarray(policy)
        return bool(policy.shape == (12,) and np.isfinite(policy).all() and np.all(policy >= -1e-10) and np.all(policy <= self.upper + 1e-10) and self.population_weights @ policy[:8] <= self.budget + 1e-10)

    def evaluate(self, policy, *, strict=False):
        policy = np.clip(np.asarray(policy, dtype=float), 0, self.upper)
        key = (policy.tobytes(), strict)
        if key not in self.cache:
            self.calls += 1
            second, third, protected = joint_terminal(self.context, self.settings, self.first, policy[:8], policy[8:], strict=strict)
            self.cache[key] = (float(self.objective_weights @ third) / self.score_scale, second, third, protected)
        return self.cache[key]

    def objective(self, policy):
        try:
            return self.evaluate(policy)[0]
        except RuntimeError as exc:
            self.failures.append(str(exc))
            return 1e3

    def retain(self, policy, method):
        policy = self.repair(policy)
        value = self.evaluate(policy)[0]
        self.candidates.append((value, policy.copy(), method))
        return value

    def best(self, candidates=None):
        ranked = sorted(self.candidates if candidates is None else candidates, key=lambda item: item[0])
        if not ranked:
            raise RuntimeError("search produced no feasible candidates")
        strict = [(self.evaluate(p, strict=True)[0], p, method) for _, p, method in ranked[:24]]
        return min(strict, key=lambda item: item[0])

    def record(self, candidate=None):
        score, policy, method = self.best() if candidate is None else candidate
        _, second, third, protected = self.evaluate(policy, strict=True)
        totals = {name: float(weights @ third) for name, weights in self.context.objective_weights.items()}
        after = np.asarray(self.context.initial_state.total) - protected - second
        return {"coverage8": policy[:8].tolist(), "screening4": policy[8:].tolist(), "second8": second.tolist(), "third8": third.tolist(), "protected8": protected.tolist(), "objective_per_capita": totals[self.source["objective"]], "objective_absolute": totals[self.source["objective"]] * self.context.total_population, "totals_per_capita": totals, "totals_absolute": {key: val * self.context.total_population for key, val in totals.items()}, "vaccine_used": float(self.population_weights @ policy[:8]), "npi_total": float(self.context.screening_resource_weights @ policy[8:]), "rt_after_transition": float(effective_reproduction_number(after, self.context.open_parameters.transmission_matrix, self.context.open_parameters.effective_infectiousness)), "selected_method": method}


def vaccine_starts(ev, rng):
    minimum = np.asarray(ev.source["minimum_coverage8"])
    starts = [np.zeros(8), ev.repair(np.r_[minimum, np.zeros(4)])[:8], ev.repair(np.r_[ev.upper[:8], np.zeros(4)])[:8]]
    for start_age in range(8):
        allocation, remaining = np.zeros(8), ev.budget
        for age in np.roll(np.arange(8), -start_age):
            allocation[age] = min(ev.upper[age], remaining / ev.population_weights[age])
            remaining = max(0, remaining - ev.population_weights[age] * allocation[age])
        starts.append(allocation)
    starts.extend(ev.repair(np.r_[ev.upper[:8] * rng.random(8), np.zeros(4)])[:8] for _ in range(6))
    return starts


def screening_candidates(ev, coverage, incumbent):
    """Include low screening and threshold-adjacent candidates explicitly."""
    before = susceptible_after_prevaccination(np.asarray(ev.context.initial_state.total) - ev.first, coverage, ev.settings.vaccination.efficacy)
    directions = [np.array([(mask >> group) & 1 for group in range(4)], dtype=float) for mask in range(1, 16)]
    if np.max(incumbent) > 0:
        directions.append(np.asarray(incumbent) / np.max(incumbent))
    ev.retain(np.r_[coverage, np.zeros(4)], "zero_transition")
    for direction in directions:
        def onset(a):
            return effective_reproduction_number(before, ev.context.open_parameters.transmission_matrix, ev.context.model.effective_infectiousness_for_screening(a * direction))
        if onset(0) <= 1:
            break
        upper = brentq(lambda a: onset(a) - 1, 0, 1, xtol=1e-10) if onset(1) < 1 else 1.0
        for fraction in (0.02, 0.1, 0.3, 0.65, 0.95):
            ev.retain(np.r_[coverage, fraction * upper * direction], "low_strength_ray")
        def reopen(a):
            _, second, _, protected = ev.evaluate(np.r_[coverage, a * direction])
            susceptible = np.asarray(ev.context.initial_state.total) - protected - second
            return effective_reproduction_number(susceptible, ev.context.open_parameters.transmission_matrix, ev.context.open_parameters.effective_infectiousness)
        if reopen(0) < 1 and reopen(upper) > 1:
            root = brentq(lambda x: reopen(x) - 1, 0, upper, xtol=1e-10)
            for multiplier in (.995, 1, 1.005):
                ev.retain(np.r_[coverage, min(upper, root * multiplier) * direction], "reopening_threshold_ray")


def local_search(ev, starts, *, mode="joint", fixed_coverage=None, count=None):
    count = ev.search["local_starts"] if count is None else count
    unique = []
    for policy in starts:
        policy = ev.repair(policy)
        if not any(np.max(np.abs(policy - prior)) < 1e-6 for prior in unique):
            unique.append(policy)
        if len(unique) >= count:
            break
    candidates = []
    for policy in unique:
        if mode == "vaccine":
            initial, upper = policy[:8], ev.upper[:8]
            expand = lambda x: np.r_[x, np.zeros(4)]
            constraint = {"type": "ineq", "fun": lambda x: ev.budget - ev.population_weights @ x, "jac": lambda x: -ev.population_weights}
        elif mode == "screening":
            initial, upper = policy[8:], np.ones(4)
            expand = lambda x: np.r_[fixed_coverage, x]
            constraint = ()
        else:
            initial, upper = policy, ev.upper
            expand = lambda x: x
            constraint = {"type": "ineq", "fun": lambda x: ev.budget - ev.population_weights @ x[:8], "jac": lambda x: np.r_[-ev.population_weights, np.zeros(4)]}
        result = minimize(lambda x: ev.objective(expand(x)), initial, method="SLSQP", bounds=list(zip(np.zeros_like(upper), upper)), constraints=constraint, options={"maxiter": ev.search["local_maxiter"], "ftol": ev.search["local_ftol"], "eps": ev.search["local_eps"]})
        candidate = expand(result.x)
        feasible = ev.feasible(candidate)
        if feasible:
            ev.retain(candidate, f"{mode}_slsqp")
            candidates.append(ev.candidates[-1])
        ev.trace.append({"mode": mode, "success": bool(result.success), "status": int(result.status), "iterations": int(result.nit), "message": str(result.message), "candidate_feasible": feasible})
    return candidates


def _de_search(ev, seed_candidates, vaccines, rng, repeat, maxiter):
    pool = [p.copy() for _, p, _ in sorted(seed_candidates, key=lambda item: item[0])[:20]]
    while len(pool) < ev.search["de_population"]:
        v = vaccines[int(rng.integers(len(vaccines)))] if len(pool) % 2 else ev.upper[:8] * rng.random(8)
        p = rng.random(4) * rng.choice([0.02, 0.1, 0.4, 1.0])
        candidate = ev.repair(np.r_[v, p])
        if ev.budget > 0:
            candidate[:8] *= 1 - 1e-12
        pool.append(candidate)
    if ev.budget == 0:
        expand = lambda x: np.r_[np.zeros(8), x]
        initial, upper, constraint = np.asarray(pool)[:, 8:], np.ones(4), ()
    else:
        expand = lambda x: x
        initial, upper = np.asarray(pool), ev.upper
        constraint = LinearConstraint(np.r_[ev.population_weights, np.zeros(4)][None, :], -np.inf, ev.budget)
    result = differential_evolution(lambda x: ev.objective(expand(x)), list(zip(np.zeros_like(upper), upper)), constraints=constraint, init=initial, maxiter=maxiter, tol=ev.search["de_tol"], atol=ev.search["de_atol"], polish=False, seed=int(rng.integers(2**31)), workers=1)
    policy = expand(result.x)
    ev.retain(policy, f"joint_de_{repeat}")
    candidates = [ev.candidates[-1]]
    candidates += local_search(ev, [policy], mode="screening" if ev.budget == 0 else "joint", fixed_coverage=np.zeros(8), count=1)
    score = ev.best(candidates)[0]
    ev.trace.append({"mode": "joint_de", "repeat": repeat, "success": bool(result.success), "iterations": int(result.nit), "nfev": int(result.nfev), "polished_scaled_score": score, "message": str(result.message)})
    return score


def _cell_result(ev, budget_index, vaccine, sequential, method, started, cpu_started, repeat_scores):
    joint = ev.record()
    joint = min((joint, vaccine, sequential), key=lambda candidate: candidate["objective_per_capita"])
    scores = sorted(repeat_scores)
    gap = max(scores) - min(scores) if scores else 0.0
    warnings = []
    if any(t["mode"] == "joint_de" and not t["success"] for t in ev.trace):
        warnings.append("one_or_more_DE_repeats_reached_the_finite_search_limit")
    if gap > ev.search["agreement_scaled_tolerance"]:
        warnings.append("independent_repeat_disagreement")
    if any(t["mode"] != "joint_de" and not t["success"] for t in ev.trace):
        warnings.append("one_or_more_local_searches_did_not_report_success")
    if ev.failures:
        warnings.append("search_final_state_evaluation_failures")
    result = {"budget_index": budget_index, "vaccine_budget": ev.budget, "chosen_method": method, "joint": joint, "vaccine_only": vaccine, "sequential": sequential, "elapsed_seconds": time.perf_counter() - started, "cpu_seconds": time.process_time() - cpu_started, "evaluations": ev.calls, "solver_trace": ev.trace, "repeat_scaled_scores": repeat_scores, "repeat_scaled_spread": gap, "search_warnings": warnings, "evaluation_failure_count": len(ev.failures), "evaluation_failure_messages": sorted(set(ev.failures)), "global_optimality_certified": False, "secondary_selection_applied": False}
    # Optimizer cycles can outlive this cell. Serialized results own their
    # values, so release all terminal-state arrays after the last strict replay.
    ev.cache.clear()
    return result


def solve_cell(context, settings, source, budget_index, search, previous=None):
    started, cpu_started = time.perf_counter(), time.process_time()
    ev = JointEvaluation(context, settings, source, budget_index / 100, search)
    minimum, saved = np.asarray(source["minimum_coverage8"]), np.asarray(source["buffer_policy4"])
    if source["vmin"] is not None and ev.budget + 1e-12 >= source["vmin"]:
        ev.retain(np.r_[minimum, np.zeros(4)], "sufficient_vaccine_zero_transition")
        record = ev.record()
        if np.max(np.abs(np.asarray(record["third8"]) - ev.first)) > 1e-8:
            raise RuntimeError("sufficient vaccination failed to attain initial-burden lower bound")
        return _cell_result(ev, budget_index, record, record, "analytic_sufficient", started, cpu_started, [])
    seed = search["seed"] + source["chunk_index"] * 1000000 + source["total_index"] * 1000 + budget_index
    rng = np.random.default_rng(seed)
    ev.retain(np.r_[np.zeros(8), saved], "saved_no_vaccine_incumbent")
    if previous is not None:
        ev.retain(policy_vector(previous["joint"]), "previous_budget_incumbent")
    vaccines = vaccine_starts(ev, rng)
    for vaccine in vaccines:
        ev.retain(np.r_[vaccine, np.zeros(4)], "vaccine_start")
    if previous is not None:
        ev.retain(policy_vector(previous["vaccine_only"]), "previous_vaccine_incumbent")
    ranked = sorted((x for x in ev.candidates if np.all(x[1][8:] == 0)), key=lambda item: item[0])
    if ev.budget > 0:
        local_search(ev, [p for _, p, _ in ranked], mode="vaccine")
    vaccine_candidate = ev.best([x for x in ev.candidates if np.all(x[1][8:] == 0)])
    vaccine = ev.record(vaccine_candidate)
    fixed = np.asarray(vaccine["coverage8"])
    offset = len(ev.candidates)
    ev.retain(np.r_[fixed, saved], "sequential_incumbent")
    screening_candidates(ev, fixed, saved)
    if previous is not None:
        ev.retain(np.r_[fixed, previous["joint"]["screening4"]], "sequential_previous_screening")
    ranked = sorted(ev.candidates[offset:], key=lambda item: item[0])
    local_search(ev, [p for _, p, _ in ranked], mode="screening", fixed_coverage=fixed)
    sequential = ev.record(ev.best([x for x in ev.candidates if np.allclose(x[1][:8], fixed, atol=1e-13, rtol=0)]))
    seed_candidates = list(ev.candidates)
    scores = [_de_search(ev, seed_candidates, vaccines, rng, repeat, search["de_maxiter"]) for repeat in range(search["de_repeats"])]
    if max(scores) - min(scores) > search["agreement_scaled_tolerance"]:
        for repeat in range(search["retry_repeats"]):
            scores.append(_de_search(ev, seed_candidates, vaccines, rng, search["de_repeats"] + repeat, search["retry_maxiter"]))
    ranked = sorted(ev.candidates, key=lambda item: item[0])
    local_search(ev, [p for _, p, _ in ranked], mode="screening" if ev.budget == 0 else "joint", fixed_coverage=np.zeros(8))
    return _cell_result(ev, budget_index, vaccine, sequential, "zero_budget" if ev.budget == 0 else "joint_search", started, cpu_started, scores)


def refine_cell(context, settings, source, cell, neighbors, search):
    if cell["chosen_method"] == "analytic_sufficient":
        return cell
    started, cpu_started = time.perf_counter(), time.process_time()
    ev = JointEvaluation(context, settings, source, cell["vaccine_budget"], search)
    for method in ("joint", "sequential", "vaccine_only"):
        ev.retain(policy_vector(cell[method]), f"retained_{method}")
    for neighbor in neighbors:
        ev.retain(policy_vector(neighbor["joint"]), "neighbor_incumbent")
    local_search(ev, [p for _, p, _ in sorted(ev.candidates, key=lambda x: x[0])], mode="screening" if ev.budget == 0 else "joint", fixed_coverage=np.zeros(8), count=search["neighbor_local_starts"])
    # Strict incumbent retention prevents loose-search ordering from degrading a
    # previously strict-replayed policy near a reproduction threshold.
    old = policy_vector(cell["joint"])
    best = ev.best()
    old_score = ev.evaluate(old, strict=True)[0]
    if old_score < best[0]:
        best = (old_score, old, cell["joint"]["selected_method"])
    cell = dict(cell)
    cell["joint"] = ev.record(best)
    cell["elapsed_seconds"] += time.perf_counter() - started
    cell["cpu_seconds"] += time.process_time() - cpu_started
    cell["evaluations"] += ev.calls
    cell["solver_trace"] = cell["solver_trace"] + ev.trace
    cell["evaluation_failure_count"] += len(ev.failures)
    cell["evaluation_failure_messages"] = sorted(set(cell["evaluation_failure_messages"] + ev.failures))
    if any(not trace["success"] for trace in ev.trace):
        cell["search_warnings"] = sorted(set(cell["search_warnings"] + ["one_or_more_local_searches_did_not_report_success"]))
    ev.cache.clear()
    return cell


def enforce_budget_monotonicity(context, settings, source, cells, search):
    for index in range(1, len(cells)):
        previous, current = cells[index - 1], cells[index]
        if current["chosen_method"] == "analytic_sufficient":
            continue
        if previous["joint"]["objective_per_capita"] < current["joint"]["objective_per_capita"]:
            started, cpu_started = time.perf_counter(), time.process_time()
            ev = JointEvaluation(context, settings, source, current["vaccine_budget"], search)
            ev.retain(policy_vector(previous["joint"]), "monotonic_budget_incumbent")
            current["joint"] = ev.record()
            current["evaluations"] += ev.calls
            current["elapsed_seconds"] += time.perf_counter() - started
            current["cpu_seconds"] += time.process_time() - cpu_started
            ev.cache.clear()
    return cells
