"""First-opt closure sources, vaccination-first search, and strict replay."""

from __future__ import annotations

import csv
from dataclasses import replace
import gzip
import hashlib
from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy.optimize import LinearConstraint, brentq, differential_evolution, minimize

from experiments.first_opt_dynamics.configuration import DEFAULT_CONFIG_PATH, PROJECT_ROOT, load_settings
from experiments.first_opt_dynamics.model import build_experiment_context, evaluate_fixed_states
from src.age_region_closure import expand_nonhome_closure
from src.epidemiology import effective_reproduction_number
from src.final_state import EpidemicState, epidemic_state_after_terminal, final_state_parameters_after_terminal, predict_final_state
from src.prevaccination import prevaccination_coverage_upper_bounds, susceptible_after_prevaccination


R0 = 2.0
SIDE = 101
OBJECTIVES = ("cumulative_infections", "deaths")
SETTINGS = ("school", "work", "other")
STATE_ATOL = 1e-8
GAP_ATOL = 1e-6
START_ATOL = 1e-6
SOURCE_FILES = ("summary.csv.gz", "age_distributions.csv.gz", "run_metadata.json",
                "fixed_validation.json", "continuation_validation.json", "validation.json")
ARRAY_COLUMNS = ("initial_closure", "vaccine_coverage", "transitional_closure", "first8",
                 "direct_withdrawal_final8", "vaccine_only_final8", "transitional_final8",
                 "sequential_final8", "protected8")
GRID_COLUMNS = ("objective", "r0", "initial_index", "budget_index", "initial_intensity", "vaccine_budget",
                "vmin", "vaccine_used", "transitional_closure_total", "initial_closure_preference_pp",
                "sequential_vaccine_preference_pp", "sequential_closure_preference_pp",
                "first_final", "direct_withdrawal_final", "vaccine_only_final", "sequential_final",
                "reopened_rt_after_transition", "B_scaled_audit_gap", "C_scaled_audit_gap", *ARRAY_COLUMNS)


class ScientificGateError(RuntimeError):
    def __init__(self, diagnostic):
        super().__init__(diagnostic["message"])
        self.diagnostic = diagnostic


def digest_file(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def policy_digest(policy):
    return hashlib.sha256(np.asarray(policy, dtype="<f8").tobytes()).hexdigest()


def _vector(value, size):
    value = np.asarray(value, dtype=float)
    if value.shape != (size,) or not np.isfinite(value).all() or np.any((value < 0) | (value > 1)):
        raise ValueError(f"expected {size} finite fractions in [0,1]")
    return value


def _same(actual, expected, tolerance=STATE_ATOL):
    if not np.allclose(actual, expected, atol=tolerance, rtol=0):
        raise ValueError(f"strict replay differs by more than {tolerance:g}")


def load_context(base_config=DEFAULT_CONFIG_PATH):
    settings = load_settings(DEFAULT_CONFIG_PATH if base_config is None else base_config)
    if settings.version != "v2" or settings.closure_resource_basis != "contact_volume":
        raise ValueError("the experiment requires the contact-weighted first-opt closure v2 config")
    context = build_experiment_context(settings, R0)
    if tuple(context.mixing.setting_names) != ("home", *SETTINGS) or len(context.mixing.age_labels) != 8:
        raise ValueError("the experiment requires three non-home settings and eight vaccine age groups")
    # Match the formal closure plot's operation order, including exclusion of Home.
    contacts = context.mixing.contact_rates_by_setting.sum(axis=-1)
    volumes = contacts[1:] @ context.mixing.populations
    weights = volumes / volumes.sum()
    _same(weights, context.resource_weights, 1e-12)
    weights.setflags(write=False)
    return settings, replace(context, resource_weights=weights)


def _source_contract(settings, root):
    if not root.is_relative_to(PROJECT_ROOT) or any((root / name).resolve() != root / name for name in SOURCE_FILES):
        raise ValueError("source paths must resolve inside the project")
    data = {name: json.loads((root / name).read_text(encoding="utf-8")) for name in SOURCE_FILES if name.endswith(".json")}
    metadata = data["run_metadata.json"]
    configuration_digest = digest_file(settings.config_path)
    if (metadata["study"], metadata["version"], metadata["config_sha256"]) != (settings.name, settings.version, configuration_digest):
        raise ValueError("source lineage differs from the approved weighted closure model")
    for name in ("fixed_validation.json", "continuation_validation.json", "validation.json"):
        gate = data[name]
        if (gate["study"], gate["version"], gate["config_sha256"], gate["code_sha256"]) != (settings.name, settings.version, configuration_digest, metadata["code_sha256"]):
            raise ValueError(f"inconsistent accepted source lineage: {name}")
        if gate["status"] not in ("valid", "valid_with_warnings") or gate["error_count"] or gate["errors"]:
            raise ValueError(f"failed source validation: {name}")
    for stage in ("fixed", "continuation"):
        name = f"{stage}_validation.json"
        if (digest_file(root / name) != metadata["validation_gates"][stage]["sha256"]
                or data[name]["validated_cell_count"] != settings.expected_cell_count):
            raise ValueError(f"source stage digest or complete grid count mismatch: {stage}")
    for key, name in (("summary", "summary.csv.gz"), ("age_distributions", "age_distributions.csv.gz")):
        record = metadata["artifacts"][key]
        if (root / name).stat().st_size != record["bytes"] or digest_file(root / name) != record["sha256"]:
            raise ValueError(f"source table digest or size mismatch: {name}")
    for item in metadata["inputs"]:
        path = settings.input_paths[item["name"]]
        if path.stat().st_size != item["bytes"] or digest_file(path) != item["sha256"]:
            raise ValueError(f"source biological input changed: {item['name']}")
    if {item["name"] for item in metadata["inputs"]} != set(settings.input_paths):
        raise ValueError("source biological input inventory is incomplete")


def _source_key(row):
    return row["objective"], int(row["total_index"])


def _source_tables(root, r0_index):
    expected_keys = {(objective, index) for objective in OBJECTIVES for index in range(SIDE)}
    summaries = {}
    with gzip.open(root / "summary.csv.gz", "rt", encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream):
            if int(row["r0_index"]) == r0_index and row["objective"] in OBJECTIVES:
                key = _source_key(row)
                if key in summaries or float(row["r0"]) != R0:
                    raise ValueError(f"duplicate or non-matching first-opt coordinate: {key}")
                summaries[key] = row
    selected_phases = {("first_opt", "first"), ("first_opt", "second_after_reopening"),
                       ("minimum_vaccination", "second_after_reopening")}
    ages = {}
    with gzip.open(root / "age_distributions.csv.gz", "rt", encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream):
            phase = row["pathway"], row["phase"]
            if phase not in selected_phases or int(row["r0_index"]) != r0_index or row["objective"] not in OBJECTIVES:
                continue
            key = _source_key(row), phase, int(row["age_index"])
            if key in ages or float(row["r0"]) != R0:
                raise ValueError(f"duplicate or non-matching first-opt age coordinate: {key}")
            ages[key] = row
    if set(summaries) != expected_keys or set(ages) != {(key, phase, age) for key in expected_keys for phase in selected_phases for age in range(8)}:
        raise ValueError("first-opt age/state sources are incomplete")
    return summaries, ages


def _terminal(settings, state, parameters):
    return predict_final_state(state, parameters, ctol=settings.model.strict_ctol,
                               max_iter=settings.model.max_final_state_iterations)


def _vaccinated_state(settings, context, first, coverage):
    total = np.asarray(context.initial_state.total, dtype=float)
    susceptible = susceptible_after_prevaccination(total - first, coverage, settings.vaccination.efficacy)
    protected = settings.vaccination.efficacy * coverage
    vaccinated_total = total - protected
    # Compute removed using the same subtraction as the terminal solver uses.
    # This represents exactly zero infection memory even at roundoff boundaries.
    return EpidemicState(vaccinated_total, susceptible, vaccinated_total - susceptible), protected


def _reopened_rt(susceptible, opened):
    return float(effective_reproduction_number(susceptible, opened.transmission_matrix, opened.effective_infectiousness))


def load_sources(settings, context, source_root=None):
    """Pin and replay the 202 accepted first-opt closure rows at R0=2."""
    root = Path(source_root or settings.output_root).resolve()
    _source_contract(settings, root)
    summaries, ages = _source_tables(root, settings.r0_values.index(R0))
    opened = final_state_parameters_after_terminal(context.open_parameters)
    sources = []
    for objective, total_index in product(OBJECTIVES, range(SIDE)):
        key = objective, total_index
        row = summaries[key]
        total = settings.closure_totals[total_index]
        initial, buffer = (_vector([float(row[f"{phase}_closure_{setting}"]) for setting in SETTINGS], 3)
                           for phase in ("first_opt", "buffer"))
        weights = context.objective_weights[objective]
        _same(float(row["target_closure_total"]), total, 1e-12)
        _same(context.resource_weights @ initial, total, 1e-8)
        _same([float(row[f"resource_weight_{setting}"]) for setting in SETTINGS], context.resource_weights, 1e-10)
        _same(float(row["transmission_scale"]), context.transmission_scale, 1e-12)
        first, direct = evaluate_fixed_states(context, settings, initial, strict=True)
        for phase, state in (("first", first), ("second", direct)):
            age_phase = "first" if phase == "first" else "second_after_reopening"
            age_rows = [ages[key, ("first_opt", age_phase), age] for age in range(8)]
            if tuple(item["age_group"] for item in age_rows) != tuple(context.mixing.age_labels):
                raise ValueError("source age groups differ from the model")
            _same([float(item["population_count"]) for item in age_rows], context.population_counts, 1e-6)
            _same([float(item["cumulative_infection_fraction"]) for item in age_rows], state)
            _same(float(row[f"first_opt_{phase}_{objective}_normalized"]), weights @ state, STATE_ATOL * weights.sum())
        age_rows = [ages[key, ("minimum_vaccination", "second_after_reopening"), age] for age in range(8)]
        minimum = _vector([float(item["vaccination_coverage_equivalent"]) for item in age_rows], 8)
        vaccinated, protected = _vaccinated_state(settings, context, first, minimum)
        vaccine_final = _terminal(settings, vaccinated, opened)
        vaccine_rt = _reopened_rt(vaccinated.susceptible, opened)
        _same([float(item["effective_protection_fraction"]) for item in age_rows], protected)
        _same([float(item["cumulative_infection_fraction"]) for item in age_rows], vaccine_final)
        _same(float(row["vaccination_rt_after"]), vaccine_rt)
        upper = prevaccination_coverage_upper_bounds(context.initial_state.total - first, settings.vaccination.efficacy)
        min_status = row["vaccination_status"]
        if min_status == "infeasible_with_configured_efficacy":
            _same(minimum, upper, 1e-12)
            if vaccine_rt <= settings.vaccination.rt_target + settings.vaccination.inequality_tolerance:
                raise ValueError("source maximum feasible vaccination does reach the saved Rt target")
            vmin = None
        elif min_status in ("already_below_target", "validated_minimum"):
            vmin = float(context.population_weights @ minimum)
            _same(float(row["vaccination_total_coverage_equivalent"]), vmin, 1e-10)
            _same(vaccine_final, first)
            if vaccine_rt > settings.vaccination.rt_target + settings.vaccination.inequality_tolerance:
                raise ValueError("source minimum vaccination does not attain the saved Rt target")
            if min_status == "already_below_target" and np.any(minimum != 0):
                raise ValueError("source already-protected case spends nonzero vaccine")
        else:
            raise ValueError(f"unrecognized threshold source status {min_status}")
        sources.append({"objective": objective, "r0": R0, "initial_index": total_index, "initial_intensity": total,
                        "initial_closure": initial.tolist(), "buffer_closure": buffer.tolist(), "first8": first.tolist(),
                        "direct_withdrawal_final8": direct.tolist(), "vmin": vmin, "minimum_coverage": minimum.tolist(),
                        "vmin_status": min_status, "minimum_vaccine_rt": vaccine_rt})
    return sources


class _Cell:
    """Strict B and C objective evaluation with finite bounded caches."""

    def __init__(self, settings, context, source, budget_index):
        if type(budget_index) is not int or not 0 <= budget_index < SIDE or source["objective"] not in OBJECTIVES or source["r0"] != R0:
            raise ValueError("unexpected cell coordinate")
        self.settings = settings
        self.context = context
        self.source = source
        self.budget_index = budget_index
        self.budget = budget_index / (SIDE - 1)
        self.first = _vector(source["first8"], 8)
        self.upper = prevaccination_coverage_upper_bounds(context.initial_state.total - self.first, settings.vaccination.efficacy)
        self.opened = final_state_parameters_after_terminal(context.open_parameters)
        self.population = context.population_weights
        self.weights = context.objective_weights[source["objective"]]
        self.scale = float(self.weights.sum())
        self.floor = self.score(self.first)
        self.seed = 20261204 + 100000 * OBJECTIVES.index(source["objective"]) + SIDE * source["initial_index"] + budget_index
        self.fixed_coverage = None
        self.vaccinated = None
        self.vaccine_final = None
        self.cache = {}

    def score(self, final):
        return float(self.weights @ final / self.scale)

    def fix_coverage(self, coverage):
        self.fixed_coverage = _vector(coverage, 8).copy()
        self.fixed_coverage.setflags(write=False)
        if not self.feasible("B", self.fixed_coverage):
            raise ValueError("invalid frozen vaccine policy")
        self.vaccinated, self.protected = _vaccinated_state(self.settings, self.context, self.first, self.fixed_coverage)
        self.vaccine_final = _terminal(self.settings, self.vaccinated, self.opened)
        self.cache.clear()

    def bound(self, stage):
        return self.upper if stage == "B" else np.ones(3)

    def feasible(self, stage, policy):
        policy = np.asarray(policy)
        limit = self.bound(stage)
        return bool(policy.shape == limit.shape and np.isfinite(policy).all() and np.all(policy >= -1e-12)
                    and np.all(policy <= limit + 1e-12)
                    and (stage == "C" or self.population @ policy <= self.budget + 1e-12))

    def repair(self, stage, policy, *, use_budget=True):
        limit = self.bound(stage)
        policy = np.asarray(policy, dtype=float)
        if policy.shape != limit.shape or not np.isfinite(policy).all():
            raise ValueError("optimizer produced a non-finite or malformed policy")
        clipped = np.clip(policy, 0, limit)
        if stage == "B" and use_budget:
            used = float(self.population @ clipped)
            if used > self.budget:
                clipped *= self.budget / used
        return clipped

    def phases(self, closure):
        if not self.feasible("C", closure) or self.vaccinated is None:
            raise ValueError("transition requires a feasible closure and frozen vaccine policy")
        if not np.any(closure):
            return self.vaccine_final, self.vaccine_final, _reopened_rt(self.vaccinated.total - self.vaccine_final, self.opened)
        matrix = self.context.model.transmission_matrix_for(expand_nonhome_closure(closure))
        transition = _terminal(self.settings, self.vaccinated, self.opened.updated(transmission_matrix=matrix))
        after = epidemic_state_after_terminal(self.vaccinated, transition)
        final = _terminal(self.settings, after, self.opened)
        return transition, final, _reopened_rt(after.susceptible, self.opened)

    def evaluate(self, stage, policy):
        # SLSQP may sample outside the aggregate constraint while building a
        # derivative. Keep the age bounds, which are physical restrictions.
        policy = self.repair(stage, policy, use_budget=False)
        key = stage, policy.tobytes()
        if key not in self.cache:
            if len(self.cache) >= 4096:
                self.cache.clear()
            if stage == "B":
                state, _ = _vaccinated_state(self.settings, self.context, self.first, policy)
                final = _terminal(self.settings, state, self.opened)
                detail = self.score(final), None
            else:
                transition, final, rt = self.phases(policy)
                detail = self.score(final), rt
            if not np.isfinite(detail[0]) or detail[0] < self.floor - 1e-12:
                raise RuntimeError("non-finite strict burden or violation of the lower bound")
            self.cache[key] = detail
        return self.cache[key]


def _distinct(cell, stage, candidates):
    result = []
    for candidate in candidates:
        candidate = cell.repair(stage, candidate)
        if all(np.max(np.abs(previous - candidate)) >= START_ATOL for previous in result):
            result.append(candidate)
    return result


def _priority(cell, order):
    coverage = np.zeros_like(cell.upper)
    remaining = cell.budget
    for index in order:
        coverage[index] = np.clip(remaining / cell.population[index], 0, cell.upper[index])
        remaining -= cell.population[index] * coverage[index]
    return coverage


def _threshold_candidates(cell, directions):
    zero = np.zeros(3)
    target = 1.0 - 1e-9
    if cell.evaluate("C", zero)[1] >= target:
        return []
    candidates = []
    for direction in directions:
        if cell.evaluate("C", direction)[1] <= target:
            continue
        crossing = brentq(lambda value: cell.evaluate("C", value * direction)[1] - target, 0, 1, xtol=1e-10)
        candidates.append(crossing * direction)
    return candidates


def _structural(cell, stage, rng, *, independent, stronger):
    if stage == "B":
        contacts = np.asarray(cell.context.mixing.total_contact_rates).sum(axis=1)
        descending = np.argsort(-contacts)
        burden_rates = cell.weights / cell.population
        return _distinct(cell, stage, [np.zeros(8), cell.source["minimum_coverage"], cell.upper,
                         *(_priority(cell, np.roll(descending, i)) for i in range(8)),
                         _priority(cell, np.argsort(-burden_rates)),
                         _priority(cell, np.argsort(-burden_rates * contacts)),
                         *(_priority(cell, rng.permutation(8)) for _ in range(20 if stronger else 6))])
    endpoints = [np.array(x) for x in product((0.0, 1.0), repeat=3)]
    levels = (0.25, 0.5, 0.75) if independent else (0.2, 0.4, 0.6, 0.8)
    if stronger:
        levels = (0.1, 0.25, 0.4, 0.6, 0.75, 0.9) if independent else (0.125, 0.25, 0.375, 0.5, 0.625, 0.75, 0.875)
    volume_grid = [np.array(x) for x in product((0.0, *levels, 1.0), repeat=3)]
    directions = [direction for direction in volume_grid if direction.max() == 1 and np.count_nonzero(direction) > 1]
    threshold = _threshold_candidates(cell, [*endpoints, *directions])
    return _distinct(cell, stage, [*endpoints, cell.source["buffer_closure"], *volume_grid, *threshold,
                                   *(rng.random(3) for _ in range(12))])


def _local(cell, stage, start, *, stronger):
    upper = cell.bound(stage)
    constraints = ()
    if stage == "B":
        constraints = LinearConstraint(cell.population, -np.inf, cell.budget)
    result = minimize(lambda x: cell.evaluate(stage, x)[0], start, method="SLSQP",
                      bounds=list(zip(np.zeros_like(upper), upper)), constraints=constraints,
                      options={"maxiter": 600 if stronger else 220, "ftol": 1e-12, "eps": 1e-7})
    end = cell.repair(stage, result.x)
    return end, bool(result.success)


def _global(cell, stage, seed, starts, *, stronger):
    rng = np.random.default_rng(seed)
    upper = cell.bound(stage)
    constraints = ()
    population_size = 48 if stronger else 24
    if stage == "B":
        constraints = LinearConstraint(cell.population, -np.inf, cell.budget)
    population = [*starts[:8], *(cell.repair(stage, rng.random(upper.size) * upper) for _ in range(population_size - min(8, len(starts))))]
    if stage == "B":
        population = np.asarray(population) * (1 - 1e-12)
    result = differential_evolution(lambda x: cell.evaluate(stage, x)[0], list(zip(np.zeros_like(upper), upper)),
                                    constraints=constraints, init=np.asarray(population), maxiter=128 if stronger else 48, tol=1e-8,
                                    atol=1e-10, polish=False, seed=seed, workers=1)
    return cell.repair(stage, result.x), bool(result.success)


def _finite_search(cell, stage, baseline, retained=(), *, independent=False, stronger=False):
    seed = cell.seed + (0 if stage == "B" else 10000003) + (100000007 if independent else 0)
    seed += 300000047 if stronger else 0
    cell.cache.clear()
    rng = np.random.default_rng(seed)
    candidates = _distinct(cell, stage, [baseline, *_structural(cell, stage, rng, independent=independent, stronger=stronger), *retained])
    evaluated = [(cell.evaluate(stage, candidate)[0], candidate) for candidate in candidates]
    ranked = [candidate for _, candidate in sorted(evaluated, key=lambda item: item[0])]
    if stage == "B":
        starts = candidates
    else:
        starts = _distinct(cell, stage, [baseline, *ranked[:24 if stronger else 10], *retained])
    endpoints, statuses = [], []
    for start in starts:
        endpoint, success = _local(cell, stage, start, stronger=stronger)
        endpoints.append(endpoint)
        statuses.append(success)
    seed_pool = [candidate for _, candidate in sorted([*evaluated, *((cell.evaluate(stage, x)[0], x) for x in endpoints)],
                                                       key=lambda item: item[0])]
    global_runs = []
    for repeat in range((1 if independent else 2) + int(stronger)):
        repeat_seed = seed + (repeat + 1) * 104729
        endpoint, success = _global(cell, stage, repeat_seed, seed_pool, stronger=stronger)
        polished, local_success = _local(cell, stage, endpoint, stronger=stronger)
        global_runs.append({"seed": repeat_seed, "endpoint": endpoint.tolist(), "polished": polished.tolist(),
                            "reported_success": success, "polish_reported_success": local_success})
        endpoints.extend((endpoint, polished))
    selected = min([baseline, *candidates, *endpoints], key=lambda x: cell.evaluate(stage, x)[0])
    result = {"seed": seed, "expected_distinct_starts": len(starts), "attempted_distinct_starts": len(statuses),
              "starts": [start.tolist() for start in starts], "local_endpoints": [x.tolist() for x in endpoints[:len(starts)]],
              "local_reported_success": statuses, "global_runs": global_runs}
    return selected, result


def _global_endpoints(search):
    return [np.asarray(run[key]) for run in search["global_runs"] for key in ("endpoint", "polished")]


def _search_and_audit(cell, stage, baseline, retained=(), *, stronger=False):
    policy, search = _finite_search(cell, stage, baseline, retained, stronger=stronger)
    auditor = _Cell(cell.settings, cell.context, cell.source, cell.budget_index)
    if stage == "C":
        auditor.fix_coverage(cell.fixed_coverage)
    audit_policy, audit = _finite_search(auditor, stage, policy, _global_endpoints(search), independent=True, stronger=stronger)
    return policy, audit_policy, search, audit


def _pass_record(cell, stage, policy, audit_policy, search, audit):
    score = cell.evaluate(stage, policy)[0]
    audited = cell.evaluate(stage, audit_policy)[0]
    return {"policy_sha256": policy_digest(policy),
              "strict_scaled_score": score, "audit_policy": audit_policy.tolist(), "audit_scaled_score": audited,
              "scaled_gap": max(0.0, score - audited), "numerical_evaluation_failure_count": 0,
              "feasible": cell.feasible(stage, policy) and cell.feasible(stage, audit_policy),
              "searched_coverage_sha256": policy_digest(cell.fixed_coverage) if stage == "C" else None,
              "search": search, "audit": audit}


def _gate(cell, stage, baseline, certificate=None):
    initial_pass = None
    if certificate:
        policy, audit_policy, search, audit = baseline, baseline, None, None
    else:
        policy, audit_policy, search, audit = _search_and_audit(cell, stage, baseline)
    record = _pass_record(cell, stage, policy, audit_policy, search, audit)
    if record["feasible"] and record["scaled_gap"] > GAP_ATOL and certificate is None:
        initial_pass = {"selected_policy": policy.tolist(), **record}
        # The independent audit only triggers the stronger preset. Its policy
        # never becomes a search start or a candidate for acceptance.
        policy, audit_policy, search, audit = _search_and_audit(cell, stage, policy, _global_endpoints(search), stronger=True)
        record = _pass_record(cell, stage, policy, audit_policy, search, audit)
    record.update(status="valid", certificate=certificate, initial_pass=initial_pass)
    if not record["feasible"] or record["scaled_gap"] > GAP_ATOL:
        raise ScientificGateError({"message": f"stage {stage} independent audit exceeds its acceptance gate",
                                   "status": "failed", "objective": cell.source["objective"], "initial_index": cell.source["initial_index"],
                                   "budget": cell.budget, "selected_policy": policy.tolist(), "gate": record})
    return policy, record


def _certificate(cell, stage, policy):
    score = cell.evaluate(stage, policy)[0]
    if stage == "B" and cell.budget == 0 and not np.any(policy):
        return "unique_zero_vaccine"
    if score - cell.floor <= 1e-10:
        if stage == "B":
            state, _ = _vaccinated_state(cell.settings, cell.context, cell.first, policy)
            rt = _reopened_rt(state.susceptible, cell.opened)
            final = _terminal(cell.settings, state, cell.opened)
        else:
            rt = _reopened_rt(cell.vaccinated.susceptible, cell.opened)
            _, final, _ = cell.phases(policy)
        if rt <= 1 + 1e-12 and np.max(np.abs(final - cell.first)) <= STATE_ATOL:
            return "attained_initial_burden_lower_bound"
    return None


def _policy_fields(cell, coverage, closure):
    transition, final, rt = cell.phases(closure)
    contacts = np.asarray(cell.context.mixing.total_contact_rates).sum(axis=1)
    resource_weights = cell.context.resource_weights
    initial = np.asarray(cell.source["initial_closure"], dtype=float)
    weights = cell.weights
    direct = cell.source["direct_withdrawal_final8"]
    total = float(resource_weights @ closure)
    return {"first8": cell.first.tolist(), "direct_withdrawal_final8": list(direct),
            "vaccine_only_final8": cell.vaccine_final.tolist(), "transitional_final8": transition.tolist(),
            "sequential_final8": final.tolist(), "protected8": cell.protected.tolist(), "initial_closure": initial.tolist(),
            "vaccine_coverage": coverage.tolist(), "transitional_closure": closure.tolist(),
            "first_final": float(weights @ cell.first), "direct_withdrawal_final": float(weights @ direct),
            "vaccine_only_final": float(weights @ cell.vaccine_final), "sequential_final": float(weights @ final),
            "reopened_rt_after_transition": rt, "vaccine_used": float(cell.population @ coverage), "transitional_closure_total": total,
            "sequential_vaccine_preference_pp": float(100 * ((cell.population * contacts) @ coverage / (cell.population @ contacts) - cell.population @ coverage)),
            "sequential_closure_preference_pp": float(100 * (total - closure.mean())),
            "initial_closure_preference_pp": float(100 * (resource_weights @ initial - initial.mean()))}


def solve_cell(settings, context, source, budget_index):
    """Search B without closure, freeze B, then independently search and audit C."""
    cell = _Cell(settings, context, source, budget_index)
    vaccine_start = cell.repair("B", source["minimum_coverage"])
    coverage, b_gate = _gate(cell, "B", vaccine_start, _certificate(cell, "B", vaccine_start))
    cell.fix_coverage(coverage)
    zero_closure = np.zeros(3)
    closure, c_gate = _gate(cell, "C", zero_closure, _certificate(cell, "C", zero_closure))
    return {"objective": source["objective"], "r0": R0, "initial_index": source["initial_index"], "budget_index": budget_index,
            "initial_intensity": source["initial_intensity"], "vaccine_budget": cell.budget, "vmin": source["vmin"],
            **_policy_fields(cell, coverage, closure), "B_scaled_audit_gap": b_gate["scaled_gap"],
            "C_scaled_audit_gap": c_gate["scaled_gap"], "B_gate": b_gate, "C_gate": c_gate}


def _replay_pass(cell, stage, gate, policy):
    if gate["numerical_evaluation_failure_count"] != 0 or not gate["feasible"]:
        raise ValueError(f"scientific gate failed at stage {stage}")
    audited = _vector(gate["audit_policy"], len(policy))
    if not cell.feasible(stage, policy) or not cell.feasible(stage, audited) or gate["policy_sha256"] != policy_digest(policy):
        raise ValueError(f"policy feasibility or digest mismatch at stage {stage}")
    if stage == "C" and gate["searched_coverage_sha256"] != policy_digest(cell.fixed_coverage):
        raise ValueError("C altered the frozen B vaccination policy")
    score = cell.evaluate(stage, policy)[0]
    audit_score = cell.evaluate(stage, audited)[0]
    _same(gate["strict_scaled_score"], score, 1e-12)
    _same(gate["audit_scaled_score"], audit_score, 1e-12)
    gap = max(0.0, score - audit_score)
    _same(gate["scaled_gap"], gap, 1e-12)
    return gap


def _validate_history(cell, stage, gate, *, stronger):
    for operation, trace, repeats in (("search", gate["search"], 2), ("audit", gate["audit"], 1)):
        starts = trace["starts"]
        expected = len(_distinct(cell, stage, starts))
        if not expected or len(starts) != expected or trace["expected_distinct_starts"] != expected or trace["attempted_distinct_starts"] != expected:
            raise ValueError(f"incomplete independent local {operation} coverage for {stage}")
        if len(trace["local_reported_success"]) != expected or len(trace["local_endpoints"]) != expected or len(trace["global_runs"]) != repeats + int(stronger):
            raise ValueError(f"incomplete optimizer history in stage {stage} {operation}")
        bound = gate["strict_scaled_score"] if operation == "search" else gate["audit_scaled_score"]
        retained = [*starts, *trace["local_endpoints"],
                    *(run[key] for run in trace["global_runs"] for key in ("endpoint", "polished"))]
        for candidate in retained:
            if not cell.feasible(stage, candidate) or cell.evaluate(stage, candidate)[0] < bound - 1e-12:
                raise ValueError(f"inconsistent replayed policy in stage {stage} {operation}")
    if gate["search"]["seed"] == gate["audit"]["seed"]:
        raise ValueError("audit and search seeds alias")


def _validate_stage(cell, stage, gate, policy, saved_gap):
    gap = _replay_pass(cell, stage, gate, policy)
    _same(saved_gap, gap, 1e-12)
    if gate["status"] != "valid" or gap > GAP_ATOL:
        raise ValueError(f"independent optimization gap exceeds 1e-6 at stage {stage}")
    initial = gate["initial_pass"]
    if gate["certificate"] is not None:
        if gate["certificate"] != _certificate(cell, stage, policy) or gate["search"] is not None or gate["audit"] is not None or initial is not None:
            raise ValueError(f"cannot independently replay the analytic {stage} certificate")
        if policy_digest(gate["audit_policy"]) != policy_digest(policy) or (stage == "C" and np.any(policy != 0)):
            raise ValueError("analytical policy differs from its independently replayed baseline")
        return
    if initial is not None:
        if _replay_pass(cell, stage, initial, _vector(initial["selected_policy"], len(policy))) <= GAP_ATOL:
            raise ValueError("stronger search was triggered without an independent audit gap")
        _validate_history(cell, stage, initial, stronger=False)
        if (gate["strict_scaled_score"] > initial["strict_scaled_score"] + 1e-12
                or gate["search"]["seed"] == initial["search"]["seed"] or gate["audit"]["seed"] == initial["audit"]["seed"]):
            raise ValueError("stronger search lost the original search incumbent or reused an optimizer seed")
    _validate_history(cell, stage, gate, stronger=initial is not None)


def validate_cell(settings, context, source, row):
    """Check stage bindings, independently replay outcomes, and check equations."""
    cell = _Cell(settings, context, source, row["budget_index"])
    for key in ("objective", "initial_index", "initial_intensity", "r0", "vmin"):
        if row[key] != source[key]:
            raise ValueError(f"source association mismatch: {key}")
    if row["vaccine_budget"] != cell.budget:
        raise ValueError("vaccine budget index does not match saved coordinate")
    coverage = _vector(row["vaccine_coverage"], 8)
    closure = _vector(row["transitional_closure"], 3)
    _validate_stage(cell, "B", row["B_gate"], coverage, row["B_scaled_audit_gap"])
    cell.fix_coverage(coverage)
    _validate_stage(cell, "C", row["C_gate"], closure, row["C_scaled_audit_gap"])
    replay = _policy_fields(cell, coverage, closure)
    for key, value in replay.items():
        _same(row[key], value, 1e-10)
    if not cell.floor - 1e-12 <= cell.score(row["sequential_final8"]) <= cell.score(row["vaccine_only_final8"]) + 1e-12 <= cell.score(row["direct_withdrawal_final8"]) + 2e-12:
        raise ValueError("sequential, vaccine-only and direct-withdrawal burden ordering failed")
    transition = _vector(row["transitional_final8"], 8)
    final = _vector(row["sequential_final8"], 8)
    vaccinated_total = cell.vaccinated.total
    if np.any(transition < cell.first - 1e-12) or np.any(final < transition - 1e-12) or np.any(final > vaccinated_total + 1e-12):
        raise ValueError("transitional closure violates cumulative infection or protection bounds")
    memoryless = cell.opened.effective_infectiousness
    transition_matrix = cell.context.model.transmission_matrix_for(expand_nonhome_closure(closure))
    opened_matrix = cell.opened.transmission_matrix
    transition_rhs = vaccinated_total - (vaccinated_total - cell.first) * np.exp(-(transition_matrix @ (memoryless * (transition - cell.first))))
    final_rhs = vaccinated_total - (vaccinated_total - transition) * np.exp(-(opened_matrix @ (memoryless * (final - transition))))
    residual = max(float(np.max(np.abs(transition_rhs - transition))), float(np.max(np.abs(final_rhs - final))))
    if residual > STATE_ATOL:
        raise ValueError("independent final-size equation residual exceeds tolerance")
    return {"maximum_equation_residual": residual, "maximum_scaled_gap": max(row["B_scaled_audit_gap"], row["C_scaled_audit_gap"])}
