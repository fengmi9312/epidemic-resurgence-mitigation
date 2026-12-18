"""Optimize the three closure penalties and strictly replay the selected policies."""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
import gzip
from itertools import product
import math
import os
from time import perf_counter

import numpy as np
from scipy.optimize import differential_evolution, minimize

from .science import (CAPS, CONFIG, LOG, OBJECTIVES, OUTPUT, PENALTIES, R0_VALUES, SETTINGS, allocation_metrics,
                      atomic_path, build_evaluator, check_formal_totals, checked, load_study, read_json, record, save_json)


BOUNDS = ((0.0, 1.0),) * 3
FIELDS = (
    "r0_index", "r0", "objective", "penalty", "loss_cap", *(f"closure_{setting}" for setting in SETTINGS),
    "closure_total", "closure_inequality", "setting_preference_pp", "on_cumulative_infections", "post_cumulative_infections",
    "on_deaths", "post_deaths", *(f"s_on_{index}" for index in range(8)), "relative_loss", "cap_bound", "selected_penalty",
)
_WORKER_INPUTS = None


class CandidatePool:
    """One strict terminal replay per distinct policy, shared across penalties and outcomes."""

    def __init__(self, evaluator):
        self.evaluator = evaluator
        self.evaluations = {}

    def evaluate(self, rates):
        rates = np.clip(np.asarray(rates, dtype=float), 0.0, 1.0)
        key = tuple(rates)
        evaluation = self.evaluations.get(key)
        if evaluation is None:
            evaluation = self.evaluator.evaluate(rates, strict=True)
            if not all(np.isfinite(evaluation.normalized_totals[objective]).all() for objective in OBJECTIVES):
                raise ValueError("strict terminal replay returned a nonfinite burden")
            self.evaluations[key] = evaluation
        return evaluation

    def outcome(self, rates, objective, phase=1):
        return self.evaluate(rates).normalized_totals[objective][phase]

    def best_reference(self, objective):
        return min(self.evaluations.values(), key=lambda item: (item.normalized_totals[objective][1], tuple(item.closure)))

    def feasible(self, objective, bound, positive_closure=False):
        return [item for item in self.evaluations.values()
                if item.normalized_totals[objective][1] <= np.nextafter(bound, np.inf)
                and (not positive_closure or np.any(item.closure > 0))]


def _manifest_sha256():
    manifest = LOG / "runtime" / "execution_manifest.json"
    digest = record(manifest)["sha256"]
    bound = os.environ.get("CLOSURE_PENALTY_MANIFEST_SHA256", digest)
    if digest != bound:
        raise ValueError("worker manifest differs from the released manifest")
    return digest


def _local(fun, initial, maxiter, *, constraints=(), jac=None):
    result = minimize(fun, initial, method="SLSQP", bounds=BOUNDS, constraints=constraints, jac=jac,
                      options={"maxiter": maxiter, "ftol": 1e-12, "eps": 1e-7})
    if not np.isfinite(result.x).all():
        raise ValueError("SLSQP returned nonfinite closure rates")
    return np.clip(result.x, 0.0, 1.0), {"success": bool(result.success), "status": int(result.status),
                                           "iterations": int(result.nit), "evaluations": int(result.nfev)}


def _baseline(pool, objective, config, rng):
    initial_reference = pool.best_reference(objective)
    scale = initial_reference.normalized_totals[objective][1]
    if not np.isfinite(scale) or scale <= 0:
        raise ValueError("relative loss requires a positive finite reference burden")
    diagnostics = []

    def score(rates):
        return pool.outcome(rates, objective) / scale

    for _ in range(config["baseline_de_repeats"]):
        seed = int(rng.integers(0, 2**32 - 1))
        result = differential_evolution(
            score, BOUNDS, rng=np.random.default_rng(seed), maxiter=config["baseline_de_maxiter"],
            popsize=config["baseline_de_popsize"], tol=1e-9, atol=1e-11, polish=False,
            x0=initial_reference.closure, workers=1,
        )
        polished, report = _local(score, result.x, config["local_maxiter"])
        best = min((result.x, polished), key=score)
        diagnostics.append({"seed": seed, "de_converged": bool(result.success), "iterations": int(result.nit),
                            "local": report, "post": pool.outcome(best, objective)})
    polished, report = _local(score, initial_reference.closure, config["local_maxiter"])
    diagnostics.append({"seed": None, "local": report, "post": pool.outcome(polished, objective)})
    return diagnostics


def _penalty_value(item, weights, penalty, objective):
    if penalty == "total":
        return float(item.closure @ weights)
    if penalty == "fairness":
        return allocation_metrics(item.closure, weights)[1]
    if penalty == "first_final":
        return item.normalized_totals[objective][0]
    raise ValueError(f"unknown closure penalty {penalty}")


def _penalty_order(item, weights, penalty, objective):
    return (_penalty_value(item, weights, penalty, objective), float(item.closure @ weights), item.normalized_totals[objective][1], tuple(item.closure))


def _select(pool, weights, penalty, objective, bound):
    feasible = pool.feasible(objective, bound, positive_closure=penalty == "fairness")
    if not feasible:
        raise ValueError(f"no strictly feasible candidate for {objective} {penalty}")
    chosen = min(feasible, key=lambda item: _penalty_order(item, weights, penalty, objective))
    if penalty == "fairness":
        target = _penalty_value(chosen, weights, penalty, objective)
        tied = [item for item in feasible if _penalty_value(item, weights, penalty, objective) <= target + 1e-10]
        chosen = min(tied, key=lambda item: (float(item.closure @ weights), item.normalized_totals[objective][1], tuple(item.closure)))
    return chosen


def _repair_feasibility(pool, objective, cap, reference, candidate):
    bound = (1.0 + cap) * reference.normalized_totals[objective][1]
    violation = pool.outcome(candidate, objective) / bound - 1.0
    if violation <= 0:
        return candidate
    if violation > 1e-5:
        return None
    low, high = 0.0, 1.0
    for _ in range(34):
        fraction = (low + high) / 2
        point = reference.closure + fraction * (candidate - reference.closure)
        if pool.outcome(point, objective) <= bound:
            low = fraction
        else:
            high = fraction
    return reference.closure + low * (candidate - reference.closure)


def _penalty_search(pool, weights, objective, penalty, cap, reference, config, rng):
    scale = reference.normalized_totals[objective][1]
    bound = (1 + cap) * scale
    fairness = penalty == "fairness"
    minimum_positive = config["minimum_positive_closure"]
    constraints = [{"type": "ineq", "fun": lambda rates: 1 + cap - pool.outcome(rates, objective) / scale}]

    def score(rates):
        if penalty == "total":
            return float(rates @ weights)
        if fairness:
            inequality = allocation_metrics(rates, weights)[1]
            return 3.0 if inequality is None else inequality
        return pool.outcome(rates, objective, 0) / scale

    gradient = None
    if penalty == "total":
        gradient = lambda _rates: weights
    if fairness:
        constraints.append({"type": "ineq", "fun": lambda rates: float(rates @ weights) - minimum_positive,
                            "jac": lambda _rates: weights})

        def gradient(rates):
            total = float(rates @ weights)
            if total < minimum_positive:
                return np.zeros(3)
            moment = float(np.square(rates) @ weights)
            return 2 * weights * (rates * total - moment) / total**3

    eligible = pool.feasible(objective, bound, positive_closure=fairness)
    ordered = sorted(eligible, key=lambda item: _penalty_order(item, weights, penalty, objective))
    proposals = [reference.closure, *(item.closure for item in ordered)]
    starts = []
    for rates in proposals:
        if fairness and rates @ weights < minimum_positive:
            continue
        if all(np.max(np.abs(rates - prior)) > 0.025 for prior in starts):
            starts.append(rates.copy())
        if len(starts) >= max(1, config["penalty_starts"] - 3):
            break
    if fairness:
        uniform = [item for item in eligible if np.ptp(item.closure) == 0 and item.closure[0] > 0]
        if uniform:
            start = min(uniform, key=lambda item: item.closure[0]).closure
            starts.append(start.copy())
            # On the uniform ray, an admissible point gives an exact F=0 candidate.
            if pool.outcome(np.zeros(3), objective) > bound:
                low, high = 0.0, float(start[0])
                for _ in range(32):
                    factor = (low + high) / 2
                    if pool.outcome(np.full(3, factor), objective) <= bound:
                        high = factor
                    else:
                        low = factor
                pool.evaluate(np.full(3, high))
    while len(starts) < config["penalty_starts"]:
        starts.append(rng.uniform(0.0, 1.0, 3))

    diagnostics = []
    for start in starts:
        candidate, diagnostic = _local(score, start, config["local_maxiter"], constraints=constraints, jac=gradient)
        retained = _repair_feasibility(pool, objective, cap, reference, candidate)
        eligible_result = retained is not None and (not fairness or retained @ weights > 0.0)
        if eligible_result:
            item = pool.evaluate(retained)
            diagnostic.update({"closure": retained.tolist(), "post": item.normalized_totals[objective][1],
                               "value": _penalty_value(item, weights, penalty, objective)})
        diagnostic["retained_feasible"] = bool(eligible_result)
        diagnostics.append(diagnostic)
    return diagnostics


def _row(index, item, objective, penalty, cap, baseline, weights, context):
    total, inequality, preference = allocation_metrics(item.closure, weights)
    reference_post = baseline.normalized_totals[objective][1]
    row = {"r0_index": index, "r0": R0_VALUES[index], "objective": objective, "penalty": penalty,
           "loss_cap": cap, "closure_total": total, "closure_inequality": inequality, "setting_preference_pp": preference,
           "relative_loss": item.normalized_totals[objective][1] / reference_post - 1.0,
           "cap_bound": reference_post * (1 + cap),
           "selected_penalty": None if penalty == "reference" else _penalty_value(item, weights, penalty, objective)}
    row.update({f"closure_{setting}": float(rate) for setting, rate in zip(SETTINGS, item.closure, strict=True)})
    for target in OBJECTIVES:
        row[f"on_{target}"], row[f"post_{target}"] = item.normalized_totals[target]
    susceptible = np.asarray(context.initial_state.total).reshape(-1) - item.cumulative_states[0]
    row.update({f"s_on_{index}": float(value) for index, value in enumerate(susceptible)})
    return row


def _grid_cases():
    gate = read_json(OUTPUT / "grid_candidates.json")
    if gate["status"] != "valid" or gate["error_count"] != 0 or gate["manifest_sha256"] != _manifest_sha256():
        raise ValueError("the full grid candidate gate is incomplete")
    cases = {(case["r0"], case["objective"]): case for case in gate["cases"]}
    if len(gate["cases"]) != 4 or set(cases) != {(r0, objective) for r0 in (3, 9) for objective in OBJECTIVES}:
        raise ValueError("the grid candidate gate has missing or duplicate objectives")
    return cases, gate["grid"]


def _grid_penalty_proposals(grid_record, r0, weights):
    """Select full-grid optima as eligible proposals before continuous refinement."""
    checked_grid = checked(OUTPUT / "grid.npz")
    if record(checked_grid) != grid_record:
        raise ValueError("grid candidate data differ from their validated receipt")
    with np.load(checked_grid, allow_pickle=False) as archive:
        if (tuple(archive["r0"]) != (3, 9) or tuple(archive["objectives"]) != OBJECTIVES
                or tuple(archive["settings"]) != SETTINGS or str(archive["manifest_sha256"]) != _manifest_sha256()
                or not np.array_equal(archive["contact_weights"], weights)):
            raise ValueError("grid coordinates or policy weights differ")
        rates = archive["rates"]
        side = int(np.where(archive["r0"] == r0)[0][0])
        on = archive["on"][side].reshape(-1, len(OBJECTIVES))
        post = archive["post"][side].reshape(-1, len(OBJECTIVES))
    coordinates = np.indices((len(rates),) * len(SETTINGS), dtype=np.int16).reshape(len(SETTINGS), -1).T
    allocations = rates[coordinates]
    totals = allocations @ weights
    positive = totals > 0.0
    equality = np.full(len(totals), np.inf)
    shares = allocations[positive] * weights / totals[positive, None]
    equality[positive] = np.sum((shares - weights) ** 2 / weights, axis=1)
    return allocations, totals, equality, on, post


def _add_grid_candidates(pool, objective, penalty, cap, reference, grid):
    allocations, totals, equality, on, post = grid
    index = OBJECTIVES.index(objective)
    bound = (1 + cap) * reference.normalized_totals[objective][1]
    eligible = post[:, index] <= bound
    metrics = {"total": totals, "fairness": equality, "first_final": on[:, index]}[penalty]
    if penalty == "fairness":
        eligible &= totals > 0.0
    points = np.flatnonzero(eligible)
    if not len(points):
        return
    # Include the strict grid winner and several spatially distinct alternatives.
    order = np.lexsort((post[points, index], totals[points], metrics[points]))
    selected = []
    for candidate in allocations[points[order]]:
        if all(np.max(np.abs(candidate - previous)) > 0.025 for previous in selected):
            pool.evaluate(candidate)
            selected.append(candidate)
        if len(selected) == 3:
            break


def _initialize(require_grid=True):
    global _WORKER_INPUTS
    study = load_study()
    context, _ = build_evaluator(study, R0_VALUES[0])
    audit = check_formal_totals(study, context)
    cases, grid = _grid_cases() if require_grid else ({}, None)
    _WORKER_INPUTS = study, audit, cases, grid


def solve(index, *, pilot_mode=False):
    started = perf_counter()
    study, audit, grid_cases, grid_record = _WORKER_INPUTS
    context, evaluator = build_evaluator(study, R0_VALUES[index])
    weights = context.resource_weights
    if not np.array_equal(weights, audit["weights"]):
        raise ValueError("plot weights changed between contexts")
    config = study.sweep if not pilot_mode else {**study.sweep, "baseline_de_repeats": 1, "baseline_de_maxiter": 12,
                                                "coarse_count": 3, "penalty_starts": 3}
    penalties = PENALTIES if not pilot_mode else ("total",)
    caps = CAPS if not pilot_mode else CAPS[:1]
    rng = np.random.default_rng(config["seed"] + index)
    pool = CandidatePool(evaluator)
    grid = _grid_penalty_proposals(grid_record, R0_VALUES[index], weights) if (R0_VALUES[index], OBJECTIVES[0]) in grid_cases else None
    for rates in product(np.linspace(0.0, 1.0, config["coarse_count"]), repeat=3):
        pool.evaluate(rates)
    for rate in (1e-8, 0.01, 0.05, 0.1, 0.2, 0.35, 0.65, 0.8, 0.9, 0.95):
        pool.evaluate(np.full(3, rate))
    for reference in audit["references"].values():
        for objective in OBJECTIVES:
            for rates in reference[index, objective]:
                pool.evaluate(rates)
    for objective in OBJECTIVES:
        candidate = grid_cases.get((R0_VALUES[index], objective))
        if candidate:
            evaluation = pool.evaluate(candidate["closure"])
            if not np.isclose(evaluation.normalized_totals[objective][1], candidate["post"], rtol=1e-11, atol=1e-13):
                raise ValueError("saved grid reference failed strict replay")

    initial_references = {objective: pool.best_reference(objective).normalized_totals[objective][1] for objective in OBJECTIVES}
    baseline_diagnostics = {objective: _baseline(pool, objective, config, rng) for objective in OBJECTIVES}
    diagnostics = {}
    refreezes = []
    for pass_index in range(config["baseline_refreeze_limit"]):
        references = {objective: pool.best_reference(objective) for objective in OBJECTIVES}
        for objective in OBJECTIVES:
            for cap in reversed(caps):
                for penalty in penalties:
                    if grid is not None:
                        _add_grid_candidates(pool, objective, penalty, cap, references[objective], grid)
                    diagnostics[objective, cap, penalty] = _penalty_search(pool, weights, objective, penalty, cap, references[objective], config, rng)
        revised = {objective: pool.best_reference(objective) for objective in OBJECTIVES}
        relative_changes = {objective: 1.0 - revised[objective].normalized_totals[objective][1] / references[objective].normalized_totals[objective][1]
                            for objective in OBJECTIVES}
        if max(relative_changes.values()) <= config["refreeze_relative_tolerance"]:
            references = revised
            break
        refreezes.append({"pass": pass_index + 1, "relative_improvements": relative_changes})
    else:
        raise RuntimeError(f"baseline for R0={R0_VALUES[index]} still improves after bounded refreezes")

    rows, warnings = [], []
    for objective in OBJECTIVES:
        reference = references[objective]
        reference_post = reference.normalized_totals[objective][1]
        stages = baseline_diagnostics[objective]
        gaps = [stage["post"] / reference_post - 1 for stage in stages if stage["seed"] is not None]
        if any(gap > config["baseline_relative_agreement"] for gap in gaps):
            warnings.append({"objective": objective, "penalty": "reference", "warning": "baseline_DE_search_disagreement"})
        rows.append(_row(index, reference, objective, "reference", 0.0, reference, weights, context))
        for cap in caps:
            bound = (1 + cap) * reference_post
            for penalty in penalties:
                runs = diagnostics[objective, cap, penalty]
                winner = _select(pool, weights, penalty, objective, bound)
                value = _penalty_value(winner, weights, penalty, objective)
                agreement = 0
                for run in runs:
                    if "value" in run and run["post"] <= np.nextafter(bound, np.inf):
                        tolerance = max(1e-10, config["penalty_relative_agreement"] * abs(value))
                        if run["value"] <= value + tolerance:
                            agreement += 1
                known_lower_bound_reached = (penalty == "total" and value <= 1e-12) or (penalty == "fairness" and value <= 1e-10)
                if agreement < 2 and not known_lower_bound_reached:
                    warnings.append({"objective": objective, "cap": cap, "penalty": penalty, "warning": "local_search_disagreement", "agreement_count": agreement})
                rows.append(_row(index, winner, objective, penalty, cap, reference, weights, context))
    return {"r0_index": index, "r0": R0_VALUES[index], "rows": rows, "warnings": warnings,
            "candidate_count": len(pool.evaluations), "elapsed_seconds": perf_counter() - started,
            "initial_references": initial_references, "baseline_diagnostics": baseline_diagnostics, "refreezes": refreezes,
            "penalty_diagnostics": [{"objective": obj, "cap": cap, "penalty": penalty, "runs": runs}
                                    for (obj, cap, penalty), runs in diagnostics.items()]}


def pilot():
    _initialize(require_grid=False)
    _, audit, _, _ = _WORKER_INPUTS
    results = []
    for r0 in (1.1, 3, 9):
        result = solve(R0_VALUES.index(r0), pilot_mode=True)
        _validate_cell(result, pilot_mode=True)
        results.append({key: result[key] for key in ("r0", "candidate_count", "elapsed_seconds", "warnings")})
    return {"status": "valid", "error_count": 0, "weights": audit["weights"], "contact_input": audit["contact_input"],
            "reference_records": audit["reference_records"], "maximum_absolute_total_residual": audit["maximum_absolute_total_residual"],
            "pilot_cases": results, "interpretation": "bounded representative searches and a fresh strict terminal replay"}


def _cell_path(index):
    return OUTPUT / "sweep_cells" / f"r0_{index:03d}.json"


def _compute_cell(index):
    path = checked(_cell_path(index))
    digest = _manifest_sha256()
    if path.exists():
        previous = read_json(path)
        if previous["r0_index"] != index or previous["manifest_sha256"] != digest:
            raise ValueError(f"existing sweep cell incompatible: {path}")
        return {"r0_index": index, "reused": True}
    result = solve(index)
    result["manifest_sha256"] = digest
    save_json(path, result)
    return {"r0_index": index, "elapsed_seconds": result["elapsed_seconds"], "candidate_count": result["candidate_count"],
            "warning_count": len(result["warnings"])}


def compute(chunk_index, chunk_count, workers):
    if not 1 <= chunk_count <= len(R0_VALUES) or not 0 <= chunk_index < chunk_count or workers < 1:
        raise ValueError("invalid sweep chunk or worker count")
    indices = list(range(chunk_index, len(R0_VALUES), chunk_count))
    if len(indices) == 1 or workers == 1:
        _initialize()
        results = [_compute_cell(index) for index in indices]
    else:
        with ProcessPoolExecutor(max_workers=min(workers, len(indices)), initializer=_initialize) as pool:
            results = list(pool.map(_compute_cell, indices))
    return {"status": "valid", "error_count": 0, "stage": "sweep-compute", "chunk_index": chunk_index,
            "chunk_count": chunk_count, "cases": results}


def _validate_cell(result, *, pilot_mode=False):
    index = result["r0_index"]
    study = load_study()
    context, evaluator = build_evaluator(study, R0_VALUES[index])
    weights = context.resource_weights
    caps = CAPS if not pilot_mode else CAPS[:1]
    penalties = PENALTIES if not pilot_mode else ("total",)
    expected = {(objective, "reference", 0.0) for objective in OBJECTIVES}
    expected |= {(objective, penalty, cap) for objective in OBJECTIVES for penalty in penalties for cap in caps}
    mapped = {(row["objective"], row["penalty"], row["loss_cap"]): row for row in result["rows"]}
    if result["r0"] != R0_VALUES[index] or len(mapped) != len(expected) or len(mapped) != len(result["rows"]) or set(mapped) != expected:
        raise ValueError(f"incomplete policies in sweep cell {index}")
    references = {}
    for objective in OBJECTIVES:
        reference = mapped[objective, "reference", 0.0]
        rates = np.array([reference[f"closure_{setting}"] for setting in SETTINGS])
        references[objective] = evaluator.evaluate(rates, strict=True)
        if references[objective].normalized_totals[objective][1] <= 0:
            raise ValueError(f"invalid reference burden at {index} {objective}")
    for key, row in mapped.items():
        objective, penalty, cap = key
        rates = np.array([row[f"closure_{setting}"] for setting in SETTINGS])
        current = evaluator.evaluate(rates, strict=True)
        replay = _row(index, current, objective, penalty, cap, references[objective], weights, context)
        for name, value in replay.items():
            same_value = math.isclose(value, row[name], rel_tol=1e-11, abs_tol=1e-13) if isinstance(value, float) else value == row[name]
            if not same_value:
                raise ValueError(f"strict row replay differs at {index} {key} {name}")
        current_post = current.normalized_totals[objective][1]
        if current_post > np.nextafter(replay["cap_bound"], np.inf) or (penalty == "fairness" and replay["closure_inequality"] is None):
            raise ValueError(f"relative loss cap or fairness domain violated at {index} {key}")
        for alternate in OBJECTIVES:
            if current.normalized_totals[alternate][1] < references[alternate].normalized_totals[alternate][1] * (1 - study.sweep["refreeze_relative_tolerance"]):
                raise ValueError(f"selected policy beats frozen reference at {index} {key}")
    return {"r0_index": index, "rows": len(mapped)}


def _replay_file(index):
    result = read_json(_cell_path(index))
    if result["r0_index"] != index or result["manifest_sha256"] != _manifest_sha256():
        raise ValueError(f"sweep cell provenance differs {index}")
    _validate_cell(result)
    return result


def aggregate(workers=1):
    digest = _manifest_sha256()
    if workers < 1:
        raise ValueError("aggregate worker count must be positive")
    paths = [_cell_path(index) for index in range(len(R0_VALUES))]
    if set(checked(OUTPUT / "sweep_cells").glob("r0_*.json")) != set(paths):
        raise ValueError("unexpected or missing sweep cell files")
    before = [record(path) for path in paths]
    if workers == 1:
        cells = [_replay_file(index) for index in range(len(R0_VALUES))]
    else:
        with ProcessPoolExecutor(max_workers=min(workers, len(R0_VALUES))) as pool:
            cells = list(pool.map(_replay_file, range(len(R0_VALUES))))
    if [record(path) for path in paths] != before:
        raise ValueError("sweep cell files changed during independent replay")
    path = OUTPUT / "summary.csv.gz"
    with atomic_path(path) as temporary:
        with gzip.open(checked(temporary), "xt", encoding="utf-8", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=FIELDS)
            writer.writeheader()
            for cell in cells:
                writer.writerows(cell["rows"])
    warnings = [{"r0_index": cell["r0_index"], **warning} for cell in cells for warning in cell["warnings"]]
    rows = sum(len(cell["rows"]) for cell in cells)
    expected_rows = len(R0_VALUES) * len(OBJECTIVES) * (1 + len(CAPS) * len(PENALTIES))
    if rows != expected_rows:
        raise ValueError("unexpected aggregate policy count")
    context, _ = build_evaluator(load_study(), R0_VALUES[0])
    sources = check_formal_totals(load_study(), context)
    receipt = {"status": "valid_with_warnings" if warnings else "valid", "error_count": 0,
               "manifest_sha256": digest, "rows": rows, "row_count": rows, "expected_rows": expected_rows,
               "r0_count": len(R0_VALUES), "artifacts": {"summary": record(path)}, "config": record(CONFIG),
               "input_cells": before, "warning_count": len(warnings), "warnings": warnings,
               "contact_input": sources["contact_input"], "resource_weights": sources["weights"],
               "reference_records": sources["reference_records"], "maximum_absolute_total_residual": sources["maximum_absolute_total_residual"]}
    save_json(OUTPUT / "sweep_validation.json", receipt)
    return {key: receipt[key] for key in ("status", "error_count", "rows", "warning_count", "artifacts")}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", choices=("pilot", "compute", "aggregate"), required=True)
    parser.add_argument("--chunk-index", type=int, default=0)
    parser.add_argument("--chunk-count", type=int, default=1)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args(argv)
    if args.stage == "pilot":
        result = pilot()
    elif args.stage == "compute":
        result = compute(args.chunk_index, args.chunk_count, args.workers)
    else:
        result = aggregate(args.workers)
    import json
    print(json.dumps(result, allow_nan=False), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
