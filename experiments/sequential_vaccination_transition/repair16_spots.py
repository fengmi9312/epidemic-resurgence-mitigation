"""Primary-death-only targeted repair for the chunk-16 visual patch.

The module is deliberately additive.  It authenticates the accepted original
chunk, keeps vaccination bytes fixed, searches one finite rectangle plus a
one-cell halo, and publishes a separate complete compact chunk.  Neighboring
policies are starts only; they never enter the objective or the acceptance
ordering.
"""
from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor
from copy import deepcopy
import hashlib
import math
from pathlib import Path
from types import SimpleNamespace
import time

import numpy as np
from scipy.optimize import differential_evolution

from experiments.joint_vaccination_transition.engine import policy_vector, screening_candidates, source_context
from experiments.joint_vaccination_transition.validation import validate_method
from . import optimization as opt, simple_grid as grid, sources as source_data


CHUNK = 16
SIDE = 101
_WORKER = None


def pin(path):
    path = grid.owned(path)
    payload = path.read_bytes()
    return {"path": path.relative_to(grid.ROOT).as_posix(), "bytes": len(payload), "sha256": hashlib.sha256(payload).hexdigest()}


def target_coordinates(config):
    region = config["target_region"]
    i0, i1 = region["initial_indices"]
    b0, b1 = region["budget_indices"]
    values = [(i, b) for i in range(i0, i1 + 1) for b in range(b0, b1 + 1)]
    if len(values) != region["cell_count"] or len(values) != 552:
        raise ValueError("target rectangle must contain exactly 552 cells")
    return values


def shard_coordinates(config, shard):
    count = config["shard_count"]
    if type(shard) is not int or not 0 <= shard < count:
        raise ValueError("invalid target shard")
    values = target_coordinates(config)[shard::count]
    if len(values) != 46:
        raise ValueError("each of the twelve shards must own exactly 46 cells")
    return values


def donor_coordinates(initial, budget, distances):
    values = []
    for distance in distances:
        for di, db in ((-distance, 0), (distance, 0), (0, -distance), (0, distance),
                       (-distance, -distance), (-distance, distance), (distance, -distance), (distance, distance)):
            coordinate = (initial + di, budget + db)
            if 0 <= coordinate[0] < SIDE and 0 <= coordinate[1] < SIDE and coordinate not in values:
                values.append(coordinate)
    return values


def strict_winner(incumbent_policy, incumbent_score, candidates, epsilon):
    """Return a candidate only when the primary score improves beyond epsilon."""
    incumbent = np.asarray(incumbent_policy, dtype=float)
    best_policy, best_score, best_method = incumbent, float(incumbent_score), "retain_incumbent"
    for candidate in candidates:
        score = float(candidate["strict_scaled_score"])
        if score < best_score:
            best_policy = np.asarray(candidate["policy"], dtype=float)
            best_score, best_method = score, candidate["method"]
    if best_score >= float(incumbent_score) - epsilon:
        return incumbent, float(incumbent_score), "retain_incumbent"
    return best_policy, best_score, best_method


def _binding(config, sources):
    return {"version": config["version"], "config_sha256": config["config_sha256"], "manifest_sha256": config["manifest_sha256"],
            "base_chunk_sha256": config["base_chunk_record"]["sha256"], "source_identity_sha256": grid.json_sha256(sources.identity), "chunk_index": CHUNK}


def _validate_contract(config, base_config, sources):
    region = config["target_region"]
    if (config.get("chunk_index"), config.get("profile"), config.get("r0"), config.get("objective")) != (CHUNK, "v6", 5.0, "deaths"):
        raise ValueError("repair is limited to chunk16 v6/R0=5/deaths")
    if config["base_manifest_sha256"] != "f820c9718e4f1eb8fc81e80f8b3edebc0f8b961322a8a07aff36121b8b708848" or base_config["version"] != "v2_restart":
        raise ValueError("wrong original restart lineage")
    if region != {"core_initial_indices": [45, 65], "core_budget_indices": [14, 35], "halo_cells": 1,
                  "initial_indices": [44, 66], "budget_indices": [13, 36], "cell_count": 552}:
        raise ValueError("target core or one-cell halo changed")
    if config["shard_count"] != 12 or config["strict_improvement_epsilon"] != 1e-10 or config["audit_scaled_gap_limit"] != 1e-6:
        raise ValueError("finite shard or hard acceptance contract changed")
    selected = {key: value for key, value in sources.rows.items() if key[0] == CHUNK}
    if set(selected) != {(CHUNK, i) for i in range(SIDE)}:
        raise ValueError("chunk16 source metadata is incomplete")
    if any((value["profile"], value["r0"], value["objective"]) != ("v6", 5.0, "deaths") for value in selected.values()):
        raise ValueError("chunk16 source coordinates do not identify the death objective")
    output = grid.owned(config["output_root"])
    if output != grid.owned("outputs/sequential_vaccination_transition/" + config["version"]):
        raise ValueError("target repair output owner changed")
    target_coordinates(config)
    return output, _binding(config, sources)


def adopt(config, base_config, sources):
    """Authenticate the full original combination and freeze its compact grid."""
    output, binding = _validate_contract(config, base_config, sources)
    path = output / "chunks/chunk_16/adoption.json.gz"
    if path.exists():
        return pin(path)
    original_record = config["base_chunk_record"]
    if pin(original_record["path"]) != original_record:
        raise ValueError("original chunk16 bytes changed")
    original = grid.read_record(original_record)
    if original.get("status") not in ("valid", "valid_with_warnings") or original.get("error_count") != 0 or original.get("errors") != [] or original.get("row_count") != SIDE or original.get("cell_count") != SIDE * SIDE:
        raise ValueError("original chunk16 is not an accepted complete result")
    if len(original.get("final_rows", [])) != SIDE:
        raise ValueError("original compact row inventory is incomplete")
    policies = np.empty((SIDE, SIDE, 12), dtype=float)
    fixed = np.empty((SIDE, SIDE, 8), dtype=float)
    kinds, rows = [], []
    for initial, record in enumerate(original["final_rows"]):
        row = grid.read_record(record)
        source = sources.rows[(CHUNK, initial)]
        if row.get("source") != source or len(row.get("cells", [])) != SIDE:
            raise ValueError("original compact row identity or coverage changed")
        row_kinds = []
        for budget, cell in enumerate(row["cells"]):
            if cell.get("budget_index") != budget or cell.get("vaccine_budget") != budget / 100:
                raise ValueError("original compact cell coordinate changed")
            b, c = cell["vaccine_only"], cell["sequential"]
            if b["coverage8"] != c["coverage8"] or b["screening4"] != [0.0] * 4:
                raise ValueError("original compact cell violates fixed-B semantics")
            policies[initial, budget] = policy_vector(c)
            fixed[initial, budget] = np.asarray(c["coverage8"], dtype=float)
            row_kinds.append(cell["C_kind"])
        rows.append(record)
        kinds.append(row_kinds)
    freeze = grid.read_record(original["B_freeze"])
    accepted_fixed = np.asarray(freeze["coverage8"], dtype=float)
    if accepted_fixed.shape != fixed.shape or not np.array_equal(accepted_fixed, fixed):
        raise ValueError("compact policies do not preserve the accepted B freeze bytes")
    value = {"schema_version": "1.0", "binding": binding, "original_chunk": original_record, "original_binding": original["binding"],
             "original_rows": rows, "B_validation": original["B_validation"], "B_freeze": original["B_freeze"], "C_validation": original["C_validation"],
             "policy_grid": policies.tolist(), "policy_grid_sha256": opt.array_sha256(policies), "fixed_coverage_sha256": opt.array_sha256(fixed),
             "C_kinds": kinds, "target_coordinates": [list(value) for value in target_coordinates(config)],
             "B_recomputed": False, "outside_target_recomputed": False, "visual_smoothing": False, "secondary_selection_applied": False}
    return grid.write_json(path, value)


def load_adoption(config, base_config, sources):
    output, binding = _validate_contract(config, base_config, sources)
    record = pin(output / "chunks/chunk_16/adoption.json.gz")
    value = grid.read_record(record)
    if value.get("binding") != binding or value.get("original_chunk") != config["base_chunk_record"] or value.get("target_coordinates") != [list(x) for x in target_coordinates(config)]:
        raise ValueError("target adoption identity changed")
    policies = np.asarray(value["policy_grid"], dtype=float)
    if policies.shape != (SIDE, SIDE, 12) or opt.array_sha256(policies) != value["policy_grid_sha256"]:
        raise ValueError("target adoption policy grid changed")
    if opt.array_sha256(policies[:, :, :8]) != value["fixed_coverage_sha256"]:
        raise ValueError("target adoption fixed-B hash changed")
    return output, binding, record, value, policies


def _original_cell(adoption, initial, budget):
    row = grid.read_record(adoption["original_rows"][initial])
    cell = row["cells"][budget]
    if cell["budget_index"] != budget:
        raise ValueError("original cell lookup mismatch")
    return cell


def _structural_starts(ev, incumbent):
    policies = [np.asarray(incumbent, dtype=float), np.r_[ev.fixed, ev.source["buffer_policy4"]]]
    ev.candidates.clear()
    screening_candidates(ev, ev.fixed, incumbent[8:])
    policies.extend(np.asarray(policy, dtype=float) for _, policy, _ in ev.candidates)
    ev.candidates.clear()
    return policies


def _candidate(method, policy, score):
    return {"method": method, "policy": np.asarray(policy, dtype=float).tolist(), "strict_scaled_score": float(score)}


def _explore(ev, starts, settings, seed, phase, epsilon, global_search):
    unique = opt.distinct_policies(ev, starts, 1e-6)
    candidates, direct, local, repeats = [], [], [], []
    for policy in unique:
        score = ev.objective(policy)
        item = _candidate("direct_start", policy, score)
        direct.append(item)
        if score < 1000:
            candidates.append(item)
    ranked = sorted(direct, key=lambda item: item["strict_scaled_score"])
    local_starts = [np.asarray(item["policy"], dtype=float) for item in ranked[:settings["local_start_limit"]]]
    limits = SimpleNamespace(local_maxiter=settings["local_maxiter"], local_ftol=settings["local_ftol"], local_eps=settings["local_eps"])
    for policy in local_starts:
        endpoint, _, trace = opt._local_attempt(ev, policy, limits, phase + "_local")
        local.append(trace)
        if endpoint is not None:
            candidates.append(_candidate("local_endpoint", endpoint, ev.evaluate(endpoint, strict=True)[0]))
    if global_search:
        seed_candidates = list(candidates)
        upper = np.ones(4)
        for repeat in range(settings["de_repeats"]):
            repeat_seed = int(seed + (repeat + 1) * 1000003)
            rng = np.random.default_rng(repeat_seed)
            ranked_candidates = sorted(seed_candidates, key=lambda item: item["strict_scaled_score"])
            pool = [ev.variables(policy) for policy in opt.distinct_policies(ev, [item["policy"] for item in ranked_candidates], 1e-6)[:settings["de_population"] // 2]]
            while len(pool) < settings["de_population"]:
                pool.append(rng.random(4) * upper)
            population = np.asarray(pool, dtype=float)
            result = differential_evolution(lambda x: ev.objective(ev.expand(x)), [(0.0, 1.0)] * 4, init=population, maxiter=settings["de_maxiter"],
                                            tol=settings["de_tol"], atol=settings["de_atol"], polish=False, seed=repeat_seed, workers=1, updating="immediate")
            raw = ev.expand(result.x)
            feasible = bool(np.isfinite(raw).all() and ev.feasible(raw))
            endpoint = ev.repair(raw) if feasible else None
            endpoint_score = ev.evaluate(endpoint, strict=True)[0] if endpoint is not None else None
            if endpoint is not None:
                candidates.append(_candidate("DE_endpoint", endpoint, endpoint_score))
            polished_policy, polished_score, polish_trace = (None, None, None)
            if endpoint is not None:
                polished_policy, polished_score, polish_trace = opt._local_attempt(ev, endpoint, limits, phase + "_DE_polish")
                local.append(polish_trace)
                if polished_policy is not None:
                    candidates.append(_candidate("DE_polished_endpoint", polished_policy, polished_score))
            repeats.append({"repeat": repeat, "seed": repeat_seed, "success": bool(result.success), "iterations": int(result.nit), "nfev": int(result.nfev),
                            "message": str(result.message), "candidate_feasible": feasible, "endpoint_policy": None if endpoint is None else endpoint.tolist(),
                            "endpoint_strict_scaled_score": endpoint_score, "polished_policy": None if polished_policy is None else polished_policy.tolist(),
                            "polished_strict_scaled_score": polished_score, "initial_population_sha256": opt.array_sha256(population)})
    if not candidates:
        raise RuntimeError("finite search produced no valid candidate")
    return {"starts": [policy.tolist() for policy in unique], "direct": direct, "local": local, "local_start_count": len(local_starts), "DE_repeats": repeats,
            "candidates": candidates, "numerical_failures": list(ev.numerical_failures),
            "optimizer_warning_count": sum(not item.get("success", False) for item in local) + sum(not item["success"] for item in repeats)}


def _init_worker(config, base_config, sources, adoption_record, operation, freeze_record):
    global _WORKER
    adoption = grid.read_record(adoption_record)
    policies = np.asarray(adoption["policy_grid"], dtype=float)
    current = policies if freeze_record is None else np.asarray(grid.read_record(freeze_record)["policy_grid"], dtype=float)
    source0 = sources.rows[(CHUNK, 0)]
    settings, context = source_context(source0["profile"], source0["r0"])
    _WORKER = SimpleNamespace(config=config, base_config=base_config, sources=sources, adoption_record=adoption_record, adoption=adoption,
                              original=policies, current=current, operation=operation, freeze_record=freeze_record, settings=settings, context=context)


def _seed(config, operation, initial, budget):
    offsets = {"search": 0, "propagate": 200000003, "audit": 400000009}
    return int(20261104 + CHUNK * 10000019 + initial * 1009 + budget * 9176 + offsets[operation])


def _cell(operation, coordinate):
    state = _WORKER
    initial, budget = coordinate
    source = state.sources.rows[(CHUNK, initial)]
    source_row = source_data.load_row(state.sources, source)
    model_cell = source_row["cells"][budget]
    original_cell = _original_cell(state.adoption, initial, budget)
    original_policy = np.asarray(state.original[initial, budget], dtype=float)
    current_policy = np.asarray(state.current[initial, budget], dtype=float)
    fixed = np.asarray(original_policy[:8], dtype=float)
    ev = opt.StrictStageEvaluation(state.context, state.settings, source, budget / 100, "C", fixed)
    started = time.perf_counter()
    try:
        original_score = ev.evaluate(original_policy, strict=True)[0]
        current_score = ev.evaluate(current_policy, strict=True)[0]
        if original_cell["C_kind"] == "analytical":
            selected_policy, selected_score, selected_method = original_policy, original_score, "retain_analytical"
            exploration = {"starts": [original_policy.tolist()], "direct": [_candidate("direct_start", original_policy, original_score)], "local": [], "local_start_count": 0, "DE_repeats": [], "candidates": [], "numerical_failures": [], "optimizer_warning_count": 0}
        else:
            settings = state.config[operation if operation != "propagate" else "propagation"]
            distances = settings["neighbor_distances"]
            donors = [state.current[i, b] for i, b in donor_coordinates(initial, budget, distances)]
            starts = [current_policy, original_policy, *donors, *_structural_starts(ev, current_policy)]
            exploration = _explore(ev, starts, settings, _seed(state.config, operation, initial, budget), operation,
                                   state.config["strict_improvement_epsilon"], operation in ("search", "audit"))
            incumbent = original_policy if operation == "search" else current_policy
            incumbent_score = original_score if operation == "search" else current_score
            selected_policy, selected_score, selected_method = strict_winner(incumbent, incumbent_score, exploration["candidates"], state.config["strict_improvement_epsilon"])
        if ev.numerical_failures:
            raise RuntimeError("zero numerical-evaluation failures are required")
        changed = opt.array_sha256(selected_policy) != opt.array_sha256(original_policy)
        if changed and not selected_score < original_score - state.config["strict_improvement_epsilon"]:
            raise ValueError("changed policy does not strictly improve the original death objective")
        if opt.array_sha256(selected_policy[:8]) != opt.array_sha256(fixed):
            raise ValueError("targeted search altered frozen vaccination bytes")
        selected_record = original_cell["sequential"] if not changed else ev.record((selected_score, selected_policy, "repair16_spots_primary_death"))
        validate_method(state.context, state.settings, source, budget / 100, selected_record)
        result = {"schema_version": "1.0", "operation": operation, "coordinate": [CHUNK, initial, budget], "kind": original_cell["C_kind"],
                  "source_row_sha256": state.sources.row_digests[source["row_id"]], "adoption": state.adoption_record, "freeze": state.freeze_record,
                  "fixed_coverage_sha256": opt.array_sha256(fixed), "original_policy_sha256": opt.array_sha256(original_policy),
                  "input_policy_sha256": opt.array_sha256(current_policy), "selected_policy_sha256": opt.array_sha256(selected_policy),
                  "original_strict_scaled_death_score": original_score, "input_strict_scaled_death_score": current_score,
                  "selected_strict_scaled_death_score": selected_score, "strict_scaled_death_improvement": original_score - selected_score,
                  "changed_from_original": changed, "selected_method": selected_method, "selected_policy": selected_record,
                  "selected_policy_vector": selected_policy.tolist(), "strict_primary_objective_only": True, "visual_smoothing": False,
                  "secondary_selection_applied": False, "global_optimality_certified": False, "exploration": exploration,
                  "numerical_evaluation_failure_count": len(ev.numerical_failures), "numerical_failures": ev.numerical_failures,
                  "wall_seconds": time.perf_counter() - started}
        if operation == "audit":
            # Audit never adopts the best candidate.  Its selected policy is the
            # frozen input, and its own search only measures remaining gap.
            final_policy, final_score = current_policy, current_score
            best = min([final_score, *(item["strict_scaled_score"] for item in exploration["candidates"])])
            direct_best = min(item["strict_scaled_score"] for item in exploration["direct"])
            gap, direct_gap = max(0.0, final_score - best), max(0.0, final_score - direct_best)
            changed = opt.array_sha256(final_policy) != opt.array_sha256(original_policy)
            final_record = original_cell["sequential"] if not changed else ev.record((final_score, final_policy, "repair16_spots_primary_death"))
            if changed and not final_score < original_score - state.config["strict_improvement_epsilon"]:
                raise ValueError("fresh audit does not confirm strict death improvement")
            errors = []
            if gap > state.config["audit_scaled_gap_limit"]:
                errors.append("independent_global_audit_gap_exceeds_hard_gate")
            if direct_gap > state.config["audit_scaled_gap_limit"]:
                errors.append("direct_reuse_gap_exceeds_hard_gate")
            if ev.numerical_failures:
                errors.append("numerical_evaluation_failures")
            result.update(status="failed" if errors else "valid_with_warnings", error_count=len(errors), errors=errors,
                          warnings=["finite_search_does_not_certify_global_optimality"] + (["independent_audit_found_remaining_improvement"] if gap > 0 else []),
                          candidate_adopted=False, fresh_evaluator=True, expected_distinct_starts=exploration["local_start_count"],
                          attempted_distinct_starts=exploration["local_start_count"], direct_start_count=len(exploration["starts"]), final_policy_record=final_record,
                          final_policy_vector=final_policy.tolist(), final_policy_sha256=opt.array_sha256(final_policy),
                          final_strict_scaled_death_score=final_score, best_strict_scaled_death_score=best,
                          scaled_gap=gap, direct_reuse_scaled_gap=direct_gap, changed_from_original=changed,
                          strict_scaled_death_improvement=original_score - final_score)
            if errors:
                raise opt.StageExecutionError(result)
        else:
            result.update(status="valid_with_warnings", error_count=0, errors=[], warnings=["finite_search_does_not_certify_global_optimality"])
        return result
    finally:
        ev.cache.clear()


def _shard_path(config, operation, shard):
    return grid.owned(config["output_root"]) / "chunks/chunk_16" / operation / f"shard_{shard:02d}.json.gz"


def verify_shard(config, operation, shard, record=None):
    record = pin(_shard_path(config, operation, shard)) if record is None else record
    value = grid.read_record(record)
    expected = [list(item) for item in shard_coordinates(config, shard)]
    if value.get("operation") != operation or value.get("shard") != shard or value.get("coordinates") != expected or len(value.get("results", [])) != 46:
        raise ValueError("target shard identity or coverage changed")
    for coordinate, result in zip(expected, value["results"], strict=True):
        if result.get("coordinate") != [CHUNK, *coordinate] or result.get("status") not in ("valid", "valid_with_warnings") or result.get("error_count") != 0 or result.get("errors") != []:
            raise ValueError("target shard contains a failed or foreign cell")
        if result.get("numerical_evaluation_failure_count") != 0 or result.get("numerical_failures") != [] or result.get("visual_smoothing") is not False or result.get("secondary_selection_applied") is not False:
            raise ValueError("target shard violates numerical or primary-only gates")
        if operation == "audit" and (result.get("candidate_adopted") is not False or not result.get("fresh_evaluator") or result["scaled_gap"] > config["audit_scaled_gap_limit"] or result["direct_reuse_scaled_gap"] > config["audit_scaled_gap_limit"]):
            raise ValueError("independent target audit failed")
    return record, value


def run_shard(config, base_config, sources, operation, shard, workers, freeze_record=None):
    if operation not in ("search", "propagate", "audit") or type(workers) is not int or not 1 <= workers <= 48:
        raise ValueError("invalid targeted operation or worker count")
    output, binding, adoption_record, _, _ = load_adoption(config, base_config, sources)
    destination = _shard_path(config, operation, shard)
    if destination.exists():
        return verify_shard(config, operation, shard)[0]
    started_path = destination.with_name(destination.name.replace(".json.gz", ".started.json"))
    if started_path.exists():
        raise FileExistsError("partial target shard retained; automatic retry is forbidden")
    coordinates = shard_coordinates(config, shard)
    grid.write_json(started_path, {"binding": binding, "operation": operation, "shard": shard, "coordinates": [list(item) for item in coordinates], "workers": workers, "freeze": freeze_record})
    started = time.perf_counter()
    try:
        count = min(workers, len(coordinates))
        with ProcessPoolExecutor(max_workers=count, initializer=_init_worker, initargs=(config, base_config, sources, adoption_record, operation, freeze_record)) as pool:
            results = list(pool.map(_cell, [operation] * len(coordinates), coordinates))
        value = {"schema_version": "1.0", "binding": binding, "operation": operation, "shard": shard, "adoption": adoption_record, "freeze": freeze_record,
                 "coordinates": [list(item) for item in coordinates], "results": results, "cell_count": len(results),
                 "changed_cell_count": sum(item["changed_from_original"] for item in results),
                 "numerical_evaluation_failure_count": sum(item["numerical_evaluation_failure_count"] for item in results),
                 "wall_seconds": time.perf_counter() - started, "visual_smoothing": False, "secondary_selection_applied": False}
        record = grid.write_json(destination, value)
        verify_shard(config, operation, shard, record)
        return record
    except Exception as exc:
        grid.write_json(destination.with_name(destination.name.replace(".json.gz", ".failed.json")),
                        {"binding": binding, "operation": operation, "shard": shard, "status": "failed", "automatic_retry": False,
                         "exception_type": type(exc).__name__, "message": str(exc), "wall_seconds": time.perf_counter() - started})
        raise


def freeze(config, base_config, sources, operation):
    if operation not in ("search", "propagate"):
        raise ValueError("only search and propagation have synchronous freezes")
    _, binding, adoption_record, adoption, original = load_adoption(config, base_config, sources)
    destination = grid.owned(config["output_root"]) / "chunks/chunk_16" / f"{operation}_freeze.json.gz"
    if destination.exists():
        record = pin(destination)
        value = grid.read_record(record)
        if value.get("binding") != binding or value.get("operation") != operation:
            raise ValueError("saved synchronous freeze identity changed")
        return record
    prior = None if operation == "search" else pin(grid.owned(config["output_root"]) / "chunks/chunk_16/search_freeze.json.gz")
    policies = original.copy() if prior is None else np.asarray(grid.read_record(prior)["policy_grid"], dtype=float)
    records, results = [], []
    for shard in range(config["shard_count"]):
        record, value = verify_shard(config, operation, shard)
        records.append(record)
        results.extend(value["results"])
    if {tuple(item["coordinate"][1:]) for item in results} != set(target_coordinates(config)):
        raise ValueError("synchronous freeze target coverage changed")
    for result in results:
        _, initial, budget = result["coordinate"]
        policy = np.asarray(result["selected_policy_vector"], dtype=float)
        if opt.array_sha256(policy[:8]) != opt.array_sha256(original[initial, budget, :8]):
            raise ValueError("synchronous freeze changed target vaccination bytes")
        policies[initial, budget] = policy
    value = {"schema_version": "1.0", "binding": binding, "operation": operation, "adoption": adoption_record, "previous_freeze": prior,
             "shards": records, "target_cell_count": len(results), "changed_cell_count": sum(opt.array_sha256(policies[i, b]) != opt.array_sha256(original[i, b]) for i, b in target_coordinates(config)),
             "policy_grid": policies.tolist(), "policy_grid_sha256": opt.array_sha256(policies), "fixed_coverage_sha256": opt.array_sha256(policies[:, :, :8]),
             "visual_smoothing": False, "secondary_selection_applied": False}
    if value["fixed_coverage_sha256"] != adoption["fixed_coverage_sha256"]:
        raise ValueError("synchronous freeze altered the complete B grid")
    return grid.write_json(destination, value)


def validate(config, base_config, sources):
    output, binding, adoption_record, adoption, original_grid = load_adoption(config, base_config, sources)
    root = output / "chunks/chunk_16"
    destination = root / "chunk.json"
    if destination.exists():
        return pin(destination)
    final_freeze_record = pin(root / "propagate_freeze.json.gz")
    final_freeze = grid.read_record(final_freeze_record)
    final_grid = np.asarray(final_freeze["policy_grid"], dtype=float)
    audits, audit_map = [], {}
    for shard in range(config["shard_count"]):
        record, value = verify_shard(config, "audit", shard)
        audits.append(record)
        for result in value["results"]:
            audit_map[tuple(result["coordinate"][1:])] = result
    if set(audit_map) != set(target_coordinates(config)):
        raise ValueError("hard audit coverage differs from the target rectangle")
    final_rows, changed, maximum_gap = [], 0, 0.0
    target = set(target_coordinates(config))
    for initial, original_row_record in enumerate(adoption["original_rows"]):
        original_row = grid.read_record(original_row_record)
        cells = []
        for budget, original_cell in enumerate(original_row["cells"]):
            cell = deepcopy(original_cell)
            if (initial, budget) in target:
                audit = audit_map[(initial, budget)]
                policy = np.asarray(audit["final_policy_vector"], dtype=float)
                if not np.array_equal(policy, final_grid[initial, budget]):
                    raise ValueError("audit final policy differs from the frozen propagation grid")
                changed_here = audit["changed_from_original"]
                if changed_here and not audit["strict_scaled_death_improvement"] > config["strict_improvement_epsilon"]:
                    raise ValueError("published replacement is not truly better for deaths")
                if not changed_here and opt.array_sha256(policy) != opt.array_sha256(original_grid[initial, budget]):
                    raise ValueError("unchanged target cell differs from original")
                cell["sequential"] = original_cell["sequential"] if not changed_here else audit["final_policy_record"]
                cell["C_audit"] = {key: audit[key] for key in ("status", "error_count", "warnings", "scaled_gap", "direct_reuse_scaled_gap", "expected_distinct_starts", "attempted_distinct_starts", "numerical_evaluation_failure_count")}
                cell["C_repair"] = {"version": config["version"], "coordinate": audit["coordinate"], "changed_from_original": changed_here,
                                    "strict_scaled_death_improvement": audit["strict_scaled_death_improvement"], "candidate_adopted_by_audit": False}
                changed += int(changed_here)
                maximum_gap = max(maximum_gap, audit["scaled_gap"])
            elif cell != original_cell:
                raise AssertionError("outside-target cell was unexpectedly modified")
            if cell["vaccine_only"]["coverage8"] != cell["sequential"]["coverage8"]:
                raise ValueError("final targeted row changed fixed vaccination")
            cells.append(cell)
        row = {"schema_version": "2.1", "binding": binding, "source": original_row["source"], "cells": cells,
               "original_row": original_row_record, "targeted_repair": config["version"], "outside_target_byte_identical": True}
        final_rows.append(grid.write_json(root / "rows" / f"row_{initial:03d}.json.gz", row))
    validation = grid.write_json(root / "C/validation.json", {"schema_version": "1.0", "binding": binding, "status": "valid_with_warnings", "error_count": 0, "errors": [],
        "stage": "C_targeted_primary_death", "adoption": adoption_record, "final_freeze": final_freeze_record, "audit_shards": audits,
        "target_cell_count": len(target), "changed_cell_count": changed, "max_scaled_gap": maximum_gap,
        "audit_scaled_gap_limit": config["audit_scaled_gap_limit"], "numerical_evaluation_failure_count": 0,
        "candidate_adopted_by_audit": False, "B_recomputed": False, "outside_target_recomputed": False,
        "visual_smoothing": False, "secondary_selection_applied": False, "global_optimality_certified": False})
    return grid.write_json(destination, {"schema_version": "2.1", "binding": binding, "status": "valid_with_warnings", "error_count": 0, "errors": [],
        "row_count": SIDE, "cell_count": SIDE * SIDE, "target_cell_count": len(target), "changed_cell_count": changed,
        "original_chunk": adoption["original_chunk"], "adoption": adoption_record, "B_validation": adoption["B_validation"], "B_freeze": adoption["B_freeze"],
        "C_validation": validation, "final_rows": final_rows, "strict_primary_objective_only": True,
        "outside_target_byte_identical": True, "visual_smoothing": False, "secondary_selection_applied": False, "global_optimality_certified": False})
