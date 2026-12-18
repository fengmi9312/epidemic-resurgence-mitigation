"""Evaluate a v6 screening trade-off at one reproduction number and equal screening strength."""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from itertools import product
import os
from pathlib import Path
import time

for _variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_variable] = "1"

import numpy as np
from scipy.stats import qmc

from experiments.free_screening_dynamics.configuration import load_settings
from experiments.free_screening_dynamics.model import PolicyEvaluator, build_experiment_context
from experiments.free_screening_dynamics.optimization import optimize_matched_first
from experiments.screening_boundary_grid.full_space import ROOT, checked, publish_json, publish_npz, read_json, record
from src.final_state.diagnostics import reproduction_number_after_terminal
from src.final_state.inputs import susceptible_after_terminal
from src.optimizers import fixed_total_screening_starts


R0_VALUES = (2.0, 5.0, 8.0)
OBJECTIVES = ("cumulative_infections", "deaths")
SEED = 20261129
INTERIOR_POWER = 15
FACE_POWER = 9
SWEEP = ROOT / "outputs/screening_penalty_r0_sweep/v6"
_SETTINGS = None
_CONTEXT = None


def output_directory(r0, objective):
    if r0 not in R0_VALUES or objective not in OBJECTIVES:
        raise ValueError("unsupported reproduction number or objective")
    suffix = "_deaths" if objective == "deaths" else ""
    return ROOT / "outputs/screening_boundary_grid" / f"v6_r0_{r0:g}_fixed_strength_tradeoff{suffix}_v1"


def load_post_reference(r0, objective):
    cell_rel = f"cells/r0_{round(10 * r0):03d}/cell.json"
    paths = (SWEEP / "run_metadata.json", SWEEP / "validation.json", SWEEP / cell_rel)
    metadata, gate, cell = (read_json(path) for path in paths)
    inputs = metadata["input_manifest"]
    cell_receipt = record(paths[-1])
    if (gate["status"] not in ("valid", "valid_with_warnings") or gate["error_count"] != 0
            or gate["cells"] != metadata["cells"] or gate["input_manifest"] != inputs
            or {key: cell_receipt[key] for key in ("bytes", "sha256")} != gate["cells"][cell_rel]
            or (cell["version"], cell["r0"], cell["status"]) != ("v6", r0, "complete")
            or cell["input_manifest"] != inputs):
        raise ValueError(f"the v6 R0={r0:g} post-withdrawal reference is outside its accepted aggregate")
    for entry in inputs.values():
        if record(ROOT / entry["path"])["sha256"] != entry["sha256"]:
            raise ValueError(f"the current model input differs from the reference: {entry['path']}")
    policy, = (item for item in cell["result"]["policies"] if (item["kind"], item["objective"]) == ("baseline", objective))
    return ROOT / inputs["base_configuration"]["path"], policy["evaluation"], [record(path) for path in paths]


def sample_allocations(weights, total):
    blocks, labels, proposal_counts = [], [], {}
    faces = [(None, None), *product(range(4), (0, 1))]
    for number, (fixed_band, fixed_value) in enumerate(faces):
        free = [band for band in range(4) if band != fixed_band]
        solved = max(free, key=lambda band: weights[band])
        free.remove(solved)
        interior = fixed_band is None
        power = INTERIOR_POWER if interior else FACE_POWER
        label = "interior" if interior else f"face_{fixed_band}_{fixed_value}"
        proposals = qmc.Sobol(d=len(free), scramble=True, seed=SEED + number).random_base2(power)
        rates = np.zeros((len(proposals), 4))
        rates[:, free] = proposals
        if not interior:
            rates[:, fixed_band] = fixed_value
        rates[:, solved] = (total - rates @ weights) / weights[solved]
        feasible = rates[(rates[:, solved] >= 0) & (rates[:, solved] <= 1)]
        blocks.append(feasible)
        labels.extend([label] * len(feasible))
        proposal_counts[label] = len(proposals)

    starts = np.asarray(fixed_total_screening_starts(weights, total, max_starts=33))
    vertices = starts[(np.isclose(starts, 0., atol=1e-12, rtol=0.) | np.isclose(starts, 1., atol=1e-12, rtol=0.)).sum(axis=1) >= 3]
    blocks.append(vertices)
    labels.extend(["vertex"] * len(vertices))
    return np.concatenate(blocks), labels, proposal_counts


def initialize_worker(config_path, r0):
    global _SETTINGS, _CONTEXT
    _SETTINGS = load_settings(config_path)
    _CONTEXT = build_experiment_context(_SETTINGS, r0)


def evaluate_allocations(rates, objective):
    evaluator = PolicyEvaluator(_CONTEXT, _SETTINGS)
    results = np.empty((len(rates), 3 + len(_CONTEXT.population_weights)))
    for index, allocation in enumerate(rates):
        value = evaluator.evaluate(allocation, strict=True)
        on, post = value.normalized_totals[objective]
        terminal = value.cumulative_states[0]
        susceptible = susceptible_after_terminal(_CONTEXT.initial_state, terminal)
        reff = reproduction_number_after_terminal(_CONTEXT.initial_state, terminal, _CONTEXT.open_parameters)
        results[index, :3] = (on, post, reff)
        results[index, 3:] = susceptible
    return results


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--r0", type=float, choices=R0_VALUES, default=5.)
    parser.add_argument("--objective", choices=OBJECTIVES, default="cumulative_infections")
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args(argv)
    if args.workers < 1:
        parser.error("--workers must be positive")
    r0, objective = args.r0, args.objective
    output = output_directory(r0, objective)
    data_path, validation_path = checked(output / "points.npz"), checked(output / "validation.json")
    if data_path.exists() or validation_path.exists():
        raise FileExistsError(f"preserve the existing run at {output}")

    started = time.monotonic()
    config_path, reference, reference_sources = load_post_reference(r0, objective)
    initialize_worker(config_path, r0)
    context = _CONTEXT
    weights = context.screening_resource_weights
    post_rates = np.asarray(reference["screening_rates"], dtype=float)
    total = float(weights @ post_rates)
    np.testing.assert_allclose(total, reference["screening_total"], rtol=0, atol=1e-12)

    search = replace(_SETTINGS.search, slsqp_start_count=32, slsqp_max_iterations=500)
    for ftol in (search.slsqp_ftol, min(search.slsqp_ftol, 1e-14)):
        search_settings = replace(_SETTINGS, search=replace(search, slsqp_ftol=ftol))
        on_opt = optimize_matched_first(context, PolicyEvaluator(context, search_settings), search_settings, objective, total, post_rates)
        scores = np.asarray(on_opt["run_best_scores"], dtype=float)
        if (len(scores) == search.slsqp_start_count and all(error is None for error in on_opt["errors"])
                and np.isfinite(scores).all() and np.ptp(scores) <= 1e-8):
            break
        print(f"Matched-strength search at ftol={ftol:g} did not pass multistart agreement", flush=True)
    else:
        raise RuntimeError("the matched-strength on-intervention search failed its multistart agreement check")

    samples, labels, proposal_counts = sample_allocations(weights, total)
    rates = np.vstack((samples, on_opt["evaluation"]["screening_rates"], post_rates))
    point_type = np.asarray([*labels, "on_opt", "post_opt"])
    residual = float(np.max(np.abs(rates @ weights - total)))
    if not np.isfinite(rates).all() or np.any((rates < 0) | (rates > 1)) or residual > 1e-12 or len(np.unique(rates, axis=0)) != len(rates):
        raise ValueError("sampled policies violate the exact-strength allocation contract")
    print(f"Evaluating {len(rates)} policies at R0={r0:g}, objective={objective}, weighted screening strength={total:.12f}", flush=True)

    chunks = [rates[start:start + 512] for start in range(0, len(rates), 512)]
    if args.workers == 1:
        evaluated = np.concatenate([evaluate_allocations(chunk, objective) for chunk in chunks])
    else:
        with ProcessPoolExecutor(max_workers=args.workers, initializer=initialize_worker, initargs=(config_path, r0)) as pool:
            evaluated = np.concatenate(list(pool.map(evaluate_allocations, chunks, [objective] * len(chunks))))
    j_on, j_post, reff_post = evaluated[:, :3].T
    susceptible = evaluated[:, 3:]
    burden_weights = context.objective_weights[objective]
    if (not np.isfinite(evaluated).all() or np.any((susceptible < 0) | (susceptible > 1))
            or np.any(j_on < 0) or np.any(j_post < j_on - 1e-12) or np.any(j_post > burden_weights.sum() + 1e-12)
            or np.any((reff_post < 0) | (reff_post > r0 + 1e-10))):
        raise ValueError("one or more fresh terminal evaluations are outside their physical bounds")
    np.testing.assert_allclose(j_on, (1. - susceptible) @ burden_weights, rtol=0, atol=1e-12)
    np.testing.assert_allclose(j_on[-2], on_opt["normalized_objective"], rtol=0, atol=1e-10)
    reference_totals = [reference["phases"][phase]["normalized_totals"][objective] for phase in ("first", "second")]
    np.testing.assert_allclose([j_on[-1], j_post[-1]], reference_totals, rtol=0, atol=1e-10)
    if j_on[-2] > j_on.min() + 1e-8 or j_post[-1] > j_post.min() + 1e-8:
        raise RuntimeError("the fresh sample contains a strictly better objective than a reference strategy")

    publish_npz(data_path, screening_rates=rates, susceptible_on_by_age=susceptible, j_on=j_on,
                j_post=j_post, reff_post=reff_post, point_type=point_type)
    accepted_types, counts = np.unique(point_type, return_counts=True)
    validation = {
        "status": "valid", "error_count": 0, "r0": r0, "objective": objective, "screening_total": total,
        "screening_resource_weights": weights.tolist(), "maximum_strength_residual": residual,
        "age_labels": list(context.mixing.age_labels), "screening_group_labels": list(context.screening_group_labels),
        "points": record(data_path), "point_count": len(rates),
        "sampling": {"method": "scrambled Sobol with one solved rate, sampled box faces and exact vertices",
                     "seed": SEED, "proposal_counts": proposal_counts, "accepted_counts": dict(zip(accepted_types.tolist(), counts.tolist(), strict=True))},
        "reference_sources": reference_sources, "configuration": record(config_path), "script": record(Path(__file__)),
        "on_opt_multistart_count": len(scores), "on_opt_multistart_score_spread": float(np.ptp(scores)),
        "on_opt_slsqp_ftol": ftol,
        "global_optimality_certified": False, "workers": args.workers, "elapsed_seconds": time.monotonic() - started,
    }
    publish_json(validation_path, validation)
    for label, sample in zip(point_type[-2:], evaluated[-2:], strict=True):
        on, post, reff = sample[:3]
        print(f"{label}: J_on={on:.12f}, J_post={post:.12f}, added={post-on:.12f}, R_eff_post={reff:.12f}", flush=True)
    print(validation["points"]["path"], flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
