"""Evaluate the contact-weighted closure trade-off at each saved post-opt total."""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
from itertools import product
import json
from pathlib import Path
import time

# Import the common artifact helpers before NumPy to pin the numeric
# thread environment consistently with the screening trade-off experiment.
from experiments.screening_boundary_grid.full_space import ROOT, checked, publish_json, publish_npz, read_json, record
import numpy as np
from scipy.stats import qmc

from src.final_state.diagnostics import reproduction_number_after_terminal
from src.final_state.inputs import susceptible_after_terminal
from src.optimizers import fixed_total_starts
from .configuration import load_settings
from .model import PolicyEvaluator, build_experiment_context


R0_VALUES = (2.0, 5.0, 8.0)
OBJECTIVES = ("cumulative_infections", "deaths")
SETTINGS = ("school", "work", "other")
REFERENCES = ("matched_total_first_opt", "second_opt")
OUTPUT = ROOT / "outputs/closure_fixed_strength_tradeoff/v1"
LOG = ROOT / "logs/closure_fixed_strength_tradeoff/v1"
SEED = 20261204
INTERIOR_POWER = 13
EDGE_POINTS = 256
RESOURCE_ATOL = 1e-12
OBJECTIVE_ATOL = 1e-10
MINIMUM_GAP_ATOL = 1e-8


def output_directory(r0, objective):
    if r0 not in R0_VALUES or objective not in OBJECTIVES:
        raise ValueError("unsupported reproduction number or objective")
    return OUTPUT / f"r0_{r0:g}_{objective}"


def _accepted_references(settings):
    root = settings.output_root
    summary, metadata_path, validation_path = (root / name for name in (
        settings.summary_filename, settings.metadata_filename, settings.validation_filename))
    metadata = read_json(metadata_path)
    validation = read_json(validation_path)
    if ((settings.name, settings.version, settings.resource_basis) != ("second_wave_dynamics", "v1", "contact_volume")
            or (metadata["study"], metadata["version"]) != (settings.name, settings.version)
            or metadata["status"] not in ("complete", "complete_with_warnings") or metadata["failures"]
            or validation["status"] not in ("valid", "valid_with_warnings") or validation["error_count"] or validation["errors"]
            or validation["code_sha256"] != metadata["code_sha256"]
            or record(settings.config_path)["sha256"] != validation["config_sha256"]
            or validation["config_sha256"] != metadata["config_sha256"]):
        raise ValueError("closure references must come from the accepted contact-weighted free closure v1 aggregate")

    summary_receipt = record(summary)
    for owner in (metadata, validation):
        saved = owner["artifacts"]["summary"]
        if any(saved[key] != summary_receipt[key] for key in ("path", "sha256")):
            raise ValueError("summary differs from its accepted receipts")
    if (metadata["artifacts"]["summary_rows"] != settings.expected_cell_count
            or validation["artifacts"]["summary"]["rows"] != settings.expected_cell_count
            or validation["cell_count"] != settings.expected_cell_count):
        raise ValueError("accepted closure summary grid is incomplete")

    input_records = {item["name"]: {key: item[key] for key in ("path", "bytes", "sha256")} for item in metadata["inputs"]}
    if {name: record(path) for name, path in settings.input_paths.items()} != input_records:
        raise ValueError("current scientific inputs differ from the accepted closure source")

    with summary.open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    expected = set(product(settings.objectives, range(len(settings.r0_values))))
    actual = {(row["objective"], int(row["r0_index"])) for row in rows}
    if len(rows) != settings.expected_cell_count or actual != expected:
        raise ValueError("closure summary coordinates are missing or repeated")
    selected = {(float(row["r0"]), row["objective"]): row for row in rows
                if float(row["r0"]) in R0_VALUES and row["objective"] in OBJECTIVES}
    if set(selected) != set(product(R0_VALUES, OBJECTIVES)) or any(
            float(row["r0"]) != settings.r0_values[int(row["r0_index"])] for row in selected.values()):
        raise ValueError("selected closure references failed source QC or coordinate checks")
    for row in selected.values():
        if row["qc_passed"] != "True" and (validation["status"] != "valid_with_warnings"
                                           or json.loads(row["qc_warnings"]) != ["second_opt_search_disagreement"]):
            raise ValueError("unrecognized closure reference QC warning")
    return selected, [summary_receipt, record(metadata_path), record(validation_path)], input_records


def _plot_resource_weights(context, reference):
    # The operation order matches plot_npi_off_closure.py, with Home open.
    contacts = context.mixing.contact_rates_by_setting.sum(axis=-1)
    volumes = contacts[1:] @ context.mixing.populations
    weights = volumes / volumes.sum()
    saved = [float(reference[f"resource_weight_{setting}"]) for setting in SETTINGS]
    if tuple(context.mixing.setting_names) != ("home", *SETTINGS) or np.any(weights <= 0):
        raise ValueError("unexpected US closure contact matrix settings")
    np.testing.assert_allclose(weights, saved, atol=1e-12, rtol=0)
    np.testing.assert_allclose(weights, context.resource_weights, atol=1e-12, rtol=0)
    return weights


def _sample_allocations(weights, total):
    """Map Sobol points into the exact 2-D slice, plus edges and vertices."""
    first, second, solved = np.argsort(weights)
    sobol = qmc.Sobol(d=2, scramble=True, seed=SEED).random_base2(INTERIOR_POWER)
    interior = np.zeros((len(sobol), len(weights)))
    first_low = max(0.0, (total - weights[second] - weights[solved]) / weights[first])
    first_high = min(1.0, total / weights[first])
    interior[:, first] = first_low + sobol[:, 0] * (first_high - first_low)
    remaining = total - weights[first] * interior[:, first]
    second_low = np.maximum(0.0, (remaining - weights[solved]) / weights[second])
    second_high = np.minimum(1.0, remaining / weights[second])
    interior[:, second] = second_low + sobol[:, 1] * (second_high - second_low)
    interior[:, solved] = (remaining - weights[second] * interior[:, second]) / weights[solved]

    starts = np.asarray(fixed_total_starts(weights, total, max_starts=48))
    at_bounds = np.isclose(starts, 0, atol=1e-12, rtol=0) | np.isclose(starts, 1, atol=1e-12, rtol=0)
    vertices = starts[at_bounds.sum(axis=1) >= 2]
    if len(vertices) < 3:
        raise ValueError("expected a nondegenerate fixed closure polygon")
    fractions = np.linspace(0, 1, EDGE_POINTS + 2)[1:-1, None]
    edges = [(1 - fractions) * vertex + fractions * vertices[(index + 1) % len(vertices)]
             for index, vertex in enumerate(vertices)]
    rates = np.vstack((interior, *edges, vertices))
    labels = np.repeat(("interior", "edge", "vertex"), (len(interior), len(edges) * EDGE_POINTS, len(vertices)))
    if np.any((rates < -RESOURCE_ATOL) | (rates > 1 + RESOURCE_ATOL)):
        raise ValueError("computed policies are outside the closure box")
    return np.clip(rates, 0, 1), labels


def _strict_evaluations(settings, context, objective, rates):
    evaluator = PolicyEvaluator(context, settings)
    evaluated = np.empty((len(rates), 3 + len(context.population_weights)))
    for index, allocation in enumerate(rates):
        result = evaluator.evaluate(allocation, strict=True)
        first = result.cumulative_states[0]
        j_on, j_post = result.normalized_totals[objective]
        reff = reproduction_number_after_terminal(context.initial_state, first, context.open_parameters)
        susceptible = susceptible_after_terminal(context.initial_state, first)
        evaluated[index, :3] = j_on, j_post, reff
        evaluated[index, 3:] = susceptible
    return evaluated


def _run_case(task):
    r0, objective, reference, sources, input_records = task
    started = time.monotonic()
    settings = load_settings()
    output = output_directory(r0, objective)
    data_path, validation_path = (checked(output / name) for name in ("points.npz", "validation.json"))
    log = checked(LOG / output.name)
    if data_path.exists() or validation_path.exists():
        raise FileExistsError(f"preserve the existing run at {output}")
    context = build_experiment_context(settings, r0)
    weights = _plot_resource_weights(context, reference)
    controls = np.asarray([[float(reference[f"{prefix}_closure_{setting}"]) for setting in SETTINGS] for prefix in REFERENCES])
    total = float(weights @ controls[1])
    np.testing.assert_allclose([float(reference[f"{prefix}_closure_total"]) for prefix in REFERENCES], total,
                               atol=RESOURCE_ATOL, rtol=0)
    samples, labels = _sample_allocations(weights, total)
    # Preserve two independently labeled source optima even when their
    # allocations coincide numerically, as at R0=2 under the death objective.
    distinct = np.logical_and.reduce([np.max(np.abs(samples - control), axis=1) > 1e-13 for control in controls])
    if len(np.unique(samples[distinct], axis=0)) != np.count_nonzero(distinct):
        raise ValueError("the synthetic sampling design produced duplicate allocations")
    rates = np.vstack((samples[distinct], controls))
    point_type = np.asarray([*labels[distinct], "on_opt", "post_opt"])
    residual = float(np.max(np.abs(rates @ weights - total)))
    if not np.isfinite(rates).all() or np.any((rates < 0) | (rates > 1)) or residual > RESOURCE_ATOL:
        raise ValueError("one or more sampled policies failed the weighted total or bounds check")

    evaluated = _strict_evaluations(settings, context, objective, rates)
    j_on, j_post, reff = evaluated[:, :3].T
    susceptible = evaluated[:, 3:]
    burden_weights = context.objective_weights[objective]
    if (not np.isfinite(evaluated).all() or np.any((susceptible < 0) | (susceptible > 1))
            or np.any(j_on < 0) or np.any(j_post < j_on - RESOURCE_ATOL)
            or np.any(j_post > burden_weights.sum() + RESOURCE_ATOL)
            or np.any((reff < 0) | (reff > r0 + OBJECTIVE_ATOL))):
        raise ValueError("strict final-state outcomes violate physical bounds")
    np.testing.assert_allclose(j_on, (1 - susceptible) @ burden_weights, atol=RESOURCE_ATOL, rtol=0)
    references = np.asarray([[float(reference[f"{prefix}_{phase}_{objective}_normalized"])
                              for phase in ("first", "second")] for prefix in REFERENCES])
    replay_error = float(np.max(np.abs(evaluated[-2:, :2] - references)))
    if replay_error > OBJECTIVE_ATOL:
        raise ValueError(f"strict closure replay differs from the accepted reference by {replay_error:.8g}")

    minima = [int(np.argmin(j_on)), int(np.argmin(j_post))]
    gaps = [float(j_on[-2] - j_on[minima[0]]), float(j_post[-1] - j_post[minima[1]])]
    if max(gaps) > MINIMUM_GAP_ATOL:
        failure = {"status": "failed", "r0": r0, "objective": objective, "closure_total": total,
                   "reference_objective_gaps": gaps, "challengers": rates[minima].tolist(),
                   "challenger_burdens": evaluated[minima, :3].tolist(), "reference_sources": sources}
        publish_json(log / "sample_minimum_failure.json", failure)
        raise RuntimeError(f"sample improves on the saved objective by {max(gaps):.8g} per capita at R0={r0:g} for {objective}")

    publish_npz(data_path, closure_rates=rates, susceptible_on_by_age=susceptible,
                j_on=j_on, j_post=j_post, reff_post=reff, point_type=point_type)
    labels, counts = np.unique(point_type, return_counts=True)
    reference_warnings = json.loads(reference["qc_warnings"])
    validation = {"status": "valid", "error_count": 0, "r0": r0, "objective": objective,
                  "closure_total": total, "closure_resource_weights": weights.tolist(),
                  "maximum_strength_residual": residual, "age_labels": list(context.mixing.age_labels),
                  "setting_labels": list(SETTINGS), "points": record(data_path), "point_count": len(rates),
                  "sampling": {"method": "conditional scrambled Sobol on the exact plane, polygon edges and vertices",
                               "seed": SEED, "accepted_counts": dict(zip(labels.tolist(), counts.tolist(), strict=True))},
                  "reference_sources": sources, "input_records": input_records, "configuration": record(settings.config_path),
                  "script": record(Path(__file__)), "reference_warnings": reference_warnings,
                  "reference_maximum_replay_error": replay_error, "sampled_reference_objective_gaps": gaps,
                  "sampled_reference_gap_tolerance": MINIMUM_GAP_ATOL,
                  "reference_markers_coincident": bool(np.allclose(controls[0], controls[1], atol=RESOURCE_ATOL, rtol=0)),
                  "global_optimality_certified": False}
    publish_json(validation_path, validation)
    publish_json(log / "computation.json", {"validation": record(validation_path), "elapsed_seconds": time.monotonic() - started})
    return dict(r0=r0, objective=objective, closure_total=total, count=len(rates),
                reference_warnings=reference_warnings, objective_gaps=gaps, markers=evaluated[-2:, :3].tolist(),
                output=record(validation_path))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--r0", type=float, choices=R0_VALUES, help="default: all three reproduction numbers")
    parser.add_argument("--objective", choices=OBJECTIVES, help="default: both objectives")
    parser.add_argument("--workers", type=int, default=6)
    args = parser.parse_args(argv)
    if args.workers < 1:
        parser.error("--workers must be positive")
    references, sources, inputs = _accepted_references(load_settings())
    cases = product((args.r0,) if args.r0 is not None else R0_VALUES,
                    (args.objective,) if args.objective is not None else OBJECTIVES)
    tasks = [(r0, objective, references[r0, objective], sources, inputs) for r0, objective in cases]
    workers = min(args.workers, len(tasks))
    if workers == 1:
        for task in tasks:
            print(json.dumps(_run_case(task)), flush=True)
    else:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            for result in pool.map(_run_case, tasks):
                print(json.dumps(result), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
