"""Validate saved screening surfaces, including equations and strict replay."""

from __future__ import annotations

import argparse
import csv
from dataclasses import asdict
from datetime import datetime, timezone
import json

import numpy as np

from experiments.free_screening_dynamics.configuration import load_settings, sha256_file
from experiments.free_screening_dynamics.model import PolicyEvaluator, build_experiment_context
from .model import boundary_cases, rates_for_case
from .run import CONFIG, OBJECTIVES, PHASES, R0, case_filename, output_root, provenance, write_json


def _numeric(payload, name, shape, errors):
    try:
        array = np.asarray(payload[name], dtype=float)
        if array.shape != shape or not np.isfinite(array).all():
            raise ValueError(f"expected finite shape {shape}")
        return array
    except (KeyError, TypeError, ValueError) as exc:
        errors.append(f"{name}: {exc}")
        return None


def _exact(payload, name, expected, errors):
    if name not in payload or not np.array_equal(payload[name], np.asarray(expected)):
        errors.append(f"{name} does not match the declared identity")


def _compare(actual, expected, label, errors, *, atol=1e-10, rtol=1e-10):
    if actual is not None and not np.allclose(actual, expected, atol=atol, rtol=rtol):
        errors.append(f"{label} is inconsistent")


def _equation_residuals(cumulative, rates, axis, effective_lookup, context):
    """Evaluate the original equations independently at every stored point."""
    first, second = cumulative[:, :, 0], cumulative[:, :, 1]
    rate_indices = np.rint(rates * (axis.size - 1)).astype(int)
    age_indices = np.arange(8)
    effective = effective_lookup[rate_indices[..., context.model_age_to_screening_group], age_indices]
    parameters = context.open_parameters
    matrix = np.asarray(parameters.transmission_matrix)
    memory = np.asarray(parameters.memory_term)
    total = np.asarray(context.initial_state.total)
    susceptible = np.asarray(context.initial_state.susceptible)
    removed = np.asarray(context.initial_state.removed)
    first_force = (effective * (first - removed) + memory) @ matrix.T
    first_expected = total - susceptible * np.exp(-first_force)
    second_force = ((second - first) * parameters.effective_infectiousness + memory) @ matrix.T
    second_expected = total - (total - first) * np.exp(-second_force)
    return float(np.max(np.abs(first - first_expected))), float(np.max(np.abs(second - second_expected)))


def validate_case(payload, case, axis, source, context, evaluator, effective_lookup, boundaries):
    """Check one surface and retain shared edge values for cross-case checks."""
    errors = []
    count = axis.size
    for name, expected in {
        "schema_version": "1.0", "case_id": case.case_id,
        "fixed_groups": case.fixed_groups, "fixed_rates": case.fixed_rates,
        "varying_groups": case.varying_groups, "axis": axis,
        "phase_labels": PHASES, "age_labels": context.mixing.age_labels,
        "screening_group_labels": context.screening_group_labels,
        "objective_labels": OBJECTIVES, "r0": context.target_r0,
        "screening_rates": rates_for_case(case, axis),
    }.items():
        _exact(payload, name, expected, errors)
    try:
        if json.loads(str(payload["provenance_json"].item())) != source:
            errors.append("provenance does not match current code/configuration/inputs")
    except (KeyError, AttributeError, TypeError, ValueError) as exc:
        errors.append(f"provenance_json is invalid: {exc}")
    for name in ("population_counts", "population_weights", "ifr", "yll_per_infection"):
        _compare(_numeric(payload, name, (8,), errors), getattr(context, name), name, errors, atol=1e-12, rtol=1e-12)
    _compare(_numeric(payload, "achieved_r0", (), errors), context.achieved_r0, "achieved_r0", errors)
    elapsed = _numeric(payload, "elapsed_seconds", (), errors)
    if elapsed is not None and elapsed < 0:
        errors.append("elapsed_seconds must be non-negative")
    cumulative = _numeric(payload, "cumulative_fraction", (count, count, 2, 8), errors)
    normalized = _numeric(payload, "normalized_totals", (count, count, 2, 3), errors)
    absolute = _numeric(payload, "absolute_totals", (count, count, 2, 3), errors)
    age_arrays = {name: _numeric(payload, name, (count, count, 2, 8), errors) for name in ("infections_by_age", "deaths_by_age", "yll_by_age")}
    diagnostics = {"replay_points": 0, "duplicate_points": 0, "max_equation_residual": [None, None]}
    if cumulative is None:
        return errors, diagnostics
    initial = np.asarray(context.initial_state.total) - np.asarray(context.initial_state.susceptible)
    first, second = cumulative[:, :, 0], cumulative[:, :, 1]
    if np.any(first < initial - 1e-12) or np.any(second < first - 1e-12) or np.any(cumulative > 1.0 + 1e-12):
        errors.append("terminal cumulative mass must satisfy initial <= NPI-on <= NPI-off <= 1")
    infections = cumulative * context.population_counts
    for name, expected in {
        "infections_by_age": infections, "deaths_by_age": infections * context.ifr,
        "yll_by_age": infections * context.yll_per_infection,
    }.items():
        _compare(age_arrays[name], expected, name, errors, atol=1e-7, rtol=1e-12)
    expected_normalized = np.stack([cumulative @ context.objective_weights[name] for name in OBJECTIVES], axis=-1)
    _compare(normalized, expected_normalized, "normalized_totals", errors, atol=1e-12, rtol=1e-12)
    _compare(absolute, expected_normalized * context.total_population, "absolute_totals", errors, atol=1e-6, rtol=1e-12)
    rates = rates_for_case(case, axis)
    residuals = _equation_residuals(cumulative, rates, axis, effective_lookup, context)
    diagnostics["max_equation_residual"] = list(residuals)
    if max(residuals) > max(1e-10, evaluator.strict_ctol * 10):
        errors.append(f"final-state equation residual exceeds tolerance: {residuals}")
    samples = sorted({(0, 0), (0, count - 1), (count - 1, 0), (count - 1, count - 1), (count // 2, count // 2), (count // 3, 2 * count // 3), (2 * count // 3, count // 3)})
    for i, j in samples:
        try:
            replay = evaluator.evaluate(rates[i, j], strict=True)
            _compare(cumulative[i, j], np.stack(replay.cumulative_states), f"strict replay at ({i},{j})", errors, atol=2e-8, rtol=1e-10)
            diagnostics["replay_points"] += 1
        except Exception as exc:
            errors.append(f"strict replay at ({i},{j}) failed: {type(exc).__name__}: {exc}")
    edges = {(i, j) for i in (0, count - 1) for j in range(count)} | {(i, j) for i in range(count) for j in (0, count - 1)}
    for i, j in sorted(edges):
        key = tuple(np.rint(rates[i, j] * (count - 1)).astype(int))
        if key in boundaries:
            _compare(cumulative[i, j], boundaries[key], f"duplicate boundary {key}", errors, atol=2e-8, rtol=1e-10)
            diagnostics["duplicate_points"] += 1
        else:
            boundaries[key] = cumulative[i, j].copy()
    return errors, diagnostics


def _validate_index(path, cases, records, count, labels, errors):
    with path.open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    if len(rows) != len(cases):
        errors.append("cases.csv must contain exactly 24 rows")
        return
    for row, case in zip(rows, cases, strict=True):
        expected = {
            "case_id": case.case_id,
            "fixed_group_1": labels[case.fixed_groups[0]], "fixed_rate_1": case.fixed_rates[0],
            "fixed_group_2": labels[case.fixed_groups[1]], "fixed_rate_2": case.fixed_rates[1],
            "axis_0_group": labels[case.varying_groups[0]], "axis_1_group": labels[case.varying_groups[1]],
            "grid_count": count, "point_count": count**2,
            "file": case_filename(case), "sha256": records.get(case.case_id, {}).get("sha256"),
        }
        if row != {name: str(value) for name, value in expected.items()}:
            errors.append(f"cases.csv row {case.case_id} identity or hash is inconsistent")


def validate(grid_count=101, r0=R0):
    """Write an invalid receipt on any missing, stale, or scientifically invalid data."""
    root = output_root(grid_count, r0)
    errors, details = [], []
    source = None
    try:
        settings = load_settings(CONFIG)
        source = provenance(settings)
        context = build_experiment_context(settings, r0)
        evaluator = PolicyEvaluator(context, settings)
        cases = boundary_cases()
        axis = np.linspace(0.0, 1.0, grid_count)
        effective_lookup = np.stack([context.model.effective_infectiousness_for_screening(np.full(4, value)) for value in axis])
        metadata = json.loads((root / "run_metadata.json").read_text(encoding="utf-8"))
        expected_metadata = {
            "schema_version": "1.0", "study": "screening_boundary_grid", "version": "v6", "r0": r0,
            "grid_count": grid_count, "case_count": 24, "point_count": 24 * grid_count**2,
            "phase_labels": list(PHASES), "objective_labels": list(OBJECTIVES), "provenance": source,
            "array_order": {"cumulative_fraction": ["axis_0", "axis_1", "phase", "model_age"], "totals": ["axis_0", "axis_1", "phase", "objective"]},
            "scientific_parameters": json.loads(json.dumps({"region_code": settings.region_code, "contact_variant": settings.contact_variant, "model": asdict(settings.model), "screening": asdict(settings.screening)})),
        }
        for name, expected in expected_metadata.items():
            if metadata.get(name) != expected:
                errors.append(f"run_metadata.{name} is inconsistent")
        if metadata.get("status") not in ("computed", "complete"):
            errors.append("run metadata status must be computed or complete")
        record_list = metadata.get("cases", [])
        if not isinstance(record_list, list) or len(record_list) != 24 or {record.get("case_id") for record in record_list} != {case.case_id for case in cases}:
            errors.append("run metadata must index exactly the 24 distinct cases")
        records = {record["case_id"]: record for record in record_list}
        if metadata.get("cases_csv_sha256") != sha256_file(root / "cases.csv"):
            errors.append("cases.csv hash differs from run metadata")
        _validate_index(root / "cases.csv", cases, records, grid_count, context.screening_group_labels, errors)
        boundaries = {}
        for case in cases:
            case_errors = []
            diagnostics = {}
            path = root / case_filename(case)
            try:
                record = records.get(case.case_id, {})
                if record.get("file") != path.name or record.get("sha256") != sha256_file(path):
                    case_errors.append("file identity or SHA256 differs from run metadata")
                with np.load(path, allow_pickle=False) as payload:
                    current_errors, diagnostics = validate_case(payload, case, axis, source, context, evaluator, effective_lookup, boundaries)
                    case_errors.extend(current_errors)
                    if record.get("elapsed_seconds") != float(payload["elapsed_seconds"]):
                        case_errors.append("elapsed_seconds differs from run metadata")
            except Exception as exc:
                case_errors.append(f"{type(exc).__name__}: {exc}")
            errors.extend(f"case {case.case_id}: {error}" for error in case_errors)
            details.append({"case_id": case.case_id, "file": path.name, "valid": not case_errors, **diagnostics})
    except Exception as exc:
        errors.append(f"validation setup: {type(exc).__name__}: {exc}")
    receipt = {
        "schema_version": "1.0", "status": "invalid" if errors else "valid",
        "validated_at_utc": datetime.now(timezone.utc).isoformat(), "provenance": source,
        "grid_count": grid_count, "expected_case_count": 24, "case_count": sum(item["valid"] for item in details),
        "point_count": 24 * grid_count**2, "error_count": len(errors), "errors": errors, "cases": details,
    }
    write_json(root / "validation.json", receipt)
    return receipt


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--grid-count", type=int, default=101)
    parser.add_argument("--r0", type=float, choices=(3.0, 9.0), default=R0)
    arguments = parser.parse_args(argv)
    receipt = validate(arguments.grid_count, arguments.r0)
    print(json.dumps({name: receipt[name] for name in ("status", "case_count", "point_count", "error_count")}))
    return 0 if receipt["status"] == "valid" else 1


if __name__ == "__main__":
    raise SystemExit(main())
