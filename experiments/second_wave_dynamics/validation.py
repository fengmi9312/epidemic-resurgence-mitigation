"""Independently validate formal closure cells and aggregate tables."""

from __future__ import annotations

import argparse
import csv
from datetime import datetime, timezone
import json
from pathlib import Path
from typing import Any

import numpy as np

from .configuration import DEFAULT_CONFIG_PATH, OBJECTIVES, PROJECT_ROOT, code_sha256, load_settings, sha256_file
from .run import CELL_SCHEMA_VERSION, _age_rows, _free_search_references, _summary_row, cell_path, write_json_atomic


POLICIES = ("second_opt", "matched_total_first_opt")
PHASES = ("first", "second")


def _close(actual, expected, *, atol: float = 1e-8, rtol: float = 1e-10) -> bool:
    try:
        return bool(np.isclose(float(actual), float(expected), atol=atol, rtol=rtol))
    except (TypeError, ValueError):
        return False


def validate_cell(payload: dict[str, Any], settings, objective: str, r0_index: int, config_digest: str, source_digest: str, *, expected_context=None, strict_evaluator=None, reference_closure=None) -> tuple[list[str], list[str]]:
    errors, warnings = [], []
    identity = payload.get("identity", {})
    expected_identity = {
        "study": settings.name,
        "version": settings.version,
        "region_code": settings.region_code,
        "objective": objective,
        "r0_index": r0_index,
        "r0_key": int(round(10 * settings.r0_values[r0_index])),
        "r0": settings.r0_values[r0_index],
    }
    if payload.get("schema_version") != CELL_SCHEMA_VERSION or payload.get("status") != "complete":
        errors.append("invalid cell schema or status")
    if identity != expected_identity:
        errors.append("cell identity does not match its configured coordinate")
    if payload.get("provenance") != {"config_sha256": config_digest, "code_sha256": source_digest}:
        errors.append("cell provenance does not match the current run")
    context = payload.get("context", {})
    result = payload.get("result", {})
    if result.get("objective") != objective:
        errors.append("result objective does not match cell identity")

    try:
        counts = np.asarray(context["population_counts"], dtype=float)
        weights = np.asarray(context["population_weights"], dtype=float)
        ifr = np.asarray(context["ifr"], dtype=float)
        yll_weights = np.asarray(context["expected_yll_per_infection_years"], dtype=float)
        resource_weights = np.asarray(context["resource_weights"], dtype=float)
        age_labels = tuple(context["age_labels"])
    except (KeyError, TypeError, ValueError):
        errors.append("context arrays are missing or malformed")
        return errors, warnings
    if any(array.shape != (8,) for array in (counts, weights, ifr, yll_weights)) or resource_weights.shape != (3,) or len(age_labels) != 8:
        errors.append("context arrays have incorrect dimensions")
        return errors, warnings
    if np.any(~np.isfinite(np.concatenate((counts, weights, ifr, yll_weights, resource_weights)))) or np.any(counts <= 0.0):
        errors.append("context arrays contain invalid values")
    if not _close(weights.sum(), 1.0, atol=1e-12) or not _close(resource_weights.sum(), 1.0, atol=1e-10):
        errors.append("population or closure resource weights do not sum to one")
    if not _close(context.get("achieved_r0"), settings.r0_values[r0_index], atol=1e-10, rtol=1e-10):
        errors.append("achieved R0 does not match the configured target")

    policy_fractions: dict[str, dict[str, np.ndarray]] = {}
    total_population = float(counts.sum())
    for policy_name in POLICIES:
        policy = result.get(policy_name, {})
        expected_phase = "second" if policy_name == "second_opt" else "first"
        if policy.get("optimized_objective") != objective or policy.get("optimized_phase") != expected_phase:
            errors.append(f"{policy_name} optimization identity is invalid")
        try:
            closure = np.asarray(policy["evaluation"]["closure"], dtype=float)
            closure_total = float(policy["closure_total"])
        except (KeyError, TypeError, ValueError):
            errors.append(f"{policy_name} closure is missing or malformed")
            continue
        if closure.shape != (3,) or np.any(~np.isfinite(closure)) or np.any((closure < -1e-9) | (closure > 1.0 + 1e-9)):
            errors.append(f"{policy_name} closure violates [0, 1]^3")
            continue
        if not _close(resource_weights @ closure, closure_total):
            errors.append(f"{policy_name} closure total is inconsistent")
        if not isinstance(policy.get("search_agreement"), bool):
            errors.append(f"{policy_name} search agreement is missing")
        elif not policy["search_agreement"]:
            warnings.append(f"{policy_name} search agreement is unresolved")
        expected_agreement_tolerance = settings.search.normalized_agreement_tolerance(objective, total_population)
        if not _close(policy.get("agreement_absolute_tolerance"), settings.search.agreement_absolute_tolerances[objective], atol=0.0, rtol=0.0):
            errors.append(f"{policy_name} absolute agreement tolerance is inconsistent")
        if not _close(policy.get("agreement_normalized_tolerance"), expected_agreement_tolerance, atol=1e-18, rtol=1e-12):
            errors.append(f"{policy_name} normalized agreement tolerance is inconsistent")
        policy_fractions[policy_name] = {}
        for phase in PHASES:
            try:
                phase_payload = policy["evaluation"]["phases"][phase]
                fractions = np.asarray(phase_payload["cumulative_infection_fraction_by_age"], dtype=float)
                infections = np.asarray(phase_payload["cumulative_infections_by_age"], dtype=float)
                deaths = np.asarray(phase_payload["expected_deaths_by_age"], dtype=float)
                yll = np.asarray(phase_payload["expected_yll_by_age"], dtype=float)
            except (KeyError, TypeError, ValueError):
                errors.append(f"{policy_name}/{phase} distribution is missing or malformed")
                continue
            if any(array.shape != (8,) or np.any(~np.isfinite(array)) for array in (fractions, infections, deaths, yll)):
                errors.append(f"{policy_name}/{phase} distribution has invalid dimensions or values")
                continue
            if np.any((fractions < -1e-12) | (fractions > 1.0 + 1e-12)):
                errors.append(f"{policy_name}/{phase} cumulative fractions leave [0, 1]")
            if not np.allclose(infections, counts * fractions, rtol=1e-10, atol=1e-6):
                errors.append(f"{policy_name}/{phase} infection distribution is inconsistent")
            if not np.allclose(deaths, infections * ifr, rtol=1e-10, atol=1e-8):
                errors.append(f"{policy_name}/{phase} death distribution is inconsistent")
            if not np.allclose(yll, infections * yll_weights, rtol=1e-10, atol=1e-7):
                errors.append(f"{policy_name}/{phase} YLL distribution is inconsistent")
            expected_absolute = {"cumulative_infections": infections.sum(), "deaths": deaths.sum(), "yll": yll.sum()}
            for metric in OBJECTIVES:
                if not _close(phase_payload["absolute_totals"][metric], expected_absolute[metric], atol=1e-5):
                    errors.append(f"{policy_name}/{phase}/{metric} absolute total is inconsistent")
                if not _close(phase_payload["normalized_totals"][metric], expected_absolute[metric] / total_population, atol=1e-12):
                    errors.append(f"{policy_name}/{phase}/{metric} normalized total is inconsistent")
            policy_fractions[policy_name][phase] = fractions
        if set(policy_fractions[policy_name]) == set(PHASES) and np.any(policy_fractions[policy_name]["second"] < policy_fractions[policy_name]["first"] - 1e-10):
            errors.append(f"{policy_name} second terminal state is below its first terminal state")
        try:
            optimized_phase = policy["evaluation"]["phases"][expected_phase]
            if not _close(policy["normalized_objective"], optimized_phase["normalized_totals"][objective], atol=1e-12):
                errors.append(f"{policy_name} normalized objective does not match its strict terminal state")
            if not _close(policy["absolute_objective"], optimized_phase["absolute_totals"][objective], atol=1e-5):
                errors.append(f"{policy_name} absolute objective does not match its strict terminal state")
        except (KeyError, TypeError, ValueError):
            errors.append(f"{policy_name} optimized objective fields are incomplete")

    try:
        second = result["second_opt"]
        first = result["matched_total_first_opt"]
        if not _close(second["closure_total"], first["closure_total"]):
            errors.append("the two policies do not have the same closure total")
        if abs(float(first["resource_residual"])) > 1e-8:
            errors.append("matched first-opt violates the shared total")
        tolerance = settings.search.normalized_agreement_tolerance(objective, total_population)
        second_own = second["evaluation"]["phases"]["second"]["normalized_totals"][objective]
        second_cross = first["evaluation"]["phases"]["second"]["normalized_totals"][objective]
        first_own = first["evaluation"]["phases"]["first"]["normalized_totals"][objective]
        first_cross = second["evaluation"]["phases"]["first"]["normalized_totals"][objective]
        if second_own > second_cross + tolerance:
            errors.append("free second-opt is dominated by the matched first-opt on its own objective")
        if first_own > first_cross + tolerance:
            errors.append("matched first-opt is dominated by second-opt on its own objective")
    except (KeyError, TypeError, ValueError):
        errors.append("cross-policy comparison fields are incomplete")
    qc_warnings = result.get("qc", {}).get("warnings", [])
    if not isinstance(qc_warnings, list):
        errors.append("cell QC warnings are malformed")
        qc_warnings = []
    for warning in qc_warnings:
        message = f"cell QC: {warning}"
        if message not in warnings:
            warnings.append(message)
    if bool(result.get("qc", {}).get("passed")) != (not qc_warnings):
        errors.append("cell QC flag and warnings disagree")

    if expected_context is not None:
        if strict_evaluator is None:
            errors.append("strict evaluator is required with an expected context")
            return errors, warnings
        expected_arrays = {
            "population_counts": expected_context.population_counts,
            "population_weights": expected_context.population_weights,
            "ifr": expected_context.ifr,
            "expected_yll_per_infection_years": expected_context.yll_per_infection,
            "resource_weights": expected_context.resource_weights,
        }
        if settings.resource_basis == "equal_settings":
            from src.age_region_closure import nonhome_closure_resource_weights

            expected_arrays["contact_weights"] = nonhome_closure_resource_weights(expected_context.model)
        for name, expected in expected_arrays.items():
            try:
                actual = np.asarray(context[name], dtype=float)
            except (KeyError, TypeError, ValueError):
                errors.append(f"context {name} is missing or malformed")
                continue
            if actual.shape != expected.shape or not np.allclose(actual, expected, rtol=1e-12, atol=1e-12):
                errors.append(f"context {name} does not match the declared United States input")
        expected_scalars = {
            "target_r0": expected_context.target_r0,
            "achieved_r0": expected_context.achieved_r0,
            "reference_r0_at_k1": expected_context.reference_r0_at_k1,
            "transmission_scale": expected_context.transmission_scale,
        }
        for name, expected in expected_scalars.items():
            if not _close(context.get(name), expected, atol=1e-12, rtol=1e-12):
                errors.append(f"context {name} does not match the rebuilt model")
        if tuple(context.get("age_labels", ())) != tuple(expected_context.mixing.age_labels) or context.get("region_name") != expected_context.mixing.region_name or context.get("contact_variant") != expected_context.mixing.contact_variant:
            errors.append("context identity does not match the rebuilt United States model")

        for policy_name in POLICIES:
            try:
                stored = result[policy_name]
                rebuilt = strict_evaluator.evaluate(stored["evaluation"]["closure"], strict=True).as_dict(expected_context)
            except (KeyError, TypeError, ValueError, RuntimeError) as exception:
                errors.append(f"{policy_name} strict model replay failed: {type(exception).__name__}: {exception}")
                continue
            for phase in PHASES:
                actual_phase = stored["evaluation"]["phases"][phase]
                rebuilt_phase = rebuilt["phases"][phase]
                for field in ("cumulative_infection_fraction_by_age", "cumulative_infections_by_age", "expected_deaths_by_age", "expected_yll_by_age"):
                    if not np.allclose(np.asarray(actual_phase[field], dtype=float), np.asarray(rebuilt_phase[field], dtype=float), rtol=1e-11, atol=1e-6):
                        errors.append(f"{policy_name}/{phase}/{field} does not match strict model replay")
                for scale in ("normalized_totals", "absolute_totals"):
                    for metric in OBJECTIVES:
                        atol = 1e-12 if scale == "normalized_totals" else 1e-5
                        if not _close(actual_phase[scale][metric], rebuilt_phase[scale][metric], atol=atol, rtol=1e-11):
                            errors.append(f"{policy_name}/{phase}/{scale}/{metric} does not match strict model replay")
        if reference_closure is not None:
            try:
                second_policy = result["second_opt"]
                reference = second_policy["free_search_reference"]
                strict_reference_score = strict_evaluator.objective(objective, "second", strict=True)(reference_closure)
                if reference["closure"] != list(reference_closure) or not _close(reference["strict_normalized_objective"], strict_reference_score, atol=1e-12):
                    errors.append("free-search reference does not match its pinned candidate or strict replay")
                tolerance = settings.search.normalized_agreement_tolerance(objective, total_population)
                if second_policy["normalized_objective"] > strict_reference_score + tolerance:
                    errors.append("free second-opt is worse than the strictly replayed reference candidate")
            except (KeyError, TypeError, ValueError, RuntimeError) as exception:
                errors.append(f"free-search reference replay failed: {type(exception).__name__}: {exception}")
    return errors, warnings


def _csv_receipt(path: Path, expected_rows: list[dict[str, Any]], key_fields: tuple[str, ...]) -> tuple[list[str], dict[str, Any]]:
    errors = []
    if not path.is_file():
        return [f"missing aggregate CSV: {path.name}"], {"path": path.relative_to(PROJECT_ROOT).as_posix(), "rows": 0, "sha256": None}
    with path.open("r", encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream)
        rows = list(reader)
        fieldnames = reader.fieldnames
    keys = [tuple(row.get(field) for field in key_fields) for row in rows]
    if len(rows) != len(expected_rows):
        errors.append(f"{path.name} has {len(rows)} rows; expected {len(expected_rows)}")
    if len(set(keys)) != len(keys):
        errors.append(f"{path.name} has duplicate keys")
    expected_fields = list(expected_rows[0]) if expected_rows else []
    if fieldnames != expected_fields:
        errors.append(f"{path.name} columns do not match the aggregate contract")
    elif len(rows) == len(expected_rows):
        for row_index, (actual, expected) in enumerate(zip(rows, expected_rows, strict=True), start=2):
            expected_text = {field: "" if value is None else str(value) for field, value in expected.items()}
            if actual != expected_text:
                errors.append(f"{path.name} row {row_index} does not match its source cell")
                break
    return errors, {"path": path.relative_to(PROJECT_ROOT).as_posix(), "rows": len(rows), "sha256": sha256_file(path)}


def validate_output(config_path: str | Path = DEFAULT_CONFIG_PATH) -> dict[str, Any]:
    from .model import PolicyEvaluator, build_experiment_context

    settings = load_settings(config_path)
    config_digest = sha256_file(settings.config_path)
    source_digest = code_sha256(settings.config_path)
    errors, warnings = [], []
    cells = []
    try:
        references = _free_search_references(settings)
    except (OSError, KeyError, ValueError) as exception:
        references = {}
        errors.append(f"free-search reference could not be verified: {exception}")
    for r0_index, r0 in enumerate(settings.r0_values):
        try:
            expected_context = build_experiment_context(settings, r0)
            strict_evaluator = PolicyEvaluator(expected_context, settings)
        except Exception as exception:
            errors.append(f"R0={r0:.1f}: could not rebuild United States model: {type(exception).__name__}: {exception}")
            expected_context = None
            strict_evaluator = None
        for objective in settings.objectives:
            path = cell_path(settings.output_root, objective, r0)
            if not path.is_file():
                errors.append(f"missing cell: {path.name}")
                continue
            try:
                with path.open("r", encoding="utf-8") as stream:
                    payload = json.load(stream)
                cell_errors, cell_warnings = validate_cell(payload, settings, objective, r0_index, config_digest, source_digest, expected_context=expected_context, strict_evaluator=strict_evaluator, reference_closure=references.get((objective, r0_index)))
                errors.extend(f"{path.name}: {message}" for message in cell_errors)
                warnings.extend(f"{path.name}: {message}" for message in cell_warnings)
                cells.append(payload)
            except (OSError, ValueError, TypeError) as exception:
                errors.append(f"{path.name}: {type(exception).__name__}: {exception}")

    metadata_path = settings.output_root / settings.metadata_filename
    metadata = {}
    if not metadata_path.is_file():
        errors.append("run metadata is missing")
    else:
        with metadata_path.open("r", encoding="utf-8") as stream:
            metadata = json.load(stream)
        expected_status = "complete_with_warnings" if warnings else "complete"
        if metadata.get("status") != expected_status or metadata.get("config_sha256") != config_digest or metadata.get("code_sha256") != source_digest:
            errors.append("run metadata is incomplete or does not match current code/configuration")
        for item in metadata.get("inputs", []):
            path = PROJECT_ROOT / item.get("path", "")
            if not path.is_file() or sha256_file(path) != item.get("sha256"):
                errors.append(f"input provenance mismatch: {item.get('name', '<unknown>')}")

    objective_order = {name: index for index, name in enumerate(settings.objectives)}
    ordered_cells = sorted(cells, key=lambda cell: (objective_order[cell["identity"]["objective"]], cell["identity"]["r0_index"]))
    expected_summary_rows = [_summary_row(cell) for cell in ordered_cells]
    expected_age_rows = [row for cell in ordered_cells for row in _age_rows(cell)]
    summary_errors, summary = _csv_receipt(settings.output_root / settings.summary_filename, expected_summary_rows, ("objective", "r0_index"))
    age_errors, age = _csv_receipt(settings.output_root / settings.age_distribution_filename, expected_age_rows, ("objective", "r0_index", "policy", "phase", "age_index"))
    errors.extend(summary_errors)
    errors.extend(age_errors)
    artifacts = metadata.get("artifacts", {})
    for name, receipt in (("summary", summary), ("age_distributions", age)):
        recorded = artifacts.get(name) or {}
        if recorded.get("sha256") != receipt["sha256"]:
            errors.append(f"{name} hash does not match run metadata")
    if metadata.get("compatible_cell_count") != len(cells) or metadata.get("qc_passed_count") != sum(int(cell.get("result", {}).get("qc", {}).get("passed", False)) for cell in cells):
        errors.append("run metadata cell or QC counts are inconsistent")
    validation_status = "invalid" if errors else ("valid_with_warnings" if warnings else "valid")
    return {
        "schema_version": "1.0",
        "status": validation_status,
        "validated_at_utc": datetime.now(timezone.utc).isoformat(),
        "config_sha256": config_digest,
        "code_sha256": source_digest,
        "cell_count": len(cells),
        "expected_cell_count": settings.expected_cell_count,
        "optimization_stage_count": 2 * len(cells),
        "error_count": len(errors),
        "warning_count": len(warnings),
        "errors": errors,
        "warnings": warnings,
        "artifacts": {"summary": summary, "age_distributions": age, "run_metadata": metadata_path.relative_to(PROJECT_ROOT).as_posix()},
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", default=str(DEFAULT_CONFIG_PATH))
    args = parser.parse_args(argv)
    settings = load_settings(args.config)
    receipt = validate_output(settings.config_path)
    write_json_atomic(settings.output_root / settings.validation_filename, receipt)
    print(f"validation status={receipt['status']} cells={receipt['cell_count']}/{receipt['expected_cell_count']} errors={receipt['error_count']} warnings={receipt['warning_count']}")
    return 0 if receipt["status"] == "valid" else 1


if __name__ == "__main__":
    raise SystemExit(main())


__all__ = ["main", "validate_cell", "validate_output"]
