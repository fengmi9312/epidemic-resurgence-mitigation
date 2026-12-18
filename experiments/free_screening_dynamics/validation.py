"""Independently validate free-screening cells and aggregate tables."""

from __future__ import annotations

import argparse
import csv
from datetime import datetime, timezone
import json
from typing import Any

import numpy as np

from .configuration import DEFAULT_CONFIG_PATH, OBJECTIVES, PROJECT_ROOT, code_sha256, load_settings, sha256_file
from .run import CELL_SCHEMA_VERSION, PHASES, POLICIES, _age_rows, _identity, _summary_row, cell_path, write_json_atomic


def _close(actual, expected, *, atol: float = 1e-8, rtol: float = 1e-10) -> bool:
    try:
        return bool(np.isclose(float(actual), float(expected), atol=atol, rtol=rtol))
    except (TypeError, ValueError):
        return False


def _array(value, shape: tuple[int, ...], label: str, errors: list[str]) -> np.ndarray | None:
    try:
        array = np.asarray(value, dtype=float)
    except (TypeError, ValueError):
        errors.append(f"{label} is not numeric")
        return None
    if array.shape != shape or not np.isfinite(array).all():
        errors.append(f"{label} must have finite shape {shape}")
        return None
    return array


def _compare_context(recorded: dict[str, Any], expected, errors: list[str]) -> None:
    exact = {
        "region_name": expected.mixing.region_name,
        "contact_variant": expected.mixing.contact_variant,
        "age_labels": list(expected.mixing.age_labels),
        "screening_group_labels": list(expected.screening_group_labels),
        "model_age_to_screening_group": expected.model_age_to_screening_group.tolist(),
    }
    for name, value in exact.items():
        if recorded.get(name) != value:
            errors.append(f"context.{name} does not match the declared model context")
    arrays = {
        "population_counts": expected.population_counts,
        "population_weights": expected.population_weights,
        "ifr": expected.ifr,
        "expected_yll_per_infection_years": expected.yll_per_infection,
        "screening_resource_weights": expected.screening_resource_weights,
    }
    for name, value in arrays.items():
        actual = _array(recorded.get(name), value.shape, f"context.{name}", errors)
        if actual is not None and not np.allclose(actual, value, rtol=1e-12, atol=1e-12):
            errors.append(f"context.{name} does not match the declared model context")
    for name, value in {
        "screening_weibull_shape": expected.screening_weibull_shape,
        "screening_weibull_scale_days": expected.screening_weibull_scale_days,
        "target_r0": expected.target_r0,
        "achieved_r0": expected.achieved_r0,
        "reference_r0_at_k1": expected.reference_r0_at_k1,
        "transmission_scale": expected.transmission_scale,
    }.items():
        if not _close(recorded.get(name), value, atol=1e-10):
            errors.append(f"context.{name} does not match the declared model context")


def _validate_phase(phase_payload: dict[str, Any], policy_label: str, phase: str, context: dict[str, Any], errors: list[str]) -> np.ndarray | None:
    prefix = f"{policy_label}.{phase}"
    fractions = _array(phase_payload.get("cumulative_infection_fraction_by_age"), (8,), f"{prefix}.cumulative_infection_fraction_by_age", errors)
    infections = _array(phase_payload.get("cumulative_infections_by_age"), (8,), f"{prefix}.cumulative_infections_by_age", errors)
    deaths = _array(phase_payload.get("expected_deaths_by_age"), (8,), f"{prefix}.expected_deaths_by_age", errors)
    yll = _array(phase_payload.get("expected_yll_by_age"), (8,), f"{prefix}.expected_yll_by_age", errors)
    population = _array(context.get("population_counts"), (8,), "context.population_counts", errors)
    weights = _array(context.get("population_weights"), (8,), "context.population_weights", errors)
    ifr = _array(context.get("ifr"), (8,), "context.ifr", errors)
    yll_per_infection = _array(context.get("expected_yll_per_infection_years"), (8,), "context.expected_yll_per_infection_years", errors)
    if fractions is None or infections is None or deaths is None or yll is None or population is None or weights is None or ifr is None or yll_per_infection is None:
        return fractions
    tolerance = 64.0 * np.finfo(float).eps
    if np.any(fractions < -tolerance) or np.any(fractions > 1.0 + tolerance):
        errors.append(f"{prefix} cumulative fractions leave [0, 1]")
    expected_arrays = {
        "cumulative infections": population * fractions,
        "deaths": population * fractions * ifr,
        "yll": population * fractions * yll_per_infection,
    }
    for label, actual in (("cumulative infections", infections), ("deaths", deaths), ("yll", yll)):
        if not np.allclose(actual, expected_arrays[label], rtol=1e-10, atol=1e-7):
            errors.append(f"{prefix} {label} age distribution is inconsistent")
    normalized = phase_payload.get("normalized_totals", {})
    absolute = phase_payload.get("absolute_totals", {})
    objective_weights = {
        "cumulative_infections": weights,
        "deaths": weights * ifr,
        "yll": weights * yll_per_infection,
    }
    total_population = float(population.sum())
    for objective in OBJECTIVES:
        expected_normalized = float(objective_weights[objective] @ fractions)
        if not _close(normalized.get(objective), expected_normalized, atol=1e-11):
            errors.append(f"{prefix} normalized {objective} total is inconsistent")
        if not _close(absolute.get(objective), total_population * expected_normalized, atol=1e-5):
            errors.append(f"{prefix} absolute {objective} total is inconsistent")
    return fractions


def _validate_policy(policy: dict[str, Any], policy_name: str, objective: str, context: dict[str, Any], settings, errors: list[str], *, strict_evaluator=None) -> tuple[np.ndarray | None, float | None]:
    label = f"result.{policy_name}"
    rates = _array(policy.get("evaluation", {}).get("screening_rates"), (4,), f"{label}.screening_rates", errors)
    weights = _array(context.get("screening_resource_weights"), (4,), "context.screening_resource_weights", errors)
    total = None
    if rates is not None:
        if np.any((rates < -1e-10) | (rates > 1.0 + 1e-10)):
            errors.append(f"{label}.screening_rates leave [0, 1]")
        if weights is not None:
            total = float(weights @ rates)
            if not _close(policy.get("screening_total"), total, atol=1e-9):
                errors.append(f"{label}.screening_total is inconsistent")
            if not _close(policy.get("evaluation", {}).get("screening_total"), total, atol=1e-9):
                errors.append(f"{label}.evaluation.screening_total is inconsistent")
    expected_phase = "second" if policy_name == "second_opt" else "first"
    if policy.get("optimized_objective") != objective or policy.get("optimized_phase") != expected_phase:
        errors.append(f"{label} objective or phase identity is inconsistent")
    phases = policy.get("evaluation", {}).get("phases", {})
    if tuple(phases) != PHASES:
        errors.append(f"{label}.evaluation.phases must contain first then second")
        return rates, total
    cumulative = [_validate_phase(phases[phase], label, phase, context, errors) for phase in PHASES]
    if all(value is not None for value in cumulative) and np.any(cumulative[1] < cumulative[0] - 1e-10):
        errors.append(f"{label} second terminal state is below its first terminal state")
    own_phase = phases.get(expected_phase, {})
    own_normalized = own_phase.get("normalized_totals", {}).get(objective)
    own_absolute = own_phase.get("absolute_totals", {}).get(objective)
    if not _close(policy.get("normalized_objective"), own_normalized, atol=1e-11):
        errors.append(f"{label}.normalized_objective is inconsistent")
    if not _close(policy.get("absolute_objective"), own_absolute, atol=1e-5):
        errors.append(f"{label}.absolute_objective is inconsistent")
    if not isinstance(policy.get("search_agreement"), bool):
        errors.append(f"{label}.search_agreement must be Boolean")
    if not isinstance(policy.get("run_best_scores"), list) or not isinstance(policy.get("errors"), list):
        errors.append(f"{label} search diagnostics must be lists")
    total_population = float(np.sum(context.get("population_counts", [])))
    if total_population > 0.0:
        normalized_tolerance = settings.search.normalized_agreement_tolerance(objective, total_population)
        if not _close(policy.get("agreement_absolute_tolerance"), settings.search.agreement_absolute_tolerances[objective], atol=0.0, rtol=0.0):
            errors.append(f"{label}.agreement_absolute_tolerance is inconsistent")
        if not _close(policy.get("agreement_normalized_tolerance"), normalized_tolerance, atol=1e-18, rtol=1e-12):
            errors.append(f"{label}.agreement_normalized_tolerance is inconsistent")
    if strict_evaluator is not None and rates is not None:
        try:
            replay = strict_evaluator.evaluate(rates, strict=True).as_dict(strict_evaluator.context)
            for phase in PHASES:
                for field in ("cumulative_infection_fraction_by_age", "cumulative_infections_by_age", "expected_deaths_by_age", "expected_yll_by_age"):
                    actual = np.asarray(phases[phase][field], dtype=float)
                    expected = np.asarray(replay["phases"][phase][field], dtype=float)
                    if not np.allclose(actual, expected, rtol=1e-11, atol=1e-6):
                        errors.append(f"{label}.{phase}.{field} fails strict scientific replay")
                for scale in ("normalized_totals", "absolute_totals"):
                    for metric in OBJECTIVES:
                        atol = 1e-12 if scale == "normalized_totals" else 1e-5
                        if not _close(phases[phase][scale][metric], replay["phases"][phase][scale][metric], atol=atol, rtol=1e-11):
                            errors.append(f"{label}.{phase}.{scale}.{metric} fails strict scientific replay")
        except Exception as exception:
            errors.append(f"{label} strict replay failed: {type(exception).__name__}: {exception}")
    return rates, total


def validate_cell(payload: dict[str, Any], settings, objective: str, r0_index: int, config_digest: str, source_digest: str, *, expected_context=None, strict_evaluator=None) -> tuple[list[str], list[str]]:
    errors: list[str] = []
    warnings: list[str] = []
    expected_identity = _identity(settings, objective, r0_index)
    if payload.get("schema_version") != CELL_SCHEMA_VERSION or payload.get("status") != "complete":
        errors.append("cell schema or completion status is invalid")
    if payload.get("identity") != expected_identity:
        errors.append("cell identity does not match its configured grid position")
    if payload.get("provenance") != {"config_sha256": config_digest, "code_sha256": source_digest}:
        errors.append("cell provenance does not match current code and configuration")
    context = payload.get("context")
    if not isinstance(context, dict):
        return errors + ["cell context must be an object"], warnings
    if expected_context is not None:
        _compare_context(context, expected_context, errors)
    weights = _array(context.get("screening_resource_weights"), (4,), "context.screening_resource_weights", errors)
    if weights is not None and (np.any(weights <= 0.0) or not _close(weights.sum(), 1.0, atol=1e-12)):
        errors.append("screening resource weights must be positive and sum to one")
    if context.get("screening_group_labels") != ["0-19", "20-39", "40-59", "60+"]:
        errors.append("screening group labels do not match the four-control contract")
    if context.get("model_age_to_screening_group") != [0, 0, 1, 1, 2, 2, 3, 3]:
        errors.append("model-age to screening-group map is invalid")
    counts = _array(context.get("population_counts"), (8,), "context.population_counts", errors)
    population_weights = _array(context.get("population_weights"), (8,), "context.population_weights", errors)
    ifr = _array(context.get("ifr"), (8,), "context.ifr", errors)
    yll = _array(context.get("expected_yll_per_infection_years"), (8,), "context.expected_yll_per_infection_years", errors)
    if counts is not None and np.any(counts <= 0.0):
        errors.append("population counts must be positive")
    if population_weights is not None and (np.any(population_weights <= 0.0) or not _close(population_weights.sum(), 1.0, atol=1e-12)):
        errors.append("population weights must be positive and sum to one")
    if ifr is not None and np.any((ifr < 0.0) | (ifr > 1.0)):
        errors.append("IFR values must lie in [0, 1]")
    if yll is not None and np.any(yll < 0.0):
        errors.append("YLL weights must be non-negative")
    if not _close(context.get("achieved_r0"), settings.r0_values[r0_index], atol=1e-10, rtol=1e-10):
        errors.append("achieved R0 does not match the configured target")
    result = payload.get("result")
    if not isinstance(result, dict) or result.get("objective") != objective:
        return errors + ["cell result objective is invalid"], warnings
    policies = {}
    for policy_name in POLICIES:
        policy = result.get(policy_name)
        if not isinstance(policy, dict):
            errors.append(f"result.{policy_name} is missing")
            continue
        policies[policy_name] = _validate_policy(policy, policy_name, objective, context, settings, errors, strict_evaluator=strict_evaluator)
    expected_qc_warnings: list[str] = []
    if len(policies) == 2:
        second_policy = result["second_opt"]
        first_policy = result["matched_total_first_opt"]
        if not second_policy.get("search_agreement"):
            expected_qc_warnings.append("second_opt_search_disagreement")
        if not first_policy.get("search_agreement"):
            expected_qc_warnings.append("matched_first_opt_search_disagreement")
        if second_policy.get("errors") and all(error is not None for error in second_policy["errors"]):
            expected_qc_warnings.append("second_opt_all_runs_reported_errors")
        if first_policy.get("errors") and all(error is not None for error in first_policy["errors"]):
            expected_qc_warnings.append("matched_first_opt_all_runs_reported_errors")
        second_total = policies["second_opt"][1]
        first_total = policies["matched_total_first_opt"][1]
        if second_total is not None and first_total is not None and not _close(second_total, first_total, atol=1e-8):
            errors.append("the two policies do not share one screening total")
        residual = result["matched_total_first_opt"].get("resource_residual")
        if not _close(residual, 0.0, atol=1e-8):
            errors.append("matched-total first-opt has an excessive resource residual")
            expected_qc_warnings.append("matched_total_residual")
        tolerance = settings.search.normalized_agreement_tolerance(objective, float(np.sum(context["population_counts"])))
        second_eval = result["second_opt"]["evaluation"]["phases"]
        first_eval = result["matched_total_first_opt"]["evaluation"]["phases"]
        if float(second_eval["second"]["normalized_totals"][objective]) > float(first_eval["second"]["normalized_totals"][objective]) + tolerance:
            errors.append("second-opt is dominated by matched-total first-opt for second-final")
            expected_qc_warnings.append("second_opt_dominated_by_matched_first_opt")
        if float(first_eval["first"]["normalized_totals"][objective]) > float(second_eval["first"]["normalized_totals"][objective]) + tolerance:
            errors.append("matched-total first-opt is dominated by second-opt for first-final")
            expected_qc_warnings.append("matched_first_opt_dominated_by_second_opt")
    qc = result.get("qc", {})
    qc_warnings = qc.get("warnings")
    if not isinstance(qc_warnings, list) or qc.get("passed") is not (not qc_warnings):
        errors.append("cell QC summary is internally inconsistent")
    elif qc_warnings != expected_qc_warnings:
        errors.append("cell QC warnings do not match the numerical diagnostics")
    elif qc_warnings:
        warnings.extend(f"{objective}/r0_index={r0_index}: {warning}" for warning in qc_warnings)
    return errors, warnings


def _csv_rows(path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def _csv_value_matches(actual: str, expected: Any) -> bool:
    return actual == ("" if expected is None else str(expected))


def _validate_csv(path, expected_rows: list[dict[str, Any]], label: str, errors: list[str]) -> dict[str, Any] | None:
    if not path.is_file():
        errors.append(f"{label} aggregate is missing")
        return None
    actual_rows = _csv_rows(path)
    if len(actual_rows) != len(expected_rows):
        errors.append(f"{label} row count is {len(actual_rows)}, expected {len(expected_rows)}")
    elif expected_rows:
        expected_fields = list(expected_rows[0])
        if list(actual_rows[0]) != expected_fields:
            errors.append(f"{label} column contract is inconsistent")
        else:
            for row_index, (actual, expected) in enumerate(zip(actual_rows, expected_rows, strict=True)):
                bad = [name for name, value in expected.items() if not _csv_value_matches(actual.get(name, ""), value)]
                if bad:
                    errors.append(f"{label} row {row_index} differs in columns: {', '.join(bad[:6])}")
                    break
    return {"path": path.relative_to(PROJECT_ROOT).as_posix(), "rows": len(actual_rows), "sha256": sha256_file(path)}


def validate_output(config_path=DEFAULT_CONFIG_PATH) -> dict[str, Any]:
    from .model import PolicyEvaluator, build_experiment_context

    settings = load_settings(config_path)
    config_digest = sha256_file(settings.config_path)
    source_digest = code_sha256(settings.config_path)
    errors: list[str] = []
    warnings: list[str] = []
    cells: list[dict[str, Any]] = []
    contexts: dict[int, tuple[Any, Any]] = {}
    for objective in settings.objectives:
        for r0_index, r0 in enumerate(settings.r0_values):
            path = cell_path(settings.output_root, objective, r0)
            if not path.is_file():
                errors.append(f"missing cell: {path.relative_to(PROJECT_ROOT).as_posix()}")
                continue
            try:
                with path.open("r", encoding="utf-8") as stream:
                    payload = json.load(stream)
                if r0_index not in contexts:
                    context = build_experiment_context(settings, r0)
                    contexts[r0_index] = (context, PolicyEvaluator(context, settings))
                context, evaluator = contexts[r0_index]
                cell_errors, cell_warnings = validate_cell(payload, settings, objective, r0_index, config_digest, source_digest, expected_context=context, strict_evaluator=evaluator)
                errors.extend(f"{objective}/r0_index={r0_index}: {error}" for error in cell_errors)
                warnings.extend(cell_warnings)
                if not cell_errors:
                    cells.append(payload)
            except Exception as exception:
                errors.append(f"{objective}/r0_index={r0_index}: {type(exception).__name__}: {exception}")

    objective_order = {name: index for index, name in enumerate(settings.objectives)}
    ordered = sorted(cells, key=lambda cell: (objective_order[cell["identity"]["objective"]], cell["identity"]["r0_index"]))
    summary = _validate_csv(settings.output_root / settings.summary_filename, [_summary_row(cell) for cell in ordered], "summary", errors)
    age = _validate_csv(settings.output_root / settings.age_distribution_filename, [row for cell in ordered for row in _age_rows(cell)], "age_distributions", errors)

    metadata_path = settings.output_root / settings.metadata_filename
    metadata = {}
    if not metadata_path.is_file():
        errors.append("run metadata is missing")
    else:
        try:
            metadata = json.loads(metadata_path.read_text(encoding="utf-8"))
        except (OSError, ValueError) as exception:
            errors.append(f"run metadata is unreadable: {exception}")
    if metadata:
        if metadata.get("config_sha256") != config_digest or metadata.get("code_sha256") != source_digest:
            errors.append("run metadata provenance does not match current code and configuration")
        expected_metadata_status = "complete_with_warnings" if warnings else "complete"
        if metadata.get("status") != expected_metadata_status:
            errors.append("run metadata status is inconsistent with validated cell diagnostics")
        if metadata.get("compatible_cell_count") != len(cells) or metadata.get("expected_cell_count") != settings.expected_cell_count:
            errors.append("run metadata cell counts are inconsistent")
        if metadata.get("policy_optimization_count") != 2 * len(cells):
            errors.append("run metadata policy optimization count is inconsistent")
        if metadata.get("qc_passed_count") != sum(int(cell.get("result", {}).get("qc", {}).get("passed", False)) for cell in cells):
            errors.append("run metadata QC count is inconsistent")
        for name, receipt in (("summary", summary), ("age_distributions", age)):
            if receipt is not None and metadata.get("artifacts", {}).get(name, {}).get("sha256") != receipt["sha256"]:
                errors.append(f"{name} hash does not match run metadata")
        recorded_inputs = {item.get("name"): item for item in metadata.get("inputs", []) if isinstance(item, dict)}
        for name, path in settings.input_paths.items():
            if not path.is_file():
                errors.append(f"required input is missing: {path.relative_to(PROJECT_ROOT).as_posix()}")
            elif recorded_inputs.get(name, {}).get("sha256") != sha256_file(path):
                errors.append(f"input hash is inconsistent: {name}")

    status = "invalid" if errors else "valid_with_warnings" if warnings else "valid"
    return {
        "schema_version": "1.0",
        "status": status,
        "validated_at_utc": datetime.now(timezone.utc).isoformat(),
        "config_sha256": config_digest,
        "code_sha256": source_digest,
        "cell_count": len(cells),
        "expected_cell_count": settings.expected_cell_count,
        "policy_optimization_count": 2 * len(cells),
        "error_count": len(errors),
        "warning_count": len(warnings),
        "errors": errors,
        "warnings": warnings,
        "artifacts": {
            "summary": summary,
            "age_distributions": age,
            "run_metadata": metadata_path.relative_to(PROJECT_ROOT).as_posix(),
        },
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
