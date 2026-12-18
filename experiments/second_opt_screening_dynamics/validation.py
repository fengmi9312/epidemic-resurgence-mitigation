"""Hard validation for fixed-total screening second-opt artifacts."""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import csv
from datetime import datetime, timezone
import gzip
import json
import os
from pathlib import Path
from typing import Any, Iterable

for _thread_variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_thread_variable] = "1"

import numpy as np

from experiments.first_opt_dynamics.io import sha256_file, write_json_atomic
from experiments.free_screening_dynamics.model import PolicyEvaluator, build_experiment_context
from src.optimizers import fixed_total_screening_starts

from .aggregate import AGE_FIELDS, STAGE, _age_rows, _input_manifest, _shard_manifest, _summary_fieldnames, _summary_rows, _validation_record
from .configuration import DEFAULT_CONFIG_PATH, OBJECTIVES, PROJECT_ROOT, code_sha256, load_settings, runtime_versions
from .storage import all_coordinates, cell_identity, load_stage_cells, stage_shard_manifest


_SETTINGS = None
_CONFIG_SHA256 = ""
_CODE_SHA256 = ""


def _initialize(config_path: str, config_digest: str, source_digest: str) -> None:
    global _SETTINGS, _CONFIG_SHA256, _CODE_SHA256
    _SETTINGS = load_settings(config_path)
    _CONFIG_SHA256 = config_digest
    _CODE_SHA256 = source_digest


def _numeric_close(left, right, *, atol: float = 2e-9) -> bool:
    try:
        left_array = np.asarray(left, dtype=float)
        right_array = np.asarray(right, dtype=float)
    except (TypeError, ValueError):
        return False
    return (
        left_array.shape == right_array.shape
        and bool(np.all(np.isfinite(left_array)))
        and bool(np.all(np.isfinite(right_array)))
        and bool(np.allclose(left_array, right_array, rtol=2e-10, atol=atol))
    )


def _finite_vector(value, shape: tuple[int, ...]) -> np.ndarray | None:
    try:
        array = np.asarray(value, dtype=float)
    except (TypeError, ValueError):
        return None
    return array if array.shape == shape and bool(np.all(np.isfinite(array))) else None


def _finite_float(value, *, nonnegative: bool = False) -> float | None:
    if isinstance(value, bool):
        return None
    try:
        result = float(value)
    except (TypeError, ValueError):
        return None
    if not np.isfinite(result) or (nonnegative and result < 0.0):
        return None
    return result


def _compare_terminal(saved: Any, recalculated: dict[str, Any], label: str, errors: list[str]) -> None:
    expected_fields = {
        "cumulative_infection_fraction_by_age",
        "cumulative_infections_by_age",
        "expected_deaths_by_age",
        "expected_yll_by_age",
        "normalized_totals",
        "absolute_totals",
    }
    if not isinstance(saved, dict):
        errors.append(f"{label} must be a JSON object")
        return
    if set(saved) != expected_fields:
        errors.append(f"{label} has an incompatible schema")
    for key in (
        "cumulative_infection_fraction_by_age",
        "cumulative_infections_by_age",
        "expected_deaths_by_age",
        "expected_yll_by_age",
    ):
        if key not in saved or not _numeric_close(saved[key], recalculated[key]):
            errors.append(f"{label}.{key} does not match strict PolicyEvaluator replay")
    for scale in ("normalized_totals", "absolute_totals"):
        if not isinstance(saved.get(scale), dict) or set(saved[scale]) != set(OBJECTIVES):
            errors.append(f"{label}.{scale} has an invalid objective set")
            continue
        for objective in OBJECTIVES:
            if not _numeric_close(saved[scale].get(objective), recalculated[scale][objective]):
                errors.append(f"{label}.{scale}.{objective} does not match strict PolicyEvaluator replay")


def _validate_identity(cell: dict[str, Any], objective: str, r0_index: int, total_index: int, errors: list[str]) -> None:
    expected = cell_identity(_SETTINGS, objective, r0_index, total_index)
    if cell.get("schema_version") != "1.0" or cell.get("stage") != STAGE or cell.get("status") != "complete":
        errors.append("cell schema, stage, or status is incompatible")
    if cell.get("identity") != expected:
        errors.append("cell identity is incompatible")
    if cell.get("provenance") != {"config_sha256": _CONFIG_SHA256, "code_sha256": _CODE_SHA256}:
        errors.append("cell provenance is incompatible")
    if not isinstance(cell.get("completed_at_utc"), str) or not cell["completed_at_utc"].strip():
        errors.append("cell completion timestamp is missing")
    if _finite_float(cell.get("elapsed_seconds"), nonnegative=True) is None:
        errors.append("cell elapsed_seconds is invalid")


def _validate_context(saved: Any, context, errors: list[str]) -> None:
    if not isinstance(saved, dict):
        errors.append("context must be a JSON object")
        return
    exact = {
        "region_name": context.mixing.region_name,
        "age_labels": list(context.mixing.age_labels),
        "contact_variant": context.mixing.contact_variant,
        "screening_group_labels": list(context.screening_group_labels),
        "model_age_to_screening_group": context.model_age_to_screening_group.tolist(),
    }
    numeric = {
        "population_counts": context.population_counts,
        "population_weights": context.population_weights,
        "ifr": context.ifr,
        "expected_yll_per_infection_years": context.yll_per_infection,
        "screening_resource_weights": context.screening_resource_weights,
        "screening_weibull_shape": context.screening_weibull_shape,
        "screening_weibull_scale_days": context.screening_weibull_scale_days,
        "target_r0": context.target_r0,
        "achieved_r0": context.achieved_r0,
        "reference_r0_at_k1": context.reference_r0_at_k1,
        "transmission_scale": context.transmission_scale,
    }
    if set(saved) != {*exact, *numeric}:
        errors.append("context has an incompatible schema")
    for name, value in exact.items():
        if saved.get(name) != value:
            errors.append(f"context.{name} is incompatible")
    for name, value in numeric.items():
        if name not in saved or not _numeric_close(saved[name], value, atol=1e-10):
            errors.append(f"context.{name} is incompatible")
    counts = _finite_vector(saved.get("population_counts"), (8,))
    population_weights = _finite_vector(saved.get("population_weights"), (8,))
    screening_resource_weights = _finite_vector(saved.get("screening_resource_weights"), (4,))
    if counts is None or np.any(counts <= 0.0):
        errors.append("context population counts are invalid")
    if population_weights is None or np.any(population_weights < 0.0) or not _numeric_close(population_weights.sum(), 1.0, atol=1e-12):
        errors.append("context population weights are invalid")
    if screening_resource_weights is None or np.any(screening_resource_weights <= 0.0) or not _numeric_close(screening_resource_weights.sum(), 1.0, atol=1e-10):
        errors.append("context screening resource weights are invalid")


def _search_agreement(run_best_scores: Any, tolerance: float, selected_score: float) -> tuple[bool, float] | None:
    if not isinstance(run_best_scores, list):
        return None
    finite: list[float] = []
    for value in run_best_scores:
        if value is None:
            continue
        score = _finite_float(value)
        if score is None:
            return None
        finite.append(score)
    if not finite:
        return None
    recorded_best = min(finite)
    if not _numeric_close(recorded_best, selected_score):
        return False, recorded_best
    return sum(score <= selected_score + tolerance for score in finite) >= 2, recorded_best


def _validate_cell(cell: dict[str, Any], context, evaluator: PolicyEvaluator, objective: str, r0_index: int, total_index: int) -> tuple[list[str], list[str]]:
    errors: list[str] = []
    warnings: list[str] = []
    if not isinstance(cell, dict):
        return ["cell must be a JSON object"], warnings
    _validate_identity(cell, objective, r0_index, total_index, errors)
    _validate_context(cell.get("context"), context, errors)

    result = cell.get("second_opt")
    if not isinstance(result, dict):
        errors.append("second_opt must be a JSON object")
        return errors, warnings
    if result.get("success") is not True:
        errors.append("second_opt is not successful")
    agreement = result.get("search_agreement")
    if not isinstance(agreement, bool):
        errors.append("second_opt search_agreement must be Boolean")
    expected_status = "validated_consensus" if agreement is True else "validated_unresolved_consensus"
    if result.get("status") != expected_status:
        errors.append("second_opt status is inconsistent with search agreement")
    if result.get("optimized_objective") != objective or result.get("optimized_phase") != "second_after_screening_withdrawal":
        errors.append("second_opt optimization identity is invalid")

    screening = _finite_vector(result.get("screening_rates"), (4,))
    target = _SETTINGS.screening_totals[total_index]
    selected_total: float | None = None
    strict_payload: dict[str, Any] | None = None
    strict_objective: float | None = None
    if screening is None or np.any((screening < 0.0) | (screening > 1.0)):
        errors.append("second_opt.screening_rates is not a finite [0, 1]^4 vector")
    else:
        selected_total = float(context.screening_resource_weights @ screening)
        if (
            not _numeric_close(selected_total, target, atol=1e-8)
            or not _numeric_close(result.get("screening_total"), selected_total, atol=1e-9)
            or not _numeric_close(result.get("target_screening_total"), target, atol=1e-12)
            or not _numeric_close(result.get("resource_residual"), selected_total - target, atol=1e-9)
        ):
            errors.append("second_opt screening total is infeasible or inconsistent")
        try:
            strict_evaluation = evaluator.evaluate(screening, strict=True)
            strict_payload = strict_evaluation.as_dict(context)
        except Exception as exception:
            errors.append(f"strict PolicyEvaluator replay failed: {type(exception).__name__}: {exception}")
        else:
            phases = result.get("phases")
            if not isinstance(phases, dict) or set(phases) != {"first", "second"}:
                errors.append("second_opt phases have an incompatible schema")
                phases = {} if not isinstance(phases, dict) else phases
            for phase in ("first", "second"):
                _compare_terminal(phases.get(phase), strict_payload["phases"][phase], f"second_opt.{phase}", errors)
            strict_objective = float(strict_evaluation.normalized_totals[objective][1])
            if not _numeric_close(result.get("normalized_objective"), strict_objective):
                errors.append("second_opt normalized objective does not match strict second-final replay")
            if not _numeric_close(result.get("absolute_objective"), context.total_population * strict_objective):
                errors.append("second_opt absolute objective does not match strict second-final replay")

    absolute_tolerance = _SETTINGS.search.agreement_absolute_tolerances[objective]
    normalized_tolerance = _SETTINGS.search.normalized_agreement_tolerance(objective, context.total_population)
    if not _numeric_close(result.get("agreement_absolute_tolerance"), absolute_tolerance, atol=1e-15):
        errors.append("second_opt absolute agreement tolerance is inconsistent")
    if not _numeric_close(result.get("agreement_normalized_tolerance"), normalized_tolerance, atol=1e-18):
        errors.append("second_opt normalized agreement tolerance is inconsistent")

    endpoint = total_index in {0, len(_SETTINGS.screening_totals) - 1}
    expected_method = "singleton_direct_evaluation" if endpoint else "feasible_multistart_slsqp"
    if result.get("method") != expected_method:
        errors.append("second_opt method is incompatible with this screening-total coordinate")
    if endpoint:
        expected_start_count = 1
    else:
        try:
            expected_start_count = len(fixed_total_screening_starts(context.screening_resource_weights, target, max_starts=_SETTINGS.search.fixed_slsqp_start_count))
        except Exception as exception:
            expected_start_count = None
            errors.append(f"unable to reconstruct fixed-total start pool: {type(exception).__name__}: {exception}")
    start_count = result.get("start_count")
    if isinstance(start_count, bool) or not isinstance(start_count, int) or start_count != expected_start_count:
        errors.append("second_opt start_count is inconsistent with the deterministic feasible pool")
    scores = result.get("run_best_scores")
    run_errors = result.get("errors")
    if not isinstance(scores, list) or len(scores) != start_count:
        errors.append("second_opt run_best_scores has an invalid length")
    if not isinstance(run_errors, list) or len(run_errors) != start_count or any(value is not None and not isinstance(value, str) for value in run_errors):
        errors.append("second_opt errors has an invalid schema or length")
    if strict_objective is not None and isinstance(scores, list):
        if endpoint:
            expected_agreement = len(scores) == 1 and _numeric_close(scores[0], strict_objective)
        else:
            repeated = _search_agreement(scores, normalized_tolerance, strict_objective)
            expected_agreement = None if repeated is None else repeated[0]
            if repeated is not None and not _numeric_close(repeated[1], strict_objective):
                errors.append("second_opt selected policy is not the best recorded strict result")
        if expected_agreement is None or agreement is not expected_agreement:
            errors.append("second_opt search agreement is inconsistent with recorded runs")
    if _finite_float(result.get("elapsed_seconds"), nonnegative=True) is None:
        errors.append("second_opt elapsed_seconds is invalid")

    expected_qc_warnings = []
    if result.get("success") is not True:
        expected_qc_warnings.append("second_opt_unsuccessful")
    if agreement is not True:
        expected_qc_warnings.append("second_opt_search_disagreement")
    if isinstance(run_errors, list) and run_errors and all(error is not None for error in run_errors):
        expected_qc_warnings.append("second_opt_all_runs_reported_errors")
    expected_qc = {"passed": not expected_qc_warnings, "warnings": expected_qc_warnings}
    if cell.get("qc") != expected_qc:
        errors.append("cell QC payload is inconsistent")
    if agreement is False:
        warnings.append("second_opt_search_disagreement")
    if "second_opt_all_runs_reported_errors" in expected_qc_warnings:
        warnings.append("second_opt_all_runs_reported_errors")
    return errors, warnings


def _validate_group(task) -> dict[str, list[str]]:
    objective, r0_index, entries = task
    errors: list[str] = []
    warnings: list[str] = []
    try:
        context = build_experiment_context(_SETTINGS, _SETTINGS.r0_values[r0_index])
        evaluator = PolicyEvaluator(context, _SETTINGS)
    except Exception as exception:
        return {
            "errors": [f"{objective}/r0_{r0_index:03d}: context construction failed: {type(exception).__name__}: {exception}"],
            "warnings": [],
        }
    for total_index, cell in entries:
        prefix = f"{objective}/r0_{r0_index:03d}/total_{total_index:03d}"
        try:
            cell_errors, cell_warnings = _validate_cell(cell, context, evaluator, objective, r0_index, total_index)
        except Exception as exception:
            cell_errors = [f"validator failed safely: {type(exception).__name__}: {exception}"]
            cell_warnings = []
        errors.extend(f"{prefix}: {message}" for message in cell_errors)
        warnings.extend(f"{prefix}: {message}" for message in cell_warnings)
    return {"errors": errors, "warnings": warnings}


def _stage_record_path(settings) -> Path:
    return settings.output_root / f"{STAGE}_validation.json"


def validate_stage(config_path: str | Path, stage: str, workers: int) -> dict[str, Any]:
    if stage != STAGE:
        raise ValueError(f"stage must be {STAGE}")
    if isinstance(workers, bool) or not isinstance(workers, int) or workers < 1:
        raise ValueError("workers must be a positive integer")
    settings = load_settings(config_path)
    config_digest = sha256_file(settings.config_path)
    source_digest = code_sha256(settings.config_path)
    errors: list[str] = []
    warnings: list[str] = []
    try:
        initial_shards = stage_shard_manifest(settings, STAGE)
    except Exception as exception:
        initial_shards = {}
        errors.append(f"unable to inventory second-opt shards: {type(exception).__name__}: {exception}")
    try:
        cells = load_stage_cells(settings, STAGE, config_digest, source_digest)
    except Exception as exception:
        cells = {}
        errors.append(f"shard loading failed: {type(exception).__name__}: {exception}")
    expected = set(all_coordinates(settings))
    if set(cells) != expected:
        errors.append(f"second-opt coordinate coverage is {len(cells)}/{len(expected)}")

    if not errors:
        groups = []
        for objective in settings.objectives:
            for r0_index in range(len(settings.r0_values)):
                entries = [(total_index, cells[(objective, r0_index, total_index)]) for total_index in range(len(settings.screening_totals))]
                groups.append((objective, r0_index, entries))
        initializer = (str(settings.config_path), config_digest, source_digest)
        if workers == 1:
            _initialize(*initializer)
            results: Iterable[dict[str, list[str]]] = map(_validate_group, groups)
            for result in results:
                errors.extend(result["errors"])
                warnings.extend(result["warnings"])
        else:
            with ProcessPoolExecutor(max_workers=min(workers, len(groups)), initializer=_initialize, initargs=initializer) as pool:
                futures = [pool.submit(_validate_group, group) for group in groups]
                for future in as_completed(futures):
                    try:
                        result = future.result()
                        errors.extend(result["errors"])
                        warnings.extend(result["warnings"])
                    except Exception as exception:
                        errors.append(f"validation worker failed: {type(exception).__name__}: {exception}")
    try:
        final_shards = stage_shard_manifest(settings, STAGE)
    except Exception as exception:
        final_shards = {}
        errors.append(f"unable to finalize second-opt shard inventory: {type(exception).__name__}: {exception}")
    if final_shards != initial_shards:
        errors.append("second-opt shards changed while validation was running")
    record = {
        "schema_version": "1.0",
        "study": settings.name,
        "version": settings.version,
        "stage": STAGE,
        "status": "invalid" if errors else ("valid_with_warnings" if warnings else "valid"),
        "expected_cell_count": settings.expected_cell_count,
        "validated_cell_count": len(cells),
        "error_count": len(errors),
        "warning_count": len(warnings),
        "errors": errors,
        "warnings": warnings,
        "config_sha256": config_digest,
        "code_sha256": source_digest,
        "runtime_versions": runtime_versions(),
        "inputs": _input_manifest(settings),
        "shards": final_shards,
        "validated_at_utc": datetime.now(timezone.utc).isoformat(),
    }
    write_json_atomic(_stage_record_path(settings), record)
    return record


def _csv_value(value: Any) -> str:
    return "" if value is None else str(value)


def _compare_csv(path: Path, expected_header: tuple[str, ...], expected_rows: Iterable[dict[str, Any]]) -> tuple[int, list[str]]:
    errors: list[str] = []
    mismatch_count = 0
    count = 0
    expected_iterator = iter(expected_rows)
    try:
        with gzip.open(path, "rt", encoding="utf-8", newline="") as stream:
            reader = csv.DictReader(stream)
            if tuple(reader.fieldnames or ()) != expected_header:
                errors.append(f"unexpected CSV header in {path.name}")
            for observed in reader:
                expected = next(expected_iterator, None)
                count += 1
                if expected is None:
                    mismatch_count += 1
                    if mismatch_count <= 20:
                        errors.append(f"unexpected extra row {count} in {path.name}")
                    continue
                expected_csv = {field: _csv_value(expected[field]) for field in expected_header}
                if observed != expected_csv:
                    mismatch_count += 1
                    if mismatch_count <= 20:
                        identity = tuple(observed.get(field) for field in ("objective", "r0_index", "total_index", "pathway", "phase", "age_index") if field in observed)
                        errors.append(f"aggregate content mismatch at row {count} in {path.name}: {identity}")
            missing = sum(1 for _ in expected_iterator)
            if missing:
                mismatch_count += missing
                errors.append(f"{path.name} is missing {missing} expected rows")
    except Exception as exception:
        errors.append(f"unable to compare {path.name}: {type(exception).__name__}: {exception}")
    if mismatch_count > 20:
        errors.append(f"{path.name} has {mismatch_count} rows whose content or presence is incorrect")
    return count, errors


def validate_aggregate(config_path: str | Path) -> dict[str, Any]:
    settings = load_settings(config_path)
    errors: list[str] = []
    warnings: list[str] = []
    metadata_path = settings.output_root / settings.metadata_filename
    try:
        metadata = json.loads(metadata_path.read_text(encoding="utf-8"))
        if not isinstance(metadata, dict):
            raise ValueError("run metadata must be a JSON object")
    except Exception as exception:
        metadata = {}
        errors.append(f"unable to read run metadata: {type(exception).__name__}: {exception}")
    config_digest = sha256_file(settings.config_path)
    source_digest = code_sha256(settings.config_path)
    try:
        cells = load_stage_cells(settings, STAGE, config_digest, source_digest)
    except Exception as exception:
        cells = {}
        errors.append(f"unable to load validated cells for aggregate comparison: {type(exception).__name__}: {exception}")
    expected_coordinates = set(all_coordinates(settings))
    if set(cells) != expected_coordinates:
        errors.append(f"aggregate source coordinate coverage is {len(cells)}/{len(expected_coordinates)}")

    warning_cell_count = sum(cell.get("qc", {}).get("passed") is not True for cell in cells.values())
    expected_status = "complete_with_warnings" if warning_cell_count else "complete"
    if metadata.get("schema_version") != "1.0" or metadata.get("study") != settings.name or metadata.get("version") != settings.version:
        errors.append("run metadata schema or study identity is incompatible")
    if metadata.get("status") != expected_status:
        errors.append("run metadata completion status is inconsistent with cell warnings")
    expected_screening = {
        "group_labels": list(settings.screening.group_labels),
        "model_age_to_screening_group": list(settings.screening.model_age_to_screening_group),
        "weibull_shape": settings.screening.weibull_shape,
        "weibull_scale_days": settings.screening.weibull_scale_days,
    }
    if metadata.get("region_code") != settings.region_code or metadata.get("objectives") != list(settings.objectives) or metadata.get("r0_values") != list(settings.r0_values) or metadata.get("screening_totals") != list(settings.screening_totals) or metadata.get("screening") != expected_screening:
        errors.append("run metadata scientific grid is incompatible")
    if metadata.get("expected_cell_count") != settings.expected_cell_count or metadata.get("second_opt_cell_count") != settings.expected_cell_count or metadata.get("second_opt_warning_cell_count") != warning_cell_count:
        errors.append("run metadata cell counts are incompatible")
    try:
        expected_cell_elapsed = sum(float(cell["elapsed_seconds"]) for cell in cells.values())
        expected_optimization_elapsed = sum(float(cell["second_opt"]["elapsed_seconds"]) for cell in cells.values())
    except (KeyError, TypeError, ValueError) as exception:
        expected_cell_elapsed = expected_optimization_elapsed = None
        errors.append(f"unable to reconstruct run timing totals: {type(exception).__name__}: {exception}")
    if expected_cell_elapsed is not None and (not _numeric_close(metadata.get("cell_elapsed_seconds_total"), expected_cell_elapsed) or not _numeric_close(metadata.get("optimization_elapsed_seconds_total"), expected_optimization_elapsed)):
        errors.append("run metadata cell timing totals are incompatible")
    if _finite_float(metadata.get("aggregation_elapsed_seconds"), nonnegative=True) is None or not isinstance(metadata.get("created_at_utc"), str) or not metadata["created_at_utc"].strip():
        errors.append("run metadata aggregation timing is invalid")
    if metadata.get("config_sha256") != config_digest or metadata.get("code_sha256") != source_digest or metadata.get("runtime_versions") != runtime_versions():
        errors.append("run metadata provenance is incompatible")
    try:
        if metadata.get("inputs") != _input_manifest(settings):
            errors.append("run metadata input manifest is stale or incompatible")
    except Exception as exception:
        errors.append(f"unable to verify input manifest: {type(exception).__name__}: {exception}")
    try:
        current_shards = _shard_manifest(settings)
        if metadata.get("cell_shards") != current_shards:
            errors.append("run metadata shard manifest is stale or incompatible")
    except Exception as exception:
        current_shards = {}
        errors.append(f"unable to verify aggregate shard manifest: {type(exception).__name__}: {exception}")

    stage_record = None
    validation_path = _stage_record_path(settings)
    try:
        stage_record = _validation_record(
            validation_path,
            {"valid", "valid_with_warnings"},
            settings,
            STAGE,
            config_digest,
            source_digest,
            stage_shard_manifest(settings, STAGE),
        )
        if stage_record.get("warning_count") != warning_cell_count:
            errors.append("second-opt validation warning count is inconsistent with cell QC")
        expected_gate = {
            "path": validation_path.relative_to(settings.output_root).as_posix(),
            "sha256": sha256_file(validation_path),
            "status": stage_record["status"],
        }
        if metadata.get("validation_gates") != {STAGE: expected_gate}:
            errors.append("run metadata validation-gate receipt is stale or incompatible")
        if warning_cell_count:
            warnings.append(f"{warning_cell_count} second-opt cells retain numerical search warnings")
    except Exception as exception:
        errors.append(f"unable to verify second-opt validation gate: {type(exception).__name__}: {exception}")

    summary_path = settings.output_root / settings.summary_filename
    age_path = settings.output_root / settings.age_distribution_filename
    if set(cells) == expected_coordinates:
        summary_count, summary_errors = _compare_csv(summary_path, _summary_fieldnames(), _summary_rows(settings, cells))
        age_count, age_errors = _compare_csv(age_path, AGE_FIELDS, _age_rows(settings, cells))
    else:
        summary_count = age_count = 0
        summary_errors = ["summary content cannot be validated without the complete source grid"]
        age_errors = ["age-distribution content cannot be validated without the complete source grid"]
    errors.extend(summary_errors)
    errors.extend(age_errors)
    expected_age_count = settings.expected_cell_count * 2 * 8
    if summary_count != settings.expected_cell_count:
        errors.append(f"summary row count is {summary_count}, expected {settings.expected_cell_count}")
    if age_count != expected_age_count:
        errors.append(f"age-distribution row count is {age_count}, expected {expected_age_count}")
    artifacts = metadata.get("artifacts")
    if not isinstance(artifacts, dict):
        artifacts = {}
        errors.append("run metadata artifact receipts are missing")
    for name, path, count in (("summary", summary_path, summary_count), ("age_distributions", age_path, age_count)):
        artifact = artifacts.get(name)
        if not isinstance(artifact, dict):
            errors.append(f"{name} artifact receipt is missing")
            continue
        if not path.is_file():
            errors.append(f"{name} aggregate is missing")
            continue
        expected_artifact = {
            "path": path.relative_to(PROJECT_ROOT).as_posix(),
            "rows": count,
            "bytes": path.stat().st_size,
            "sha256": sha256_file(path),
        }
        if artifact != expected_artifact:
            errors.append(f"{name} metadata checksum, size, row count, or path is invalid")

    record = {
        "schema_version": "1.0",
        "study": settings.name,
        "version": settings.version,
        "stage": "aggregate",
        "status": "invalid" if errors else ("valid_with_warnings" if warnings else "valid"),
        "error_count": len(errors),
        "warning_count": len(warnings),
        "errors": errors,
        "warnings": warnings,
        "summary_rows": summary_count,
        "age_distribution_rows": age_count,
        "config_sha256": config_digest,
        "code_sha256": source_digest,
        "runtime_versions": runtime_versions(),
        "validated_at_utc": datetime.now(timezone.utc).isoformat(),
    }
    write_json_atomic(settings.output_root / settings.validation_filename, record)
    return record


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", choices=(STAGE, "aggregate"), required=True)
    parser.add_argument("--config", default=str(DEFAULT_CONFIG_PATH))
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args(argv)
    if args.workers < 1:
        raise ValueError("workers must be positive")
    record = validate_aggregate(args.config) if args.stage == "aggregate" else validate_stage(args.config, args.stage, args.workers)
    print(f"stage={args.stage} status={record['status']} errors={record['error_count']} warnings={record['warning_count']}", flush=True)
    return 1 if record["error_count"] else 0


if __name__ == "__main__":
    raise SystemExit(main())


__all__ = ["main", "validate_aggregate", "validate_stage"]

