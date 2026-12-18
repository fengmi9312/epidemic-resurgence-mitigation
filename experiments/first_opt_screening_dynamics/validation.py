"""Hard validation for first-opt shards and their aggregate tables."""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import csv
from datetime import datetime, timezone
import gzip
import json
import os
from pathlib import Path
from typing import Any

for _thread_variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_thread_variable] = "1"

import numpy as np

from .aggregate import AGE_FIELDS, _shard_manifest, _summary_fieldnames, _validation_record
from .configuration import DEFAULT_CONFIG_PATH, code_sha256, load_settings, runtime_versions
from .io import sha256_file, write_json_atomic
from .model import build_experiment_context, reevaluate_buffer_strict, reevaluate_fixed_strict, reevaluate_vaccination_strict, reopened_rt_after_first
from .storage import all_coordinates, canonical_sha256, cell_identity, load_stage_cells, stage_shard_manifest


_SETTINGS = None
_STAGE = ""
_CONFIG_SHA256 = ""
_CODE_SHA256 = ""


def _initialize(config_path: str, stage: str, config_digest: str, source_digest: str) -> None:
    global _SETTINGS, _STAGE, _CONFIG_SHA256, _CODE_SHA256
    _SETTINGS = load_settings(config_path)
    _STAGE = stage
    _CONFIG_SHA256 = config_digest
    _CODE_SHA256 = source_digest


def _numeric_close(left, right, *, atol: float = 2e-9) -> bool:
    try:
        left_array = np.asarray(left, dtype=float)
        right_array = np.asarray(right, dtype=float)
    except (TypeError, ValueError):
        return False
    return left_array.shape == right_array.shape and bool(np.all(np.isfinite(left_array))) and bool(np.all(np.isfinite(right_array))) and bool(np.allclose(left_array, right_array, rtol=2e-10, atol=atol))


def _finite_vector(value, shape: tuple[int, ...]) -> np.ndarray | None:
    try:
        array = np.asarray(value, dtype=float)
    except (TypeError, ValueError):
        return None
    return array if array.shape == shape and bool(np.all(np.isfinite(array))) else None


def _finite_float(value) -> float | None:
    if isinstance(value, bool):
        return None
    try:
        result = float(value)
    except (TypeError, ValueError):
        return None
    return result if np.isfinite(result) else None


def _repeated_score_agreement(values, tolerance: float, *, reference_best: float | None = None) -> tuple[bool, float] | None:
    if not isinstance(values, list):
        return None
    finite = []
    for value in values:
        if value is None:
            continue
        score = _finite_float(value)
        if score is None:
            return None
        finite.append(score)
    if not finite:
        return None
    recorded_best = min(finite)
    best = recorded_best if reference_best is None else reference_best
    return sum(score <= best + tolerance for score in finite) >= 2, recorded_best


def _compare_terminal(saved: dict[str, Any], recalculated: dict[str, Any], label: str, errors: list[str]) -> None:
    if not isinstance(saved, dict):
        errors.append(f"{label} must be a JSON object")
        return
    for key in ("cumulative_infection_fraction_by_age", "cumulative_infections_by_age", "expected_deaths_by_age", "expected_yll_by_age"):
        if key not in saved or not _numeric_close(saved[key], recalculated[key]):
            errors.append(f"{label}.{key} does not match strict reevaluation")
    for scale in ("normalized_totals", "absolute_totals"):
        if set(saved.get(scale, {})) != set(recalculated[scale]):
            errors.append(f"{label}.{scale} has an invalid objective set")
            continue
        for objective, value in recalculated[scale].items():
            if not _numeric_close(saved[scale][objective], value):
                errors.append(f"{label}.{scale}.{objective} does not match strict reevaluation")


def _validate_identity(cell: dict[str, Any], objective: str, r0_index: int, total_index: int, errors: list[str]) -> None:
    expected = cell_identity(_SETTINGS, objective, r0_index, total_index)
    if cell.get("schema_version") != "1.0" or cell.get("identity") != expected:
        errors.append("cell schema or identity is incompatible")
    if cell.get("provenance") != {"config_sha256": _CONFIG_SHA256, "code_sha256": _CODE_SHA256}:
        errors.append("cell provenance is incompatible")


def _validate_context(saved: dict[str, Any], context, errors: list[str]) -> None:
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
    for name, value in exact.items():
        if saved.get(name) != value:
            errors.append(f"context.{name} is incompatible")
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
    for name, value in numeric.items():
        if name not in saved or not _numeric_close(saved[name], value, atol=1e-10):
            errors.append(f"context.{name} is incompatible")


def _validate_fixed_cell(cell: dict[str, Any], context, objective: str, r0_index: int, total_index: int) -> tuple[list[str], list[str]]:
    errors: list[str] = []
    warnings: list[str] = []
    _validate_identity(cell, objective, r0_index, total_index, errors)
    _validate_context(cell.get("context", {}), context, errors)
    result = cell.get("first_opt", {})
    if not isinstance(result, dict):
        errors.append("first_opt must be a JSON object")
        return errors, warnings
    if result.get("success") is not True or result.get("optimized_objective") != objective or result.get("optimized_phase") != "first":
        errors.append("first_opt success or objective contract is invalid")
    screening = _finite_vector(result.get("screening_rates"), (4,))
    target = _SETTINGS.screening_totals[total_index]
    if screening is None or np.any((screening < 0.0) | (screening > 1.0)):
        errors.append("first_opt.screening_rates is invalid")
        return errors, warnings
    selected_total = float(context.screening_resource_weights @ screening)
    if not _numeric_close(selected_total, target, atol=1e-8) or not _numeric_close(result.get("screening_total"), selected_total, atol=1e-9) or not _numeric_close(result.get("target_screening_total"), target, atol=1e-12) or not _numeric_close(result.get("resource_residual"), selected_total - target, atol=1e-9):
        errors.append("first_opt screening total is infeasible")
    try:
        recalculated = reevaluate_fixed_strict(context, _SETTINGS, screening)
    except Exception as exception:
        errors.append(f"strict fixed reevaluation failed: {type(exception).__name__}: {exception}")
        return errors, warnings
    for phase in ("first", "second"):
        _compare_terminal(result.get("phases", {}).get(phase, {}), recalculated["phases"][phase], f"first_opt.{phase}", errors)
    strict_objective = recalculated["phases"]["first"]["normalized_totals"][objective]
    if not _numeric_close(result.get("normalized_objective"), strict_objective) or not _numeric_close(result.get("absolute_objective"), context.total_population * strict_objective):
        errors.append("first_opt normalized objective is inconsistent")
    if result.get("method") == "singleton_direct_evaluation":
        expected_agreement = total_index in {0, len(_SETTINGS.screening_totals) - 1} and _numeric_close(result.get("run_best_scores"), [strict_objective])
    else:
        repeated = _repeated_score_agreement(result.get("run_best_scores"), _SETTINGS.search.normalized_agreement_tolerance(objective, context.total_population))
        expected_agreement = repeated is not None and repeated[0]
        if repeated is not None and not _numeric_close(repeated[1], strict_objective):
            errors.append("first_opt selected policy is not the best recorded repeated-search result")
    if result.get("search_agreement") is not expected_agreement:
        errors.append("first_opt search agreement is inconsistent with recorded runs")
    if result.get("search_agreement") is False:
        warnings.append("fixed_search_disagreement")
    expected_qc = {"passed": result.get("search_agreement") is True, "warnings": [] if result.get("search_agreement") is True else ["fixed_search_disagreement"]}
    if cell.get("qc") != expected_qc:
        errors.append("fixed QC payload is inconsistent")
    return errors, warnings


def _validate_vaccination(vaccination: Any, context, first_final) -> tuple[list[str], list[str]]:
    """Strictly validate either a minimum allocation or a certified infeasible bound."""
    errors: list[str] = []
    warnings: list[str] = []
    if not isinstance(vaccination, dict):
        return ["minimum_vaccination must be a JSON object"], warnings

    first = np.asarray(first_final, dtype=float)
    susceptible = np.asarray(context.initial_state.total, dtype=float) - first
    expected_upper = np.minimum(1.0, susceptible / _SETTINGS.vaccination.efficacy)
    coverage = _finite_vector(vaccination.get("coverage_equivalent_by_age"), context.population_counts.shape)
    strict_rt_after = None
    if coverage is None or np.any((coverage < 0.0) | (coverage > 1.0)):
        errors.append("minimum_vaccination.coverage_equivalent_by_age is invalid")
    else:
        if np.any(coverage > expected_upper + 1e-10) or not _numeric_close(vaccination.get("coverage_equivalent_upper_bounds"), expected_upper, atol=1e-10):
            errors.append("minimum_vaccination coverage equivalent exceeds its susceptible-targeted bound")
        try:
            recalculated = reevaluate_vaccination_strict(context, _SETTINGS, first_final, coverage)
        except Exception as exception:
            errors.append(f"strict vaccination reevaluation failed: {type(exception).__name__}: {exception}")
        else:
            strict_rt_after = _finite_float(recalculated["rt_after_vaccination"])
            for phase in ("first", "second"):
                _compare_terminal(vaccination.get("phases", {}).get(phase, {}), recalculated["phases"][phase], f"minimum_vaccination.{phase}", errors)
            if not _numeric_close(vaccination.get("rt_after_vaccination"), strict_rt_after, atol=1e-9):
                errors.append("minimum_vaccination Rt does not match strict reevaluation")
            protection = np.asarray(recalculated["effective_protection_by_age"], dtype=float)
            if not _numeric_close(vaccination.get("effective_protection_by_age"), protection, atol=1e-10):
                errors.append("minimum_vaccination effective protection is inconsistent")
            equivalent_dose_count_by_age = context.population_counts * coverage
            protected_by_age = context.population_counts * protection
            total_coverage = float(context.population_weights @ coverage)
            if not _numeric_close(vaccination.get("total_coverage_equivalent"), total_coverage, atol=1e-10) or not _numeric_close(vaccination.get("equivalent_dose_count_by_age"), equivalent_dose_count_by_age) or not _numeric_close(vaccination.get("total_equivalent_dose_count"), equivalent_dose_count_by_age.sum()) or not _numeric_close(vaccination.get("effective_protected_absolute_by_age"), protected_by_age):
                errors.append("minimum_vaccination amount fields are inconsistent")

    if vaccination.get("allocation_interpretation") != _SETTINGS.vaccination.allocation_interpretation:
        errors.append("minimum_vaccination allocation interpretation is inconsistent")
    rt_before = reopened_rt_after_first(context, first_final)
    if not _numeric_close(vaccination.get("efficacy"), _SETTINGS.vaccination.efficacy, atol=1e-12) or not _numeric_close(vaccination.get("rt_target"), _SETTINGS.vaccination.rt_target, atol=1e-12) or not _numeric_close(vaccination.get("rt_before_vaccination"), rt_before, atol=1e-9):
        errors.append("minimum_vaccination configured parameters or initial Rt are inconsistent")

    success = vaccination.get("success")
    status = vaccination.get("status")
    method = vaccination.get("method")
    target = _SETTINGS.vaccination.rt_target
    tolerance = _SETTINGS.vaccination.inequality_tolerance
    if success is True and status == "already_below_target" and method == "zero_direct_evaluation":
        if coverage is None or not _numeric_close(coverage, np.zeros_like(expected_upper), atol=1e-12) or rt_before > target + tolerance or vaccination.get("run_best_scores") != [] or vaccination.get("errors") != []:
            errors.append("minimum_vaccination zero-allocation certificate is invalid")
        expected_agreement = True
    elif success is True and status == "validated_minimum" and method == "feasible_multistart_slsqp":
        if strict_rt_after is None or strict_rt_after > target + tolerance:
            errors.append("minimum vaccination does not attain its Rt target")
        repeated = _repeated_score_agreement(vaccination.get("run_best_scores"), _SETTINGS.vaccination.agreement_total_coverage_tolerance)
        expected_agreement = None if repeated is None else repeated[0]
        if repeated is not None and coverage is not None and not _numeric_close(repeated[1], float(context.population_weights @ coverage), atol=1e-9):
            errors.append("minimum_vaccination selected allocation is not the best recorded repeated-search result")
    elif success is False and status == "infeasible_with_configured_efficacy" and method == "feasible_upper_bound_direct_evaluation":
        recorded_upper_rt = _finite_float(vaccination.get("rt_at_coverage_equivalent_upper_bounds"))
        if coverage is None or not _numeric_close(coverage, expected_upper, atol=1e-10) or strict_rt_after is None or strict_rt_after <= target + tolerance or recorded_upper_rt is None or not _numeric_close(recorded_upper_rt, strict_rt_after, atol=1e-9) or vaccination.get("run_best_scores") != [] or vaccination.get("errors") != []:
            errors.append("minimum_vaccination infeasibility certificate is invalid")
        expected_agreement = False
        warnings.append("vaccination_infeasible")
    else:
        errors.append("minimum_vaccination outcome contract is invalid")
        expected_agreement = None

    if not isinstance(vaccination.get("search_agreement"), bool) or expected_agreement is None or vaccination.get("search_agreement") is not expected_agreement:
        errors.append("minimum_vaccination search agreement flag is invalid")
    elif success is True and vaccination["search_agreement"] is False:
        warnings.append("vaccination_search_disagreement")
    return errors, warnings


def _validate_continuation_cell(cell: dict[str, Any], fixed: dict[str, Any], context, objective: str, r0_index: int, total_index: int) -> tuple[list[str], list[str]]:
    errors: list[str] = []
    warnings: list[str] = []
    _validate_identity(cell, objective, r0_index, total_index, errors)
    try:
        fixed_digest = canonical_sha256(fixed)
        first_final = fixed["first_opt"]["phases"]["first"]["cumulative_infection_fraction_by_age"]
    except Exception as exception:
        errors.append(f"fixed dependency is malformed: {type(exception).__name__}: {exception}")
        return errors, warnings
    if cell.get("fixed_cell_sha256") != fixed_digest:
        errors.append("continuation fixed-cell dependency digest is invalid")
    vaccination = cell.get("minimum_vaccination", {})
    vaccination_errors, vaccination_warnings = _validate_vaccination(vaccination, context, first_final)
    errors.extend(vaccination_errors)
    warnings.extend(vaccination_warnings)
    if not isinstance(vaccination, dict):
        vaccination = {}
    rt_before = reopened_rt_after_first(context, first_final)

    buffer = cell.get("buffer_screening", {})
    if not isinstance(buffer, dict):
        errors.append("buffer_screening must be a JSON object")
        buffer = {}
    screening = _finite_vector(buffer.get("screening_rates"), (4,))
    if screening is None or np.any((screening < 0.0) | (screening > 1.0)):
        errors.append("buffer_screening.screening_rates is invalid")
    else:
        try:
            recalculated = reevaluate_buffer_strict(context, _SETTINGS, first_final, screening)
        except Exception as exception:
            errors.append(f"strict buffer reevaluation failed: {type(exception).__name__}: {exception}")
        else:
            for phase in ("second", "third"):
                _compare_terminal(buffer.get("phases", {}).get(phase, {}), recalculated["phases"][phase], f"buffer_screening.{phase}", errors)
            if not _numeric_close(buffer.get("rt_after_buffer"), recalculated["rt_after_buffer"], atol=1e-9):
                errors.append("buffer_screening Rt does not match strict reevaluation")
            selected_total = float(context.screening_resource_weights @ screening)
            if not _numeric_close(buffer.get("screening_total"), selected_total, atol=1e-9):
                errors.append("buffer_screening total is inconsistent")
            selected_objective = recalculated["phases"]["third"]["normalized_totals"][objective]
            if not _numeric_close(buffer.get("normalized_objective"), selected_objective) or not _numeric_close(buffer.get("absolute_objective"), context.total_population * selected_objective):
                errors.append("buffer_screening objective fields are inconsistent")
            strict_best = _finite_float(buffer.get("strict_best_normalized_objective"))
            selected_gap = _finite_float(buffer.get("selected_primary_gap_normalized"))
            tie_tolerance = _SETTINGS.search.normalized_buffer_tie_tolerance(objective, context.total_population)
            if strict_best is None or selected_gap is None or not _numeric_close(selected_gap, selected_objective - strict_best) or selected_gap < -1e-12 or selected_gap > tie_tolerance + 1e-12 or not _numeric_close(buffer.get("strict_best_absolute_objective"), context.total_population * strict_best) or not _numeric_close(buffer.get("primary_tie_absolute_tolerance"), _SETTINGS.search.buffer_primary_tie_absolute_tolerances[objective]) or not _numeric_close(buffer.get("primary_tie_normalized_tolerance"), tie_tolerance):
                errors.append("buffer secondary selection exceeds or misstates the primary-objective tie tolerance")
    if buffer.get("success") is not True or buffer.get("source_objective") != objective or buffer.get("optimized_phase") != "third_after_buffer_withdrawal":
        errors.append("buffer screening result is unsuccessful")
    if not _numeric_close(buffer.get("rt_before_buffer"), rt_before, atol=1e-9) or not _numeric_close(buffer.get("rt_threshold_tolerance"), _SETTINGS.search.buffer_rt_threshold_tolerance, atol=1e-15):
        errors.append("buffer_screening initial Rt is inconsistent")
    if buffer.get("method") == "zero_direct_evaluation":
        expected_primary_agreement = True
        expected_secondary_agreement = True
        if screening is not None and (not _numeric_close(screening, np.zeros(4), atol=1e-12) or rt_before > 1.0 + _SETTINGS.search.buffer_rt_threshold_tolerance):
            errors.append("buffer zero shortcut is inconsistent with screening or Rt")
    else:
        primary_agreement = _repeated_score_agreement(buffer.get("run_best_scores"), _SETTINGS.search.normalized_agreement_tolerance(objective, context.total_population), reference_best=_finite_float(buffer.get("strict_best_normalized_objective")))
        secondary_scores = buffer.get("secondary_run_best_scores")
        secondary_agreement = (True, 0.0) if secondary_scores == [] else _repeated_score_agreement(secondary_scores, _SETTINGS.search.secondary_screening_total_tolerance)
        expected_primary_agreement = None if primary_agreement is None else primary_agreement[0]
        expected_secondary_agreement = None if secondary_agreement is None else secondary_agreement[0]
    if not isinstance(buffer.get("search_agreement"), bool) or expected_primary_agreement is None or buffer.get("search_agreement") is not expected_primary_agreement or buffer.get("primary_search_agreement") is not expected_primary_agreement:
        errors.append("buffer_screening primary search agreement is inconsistent with recorded runs")
    if not isinstance(buffer.get("secondary_selection_agreement"), bool) or expected_secondary_agreement is None or buffer.get("secondary_selection_agreement") is not expected_secondary_agreement or buffer.get("secondary_search_agreement") is not expected_secondary_agreement:
        errors.append("buffer_screening secondary selection agreement is inconsistent with recorded runs")
    expected_selection_agreement = bool(expected_primary_agreement and expected_secondary_agreement)
    if buffer.get("selection_agreement") is not expected_selection_agreement:
        errors.append("buffer_screening overall selection agreement is inconsistent")
    if buffer.get("search_agreement") is not True:
        warnings.append("buffer_search_disagreement")
    if buffer.get("secondary_selection_agreement") is not True:
        warnings.append("buffer_secondary_selection_disagreement")
    expected_warnings = []
    if vaccination.get("success") is not True:
        expected_warnings.append("vaccination_infeasible")
    elif vaccination.get("search_agreement") is False:
        expected_warnings.append("vaccination_search_disagreement")
    if buffer.get("search_agreement") is not True:
        expected_warnings.append("buffer_search_disagreement")
    if buffer.get("secondary_selection_agreement") is not True:
        expected_warnings.append("buffer_secondary_selection_disagreement")
    if cell.get("qc") != {"passed": not expected_warnings, "warnings": expected_warnings}:
        errors.append("continuation QC payload is inconsistent")
    return errors, warnings


def _validate_group(task) -> dict[str, Any]:
    objective, r0_index, pairs = task
    errors = []
    warnings = []
    try:
        context = build_experiment_context(_SETTINGS, _SETTINGS.r0_values[r0_index])
    except Exception as exception:
        return {"errors": [f"{objective}/r0_{r0_index:03d}: context construction failed: {type(exception).__name__}: {exception}"], "warnings": []}
    for total_index, fixed, continuation in pairs:
        prefix = f"{objective}/r0_{r0_index:03d}/total_{total_index:03d}"
        try:
            cell_errors, cell_warnings = _validate_fixed_cell(fixed, context, objective, r0_index, total_index) if _STAGE == "fixed" else _validate_continuation_cell(continuation, fixed, context, objective, r0_index, total_index)
        except Exception as exception:
            cell_errors = [f"validator failed safely: {type(exception).__name__}: {exception}"]
            cell_warnings = []
        errors.extend(f"{prefix}: {message}" for message in cell_errors)
        warnings.extend(f"{prefix}: {message}" for message in cell_warnings)
    return {"errors": errors, "warnings": warnings}


def _stage_record_path(settings, stage: str) -> Path:
    return settings.output_root / f"{stage}_validation.json"


def validate_stage(config_path: str | Path, stage: str, workers: int) -> dict[str, Any]:
    if stage not in {"fixed", "continuation"}:
        raise ValueError("stage must be fixed or continuation")
    if isinstance(workers, bool) or not isinstance(workers, int) or workers < 1:
        raise ValueError("workers must be a positive integer")
    settings = load_settings(config_path)
    config_digest = sha256_file(settings.config_path)
    source_digest = code_sha256(settings.config_path)
    errors: list[str] = []
    warnings: list[str] = []
    try:
        initial_stage_shards = stage_shard_manifest(settings, stage)
    except Exception as exception:
        initial_stage_shards = {}
        errors.append(f"unable to inventory {stage} shards: {type(exception).__name__}: {exception}")
    if stage == "continuation":
        try:
            _validation_record(
                _stage_record_path(settings, "fixed"),
                {"valid", "valid_with_warnings"},
                settings,
                "fixed",
                config_digest,
                source_digest,
                stage_shard_manifest(settings, "fixed"),
            )
        except Exception as exception:
            errors.append(f"fixed validation gate is unavailable or stale: {type(exception).__name__}: {exception}")
    try:
        fixed = load_stage_cells(settings, "fixed", config_digest, source_digest)
        continuation = load_stage_cells(settings, "continuation", config_digest, source_digest) if stage == "continuation" else {}
    except Exception as exception:
        fixed, continuation = {}, {}
        errors.append(f"shard loading failed: {type(exception).__name__}: {exception}")
    expected = set(all_coordinates(settings))
    if set(fixed) != expected:
        errors.append(f"fixed coordinate coverage is {len(fixed)}/{len(expected)}")
    if stage == "continuation" and set(continuation) != expected:
        errors.append(f"continuation coordinate coverage is {len(continuation)}/{len(expected)}")

    if not errors:
        groups = []
        for objective in settings.objectives:
            for r0_index in range(len(settings.r0_values)):
                pairs = [(total_index, fixed[(objective, r0_index, total_index)], continuation.get((objective, r0_index, total_index))) for total_index in range(len(settings.screening_totals))]
                groups.append((objective, r0_index, pairs))
        initializer = (str(settings.config_path), stage, config_digest, source_digest)
        if workers == 1:
            _initialize(*initializer)
            results = map(_validate_group, groups)
            for result in results:
                errors.extend(result["errors"])
                warnings.extend(result["warnings"])
        else:
            with ProcessPoolExecutor(max_workers=workers, initializer=_initialize, initargs=initializer) as pool:
                futures = [pool.submit(_validate_group, group) for group in groups]
                for future in as_completed(futures):
                    try:
                        result = future.result()
                        errors.extend(result["errors"])
                        warnings.extend(result["warnings"])
                    except Exception as exception:
                        errors.append(f"validation worker failed: {type(exception).__name__}: {exception}")
    try:
        final_stage_shards = stage_shard_manifest(settings, stage)
    except Exception as exception:
        final_stage_shards = {}
        errors.append(f"unable to finalize {stage} shard inventory: {type(exception).__name__}: {exception}")
    if final_stage_shards != initial_stage_shards:
        errors.append(f"{stage} shards changed while validation was running")
    record = {
        "schema_version": "1.0",
        "study": settings.name,
        "version": settings.version,
        "stage": stage,
        "status": "invalid" if errors else ("valid_with_warnings" if warnings else "valid"),
        "expected_cell_count": settings.expected_cell_count,
        "validated_cell_count": len(fixed if stage == "fixed" else continuation),
        "error_count": len(errors),
        "warning_count": len(warnings),
        "errors": errors,
        "warnings": warnings,
        "config_sha256": config_digest,
        "code_sha256": source_digest,
        "runtime_versions": runtime_versions(),
        "shards": final_stage_shards,
        "validated_at_utc": datetime.now(timezone.utc).isoformat(),
    }
    write_json_atomic(_stage_record_path(settings, stage), record)
    return record


def _csv_receipt(path: Path, expected_header: tuple[str, ...], expected_keys, key_fields: tuple[str, ...]) -> tuple[int, list[str]]:
    errors = []
    count = 0
    expected_iterator = iter(expected_keys)
    try:
        with gzip.open(path, "rt", encoding="utf-8", newline="") as stream:
            reader = csv.DictReader(stream)
            if tuple(reader.fieldnames or ()) != expected_header:
                errors.append(f"unexpected CSV header in {path.name}")
            for row in reader:
                expected = next(expected_iterator, None)
                observed = tuple(row.get(field) for field in key_fields)
                if expected is None or observed != expected:
                    if len(errors) < 20:
                        errors.append(f"unexpected row order or identity at row {count + 1} in {path.name}: {observed}")
                count += 1
    except Exception as exception:
        errors.append(f"unable to read {path.name}: {type(exception).__name__}: {exception}")
    return count, errors


def _summary_keys(settings):
    for objective, r0_index, total_index in all_coordinates(settings):
        yield objective, str(r0_index), str(total_index)


def _age_keys(settings):
    phases = (
        ("first_opt", "first"),
        ("first_opt", "second_after_withdrawal"),
        ("minimum_vaccination", "second_after_reopening"),
        ("buffer_screening", "second_under_buffer"),
        ("buffer_screening", "third_after_withdrawal"),
    )
    for objective, r0_index, total_index in all_coordinates(settings):
        for pathway, phase in phases:
            for age_index in range(8):
                yield objective, str(r0_index), str(total_index), pathway, phase, str(age_index)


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
    if metadata.get("config_sha256") != config_digest or metadata.get("code_sha256") != source_digest or metadata.get("runtime_versions") != runtime_versions():
        errors.append("run metadata provenance is incompatible")
    if metadata.get("study") != settings.name or metadata.get("version") != settings.version or metadata.get("status") not in {"complete", "complete_with_warnings"} or metadata.get("expected_cell_count") != settings.expected_cell_count or metadata.get("fixed_cell_count") != settings.expected_cell_count or metadata.get("continuation_cell_count") != settings.expected_cell_count:
        errors.append("run metadata cell count is incompatible")
    expected_screening = {
        "group_labels": list(settings.screening.group_labels),
        "model_age_to_screening_group": list(settings.screening.model_age_to_screening_group),
        "bounds": [list(bound) for bound in settings.screening.bounds],
        "weibull_shape": settings.screening.weibull_shape,
        "weibull_scale_days": settings.screening.weibull_scale_days,
    }
    if metadata.get("screening") != expected_screening:
        errors.append("run metadata screening contract is incompatible")
    try:
        current_shards = _shard_manifest(settings)
        if metadata.get("cell_shards") != current_shards:
            errors.append("run metadata shard manifest is stale or incompatible")
    except Exception as exception:
        errors.append(f"unable to verify aggregate shard manifest: {type(exception).__name__}: {exception}")
    summary_path = settings.output_root / settings.summary_filename
    age_path = settings.output_root / settings.age_distribution_filename
    summary_count, summary_errors = _csv_receipt(summary_path, _summary_fieldnames(), _summary_keys(settings), ("objective", "r0_index", "total_index"))
    age_count, age_errors = _csv_receipt(age_path, AGE_FIELDS, _age_keys(settings), ("objective", "r0_index", "total_index", "pathway", "phase", "age_index"))
    errors.extend(summary_errors)
    errors.extend(age_errors)
    expected_age_count = settings.expected_cell_count * 5 * 8
    if summary_count != settings.expected_cell_count:
        errors.append(f"summary row count is {summary_count}, expected {settings.expected_cell_count}")
    if age_count != expected_age_count:
        errors.append(f"age-distribution row count is {age_count}, expected {expected_age_count}")
    for name, path, count in (("summary", summary_path, summary_count), ("age_distributions", age_path, age_count)):
        artifacts = metadata.get("artifacts", {})
        artifact = artifacts.get(name, {}) if isinstance(artifacts, dict) else {}
        if not isinstance(artifact, dict):
            artifact = {}
        if path.is_file() and (artifact.get("sha256") != sha256_file(path) or artifact.get("rows") != count or artifact.get("bytes") != path.stat().st_size):
            errors.append(f"{name} metadata checksum, size, or row count is invalid")
    fixed_validation = settings.output_root / "fixed_validation.json"
    continuation_validation = settings.output_root / "continuation_validation.json"
    try:
        fixed_record = _validation_record(fixed_validation, {"valid", "valid_with_warnings"}, settings, "fixed", config_digest, source_digest, stage_shard_manifest(settings, "fixed"))
        continuation_record = _validation_record(continuation_validation, {"valid", "valid_with_warnings"}, settings, "continuation", config_digest, source_digest, stage_shard_manifest(settings, "continuation"))
        if fixed_record.get("warning_count", 0):
            warnings.append(f"{fixed_record['warning_count']} fixed cells retain numerical search warnings")
        if continuation_record.get("warning_count", 0):
            warnings.append(f"{continuation_record['warning_count']} continuation cells retain numerical search warnings")
    except Exception as exception:
        errors.append(f"unable to verify stage validation gates: {type(exception).__name__}: {exception}")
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
    parser.add_argument("--stage", choices=("fixed", "continuation", "aggregate"), required=True)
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
