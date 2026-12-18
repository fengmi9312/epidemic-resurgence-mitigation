"""Hard cell and aggregate validation for the terminal v6 screening-penalty sweep."""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import csv
from datetime import datetime, timezone
import gzip
import json
from pathlib import Path
from typing import Any, Iterable

import numpy as np

from experiments.free_screening_dynamics.model import PolicyEvaluator, build_experiment_context
from experiments.screening_penalty_case_study.optimization import FEASIBILITY_TOLERANCE, PENALTY_TIE_TOLERANCE, penalty_values
from experiments.screening_penalty_case_study.terminal_sweep import MAX_SAVED_CANDIDATES_PER_CELL
from .aggregate import (
    AGE_FIELDS,
    CELL_VALIDATION_FILENAME,
    PENALTY_FIELDS,
    SUMMARY_FIELDS,
    _gate,
    _write_json_atomic,
    age_rows,
    cell_manifest,
    final_state_arrays,
    load_cells,
    penalty_rows,
    summary_rows,
)
from .configuration import DEFAULT_CONFIG, PROJECT_ROOT, code_manifest, code_sha256, input_manifest, input_manifest_sha256, load_settings, runtime_versions, sha256_file


_WORKER_SETTINGS = None
_WORKER_CONFIG_SHA256 = None
_WORKER_CODE_SHA256 = None
_WORKER_INPUT_MANIFEST = None
_WORKER_CODE_MANIFEST = None
_WORKER_ENFORCE_RUNTIME = True
_WORKER_RUNTIME = None


def _finite_float(value: Any, *, minimum: float | None = None) -> float | None:
    if isinstance(value, bool):
        return None
    try:
        result = float(value)
    except (TypeError, ValueError):
        return None
    if not np.isfinite(result) or (minimum is not None and result < minimum):
        return None
    return result


def _close(left: Any, right: Any, *, atol: float = 1e-10, rtol: float = 1e-10) -> bool:
    try:
        return bool(np.allclose(np.asarray(left, dtype=float), np.asarray(right, dtype=float), atol=atol, rtol=rtol, equal_nan=True))
    except (TypeError, ValueError):
        return False


def _compare_nested(saved: Any, expected: Any, prefix: str, errors: list[str]) -> None:
    if isinstance(expected, dict):
        if not isinstance(saved, dict) or set(saved) != set(expected):
            errors.append(f"{prefix} has incompatible fields")
            return
        for name, value in expected.items():
            _compare_nested(saved[name], value, f"{prefix}.{name}", errors)
        return
    if isinstance(expected, (list, tuple, np.ndarray)):
        try:
            expected_numeric = np.asarray(expected, dtype=float)
            saved_numeric = np.asarray(saved, dtype=float)
        except (TypeError, ValueError):
            if not isinstance(saved, (list, tuple, np.ndarray)) or len(saved) != len(expected):
                errors.append(f"{prefix} differs from strict replay")
                return
            for index, value in enumerate(expected):
                _compare_nested(saved[index], value, f"{prefix}[{index}]", errors)
        else:
            if not np.allclose(saved_numeric, expected_numeric, atol=1e-8, rtol=1e-11, equal_nan=True):
                errors.append(f"{prefix} differs from strict replay")
        return
    if isinstance(expected, (float, int, np.floating, np.integer)) and not isinstance(expected, bool):
        if not _close(saved, expected, atol=1e-8, rtol=1e-11):
            errors.append(f"{prefix} differs from strict replay")
        return
    if saved != expected:
        errors.append(f"{prefix} differs from strict replay")


def _initialize_worker(config_path: str, config_digest: str, source_digest: str, manifest: dict, enforce_runtime: bool) -> None:
    global _WORKER_SETTINGS, _WORKER_CONFIG_SHA256, _WORKER_CODE_SHA256, _WORKER_INPUT_MANIFEST, _WORKER_CODE_MANIFEST, _WORKER_ENFORCE_RUNTIME, _WORKER_RUNTIME
    _WORKER_SETTINGS = load_settings(config_path)
    _WORKER_CONFIG_SHA256 = config_digest
    _WORKER_CODE_SHA256 = source_digest
    _WORKER_INPUT_MANIFEST = manifest
    _WORKER_CODE_MANIFEST = code_manifest(config_path)
    _WORKER_ENFORCE_RUNTIME = enforce_runtime
    _WORKER_RUNTIME = runtime_versions()


def _policy_identities(settings) -> set[tuple[str, str, float | None]]:
    return {
        *((objective, "baseline", None) for objective in settings.objectives),
        *((objective, penalty, cap) for objective in settings.objectives for penalty in settings.penalties for cap in settings.loss_caps),
    }


def _optional_penalty(value: Any) -> float | None | object:
    if value is None:
        return None
    parsed = _finite_float(value)
    return parsed if parsed is not None else _INVALID


_INVALID = object()


def _validate_result(cell: dict[str, Any], r0_index: int, errors: list[str], warnings: list[str]) -> None:
    settings = _WORKER_SETTINGS
    r0 = settings.r0_values[r0_index]
    result = cell.get("result")
    if not isinstance(result, dict):
        errors.append("result is not a JSON object")
        return
    expected_header = {
        "schema_version": "1.0",
        "r0": r0,
        "objectives": list(settings.objectives),
        "penalties": list(settings.penalties),
        "loss_caps": list(settings.loss_caps),
        "policy_count": settings.expected_policy_count_per_cell,
    }
    for name, expected in expected_header.items():
        observed = result.get(name)
        if name == "r0":
            if not _close(observed, expected, atol=1e-12, rtol=0):
                errors.append("result.r0 differs from its configured coordinate")
        elif observed != expected:
            errors.append(f"result.{name} is incompatible")
    if any(name in result for name in ("trajectories", "trajectory_files", "trajectory_index")):
        errors.append("terminal-only result unexpectedly contains trajectories")
    expected_candidate_contract = "all imported data are rate proposals only and are strictly rescored at this R0; no external scores or trajectories are consumed"
    if result.get("candidate_contract") != expected_candidate_contract or not isinstance(result.get("selection_diagnostics"), dict):
        errors.append("candidate or selection diagnostics are missing")
    expected_storage_contract = f"one deduplicated endpoint-only pool with at most {MAX_SAVED_CANDIDATES_PER_CELL} rates; raw optimizer records contain counts and SHA-256 digests instead of duplicate pools"
    if result.get("candidate_storage_contract") != expected_storage_contract:
        errors.append("candidate storage contract is incompatible")
    for field in ("raw_optimizations", "first_final_optimizations"):
        payload = result.get(field)
        if isinstance(payload, dict):
            keys = set(payload)
        elif isinstance(payload, list) and all(isinstance(row, dict) for row in payload):
            keys = {row.get("objective") for row in payload}
        else:
            keys = set()
        if keys != set(settings.objectives):
            errors.append(f"{field} does not cover all objectives")
        if isinstance(payload, dict):
            for objective, diagnostic in payload.items():
                count = diagnostic.get("shared_candidate_count") if isinstance(diagnostic, dict) else None
                digest = diagnostic.get("shared_candidate_sha256") if isinstance(diagnostic, dict) else None
                if isinstance(count, bool) or not isinstance(count, int) or count < 1 or not isinstance(digest, str) or len(digest) != 64:
                    errors.append(f"{field}.{objective} lacks bounded candidate count/hash diagnostics")
                if isinstance(diagnostic, dict) and "candidate_screening_rates" in diagnostic:
                    errors.append(f"{field}.{objective} duplicates the saved candidate pool")

    policies = result.get("policies")
    if not isinstance(policies, list) or len(policies) != settings.expected_policy_count_per_cell or any(not isinstance(row, dict) for row in policies):
        errors.append("policies do not contain the configured 63 records")
        return
    identities = {(row.get("objective"), row.get("kind"), row.get("loss_cap")) for row in policies}
    if identities != _policy_identities(settings) or len({row.get("policy_id") for row in policies}) != len(policies):
        errors.append("policy identities are incomplete or duplicated")
        return

    context = build_experiment_context(settings.base, r0)
    evaluator = PolicyEvaluator(context, settings.base)
    baselines = {row["objective"]: row for row in policies if row["kind"] == "baseline"}
    strict: dict[str, Any] = {}
    for policy in policies:
        label = str(policy["policy_id"])
        rates = np.asarray(policy.get("screening_rates"), dtype=float)
        if rates.shape != (4,) or not np.isfinite(rates).all() or np.any((rates < 0) | (rates > 1)):
            errors.append(f"{label}: screening rates are invalid")
            continue
        try:
            replay = evaluator.evaluate(rates, strict=True)
        except Exception as exception:
            errors.append(f"{label}: strict replay failed: {type(exception).__name__}: {exception}")
            continue
        strict[label] = replay
        _compare_nested(policy.get("evaluation"), replay.as_dict(context), f"{label}.evaluation", errors)
        if policy.get("feasible") is not True:
            errors.append(f"{label}: selected policy is not feasible")
        if policy["kind"] == "baseline":
            if not _close(policy.get("actual_relative_loss"), 0.0) or not _close(policy.get("constraint_residual"), 0.0):
                errors.append(f"{label}: baseline loss or residual is nonzero")
        else:
            baseline = baselines[policy["objective"]]
            baseline_value = float(baseline["evaluation"]["phases"]["second"]["normalized_totals"][policy["objective"]])
            score = replay.normalized_totals[policy["objective"]][1]
            loss = score / baseline_value - 1.0
            residual = loss - float(policy["loss_cap"])
            if not _close(policy.get("actual_relative_loss"), loss) or not _close(policy.get("constraint_residual"), residual):
                errors.append(f"{label}: loss or constraint residual differs from strict replay")
            if residual > FEASIBILITY_TOLERANCE:
                errors.append(f"{label}: strict replay violates its second-final loss cap")

    for policy in policies:
        label = str(policy["policy_id"])
        replay = strict.get(label)
        baseline_policy = baselines[policy["objective"]]
        baseline_replay = strict.get(str(baseline_policy["policy_id"]))
        if replay is None or baseline_replay is None:
            continue
        allocation_penalties = penalty_values(policy["screening_rates"], context.screening_resource_weights)
        expected_penalties = {
            **allocation_penalties,
            "first_final": replay.normalized_totals[policy["objective"]][0] / baseline_replay.normalized_totals[policy["objective"]][0],
        }
        saved_penalties = policy.get("penalties")
        if not isinstance(saved_penalties, dict) or set(saved_penalties) != set(settings.penalties):
            errors.append(f"{label}: penalty fields are incompatible")
            continue
        for name, expected in expected_penalties.items():
            saved = _optional_penalty(saved_penalties.get(name))
            if saved is _INVALID or (expected is None) != (saved is None) or (expected is not None and not _close(saved, expected)):
                errors.append(f"{label}: {name} penalty differs from its definition")
        saved_improvements = policy.get("penalty_improvements")
        if not isinstance(saved_improvements, dict) or set(saved_improvements) != set(settings.penalties):
            errors.append(f"{label}: penalty improvement fields are incompatible")
        else:
            baseline_penalties = baseline_policy["penalties"]
            for name in settings.penalties:
                reference, value = baseline_penalties[name], saved_penalties[name]
                reduction = None if reference is None or value is None else float(reference) - float(value)
                relative = None if reduction is None or float(reference) == 0.0 else reduction / float(reference)
                expected_improvement = {"absolute_reduction": reduction, "relative_reduction": relative}
                _compare_nested(saved_improvements[name], expected_improvement, f"{label}.penalty_improvements.{name}", errors)

    candidates = result.get("candidate_screening_rates")
    candidate_count = result.get("candidate_count", len(candidates) if isinstance(candidates, list) else None)
    if not isinstance(candidates, list) or isinstance(candidate_count, bool) or candidate_count != len(candidates) or not candidates or candidate_count > MAX_SAVED_CANDIDATES_PER_CELL:
        errors.append("candidate pool or candidate count is invalid")
        return
    candidate_arrays = []
    candidate_keys = set()
    for index, value in enumerate(candidates):
        rates = np.asarray(value, dtype=float)
        if rates.shape != (4,) or not np.isfinite(rates).all() or np.any((rates < 0) | (rates > 1)):
            errors.append(f"candidate {index} has invalid screening rates")
            continue
        key = rates.tobytes()
        if key in candidate_keys:
            errors.append(f"candidate {index} duplicates another exact rate vector")
            continue
        candidate_keys.add(key)
        candidate_arrays.append(rates)
    if len(candidate_arrays) != len(candidates):
        return
    selected_keys = {np.asarray(policy["screening_rates"], dtype=float).tobytes() for policy in policies}
    if not selected_keys.issubset(candidate_keys):
        errors.append("one or more selected policies are absent from the saved candidate pool")

    # Independently replay every saved candidate once. This is the expensive hard gate.
    candidate_evaluations = []
    for index, rates in enumerate(candidate_arrays):
        try:
            evaluation = evaluator.evaluate(rates, strict=True)
            candidate_evaluations.append((rates, evaluation, penalty_values(rates, context.screening_resource_weights)))
        except Exception as exception:
            errors.append(f"candidate {index} strict replay failed: {type(exception).__name__}: {exception}")
            return
    for objective in settings.objectives:
        baseline = baselines[objective]
        baseline_replay = strict.get(str(baseline["policy_id"]))
        if baseline_replay is None:
            continue
        baseline_score = baseline_replay.normalized_totals[objective][1]
        best_score = min(evaluation.normalized_totals[objective][1] for _, evaluation, _ in candidate_evaluations)
        if not _close(baseline_score, best_score, atol=1e-9, rtol=1e-9):
            errors.append(f"{objective}: baseline is not the best saved second-final candidate")
        first_baseline = baseline_replay.normalized_totals[objective][0]
        for policy in (row for row in policies if row["objective"] == objective and row["kind"] != "baseline"):
            penalty_name = policy["kind"]
            cap = float(policy["loss_cap"])
            feasible_values = []
            for _, evaluation, allocation in candidate_evaluations:
                if evaluation.normalized_totals[objective][1] / baseline_score - 1.0 > cap + FEASIBILITY_TOLERANCE:
                    continue
                value = evaluation.normalized_totals[objective][0] / first_baseline if penalty_name == "first_final" else allocation[penalty_name]
                if value is not None:
                    feasible_values.append(float(value))
            if not feasible_values:
                errors.append(f"{policy['policy_id']}: no saved candidate satisfies its constraint")
                continue
            selected_value = policy["penalties"][penalty_name]
            if selected_value is None or float(selected_value) > min(feasible_values) + max(PENALTY_TIE_TOLERANCE, 1e-8):
                errors.append(f"{policy['policy_id']}: selected target penalty is not minimal in the saved candidate pool")

    baseline_values = result.get("baseline_normalized_objectives")
    baseline_rates = result.get("baseline_screening_rates")
    if not isinstance(baseline_values, dict) or set(baseline_values) != set(settings.objectives) or not isinstance(baseline_rates, dict) or set(baseline_rates) != set(settings.objectives):
        errors.append("baseline diagnostic maps are incompatible")
    else:
        for objective, policy in baselines.items():
            replay = strict.get(str(policy["policy_id"]))
            if replay is None:
                continue
            if not _close(baseline_values[objective], replay.normalized_totals[objective][1]) or not _close(baseline_rates[objective], policy["screening_rates"]):
                errors.append(f"{objective}: baseline diagnostics differ from the selected baseline")
    diagnostics = result.get("selection_diagnostics", {})
    if (
        diagnostics.get("final_candidate_count") != len(candidates)
        or diagnostics.get("global_optimality_certified") is not False
        or diagnostics.get("baseline_stabilized") is not True
        or not _close(diagnostics.get("feasibility_tolerance"), FEASIBILITY_TOLERANCE)
        or not _close(diagnostics.get("penalty_tie_tolerance"), PENALTY_TIE_TOLERANCE)
        or _finite_float(diagnostics.get("elapsed_seconds"), minimum=0.0) is None
    ):
        errors.append("selection diagnostics are internally inconsistent")

    if result.get("warnings"):
        if not isinstance(result["warnings"], list) or any(not isinstance(item, str) for item in result["warnings"]):
            errors.append("result warnings have invalid schema")
        else:
            warnings.extend(f"result: {item}" for item in result["warnings"])


def _validate_cell_index(r0_index: int) -> dict[str, Any]:
    settings = _WORKER_SETTINGS
    path = settings.cell_directory(r0_index) / settings.cell_filename
    errors: list[str] = []
    warnings: list[str] = []
    try:
        cell = json.loads(path.read_text(encoding="utf-8"))
        if not isinstance(cell, dict):
            raise ValueError("cell must be a JSON object")
    except Exception as exception:
        return {"r0_index": r0_index, "errors": [f"unable to load cell: {type(exception).__name__}: {exception}"], "warnings": [], "runtime_versions": None}
    r0 = settings.r0_values[r0_index]
    expected = {
        "schema_version": "1.0",
        "study": settings.name,
        "version": settings.version,
        "stage": "optimize",
        "status": "complete",
        "r0_index": r0_index,
        "config_path": settings.config_path.relative_to(PROJECT_ROOT).as_posix(),
        "config_sha256": _WORKER_CONFIG_SHA256,
        "code_sha256": _WORKER_CODE_SHA256,
        "code_manifest": _WORKER_CODE_MANIFEST,
        "input_manifest": _WORKER_INPUT_MANIFEST,
        "thread_environment": settings.thread_environment,
        "terminal_state_contract": "Analytical cumulative screened first final and cumulative unscreened second final; deaths and YLL at both finals weight cumulative infections by population and IFR/YLL-per-infection.",
        "trajectory_data_generated": False,
    }
    for name, value in expected.items():
        if cell.get(name) != value:
            errors.append(f"cell.{name} is incompatible")
    if not _close(cell.get("r0"), r0, atol=1e-12, rtol=0):
        errors.append("cell.r0 differs from its configured coordinate")
    if _finite_float(cell.get("elapsed_seconds"), minimum=0.0) is None:
        errors.append("cell elapsed_seconds is invalid")
    for timestamp in ("started_at_utc", "completed_at_utc"):
        if not isinstance(cell.get(timestamp), str) or not cell[timestamp]:
            errors.append(f"cell.{timestamp} is missing")
    cell_runtime = cell.get("runtime_versions")
    if not isinstance(cell_runtime, dict):
        errors.append("cell runtime_versions are missing")
    elif _WORKER_ENFORCE_RUNTIME and cell_runtime != _WORKER_RUNTIME:
        errors.append("cell runtime_versions differ from the validation host")
    try:
        context = build_experiment_context(settings.base, r0)
        expected_context = {
            "region_name": context.mixing.region_name,
            "contact_variant": context.mixing.contact_variant,
            "age_labels": list(context.mixing.age_labels),
            "population_counts": context.population_counts.tolist(),
            "population_weights": context.population_weights.tolist(),
            "ifr": context.ifr.tolist(),
            "expected_yll_per_infection_years": context.yll_per_infection.tolist(),
            "screening_group_labels": list(context.screening_group_labels),
            "model_age_to_screening_group": context.model_age_to_screening_group.tolist(),
            "screening_resource_weights": context.screening_resource_weights.tolist(),
            "screening_weibull_shape": context.screening_weibull_shape,
            "screening_weibull_scale_days": context.screening_weibull_scale_days,
            "target_r0": context.target_r0,
            "achieved_r0": context.achieved_r0,
            "reference_r0_at_k1": context.reference_r0_at_k1,
            "transmission_scale": context.transmission_scale,
        }
        _compare_nested(cell.get("context"), expected_context, "cell.context", errors)
    except Exception as exception:
        errors.append(f"unable to validate cell context: {type(exception).__name__}: {exception}")
    if not errors:
        try:
            _validate_result(cell, r0_index, errors, warnings)
        except Exception as exception:
            errors.append(f"validator failed safely: {type(exception).__name__}: {exception}")
    return {"r0_index": r0_index, "errors": errors, "warnings": warnings, "runtime_versions": cell_runtime}


def _unexpected_cell_directories(settings) -> list[str]:
    root = settings.output_root / "cells"
    if not root.is_dir():
        return []
    expected = {settings.cell_directory(index).name for index in range(settings.expected_cell_count)}
    return sorted(path.name for path in root.iterdir() if path.is_dir() and path.name.startswith("r0_") and path.name not in expected)


def _check_synced_receipt(path: Path, expected: dict[str, Any], fields: tuple[str, ...], errors: list[str]) -> None:
    """Verify a synchronized hard receipt without rewriting it in check-only mode."""
    try:
        observed = json.loads(path.read_text(encoding="utf-8"))
        if not isinstance(observed, dict):
            raise ValueError("receipt must be a JSON object")
    except Exception as exception:
        errors.append(f"unable to read synchronized {path.name}: {type(exception).__name__}: {exception}")
        return
    for field in fields:
        if observed.get(field) != expected.get(field):
            errors.append(f"synchronized {path.name}.{field} is stale or incompatible")
    if observed.get("status") not in ("valid", "valid_with_warnings") or observed.get("error_count") != 0:
        errors.append(f"synchronized {path.name} does not record a successful hard validation")
    if observed.get("check_only") is not False:
        errors.append(f"synchronized {path.name} was not written by the remote hard-validation stage")
    if not isinstance(observed.get("validated_at_utc"), str) or not observed["validated_at_utc"]:
        errors.append(f"synchronized {path.name} has no validation timestamp")


def validate_cells(config_path: str | Path = DEFAULT_CONFIG, *, workers: int = 1, check_only: bool = False) -> dict[str, Any]:
    if isinstance(workers, bool) or not isinstance(workers, int) or workers < 1:
        raise ValueError("workers must be a positive integer")
    settings = load_settings(config_path)
    config_digest = sha256_file(settings.config_path)
    source_digest = code_sha256(settings.config_path)
    manifest = input_manifest(settings)
    errors: list[str] = []
    warnings: list[str] = []
    initial_cells = cell_manifest(settings, require_complete=False)
    if len(initial_cells) != settings.expected_cell_count:
        errors.append(f"cell coverage is {len(initial_cells)}/{settings.expected_cell_count}")
    unexpected = _unexpected_cell_directories(settings)
    if unexpected:
        errors.append(f"unexpected R0 cell directories: {unexpected}")
    runtimes = []
    if len(initial_cells) == settings.expected_cell_count:
        initializer = (str(settings.config_path), config_digest, source_digest, manifest, not check_only)
        if workers == 1:
            _initialize_worker(*initializer)
            results: Iterable[dict[str, Any]] = map(_validate_cell_index, range(settings.expected_cell_count))
            for result in results:
                label = settings.cell_directory(result["r0_index"]).name
                errors.extend(f"{label}: {message}" for message in result["errors"])
                warnings.extend(f"{label}: {message}" for message in result["warnings"])
                if isinstance(result["runtime_versions"], dict):
                    runtimes.append(result["runtime_versions"])
        else:
            with ProcessPoolExecutor(max_workers=min(workers, settings.expected_cell_count), initializer=_initialize_worker, initargs=initializer) as pool:
                futures = [pool.submit(_validate_cell_index, index) for index in range(settings.expected_cell_count)]
                for future in as_completed(futures):
                    try:
                        result = future.result()
                    except Exception as exception:
                        errors.append(f"validation worker failed: {type(exception).__name__}: {exception}")
                        continue
                    label = settings.cell_directory(result["r0_index"]).name
                    errors.extend(f"{label}: {message}" for message in result["errors"])
                    warnings.extend(f"{label}: {message}" for message in result["warnings"])
                    if isinstance(result["runtime_versions"], dict):
                        runtimes.append(result["runtime_versions"])
    final_cells = cell_manifest(settings, require_complete=False)
    if final_cells != initial_cells:
        errors.append("cell files changed while hard validation was running")
    if runtimes and any(value != runtimes[0] for value in runtimes[1:]):
        errors.append("cell runtime versions are inconsistent across the sweep")
    record = {
        "schema_version": "1.0",
        "study": settings.name,
        "version": settings.version,
        "stage": "cells",
        "status": "invalid" if errors else ("valid_with_warnings" if warnings else "valid"),
        "expected_cell_count": settings.expected_cell_count,
        "validated_cell_count": len(final_cells),
        "expected_policy_count": settings.expected_cell_count * settings.expected_policy_count_per_cell,
        "error_count": len(errors),
        "warning_count": len(warnings),
        "errors": errors,
        "warnings": warnings,
        "config_sha256": config_digest,
        "code_sha256": source_digest,
        "input_manifest": manifest,
        "cell_runtime_versions": runtimes[0] if runtimes else None,
        "validator_runtime_versions": runtime_versions(),
        "cells": final_cells,
        "check_only": check_only,
        "validated_at_utc": datetime.now(timezone.utc).isoformat(),
    }
    if check_only:
        receipt_fields = (
            "schema_version", "study", "version", "stage", "expected_cell_count", "validated_cell_count",
            "expected_policy_count", "error_count", "errors", "warning_count", "warnings", "config_sha256", "code_sha256", "input_manifest",
            "cell_runtime_versions", "cells",
        )
        _check_synced_receipt(settings.output_root / CELL_VALIDATION_FILENAME, record, receipt_fields, errors)
        record["errors"] = errors
        record["error_count"] = len(errors)
        record["status"] = "invalid" if errors else ("valid_with_warnings" if warnings else "valid")
    else:
        _write_json_atomic(settings.output_root / CELL_VALIDATION_FILENAME, record)
    return record


def _csv_value(value: Any) -> str:
    return "" if value is None else str(value)


def _compare_csv(path: Path, fields: tuple[str, ...], expected_rows: Iterable[dict[str, Any]]) -> tuple[int, list[str]]:
    errors: list[str] = []
    mismatches = 0
    count = 0
    expected = iter(expected_rows)
    try:
        with gzip.open(path, "rt", encoding="utf-8", newline="") as stream:
            reader = csv.DictReader(stream)
            if tuple(reader.fieldnames or ()) != fields:
                errors.append(f"{path.name} has an incompatible header")
            for count, observed in enumerate(reader, start=1):
                wanted = next(expected, None)
                if wanted is None:
                    mismatches += 1
                elif observed != {name: _csv_value(wanted[name]) for name in fields}:
                    mismatches += 1
                    if mismatches <= 20:
                        errors.append(f"{path.name} differs at row {count}")
            missing = sum(1 for _ in expected)
            mismatches += missing
            if missing:
                errors.append(f"{path.name} is missing {missing} rows")
    except Exception as exception:
        errors.append(f"unable to compare {path.name}: {type(exception).__name__}: {exception}")
    if mismatches > 20:
        errors.append(f"{path.name} contains {mismatches} incorrect or missing rows")
    return count, errors


def _compare_npz(path: Path, expected: dict[str, np.ndarray]) -> list[str]:
    errors = []
    try:
        with np.load(path, allow_pickle=False) as arrays:
            if set(arrays.files) != set(expected):
                return ["final_states.npz has incompatible array names"]
            for name, wanted in expected.items():
                observed = arrays[name]
                if observed.shape != wanted.shape or observed.dtype.kind != wanted.dtype.kind:
                    errors.append(f"final_states.npz/{name} has incompatible shape or type")
                elif wanted.dtype.kind in "fci":
                    if not np.allclose(observed, wanted, rtol=1e-12, atol=1e-8, equal_nan=True):
                        errors.append(f"final_states.npz/{name} differs from cell data")
                elif not np.array_equal(observed, wanted):
                    errors.append(f"final_states.npz/{name} differs from cell data")
    except Exception as exception:
        errors.append(f"unable to compare final_states.npz: {type(exception).__name__}: {exception}")
    return errors


def validate_aggregate(config_path: str | Path = DEFAULT_CONFIG, *, check_only: bool = False) -> dict[str, Any]:
    settings = load_settings(config_path)
    errors: list[str] = []
    warnings: list[str] = []
    config_digest = sha256_file(settings.config_path)
    source_digest = code_sha256(settings.config_path)
    current_cells = cell_manifest(settings, require_complete=False)
    if len(current_cells) != settings.expected_cell_count:
        errors.append(f"aggregate source cell coverage is {len(current_cells)}/{settings.expected_cell_count}")
    try:
        gate = _gate(settings, current_cells)
        if gate.get("warning_count"):
            warnings.extend(str(value) for value in gate.get("warnings", ()))
    except Exception as exception:
        gate = {}
        errors.append(f"cell validation gate failed: {type(exception).__name__}: {exception}")
    metadata_path = settings.output_root / settings.metadata_filename
    try:
        metadata = json.loads(metadata_path.read_text(encoding="utf-8"))
        if not isinstance(metadata, dict):
            raise ValueError("metadata must be a JSON object")
    except Exception as exception:
        metadata = {}
        errors.append(f"unable to read run metadata: {type(exception).__name__}: {exception}")
    try:
        cells = load_cells(settings) if len(current_cells) == settings.expected_cell_count else []
    except Exception as exception:
        cells = []
        errors.append(f"unable to load aggregate source cells: {type(exception).__name__}: {exception}")

    expected_policy_count = settings.expected_cell_count * settings.expected_policy_count_per_cell
    expected_penalty_count = expected_policy_count * len(settings.penalties)
    age_count_per_policy = 2 * 8
    expected_age_count = expected_policy_count * age_count_per_policy
    expected_status = "complete_with_warnings" if gate.get("warning_count") else "complete"
    expected_metadata = {
        "schema_version": "1.0",
        "study": settings.name,
        "version": settings.version,
        "status": expected_status,
        "r0_values": list(settings.r0_values),
        "objectives": list(settings.objectives),
        "penalties": list(settings.penalties),
        "loss_caps": list(settings.loss_caps),
        "expected_cell_count": settings.expected_cell_count,
        "cell_count": settings.expected_cell_count,
        "expected_policy_count": expected_policy_count,
        "policy_count": expected_policy_count,
        "penalty_comparison_count": expected_penalty_count,
        "age_distribution_count": expected_age_count,
        "config_sha256": config_digest,
        "code_sha256": source_digest,
        "code_manifest": code_manifest(settings.config_path),
        "input_manifest": input_manifest(settings),
        "cells": current_cells,
    }
    for name, expected in expected_metadata.items():
        if metadata.get(name) != expected:
            errors.append(f"run_metadata.{name} is incompatible")
    if _finite_float(metadata.get("cell_elapsed_seconds_total"), minimum=0) is None or _finite_float(metadata.get("aggregation_elapsed_seconds"), minimum=0) is None:
        errors.append("run metadata timing fields are invalid")
    if not isinstance(metadata.get("created_at_utc"), str) or not metadata.get("created_at_utc"):
        errors.append("run metadata creation timestamp is missing")
    if gate:
        expected_gate = {
            "path": (settings.output_root / CELL_VALIDATION_FILENAME).relative_to(PROJECT_ROOT).as_posix(),
            "sha256": sha256_file(settings.output_root / CELL_VALIDATION_FILENAME),
            "status": gate["status"],
        }
        if metadata.get("validation_gate") != expected_gate:
            errors.append("run metadata cell-validation gate is stale")
        cell_runtimes = gate.get("cell_runtime_versions")
        if metadata.get("runtime_versions") != cell_runtimes:
            errors.append("aggregate runtime differs from cell runtime")

    summary_path = settings.output_root / settings.summary_filename
    penalty_path = settings.output_root / settings.penalty_comparison_filename
    age_path = settings.output_root / settings.age_distribution_filename
    states_path = settings.output_root / settings.final_states_filename
    if cells:
        summary_count, summary_errors = _compare_csv(summary_path, SUMMARY_FIELDS, summary_rows(settings, cells))
        penalty_count, penalty_errors = _compare_csv(penalty_path, PENALTY_FIELDS, penalty_rows(settings, cells))
        age_count, age_errors = _compare_csv(age_path, AGE_FIELDS, age_rows(settings, cells))
        errors.extend(summary_errors + penalty_errors + age_errors)
        try:
            errors.extend(_compare_npz(states_path, final_state_arrays(settings, cells)))
        except Exception as exception:
            errors.append(f"unable to reconstruct final-state arrays: {type(exception).__name__}: {exception}")
    else:
        summary_count = penalty_count = age_count = 0
        errors.append("aggregate content cannot be compared without all source cells")
    if (summary_count, penalty_count, age_count) != (expected_policy_count, expected_penalty_count, expected_age_count):
        errors.append("aggregate CSV row counts differ from the configured grid")

    artifact_specs = {
        "summary": (summary_path, summary_count),
        "penalty_comparison": (penalty_path, penalty_count),
        "age_distributions": (age_path, age_count),
        "final_states": (states_path, None),
    }
    artifacts = metadata.get("artifacts") if isinstance(metadata.get("artifacts"), dict) else {}
    artifact_records: dict[str, dict[str, Any]] = {}
    for name, (path, rows) in artifact_specs.items():
        if not path.is_file():
            errors.append(f"aggregate artifact is missing: {path.name}")
            continue
        expected = {"path": path.relative_to(PROJECT_ROOT).as_posix(), "bytes": path.stat().st_size, "sha256": sha256_file(path)}
        if rows is not None:
            expected["rows"] = rows
        artifact_records[name] = expected
        if artifacts.get(name) != expected:
            errors.append(f"{name} artifact digest, size, count, or path is invalid")

    source_receipts: dict[str, dict[str, Any]] = {}
    for name, path in {
        "cells_validation": settings.output_root / CELL_VALIDATION_FILENAME,
        "run_metadata": metadata_path,
    }.items():
        if path.is_file():
            source_receipts[name] = {"path": path.relative_to(PROJECT_ROOT).as_posix(), "bytes": path.stat().st_size, "sha256": sha256_file(path)}
        else:
            errors.append(f"aggregate validation source is missing: {path.name}")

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
        "cell_count": len(current_cells),
        "summary_rows": summary_count,
        "penalty_comparison_rows": penalty_count,
        "age_distribution_rows": age_count,
        "policy_count": expected_policy_count,
        "config_sha256": config_digest,
        "code_sha256": source_digest,
        "input_manifest": input_manifest(settings),
        "input_manifest_sha256": input_manifest_sha256(settings),
        "cells": current_cells,
        "source_receipts": source_receipts,
        "artifacts": artifact_records,
        "validator_runtime_versions": runtime_versions(),
        "check_only": check_only,
        "validated_at_utc": datetime.now(timezone.utc).isoformat(),
    }
    if check_only:
        receipt_fields = (
            "schema_version", "study", "version", "stage", "error_count", "errors", "warning_count", "warnings", "cell_count",
            "summary_rows", "penalty_comparison_rows", "age_distribution_rows", "policy_count", "config_sha256",
            "code_sha256", "input_manifest", "input_manifest_sha256", "cells", "source_receipts", "artifacts",
        )
        _check_synced_receipt(settings.output_root / settings.validation_filename, record, receipt_fields, errors)
        record["errors"] = errors
        record["error_count"] = len(errors)
        record["status"] = "invalid" if errors else ("valid_with_warnings" if warnings else "valid")
    else:
        _write_json_atomic(settings.output_root / settings.validation_filename, record)
    return record


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", choices=("cells", "aggregate"), required=True)
    parser.add_argument("--config", default=str(DEFAULT_CONFIG))
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--check-only", action="store_true")
    args = parser.parse_args(argv)
    record = validate_cells(args.config, workers=args.workers, check_only=args.check_only) if args.stage == "cells" else validate_aggregate(args.config, check_only=args.check_only)
    print(json.dumps(record, indent=2), flush=True)
    return 1 if record["error_count"] else 0


if __name__ == "__main__":
    raise SystemExit(main())


__all__ = ["main", "validate_aggregate", "validate_cells"]
