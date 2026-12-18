"""Hard, bounded validation of bundled vaccination/transition results."""
from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

from experiments.first_opt_screening_dynamics.model import evaluate_fixed_first_state
from src.epidemiology import effective_reproduction_number
from src.prevaccination import prevaccination_coverage_upper_bounds, reproduction_number_after_prevaccination

METHODS = ("joint", "vaccine_only", "sequential")
OBJECTIVES = ("cumulative_infections", "deaths", "yll")
STATE_ATOL = 1e-8
FEASIBILITY_ATOL = 1e-9
MAX_REPORTED_ERRORS = 100


def _sha(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _read_json(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8") as stream:
        return json.load(stream)


def _write_receipt(settings, filename, receipt, validation_revision=None):
    from .io import write_json_atomic
    from .validation_revision import revision_root

    root = revision_root(settings, validation_revision).resolve()
    repository = Path(__file__).resolve().parents[2]
    target = (root / filename).resolve()
    if not root.is_relative_to(repository) or not target.is_relative_to(root):
        raise ValueError("validation receipt escapes authorized output root")
    write_json_atomic(target, receipt)


def _array(value, length, label):
    result = np.asarray(value, dtype=float)
    if result.shape != (length,) or not np.isfinite(result).all():
        raise ValueError(f"{label} must contain {length} finite values")
    return result


def _close(actual, expected, label, *, atol=STATE_ATOL, rtol=1e-9):
    actual, expected = np.asarray(actual, dtype=float), np.asarray(expected, dtype=float)
    if actual.shape != expected.shape or not np.isfinite(actual).all() or not np.allclose(actual, expected, atol=atol, rtol=rtol):
        raise ValueError(f"{label} is inconsistent")


def _burden_tolerance(context, objective):
    # Bound objective error by the permitted per-age state error, rather than
    # applying the same absolute number to infections, deaths, and YLL.
    return STATE_ATOL * max(float(np.sum(np.abs(context.objective_weights[objective]))), 1e-12)


def _fixed_point_residual(total, before, after, matrix, effective):
    predicted = total - (total - before) * np.exp(-(matrix @ (effective * (after - before))))
    return float(np.max(np.abs(predicted - after)))


def validate_method(context, source_settings, source, budget, result, *, replay_cache=None):
    """Independently verify one policy, its persistent vaccine mass, and burden."""
    from .engine import joint_terminal

    first = _array(source["first8"], 8, "initial final state")
    coverage = _array(result["coverage8"], 8, "vaccination")
    screening = _array(result["screening4"], 4, "screening")
    second = _array(result["second8"], 8, "transition final state")
    third = _array(result["third8"], 8, "post-withdrawal final state")
    protected = _array(result["protected8"], 8, "protected mass")
    total = np.asarray(context.initial_state.total, dtype=float)
    upper = prevaccination_coverage_upper_bounds(total - first, source_settings.vaccination.efficacy)
    if np.any(coverage < -FEASIBILITY_ATOL) or np.any(coverage > upper + FEASIBILITY_ATOL):
        raise ValueError("vaccination allocation exceeds eligible bounds")
    if np.any(screening < -FEASIBILITY_ATOL) or np.any(screening > 1 + FEASIBILITY_ATOL):
        raise ValueError("screening allocation exceeds [0,1]")
    vaccine_used = float(context.population_weights @ coverage)
    if not np.isfinite(budget) or not 0 <= budget <= 1 or vaccine_used > budget + FEASIBILITY_ATOL:
        raise ValueError("population-weighted vaccine budget is violated")
    _close(protected, source_settings.vaccination.efficacy * coverage, "effective vaccine protection", atol=1e-11)
    if np.any(first < -FEASIBILITY_ATOL) or np.any(second < first - STATE_ATOL) or np.any(third < second - STATE_ATOL) or np.any(third > total - protected + STATE_ATOL):
        raise ValueError("cumulative infected states violate persistent protected-mass bounds")
    _close(result["vaccine_used"], vaccine_used, "vaccine use", atol=1e-10)
    _close(result["npi_total"], context.screening_resource_weights @ screening, "screening total", atol=1e-10)
    objective = source["objective"]
    if objective not in OBJECTIVES:
        raise ValueError("unknown burden objective")
    for name in OBJECTIVES:
        expected = float(np.asarray(context.objective_weights[name]) @ third)
        tolerance = _burden_tolerance(context, name)
        _close(result["totals_per_capita"][name], expected, f"{name} per-capita burden", atol=tolerance)
        _close(result["totals_absolute"][name], expected * context.total_population, f"{name} absolute burden", atol=tolerance * context.total_population)
    expected_objective = float(context.objective_weights[objective] @ third)
    tolerance = _burden_tolerance(context, objective)
    _close(result["objective_per_capita"], expected_objective, "selected objective", atol=tolerance)
    _close(result["objective_absolute"], expected_objective * context.total_population, "absolute selected objective", atol=tolerance * context.total_population)
    if expected_objective < context.objective_weights[objective] @ first - tolerance:
        raise ValueError("final burden is below the initial-infection lower bound")
    matrix = np.asarray(context.open_parameters.transmission_matrix, dtype=float)
    screened = np.asarray(context.model.effective_infectiousness_for_screening(screening), dtype=float)
    opened = np.asarray(context.open_parameters.effective_infectiousness, dtype=float)
    residual = max(_fixed_point_residual(total - protected, first, second, matrix, screened), _fixed_point_residual(total - protected, second, third, matrix, opened))
    if residual > STATE_ATOL:
        raise ValueError("terminal state does not solve the independent final-size equation")
    rt = effective_reproduction_number(total - protected - second, matrix, opened)
    _close(result["rt_after_transition"], rt, "post-transition reproduction number", atol=1e-9)
    key = (coverage.tobytes(), screening.tobytes())
    if replay_cache is None:
        replay_cache = {}
    if key not in replay_cache:
        replay_cache[key] = joint_terminal(context, source_settings, first, coverage, screening, strict=True)
    replay_second, replay_third, replay_protected = replay_cache[key]
    replay_error = max(float(np.max(np.abs(second - replay_second))), float(np.max(np.abs(third - replay_third))), float(np.max(np.abs(protected - replay_protected))))
    if replay_error > STATE_ATOL:
        raise ValueError("strict terminal-state replay mismatch")
    return {"maximum_replay_error": replay_error, "maximum_equation_residual": residual}


def _validate_source(context, source_settings, source):
    first = _array(source["first8"], 8, "source first state")
    initial = _array(source["initial_policy4"], 4, "initial policy")
    minimum = _array(source["minimum_coverage8"], 8, "minimum vaccination")
    total = np.asarray(context.initial_state.total, dtype=float)
    if np.any((initial < 0) | (initial > 1)) or np.any((first < 0) | (first > total)):
        raise ValueError("invalid source state/policy")
    _close(context.screening_resource_weights @ initial, source["initial_intensity"], "initial screening intensity", atol=1e-9)
    replay = evaluate_fixed_first_state(context, source_settings, initial, strict=True)
    _close(first, replay, "source first-state replay")
    _close(source["population_weights8"], context.population_weights, "source population weights", atol=1e-12)
    _close(source["screening_weights4"], context.screening_resource_weights, "source screening-resource weights", atol=1e-12)
    _close(source["total_population"], context.total_population, "source population size", atol=1e-8)
    contacts8 = np.asarray(context.mixing.total_contact_rates).sum(axis=1)
    contacts4 = np.array([np.average(contacts8[2 * i:2 * i + 2], weights=context.population_weights[2 * i:2 * i + 2]) for i in range(4)])
    _close(source["contacts8"], contacts8, "source age contacts", atol=1e-10)
    _close(source["contacts4"], contacts4, "source screening-band contacts", atol=1e-10)
    for name in OBJECTIVES:
        _close(source["first_totals_per_capita"][name], context.objective_weights[name] @ first, f"source first {name}", atol=_burden_tolerance(context, name))
    upper = prevaccination_coverage_upper_bounds(total - first, source_settings.vaccination.efficacy)
    _close(source["eligible_upper8"], upper, "source eligible coverage bounds", atol=1e-11)
    if np.any(minimum < -FEASIBILITY_ATOL) or np.any(minimum > upper + FEASIBILITY_ATOL):
        raise ValueError("source minimum-vaccine allocation is infeasible")
    rt = reproduction_number_after_prevaccination(minimum, source_settings.vaccination.efficacy, susceptible=total - first, transmission_matrix=context.open_parameters.transmission_matrix, effective_infectiousness=context.open_parameters.effective_infectiousness)
    _close(source["minimum_rt"], rt, "minimum-vaccine Rt", atol=1e-8)
    status, threshold = source["vmin_status"], source["vmin"]
    target = source_settings.vaccination.rt_target
    if status == "infeasible_with_configured_efficacy":
        _close(minimum, upper, "infeasible full-coverage certificate", atol=1e-10)
        if threshold is not None or rt <= target:
            raise ValueError("infeasible Vmin must be null with Rt above target at every eligible bound")
    elif status in ("already_below_target", "validated_minimum"):
        if threshold is None or rt > target + source_settings.vaccination.inequality_tolerance or rt > 1:
            raise ValueError("minimum-vaccine lower-bound branch is not feasible")
        _close(threshold, context.population_weights @ minimum, "minimum-vaccine budget", atol=1e-10)
        if status == "already_below_target" and (threshold != 0 or np.any(minimum != 0)):
            raise ValueError("already-below-target source must require no vaccination")
    else:
        raise ValueError("unknown minimum-vaccine status")


def _validate_search_diagnostics(cell):
    warnings = cell["search_warnings"]
    if not isinstance(warnings, list) or not all(isinstance(value, str) for value in warnings):
        raise ValueError("search warnings must be a list of strings")
    trace = cell["solver_trace"]
    if any(item["mode"] == "joint_de" and item["success"] is False for item in trace) and "one_or_more_DE_repeats_reached_the_finite_search_limit" not in warnings:
        raise ValueError("DE search-limit diagnostic was discarded")
    if any(item["mode"] != "joint_de" and item["success"] is False for item in trace) and "one_or_more_local_searches_did_not_report_success" not in warnings:
        raise ValueError("unsuccessful local-search diagnostic was discarded")
    scores = np.asarray(cell["repeat_scaled_scores"], dtype=float)
    if scores.ndim != 1 or not np.isfinite(scores).all():
        raise ValueError("restart objectives must be finite")
    _close(cell["repeat_scaled_spread"], float(np.ptp(scores)) if scores.size else 0.0, "restart objective spread", atol=1e-12)
    if cell.get("global_optimality_certified") is not False or cell.get("secondary_selection_applied") is not False:
        raise ValueError("bounded searches cannot claim global or secondary-resource certification")
    if cell["evaluation_failure_count"] < 0 or (cell["evaluation_failure_count"] and not cell["evaluation_failure_messages"]):
        raise ValueError("failed numerical evaluations lack a diagnostic")


def validate_row(record, source, budgets, manifest_sha256):
    """Validate one complete, atomic row of 101 vaccine budgets."""
    from .engine import source_context

    if record.get("schema_version") != "1.0" or record.get("manifest_sha256") != manifest_sha256 or record.get("row_id") != source["row_id"] or record.get("source") != source:
        raise ValueError("row identity/source/manifest mismatch")
    if record.get("stage") != "final":
        raise ValueError("only final neighbor-refined rows can pass the hard gate")
    return validate_cell_methods(record["cells"], source, budgets)


def validate_cell_methods(cells, source, budgets, *, require_monotonicity=True):
    """Strictly replay a complete row or an exact checkpoint budget prefix."""
    from .engine import source_context

    source_settings, context = source_context(source["profile"], source["r0"])
    _validate_source(context, source_settings, source)
    if len(cells) != len(budgets) or [x.get("budget_index") for x in cells] != list(range(len(budgets))):
        raise ValueError("row budget coordinates are missing, duplicated, or out of order")
    maximum_replay, maximum_residual = 0.0, 0.0
    previous, replay_cache = np.inf, {}
    counts = {"analytic_sufficient": 0, "zero_budget": 0, "joint_search": 0}
    tolerance = _burden_tolerance(context, source["objective"])
    floor = float(context.objective_weights[source["objective"]] @ np.asarray(source["first8"]))
    for index, cell in enumerate(cells):
        _validate_search_diagnostics(cell)
        budget = float(budgets[index])
        _close(cell["vaccine_budget"], budget, "vaccine-budget coordinate", atol=1e-12, rtol=0)
        expected_method = "analytic_sufficient" if source["vmin"] is not None and budget + 1e-12 >= source["vmin"] else ("zero_budget" if budget == 0 else "joint_search")
        if cell["chosen_method"] != expected_method:
            raise ValueError("cell analytical/numerical branch classification is inconsistent")
        counts[expected_method] += 1
        for name in METHODS:
            check = validate_method(context, source_settings, source, budget, cell[name], replay_cache=replay_cache)
            maximum_replay = max(maximum_replay, check["maximum_replay_error"])
            maximum_residual = max(maximum_residual, check["maximum_equation_residual"])
        if np.any(np.asarray(cell["vaccine_only"]["screening4"]) != 0):
            raise ValueError("vaccine-only comparator contains transitional screening")
        score = cell["joint"]["objective_per_capita"]
        if (require_monotonicity and score > previous + tolerance) or any(score > cell[name]["objective_per_capita"] + tolerance for name in ("vaccine_only", "sequential")):
            raise ValueError("joint incumbent or increasing-budget monotonicity is violated")
        previous = score
        if expected_method == "analytic_sufficient":
            _close(score, floor, "analytical lower bound", atol=tolerance)
            _close(cell["joint"]["second8"], source["first8"], "analytical transition state")
            _close(cell["joint"]["third8"], source["first8"], "analytical final state")
            if np.any(np.asarray(cell["joint"]["screening4"]) != 0):
                raise ValueError("analytical sufficient-vaccine branch must use zero transitional screening")
        for field in ("elapsed_seconds", "cpu_seconds", "evaluations"):
            if not np.isfinite(cell[field]) or cell[field] < 0:
                raise ValueError(f"invalid {field}")
    return {"cell_count": len(cells), "branch_counts": counts, "maximum_replay_error": maximum_replay, "maximum_equation_residual": maximum_residual, "warning_count": sum(len(x.get("search_warnings", [])) for x in cells)}


def _row_worker(task):
    path, source, budgets, digest, raw_path, neighbor_paths, config = task
    try:
        record = _read_json(path)
        if config:
            from .configuration import load_settings
            from .recovery import accepted_manifest
            settings = load_settings(config)
            digest = accepted_manifest(settings, path, record)
            for dependency in [raw_path, *neighbor_paths.values()]:
                accepted_manifest(settings, dependency, _read_json(dependency))
        if record.get("raw_sha256") != _sha(raw_path) or record.get("neighbor_raw_sha256") != {row_id: _sha(neighbor) for row_id, neighbor in neighbor_paths.items()}:
            raise ValueError("immutable raw/neighbor provenance changed")
        result = validate_row(record, source, budgets, digest)
        return {"row_id": source["row_id"], "sha256": _sha(path), **result, "error": None}
    except Exception as exc:
        return {"row_id": source["row_id"], "error": f"{type(exc).__name__}: {exc}"}


def _base_receipt(manifest_sha256):
    return {"status": "valid", "error_count": 0, "errors": [], "manifest_sha256": manifest_sha256, "validated_at_utc": datetime.now(timezone.utc).isoformat(), "global_optimality_certified": False}


def validate_cells(settings, manifest, workers, *, validation_revision=None):
    from .configuration import verify_manifest
    from .run import load_prepared, row_path
    from .recovery import recovery_binding, verify_adopted_files
    from .validation_revision import revision_binding

    if validation_revision is None:
        verify_manifest(settings, manifest)
    else:
        verify_manifest(settings, manifest, validation_revision=validation_revision)
    prepared = load_prepared(settings)
    verify_adopted_files(settings)
    digest = prepared["manifest_sha256"]
    sources = prepared["rows"]
    expected_ids = manifest["expected_row_ids"]
    if [x["row_id"] for x in sources] != expected_ids or len(set(expected_ids)) != len(expected_ids):
        raise ValueError("prepared source coordinates do not match manifest")
    receipt = _base_receipt(digest)
    receipt.update(recovery_binding(settings))
    receipt.update(revision_binding(settings, validation_revision))
    receipt.update(row_count=0, cell_count=0, row_digests={}, branch_counts={"analytic_sufficient": 0, "zero_budget": 0, "joint_search": 0}, maximum_replay_error=0.0, maximum_equation_residual=0.0, search_warning_count=0)
    by_coordinate = {(source["chunk_index"], source["total_index"]): source for source in sources}
    def tasks():
        for source in sources:
            neighbors = [by_coordinate[(source["chunk_index"], index)] for index in (source["total_index"] - 1, source["total_index"] + 1) if (source["chunk_index"], index) in by_coordinate]
            yield (str(row_path(settings, source)), source, tuple(settings.budgets), digest, str(row_path(settings, source, raw=True)), {neighbor["row_id"]: str(row_path(settings, neighbor, raw=True)) for neighbor in neighbors}, str(settings.config_path) if settings.recovery else None)
    pool = ProcessPoolExecutor(max_workers=max(1, workers)) if workers > 1 else None
    try:
        results = pool.map(_row_worker, tasks(), chunksize=1) if pool else map(_row_worker, tasks())
        for result in results:
            if result["error"]:
                receipt["error_count"] += 1
                if len(receipt["errors"]) < MAX_REPORTED_ERRORS:
                    receipt["errors"].append(f"{result['row_id']}: {result['error']}")
                continue
            receipt["row_count"] += 1
            receipt["cell_count"] += result["cell_count"]
            receipt["row_digests"][result["row_id"]] = result["sha256"]
            receipt["maximum_replay_error"] = max(receipt["maximum_replay_error"], result["maximum_replay_error"])
            receipt["maximum_equation_residual"] = max(receipt["maximum_equation_residual"], result["maximum_equation_residual"])
            receipt["search_warning_count"] += result["warning_count"]
            for name, count in result["branch_counts"].items():
                receipt["branch_counts"][name] += count
    finally:
        if pool:
            pool.shutdown()
    if receipt["row_count"] != manifest["row_count"] or receipt["cell_count"] != manifest["cell_count"]:
        receipt["error_count"] += 1
        receipt["errors"].append("validated row/cell counts do not match manifest")
    receipt["source_warnings"] = prepared.get("source_warnings", [])
    receipt["status"] = "invalid" if receipt["error_count"] else ("valid_with_warnings" if receipt["search_warning_count"] or receipt["source_warnings"] else "valid")
    receipt["search_quality_note"] = "Finite-budget numerical optimization returns best-found policies, without a global-optimality or minimum-resource certificate. Search-limit and restart warnings remain recorded."
    _write_receipt(settings, "cells_validation.json", receipt, validation_revision)
    if receipt["error_count"]:
        raise RuntimeError(f"joint cell validation failed with {receipt['error_count']} errors")
    return receipt


def validate_aggregate(settings, manifest, workers=1, *, check_only=False, validation_revision=None):
    """Check all aggregate contents against already scientifically validated rows."""
    from .configuration import verify_manifest
    from .run import load_prepared, row_path, summary_record
    from .recovery import accepted_manifest, recovery_binding, verify_adopted_files, verify_recovery_binding
    from .validation_revision import revision_root, revision_binding, verify_revision_binding

    if validation_revision is None:
        verify_manifest(settings, manifest)
    else:
        verify_manifest(settings, manifest, validation_revision=validation_revision)
    artifact_root = revision_root(settings, validation_revision)
    prepared = load_prepared(settings)
    verify_adopted_files(settings)
    digest = prepared["manifest_sha256"]
    gate = _read_json(artifact_root / "cells_validation.json")
    verify_recovery_binding(settings, gate)
    verify_revision_binding(settings, gate, validation_revision)
    if gate.get("error_count") != 0 or gate.get("status") not in ("valid", "valid_with_warnings") or gate.get("manifest_sha256") != digest or gate.get("row_count") != manifest["row_count"] or gate.get("cell_count") != manifest["cell_count"]:
        raise ValueError("aggregate lacks a compatible zero-error cell-validation gate")
    path = artifact_root / "summary.csv.gz"
    metadata = _read_json(artifact_root / "run_metadata.json")
    verify_recovery_binding(settings, metadata)
    verify_revision_binding(settings, metadata, validation_revision)
    expected_metadata = {"manifest_sha256": digest, "row_count": manifest["row_count"], "cell_count": manifest["cell_count"], "summary_rows": manifest["cell_count"], "summary_sha256": _sha(path), "prepared_sha256": _sha(settings.output_root / "prepared.json.gz"), "cells_validation_sha256": _sha(artifact_root / "cells_validation.json")}
    if any(metadata.get(name) != value for name, value in expected_metadata.items()):
        raise ValueError("aggregate metadata counts or provenance hashes are inconsistent")
    summary = pd.read_csv(path, keep_default_na=False)
    if len(summary) != manifest["cell_count"] or summary.duplicated(["row_id", "budget_index"]).any():
        raise ValueError("aggregate coordinates are missing or duplicated")
    lookup = summary.set_index(["row_id", "budget_index"], drop=False)
    receipt = _base_receipt(digest)
    receipt.update(recovery_binding(settings))
    receipt.update(revision_binding(settings, validation_revision))
    row_count, checked = 0, 0
    for source in prepared["rows"]:
        row_file = row_path(settings, source)
        if gate["row_digests"].get(source["row_id"]) != _sha(row_file):
            raise ValueError(f"validated row changed: {source['row_id']}")
        record = _read_json(row_file)
        if getattr(settings, "recovery", None):
            accepted_manifest(settings, row_file, record)
        row_count += 1
        expected = pd.DataFrame([summary_record(source, cell) for cell in record["cells"]])
        actual = lookup.loc[[(source["row_id"], cell["budget_index"]) for cell in record["cells"]]]
        if set(actual.columns) != set(expected.columns):
            raise ValueError("aggregate summary schema differs from declared fields")
        for field in expected.columns:
            values = expected[field]
            if values.isna().all():
                if not actual[field].eq("").all():
                    raise ValueError(f"aggregate null mismatch: {field}")
            elif pd.api.types.is_numeric_dtype(values):
                _close(actual[field].to_numpy(), values.to_numpy(), f"aggregate {field}", atol=1e-10, rtol=1e-10)
            elif not np.array_equal(actual[field].astype(str).to_numpy(), values.astype(str).to_numpy()):
                raise ValueError(f"aggregate value mismatch: {field}")
        checked += len(expected)
    if checked != manifest["cell_count"] or row_count != manifest["row_count"]:
        raise ValueError("aggregate complete-grid counts differ from manifest")
    receipt.update(status=gate["status"], row_count=row_count, cell_count=checked, summary_rows=checked, summary_sha256=_sha(path), prepared_sha256=_read_json(settings.output_root / "preflight.json")["prepared_sha256"], cells_validation_sha256=_sha(artifact_root / "cells_validation.json"), branch_counts=gate["branch_counts"], search_warning_count=gate["search_warning_count"], source_warnings=gate.get("source_warnings", []), maximum_replay_error=gate["maximum_replay_error"], maximum_equation_residual=gate["maximum_equation_residual"], validation_scope="Every aggregate field and validated row digest; strict scientific replay was performed by the immutable upstream cell gate.")
    if not check_only:
        _write_receipt(settings, "validation.json", receipt, validation_revision)
    elif getattr(settings, "recovery", None):
        final_gate = _read_json(artifact_root / "validation.json")
        verify_recovery_binding(settings, final_gate)
        verify_revision_binding(settings, final_gate, validation_revision)
        for key in ("manifest_sha256", "row_count", "cell_count", "summary_rows", "summary_sha256", "prepared_sha256", "cells_validation_sha256", "status", "error_count"):
            if final_gate.get(key) != receipt[key]:
                raise ValueError(f"saved final validation receipt changed: {key}")
    return receipt
