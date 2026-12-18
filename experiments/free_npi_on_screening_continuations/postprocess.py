"""Hard cell gates and aggregate tables for free NPI-on continuations."""

from __future__ import annotations

import argparse
import csv
from datetime import datetime, timezone
import json
import os
from pathlib import Path

import numpy as np

from experiments.first_opt_screening_dynamics.io import write_json_atomic
from experiments.first_opt_screening_dynamics.model import reevaluate_buffer_strict, reevaluate_vaccination_strict, reopened_rt_after_first
from src.prevaccination import prevaccination_coverage_upper_bounds
from .configuration import OBJECTIVES, PROJECT_ROOT, Settings, VERSIONS, ensure_writable, load_settings, sha256_file
from .reuse import load_reuse_manifest, reuse_path
from .run import _close, _name, _source_policy_and_context, cell_path


SCREENING_COLUMNS = ("0_19", "20_39", "40_59", "60_plus")
AGE_COLUMNS = ("0_9", "10_19", "20_29", "30_39", "40_49", "50_59", "60_69", "70_plus")
PHASES = ("npi_on_first", "npi_on_second", "vaccination_second", "transitional_second", "transitional_third")


def _now() -> str:
    return datetime.now(timezone.utc).isoformat()


def _same_terminal(saved: dict, replay: dict, label: str) -> None:
    for key in ("cumulative_infection_fraction_by_age", "cumulative_infections_by_age", "expected_deaths_by_age", "expected_yll_by_age"):
        if not _close(saved.get(key), replay[key]):
            raise ValueError(f"{label}.{key} differs from strict replay")
    for scale in ("normalized_totals", "absolute_totals"):
        if set(saved.get(scale, {})) != set(OBJECTIVES):
            raise ValueError(f"{label}.{scale} has an invalid objective set")
        for metric in OBJECTIVES:
            if not _close(saved[scale][metric], replay[scale][metric]):
                raise ValueError(f"{label}.{scale}.{metric} differs from strict replay")


def _checked_cell(settings: Settings, objective: str, r0_index: int, reuse: dict, reuse_digest: str) -> dict:
    path = cell_path(settings, objective, r0_index)
    cell = json.loads(path.read_text(encoding="utf-8"))
    source, policy, source_digest, context = _source_policy_and_context(settings, objective, r0_index)
    expected_identity = {"study": "free_npi_on_screening_continuations", "version": settings.version, "objective": objective, "r0_index": r0_index, "r0": settings.continuation_settings.r0_values[r0_index]}
    expected_provenance = {"config_sha256": settings.config_sha256, "code_sha256": settings.code_sha256, "source_validation_sha256": settings.source_validation_sha256, "source_summary_sha256": settings.source_summary_sha256, "source_cell_sha256": source_digest, "reuse_manifest_sha256": reuse_digest}
    if cell.get("schema_version") != "1.0" or cell.get("status") != "complete" or cell.get("identity") != expected_identity or cell.get("provenance") != expected_provenance or cell.get("source_policy") != policy or cell.get("source_context") != source["context"]:
        raise ValueError("cell schema, identity, source, or provenance differs")
    first = np.asarray(policy["evaluation"]["phases"]["first"]["cumulative_infection_fraction_by_age"], dtype=float)
    vaccine = cell["minimum_vaccination"]
    buffer = cell["buffer_screening"]
    if vaccine.get("source_objective") != objective or buffer.get("source_objective") != objective:
        raise ValueError("continuation objective differs from source objective")
    coverage = np.asarray(vaccine["coverage_equivalent_by_age"], dtype=float)
    upper = np.asarray(vaccine["coverage_equivalent_upper_bounds"], dtype=float)
    calculated_upper = prevaccination_coverage_upper_bounds(np.asarray(context.initial_state.total, dtype=float) - first, settings.continuation_settings.vaccination.efficacy)
    if coverage.shape != (8,) or upper.shape != (8,) or np.any(~np.isfinite(coverage)) or np.any(coverage < -1e-10) or np.any(coverage > upper + 1e-10) or not _close(upper, calculated_upper, atol=1e-10) or not _close(vaccine["total_coverage_equivalent"], context.population_weights @ coverage, atol=1e-10):
        raise ValueError("vaccination coverage is invalid")
    vaccine_replay = reevaluate_vaccination_strict(context, settings.continuation_settings, first, coverage)
    _same_terminal(vaccine["phases"]["first"], policy["evaluation"]["phases"]["first"], "vaccination.first")
    _same_terminal(vaccine["phases"]["second"], vaccine_replay["phases"]["second"], "vaccination.second")
    if not _close(vaccine["rt_after_vaccination"], vaccine_replay["rt_after_vaccination"], atol=1e-9):
        raise ValueError("vaccination Rt differs from strict replay")
    target = settings.continuation_settings.vaccination.rt_target
    tolerance = settings.continuation_settings.vaccination.inequality_tolerance
    if vaccine["success"] is True:
        if vaccine_replay["rt_after_vaccination"] > target + tolerance or vaccine["status"] not in {"already_below_target", "validated_minimum"}:
            raise ValueError("successful vaccination does not attain Rt target")
    elif vaccine["status"] == "infeasible_with_configured_efficacy":
        if not _close(coverage, upper, atol=1e-10) or vaccine_replay["rt_after_vaccination"] <= target + tolerance:
            raise ValueError("infeasible vaccination lacks its tight upper-bound certificate")
    else:
        raise ValueError("vaccination has an invalid success/status combination")
    rates = np.asarray(buffer["screening_rates"], dtype=float)
    if rates.shape != (4,) or np.any(~np.isfinite(rates)) or np.any((rates < -1e-10) | (rates > 1 + 1e-10)) or not _close(buffer["screening_total"], context.screening_resource_weights @ rates, atol=1e-10):
        raise ValueError("transitional screening allocation or total is invalid")
    buffer_replay = reevaluate_buffer_strict(context, settings.continuation_settings, first, rates)
    for phase in ("second", "third"):
        _same_terminal(buffer["phases"][phase], buffer_replay["phases"][phase], f"transitional.{phase}")
    if not _close(buffer["rt_before_buffer"], reopened_rt_after_first(context, first), atol=1e-9) or not _close(buffer["rt_after_buffer"], buffer_replay["rt_after_buffer"], atol=1e-9):
        raise ValueError("transitional Rt differs from strict replay")
    if buffer.get("success") is not True or buffer["optimized_phase"] != "third_after_buffer_withdrawal":
        raise ValueError("transitional optimization failed")
    if buffer["selected_primary_gap_normalized"] > buffer["primary_tie_normalized_tolerance"] + 1e-10:
        raise ValueError("transitional selected candidate exceeds its primary tie tolerance")
    entry = reuse["reused"].get(_name(objective, r0_index))
    if (entry is None) != (cell.get("source_reuse") is None):
        raise ValueError("reuse marker disagrees with validated reuse manifest")
    if entry is not None:
        if vaccine != entry["minimum_vaccination"] or buffer != entry["buffer_screening"] or cell["source_reuse"] != {key: entry[key] for key in ("old_coordinate", "old_shard", "old_shard_sha256", "old_cell_sha256")}:
            raise ValueError("reused continuation differs from exact validated predecessor")
    expected_warnings = []
    if policy.get("search_agreement") is not True:
        expected_warnings.append("source_npi_on_search_disagreement")
    if vaccine.get("success") is not True:
        expected_warnings.append("vaccination_infeasible")
    elif vaccine.get("search_agreement") is not True:
        expected_warnings.append("vaccination_search_disagreement")
    if buffer.get("search_agreement") is not True:
        expected_warnings.append("transitional_search_disagreement")
    if buffer.get("secondary_selection_agreement") is not True:
        expected_warnings.append("transitional_secondary_selection_disagreement")
    if cell.get("qc") != {"passed": not expected_warnings, "warnings": expected_warnings}:
        raise ValueError("cell QC suppresses or changes source/continuation warnings")
    return cell


def _all_cells(settings: Settings, *, replay: bool) -> tuple[list[dict], list[str]]:
    reuse = load_reuse_manifest(settings)
    reuse_digest = sha256_file(reuse_path(settings))
    cells, errors = [], []
    for objective in OBJECTIVES:
        for r0_index in range(101):
            try:
                cell = _checked_cell(settings, objective, r0_index, reuse, reuse_digest) if replay else json.loads(cell_path(settings, objective, r0_index).read_text(encoding="utf-8"))
                cells.append(cell)
            except Exception as exc:
                errors.append(f"{objective}/r0_index={r0_index}: {type(exc).__name__}: {exc}")
    return cells, errors


def _cell_manifest(settings: Settings) -> dict:
    digest = __import__("hashlib").sha256()
    for objective in OBJECTIVES:
        for r0_index in range(101):
            path = cell_path(settings, objective, r0_index)
            digest.update(f"{path.name} {sha256_file(path)}\n".encode("utf-8"))
    return {"count": 303, "sha256": digest.hexdigest()}


def validate_cells(settings: Settings) -> int:
    cells, errors = _all_cells(settings, replay=True)
    manifest = _cell_manifest(settings) if not errors else None
    warning_count = sum(bool(cell["qc"]["warnings"]) for cell in cells)
    receipt = {"schema_version": "1.0", "version": settings.version, "stage": "cells", "status": "invalid" if errors else "valid_with_warnings" if warning_count else "valid", "error_count": len(errors), "errors": errors, "validated_cell_count": len(cells), "expected_cell_count": 303, "warning_cell_count": warning_count, "config_sha256": settings.config_sha256, "code_sha256": settings.code_sha256, "source_validation_sha256": settings.source_validation_sha256, "source_summary_sha256": settings.source_summary_sha256, "reuse_manifest_sha256": sha256_file(reuse_path(settings)), "cells": manifest, "validated_at_utc": _now()}
    path = settings.output_root / "cells_validation.json"
    ensure_writable(path)
    write_json_atomic(path, receipt)
    print(f"{settings.version} cell validation: {len(cells)}/303, errors={len(errors)}, warnings={warning_count}")
    for error in errors[:20]:
        print(error)
    return 0 if not errors else 1


def _metric_fields(row: dict, prefix: str, terminal: dict) -> None:
    for metric in OBJECTIVES:
        row[f"{prefix}_{metric}_normalized"] = terminal["normalized_totals"][metric]
        row[f"{prefix}_{metric}_absolute"] = terminal["absolute_totals"][metric]


def _summary_row(cell: dict) -> dict:
    identity = cell["identity"]
    policy = cell["source_policy"]
    vaccine = cell["minimum_vaccination"]
    buffer = cell["buffer_screening"]
    row = {"version": identity["version"], "objective": identity["objective"], "r0_index": identity["r0_index"], "r0": identity["r0"], "npi_on_screening_total": policy["screening_total"], "vaccination_status": vaccine["status"], "vaccination_success": vaccine["success"], "vaccination_total_coverage_equivalent": vaccine["total_coverage_equivalent"], "transitional_screening_total": buffer["screening_total"], "transitional_status": buffer["status"], "reused_existing_continuation": cell["source_reuse"] is not None, "qc_warnings": json.dumps(cell["qc"]["warnings"], separators=(",", ":"))}
    for label, rate in zip(SCREENING_COLUMNS, policy["evaluation"]["screening_rates"], strict=True):
        row[f"npi_on_screening_{label}"] = rate
    for label, rate in zip(SCREENING_COLUMNS, buffer["screening_rates"], strict=True):
        row[f"transitional_screening_{label}"] = rate
    for label, coverage in zip(AGE_COLUMNS, vaccine["coverage_equivalent_by_age"], strict=True):
        row[f"vaccination_coverage_equivalent_{label}"] = coverage
    states = {"npi_on_first": policy["evaluation"]["phases"]["first"], "npi_on_second": policy["evaluation"]["phases"]["second"], "vaccination_second": vaccine["phases"]["second"], "transitional_second": buffer["phases"]["second"], "transitional_third": buffer["phases"]["third"]}
    for prefix, terminal in states.items():
        _metric_fields(row, prefix, terminal)
    return row


def _age_rows(cell: dict) -> list[dict]:
    identity = cell["identity"]
    policy, vaccine, buffer = cell["source_policy"], cell["minimum_vaccination"], cell["buffer_screening"]
    states = {"npi_on_first": policy["evaluation"]["phases"]["first"], "npi_on_second": policy["evaluation"]["phases"]["second"], "vaccination_second": vaccine["phases"]["second"], "transitional_second": buffer["phases"]["second"], "transitional_third": buffer["phases"]["third"]}
    rows = []
    for phase, terminal in states.items():
        for age_index, label in enumerate(AGE_COLUMNS):
            rows.append({"version": identity["version"], "objective": identity["objective"], "r0_index": identity["r0_index"], "r0": identity["r0"], "phase": phase, "age_index": age_index, "age_group": label, "cumulative_infection_fraction": terminal["cumulative_infection_fraction_by_age"][age_index], "cumulative_infections": terminal["cumulative_infections_by_age"][age_index], "expected_deaths": terminal["expected_deaths_by_age"][age_index], "expected_yll": terminal["expected_yll_by_age"][age_index]})
    return rows


def _write_csv(path: Path, rows: list[dict]) -> None:
    ensure_writable(path)
    temporary = path.with_suffix(path.suffix + ".tmp")
    with temporary.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    os.replace(temporary, path)


def _cell_gate(settings: Settings) -> dict:
    path = settings.output_root / "cells_validation.json"
    gate = json.loads(path.read_text(encoding="utf-8"))
    if gate.get("status") not in {"valid", "valid_with_warnings"} or gate.get("error_count") != 0 or gate.get("validated_cell_count") != 303 or gate.get("config_sha256") != settings.config_sha256 or gate.get("code_sha256") != settings.code_sha256 or gate.get("source_summary_sha256") != settings.source_summary_sha256 or gate.get("cells") != _cell_manifest(settings):
        raise RuntimeError("cell validation gate is absent, failed, or stale")
    return gate


def _artifact(path: Path, rows: int) -> dict:
    return {"path": path.relative_to(PROJECT_ROOT).as_posix(), "sha256": sha256_file(path), "rows": rows}


def aggregate(settings: Settings) -> int:
    gate = _cell_gate(settings)
    cells, errors = _all_cells(settings, replay=False)
    if errors or len(cells) != 303:
        raise RuntimeError(f"aggregate requires 303 complete cells, errors={errors[:3]}")
    summary = [_summary_row(cell) for cell in cells]
    ages = [row for cell in cells for row in _age_rows(cell)]
    summary_path = settings.output_root / "summary.csv"
    age_path = settings.output_root / "age_distributions.csv"
    _write_csv(summary_path, summary)
    _write_csv(age_path, ages)
    metadata = {"schema_version": "1.0", "study": "free_npi_on_screening_continuations", "version": settings.version, "status": "aggregated", "cell_count": 303, "config_sha256": settings.config_sha256, "code_sha256": settings.code_sha256, "source": {"validation_sha256": settings.source_validation_sha256, "summary_sha256": settings.source_summary_sha256}, "reuse_manifest_sha256": sha256_file(reuse_path(settings)), "reused_existing_continuation_count": sum(cell["source_reuse"] is not None for cell in cells), "cells": gate["cells"], "artifacts": {"summary": _artifact(summary_path, len(summary)), "age_distributions": _artifact(age_path, len(ages))}, "aggregated_at_utc": _now()}
    metadata_path = settings.output_root / "run_metadata.json"
    ensure_writable(metadata_path)
    write_json_atomic(metadata_path, metadata)
    print(f"{settings.version}: aggregated {len(summary)} summary rows and {len(ages)} age rows; reused {metadata['reused_existing_continuation_count']}")
    return 0


def _verify_csv(path: Path, rows: list[dict]) -> None:
    with path.open("r", encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream)
        if reader.fieldnames != list(rows[0]):
            raise ValueError(f"aggregate CSV columns differ: {path}")
        count = 0
        for index, saved in enumerate(reader):
            if index >= len(rows) or saved != {key: str(value) for key, value in rows[index].items()}:
                raise ValueError(f"aggregate CSV row {index} differs from source cell: {path}")
            count += 1
        if count != len(rows):
            raise ValueError(f"aggregate CSV row count differs: {path}")


def validate_aggregate(settings: Settings, *, check_only: bool = False) -> int:
    errors = []
    gate = None
    try:
        gate = _cell_gate(settings)
        metadata = json.loads((settings.output_root / "run_metadata.json").read_text(encoding="utf-8"))
        cells, cell_errors = _all_cells(settings, replay=False)
        if cell_errors or len(cells) != 303:
            raise ValueError(f"aggregate has missing cells: {cell_errors[:3]}")
        summary = [_summary_row(cell) for cell in cells]
        ages = [row for cell in cells for row in _age_rows(cell)]
        summary_path = settings.output_root / "summary.csv"
        age_path = settings.output_root / "age_distributions.csv"
        _verify_csv(summary_path, summary)
        _verify_csv(age_path, ages)
        artifacts = {"summary": _artifact(summary_path, 303), "age_distributions": _artifact(age_path, 12120)}
        if metadata.get("status") != "aggregated" or metadata.get("artifacts") != artifacts or metadata.get("cells") != gate["cells"] or metadata.get("source") != {"validation_sha256": settings.source_validation_sha256, "summary_sha256": settings.source_summary_sha256} or metadata.get("config_sha256") != settings.config_sha256 or metadata.get("code_sha256") != settings.code_sha256:
            raise ValueError("aggregate metadata or artifact hashes differ")
    except Exception as exc:
        errors.append(f"{type(exc).__name__}: {exc}")
        artifacts = None
    receipt = {"schema_version": "1.0", "study": "free_npi_on_screening_continuations", "version": settings.version, "status": "invalid" if errors else "valid_with_warnings" if gate["warning_cell_count"] else "valid", "error_count": len(errors), "errors": errors, "cell_count": 303 if not errors else None, "warning_cell_count": None if errors else gate["warning_cell_count"], "config_sha256": settings.config_sha256, "code_sha256": settings.code_sha256, "source": {"validation_sha256": settings.source_validation_sha256, "summary_sha256": settings.source_summary_sha256}, "artifacts": artifacts, "validated_at_utc": _now()}
    path = settings.output_root / "validation.json"
    if check_only:
        saved = json.loads(path.read_text(encoding="utf-8"))
        stable_keys = set(receipt) - {"validated_at_utc"}
        if errors or any(saved.get(key) != receipt[key] for key in stable_keys):
            print(f"{settings.version} local aggregate receipt or contents differ from remote validation")
            return 1
    else:
        ensure_writable(path)
        write_json_atomic(path, receipt)
    print(f"{settings.version} aggregate validation: {'passed' if not errors else errors[0]}")
    return 0 if not errors else 1


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--version", choices=VERSIONS, required=True)
    parser.add_argument("--stage", choices=("validate-cells", "aggregate", "validate-aggregate"), required=True)
    parser.add_argument("--check-only", action="store_true", help="Verify a synchronized validation receipt without rewriting it")
    args = parser.parse_args(argv)
    settings = load_settings(args.version)
    if args.check_only and args.stage != "validate-aggregate":
        parser.error("--check-only applies only to validate-aggregate")
    if args.stage == "validate-cells":
        return validate_cells(settings)
    if args.stage == "aggregate":
        return aggregate(settings)
    return validate_aggregate(settings, check_only=args.check_only)


if __name__ == "__main__":
    raise SystemExit(main())
