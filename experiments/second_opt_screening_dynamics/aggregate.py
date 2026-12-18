"""Stream validated fixed-total screening second-opt shards into result tables."""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import time
from typing import Any, Iterator

from experiments.first_opt_dynamics.io import sha256_file, write_csv_gz_atomic, write_json_atomic

from .configuration import DEFAULT_CONFIG_PATH, OBJECTIVES, PROJECT_ROOT, code_sha256, load_settings, runtime_versions
from .storage import all_coordinates, load_stage_cells, shard_paths, stage_shard_manifest


STAGE = "second_opt"
SCREENING_COLUMNS = ("0_19", "20_39", "40_59", "60_plus")


def _validation_record(path: Path, accepted: set[str], settings, stage: str, config_digest: str, source_digest: str, current_shards: dict[str, Any]) -> dict[str, Any]:
    if stage != STAGE:
        raise ValueError(f"stage must be {STAGE}")
    if not path.is_file():
        raise FileNotFoundError(f"required validation record is missing: {path}")
    value = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(value, dict):
        raise RuntimeError(f"validation record is not a JSON object: {path}")
    if value.get("status") not in accepted or value.get("error_count") != 0:
        raise RuntimeError(f"validation gate did not pass: {path}")
    expected = {
        "study": settings.name,
        "version": settings.version,
        "stage": stage,
        "expected_cell_count": settings.expected_cell_count,
        "validated_cell_count": settings.expected_cell_count,
        "config_sha256": config_digest,
        "code_sha256": source_digest,
        "runtime_versions": runtime_versions(),
        "inputs": _input_manifest(settings),
        "shards": current_shards,
    }
    if any(value.get(name) != expected_value for name, expected_value in expected.items()):
        raise RuntimeError(f"validation gate is stale or incompatible: {path}")
    return value


def _metric_fields(prefix: str) -> list[str]:
    return [f"{prefix}_{objective}_{scale}" for objective in OBJECTIVES for scale in ("normalized", "absolute")]


def _summary_fieldnames() -> tuple[str, ...]:
    fields = [
        "objective",
        "r0_index",
        "r0",
        "total_index",
        "target_screening_total",
        "achieved_r0",
        "transmission_scale",
        *(f"screening_resource_weight_{label}" for label in SCREENING_COLUMNS),
        "second_opt_status",
        *(f"second_opt_screening_{label}" for label in SCREENING_COLUMNS),
        "second_opt_screening_total",
        "second_opt_resource_residual",
        "second_opt_normalized_objective",
        "second_opt_absolute_objective",
        "second_opt_search_agreement",
        "second_opt_method",
        "second_opt_agreement_absolute_tolerance",
        "second_opt_agreement_normalized_tolerance",
        "second_opt_start_count",
        "second_opt_run_best_scores",
        "second_opt_errors",
        "second_opt_elapsed_seconds",
    ]
    fields.extend(_metric_fields("second_opt_first"))
    fields.extend(_metric_fields("second_opt_second"))
    fields.extend(("qc_passed", "qc_warnings", "cell_elapsed_seconds"))
    return tuple(fields)


def _put_metrics(row: dict[str, Any], prefix: str, terminal: dict[str, Any]) -> None:
    for objective in OBJECTIVES:
        row[f"{prefix}_{objective}_normalized"] = terminal["normalized_totals"][objective]
        row[f"{prefix}_{objective}_absolute"] = terminal["absolute_totals"][objective]


def _summary_row(cell: dict[str, Any]) -> dict[str, Any]:
    identity = cell["identity"]
    context = cell["context"]
    result = cell["second_opt"]
    row: dict[str, Any] = {
        "objective": identity["objective"],
        "r0_index": identity["r0_index"],
        "r0": identity["r0"],
        "total_index": identity["total_index"],
        "target_screening_total": identity["screening_total"],
        "achieved_r0": context["achieved_r0"],
        "transmission_scale": context["transmission_scale"],
        "second_opt_status": result["status"],
        "second_opt_screening_total": result["screening_total"],
        "second_opt_resource_residual": result["resource_residual"],
        "second_opt_normalized_objective": result["normalized_objective"],
        "second_opt_absolute_objective": result["absolute_objective"],
        "second_opt_search_agreement": result["search_agreement"],
        "second_opt_method": result["method"],
        "second_opt_agreement_absolute_tolerance": result["agreement_absolute_tolerance"],
        "second_opt_agreement_normalized_tolerance": result["agreement_normalized_tolerance"],
        "second_opt_start_count": result["start_count"],
        "second_opt_run_best_scores": json.dumps(result["run_best_scores"], separators=(",", ":")),
        "second_opt_errors": json.dumps(result["errors"], separators=(",", ":")),
        "second_opt_elapsed_seconds": result["elapsed_seconds"],
        "qc_passed": cell["qc"]["passed"],
        "qc_warnings": json.dumps(cell["qc"]["warnings"], separators=(",", ":")),
        "cell_elapsed_seconds": cell["elapsed_seconds"],
    }
    for index, label in enumerate(SCREENING_COLUMNS):
        row[f"screening_resource_weight_{label}"] = context["screening_resource_weights"][index]
        row[f"second_opt_screening_{label}"] = result["screening_rates"][index]
    _put_metrics(row, "second_opt_first", result["phases"]["first"])
    _put_metrics(row, "second_opt_second", result["phases"]["second"])
    return row


AGE_FIELDS = (
    "objective",
    "r0_index",
    "r0",
    "total_index",
    "target_screening_total",
    "pathway",
    "phase",
    "age_index",
    "age_group",
    "population_count",
    "screening_0_19",
    "screening_20_39",
    "screening_40_59",
    "screening_60_plus",
    "weighted_screening_total",
    "cumulative_infection_fraction",
    "cumulative_infections",
    "expected_deaths",
    "expected_yll",
)


def _age_state_rows(cell: dict[str, Any], phase: str, terminal: dict[str, Any]) -> Iterator[dict[str, Any]]:
    identity = cell["identity"]
    context = cell["context"]
    result = cell["second_opt"]
    screening = result["screening_rates"]
    for age_index, age_group in enumerate(context["age_labels"]):
        yield {
            "objective": identity["objective"],
            "r0_index": identity["r0_index"],
            "r0": identity["r0"],
            "total_index": identity["total_index"],
            "target_screening_total": identity["screening_total"],
            "pathway": "second_opt",
            "phase": phase,
            "age_index": age_index,
            "age_group": age_group,
            "population_count": context["population_counts"][age_index],
            "screening_0_19": screening[0],
            "screening_20_39": screening[1],
            "screening_40_59": screening[2],
            "screening_60_plus": screening[3],
            "weighted_screening_total": result["screening_total"],
            "cumulative_infection_fraction": terminal["cumulative_infection_fraction_by_age"][age_index],
            "cumulative_infections": terminal["cumulative_infections_by_age"][age_index],
            "expected_deaths": terminal["expected_deaths_by_age"][age_index],
            "expected_yll": terminal["expected_yll_by_age"][age_index],
        }


def _ordered_cells(settings, cells):
    for key in all_coordinates(settings):
        yield cells[key]


def _summary_rows(settings, cells):
    for cell in _ordered_cells(settings, cells):
        yield _summary_row(cell)


def _age_rows(settings, cells):
    for cell in _ordered_cells(settings, cells):
        phases = cell["second_opt"]["phases"]
        yield from _age_state_rows(cell, "first", phases["first"])
        yield from _age_state_rows(cell, "second_after_screening_withdrawal", phases["second"])


def _shard_manifest(settings) -> dict[str, Any]:
    paths = shard_paths(settings, STAGE)
    digest = hashlib.sha256()
    total_bytes = 0
    for path in paths:
        relative = path.relative_to(PROJECT_ROOT).as_posix()
        size = path.stat().st_size
        total_bytes += size
        digest.update(f"{sha256_file(path)}  {size}  {relative}\n".encode("utf-8"))
    return {"file_count": len(paths), "bytes": total_bytes, "sha256": digest.hexdigest()}


def _input_manifest(settings) -> list[dict[str, Any]]:
    return [
        {
            "name": name,
            "path": path.relative_to(PROJECT_ROOT).as_posix(),
            "bytes": path.stat().st_size,
            "sha256": sha256_file(path),
        }
        for name, path in settings.input_paths.items()
    ]


def aggregate(config_path: str | Path = DEFAULT_CONFIG_PATH) -> dict[str, Any]:
    started = time.perf_counter()
    settings = load_settings(config_path)
    config_digest = sha256_file(settings.config_path)
    source_digest = code_sha256(settings.config_path)
    stage_shards = stage_shard_manifest(settings, STAGE)
    validation_path = settings.output_root / f"{STAGE}_validation.json"
    stage_validation = _validation_record(validation_path, {"valid", "valid_with_warnings"}, settings, STAGE, config_digest, source_digest, stage_shards)
    cells = load_stage_cells(settings, STAGE, config_digest, source_digest)
    expected = set(all_coordinates(settings))
    if set(cells) != expected:
        raise RuntimeError("validated second-opt cells no longer cover the complete configured grid")
    warning_count = sum(cell["qc"]["passed"] is not True for cell in cells.values())
    expected_gate_status = "valid_with_warnings" if warning_count else "valid"
    if stage_validation.get("warning_count") != warning_count or stage_validation.get("status") != expected_gate_status:
        raise RuntimeError("validation gate warning status is inconsistent with the validated cells")

    summary_path = settings.output_root / settings.summary_filename
    age_path = settings.output_root / settings.age_distribution_filename
    summary_count = write_csv_gz_atomic(summary_path, _summary_rows(settings, cells), _summary_fieldnames())
    age_count = write_csv_gz_atomic(age_path, _age_rows(settings, cells), AGE_FIELDS)
    expected_age_count = settings.expected_cell_count * 2 * 8
    if summary_count != settings.expected_cell_count or age_count != expected_age_count:
        raise RuntimeError("aggregate row count does not match the declared output contract")

    metadata = {
        "schema_version": "1.0",
        "study": settings.name,
        "version": settings.version,
        "status": "complete_with_warnings" if warning_count else "complete",
        "region_code": settings.region_code,
        "objectives": list(settings.objectives),
        "r0_values": list(settings.r0_values),
        "screening_totals": list(settings.screening_totals),
        "screening": {
            "group_labels": list(settings.screening.group_labels),
            "model_age_to_screening_group": list(settings.screening.model_age_to_screening_group),
            "weibull_shape": settings.screening.weibull_shape,
            "weibull_scale_days": settings.screening.weibull_scale_days,
        },
        "expected_cell_count": settings.expected_cell_count,
        "second_opt_cell_count": len(cells),
        "second_opt_warning_cell_count": warning_count,
        "cell_elapsed_seconds_total": sum(float(cell["elapsed_seconds"]) for cell in cells.values()),
        "optimization_elapsed_seconds_total": sum(float(cell["second_opt"]["elapsed_seconds"]) for cell in cells.values()),
        "config_sha256": config_digest,
        "code_sha256": source_digest,
        "runtime_versions": runtime_versions(),
        "inputs": _input_manifest(settings),
        "cell_shards": _shard_manifest(settings),
        "validation_gates": {
            STAGE: {
                "path": validation_path.relative_to(settings.output_root).as_posix(),
                "sha256": sha256_file(validation_path),
                "status": stage_validation["status"],
            }
        },
        "artifacts": {
            "summary": {
                "path": summary_path.relative_to(PROJECT_ROOT).as_posix(),
                "rows": summary_count,
                "bytes": summary_path.stat().st_size,
                "sha256": sha256_file(summary_path),
            },
            "age_distributions": {
                "path": age_path.relative_to(PROJECT_ROOT).as_posix(),
                "rows": age_count,
                "bytes": age_path.stat().st_size,
                "sha256": sha256_file(age_path),
            },
        },
        "created_at_utc": datetime.now(timezone.utc).isoformat(),
        "aggregation_elapsed_seconds": time.perf_counter() - started,
    }
    write_json_atomic(settings.output_root / settings.metadata_filename, metadata)
    return metadata


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", default=str(DEFAULT_CONFIG_PATH))
    args = parser.parse_args(argv)
    metadata = aggregate(args.config)
    print(
        f"status={metadata['status']} summary_rows={metadata['artifacts']['summary']['rows']} "
        f"age_rows={metadata['artifacts']['age_distributions']['rows']}",
        flush=True,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())


__all__ = ["AGE_FIELDS", "aggregate", "main"]
