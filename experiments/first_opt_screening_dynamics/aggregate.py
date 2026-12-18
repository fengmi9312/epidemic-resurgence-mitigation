"""Stream validated first-opt screening shards into analysis-ready tables."""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
from typing import Any, Iterator

from .configuration import DEFAULT_CONFIG_PATH, OBJECTIVES, PROJECT_ROOT, code_sha256, load_settings, runtime_versions
from .io import sha256_file, write_csv_gz_atomic, write_json_atomic
from .storage import all_coordinates, canonical_sha256, load_stage_cells, shard_paths, stage_shard_manifest


SCREENING_COLUMNS = ("0_19", "20_39", "40_59", "60_plus")


def _validation_record(path: Path, accepted: set[str], settings, stage: str, config_digest: str, source_digest: str, current_shards: dict[str, Any]) -> dict[str, Any]:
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
        "shards": current_shards,
    }
    if any(value.get(name) != expected_value for name, expected_value in expected.items()):
        raise RuntimeError(f"validation gate is stale or incompatible: {path}")
    return value


def _metric_fields(prefix: str) -> list[str]:
    return [f"{prefix}_{objective}_{scale}" for objective in OBJECTIVES for scale in ("normalized", "absolute")]


def _summary_fieldnames() -> tuple[str, ...]:
    fields = [
        "objective", "r0_index", "r0", "total_index", "target_screening_total", "achieved_r0", "transmission_scale",
        "screening_weibull_shape", "screening_weibull_scale_days",
    ]
    fields.extend(f"screening_resource_weight_{label}" for label in SCREENING_COLUMNS)
    fields.extend(f"first_opt_screening_{label}" for label in SCREENING_COLUMNS)
    fields.extend(["first_opt_screening_total", "first_opt_search_agreement", "first_opt_method", "first_opt_elapsed_seconds"])
    fields.extend(_metric_fields("first_opt_first"))
    fields.extend(_metric_fields("first_opt_second"))
    fields.extend([
        "vaccination_status", "vaccination_allocation_interpretation", "vaccination_total_coverage_equivalent", "vaccination_total_equivalent_dose_count",
        "vaccination_rt_before", "vaccination_rt_after", "vaccination_search_agreement", "vaccination_elapsed_seconds",
    ])
    fields.extend(_metric_fields("vaccination_second"))
    fields.extend(f"buffer_screening_{label}" for label in SCREENING_COLUMNS)
    fields.extend([
        "buffer_screening_total",
        "buffer_rt_before", "buffer_rt_after", "buffer_search_agreement", "buffer_secondary_selection_agreement", "buffer_selection_agreement", "buffer_retry_used", "buffer_method", "buffer_elapsed_seconds",
        "buffer_selected_primary_gap_normalized",
    ])
    fields.extend(_metric_fields("buffer_second"))
    fields.extend(_metric_fields("buffer_third"))
    fields.extend(["qc_passed", "qc_warnings", "fixed_cell_elapsed_seconds", "continuation_cell_elapsed_seconds"])
    return tuple(fields)


def _put_metrics(row: dict[str, Any], prefix: str, terminal: dict[str, Any]) -> None:
    for objective in OBJECTIVES:
        row[f"{prefix}_{objective}_normalized"] = terminal["normalized_totals"][objective]
        row[f"{prefix}_{objective}_absolute"] = terminal["absolute_totals"][objective]


def _summary_row(fixed: dict[str, Any], continuation: dict[str, Any]) -> dict[str, Any]:
    identity = fixed["identity"]
    context = fixed["context"]
    first = fixed["first_opt"]
    vaccination = continuation["minimum_vaccination"]
    buffer = continuation["buffer_screening"]
    warnings = [*fixed["qc"]["warnings"], *continuation["qc"]["warnings"]]
    row: dict[str, Any] = {
        "objective": identity["objective"],
        "r0_index": identity["r0_index"],
        "r0": identity["r0"],
        "total_index": identity["total_index"],
        "target_screening_total": identity["screening_total"],
        "achieved_r0": context["achieved_r0"],
        "transmission_scale": context["transmission_scale"],
        "screening_weibull_shape": context["screening_weibull_shape"],
        "screening_weibull_scale_days": context["screening_weibull_scale_days"],
        "first_opt_screening_total": first["screening_total"],
        "first_opt_search_agreement": first["search_agreement"],
        "first_opt_method": first["method"],
        "first_opt_elapsed_seconds": first["elapsed_seconds"],
        "vaccination_status": vaccination["status"],
        "vaccination_allocation_interpretation": vaccination["allocation_interpretation"],
        "vaccination_total_coverage_equivalent": vaccination["total_coverage_equivalent"],
        "vaccination_total_equivalent_dose_count": vaccination["total_equivalent_dose_count"],
        "vaccination_rt_before": vaccination["rt_before_vaccination"],
        "vaccination_rt_after": vaccination["rt_after_vaccination"],
        "vaccination_search_agreement": vaccination["search_agreement"],
        "vaccination_elapsed_seconds": vaccination["elapsed_seconds"],
        "buffer_screening_total": buffer["screening_total"],
        "buffer_rt_before": buffer["rt_before_buffer"],
        "buffer_rt_after": buffer["rt_after_buffer"],
        "buffer_search_agreement": buffer["search_agreement"],
        "buffer_secondary_selection_agreement": buffer["secondary_selection_agreement"],
        "buffer_selection_agreement": buffer["selection_agreement"],
        "buffer_retry_used": buffer["retry_used"],
        "buffer_method": buffer["method"],
        "buffer_elapsed_seconds": buffer["elapsed_seconds"],
        "buffer_selected_primary_gap_normalized": buffer["selected_primary_gap_normalized"],
        "qc_passed": not warnings,
        "qc_warnings": json.dumps(warnings, separators=(",", ":")),
        "fixed_cell_elapsed_seconds": fixed["elapsed_seconds"],
        "continuation_cell_elapsed_seconds": continuation["elapsed_seconds"],
    }
    for index, label in enumerate(SCREENING_COLUMNS):
        row[f"screening_resource_weight_{label}"] = context["screening_resource_weights"][index]
        row[f"first_opt_screening_{label}"] = first["screening_rates"][index]
        row[f"buffer_screening_{label}"] = buffer["screening_rates"][index]
    _put_metrics(row, "first_opt_first", first["phases"]["first"])
    _put_metrics(row, "first_opt_second", first["phases"]["second"])
    _put_metrics(row, "vaccination_second", vaccination["phases"]["second"])
    _put_metrics(row, "buffer_second", buffer["phases"]["second"])
    _put_metrics(row, "buffer_third", buffer["phases"]["third"])
    return row


AGE_FIELDS = (
    "objective", "r0_index", "r0", "total_index", "target_screening_total", "pathway", "phase",
    "age_index", "age_group", "population_count", "screening_0_19", "screening_20_39", "screening_40_59", "screening_60_plus",
    "weighted_screening_total", "vaccination_coverage_equivalent", "effective_protection_fraction",
    "cumulative_infection_fraction", "cumulative_infections", "expected_deaths", "expected_yll",
)


def _age_state_rows(fixed: dict[str, Any], pathway: str, phase: str, terminal: dict[str, Any], *, screening=None, screening_total=None, vaccination=None, protection=None) -> Iterator[dict[str, Any]]:
    identity = fixed["identity"]
    context = fixed["context"]
    for age_index, age_group in enumerate(context["age_labels"]):
        yield {
            "objective": identity["objective"],
            "r0_index": identity["r0_index"],
            "r0": identity["r0"],
            "total_index": identity["total_index"],
            "target_screening_total": identity["screening_total"],
            "pathway": pathway,
            "phase": phase,
            "age_index": age_index,
            "age_group": age_group,
            "population_count": context["population_counts"][age_index],
            "screening_0_19": "" if screening is None else screening[0],
            "screening_20_39": "" if screening is None else screening[1],
            "screening_40_59": "" if screening is None else screening[2],
            "screening_60_plus": "" if screening is None else screening[3],
            "weighted_screening_total": "" if screening_total is None else screening_total,
            "vaccination_coverage_equivalent": "" if vaccination is None else vaccination[age_index],
            "effective_protection_fraction": "" if protection is None else protection[age_index],
            "cumulative_infection_fraction": terminal["cumulative_infection_fraction_by_age"][age_index],
            "cumulative_infections": terminal["cumulative_infections_by_age"][age_index],
            "expected_deaths": terminal["expected_deaths_by_age"][age_index],
            "expected_yll": terminal["expected_yll_by_age"][age_index],
        }


def _ordered_pairs(settings, fixed_cells, continuation_cells):
    for key in all_coordinates(settings):
        fixed = fixed_cells[key]
        continuation = continuation_cells[key]
        if fixed.get("identity") != continuation.get("identity") or continuation.get("fixed_cell_sha256") != canonical_sha256(fixed):
            raise RuntimeError(f"fixed/continuation lineage mismatch for coordinate {key}")
        yield fixed, continuation


def _summary_rows(settings, fixed_cells, continuation_cells):
    for fixed, continuation in _ordered_pairs(settings, fixed_cells, continuation_cells):
        yield _summary_row(fixed, continuation)


def _age_rows(settings, fixed_cells, continuation_cells):
    for fixed, continuation in _ordered_pairs(settings, fixed_cells, continuation_cells):
        first = fixed["first_opt"]
        vaccination = continuation["minimum_vaccination"]
        buffer = continuation["buffer_screening"]
        yield from _age_state_rows(fixed, "first_opt", "first", first["phases"]["first"], screening=first["screening_rates"], screening_total=first["screening_total"])
        yield from _age_state_rows(fixed, "first_opt", "second_after_withdrawal", first["phases"]["second"], screening=first["screening_rates"], screening_total=first["screening_total"])
        yield from _age_state_rows(fixed, "minimum_vaccination", "second_after_reopening", vaccination["phases"]["second"], vaccination=vaccination["coverage_equivalent_by_age"], protection=vaccination["effective_protection_by_age"])
        yield from _age_state_rows(fixed, "buffer_screening", "second_under_buffer", buffer["phases"]["second"], screening=buffer["screening_rates"], screening_total=buffer["screening_total"])
        yield from _age_state_rows(fixed, "buffer_screening", "third_after_withdrawal", buffer["phases"]["third"], screening=buffer["screening_rates"], screening_total=buffer["screening_total"])


def _shard_manifest(settings) -> dict[str, Any]:
    paths = [*shard_paths(settings, "fixed"), *shard_paths(settings, "continuation")]
    digest = hashlib.sha256()
    total_bytes = 0
    for path in paths:
        relative = path.relative_to(PROJECT_ROOT).as_posix()
        size = path.stat().st_size
        total_bytes += size
        digest.update(f"{sha256_file(path)}  {size}  {relative}\n".encode("utf-8"))
    return {"file_count": len(paths), "bytes": total_bytes, "sha256": digest.hexdigest()}


def aggregate(config_path: str | Path = DEFAULT_CONFIG_PATH) -> dict[str, Any]:
    settings = load_settings(config_path)
    config_digest = sha256_file(settings.config_path)
    source_digest = code_sha256(settings.config_path)
    fixed_shards = stage_shard_manifest(settings, "fixed")
    continuation_shards = stage_shard_manifest(settings, "continuation")
    fixed_validation = _validation_record(settings.output_root / "fixed_validation.json", {"valid", "valid_with_warnings"}, settings, "fixed", config_digest, source_digest, fixed_shards)
    continuation_validation = _validation_record(settings.output_root / "continuation_validation.json", {"valid", "valid_with_warnings"}, settings, "continuation", config_digest, source_digest, continuation_shards)
    fixed_cells = load_stage_cells(settings, "fixed", config_digest, source_digest)
    continuation_cells = load_stage_cells(settings, "continuation", config_digest, source_digest)
    expected = set(all_coordinates(settings))
    if set(fixed_cells) != expected or set(continuation_cells) != expected:
        raise RuntimeError("validated stage cells no longer cover the complete configured grid")

    summary_path = settings.output_root / settings.summary_filename
    age_path = settings.output_root / settings.age_distribution_filename
    summary_count = write_csv_gz_atomic(summary_path, _summary_rows(settings, fixed_cells, continuation_cells), _summary_fieldnames())
    age_count = write_csv_gz_atomic(age_path, _age_rows(settings, fixed_cells, continuation_cells), AGE_FIELDS)
    expected_age_count = settings.expected_cell_count * 5 * len(next(iter(fixed_cells.values()))["context"]["age_labels"])
    if summary_count != settings.expected_cell_count or age_count != expected_age_count:
        raise RuntimeError("aggregate row count does not match the declared output contract")

    fixed_warning_count = sum(cell["qc"]["passed"] is not True for cell in fixed_cells.values())
    continuation_warning_count = sum(cell["qc"]["passed"] is not True for cell in continuation_cells.values())
    warning_count = fixed_warning_count + continuation_warning_count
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
            "bounds": [list(bound) for bound in settings.screening.bounds],
            "weibull_shape": settings.screening.weibull_shape,
            "weibull_scale_days": settings.screening.weibull_scale_days,
        },
        "expected_cell_count": settings.expected_cell_count,
        "fixed_cell_count": len(fixed_cells),
        "continuation_cell_count": len(continuation_cells),
        "fixed_warning_cell_count": fixed_warning_count,
        "continuation_warning_cell_count": continuation_warning_count,
        "config_sha256": config_digest,
        "code_sha256": source_digest,
        "runtime_versions": runtime_versions(),
        "inputs": [
            {"name": name, "path": path.relative_to(PROJECT_ROOT).as_posix(), "bytes": path.stat().st_size, "sha256": sha256_file(path)}
            for name, path in settings.input_paths.items()
        ],
        "cell_shards": _shard_manifest(settings),
        "validation_gates": {
            "fixed": {"path": "fixed_validation.json", "sha256": sha256_file(settings.output_root / "fixed_validation.json"), "status": fixed_validation["status"]},
            "continuation": {"path": "continuation_validation.json", "sha256": sha256_file(settings.output_root / "continuation_validation.json"), "status": continuation_validation["status"]},
        },
        "artifacts": {
            "summary": {"path": summary_path.relative_to(PROJECT_ROOT).as_posix(), "rows": summary_count, "bytes": summary_path.stat().st_size, "sha256": sha256_file(summary_path)},
            "age_distributions": {"path": age_path.relative_to(PROJECT_ROOT).as_posix(), "rows": age_count, "bytes": age_path.stat().st_size, "sha256": sha256_file(age_path)},
        },
        "created_at_utc": datetime.now(timezone.utc).isoformat(),
    }
    write_json_atomic(settings.output_root / settings.metadata_filename, metadata)
    return metadata


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", default=str(DEFAULT_CONFIG_PATH))
    args = parser.parse_args(argv)
    metadata = aggregate(args.config)
    print(f"status={metadata['status']} summary_rows={metadata['artifacts']['summary']['rows']} age_rows={metadata['artifacts']['age_distributions']['rows']}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())


__all__ = ["AGE_FIELDS", "aggregate", "main"]
