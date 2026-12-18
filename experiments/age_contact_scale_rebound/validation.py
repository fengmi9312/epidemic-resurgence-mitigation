"""Validate saved age-contact-scale results without recomputing the grid."""

from __future__ import annotations

import argparse
import csv
from datetime import datetime, timezone
import json
from pathlib import Path

import numpy as np

from src.epidemiology import effective_reproduction_number

from .artifacts import EXAMPLE_CSV, EXAMPLE_METADATA, EXAMPLE_VALIDATION, GRID_CSV, GRID_METADATA, GRID_VALIDATION, OUTPUT_ROOT, code_sha256, input_receipts, receipt, sha256_file, write_json
from .model import CONTACT_SCALES, EXAMPLE_BASE_R0, EXAMPLE_CONTACT_SCALE, EXAMPLE_LIFT_DAY, R0_VALUES, SCHEMA_VERSION, STUDY, Reference, build_reference


def _read_csv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def _float(row: dict[str, str], field: str) -> float:
    value = float(row[field])
    if not np.isfinite(value):
        raise ValueError(f"{field} is not finite")
    return value


def _age_values(row: dict[str, str], prefix: str) -> np.ndarray:
    return np.array([_float(row, f"{prefix}_age_{age}_fraction") for age in range(8)])


def _common_errors(reference: Reference, metadata: dict, artifact: str, path: Path, rows: int) -> list[str]:
    errors = []
    if (metadata.get("schema_version"), metadata.get("study"), metadata.get("artifact"), metadata.get("status")) != (SCHEMA_VERSION, STUDY, artifact, "complete"):
        errors.append("metadata identity or completion status differs from the declared contract")
    try:
        if metadata.get("result") != receipt(path, rows):
            errors.append("CSV result receipt differs in path, rows, bytes, or SHA-256")
        if metadata.get("code_sha256") != code_sha256(reference.settings):
            errors.append("scientific-code SHA-256 differs from the current checkout")
        if metadata.get("input_receipts") != input_receipts(reference.settings):
            errors.append("input-data receipts differ from the current inputs")
        if metadata.get("age_labels") != list(reference.context.mixing.age_labels) or not np.allclose(np.asarray(metadata.get("population_weights"), dtype=float), reference.context.population_weights, rtol=0.0, atol=1e-14):
            errors.append("United States age labels or population weights differ")
    except Exception as exception:
        errors.append(f"could not verify provenance: {type(exception).__name__}: {exception}")
    return errors


def _record(artifact: str, path: Path, rows: int, errors: list[str]) -> dict[str, object]:
    return {
        "schema_version": SCHEMA_VERSION,
        "study": STUDY,
        "artifact": artifact,
        "status": "valid" if not errors else "invalid",
        "rows": rows,
        "error_count": len(errors),
        "errors": errors,
        "result_sha256": sha256_file(path) if path.is_file() else None,
        "validated_at_utc": datetime.now(timezone.utc).isoformat(),
    }


def validate_grid(reference: Reference, output_root: Path = OUTPUT_ROOT) -> dict[str, object]:
    path = output_root / GRID_CSV
    errors: list[str] = []
    try:
        rows = _read_csv(path)
        metadata = json.loads((output_root / GRID_METADATA).read_text(encoding="utf-8"))
    except Exception as exception:
        rows, metadata = [], {}
        errors.append(f"cannot read grid artifacts: {type(exception).__name__}: {exception}")
    if len(rows) != len(R0_VALUES) * len(CONTACT_SCALES):
        errors.append(f"grid has {len(rows)} rather than 10201 rows")
    parameters = reference.context.open_parameters
    transmission_at_one = reference.transmission_at_r0_one
    effective = np.asarray(parameters.effective_infectiousness, dtype=float)
    initial = reference.context.initial_state
    initial_cumulative = np.asarray(initial.total) - np.asarray(initial.susceptible)
    memory = np.asarray(parameters.memory_term, dtype=float)
    weights = reference.context.population_weights
    for position, row in enumerate(rows):
        try:
            r0_index, scale_index = divmod(position, len(CONTACT_SCALES))
            if r0_index >= len(R0_VALUES) or (int(row["r0_index"]), int(row["scale_index"])) != (r0_index, scale_index):
                errors.append(f"grid row {position} has incorrect indices or order")
                continue
            r0, scale = _float(row, "base_r0"), _float(row, "contact_scale")
            if not np.isclose(r0, R0_VALUES[r0_index], rtol=0.0, atol=1e-12) or not np.isclose(scale, CONTACT_SCALES[scale_index], rtol=0.0, atol=1e-12):
                errors.append(f"grid row {position} has incorrect coordinates")
            if not np.isclose(_float(row, "contact_reduction"), 1.0 - scale, rtol=0.0, atol=1e-12) or not np.isclose(_float(row, "npi_on_r0"), r0 * scale, rtol=0.0, atol=1e-12):
                errors.append(f"grid row {position} has incorrect contact scaling")
            first, second = _age_values(row, "first_final"), _age_values(row, "second_final")
            if np.any(first < initial_cumulative - 1e-10) or np.any(second < first - 1e-10) or np.any(second > 1.0 + 1e-10):
                errors.append(f"grid row {position} violates physical final-state bounds")
            if not np.isclose(_float(row, "first_final_fraction"), weights @ first, rtol=0.0, atol=1e-11) or not np.isclose(_float(row, "second_final_fraction"), weights @ second, rtol=0.0, atol=1e-11):
                errors.append(f"grid row {position} has incorrect population-weighted totals")
            on_transmission = r0 * scale * transmission_at_one
            off_transmission = r0 * transmission_at_one
            first_force = on_transmission @ (effective * (first - np.asarray(initial.removed)) + memory)
            second_force = off_transmission @ (effective * (second - first))
            first_residual = first - np.asarray(initial.total) + np.asarray(initial.susceptible) * np.exp(-first_force)
            second_residual = second - np.asarray(initial.total) + (np.asarray(initial.total) - first) * np.exp(-second_force)
            if np.max(np.abs(first_residual)) > 2e-8 or np.max(np.abs(second_residual)) > 2e-8:
                errors.append(f"grid row {position} fails a final-size equation")
            rt = effective_reproduction_number(np.asarray(initial.total) - first, off_transmission, effective)
            if not np.isclose(_float(row, "reopened_rt_at_first_final"), rt, rtol=0.0, atol=1e-10):
                errors.append(f"grid row {position} has incorrect post-lift effective R")
        except Exception as exception:
            errors.append(f"cannot validate grid row {position}: {type(exception).__name__}: {exception}")
    if metadata.get("grid", {}).get("coordinates") != len(R0_VALUES) * len(CONTACT_SCALES):
        errors.append("metadata grid coordinates differ from the declared 101-by-101 run")
    errors.extend(_common_errors(reference, metadata, "final_state_grid", path, len(rows)))
    record = _record("final_state_grid", path, len(rows), errors)
    write_json(output_root / GRID_VALIDATION, record)
    return record


def validate_example(reference: Reference, output_root: Path = OUTPUT_ROOT) -> dict[str, object]:
    path = output_root / EXAMPLE_CSV
    errors: list[str] = []
    try:
        rows = _read_csv(path)
        metadata = json.loads((output_root / EXAMPLE_METADATA).read_text(encoding="utf-8"))
    except Exception as exception:
        rows, metadata = [], {}
        errors.append(f"cannot read example artifacts: {type(exception).__name__}: {exception}")
    weights = reference.context.population_weights
    controlled = [row for row in rows if row.get("scenario") == "controlled_then_reopened"]
    no_npi = [row for row in rows if row.get("scenario") == "no_npi"]
    if not controlled or not no_npi or len(controlled) + len(no_npi) != len(rows) or controlled + no_npi != rows:
        errors.append("example scenarios are empty, unknown, or not grouped")
    if metadata.get("scenario_rows") != {"controlled_then_reopened": len(controlled), "no_npi": len(no_npi)} or metadata.get("scenarios") != ["controlled_then_reopened", "no_npi"]:
        errors.append("scenario row counts or labels differ from metadata")
    try:
        lift_day = int(metadata["lift_day"])
        horizon = int(metadata["time_horizon_days"])
        if float(metadata["lift_day"]) != EXAMPLE_LIFT_DAY:
            errors.append("example withdrawal must occur exactly on day 210")
        if metadata.get("base_r0") != EXAMPLE_BASE_R0 or metadata.get("contact_scale") != EXAMPLE_CONTACT_SCALE:
            errors.append("example reproduction number or contact scale differs from the declared case")
        lift = [i for i, row in enumerate(controlled) if row["event"] == "npi_lift"]
        off_start = [i for i, row in enumerate(controlled) if row["event"] == "npi_off_start"]
        if len(lift) != 1 or len(off_start) != 1 or off_start[0] != lift[0] + 1:
            errors.append("example has no unique adjacent lift and post-lift rows")
        else:
            on, off = controlled[lift[0]], controlled[off_start[0]]
            if _float(on, "time_days") != lift_day or _float(off, "time_days") != lift_day or on["phase"] != "npi_on" or off["phase"] != "npi_off":
                errors.append("lift time or phase is inconsistent")
            if not np.allclose(_age_values(on, "cumulative_infection"), _age_values(off, "cumulative_infection"), rtol=0.0, atol=1e-14) or not np.allclose(_age_values(on, "infectious"), _age_values(off, "infectious"), rtol=0.0, atol=1e-14):
                errors.append("state is discontinuous at NPI lifting")
            if not np.isclose(_float(on, "cumulative_infection_fraction"), float(metadata["cumulative_at_lift_fraction"]), rtol=0.0, atol=1e-12) or not np.isclose(_float(on, "infectious_fraction"), float(metadata["infectious_at_lift_fraction"]), rtol=0.0, atol=1e-12):
                errors.append("reported at-lift state differs from the trajectory")
            if _float(on, "infectious_fraction") <= 0.0 or float(metadata["reopened_rt_at_lift"]) <= 1.0:
                errors.append("lift has no residual infection or no supercritical reopened state")
        for scenario, group in (("controlled", controlled), ("no_npi", no_npi)):
            time_values = np.array([_float(row, "time_days") for row in group])
            cumulative = np.array([_float(row, "cumulative_infection_fraction") for row in group])
            if time_values[0] != 0.0 or time_values[-1] != horizon or np.any(np.diff(time_values) < 0.0) or np.any(np.diff(cumulative) < -1e-10):
                errors.append(f"{scenario} time or cumulative infections are inconsistent")
            for row in group:
                age_cumulative = _age_values(row, "cumulative_infection")
                age_infectious = _age_values(row, "infectious")
                if np.any(age_cumulative < -1e-12) or np.any(age_cumulative > 1.0 + 1e-12) or np.any(age_infectious < -1e-12) or np.any(age_infectious > age_cumulative + 1e-12):
                    errors.append(f"{scenario} row has invalid age-specific cumulative or infectious fractions")
                if not np.isclose(_float(row, "cumulative_infection_fraction"), weights @ age_cumulative, rtol=0.0, atol=1e-11) or not np.isclose(_float(row, "infectious_fraction"), weights @ age_infectious, rtol=0.0, atol=1e-11):
                    errors.append(f"{scenario} row has incorrect population-weighted totals")
        if not np.allclose([_float(controlled[0], "cumulative_infection_fraction"), _float(controlled[0], "infectious_fraction")], [_float(no_npi[0], "cumulative_infection_fraction"), _float(no_npi[0], "infectious_fraction")], rtol=0.0, atol=1e-14):
            errors.append("controlled and no-NPI paths do not share the initial state")
        if controlled[-1]["event"] != "operational_second_final" or no_npi[-1]["event"] != "no_npi_horizon":
            errors.append("trajectory ending events are missing")
        if abs(_float(controlled[-1], "cumulative_infection_fraction") - float(metadata["predicted_npi_off_final_from_lift_fraction"])) > 0.001 + 1e-10:
            errors.append("post-lift trajectory does not approach its continuation-predicted final state")
        if not np.isclose(_float(no_npi[-1], "cumulative_infection_fraction"), float(metadata["no_npi_final_fraction"]), rtol=0.0, atol=1e-12):
            errors.append("no-NPI trajectory differs from metadata")
    except Exception as exception:
        errors.append(f"cannot validate example rows: {type(exception).__name__}: {exception}")
    errors.extend(_common_errors(reference, metadata, "withdrawal_example", path, len(rows)))
    record = _record("withdrawal_example", path, len(rows), errors)
    write_json(output_root / EXAMPLE_VALIDATION, record)
    return record


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", choices=("all", "grid", "example"), default="all")
    args = parser.parse_args()
    reference = build_reference()
    records = []
    for stage, validate in (("grid", validate_grid), ("example", validate_example)):
        if args.stage in ("all", stage):
            record = validate(reference)
            records.append(record)
            print(f"{stage}={record['status']} rows={record['rows']} errors={record['error_count']}")
    return 1 if any(record["error_count"] for record in records) else 0


if __name__ == "__main__":
    raise SystemExit(main())


__all__ = ["validate_example", "validate_grid"]
