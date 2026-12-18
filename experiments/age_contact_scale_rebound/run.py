"""Run the 101-by-101 contact-scale grid and finite-day lift example locally."""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import logging
from pathlib import Path
import time

from .artifacts import EXAMPLE_CSV, EXAMPLE_METADATA, GRID_CSV, GRID_METADATA, LOG_ROOT, OUTPUT_ROOT, code_sha256, input_receipts, receipt, write_csv, write_json
from .model import CONTACT_SCALES, EXAMPLE_BASE_R0, EXAMPLE_CONTACT_SCALE, R0_VALUES, SCHEMA_VERSION, STUDY, Reference, build_reference, grid_row, simulate_example


def _provenance(reference: Reference, artifact: str) -> dict[str, object]:
    return {
        "schema_version": SCHEMA_VERSION,
        "study": STUDY,
        "artifact": artifact,
        "status": "complete",
        "created_at_utc": datetime.now(timezone.utc).isoformat(),
        "code_sha256": code_sha256(reference.settings),
        "source_config": reference.settings.config_path.relative_to(OUTPUT_ROOT.parents[1]).as_posix(),
        "input_receipts": input_receipts(reference.settings),
        "region_code": reference.settings.region_code,
        "contact_variant": reference.settings.contact_variant,
        "age_labels": list(reference.context.mixing.age_labels),
        "population_weights": reference.context.population_weights.tolist(),
        "time_step_days": reference.settings.model.time_step_days,
        "weibull_shape": reference.settings.model.weibull_shape,
        "weibull_scale_days": reference.settings.model.weibull_scale_days,
        "initial_infection_fraction_by_age": reference.context.model.cumulative_infections.tolist(),
        "reference_r0_at_k1": reference.context.reference_r0_at_k1,
        "reference_transmission_scale_at_r0_one": reference.context.transmission_scale,
    }


def compute_grid_rows(reference: Reference, r0_values=R0_VALUES, contact_scales=CONTACT_SCALES) -> list[dict[str, object]]:
    """Compute explicitly supplied coordinates without writing partial artifacts."""
    return [grid_row(reference, i, j, float(base_r0), float(scale)) for i, base_r0 in enumerate(r0_values) for j, scale in enumerate(contact_scales)]


def run_grid(reference: Reference) -> dict[str, object]:
    started = time.perf_counter()
    rows = compute_grid_rows(reference)
    path = OUTPUT_ROOT / GRID_CSV
    write_csv(path, rows)
    record = _provenance(reference, "final_state_grid")
    record.update({
        "grid": {"r0_start": 1.0, "r0_stop": 11.0, "r0_count": len(R0_VALUES), "contact_scale_start": 0.0, "contact_scale_stop": 1.0, "contact_scale_count": len(CONTACT_SCALES), "coordinates": len(rows)},
        "npi_on_contact_matrix": "contact_scale * reciprocal United States baseline contact matrix",
        "npi_off_contact_matrix": "reciprocal United States baseline contact matrix",
        "post_lift_seed_contract": "largest zero-seed branch conditional on infinitesimal reintroduction after terminal NPI-on state; not spontaneous rebound",
        "result": receipt(path, len(rows)),
        "elapsed_seconds": time.perf_counter() - started,
    })
    write_json(OUTPUT_ROOT / GRID_METADATA, record)
    logging.info("wrote %d grid rows in %.1f seconds", len(rows), record["elapsed_seconds"])
    return record


def run_example(reference: Reference) -> dict[str, object]:
    started = time.perf_counter()
    example = simulate_example(reference)
    path = OUTPUT_ROOT / EXAMPLE_CSV
    write_csv(path, example.rows)
    record = _provenance(reference, "withdrawal_example")
    record.update({
        "base_r0": EXAMPLE_BASE_R0,
        "contact_scale": EXAMPLE_CONTACT_SCALE,
        "contact_reduction": 1.0 - EXAMPLE_CONTACT_SCALE,
        "lift_day": example.lift_day,
        "time_horizon_days": example.time_horizon_days,
        "scenario_rows": example.scenario_rows,
        "scenarios": ["controlled_then_reopened", "no_npi"],
        "continued_npi_on_final_fraction": example.continued_npi_on_final_fraction,
        "cumulative_at_lift_fraction": example.cumulative_at_lift_fraction,
        "infectious_at_lift_fraction": example.infectious_at_lift_fraction,
        "predicted_npi_off_final_from_lift_fraction": example.predicted_npi_off_final_from_lift_fraction,
        "asymptotic_npi_off_final_fraction": example.asymptotic_npi_off_final_fraction,
        "reopened_rt_at_lift": example.reopened_rt_at_lift,
        "no_npi_final_fraction": example.no_npi_final_fraction,
        "lift_rule": "fixed withdrawal on day 210; preserve the infectious population and infection-age history without reseeding",
        "terminal_rule": "first integer post-lift day with gap to continuation-predicted final <= 0.001 and infectious fraction <= 0.00002; allows finite-time-step discrepancy",
        "result": receipt(path, len(example.rows)),
        "elapsed_seconds": time.perf_counter() - started,
    })
    write_json(OUTPUT_ROOT / EXAMPLE_METADATA, record)
    logging.info("wrote %d example rows; lift day %d; horizon day %d; %.1f seconds", len(example.rows), example.lift_day, example.time_horizon_days, record["elapsed_seconds"])
    return record


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", choices=("all", "grid", "example"), default="all")
    args = parser.parse_args()
    LOG_ROOT.mkdir(parents=True, exist_ok=True)
    logging.basicConfig(filename=LOG_ROOT / "run.log", level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    reference = build_reference()
    if args.stage in ("all", "grid"):
        grid = run_grid(reference)
        print(f"{grid['result']['path']} ({grid['result']['rows']} rows)")
    if args.stage in ("all", "example"):
        example = run_example(reference)
        print(f"{example['result']['path']} ({example['result']['rows']} rows; lift day {example['lift_day']})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())


__all__ = ["compute_grid_rows", "run_example", "run_grid"]
