"""Compute only the 101 by 101 single-group final-state grid."""

from __future__ import annotations

from datetime import datetime, timezone
import logging
import time
from typing import Any

from .artifacts import GRID_FILENAME, GRID_METADATA_FILENAME, LOG_ROOT, OUTPUT_ROOT, PER_100K, artifact_receipt, code_sha256, runtime_record, write_csv, write_json
from .model import SETTINGS, two_phase_final_states


def build_grid_rows() -> list[dict[str, Any]]:
    rows = []
    for r0_index, base_r0 in enumerate(SETTINGS.r0_values):
        for control_index, control_strength in enumerate(SETTINGS.control_values):
            result = two_phase_final_states(base_r0, control_strength, SETTINGS.initial_infected_fraction)
            rows.append(
                {
                    "r0_index": r0_index,
                    "base_r0": result.base_r0,
                    "control_index": control_index,
                    "control_strength": result.control_strength,
                    "controlled_r0": result.controlled_r0,
                    "first_final_fraction": result.first_final_fraction,
                    "second_final_fraction": result.second_final_fraction,
                    "second_increment_fraction": result.second_increment_fraction,
                    "first_final_infections_per_100k": PER_100K * result.first_final_fraction,
                    "second_final_infections_per_100k": PER_100K * result.second_final_fraction,
                    "second_increment_infections_per_100k": PER_100K * result.second_increment_fraction,
                    "reopened_rt_at_first_final": result.reopened_rt_at_first_final,
                    "second_wave_possible": result.second_wave_possible,
                }
            )
    return rows


def run_grid() -> dict[str, Any]:
    OUTPUT_ROOT.mkdir(parents=True, exist_ok=True)
    LOG_ROOT.mkdir(parents=True, exist_ok=True)
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s %(levelname)s %(message)s",
        handlers=[logging.FileHandler(LOG_ROOT / "grid.log", encoding="utf-8"), logging.StreamHandler()],
        force=True,
    )
    started = time.perf_counter()
    logging.info("computing %d x %d final-state grid", SETTINGS.r0_count, SETTINGS.control_count)
    rows = build_grid_rows()
    result_path = OUTPUT_ROOT / GRID_FILENAME
    write_csv(result_path, rows)
    metadata = {
        "schema_version": "3.0",
        "status": "complete",
        "study": SETTINGS.name,
        "artifact": "final_state_grid",
        "created_at_utc": datetime.now(timezone.utc).isoformat(),
        "elapsed_seconds": time.perf_counter() - started,
        "initial_infected_fraction": SETTINGS.initial_infected_fraction,
        "controlled_reproduction_number": "R_controlled = R0 * (1 - control_strength)",
        "second_final": "cumulative across both phases; largest branch conditional on infinitesimal residual infection or reintroduction",
        "grid": {
            "r0": {"start": SETTINGS.r0_start, "stop": SETTINGS.r0_stop, "count": SETTINGS.r0_count},
            "control_strength": {"start": SETTINGS.control_start, "stop": SETTINGS.control_stop, "count": SETTINGS.control_count},
            "coordinates": len(rows),
        },
        "code_sha256": code_sha256(),
        "runtime": runtime_record(),
        "result": artifact_receipt(result_path, len(rows)),
    }
    write_json(OUTPUT_ROOT / GRID_METADATA_FILENAME, metadata)
    logging.info("wrote %d grid rows", len(rows))
    return metadata


def main() -> int:
    metadata = run_grid()
    print(f"{metadata['result']['path']} ({metadata['result']['rows']} rows)")
    print((OUTPUT_ROOT / GRID_METADATA_FILENAME).as_posix())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())


__all__ = ["build_grid_rows", "run_grid"]
