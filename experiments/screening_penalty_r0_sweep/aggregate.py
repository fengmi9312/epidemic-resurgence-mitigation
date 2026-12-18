"""Aggregate validated terminal screening-penalty cells over the v6 R0 grid."""

from __future__ import annotations

import csv
from datetime import datetime, timezone
import gzip
import io
import json
import os
from pathlib import Path
import time
from typing import Any, Iterable, Iterator

import numpy as np

from experiments.free_screening_dynamics.model import build_experiment_context
from .configuration import DEFAULT_CONFIG, PHASES, PROJECT_ROOT, code_manifest, code_sha256, input_manifest, load_settings, runtime_versions, sha256_file, writable


CELL_VALIDATION_FILENAME = "cells_validation.json"
PHASE_KEYS = ("first", "second")
RATE_FIELDS = ("screening_0_19", "screening_20_39", "screening_40_59", "screening_60_plus")
METRICS = ("cumulative_infections", "deaths", "yll")

SUMMARY_FIELDS = (
    "r0_index", "r0", "sweep_policy_id", "policy_id", "objective", "strategy", "loss_cap",
    "actual_relative_loss", "constraint_residual", "feasible", "screening_total", *RATE_FIELDS,
    "oldest_resource_share", "penalty_total", "penalty_fairness", "penalty_age", "penalty_first_final",
    *(f"{phase}_{metric}_{scale}" for phase in PHASES for metric in METRICS for scale in ("normalized", "absolute")),
)

PENALTY_FIELDS = (
    "r0_index", "r0", "sweep_policy_id", "policy_id", "objective", "strategy", "loss_cap",
    "penalty", "baseline_penalty", "strategy_penalty", "absolute_reduction", "relative_reduction",
)

AGE_FIELDS = (
    "r0_index", "r0", "sweep_policy_id", "policy_id", "objective", "strategy", "loss_cap",
    "phase", "age_index", "age_group", "population", "cumulative_infection_fraction",
    "cumulative_infections", "expected_deaths", "expected_yll",
)


def _write_json_atomic(path: Path, value: dict[str, Any]) -> None:
    path = writable(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = writable(path.with_name(f".{path.name}.{os.getpid()}.tmp"))
    temporary.write_text(json.dumps(value, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    os.replace(temporary, path)


def _write_csv_gz_atomic(path: Path, rows: Iterable[dict[str, Any]], fields: tuple[str, ...]) -> int:
    path = writable(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = writable(path.with_name(f".{path.name}.{os.getpid()}.tmp"))
    count = 0
    with temporary.open("wb") as raw:
        with gzip.GzipFile(filename="", mode="wb", compresslevel=6, fileobj=raw, mtime=0) as compressed:
            with io.TextIOWrapper(compressed, encoding="utf-8", newline="") as stream:
                writer = csv.DictWriter(stream, fieldnames=fields, extrasaction="raise")
                writer.writeheader()
                for row in rows:
                    writer.writerow(row)
                    count += 1
    os.replace(temporary, path)
    return count


def _write_npz_atomic(path: Path, arrays: dict[str, np.ndarray]) -> None:
    path = writable(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = writable(path.with_name(f".{path.name}.{os.getpid()}.tmp"))
    with temporary.open("wb") as stream:
        np.savez_compressed(stream, **arrays)
    os.replace(temporary, path)


def _cell_path(settings, r0_index: int) -> Path:
    return settings.cell_directory(r0_index) / settings.cell_filename


def cell_manifest(settings, *, require_complete: bool = True) -> dict[str, dict[str, Any]]:
    """Return a bounded manifest for the 101 expected cell files."""
    records: dict[str, dict[str, Any]] = {}
    missing = []
    for r0_index in range(settings.expected_cell_count):
        path = _cell_path(settings, r0_index)
        if not path.is_file():
            missing.append(path.relative_to(settings.output_root).as_posix())
            continue
        relative = path.relative_to(settings.output_root).as_posix()
        records[relative] = {"bytes": path.stat().st_size, "sha256": sha256_file(path)}
    if require_complete and missing:
        raise FileNotFoundError(f"missing {len(missing)} expected cells; first missing: {missing[0]}")
    return records


def load_cells(settings) -> list[dict[str, Any]]:
    cells = []
    for r0_index in range(settings.expected_cell_count):
        path = _cell_path(settings, r0_index)
        value = json.loads(path.read_text(encoding="utf-8"))
        if not isinstance(value, dict):
            raise ValueError(f"cell is not a JSON object: {path}")
        cells.append(value)
    return cells


def _strategy_order(settings) -> dict[str, int]:
    return {name: index for index, name in enumerate(("baseline", *settings.penalties))}


def _ordered_cell_policies(settings, cell: dict[str, Any]) -> list[dict[str, Any]]:
    objective_order = {name: index for index, name in enumerate(settings.objectives)}
    strategy_order = _strategy_order(settings)
    return sorted(
        cell["result"]["policies"],
        key=lambda row: (
            objective_order[row["objective"]],
            strategy_order[row["kind"]],
            -1.0 if row["loss_cap"] is None else float(row["loss_cap"]),
        ),
    )


def ordered_policies(settings, cells: list[dict[str, Any]]) -> Iterator[tuple[int, float, dict[str, Any]]]:
    for r0_index, cell in enumerate(cells):
        r0 = settings.r0_values[r0_index]
        yield from ((r0_index, r0, policy) for policy in _ordered_cell_policies(settings, cell))


def _sweep_policy_id(r0: float, policy: dict[str, Any]) -> str:
    return f"r0_{int(round(10.0 * r0)):03d}/{policy['policy_id']}"


def _loss_cap(policy: dict[str, Any]) -> float | None:
    return None if policy["loss_cap"] is None else float(policy["loss_cap"])


def _optional_float(value: Any) -> float | None:
    return None if value is None else float(value)


def summary_rows(settings, cells: list[dict[str, Any]]) -> Iterator[dict[str, Any]]:
    for r0_index, cell in enumerate(cells):
        r0 = settings.r0_values[r0_index]
        context = build_experiment_context(settings.base, r0)
        for policy in _ordered_cell_policies(settings, cell):
            evaluation = policy["evaluation"]
            rates = np.asarray(policy["screening_rates"], dtype=float)
            total = float(evaluation["screening_total"])
            row: dict[str, Any] = {
                "r0_index": r0_index,
                "r0": r0,
                "sweep_policy_id": _sweep_policy_id(r0, policy),
                "policy_id": policy["policy_id"],
                "objective": policy["objective"],
                "strategy": policy["kind"],
                "loss_cap": _loss_cap(policy),
                "actual_relative_loss": float(policy["actual_relative_loss"]),
                "constraint_residual": float(policy["constraint_residual"]),
                "feasible": bool(policy["feasible"]),
                "screening_total": total,
                "oldest_resource_share": None if policy["penalties"]["fairness"] is None else float(context.screening_resource_weights[-1] * rates[-1] / total),
            }
            row.update({field: float(value) for field, value in zip(RATE_FIELDS, rates, strict=True)})
            row.update({f"penalty_{name}": _optional_float(policy["penalties"][name]) for name in settings.penalties})
            for phase, source_phase in zip(PHASES, PHASE_KEYS, strict=True):
                terminal = evaluation["phases"][source_phase]
                for metric in METRICS:
                    row[f"{phase}_{metric}_normalized"] = float(terminal["normalized_totals"][metric])
                    row[f"{phase}_{metric}_absolute"] = float(terminal["absolute_totals"][metric])
            yield row


def penalty_rows(settings, cells: list[dict[str, Any]]) -> Iterator[dict[str, Any]]:
    for r0_index, cell in enumerate(cells):
        r0 = settings.r0_values[r0_index]
        ordered = _ordered_cell_policies(settings, cell)
        baselines = {policy["objective"]: policy for policy in ordered if policy["kind"] == "baseline"}
        for policy in ordered:
            baseline = baselines[policy["objective"]]
            for penalty in settings.penalties:
                strategy_value = _optional_float(policy["penalties"][penalty])
                baseline_value = _optional_float(baseline["penalties"][penalty])
                reduction = None if baseline_value is None or strategy_value is None else baseline_value - strategy_value
                yield {
                    "r0_index": r0_index,
                    "r0": r0,
                    "sweep_policy_id": _sweep_policy_id(r0, policy),
                    "policy_id": policy["policy_id"],
                    "objective": policy["objective"],
                    "strategy": policy["kind"],
                    "loss_cap": _loss_cap(policy),
                    "penalty": penalty,
                    "baseline_penalty": baseline_value,
                    "strategy_penalty": strategy_value,
                    "absolute_reduction": reduction,
                    "relative_reduction": None if reduction is None or baseline_value == 0 else reduction / baseline_value,
                }


def age_rows(settings, cells: list[dict[str, Any]]) -> Iterator[dict[str, Any]]:
    for r0_index, cell in enumerate(cells):
        r0 = settings.r0_values[r0_index]
        context = build_experiment_context(settings.base, r0)
        for policy in _ordered_cell_policies(settings, cell):
            for phase, source_phase in zip(PHASES, PHASE_KEYS, strict=True):
                terminal = policy["evaluation"]["phases"][source_phase]
                for age_index, age_group in enumerate(context.mixing.age_labels):
                    yield {
                        "r0_index": r0_index,
                        "r0": r0,
                        "sweep_policy_id": _sweep_policy_id(r0, policy),
                        "policy_id": policy["policy_id"],
                        "objective": policy["objective"],
                        "strategy": policy["kind"],
                        "loss_cap": _loss_cap(policy),
                        "phase": phase,
                        "age_index": age_index,
                        "age_group": str(age_group),
                        "population": float(context.population_counts[age_index]),
                        "cumulative_infection_fraction": float(terminal["cumulative_infection_fraction_by_age"][age_index]),
                        "cumulative_infections": float(terminal["cumulative_infections_by_age"][age_index]),
                        "expected_deaths": float(terminal["expected_deaths_by_age"][age_index]),
                        "expected_yll": float(terminal["expected_yll_by_age"][age_index]),
                    }


def final_state_arrays(settings, cells: list[dict[str, Any]]) -> dict[str, np.ndarray]:
    entries = list(ordered_policies(settings, cells))
    contexts = [build_experiment_context(settings.base, r0) for r0 in settings.r0_values]
    reference = contexts[0]
    constant_fields = {
        "population_counts": np.asarray(reference.population_counts),
        "ifr": np.asarray(reference.ifr),
        "yll_per_infection": np.asarray(reference.yll_per_infection),
        "screening_resource_weights": np.asarray(reference.screening_resource_weights),
    }
    for context in contexts[1:]:
        for name, expected in constant_fields.items():
            if not np.array_equal(np.asarray(getattr(context, name)), expected):
                raise ValueError(f"{name} changes across the R0 grid")
        if tuple(context.mixing.age_labels) != tuple(reference.mixing.age_labels) or tuple(context.screening_group_labels) != tuple(reference.screening_group_labels):
            raise ValueError("age or screening group labels change across the R0 grid")

    cumulative_fraction, cumulative_infections, deaths, yll, normalized, absolute = [], [], [], [], [], []
    for _, _, policy in entries:
        phase_fraction, phase_infections, phase_deaths, phase_yll, phase_normalized, phase_absolute = [], [], [], [], [], []
        for source_phase in PHASE_KEYS:
            terminal = policy["evaluation"]["phases"][source_phase]
            phase_fraction.append(terminal["cumulative_infection_fraction_by_age"])
            phase_infections.append(terminal["cumulative_infections_by_age"])
            phase_deaths.append(terminal["expected_deaths_by_age"])
            phase_yll.append(terminal["expected_yll_by_age"])
            phase_normalized.append([terminal["normalized_totals"][metric] for metric in METRICS])
            phase_absolute.append([terminal["absolute_totals"][metric] for metric in METRICS])
        cumulative_fraction.append(phase_fraction)
        cumulative_infections.append(phase_infections)
        deaths.append(phase_deaths)
        yll.append(phase_yll)
        normalized.append(phase_normalized)
        absolute.append(phase_absolute)

    policy_objectives = np.asarray([policy["objective"] for _, _, policy in entries], dtype=np.str_)
    policy_strategies = np.asarray([policy["kind"] for _, _, policy in entries], dtype=np.str_)
    policy_loss_caps = np.asarray([np.nan if policy["loss_cap"] is None else policy["loss_cap"] for _, _, policy in entries], dtype=float)
    legacy_loss_caps = np.asarray([0.0 if policy["loss_cap"] is None else policy["loss_cap"] for _, _, policy in entries], dtype=float)
    sweep_policy_ids = np.asarray([_sweep_policy_id(r0, policy) for _, r0, policy in entries], dtype=np.str_)
    return {
        "sweep_policy_ids": sweep_policy_ids,
        "policy_ids": sweep_policy_ids,
        "within_r0_policy_ids": np.asarray([policy["policy_id"] for _, _, policy in entries], dtype=np.str_),
        "policy_objectives": policy_objectives,
        "policy_strategies": policy_strategies,
        "policy_loss_caps": policy_loss_caps,
        "optimized_objectives": policy_objectives,
        "strategy_labels": policy_strategies,
        "loss_caps": legacy_loss_caps,
        "r0_indices": np.asarray([index for index, _, _ in entries], dtype=np.int64),
        "r0_by_policy": np.asarray([r0 for _, r0, _ in entries], dtype=float),
        "screening_rates": np.asarray([policy["screening_rates"] for _, _, policy in entries], dtype=float),
        "screening_totals": np.asarray([policy["evaluation"]["screening_total"] for _, _, policy in entries], dtype=float),
        "phase_labels": np.asarray(PHASES, dtype=np.str_),
        "objective_labels": np.asarray(METRICS, dtype=np.str_),
        "age_labels": np.asarray(reference.mixing.age_labels, dtype=np.str_),
        "screening_group_labels": np.asarray(reference.screening_group_labels, dtype=np.str_),
        **constant_fields,
        "age_priority_weights": np.asarray(settings.age_priority_weights),
        "cumulative_fraction_by_age": np.asarray(cumulative_fraction, dtype=float),
        "cumulative_infections_by_age": np.asarray(cumulative_infections, dtype=float),
        "deaths_by_age": np.asarray(deaths, dtype=float),
        "yll_by_age": np.asarray(yll, dtype=float),
        "normalized_totals": np.asarray(normalized, dtype=float),
        "absolute_totals": np.asarray(absolute, dtype=float),
    }


def _gate(settings, current_manifest: dict[str, dict[str, Any]]) -> dict[str, Any]:
    path = settings.output_root / CELL_VALIDATION_FILENAME
    if not path.is_file():
        raise FileNotFoundError(f"required hard validation gate is missing: {path}")
    gate = json.loads(path.read_text(encoding="utf-8"))
    expected = {
        "schema_version": "1.0",
        "study": settings.name,
        "version": settings.version,
        "stage": "cells",
        "expected_cell_count": settings.expected_cell_count,
        "validated_cell_count": settings.expected_cell_count,
        "error_count": 0,
        "config_sha256": sha256_file(settings.config_path),
        "code_sha256": code_sha256(settings.config_path),
        "input_manifest": input_manifest(settings),
        "cells": current_manifest,
    }
    if gate.get("status") not in ("valid", "valid_with_warnings") or any(gate.get(name) != value for name, value in expected.items()):
        raise RuntimeError("cell validation gate is invalid, stale, or incompatible")
    return gate


def _artifact(path: Path, rows: int | None = None) -> dict[str, Any]:
    record = {"path": path.relative_to(PROJECT_ROOT).as_posix(), "bytes": path.stat().st_size, "sha256": sha256_file(path)}
    if rows is not None:
        record["rows"] = rows
    return record


def aggregate(config_path: str | Path = DEFAULT_CONFIG) -> dict[str, Any]:
    started = time.perf_counter()
    settings = load_settings(config_path)
    settings.output_root.mkdir(parents=True, exist_ok=True)
    manifest = cell_manifest(settings)
    gate = _gate(settings, manifest)
    cells = load_cells(settings)
    expected_policy_count = settings.expected_cell_count * settings.expected_policy_count_per_cell

    summary_path = settings.output_root / settings.summary_filename
    penalty_path = settings.output_root / settings.penalty_comparison_filename
    age_path = settings.output_root / settings.age_distribution_filename
    states_path = settings.output_root / settings.final_states_filename
    summary_count = _write_csv_gz_atomic(summary_path, summary_rows(settings, cells), SUMMARY_FIELDS)
    penalty_count = _write_csv_gz_atomic(penalty_path, penalty_rows(settings, cells), PENALTY_FIELDS)
    age_count = _write_csv_gz_atomic(age_path, age_rows(settings, cells), AGE_FIELDS)
    arrays = final_state_arrays(settings, cells)
    _write_npz_atomic(states_path, arrays)
    expected_penalty_count = expected_policy_count * len(settings.penalties)
    expected_age_count = expected_policy_count * len(PHASES) * len(arrays["age_labels"])
    if (summary_count, penalty_count, age_count) != (expected_policy_count, expected_penalty_count, expected_age_count):
        raise RuntimeError("aggregate row counts differ from the configured grid")

    warning_count = int(gate.get("warning_count", 0))
    metadata = {
        "schema_version": "1.0",
        "study": settings.name,
        "version": settings.version,
        "status": "complete_with_warnings" if warning_count else "complete",
        "r0_values": list(settings.r0_values),
        "objectives": list(settings.objectives),
        "penalties": list(settings.penalties),
        "loss_caps": list(settings.loss_caps),
        "expected_cell_count": settings.expected_cell_count,
        "cell_count": len(cells),
        "expected_policy_count": expected_policy_count,
        "policy_count": summary_count,
        "penalty_comparison_count": penalty_count,
        "age_distribution_count": age_count,
        "cell_elapsed_seconds_total": sum(float(cell["elapsed_seconds"]) for cell in cells),
        "aggregation_elapsed_seconds": time.perf_counter() - started,
        "config_sha256": sha256_file(settings.config_path),
        "code_sha256": code_sha256(settings.config_path),
        "code_manifest": code_manifest(settings.config_path),
        "input_manifest": input_manifest(settings),
        "runtime_versions": runtime_versions(),
        "cells": manifest,
        "validation_gate": {"path": (settings.output_root / CELL_VALIDATION_FILENAME).relative_to(PROJECT_ROOT).as_posix(), "sha256": sha256_file(settings.output_root / CELL_VALIDATION_FILENAME), "status": gate["status"]},
        "artifacts": {
            "summary": _artifact(summary_path, summary_count),
            "penalty_comparison": _artifact(penalty_path, penalty_count),
            "age_distributions": _artifact(age_path, age_count),
            "final_states": _artifact(states_path),
        },
        "created_at_utc": datetime.now(timezone.utc).isoformat(),
    }
    metadata_path = settings.output_root / settings.metadata_filename
    _write_json_atomic(metadata_path, metadata)
    return metadata


def main(argv: list[str] | None = None) -> int:
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", default=str(DEFAULT_CONFIG))
    args = parser.parse_args(argv)
    metadata = aggregate(args.config)
    print(f"status={metadata['status']} cells={metadata['cell_count']} policies={metadata['policy_count']}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())


__all__ = [
    "AGE_FIELDS", "CELL_VALIDATION_FILENAME", "PENALTY_FIELDS", "SUMMARY_FIELDS", "age_rows", "aggregate",
    "cell_manifest", "final_state_arrays", "load_cells", "main", "ordered_policies", "penalty_rows", "summary_rows",
]
