"""Restartable time-evolution grid, independent terminal gates and aggregation.

Prediction results are read only after the dynamical grid has converged. They
never enter the integration, stopping criteria, or initial state of phase two.
"""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import csv
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import subprocess
import time

import numpy as np

from .artifacts import PROJECT_ROOT, input_receipts, sha256_file
from .dynamics import simulate_pair
from .model import CONTACT_SCALES, R0_VALUES, STUDY, build_reference


VERSION = "dynamics_v1"
SCHEMA = "1.0"
OUTPUT_ROOT = PROJECT_ROOT / "outputs" / STUDY / VERSION
LOG_ROOT = PROJECT_ROOT / "logs" / STUDY / VERSION
REMOTE_ROOT = Path("/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics")
NUMERICS = {
    "infectious_tolerance": 1e-8,
    "increment_tolerance": 1e-7,
    "seed_fraction": 1e-8,
    "max_phase_days": 1000000.0,
}
SENSITIVITY_TOLERANCE = 5e-5
_REFERENCE = None
_MANIFEST = None


def _digest(record) -> str:
    return hashlib.sha256(json.dumps(record, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()).hexdigest()


def build_manifest() -> dict:
    """Return a platform-independent scientific manifest, including its digest."""
    from experiments.second_wave_dynamics.configuration import load_settings

    settings = load_settings()
    sources = sorted((PROJECT_ROOT / "src").rglob("*.py"))
    sources += sorted((PROJECT_ROOT / "experiments").rglob("*.py"))
    sources += sorted(path for path in (PROJECT_ROOT / "experiments" / STUDY / "slurm").glob("*") if path.suffix in {".py", ".sh", ".sbatch"})
    sources = sorted(set(path for path in sources if path.is_file()))
    record = {
        "schema_version": SCHEMA,
        "study": STUDY,
        "version": VERSION,
        "sources": {path.relative_to(PROJECT_ROOT).as_posix(): sha256_file(path) for path in sources},
        "config": {"path": settings.config_path.relative_to(PROJECT_ROOT).as_posix(), "sha256": sha256_file(settings.config_path)},
        "inputs": input_receipts(settings),
        "numerics": NUMERICS,
        "stopping_rule": "each age: I<infectious_tolerance, cumulative increment<increment_tolerance, discrete Rt<=1 and conservative remaining-infections bound<=increment_tolerance at each of two consecutive nonoverlapping 50-day window ends",
        "transition": "phase-one simulated cumulative infections become removed; a seed_fraction share of remaining susceptibles starts phase two under restored contacts",
        "reproduction_number": "discrete evolution uses sum(kernel); reference prediction uses -sum(log1p(-kernel)); both recorded",
        "grid": {"r0": R0_VALUES.tolist(), "contact_scale": CONTACT_SCALES.tolist()},
    }
    return {**record, "sha256": _digest(record)}


def _manifest() -> dict:
    manifest = build_manifest()
    expected = os.environ.get("AGE_DYNAMICS_MANIFEST_SHA256")
    if expected and expected != manifest["sha256"]:
        raise RuntimeError("deployed scientific manifest differs from the submitted digest")
    return manifest


def _safe_write_path(path: Path) -> Path:
    """Validate every destination, resolving remote paths with realpath -m."""
    path = Path(path)
    if os.name != "nt":
        resolved = Path(subprocess.check_output(["realpath", "-m", "--", str(path)], text=True).strip())
        resolved.relative_to(REMOTE_ROOT)
        if PROJECT_ROOT.resolve() != REMOTE_ROOT:
            raise ValueError("remote execution is restricted to the authorized project root")
    else:
        resolved = path.resolve()
        relative = resolved.relative_to(PROJECT_ROOT.resolve())
        if relative.parts and relative.parts[0] in {"AnalysisData", "AnalysisDataTmp", "ExperimentalData", "ExperimentalDataTmp"}:
            raise ValueError("write destination is in a protected directory")
    return resolved


def _write_json(path: Path, record: dict) -> None:
    path = _safe_write_path(path)
    _safe_write_path(path.parent).mkdir(parents=True, exist_ok=True)
    temporary = _safe_write_path(path.with_suffix(path.suffix + ".tmp"))
    temporary.write_text(json.dumps(record, sort_keys=True, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    os.replace(temporary, _safe_write_path(path))


def _write_csv(path: Path, rows: list[dict]) -> None:
    path = _safe_write_path(path)
    _safe_write_path(path.parent).mkdir(parents=True, exist_ok=True)
    temporary = _safe_write_path(path.with_suffix(path.suffix + ".tmp"))
    with temporary.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    os.replace(temporary, _safe_write_path(path))


def _read_json(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def _now() -> str:
    return datetime.now(timezone.utc).isoformat()


def _cell_path(r0_index: int, scale_index: int) -> Path:
    return OUTPUT_ROOT / "cells" / f"r{r0_index:03d}_s{scale_index:03d}.json"


def row_errors(row: dict, weights: np.ndarray, numerics: dict = NUMERICS) -> list[str]:
    """Check convergence, coordinates and cumulative conservation independently."""
    errors = []
    try:
        i, j = int(row["r0_index"]), int(row["scale_index"])
        if not 0 <= i < len(R0_VALUES) or not 0 <= j < len(CONTACT_SCALES):
            return ["coordinate out of range"]
        for key, expected in (("base_r0", R0_VALUES[i]), ("contact_scale", CONTACT_SCALES[j]), ("contact_reduction", 1 - CONTACT_SCALES[j]), ("npi_on_r0", R0_VALUES[i] * CONTACT_SCALES[j])):
            if not np.isclose(float(row[key]), expected, rtol=0, atol=1e-12):
                errors.append(f"invalid {key}")
        finals = [np.array([float(row[f"{phase}_final_age_{age}_fraction"]) for age in range(8)]) for phase in ("first", "second")]
        if not np.isfinite(finals).all() or np.any(finals[0] < 0.002 - 1e-12) or np.any(finals[1] > 1 + 1e-12) or np.any(finals[1] < finals[0] - 1e-12):
            errors.append("invalid cumulative infection bounds")
        for phase, final in zip(("first", "second"), finals, strict=True):
            if row[f"{phase}_converged"] not in (True, "True"):
                errors.append(f"{phase} did not converge")
            if not np.isclose(float(row[f"{phase}_final_fraction"]), weights @ final, rtol=0, atol=1e-12):
                errors.append(f"{phase} weighted total mismatch")
            values = {suffix: float(row[f"{phase}_{suffix}"]) for suffix in ("terminal_day", "max_infectious", "previous_max_infectious", "window_increment", "previous_window_increment", "remaining_infections_bound", "previous_remaining_infections_bound", "rt", "previous_rt", "reference_rt", "successive_windows")}
            if not np.isfinite(list(values.values())).all():
                errors.append(f"{phase} nonfinite diagnostics")
            if not 100 <= values["terminal_day"] <= numerics["max_phase_days"] or values["successive_windows"] < 2:
                errors.append(f"{phase} invalid stopping horizon/windows")
            if any(not 0 <= values[key] < numerics["infectious_tolerance"] for key in ("max_infectious", "previous_max_infectious")):
                errors.append(f"{phase} infectious tail exceeds tolerance")
            if any(not 0 <= values[key] < numerics["increment_tolerance"] for key in ("window_increment", "previous_window_increment")):
                errors.append(f"{phase} cumulative tail exceeds tolerance")
            if any(not 0 <= values[key] <= numerics["increment_tolerance"] for key in ("remaining_infections_bound", "previous_remaining_infections_bound")):
                errors.append(f"{phase} remaining-infections bound exceeds tolerance")
            if any(not 0 <= values[key] <= 1 for key in ("rt", "previous_rt")):
                errors.append(f"{phase} remains supercritical")
        if not np.isclose(float(row["seed_fraction"]), numerics["seed_fraction"], rtol=0, atol=1e-20):
            errors.append("seed fraction mismatch")
        if not np.isclose(float(row["seed_mass_fraction"]), numerics["seed_fraction"] * (weights @ (1 - finals[0])), rtol=1e-10, atol=1e-20):
            errors.append("seed mass mismatch")
        if not 0 <= float(row["reset_infectious_max"]) < numerics["infectious_tolerance"]:
            errors.append("reset tail exceeds tolerance")
    except (KeyError, TypeError, ValueError, IndexError) as exc:
        errors.append(f"malformed row: {exc}")
    return errors


def _cell_record_errors(record: dict, manifest: dict, weights: np.ndarray, coordinate: tuple[int, int]) -> list[str]:
    errors = []
    if record.get("manifest_sha256") != manifest["sha256"] or record.get("status") != "complete":
        errors.append("cell status or provenance mismatch")
    row = record.get("row", {})
    if (row.get("r0_index"), row.get("scale_index")) != coordinate:
        errors.append("cell identity mismatch")
    return errors + row_errors(row, weights)


def _worker_init(manifest: dict) -> None:
    global _REFERENCE, _MANIFEST
    _REFERENCE, _MANIFEST = build_reference(), manifest


def _compute_cell(coordinate: tuple[int, int]) -> tuple[int, int, str]:
    i, j = coordinate
    path = _cell_path(i, j)
    if path.exists():
        record = _read_json(path)
        if not _cell_record_errors(record, _MANIFEST, _REFERENCE.context.population_weights, coordinate):
            return i, j, "reused"
    started = time.perf_counter()
    try:
        row = simulate_pair(_REFERENCE, i, j, **NUMERICS)
        errors = row_errors(row, _REFERENCE.context.population_weights)
        record = {"schema_version": SCHEMA, "study": STUDY, "version": VERSION, "manifest_sha256": _MANIFEST["sha256"], "created_at_utc": _now(), "status": "failed" if errors else "complete", "errors": errors, "row": row}
        _write_json(path, record)
        if errors:
            raise RuntimeError("; ".join(errors))
    except Exception as exc:
        _write_json(LOG_ROOT / "failures" / f"r{i:03d}_s{j:03d}.json", {"coordinate": [i, j], "manifest_sha256": _MANIFEST["sha256"], "elapsed_seconds": time.perf_counter() - started, "error": str(exc), "created_at_utc": _now()})
        raise
    return i, j, "computed"


def preflight(manifest: dict) -> dict:
    """Bounded seed and stopping-tolerance sensitivity before the full array."""
    reference = build_reference()
    coordinates = ((0, 0), (10, 60), (10, 69), (26, 51))
    results, errors = [], []
    started = time.perf_counter()
    for i, j in coordinates:
        baseline = simulate_pair(reference, i, j, **NUMERICS)
        tighter_settings = {**NUMERICS, "infectious_tolerance": 1e-9, "increment_tolerance": 1e-8}
        smaller_settings = {**NUMERICS, "seed_fraction": 1e-10}
        tighter = simulate_pair(reference, i, j, **tighter_settings)
        smaller = simulate_pair(reference, i, j, **smaller_settings)
        checks = {"baseline": row_errors(baseline, reference.context.population_weights), "tighter": row_errors(tighter, reference.context.population_weights, tighter_settings), "smaller_seed": row_errors(smaller, reference.context.population_weights, smaller_settings)}
        fields = [f"{phase}_final_age_{age}_fraction" for phase in ("first", "second") for age in range(8)]
        differences = {"tighter": max(abs(tighter[key] - baseline[key]) for key in fields), "smaller_seed": max(abs(smaller[key] - baseline[key]) for key in fields)}
        errors.extend(f"({i},{j}) {name}: {error}" for name, messages in checks.items() for error in messages)
        errors.extend(f"({i},{j}) {name} difference {difference} exceeds {SENSITIVITY_TOLERANCE}" for name, difference in differences.items() if difference > SENSITIVITY_TOLERANCE)
        results.append({"coordinate": [i, j], "baseline": baseline, "tighter": tighter, "smaller_seed": smaller, "maximum_age_fraction_differences": differences})
        print(f"preflight {i},{j}: {differences}", flush=True)
    record = {"schema_version": SCHEMA, "study": STUDY, "version": VERSION, "manifest_sha256": manifest["sha256"], "status": "invalid" if errors else "valid", "error_count": len(errors), "errors": errors, "sensitivity_tolerance": SENSITIVITY_TOLERANCE, "results": results, "elapsed_seconds": time.perf_counter() - started, "created_at_utc": _now()}
    _write_json(OUTPUT_ROOT / "preflight.json", record)
    if errors:
        raise RuntimeError("preflight failed: " + "; ".join(errors))
    return record


def _require_gate(filename: str, manifest: dict) -> dict:
    record = _read_json(OUTPUT_ROOT / filename)
    if record.get("status") != "valid" or record.get("error_count") != 0 or record.get("manifest_sha256") != manifest["sha256"]:
        raise ValueError(f"{filename} does not pass the current hard gate")
    return record


def compute(manifest: dict, chunk_index: int, chunk_count: int, workers: int) -> dict:
    if not 0 <= chunk_index < chunk_count or workers < 1:
        raise ValueError("invalid chunk index/count or workers")
    _require_gate("preflight.json", manifest)
    coordinates = [(i, j) for i in range(101) for j in range(101) if (i * 101 + j) % chunk_count == chunk_index]
    started = time.perf_counter()
    counts = {"computed": 0, "reused": 0}
    with ProcessPoolExecutor(max_workers=workers, initializer=_worker_init, initargs=(manifest,)) as pool:
        futures = [pool.submit(_compute_cell, coordinate) for coordinate in coordinates]
        for future in as_completed(futures):
            i, j, status = future.result()
            counts[status] += 1
            print(f"cell {i},{j} {status}; {sum(counts.values())}/{len(coordinates)}", flush=True)
    record = {"manifest_sha256": manifest["sha256"], "chunk_index": chunk_index, "chunk_count": chunk_count, "workers": workers, "counts": counts, "elapsed_seconds": time.perf_counter() - started, "created_at_utc": _now()}
    _write_json(LOG_ROOT / "chunks" / f"chunk_{chunk_index:03d}.json", record)
    return record


def validate_cells(manifest: dict, *, check_only: bool = False) -> dict:
    reference = build_reference()
    errors, cell_digests = [], {}
    for i in range(101):
        for j in range(101):
            path = _cell_path(i, j)
            try:
                record = _read_json(path)
                errors.extend(f"{path.name}: {error}" for error in _cell_record_errors(record, manifest, reference.context.population_weights, (i, j)))
                cell_digests[path.name] = sha256_file(path)
            except (OSError, ValueError) as exc:
                errors.append(f"{path.name}: {exc}")
    record = {"schema_version": SCHEMA, "study": STUDY, "version": VERSION, "manifest_sha256": manifest["sha256"], "status": "invalid" if errors else "valid", "error_count": len(errors), "errors": errors, "cell_count": len(cell_digests), "cell_digests": cell_digests, "created_at_utc": _now()}
    if not check_only:
        _write_json(OUTPUT_ROOT / "cells_validation.json", record)
    if errors:
        raise RuntimeError(f"cell validation failed ({len(errors)} errors): " + "; ".join(errors[:5]))
    return record


def _prediction_comparison(rows: list[dict]) -> dict:
    """Describe differences against existing prediction; never enforce equality."""
    root = OUTPUT_ROOT.parent
    path = root / "final_state_grid.csv"
    if not path.is_file():
        return {"status": "unavailable", "reason": "existing prediction CSV is not present on this host"}
    metadata, validation = _read_json(root / "grid_metadata.json"), _read_json(root / "grid_validation.json")
    digest = sha256_file(path)
    if metadata.get("result", {}).get("sha256") != digest or validation.get("result_sha256") != digest or validation.get("status") != "valid":
        raise ValueError("existing prediction does not match its validation receipt")
    with path.open(encoding="utf-8", newline="") as stream:
        predictions = {(int(row["r0_index"]), int(row["scale_index"])): row for row in csv.DictReader(stream)}
    if len(predictions) != 10201:
        raise ValueError("existing prediction grid is incomplete")
    comparison = {"status": "compared", "source_sha256": digest, "interpretation": "simulation minus prediction; discrete evolution and reference final-size relation differ at finite dt; no equality constraint is imposed"}
    for phase in ("first", "second"):
        differences = np.array([row[f"{phase}_final_fraction"] - float(predictions[(row["r0_index"], row["scale_index"])][f"{phase}_final_fraction"]) for row in rows])
        maximum = int(np.argmax(np.abs(differences)))
        comparison[phase] = {"maximum_absolute_fraction_difference": float(np.max(np.abs(differences))), "mean_absolute_fraction_difference": float(np.mean(np.abs(differences))), "minimum_signed_fraction_difference": float(differences.min()), "maximum_signed_fraction_difference": float(differences.max()), "maximum_coordinate": [rows[maximum]["r0_index"], rows[maximum]["scale_index"]]}
    return comparison


def aggregate(manifest: dict) -> dict:
    gate = _require_gate("cells_validation.json", manifest)
    if gate.get("cell_count") != 10201:
        raise ValueError("cell gate is incomplete")
    rows = []
    for i in range(101):
        for j in range(101):
            path = _cell_path(i, j)
            if gate["cell_digests"].get(path.name) != sha256_file(path):
                raise ValueError(f"cell changed after validation: {path.name}")
            rows.append(_read_json(path)["row"])
    path = OUTPUT_ROOT / "final_state_grid.csv"
    _write_csv(path, rows)
    reference = build_reference()
    metadata = {"schema_version": SCHEMA, "study": STUDY, "version": VERSION, "status": "complete", "manifest_sha256": manifest["sha256"], "manifest": manifest, "created_at_utc": _now(), "rows": len(rows), "csv_sha256": sha256_file(path), "csv_bytes": path.stat().st_size, "population_weights": reference.context.population_weights.tolist(), "age_labels": list(reference.context.mixing.age_labels), "time_step_days": reference.settings.model.time_step_days, "prediction_comparison": _prediction_comparison(rows), "first_terminal_day_maximum": max(row["first_terminal_day"] for row in rows), "second_terminal_day_maximum": max(row["second_terminal_day"] for row in rows)}
    _write_json(OUTPUT_ROOT / "metadata.json", metadata)
    return metadata


def validate_aggregate(manifest: dict, *, check_only: bool = False) -> dict:
    errors = []
    metadata = _read_json(OUTPUT_ROOT / "metadata.json")
    path = OUTPUT_ROOT / "final_state_grid.csv"
    digest = sha256_file(path)
    if check_only:
        prior = _read_json(OUTPUT_ROOT / "validation.json")
        if prior.get("status") != "valid" or prior.get("error_count") != 0 or prior.get("manifest_sha256") != manifest["sha256"] or prior.get("csv_sha256") != digest or prior.get("metadata_sha256") != sha256_file(OUTPUT_ROOT / "metadata.json"):
            errors.append("saved aggregate validation receipt is stale or invalid")
    with path.open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    if metadata.get("manifest_sha256") != manifest["sha256"] or metadata.get("manifest") != manifest or metadata.get("status") != "complete":
        errors.append("metadata provenance/status mismatch")
    if metadata.get("csv_sha256") != digest or metadata.get("rows") != len(rows) or len(rows) != 10201:
        errors.append("CSV digest/count mismatch")
    reference = build_reference()
    seen = set()
    for row in rows:
        try:
            coordinate = (int(row["r0_index"]), int(row["scale_index"]))
            if coordinate in seen:
                errors.append(f"duplicate coordinate {coordinate}")
            seen.add(coordinate)
            errors.extend(f"{coordinate}: {error}" for error in row_errors(row, reference.context.population_weights))
        except (KeyError, ValueError) as exc:
            errors.append(str(exc))
    if seen != {(i, j) for i in range(101) for j in range(101)}:
        errors.append("coordinate coverage mismatch")
    if not np.allclose(metadata.get("population_weights", []), reference.context.population_weights, rtol=0, atol=1e-15):
        errors.append("population weights mismatch")
    record = {"schema_version": SCHEMA, "study": STUDY, "version": VERSION, "manifest_sha256": manifest["sha256"], "status": "invalid" if errors else "valid", "error_count": len(errors), "errors": errors, "rows": len(rows), "csv_sha256": digest, "metadata_sha256": sha256_file(OUTPUT_ROOT / "metadata.json"), "created_at_utc": _now()}
    if not check_only:
        _write_json(OUTPUT_ROOT / "validation.json", record)
    if errors:
        raise RuntimeError(f"aggregate validation failed ({len(errors)} errors): " + "; ".join(errors[:5]))
    return record


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", required=True, choices=("manifest", "preflight", "compute", "validate-cells", "aggregate", "validate-aggregate"))
    parser.add_argument("--chunk-index", type=int, default=0)
    parser.add_argument("--chunk-count", type=int, default=1)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--check-only", action="store_true")
    args = parser.parse_args()
    manifest = _manifest()
    if args.stage == "manifest":
        print(json.dumps(manifest, sort_keys=True))
        return 0
    started = time.perf_counter()
    if args.stage == "preflight":
        result = preflight(manifest)
    elif args.stage == "compute":
        result = compute(manifest, args.chunk_index, args.chunk_count, args.workers)
    elif args.stage == "validate-cells":
        result = validate_cells(manifest, check_only=args.check_only)
    elif args.stage == "aggregate":
        result = aggregate(manifest)
    else:
        result = validate_aggregate(manifest, check_only=args.check_only)
    print(json.dumps({"stage": args.stage, "status": result.get("status", "complete"), "elapsed_seconds": time.perf_counter() - started, "manifest_sha256": manifest["sha256"]}), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
