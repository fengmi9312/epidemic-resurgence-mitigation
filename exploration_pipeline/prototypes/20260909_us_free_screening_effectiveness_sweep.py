"""Explore free screening at five calibrated unit-rate effectiveness levels."""

from __future__ import annotations

import os

for _thread_variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_thread_variable] = "1"

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from contextlib import contextmanager
import csv
from dataclasses import asdict, dataclass, replace
from datetime import datetime, timezone
import hashlib
import json
import logging
import multiprocessing
from pathlib import Path
import sys
import time
from typing import Any
import uuid

import numpy as np
from scipy.optimize import brentq


PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

OUTPUT_ROOT = PROJECT_ROOT / "exploration_pipeline" / "outputs" / "free_screening_effectiveness_sweep"
LOG_ROOT = PROJECT_ROOT / "exploration_pipeline" / "logs" / "free_screening_effectiveness_sweep"
os.environ["MPLCONFIGDIR"] = str(LOG_ROOT / "matplotlib")

from experiments.free_screening_dynamics.configuration import OBJECTIVES, code_sha256, load_settings, sha256_file
from experiments.free_screening_dynamics.model import build_experiment_context
from experiments.free_screening_dynamics.optimization import optimize_objective_pair
from src.epidemiology import weibull_survival


STUDY_NAME = "us_free_screening_effectiveness_sweep"
CELL_SCHEMA_VERSION = "1.0"
TARGET_REDUCTIONS_PERCENT = (90, 80, 70, 60, 50)
R0_VALUES = tuple(float(value) for value in np.linspace(1.0, 11.0, 20))
SCREENING_COLUMNS = ("0_19", "20_39", "40_59", "60_plus")
POLICIES = ("second_opt", "matched_total_first_opt")
PHASES = ("first", "second")
PLOT_OBJECTIVES = {
    "cumulative_infections": ("Cumulative infections objective", 100.0, "Cumulative infections\n(% of population)"),
    "deaths": ("Deaths objective", 100_000.0, "Cumulative deaths\nper 100,000 population"),
    "yll": ("Years of life lost objective", 100_000.0, "Cumulative YLL\nper 100,000 population"),
}
CURVES = (
    ("matched_total_first_opt_first", "First-final with first-opt", "#0072B2", "-", "o"),
    ("matched_total_first_opt_second", "Second-final with first-opt", "#0072B2", "--", "o"),
    ("second_opt_first", "First-final with second-opt", "#D55E00", "-", "s"),
    ("second_opt_second", "Second-final with second-opt", "#D55E00", "--", "s"),
)


@dataclass(frozen=True)
class Calibration:
    target_reduction_percent: int
    target_retained_fraction: float
    weibull_shape: float
    weibull_scale_days: float
    achieved_retained_fraction: float
    achieved_reduction_percent: float


def _utc_now() -> str:
    return datetime.now(timezone.utc).isoformat()


def _write_json_atomic(path: Path, value: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(f".{path.name}.{os.getpid()}.{uuid.uuid4().hex}.tmp")
    try:
        with temporary.open("w", encoding="utf-8", newline="\n") as stream:
            json.dump(value, stream, ensure_ascii=False, indent=2, sort_keys=True, allow_nan=False)
            stream.write("\n")
        os.replace(temporary, path)
    finally:
        temporary.unlink(missing_ok=True)


def _write_csv_atomic(path: Path, rows: list[dict[str, Any]]) -> None:
    if not rows:
        raise ValueError(f"cannot write an empty table: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(f".{path.name}.{os.getpid()}.{uuid.uuid4().hex}.tmp")
    try:
        with temporary.open("w", encoding="utf-8", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
        os.replace(temporary, path)
    finally:
        temporary.unlink(missing_ok=True)


@contextmanager
def _single_instance_lock(path: Path):
    """Prevent two exploration runners from claiming the same checkpoints."""
    path.parent.mkdir(parents=True, exist_ok=True)
    stream = path.open("a+b")
    acquired = False
    try:
        stream.seek(0, os.SEEK_END)
        if stream.tell() == 0:
            stream.write(b"\0")
            stream.flush()
        stream.seek(0)
        try:
            if os.name == "nt":
                import msvcrt

                msvcrt.locking(stream.fileno(), msvcrt.LK_NBLCK, 1)
            else:
                import fcntl

                fcntl.flock(stream.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
            acquired = True
        except OSError as exception:
            raise RuntimeError(f"another {STUDY_NAME} runner is already active") from exception
        yield
    finally:
        if acquired:
            stream.seek(0)
            if os.name == "nt":
                import msvcrt

                msvcrt.locking(stream.fileno(), msvcrt.LK_UNLCK, 1)
            else:
                import fcntl

                fcntl.flock(stream.fileno(), fcntl.LOCK_UN)
        stream.close()


def retained_effective_infectiousness(open_kernel, open_effective_infectiousness, model_settings, scale_days: float, shape: float = 3.0) -> float:
    """Return full-screening effective infectiousness divided by its open value."""
    kernel = np.asarray(open_kernel, dtype=float)
    open_effective = np.asarray(open_effective_infectiousness, dtype=float)
    if kernel.ndim != 2 or open_effective.shape != (kernel.shape[1],) or scale_days <= 0.0 or shape <= 0.0:
        raise ValueError("kernel, effective infectiousness, shape, or scale is invalid")
    screening_survival = weibull_survival(shape, scale_days, n_steps=model_settings.survival_steps, step_size=model_settings.time_step_days)
    screening_survival = np.maximum(screening_survival, np.finfo(float).tiny)[: kernel.shape[0], None]
    screened_kernel = np.clip(kernel * screening_survival, 0.0, 1.0)
    with np.errstate(divide="ignore"):
        screened_effective = -np.log1p(-screened_kernel).sum(axis=0)
    ratios = screened_effective / open_effective
    if np.any(~np.isfinite(ratios)) or float(np.ptp(ratios)) > 1e-12:
        raise RuntimeError("screening retention must be finite and identical across the eight model ages")
    return float(np.mean(ratios))


def calibrate_profiles(base_settings) -> tuple[Calibration, ...]:
    """Solve the five scale parameters against the model's discrete kernel."""
    context = build_experiment_context(base_settings, R0_VALUES[0])
    retained = lambda scale: retained_effective_infectiousness(
        context.model.infectiousness_kernel,
        context.model.effective_infectiousness,
        base_settings.model,
        scale,
    )
    calibrations = []
    for reduction in TARGET_REDUCTIONS_PERCENT:
        target_retained = 1.0 - reduction / 100.0
        scale = float(brentq(lambda candidate: retained(candidate) - target_retained, 0.05, 30.0, xtol=1e-13))
        achieved_retained = retained(scale)
        if not np.isclose(achieved_retained, target_retained, rtol=0.0, atol=5e-13):
            raise RuntimeError(f"screening calibration failed for a {reduction}% reduction")
        calibrations.append(
            Calibration(
                target_reduction_percent=reduction,
                target_retained_fraction=target_retained,
                weibull_shape=3.0,
                weibull_scale_days=scale,
                achieved_retained_fraction=achieved_retained,
                achieved_reduction_percent=100.0 * (1.0 - achieved_retained),
            )
        )
    return tuple(calibrations)


def _settings_for(base_settings, calibration: Calibration):
    return replace(
        base_settings,
        name=STUDY_NAME,
        version=f"reduction_{calibration.target_reduction_percent}",
        r0_values=R0_VALUES,
        output_root=OUTPUT_ROOT,
        log_root=LOG_ROOT,
        screening=replace(
            base_settings.screening,
            weibull_shape=calibration.weibull_shape,
            weibull_scale_days=calibration.weibull_scale_days,
        ),
    )


def _specification(base_settings, calibrations: tuple[Calibration, ...]) -> tuple[dict[str, Any], str]:
    input_files = {
        name: {
            "path": path.relative_to(PROJECT_ROOT).as_posix(),
            "sha256": sha256_file(path),
        }
        for name, path in sorted(base_settings.input_paths.items())
    }
    specification = {
        "schema_version": CELL_SCHEMA_VERSION,
        "study": STUDY_NAME,
        "formal_reference_config": base_settings.config_path.relative_to(PROJECT_ROOT).as_posix(),
        "formal_reference_config_sha256": sha256_file(base_settings.config_path),
        "formal_scientific_code_sha256": code_sha256(base_settings.config_path),
        "exploration_code_sha256": sha256_file(Path(__file__).resolve()),
        "input_files": input_files,
        "region_code": base_settings.region_code,
        "contact_variant": base_settings.contact_variant,
        "objectives": list(OBJECTIVES),
        "r0_values": list(R0_VALUES),
        "model": asdict(base_settings.model),
        "search": asdict(base_settings.search),
        "calibrations": [asdict(calibration) for calibration in calibrations],
    }
    digest = hashlib.sha256(json.dumps(specification, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("utf-8")).hexdigest()
    return specification, digest


def _cell_path(reduction_percent: int, r0_index: int) -> Path:
    return OUTPUT_ROOT / "cells" / f"reduction_{reduction_percent:03d}" / f"r0_{r0_index:02d}.json"


def _cell_identity(calibration: Calibration, r0_index: int) -> dict[str, Any]:
    return {
        "target_reduction_percent": calibration.target_reduction_percent,
        "r0_index": r0_index,
        "r0": R0_VALUES[r0_index],
    }


def _compatible_cell(path: Path, identity: dict[str, Any], specification_sha256: str) -> dict[str, Any] | None:
    if not path.is_file():
        return None
    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError, TypeError):
        return None
    if (
        payload.get("schema_version") == CELL_SCHEMA_VERSION
        and payload.get("status") == "complete"
        and payload.get("identity") == identity
        and payload.get("specification_sha256") == specification_sha256
        and set(payload.get("results", {})) == set(OBJECTIVES)
    ):
        return payload
    return None


def _run_task(calibration: Calibration, r0_index: int, specification_sha256: str) -> dict[str, Any]:
    started = time.perf_counter()
    base_settings = load_settings()
    settings = _settings_for(base_settings, calibration)
    context = build_experiment_context(settings, R0_VALUES[r0_index])
    results = {objective: optimize_objective_pair(context, settings, objective, r0_index) for objective in OBJECTIVES}
    payload = {
        "schema_version": CELL_SCHEMA_VERSION,
        "status": "complete",
        "identity": _cell_identity(calibration, r0_index),
        "specification_sha256": specification_sha256,
        "calibration": asdict(calibration),
        "context": {
            "achieved_r0": context.achieved_r0,
            "screening_resource_weights": context.screening_resource_weights.tolist(),
            "total_population": context.total_population,
        },
        "results": results,
        "elapsed_seconds": time.perf_counter() - started,
        "completed_at_utc": _utc_now(),
    }
    _write_json_atomic(_cell_path(calibration.target_reduction_percent, r0_index), payload)
    return {
        **payload["identity"],
        "elapsed_seconds": payload["elapsed_seconds"],
        "qc_warning_count": sum(len(result["qc"]["warnings"]) for result in results.values()),
    }


def _summary_row(cell: dict[str, Any], objective: str) -> dict[str, Any]:
    identity = cell["identity"]
    calibration = cell["calibration"]
    result = cell["results"][objective]
    row: dict[str, Any] = {
        **identity,
        "objective": objective,
        "target_retained_fraction": calibration["target_retained_fraction"],
        "weibull_shape": calibration["weibull_shape"],
        "weibull_scale_days": calibration["weibull_scale_days"],
        "achieved_retained_fraction": calibration["achieved_retained_fraction"],
        "achieved_reduction_percent": calibration["achieved_reduction_percent"],
        "achieved_r0": cell["context"]["achieved_r0"],
        "qc_passed": result["qc"]["passed"],
        "qc_warnings": json.dumps(result["qc"]["warnings"], separators=(",", ":")),
        "objective_elapsed_seconds": result["elapsed_seconds"],
    }
    for index, label in enumerate(SCREENING_COLUMNS):
        row[f"screening_resource_weight_{label}"] = cell["context"]["screening_resource_weights"][index]
    for policy_name in POLICIES:
        policy = result[policy_name]
        evaluation = policy["evaluation"]
        for index, label in enumerate(SCREENING_COLUMNS):
            row[f"{policy_name}_screening_{label}"] = evaluation["screening_rates"][index]
        row[f"{policy_name}_screening_total"] = policy["screening_total"]
        row[f"{policy_name}_resource_residual"] = policy["resource_residual"]
        row[f"{policy_name}_search_agreement"] = policy["search_agreement"]
        for phase in PHASES:
            phase_result = evaluation["phases"][phase]
            for metric in OBJECTIVES:
                row[f"{policy_name}_{phase}_{metric}_normalized"] = phase_result["normalized_totals"][metric]
                row[f"{policy_name}_{phase}_{metric}_absolute"] = phase_result["absolute_totals"][metric]
    return row


def aggregate(calibrations: tuple[Calibration, ...], specification_sha256: str) -> list[dict[str, Any]]:
    rows = []
    for calibration in calibrations:
        for r0_index in range(len(R0_VALUES)):
            identity = _cell_identity(calibration, r0_index)
            path = _cell_path(calibration.target_reduction_percent, r0_index)
            cell = _compatible_cell(path, identity, specification_sha256)
            if cell is None:
                raise RuntimeError(f"missing or incompatible exploration cell: {path}")
            rows.extend(_summary_row(cell, objective) for objective in OBJECTIVES)
    _write_csv_atomic(OUTPUT_ROOT / "summary.csv", rows)
    _write_csv_atomic(OUTPUT_ROOT / "profile_calibration.csv", [asdict(calibration) for calibration in calibrations])
    return rows


def validate_summary(rows: list[dict[str, Any]], calibrations: tuple[Calibration, ...]) -> dict[str, Any]:
    expected_rows = len(calibrations) * len(R0_VALUES) * len(OBJECTIVES)
    errors = []
    if len(rows) != expected_rows:
        errors.append(f"expected {expected_rows} rows, found {len(rows)}")
    for calibration in calibrations:
        for objective in OBJECTIVES:
            selected = [row for row in rows if int(row["target_reduction_percent"]) == calibration.target_reduction_percent and row["objective"] == objective]
            if len(selected) != len(R0_VALUES) or [int(row["r0_index"]) for row in selected] != list(range(len(R0_VALUES))):
                errors.append(f"incomplete R0 grid for reduction={calibration.target_reduction_percent}, objective={objective}")
                continue
            if not np.allclose([float(row["r0"]) for row in selected], R0_VALUES, rtol=0.0, atol=1e-12):
                errors.append(f"incorrect R0 grid for reduction={calibration.target_reduction_percent}, objective={objective}")
            for row in selected:
                for policy in POLICIES:
                    rates = np.array([float(row[f"{policy}_screening_{label}"]) for label in SCREENING_COLUMNS])
                    if np.any(~np.isfinite(rates)) or np.any((rates < 0.0) | (rates > 1.0)):
                        errors.append(f"invalid screening rates at reduction={calibration.target_reduction_percent}, objective={objective}, R0={row['r0']}")
                    if abs(float(row[f"{policy}_resource_residual"])) > 1e-8:
                        errors.append(f"resource residual at reduction={calibration.target_reduction_percent}, objective={objective}, R0={row['r0']}")
                for prefix, *_style in CURVES:
                    value = float(row[f"{prefix}_{objective}_normalized"])
                    if not np.isfinite(value) or value < 0.0:
                        errors.append(f"invalid final state at reduction={calibration.target_reduction_percent}, objective={objective}, R0={row['r0']}")
    warning_count = sum(0 if str(row["qc_passed"]).casefold() == "true" else 1 for row in rows)
    receipt = {
        "status": "invalid" if errors else "valid_with_warnings" if warning_count else "valid",
        "error_count": len(errors),
        "errors": errors,
        "warning_cell_count": warning_count,
        "summary_rows": len(rows),
        "validated_at_utc": _utc_now(),
    }
    _write_json_atomic(OUTPUT_ROOT / "validation.json", receipt)
    if errors:
        raise RuntimeError("exploration summary validation failed: " + "; ".join(errors[:5]))
    return receipt


def render_figures(rows: list[dict[str, Any]], calibrations: tuple[Calibration, ...], output_root: Path = OUTPUT_ROOT, dpi: int = 220) -> list[Path]:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FuncFormatter

    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "axes.titlesize": 11.5, "axes.labelsize": 10.5, "figure.titlesize": 15, "legend.fontsize": 9.5})
    output_root.mkdir(parents=True, exist_ok=True)
    outputs = []
    for calibration in calibrations:
        figure, axes = plt.subplots(1, 3, figsize=(17, 5.3), sharex=True)
        legend_handles = None
        for column_index, (objective, (title, scale, ylabel)) in enumerate(PLOT_OBJECTIVES.items()):
            selected = [row for row in rows if int(row["target_reduction_percent"]) == calibration.target_reduction_percent and row["objective"] == objective]
            selected.sort(key=lambda row: int(row["r0_index"]))
            axis = axes[column_index]
            handles = []
            for prefix, label, color, linestyle, marker in CURVES:
                handle, = axis.plot(
                    [float(row["r0"]) for row in selected],
                    [scale * float(row[f"{prefix}_{objective}_normalized"]) for row in selected],
                    color=color,
                    linestyle=linestyle,
                    linewidth=1.8,
                    marker=marker,
                    markersize=4.0,
                    markerfacecolor="white",
                    markeredgewidth=0.9,
                    label=label,
                )
                handles.append(handle)
            legend_handles = handles if legend_handles is None else legend_handles
            first_agreement = sum(str(row["matched_total_first_opt_search_agreement"]).casefold() == "true" for row in selected)
            second_agreement = sum(str(row["second_opt_search_agreement"]).casefold() == "true" for row in selected)
            axis.set_title(f"({chr(ord('a') + column_index)}) {title}", loc="left")
            axis.set_xlabel(r"Basic reproduction number, $R_0$")
            axis.set_ylabel(ylabel)
            axis.set_xlim(1.0, 11.0)
            axis.set_ylim(bottom=0.0)
            axis.set_xticks([1, 3, 5, 7, 9, 11])
            axis.grid(True, color="#d9d9d9", linewidth=0.7, alpha=0.7)
            axis.set_axisbelow(True)
            axis.text(0.98, 0.04, f"Search agreement\nfirst-opt: {first_agreement}/20\nsecond-opt: {second_agreement}/20", transform=axis.transAxes, ha="right", va="bottom", fontsize=8.5, color="#444444", bbox={"boxstyle": "round,pad=0.3", "facecolor": "white", "edgecolor": "#bdbdbd", "alpha": 0.88})
            if objective != "cumulative_infections":
                axis.yaxis.set_major_formatter(FuncFormatter(lambda value, _position: f"{value:,.0f}"))
        figure.suptitle(
            f"Free screening with {calibration.target_reduction_percent}% unit-rate infectiousness reduction\n"
            f"q(τ) = exp[-(τ / {calibration.weibull_scale_days:.6f})³], shape = 3; achieved reduction = {calibration.achieved_reduction_percent:.9f}%",
            y=0.985,
        )
        figure.legend(legend_handles, [item[1] for item in CURVES], loc="upper center", bbox_to_anchor=(0.5, 0.885), ncol=4, frameon=False)
        figure.text(0.5, 0.012, "Screening is withdrawn before the second phase. First-opt uses the total selected by free second-opt; curves show the 20 unsmoothed R0 samples.", ha="center", va="bottom", fontsize=9, color="#444444")
        figure.subplots_adjust(left=0.075, right=0.985, top=0.79, bottom=0.13, wspace=0.25)
        output = output_root / f"free_screening_reduction_{calibration.target_reduction_percent:02d}pct_final_states_vs_r0.png"
        figure.savefig(output, dpi=dpi, facecolor="white")
        plt.close(figure)
        outputs.append(output)
    return outputs


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=min(8, os.cpu_count() or 1))
    parser.add_argument("--plot-only", action="store_true", help="Revalidate saved cells and redraw the five figures without optimization.")
    return parser


def _execute(args) -> int:
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s", handlers=[logging.FileHandler(LOG_ROOT / "run.log", encoding="utf-8"), logging.StreamHandler()], force=True)

    base_settings = load_settings()
    calibrations = calibrate_profiles(base_settings)
    specification, specification_sha256 = _specification(base_settings, calibrations)
    pending = []
    for calibration in calibrations:
        for r0_index in range(len(R0_VALUES)):
            identity = _cell_identity(calibration, r0_index)
            path = _cell_path(calibration.target_reduction_percent, r0_index)
            compatible = _compatible_cell(path, identity, specification_sha256)
            if path.exists() and compatible is None:
                raise RuntimeError(f"incompatible exploration checkpoint already exists: {path}")
            if compatible is None:
                pending.append((calibration, r0_index))
    if args.plot_only and pending:
        raise RuntimeError(f"--plot-only requires all 100 compatible checkpoints; {len(pending)} are missing")

    started = time.perf_counter()
    metadata = {
        **specification,
        "specification_sha256": specification_sha256,
        "status": "running",
        "workers": args.workers,
        "expected_task_count": len(calibrations) * len(R0_VALUES),
        "expected_summary_rows": len(calibrations) * len(R0_VALUES) * len(OBJECTIVES),
        "pending_at_start": len(pending),
        "started_at_utc": _utc_now(),
    }
    _write_json_atomic(OUTPUT_ROOT / "run_metadata.json", metadata)
    logging.info("Exploration: %d tasks, %d compatible, %d pending, %d workers", metadata["expected_task_count"], metadata["expected_task_count"] - len(pending), len(pending), args.workers)

    failures = []
    completed = 0
    if not args.plot_only and args.workers == 1:
        for calibration, r0_index in pending:
            try:
                result = _run_task(calibration, r0_index, specification_sha256)
                completed += 1
                logging.info("Completed %d/%d reduction=%d R0=%.6g cell=%.1fs warnings=%d", completed, len(pending), result["target_reduction_percent"], result["r0"], result["elapsed_seconds"], result["qc_warning_count"])
            except Exception as exception:
                logging.exception("Task failed: reduction=%d R0 index=%d", calibration.target_reduction_percent, r0_index)
                failures.append({"target_reduction_percent": calibration.target_reduction_percent, "r0_index": r0_index, "error": f"{type(exception).__name__}: {exception}"})
    elif not args.plot_only:
        context = multiprocessing.get_context("spawn")
        with ProcessPoolExecutor(max_workers=args.workers, mp_context=context) as pool:
            futures = {pool.submit(_run_task, calibration, r0_index, specification_sha256): (calibration, r0_index) for calibration, r0_index in pending}
            for future in as_completed(futures):
                calibration, r0_index = futures[future]
                completed += 1
                try:
                    result = future.result()
                    elapsed = time.perf_counter() - started
                    eta = (len(pending) - completed) * elapsed / completed if completed else 0.0
                    logging.info("Completed %d/%d reduction=%d R0=%.6g cell=%.1fs elapsed=%.1fs ETA=%.1fs warnings=%d", completed, len(pending), result["target_reduction_percent"], result["r0"], result["elapsed_seconds"], elapsed, eta, result["qc_warning_count"])
                except Exception as exception:
                    logging.exception("Task failed: reduction=%d R0 index=%d", calibration.target_reduction_percent, r0_index)
                    failures.append({"target_reduction_percent": calibration.target_reduction_percent, "r0_index": r0_index, "error": f"{type(exception).__name__}: {exception}"})

    if failures:
        metadata.update({"status": "failed", "finished_at_utc": _utc_now(), "wall_seconds": time.perf_counter() - started, "failures": failures})
        _write_json_atomic(OUTPUT_ROOT / "run_metadata.json", metadata)
        raise RuntimeError(f"{len(failures)} exploration tasks failed; checkpoints were retained")

    rows = aggregate(calibrations, specification_sha256)
    validation = validate_summary(rows, calibrations)
    figures = render_figures(rows, calibrations)
    metadata.update(
        {
            "status": "complete_with_warnings" if validation["warning_cell_count"] else "complete",
            "finished_at_utc": _utc_now(),
            "wall_seconds": time.perf_counter() - started,
            "compatible_task_count": len(calibrations) * len(R0_VALUES),
            "summary_rows": len(rows),
            "warning_cell_count": validation["warning_cell_count"],
            "figures": [path.relative_to(PROJECT_ROOT).as_posix() for path in figures],
            "failures": [],
        }
    )
    _write_json_atomic(OUTPUT_ROOT / "run_metadata.json", metadata)
    logging.info("Finished status=%s rows=%d warnings=%d wall=%.1fs", metadata["status"], len(rows), validation["warning_cell_count"], metadata["wall_seconds"])
    for figure in figures:
        print(figure.relative_to(PROJECT_ROOT).as_posix())
    return 0


def main(argv: list[str] | None = None) -> int:
    args = _parser().parse_args(argv)
    if args.workers < 1:
        raise ValueError("workers must be positive")
    OUTPUT_ROOT.mkdir(parents=True, exist_ok=True)
    LOG_ROOT.mkdir(parents=True, exist_ok=True)
    with _single_instance_lock(LOG_ROOT / "run.lock"):
        return _execute(args)


if __name__ == "__main__":
    raise SystemExit(main())


__all__ = ["Calibration", "R0_VALUES", "TARGET_REDUCTIONS_PERCENT", "aggregate", "calibrate_profiles", "main", "render_figures", "retained_effective_infectiousness", "validate_summary"]
