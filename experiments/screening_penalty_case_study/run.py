"""Run the R0=3 screening penalty comparison and natural-removal trajectories."""

from __future__ import annotations

import os

for _thread_variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_thread_variable] = "1"

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import asdict
from datetime import datetime, timezone
import json
import logging
import multiprocessing
from pathlib import Path
import platform
import sys
import time

import numpy as np
import scipy

from experiments.free_screening_dynamics.configuration import OBJECTIVES, PROJECT_ROOT, sha256_file
from experiments.free_screening_dynamics.model import build_experiment_context
from .artifacts import provenance, trajectory_key, write_csv, write_json, write_npz
from .configuration import DEFAULT_CONFIG, PENALTIES, PHASES, load_settings, writable


def _optimization_worker(config_path: str, objective: str, source: dict) -> dict:
    from .optimization import optimize_objective

    settings = load_settings(Path(config_path))
    destination = writable(settings.output_root / "optimization" / f"{objective}.json")
    if destination.exists():
        saved = json.loads(destination.read_text(encoding="utf-8"))
        if saved.get("provenance") != source:
            raise ValueError(f"saved optimization has different provenance: {destination}")
        return {"objective": objective, "file": destination.relative_to(settings.output_root).as_posix(), "sha256": sha256_file(destination), "resumed": True}
    started = time.perf_counter()
    context = build_experiment_context(settings.base, settings.r0)
    result = optimize_objective(context, settings.base, objective, loss_caps=settings.loss_caps,
                                baseline_repeats=settings.baseline_repeats, de_maxiter=settings.de_maxiter,
                                de_popsize=settings.de_popsize, penalty_starts=settings.penalty_starts,
                                local_maxiter=settings.local_maxiter, seed=settings.seed)
    result.update(provenance=source, elapsed_seconds=time.perf_counter() - started)
    write_json(destination, result)
    return {"objective": objective, "file": destination.relative_to(settings.output_root).as_posix(), "sha256": sha256_file(destination), "resumed": False}


def read_policies(settings) -> list[dict]:
    selected_path = settings.output_root / "selected_policies.json"
    if selected_path.exists():
        selected = json.loads(selected_path.read_text(encoding="utf-8"))
        return [{**policy, "trajectory_key": trajectory_key(policy["screening_rates"])} for policy in selected["policies"]]
    records = []
    for objective in OBJECTIVES:
        path = settings.output_root / "optimization" / f"{objective}.json"
        result = json.loads(path.read_text(encoding="utf-8"))
        for policy in result["policies"]:
            record = dict(policy)
            record["objective"] = objective
            record["trajectory_key"] = trajectory_key(policy["screening_rates"])
            records.append(record)
    return records


def _select_policies(settings) -> dict:
    from .selection import select_policies

    destination = settings.output_root / "selected_policies.json"
    expected_sources = {objective: sha256_file(settings.output_root / "optimization" / f"{objective}.json") for objective in OBJECTIVES}
    code_hash = sha256_file(Path(__file__).with_name("selection.py"))
    if destination.exists():
        saved = json.loads(destination.read_text(encoding="utf-8"))
        if saved["source_optimization_hashes"] != expected_sources or saved["selection_code_sha256"] != code_hash:
            raise ValueError("saved policy selection has different raw inputs or selection code")
        return saved
    logging.info("Cross-checking the shared candidate pool across all objectives and penalties")
    result = select_policies(settings)
    write_json(destination, result)
    logging.info("Selected %d policies after cross-policy dominance checks", len(result["policies"]))
    return result


def _write_policy_tables(settings, context, policies: list[dict]) -> None:
    baselines = {row["objective"]: row for row in policies if row["kind"] == "baseline"}
    rows, comparisons, cumulative, normalized = [], [], [], []
    for policy in policies:
        evaluation = policy["evaluation"]
        baseline = baselines[policy["objective"]]
        row = {
            "policy_id": policy["policy_id"], "objective": policy["objective"], "strategy": policy["kind"],
            "loss_cap": 0.0 if policy["loss_cap"] is None else policy["loss_cap"],
            "actual_relative_loss": policy["actual_relative_loss"], "constraint_residual": policy["constraint_residual"],
            "feasible": policy["feasible"], "trajectory_key": policy["trajectory_key"],
            "screening_total": evaluation["screening_total"],
        }
        for label, value in zip(("0_19", "20_39", "40_59", "60_plus"), policy["screening_rates"], strict=True):
            row[f"screening_{label}"] = value
        rates = np.asarray(policy["screening_rates"])
        total = evaluation["screening_total"]
        row["oldest_resource_share"] = None if total <= 0 else float(context.screening_resource_weights[-1] * rates[-1] / total)
        for penalty in PENALTIES:
            value, reference = policy["penalties"][penalty], baseline["penalties"][penalty]
            row[f"penalty_{penalty}"] = value
            absolute_reduction = None if value is None or reference is None else reference - value
            relative_reduction = None if absolute_reduction is None or reference == 0 else absolute_reduction / reference
            comparisons.append({
                "policy_id": policy["policy_id"], "objective": policy["objective"], "strategy": policy["kind"],
                "loss_cap": row["loss_cap"], "actual_relative_loss": policy["actual_relative_loss"],
                "penalty": penalty, "baseline_penalty": reference, "policy_penalty": value,
                "absolute_reduction": absolute_reduction, "relative_reduction": relative_reduction,
            })
        policy_cumulative, policy_normalized = [], []
        for phase, label in zip(("first", "second"), PHASES, strict=True):
            phase_result = evaluation["phases"][phase]
            policy_cumulative.append(phase_result["cumulative_infection_fraction_by_age"])
            policy_normalized.append([phase_result["normalized_totals"][metric] for metric in OBJECTIVES])
            for metric in OBJECTIVES:
                value = phase_result["normalized_totals"][metric]
                reference = baseline["evaluation"]["phases"][phase]["normalized_totals"][metric]
                row[f"{label}_{metric}_normalized"] = value
                row[f"{label}_{metric}_absolute"] = phase_result["absolute_totals"][metric]
                row[f"{label}_{metric}_relative_change"] = (value - reference) / reference
        rows.append(row)
        cumulative.append(policy_cumulative)
        normalized.append(policy_normalized)
    write_csv(settings.output_root / "policies.csv", rows)
    write_csv(settings.output_root / "penalty_comparison.csv", comparisons)
    fractions = np.asarray(cumulative, dtype=float)
    infections = fractions * context.population_counts
    write_npz(settings.output_root / "final_states.npz", {
        "policy_ids": np.asarray([policy["policy_id"] for policy in policies]),
        "optimized_objectives": np.asarray([policy["objective"] for policy in policies]),
        "strategy_labels": np.asarray([policy["kind"] for policy in policies]),
        "loss_caps": np.asarray([0.0 if policy["loss_cap"] is None else policy["loss_cap"] for policy in policies]),
        "screening_rates": np.asarray([policy["screening_rates"] for policy in policies]),
        "phase_labels": np.asarray(PHASES), "objective_labels": np.asarray(OBJECTIVES),
        "age_labels": np.asarray(context.mixing.age_labels), "screening_group_labels": np.asarray(context.screening_group_labels),
        "cumulative_fraction_by_age": fractions, "cumulative_infections_by_age": infections,
        "deaths_by_age": infections * context.ifr, "yll_by_age": infections * context.yll_per_infection,
        "normalized_totals": np.asarray(normalized), "absolute_totals": np.asarray(normalized) * context.total_population,
        "population_counts": context.population_counts, "screening_resource_weights": context.screening_resource_weights,
        "ifr": context.ifr, "yll_per_infection": context.yll_per_infection,
    })


def _trajectory_worker(config_path: str, key: str, rates: list[float], source: dict) -> dict:
    from .trajectories import simulate_policy

    settings = load_settings(Path(config_path))
    destination = writable(settings.output_root / "trajectories" / f"{key}.npz")
    if destination.exists():
        with np.load(destination, allow_pickle=False) as saved:
            if json.loads(str(saved["provenance_json"].item())) != source or not np.array_equal(saved["screening_rates"], rates):
                raise ValueError(f"saved trajectory has different provenance or policy: {destination}")
            diagnostics = json.loads(str(saved["diagnostics_json"].item()))
            elapsed = float(saved["elapsed_seconds"])
        return {"trajectory_key": key, "file": destination.relative_to(settings.output_root).as_posix(), "sha256": sha256_file(destination), "elapsed_seconds": elapsed, "diagnostics": diagnostics, "resumed": True}
    started = time.perf_counter()
    context = build_experiment_context(settings.base, settings.r0)
    result = simulate_policy(context, settings.base, np.asarray(rates), importation_fraction=settings.importation_fraction,
                             check_importation_fraction=settings.check_importation_fraction, sample_days=settings.sample_days,
                             max_phase_days=settings.max_phase_days)
    elapsed = time.perf_counter() - started
    arrays = dict(result["arrays"])
    arrays.update(screening_rates=np.asarray(rates), age_labels=np.asarray(context.mixing.age_labels),
                  population_counts=context.population_counts, ifr=context.ifr, yll_per_infection=context.yll_per_infection,
                  provenance_json=np.asarray(json.dumps(source, sort_keys=True)),
                  diagnostics_json=np.asarray(json.dumps(result["diagnostics"], sort_keys=True, allow_nan=False)),
                  elapsed_seconds=np.asarray(elapsed))
    write_npz(destination, arrays)
    return {"trajectory_key": key, "file": destination.relative_to(settings.output_root).as_posix(), "sha256": sha256_file(destination), "elapsed_seconds": elapsed, "diagnostics": result["diagnostics"], "resumed": False}


def _run_optimizations(settings, workers: int, metadata: dict) -> list[dict]:
    source = provenance(settings, "optimization")
    metadata["optimization_provenance"] = source
    records = []
    with ProcessPoolExecutor(max_workers=min(workers, len(OBJECTIVES)), mp_context=multiprocessing.get_context("spawn")) as pool:
        futures = {pool.submit(_optimization_worker, str(settings.config_path), objective, source): objective for objective in OBJECTIVES}
        for future in as_completed(futures):
            records.append(future.result())
            metadata["optimization_files"] = records
            write_json(settings.output_root / "run_metadata.json", metadata)
            logging.info("Optimization complete: %s (%d/%d)", futures[future], len(records), len(OBJECTIVES))
    return records


def _run_trajectories(settings, workers: int, policies: list[dict], metadata: dict) -> list[dict]:
    source = provenance(settings, "trajectories")
    metadata["trajectory_provenance"] = source
    unique = {policy["trajectory_key"]: policy["screening_rates"] for policy in policies}
    records = []
    logging.info("Simulating %d distinct policies with primary and smaller importations", len(unique))
    with ProcessPoolExecutor(max_workers=min(workers, len(unique)), mp_context=multiprocessing.get_context("spawn")) as pool:
        futures = {pool.submit(_trajectory_worker, str(settings.config_path), key, rates, source): key for key, rates in unique.items()}
        for future in as_completed(futures):
            records.append(future.result())
            metadata["trajectory_files"] = records
            write_json(settings.output_root / "run_metadata.json", metadata)
            logging.info("Trajectory complete: %s (%d/%d), %.1f s", futures[future], len(records), len(unique), records[-1]["elapsed_seconds"])
    by_key = {record["trajectory_key"]: record for record in records}
    write_csv(settings.output_root / "trajectories_index.csv", [{
        "policy_id": policy["policy_id"], "objective": policy["objective"], "strategy": policy["kind"],
        "loss_cap": 0.0 if policy["loss_cap"] is None else policy["loss_cap"],
        "trajectory_key": policy["trajectory_key"], "file": by_key[policy["trajectory_key"]]["file"],
        "sha256": by_key[policy["trajectory_key"]]["sha256"],
    } for policy in policies])
    _write_trajectory_comparison(settings, policies)
    return records


def _write_trajectory_comparison(settings, policies: list[dict]) -> None:
    summaries = {}
    for key in {policy["trajectory_key"] for policy in policies}:
        with np.load(settings.output_root / "trajectories" / f"{key}.npz", allow_pickle=False) as arrays:
            summaries[key] = {}
            for phase in PHASES:
                times = arrays[f"{phase}_time_days"]
                daily_infections = arrays[f"{phase}_incidence_fraction_by_age_per_day"] @ arrays["population_counts"]
                peak = int(np.argmax(daily_infections))
                summaries[key][phase] = {
                    "phase_end_day": float(times[-1]), "peak_daily_infections": float(daily_infections[peak]),
                    "peak_daily_infections_day": float(times[peak]),
                    "cumulative_infections": float(arrays[f"{phase}_cumulative_infections_by_age"][-1].sum()),
                    "deaths": float(arrays[f"{phase}_deaths_by_age"][-1].sum()),
                    "yll": float(arrays[f"{phase}_yll_by_age"][-1].sum()),
                }
    baselines = {row["objective"]: row for row in policies if row["kind"] == "baseline"}
    rows = []
    for policy in policies:
        baseline = baselines[policy["objective"]]
        for phase, source_phase in zip(PHASES, ("first", "second"), strict=True):
            summary = summaries[policy["trajectory_key"]][phase]
            base_summary = summaries[baseline["trajectory_key"]][phase]
            row = {"policy_id": policy["policy_id"], "objective": policy["objective"], "strategy": policy["kind"],
                   "loss_cap": 0.0 if policy["loss_cap"] is None else policy["loss_cap"], "phase": phase,
                   "phase_end_day": summary["phase_end_day"], "peak_daily_infections": summary["peak_daily_infections"],
                   "peak_daily_infections_day": summary["peak_daily_infections_day"]}
            for metric in OBJECTIVES:
                reference = policy["evaluation"]["phases"][source_phase]["absolute_totals"][metric]
                row[f"final_{metric}"] = summary[metric]
                row[f"{metric}_relative_change_vs_baseline"] = summary[metric] / base_summary[metric] - 1.0
                row[f"{metric}_relative_difference_vs_final_state"] = summary[metric] / reference - 1.0
            row["actual_primary_relative_loss"] = row[f"{policy['objective']}_relative_change_vs_baseline"]
            rows.append(row)
    write_csv(settings.output_root / "trajectory_comparison.csv", rows)


def run(config_path: Path = DEFAULT_CONFIG, *, workers: int | None = None, stage: str = "all") -> dict:
    settings = load_settings(config_path)
    workers = settings.default_workers if workers is None else workers
    if isinstance(workers, bool) or not isinstance(workers, int) or workers < 1:
        raise ValueError("workers must be a positive integer")
    if stage not in ("all", "optimize", "trajectories"):
        raise ValueError("unknown stage")
    writable(settings.output_root).mkdir(parents=True, exist_ok=True)
    writable(settings.log_root).mkdir(parents=True, exist_ok=True)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s",
                        handlers=[logging.FileHandler(writable(settings.log_root / "run.log"), encoding="utf-8"), logging.StreamHandler()], force=True)
    metadata_path = settings.output_root / "run_metadata.json"
    previous = json.loads(metadata_path.read_text(encoding="utf-8")) if metadata_path.exists() else {}
    if previous and previous.get("study_config_sha256") != sha256_file(settings.config_path):
        raise ValueError("existing experiment uses different settings; preserve the output before changing the configuration")
    metadata = dict(previous)
    metadata.pop("error", None)
    metadata.update(
        schema_version="1.0", study="screening_penalty_case_study", version="v6_r0_3", status="running", stage=stage,
        study_config_path=settings.config_path.relative_to(PROJECT_ROOT).as_posix(), study_config_sha256=sha256_file(settings.config_path),
        r0=settings.r0, objectives=list(OBJECTIVES), loss_caps=list(settings.loss_caps), penalties=list(PENALTIES),
        expected_policy_count=len(OBJECTIVES) * (1 + len(PENALTIES) * len(settings.loss_caps)),
        scientific_parameters={"model": asdict(settings.base.model), "screening": asdict(settings.base.screening)},
        phase_contract="Asymptotic screened first final, followed by cumulative unscreened second final on the infinitesimal-reintroduction major-outbreak branch",
        trajectory_contract="Separate phase clocks; NPI-off starts from asymptotic first final with equal per-capita importation deducted from susceptibles; smaller importation checks terminal stability",
        outcome_contract="Final deaths/YLL use cumulative infections; time-resolved deaths/YLL use natural removal without screening, weighted by IFR/expected YLL per infection",
        penalty_contract={"total": "sum(p*s)", "fairness": "sum((q-p)^2/p)", "age": "1-dot([0,1/3,2/3,1],q)", "resource_share": "q=p*s/sum(p*s); undefined at zero total"},
        importation_fraction=settings.importation_fraction, check_importation_fraction=settings.check_importation_fraction,
        relative_final_tolerance=settings.relative_final_tolerance,
        runtime={"python": sys.version, "numpy": np.__version__, "scipy": scipy.__version__, "platform": platform.platform(), "workers": workers},
        current_stage_started_at_utc=datetime.now(timezone.utc).isoformat(),
    )
    metadata.setdefault("started_at_utc", metadata["current_stage_started_at_utc"])
    write_json(metadata_path, metadata)
    write_json(settings.output_root / "validation.json", {"status": "pending", "stage": stage})
    started = time.perf_counter()
    try:
        if stage in ("all", "optimize"):
            metadata["optimization_files"] = _run_optimizations(settings, workers, metadata)
        else:
            source = provenance(settings, "optimization")
            for objective in OBJECTIVES:
                saved = json.loads((settings.output_root / "optimization" / f"{objective}.json").read_text(encoding="utf-8"))
                if saved.get("provenance") != source:
                    raise ValueError("trajectory stage requires matching optimization provenance")
        selected = _select_policies(settings)
        metadata["selection_code_sha256"] = selected["selection_code_sha256"]
        policies = read_policies(settings)
        context = build_experiment_context(settings.base, settings.r0)
        _write_policy_tables(settings, context, policies)
        metadata["policy_count"] = len(policies)
        metadata["unique_policy_count"] = len({row["trajectory_key"] for row in policies})
        if stage in ("all", "trajectories"):
            metadata["trajectory_files"] = _run_trajectories(settings, workers, policies, metadata)
        names = ["selected_policies.json", "policies.csv", "penalty_comparison.csv", "final_states.npz"]
        if stage != "optimize":
            names.extend(("trajectories_index.csv", "trajectory_comparison.csv"))
        metadata["aggregate_files"] = {name: sha256_file(settings.output_root / name) for name in names}
        metadata["entrypoint_code_files"] = {path.relative_to(PROJECT_ROOT).as_posix(): sha256_file(path) for path in sorted(Path(__file__).parent.glob("*.py"))}
        metadata["status"] = "optimized" if stage == "optimize" else "computed"
        metadata[f"{stage}_wall_seconds"] = time.perf_counter() - started
        write_json(metadata_path, metadata)
        from .validation import validate

        receipt = validate(settings.config_path, require_trajectories=stage != "optimize")
        if receipt["error_count"]:
            raise RuntimeError(f"case-study validation failed: {receipt['errors']}")
        metadata["status"] = "optimized" if stage == "optimize" else receipt["status"].replace("valid", "complete", 1)
        metadata["completed_at_utc"] = datetime.now(timezone.utc).isoformat()
        write_json(metadata_path, metadata)
        logging.info("Stage %s finished in %.1f s: %s", stage, time.perf_counter() - started, metadata["status"])
        return metadata
    except Exception as exc:
        metadata.update(status="failed", error=str(exc))
        write_json(metadata_path, metadata)
        logging.exception("Case study failed")
        raise


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=DEFAULT_CONFIG)
    parser.add_argument("--workers", type=int)
    parser.add_argument("--stage", choices=("all", "optimize", "trajectories"), default="all")
    args = parser.parse_args()
    result = run(args.config, workers=args.workers, stage=args.stage)
    print(json.dumps({"status": result["status"], "policy_count": result["policy_count"], "output": str(load_settings(args.config).output_root)}, indent=2))


if __name__ == "__main__":
    main()
