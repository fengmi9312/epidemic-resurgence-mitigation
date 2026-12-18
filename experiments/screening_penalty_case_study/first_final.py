"""Append first-final minimization under the original second-final loss caps."""

from __future__ import annotations

import os

for _thread_variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_thread_variable] = "1"

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime, timezone
import json
import logging
import multiprocessing
from pathlib import Path
import time

import numpy as np

from experiments.free_screening_dynamics.configuration import OBJECTIVES, PROJECT_ROOT, sha256_file
from experiments.free_screening_dynamics.model import PolicyEvaluator, build_experiment_context
from .artifacts import provenance, trajectory_key, write_csv, write_json, write_npz
from .configuration import DEFAULT_CONFIG, PENALTIES, PHASES, load_settings, writable
from .optimization import _local_candidate, _restore_roundoff_feasibility, penalty_values
from .trajectories import simulate_policy
from .validation import validate_natural_removal_arrays


STRATEGY = "first_final"


def _read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def _check_hashes(root, hashes):
    for relative, expected in hashes.items():
        if sha256_file(root / relative) != expected:
            raise ValueError(f"source artifact changed: {relative}")


def _source(settings):
    original = _read_json(settings.output_root / "run_metadata.json")
    hashes = {row["file"]: row["sha256"] for row in original["trajectory_files"]}
    hashes.update(original["aggregate_files"])
    hashes.update({row["file"]: row["sha256"] for row in original["optimization_files"]})
    hashes.update({name: sha256_file(settings.output_root / name) for name in ("validation.json", "run_metadata.json")})
    if len(hashes) != 57:
        raise ValueError("the original 57 case-study artifacts are required")
    _check_hashes(settings.output_root, hashes)
    sources = {component: provenance(settings, component) for component in ("optimization", "trajectories")}
    for component, current in sources.items():
        name = "trajectory_provenance" if component == "trajectories" else "optimization_provenance"
        if current != original[name]:
            raise ValueError(f"original {component} scientific provenance changed")
    return {"source_artifact_hashes": hashes, "source_validation": _read_json(settings.output_root / "validation.json"),
            "provenance": sources, "driver_file": Path(__file__).resolve().relative_to(PROJECT_ROOT).as_posix(),
            "driver_sha256": sha256_file(Path(__file__)), "study_config_sha256": sha256_file(settings.config_path)}


def _diverse_starts(rates, first, second, baseline_second, cap, count):
    eligible = np.flatnonzero(second <= baseline_second * (1.0 + cap))
    order = eligible[np.argsort(first[eligible], kind="stable")]
    selected = []
    for index in order:
        candidate = rates[index]
        if not any(np.max(np.abs(candidate - old)) < 0.025 for old in selected):
            selected.append(candidate.copy())
        if len(selected) >= count:
            break
    return selected


def search_first_final(evaluator, objective, baseline_rates, cap, starts, maxiter):
    """Minimize phase zero while constraining phase one of the same objective."""
    reference = evaluator.evaluate(baseline_rates, strict=True).normalized_totals[objective]
    baseline_first, baseline_second = map(float, reference)
    candidates = {trajectory_key(baseline_rates): np.asarray(baseline_rates, dtype=float).copy()}
    diagnostics = []
    minimum_second = baseline_second

    def totals(rates):
        nonlocal minimum_second
        evaluated = evaluator.evaluate(rates, strict=True).normalized_totals[objective]
        first, second = float(evaluated[0]), float(evaluated[1])
        minimum_second = min(minimum_second, second)
        if second <= baseline_second * (1.0 + cap):
            candidates.setdefault(trajectory_key(rates), np.asarray(rates).copy())
        return first, second

    first_ratio = lambda rates: totals(rates)[0] / baseline_first
    second_ratio = lambda rates: totals(rates)[1] / baseline_second
    constraints = [{"type": "ineq", "fun": lambda rates: 1.0 + cap - second_ratio(rates)}]
    unique = {trajectory_key(rates): np.asarray(rates, dtype=float) for rates in [baseline_rates, *starts]}
    for initial in unique.values():
        totals(initial)
        candidate, diagnostic = _local_candidate(first_ratio, initial, maxiter, constraints=constraints)
        retained = _restore_roundoff_feasibility(candidate, np.asarray(baseline_rates), second_ratio, cap)
        if retained is not None:
            totals(retained)
        diagnostics.append({**diagnostic, "initial_rates": initial.tolist(), "candidate_rates": candidate.tolist(),
                            "retained_feasible": retained is not None, "first_relative_value": first_ratio(candidate),
                            "second_relative_loss": second_ratio(candidate) - 1.0})
    selected = min(list(candidates.values()), key=lambda rates: (totals(rates)[0], totals(rates)[1]))
    return selected, {"method": "strict_shared_and_boundary_candidates_multistart_slsqp", "runs": diagnostics,
                      "start_count": len(diagnostics), "successful_local_runs": sum(row["success"] for row in diagnostics),
                      "feasible_evaluated_candidate_count": len(candidates), "global_optimality_certified": False,
                      "minimum_second_seen_relative_to_original_baseline": minimum_second / baseline_second - 1.0,
                      "baseline_first_normalized": baseline_first, "baseline_second_normalized": baseline_second,
                      "first_relative_value": first_ratio(selected), "second_relative_loss": second_ratio(selected) - 1.0}


def _grid_candidates(objective, baseline_second, caps, count):
    index = OBJECTIVES.index(objective)
    rates, scores, hashes = [], [], {}
    for path in sorted((PROJECT_ROOT / "outputs/screening_boundary_grid/v6_r0_3").glob("case_*.npz")):
        with np.load(path, allow_pickle=False) as payload:
            candidate_rates = np.asarray(payload["screening_rates"], dtype=float).reshape(-1, 4)
            candidate_scores = np.asarray(payload["normalized_totals"], dtype=float)[..., index].reshape(-1, 2)
        if candidate_scores.shape != (len(candidate_rates), 2) or not np.isfinite(candidate_scores).all():
            raise ValueError(f"invalid boundary grid: {path}")
        rates.append(candidate_rates)
        scores.append(candidate_scores)
        hashes[path.relative_to(PROJECT_ROOT).as_posix()] = sha256_file(path)
    if not rates:
        return [], hashes
    all_rates, all_scores = np.concatenate(rates), np.concatenate(scores)
    proposals = []
    for cap in caps:
        proposals.extend(_diverse_starts(all_rates, all_scores[:, 0], all_scores[:, 1], baseline_second, cap, count))
    return proposals, hashes


def _optimization_worker(config_path, objective, source):
    settings = load_settings(Path(config_path))
    path = settings.output_root / STRATEGY / "optimization" / f"{objective}.json"
    if path.exists():
        saved = _read_json(path)
        if saved["source"] != source:
            raise ValueError("saved extension optimization has different provenance")
        return saved
    started = time.perf_counter()
    original = _read_json(settings.output_root / "selected_policies.json")
    baseline = next(row for row in original["policies"] if row["objective"] == objective and row["kind"] == "baseline")
    baseline_rates = np.asarray(baseline["screening_rates"])
    reference = baseline["evaluation"]["phases"]
    baseline_first = reference["first"]["normalized_totals"][objective]
    baseline_second = reference["second"]["normalized_totals"][objective]
    context = build_experiment_context(settings.base, settings.r0)
    evaluator = PolicyEvaluator(context, settings.base)
    if not np.allclose(evaluator.evaluate(baseline_rates, strict=True).normalized_totals[objective], [baseline_first, baseline_second], rtol=1e-12, atol=1e-14):
        raise ValueError("original baseline does not match strict replay")
    grid_proposals, grid_hashes = _grid_candidates(objective, baseline_second, settings.loss_caps, settings.penalty_starts)
    proposals = {trajectory_key(rates): np.asarray(rates) for rates in [*original["candidate_screening_rates"], *grid_proposals]}
    rates = np.asarray(list(proposals.values()))
    scores = np.asarray([evaluator.evaluate(row, strict=True).normalized_totals[objective] for row in rates])
    policies, previous = [], baseline_rates
    for cap_index, cap in enumerate(settings.loss_caps):
        best = _diverse_starts(rates, scores[:, 0], scores[:, 1], baseline_second, cap, settings.penalty_starts)
        rng = np.random.default_rng(settings.seed + 50000 + 1000 * OBJECTIVES.index(objective) + cap_index)
        selected, search = search_first_final(evaluator, objective, baseline_rates, cap, [previous, *best, *rng.uniform(size=(4, 4))], settings.local_maxiter)
        evaluation = evaluator.evaluate(selected, strict=True)
        first_ratio = evaluation.normalized_totals[objective][0] / baseline_first
        penalties = {**penalty_values(selected, context.screening_resource_weights), STRATEGY: float(first_ratio)}
        loss = evaluation.normalized_totals[objective][1] / baseline_second - 1.0
        improvements = {}
        for penalty in (*PENALTIES, STRATEGY):
            base = 1.0 if penalty == STRATEGY else baseline["penalties"][penalty]
            value = penalties[penalty]
            absolute = None if base is None or value is None else base - value
            improvements[penalty] = {"absolute_reduction": absolute, "relative_reduction": None if absolute is None or base == 0 else absolute / base}
        policies.append({"policy_id": f"{objective}__first_final__loss_{int(round(cap * 1e6)):06d}ppm", "objective": objective,
                         "kind": STRATEGY, "loss_cap": cap, "screening_rates": selected.tolist(), "trajectory_key": trajectory_key(selected),
                         "evaluation": evaluation.as_dict(context), "penalties": penalties, "penalty_improvements": improvements,
                         "actual_relative_loss": float(loss), "constraint_residual": float(loss - cap), "feasible": bool(loss <= cap + 1e-9),
                         "search_strict_relative_difference": 0.0, "search": search, "baseline_policy_id": baseline["policy_id"]})
        previous = selected
    result = {"objective": objective, "policies": policies, "source": source, "baseline": baseline,
              "candidate_source_hashes": grid_hashes, "strict_candidate_replay_count": len(rates),
              "minimum_pool_second_relative_to_original_baseline": float(np.min(scores[:, 1]) / baseline_second - 1.0),
              "candidate_contract": "all original shared candidates and shortlisted boundary candidates replayed strictly; original baseline retained",
              "elapsed_seconds": time.perf_counter() - started}
    write_json(path, result)
    return result


def _write_tables(settings, context, policies, baselines):
    root = settings.output_root / STRATEGY
    rows, comparisons, cumulative, normalized = [], [], [], []
    for policy in policies:
        baseline = baselines[policy["objective"]]
        evaluation = policy["evaluation"]
        row = {"policy_id": policy["policy_id"], "objective": policy["objective"], "strategy": STRATEGY,
               "loss_cap": policy["loss_cap"], "actual_relative_loss": policy["actual_relative_loss"],
               "constraint_residual": policy["constraint_residual"], "feasible": policy["feasible"],
               "trajectory_key": policy["trajectory_key"], "screening_total": evaluation["screening_total"]}
        row.update({f"screening_{label}": rate for label, rate in zip(("0_19", "20_39", "40_59", "60_plus"), policy["screening_rates"], strict=True)})
        total = evaluation["screening_total"]
        row["oldest_resource_share"] = None if total == 0 else float(context.screening_resource_weights[-1] * policy["screening_rates"][-1] / total)
        for penalty in (*PENALTIES, STRATEGY):
            value = policy["penalties"][penalty]
            base = 1.0 if penalty == STRATEGY else baseline["penalties"][penalty]
            row[f"penalty_{penalty}"] = value
            reduction = None if base is None or value is None else base - value
            comparisons.append({"policy_id": policy["policy_id"], "objective": policy["objective"], "strategy": STRATEGY,
                                "loss_cap": policy["loss_cap"], "actual_relative_loss": policy["actual_relative_loss"],
                                "penalty": penalty, "baseline_penalty": base, "policy_penalty": value,
                                "absolute_reduction": reduction, "relative_reduction": None if reduction is None or base == 0 else reduction / base})
        states, totals = [], []
        for phase, label in zip(("first", "second"), PHASES, strict=True):
            result = evaluation["phases"][phase]
            states.append(result["cumulative_infection_fraction_by_age"])
            totals.append([result["normalized_totals"][metric] for metric in OBJECTIVES])
            for metric in OBJECTIVES:
                value = result["normalized_totals"][metric]
                base = baseline["evaluation"]["phases"][phase]["normalized_totals"][metric]
                row[f"{label}_{metric}_normalized"] = value
                row[f"{label}_{metric}_absolute"] = result["absolute_totals"][metric]
                row[f"{label}_{metric}_relative_change"] = value / base - 1.0
        rows.append(row)
        cumulative.append(states)
        normalized.append(totals)
    write_csv(root / "policies.csv", rows)
    write_csv(root / "penalty_comparison.csv", comparisons)
    fractions = np.asarray(cumulative)
    infections = fractions * context.population_counts
    write_npz(root / "final_states.npz", {"policy_ids": np.asarray([p["policy_id"] for p in policies]),
              "optimized_objectives": np.asarray([p["objective"] for p in policies]), "strategy_labels": np.asarray([STRATEGY] * len(policies)),
              "loss_caps": np.asarray([p["loss_cap"] for p in policies]), "screening_rates": np.asarray([p["screening_rates"] for p in policies]),
              "phase_labels": np.asarray(PHASES), "objective_labels": np.asarray(OBJECTIVES), "age_labels": np.asarray(context.mixing.age_labels),
              "screening_group_labels": np.asarray(context.screening_group_labels), "cumulative_fraction_by_age": fractions,
              "cumulative_infections_by_age": infections, "deaths_by_age": infections * context.ifr,
              "yll_by_age": infections * context.yll_per_infection, "normalized_totals": np.asarray(normalized),
              "absolute_totals": np.asarray(normalized) * context.total_population, "population_counts": context.population_counts,
              "screening_resource_weights": context.screening_resource_weights, "ifr": context.ifr, "yll_per_infection": context.yll_per_infection})


def _trajectory_worker(config_path, rates, source):
    settings = load_settings(Path(config_path))
    key = trajectory_key(rates)
    root = settings.output_root / STRATEGY
    destination = root / "trajectories" / f"{key}.npz"
    if destination.exists():
        with np.load(destination, allow_pickle=False) as arrays:
            if json.loads(str(arrays["provenance_json"].item())) != source or not np.array_equal(arrays["screening_rates"], rates):
                raise ValueError("existing addon trajectory has different provenance or policy")
            diagnostic = json.loads(str(arrays["diagnostics_json"].item()))
            elapsed = float(arrays["elapsed_seconds"])
    else:
        started = time.perf_counter()
        context = build_experiment_context(settings.base, settings.r0)
        result = simulate_policy(context, settings.base, rates, importation_fraction=settings.importation_fraction,
                                 check_importation_fraction=settings.check_importation_fraction, sample_days=settings.sample_days,
                                 max_phase_days=settings.max_phase_days)
        elapsed = time.perf_counter() - started
        diagnostic = result["diagnostics"]
        arrays = {**result["arrays"], "screening_rates": np.asarray(rates), "age_labels": np.asarray(context.mixing.age_labels),
                  "population_counts": context.population_counts, "ifr": context.ifr, "yll_per_infection": context.yll_per_infection,
                  "provenance_json": np.asarray(json.dumps(source, sort_keys=True)),
                  "diagnostics_json": np.asarray(json.dumps(diagnostic, sort_keys=True, allow_nan=False)), "elapsed_seconds": np.asarray(elapsed)}
        write_npz(destination, arrays)
    return {"trajectory_key": key, "file": destination.relative_to(root).as_posix(), "sha256": sha256_file(destination),
            "elapsed_seconds": elapsed, "diagnostics": diagnostic}


def _trajectory_comparison(settings, policies, baselines, records):
    import csv

    root = settings.output_root / STRATEGY
    with (settings.output_root / "trajectory_comparison.csv").open(encoding="utf-8", newline="") as stream:
        original = {(row["policy_id"], row["phase"]): row for row in csv.DictReader(stream)}
    files = {row["trajectory_key"]: row for row in records}
    rows = []
    for policy in policies:
        with np.load(root / files[policy["trajectory_key"]]["file"], allow_pickle=False) as arrays:
            for phase, analytic_phase in zip(PHASES, ("first", "second"), strict=True):
                times = arrays[f"{phase}_time_days"]
                incidence = arrays[f"{phase}_incidence_fraction_by_age_per_day"] @ arrays["population_counts"]
                peak = int(np.argmax(incidence))
                row = {"policy_id": policy["policy_id"], "objective": policy["objective"], "strategy": STRATEGY,
                       "loss_cap": policy["loss_cap"], "phase": phase, "phase_end_day": float(times[-1]),
                       "peak_daily_infections": float(incidence[peak]), "peak_daily_infections_day": float(times[peak])}
                base = original[(baselines[policy["objective"]]["policy_id"], phase)]
                for metric in OBJECTIVES:
                    value = float(arrays[f"{phase}_{metric}_by_age"][-1].sum())
                    reference = policy["evaluation"]["phases"][analytic_phase]["absolute_totals"][metric]
                    row[f"final_{metric}"] = value
                    row[f"{metric}_relative_change_vs_baseline"] = value / float(base[f"final_{metric}"]) - 1.0
                    row[f"{metric}_relative_difference_vs_final_state"] = value / reference - 1.0
                row["actual_primary_relative_loss"] = row[f"{policy['objective']}_relative_change_vs_baseline"]
                rows.append(row)
    write_csv(root / "trajectory_comparison.csv", rows)
    return rows


def _validate(settings, context, policies, baselines, records, comparisons, source):
    errors, warnings = [], []
    evaluator = PolicyEvaluator(context, settings.base)
    max_seed, max_dynamics = 0.0, 0.0
    previous = {objective: 1.0 for objective in OBJECTIVES}
    for policy in policies:
        replay = evaluator.evaluate(policy["screening_rates"], strict=True)
        objective = policy["objective"]
        baseline = baselines[objective]["evaluation"]["phases"]
        first = replay.normalized_totals[objective][0] / baseline["first"]["normalized_totals"][objective]
        loss = replay.normalized_totals[objective][1] / baseline["second"]["normalized_totals"][objective] - 1.0
        if loss > policy["loss_cap"] + 1e-9 or not np.isclose(loss, policy["actual_relative_loss"], rtol=1e-8, atol=1e-11):
            errors.append(f"{policy['policy_id']}: second-final strict constraint mismatch")
        if first > previous[objective] + 1e-10 or not np.isclose(first, policy["penalties"][STRATEGY], atol=1e-12):
            errors.append(f"{policy['policy_id']}: first-final penalty or cap monotonicity mismatch")
        previous[objective] = first
        if loss < -1e-6:
            warnings.append(f"{policy['policy_id']}: second final improves original best-found baseline; original reference retained")
        if policy["search"]["successful_local_runs"] == 0:
            warnings.append(f"{policy['policy_id']}: no optimizer success flag; best strictly feasible evaluated point retained")
        for phase_index, phase in enumerate(("first", "second")):
            saved = policy["evaluation"]["phases"][phase]
            actual = replay.phase_payload(context, phase_index)
            for field in ("cumulative_infection_fraction_by_age", "cumulative_infections_by_age", "expected_deaths_by_age", "expected_yll_by_age"):
                if not np.allclose(saved[field], actual[field], rtol=1e-11, atol=1e-9):
                    errors.append(f"{policy['policy_id']}: {phase}/{field} replay mismatch")
    for record in records:
        key = record["trajectory_key"]
        policy = next(row for row in policies if row["trajectory_key"] == key)
        with np.load(settings.output_root / STRATEGY / record["file"], allow_pickle=False) as arrays:
            if not np.array_equal(arrays["screening_rates"], policy["screening_rates"]):
                errors.append(f"{key}: trajectory rates mismatch")
            for field in ("population_counts", "ifr", "yll_per_infection"):
                if not np.array_equal(arrays[field], getattr(context, field)):
                    errors.append(f"{key}: {field} mismatch")
            for prefix in (*PHASES, "seed_check"):
                errors.extend(f"{key}: {message}" for message in validate_natural_removal_arrays(arrays, context, prefix))
                if not record["diagnostics"][prefix]["converged"]:
                    errors.append(f"{key}/{prefix}: trajectory stopped before convergence")
            for prefix, phase in zip(PHASES, ("first", "second"), strict=True):
                for metric in OBJECTIVES:
                    observed = float(arrays[f"{prefix}_{metric}_by_age"][-1].sum())
                    reference = policy["evaluation"]["phases"][phase]["absolute_totals"][metric]
                    difference = abs(observed / reference - 1.0)
                    max_dynamics = max(max_dynamics, difference)
                    if difference > settings.relative_final_tolerance:
                        warnings.append(f"{key}/{prefix}/{metric}: finite-time and analytical finals differ by {difference:.6g}")
            for metric in OBJECTIVES:
                observed = float(arrays[f"npi_off_{metric}_by_age"][-1].sum())
                checked = float(arrays[f"seed_check_{metric}_by_age"][-1].sum())
                reference = policy["evaluation"]["phases"]["second"]["absolute_totals"][metric]
                difference = abs(observed - checked) / reference
                max_seed = max(max_seed, difference)
                if difference > settings.relative_final_tolerance:
                    errors.append(f"{key}/{metric}: importation sensitivity {difference:.6g} exceeds tolerance")
            first = np.asarray(policy["evaluation"]["phases"]["first"]["cumulative_infection_fraction_by_age"])
            for prefix, seed in (("npi_off", settings.importation_fraction), ("seed_check", settings.check_importation_fraction)):
                if not np.allclose(arrays[f"{prefix}_cumulative_fraction_by_age"][0], first + seed, atol=1e-12, rtol=1e-12):
                    errors.append(f"{key}/{prefix}: initial cumulative state mismatch")
                if not np.allclose(arrays[f"{prefix}_natural_removed_fraction_by_age"][0], first, atol=1e-12, rtol=1e-12):
                    errors.append(f"{key}/{prefix}: initial natural removals mismatch")
    cap_excesses = [{"policy_id": row["policy_id"], "loss_cap": row["loss_cap"], "trajectory_relative_loss": row["actual_primary_relative_loss"],
                    "excess": row["actual_primary_relative_loss"] - row["loss_cap"]} for row in comparisons
                   if row["phase"] == "npi_off" and row["actual_primary_relative_loss"] > row["loss_cap"] + 1e-8]
    if cap_excesses:
        warnings.append(f"{len(cap_excesses)} simulated second finals exceed the analytical cap; definitions kept separate")
    _check_hashes(settings.output_root, source["source_artifact_hashes"])
    return {"schema_version": "1.0", "status": "invalid" if errors else "valid_with_warnings" if warnings else "valid",
            "scope": "full" if records else "optimization", "validated_at_utc": datetime.now(timezone.utc).isoformat(),
            "policy_count": len(policies), "strict_replay_count": len(policies), "trajectory_count": len(records),
            "error_count": len(errors), "errors": errors, "warning_count": len(warnings), "warnings": warnings,
            "maximum_seed_relative_difference": max_seed, "maximum_dynamics_relative_difference": max_dynamics,
            "trajectory_loss_cap_exceedances": cap_excesses, "original_artifacts_unchanged": True,
            "original_artifact_count_checked": len(source["source_artifact_hashes"]),
            "source_validation_status": source["source_validation"]["status"], "source_validation_errors_preserved": source["source_validation"]["errors"],
            "first_final_penalty_contract": "same-objective first-final divided by original baseline first-final; only second final receives loss cap",
            "age_weighting_contract": "population_counts*age_cumulative*IFR/YLL-per-infection at finals; population_counts*natural_removed*IFR/YLL-per-infection over time"}


def run(config_path=DEFAULT_CONFIG, *, workers=3, stage="all"):
    settings = load_settings(Path(config_path))
    if workers < 1 or stage not in ("all", "optimize", "trajectories"):
        raise ValueError("positive workers and a supported stage are required")
    root, logs = writable(settings.output_root / STRATEGY), writable(settings.log_root / STRATEGY)
    root.mkdir(parents=True, exist_ok=True)
    logs.mkdir(parents=True, exist_ok=True)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s", force=True,
                        handlers=[logging.FileHandler(writable(logs / "run.log"), encoding="utf-8"), logging.StreamHandler()])
    started = time.perf_counter()
    source = _source(settings)
    context = build_experiment_context(settings.base, settings.r0)
    metadata = {"schema_version": "1.0", "study": "screening_penalty_first_final_extension", "version": "v6_r0_3", "r0": 3.0,
                "status": "running", "stage": stage, "objectives": list(OBJECTIVES), "loss_caps": list(settings.loss_caps), "strategy": STRATEGY,
                "expected_policy_count": 15, "source_root": settings.output_root.relative_to(PROJECT_ROOT).as_posix(), **source,
                "population_counts": context.population_counts.tolist(), "ifr": context.ifr.tolist(), "yll_per_infection": context.yll_per_infection.tolist(),
                "screening_resource_weights": context.screening_resource_weights.tolist(), "screening_group_labels": list(context.screening_group_labels),
                "age_labels": list(context.mixing.age_labels), "importation_fraction": settings.importation_fraction,
                "check_importation_fraction": settings.check_importation_fraction, "sample_days": settings.sample_days,
                "max_phase_days": settings.max_phase_days, "relative_final_tolerance": settings.relative_final_tolerance,
                "optimization_contract": "min J_first(s)/J_first(original baseline), subject to J_second(s)/J_second(original baseline)<=1+cap; same metric; best found, no global certificate",
                "trajectory_contract": "separate phase clocks, naturally removed first final plus equal per-capita seed for NPI-off, unchanged primary/smaller seed settings",
                "started_at_utc": datetime.now(timezone.utc).isoformat()}
    write_json(root / "metadata.json", metadata)
    if stage == "trajectories":
        results = [_read_json(root / "optimization" / f"{objective}.json") for objective in OBJECTIVES]
        if any(result["source"] != source for result in results):
            raise ValueError("optimization source mismatch")
    else:
        results = []
        with ProcessPoolExecutor(max_workers=min(workers, 3), mp_context=multiprocessing.get_context("spawn")) as pool:
            futures = {pool.submit(_optimization_worker, str(settings.config_path), objective, source): objective for objective in OBJECTIVES}
            for future in as_completed(futures):
                result = future.result()
                results.append(result)
                logging.info("Optimization complete: %s (%.1f seconds)", result["objective"], result["elapsed_seconds"])
    results.sort(key=lambda row: OBJECTIVES.index(row["objective"]))
    policies = [row for result in results for row in result["policies"]]
    baselines = {result["objective"]: result["baseline"] for result in results}
    write_json(root / "selected_policies.json", {"schema_version": "1.0", "policies": policies, "source": source,
               "baseline_policy_ids": {objective: row["policy_id"] for objective, row in baselines.items()},
               "strict_candidate_replay_count": sum(result["strict_candidate_replay_count"] for result in results),
               "global_optimality_certified": False})
    _write_tables(settings, context, policies, baselines)
    metadata["optimization_files"] = [{"objective": result["objective"], "file": f"optimization/{result['objective']}.json",
                                      "sha256": sha256_file(root / "optimization" / f"{result['objective']}.json")} for result in results]
    metadata["policy_count"] = len(policies)
    write_json(root / "metadata.json", metadata)
    records, comparisons = [], []
    if stage != "optimize":
        unique = {policy["trajectory_key"]: policy["screening_rates"] for policy in policies}
        with ProcessPoolExecutor(max_workers=min(workers, len(unique)), mp_context=multiprocessing.get_context("spawn")) as pool:
            futures = {pool.submit(_trajectory_worker, str(settings.config_path), rates, source): key for key, rates in unique.items()}
            for future in as_completed(futures):
                record = future.result()
                records.append(record)
                metadata["trajectory_files"] = records
                write_json(root / "metadata.json", metadata)
                logging.info("Trajectory complete %d/%d: %s (%.1f seconds)", len(records), len(unique), record["trajectory_key"], record["elapsed_seconds"])
        files = {row["trajectory_key"]: row for row in records}
        write_csv(root / "trajectories_index.csv", [{"policy_id": policy["policy_id"], "objective": policy["objective"], "strategy": STRATEGY,
                  "loss_cap": policy["loss_cap"], "trajectory_key": policy["trajectory_key"], "file": files[policy["trajectory_key"]]["file"],
                  "sha256": files[policy["trajectory_key"]]["sha256"]} for policy in policies])
        comparisons = _trajectory_comparison(settings, policies, baselines, records)
    receipt = _validate(settings, context, policies, baselines, records, comparisons, source)
    write_json(root / "validation.json", receipt)
    names = ["selected_policies.json", "policies.csv", "penalty_comparison.csv", "final_states.npz", "validation.json"]
    if stage != "optimize":
        names.extend(("trajectories_index.csv", "trajectory_comparison.csv"))
    metadata.update(status="invalid" if receipt["error_count"] else "complete" if stage != "optimize" else "optimization_complete",
                    aggregate_files={name: sha256_file(root / name) for name in names}, trajectory_files=records,
                    validation_sha256=sha256_file(root / "validation.json"), elapsed_seconds=time.perf_counter() - started,
                    completed_at_utc=datetime.now(timezone.utc).isoformat())
    _check_hashes(settings.output_root, source["source_artifact_hashes"])
    write_json(root / "metadata.json", metadata)
    logging.info("Extension finished: %s, %d errors, %d warnings, %.1f seconds", metadata["status"], receipt["error_count"], receipt["warning_count"], metadata["elapsed_seconds"])
    return receipt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=DEFAULT_CONFIG)
    parser.add_argument("--workers", type=int, default=3)
    parser.add_argument("--stage", choices=("all", "optimize", "trajectories"), default="all")
    args = parser.parse_args()
    receipt = run(args.config, workers=args.workers, stage=args.stage)
    if receipt["error_count"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
