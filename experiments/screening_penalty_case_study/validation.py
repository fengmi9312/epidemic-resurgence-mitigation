"""Validate penalty feasibility, cumulative finals, and natural-removal outcomes."""

from __future__ import annotations

import argparse
import csv
from datetime import datetime, timezone
import json
from pathlib import Path

import numpy as np

from experiments.free_screening_dynamics.configuration import OBJECTIVES, PROJECT_ROOT, sha256_file
from experiments.free_screening_dynamics.model import PolicyEvaluator, build_experiment_context
from .artifacts import provenance, trajectory_key, write_json
from .configuration import DEFAULT_CONFIG, PENALTIES, load_settings


def _penalties(rates, weights) -> dict:
    rates = np.asarray(rates, dtype=float)
    total = float(weights @ rates)
    if total <= 1e-12:
        return {"total": total, "fairness": None, "age": None}
    shares = weights * rates / total
    return {"total": total, "fairness": float(np.sum((shares - weights)**2 / weights)), "age": float(1.0 - np.linspace(0.0, 1.0, 4) @ shares)}


def validate_policy(policy: dict, baseline: dict, context, evaluator) -> list[str]:
    errors = []
    rates = np.asarray(policy["screening_rates"], dtype=float)
    if rates.shape != (4,) or not np.isfinite(rates).all() or np.any((rates < 0.0) | (rates > 1.0)):
        return ["screening rates must be four finite values in [0,1]"]
    replay = evaluator.evaluate(rates, strict=True)
    expected = replay.as_dict(context)
    if not np.isclose(policy["evaluation"]["screening_total"], expected["screening_total"], atol=1e-12, rtol=1e-12):
        errors.append("screening total differs from population-weighted rates")
    for name, value in _penalties(rates, context.screening_resource_weights).items():
        saved = policy["penalties"][name]
        if (value is None and saved is not None) or (value is not None and (saved is None or not np.isclose(saved, value, atol=1e-11, rtol=1e-10))):
            errors.append(f"penalty {name} is inconsistent")
    for phase in ("first", "second"):
        saved = policy["evaluation"]["phases"][phase]
        actual = expected["phases"][phase]
        for name in ("cumulative_infection_fraction_by_age", "cumulative_infections_by_age", "expected_deaths_by_age", "expected_yll_by_age"):
            if not np.allclose(saved[name], actual[name], atol=1e-9, rtol=1e-10):
                errors.append(f"{phase}.{name} differs from strict replay")
        for metric in OBJECTIVES:
            for scale in ("normalized_totals", "absolute_totals"):
                if not np.isclose(saved[scale][metric], actual[scale][metric], atol=1e-10, rtol=1e-10):
                    errors.append(f"{phase}.{scale}.{metric} differs from strict replay")
    objective = policy["objective"]
    reference = baseline["evaluation"]["phases"]["second"]["normalized_totals"][objective]
    value = replay.normalized_totals[objective][1]
    loss = value / reference - 1.0
    if not np.isclose(policy["actual_relative_loss"], loss, atol=1e-10, rtol=1e-8):
        errors.append("saved relative loss is inconsistent")
    cap = 0.0 if policy["loss_cap"] is None else policy["loss_cap"]
    residual = 0.0 if policy["loss_cap"] is None else loss - cap
    if not np.isclose(policy["constraint_residual"], residual, atol=1e-11, rtol=1e-8):
        errors.append("saved constraint residual is inconsistent")
    if bool(policy["feasible"]) != bool(residual <= 1e-9):
        errors.append("feasibility flag is inconsistent with the strict residual")
    if loss > cap + 1e-9:
        errors.append(f"strict relative loss {loss:.12g} exceeds cap {cap}")
    if loss < -1e-6:
        errors.append("selected strategy improves the original health objective; baseline requires refinement")
    if not policy["feasible"]:
        errors.append("selected strategy is marked infeasible")
    kind = policy["kind"]
    if kind != "baseline" and policy["penalties"][kind] > baseline["penalties"][kind] + 1e-7:
        errors.append("selected strategy worsens its targeted penalty despite the feasible baseline")
    return errors


def _validate_comparison_tables(root, policies) -> list[str]:
    errors = []
    by_id = {row["policy_id"]: row for row in policies}
    baselines = {row["objective"]: row for row in policies if row["kind"] == "baseline"}
    with (root / "policies.csv").open(encoding="utf-8", newline="") as stream:
        table = list(csv.DictReader(stream))
    if len(table) != 48 or {row["policy_id"] for row in table} != set(by_id):
        errors.append("policies.csv does not contain the complete selected strategies")
    for row in table:
        policy = by_id.get(row["policy_id"])
        if policy is None:
            continue
        if row["objective"] != policy["objective"] or row["strategy"] != policy["kind"]:
            errors.append(f"{row['policy_id']}: policies.csv identity mismatch")
        for metric in PENALTIES:
            expected = policy["penalties"][metric]
            value = row[f"penalty_{metric}"]
            if (expected is None and value != "") or (expected is not None and not np.isclose(float(value), expected, atol=1e-12, rtol=1e-10)):
                errors.append(f"{row['policy_id']}: policies.csv penalty {metric} mismatch")
    with (root / "penalty_comparison.csv").open(encoding="utf-8", newline="") as stream:
        comparisons = list(csv.DictReader(stream))
    if len(comparisons) != 144 or {(row["policy_id"], row["penalty"]) for row in comparisons} != {(key, penalty) for key in by_id for penalty in PENALTIES}:
        errors.append("penalty_comparison.csv does not contain all 144 comparisons")
    for row in comparisons:
        policy = by_id.get(row["policy_id"])
        if policy is None or row["penalty"] not in PENALTIES:
            continue
        penalty = row["penalty"]
        base = baselines[policy["objective"]]["penalties"][penalty]
        value = policy["penalties"][penalty]
        reduction = None if base is None or value is None else base - value
        relative = None if reduction is None or base == 0.0 else reduction / base
        for name, expected in (("baseline_penalty", base), ("policy_penalty", value), ("absolute_reduction", reduction), ("relative_reduction", relative)):
            if (expected is None and row[name] != "") or (expected is not None and not np.isclose(float(row[name]), expected, atol=1e-12, rtol=1e-10)):
                errors.append(f"{row['policy_id']}/{penalty}: {name} mismatch")
    return errors


def _validate_shared_pool(settings, policies, context, evaluator) -> tuple[list[str], int]:
    path = settings.output_root / "selected_policies.json"
    if not path.exists():
        return [], 0
    payload = json.loads(path.read_text(encoding="utf-8"))
    errors = []
    expected_sources = {objective: sha256_file(settings.output_root / "optimization" / f"{objective}.json") for objective in OBJECTIVES}
    if payload["source_optimization_hashes"] != expected_sources or payload["selection_code_sha256"] != sha256_file(Path(__file__).with_name("selection.py")):
        errors.append("shared-pool selection provenance mismatch")
    if payload.get("provenance") != provenance(settings, "optimization"):
        errors.append("shared-pool scientific provenance mismatch")
    candidates = np.asarray(payload["candidate_screening_rates"], dtype=float)
    if candidates.ndim != 2 or candidates.shape[1] != 4 or not np.isfinite(candidates).all() or np.any((candidates < 0) | (candidates > 1)):
        return errors + ["shared candidates have invalid screening rates"], 0
    scores, penalties = [], []
    for rates in candidates:
        replay = evaluator.evaluate(rates, strict=True)
        scores.append([replay.normalized_totals[objective][1] for objective in OBJECTIVES])
        penalties.append([np.nan if value is None else value for value in _penalties(rates, context.screening_resource_weights).values()])
    scores, penalties = np.asarray(scores), np.asarray(penalties)
    baselines = {row["objective"]: row for row in policies if row["kind"] == "baseline"}
    for objective_index, objective in enumerate(OBJECTIVES):
        reference = baselines[objective]["evaluation"]["phases"]["second"]["normalized_totals"][objective]
        if abs(float(np.min(scores[:, objective_index])) / reference - 1.0) > 1e-9:
            errors.append(f"{objective}: selected baseline is not the best available shared candidate")
        for row in (row for row in policies if row["objective"] == objective and row["kind"] != "baseline"):
            penalty_index = PENALTIES.index(row["kind"])
            eligible = (scores[:, objective_index] / reference - 1.0 <= row["loss_cap"] + 1e-9) & np.isfinite(penalties[:, penalty_index])
            value = row["penalties"][row["kind"]]
            if not np.any(eligible) or value > np.min(penalties[eligible, penalty_index]) + 1.1e-9:
                errors.append(f"{row['policy_id']}: a shared candidate improves the targeted penalty")
            row_score = row["evaluation"]["phases"]["second"]["normalized_totals"][objective]
            dominates = eligible & (scores[:, objective_index] <= row_score - 1e-12 * reference) & (penalties[:, penalty_index] <= value - 1e-12)
            if np.any(dominates):
                errors.append(f"{row['policy_id']}: a shared candidate improves both penalty and health outcome")
    return errors, len(candidates)


def validate_natural_removal_arrays(arrays, context, prefix: str) -> list[str]:
    errors = []
    times = np.asarray(arrays[f"{prefix}_time_days"])
    fields = ("incidence_fraction_by_age_per_day", "cumulative_fraction_by_age", "natural_removed_fraction_by_age",
              "natural_infectious_fraction_by_age", "screening_adjusted_infectious_fraction_by_age",
              "cumulative_infections_by_age", "deaths_by_age", "yll_by_age")
    if times.ndim != 1 or times.size < 2 or times[0] != 0 or not np.isfinite(times).all() or np.any(np.diff(times) <= 0):
        return [f"{prefix}: invalid phase time axis"]
    values = {}
    for name in fields:
        value = np.asarray(arrays[f"{prefix}_{name}"])
        if value.shape != (times.size, 8) or not np.isfinite(value).all():
            errors.append(f"{prefix}.{name} has invalid shape or values")
        elif np.min(value) < -1e-9:
            errors.append(f"{prefix}.{name} contains negative values")
        values[name] = value
    if errors:
        return errors
    cumulative = values["cumulative_fraction_by_age"]
    removed = values["natural_removed_fraction_by_age"]
    natural_infectious = values["natural_infectious_fraction_by_age"]
    if np.max(cumulative) > 1.0 + 1e-10 or np.max(removed - cumulative) > 1e-10:
        errors.append(f"{prefix}: cumulative/natural removal exceeds available mass")
    if not np.allclose(removed + natural_infectious, cumulative, atol=1e-10, rtol=1e-10):
        errors.append(f"{prefix}: natural removal plus natural infectious does not equal cumulative")
    if np.any(values["screening_adjusted_infectious_fraction_by_age"] > natural_infectious + 1e-9):
        errors.append(f"{prefix}: screening-adjusted infectious exceeds natural infectious")
    for name in ("cumulative_fraction_by_age", "natural_removed_fraction_by_age", "deaths_by_age", "yll_by_age"):
        if np.min(np.diff(values[name], axis=0)) < -1e-8:
            errors.append(f"{prefix}.{name} is not nondecreasing")
    for name, expected in {
        "cumulative_infections_by_age": cumulative * context.population_counts,
        "deaths_by_age": removed * context.population_counts * context.ifr,
        "yll_by_age": removed * context.population_counts * context.yll_per_infection,
    }.items():
        if not np.allclose(values[name], expected, atol=1e-7, rtol=1e-11):
            errors.append(f"{prefix}.{name} violates its natural-removal outcome definition")
    if prefix == "npi_on" and (np.max(removed[0]) > 1e-12 or np.max(values["deaths_by_age"][0]) > 1e-7):
        errors.append("NPI-on assigns deaths/removal immediately to initial infections")
    return errors


def validate(config_path: Path = DEFAULT_CONFIG, *, require_trajectories: bool = True) -> dict:
    from .run import read_policies

    settings = load_settings(config_path)
    context = build_experiment_context(settings.base, settings.r0)
    evaluator = PolicyEvaluator(context, settings.base)
    root = settings.output_root
    metadata = json.loads((root / "run_metadata.json").read_text(encoding="utf-8"))
    errors, warnings = [], []
    for name, expected_hash in metadata.get("aggregate_files", {}).items():
        if not (root / name).is_file() or sha256_file(root / name) != expected_hash:
            errors.append(f"aggregate hash mismatch: {name}")
    source = provenance(settings, "optimization")
    for objective in OBJECTIVES:
        path = root / "optimization" / f"{objective}.json"
        payload = json.loads(path.read_text(encoding="utf-8"))
        if payload.get("provenance") != source:
            errors.append(f"{objective}: optimization provenance mismatch")
        record = next((record for record in metadata.get("optimization_files", []) if record["objective"] == objective), {})
        if record.get("sha256") != sha256_file(path):
            errors.append(f"{objective}: optimization file hash mismatch")
        for relative, expected_hash in payload.get("candidate_source_hashes", {}).items():
            candidate_path = (PROJECT_ROOT / relative).resolve()
            if not candidate_path.is_relative_to(PROJECT_ROOT) or not candidate_path.is_file() or sha256_file(candidate_path) != expected_hash:
                errors.append(f"{objective}: candidate source hash mismatch: {relative}")
        baseline_payload = payload["baseline"]
        baseline_row = next(row for row in payload["policies"] if row["kind"] == "baseline")
        score = baseline_row["evaluation"]["phases"]["second"]["normalized_totals"][objective]
        if not np.isclose(baseline_payload["normalized_objective"], score, atol=1e-12, rtol=1e-10) or not np.array_equal(baseline_payload["screening_rates"], baseline_row["screening_rates"]):
            errors.append(f"{objective}: baseline summary differs from its strategy record")
        search = baseline_payload["search"]
        gaps = [max(0.0, run["normalized_objective"] / score - 1.0) for run in search["de_runs"]]
        if not np.allclose(search["independent_relative_gaps"], gaps, atol=1e-12, rtol=1e-10):
            errors.append(f"{objective}: baseline restart gaps are inconsistent")
        agreement = all(gap <= search["relative_agreement_tolerance"] for gap in gaps)
        if search["all_de_restarts_agree"] != agreement:
            errors.append(f"{objective}: baseline agreement flag is inconsistent")
        if not agreement:
            warnings.append(f"{objective}: independent baseline restarts do not all agree within {search['relative_agreement_tolerance']}")
        # Optimizer diagnostics are retained in full; disagreement is not a global-optimum claim.
        if payload.get("warnings"):
            warnings.extend(f"{objective}: {value}" for value in payload["warnings"])
    policies = read_policies(settings)
    if len(policies) != 48 or len({row["policy_id"] for row in policies}) != 48:
        errors.append("expected 48 uniquely identified strategy records")
    errors.extend(_validate_comparison_tables(root, policies))
    pool_errors, candidate_replay_count = _validate_shared_pool(settings, policies, context, evaluator)
    errors.extend(pool_errors)
    expected_identities = {("baseline", None)} | {(penalty, cap) for penalty in PENALTIES for cap in settings.loss_caps}
    for objective in OBJECTIVES:
        subset = [row for row in policies if row["objective"] == objective]
        if {(row["kind"], row["loss_cap"]) for row in subset} != expected_identities or len(subset) != 16:
            errors.append(f"{objective}: incomplete strategy/loss-cap combinations")
            continue
        baseline = next(row for row in subset if row["kind"] == "baseline")
        for policy in subset:
            errors.extend(f"{policy['policy_id']}: {value}" for value in validate_policy(policy, baseline, context, evaluator))
        for penalty in PENALTIES:
            ordered = sorted((row for row in subset if row["kind"] == penalty), key=lambda row: row["loss_cap"])
            if np.any(np.diff([row["penalties"][penalty] for row in ordered]) > 1e-7):
                errors.append(f"{objective}/{penalty}: target penalty worsens when the feasible loss range expands")
    with np.load(root / "final_states.npz", allow_pickle=False) as saved:
        expected = np.asarray([[row["evaluation"]["phases"][phase]["cumulative_infection_fraction_by_age"] for phase in ("first", "second")] for row in policies])
        if not np.array_equal(saved["policy_ids"], [row["policy_id"] for row in policies]) or not np.allclose(saved["cumulative_fraction_by_age"], expected, atol=1e-12, rtol=1e-12):
            errors.append("final-state archive differs from selected policies")
        for name, weights in (("cumulative_infections_by_age", context.population_counts), ("deaths_by_age", context.population_counts * context.ifr), ("yll_by_age", context.population_counts * context.yll_per_infection)):
            if not np.allclose(saved[name], expected * weights, atol=1e-7, rtol=1e-11):
                errors.append(f"final-state {name} does not use cumulative infections")
    trajectory_count = 0
    maximum_seed_relative_difference = 0.0
    maximum_dynamics_relative_difference = 0.0
    trajectory_loss_cap_exceedances = []
    if require_trajectories:
        trajectory_source = provenance(settings, "trajectories")
        unique = {row["trajectory_key"]: row for row in policies}
        with (root / "trajectories_index.csv").open(encoding="utf-8", newline="") as stream:
            index_rows = list(csv.DictReader(stream))
        by_id = {row["policy_id"]: row for row in index_rows}
        if len(index_rows) != 48 or len(by_id) != 48:
            errors.append("trajectory index must map all 48 strategy records")
        for row in policies:
            entry = by_id.get(row["policy_id"], {})
            if entry.get("trajectory_key") != trajectory_key(row["screening_rates"]):
                errors.append(f"{row['policy_id']}: trajectory identity mismatch")
        for key, policy in unique.items():
            path = root / "trajectories" / f"{key}.npz"
            if not path.is_file():
                errors.append(f"missing trajectory: {key}")
                continue
            expected_hash = by_id.get(policy["policy_id"], {}).get("sha256")
            if sha256_file(path) != expected_hash:
                errors.append(f"trajectory hash mismatch: {key}")
            with np.load(path, allow_pickle=False) as arrays:
                if json.loads(str(arrays["provenance_json"].item())) != trajectory_source:
                    errors.append(f"{key}: trajectory provenance mismatch")
                if not np.array_equal(arrays["screening_rates"], policy["screening_rates"]):
                    errors.append(f"{key}: saved trajectory screening rates mismatch")
                for prefix in ("npi_on", "npi_off", "seed_check"):
                    errors.extend(f"{key}: {value}" for value in validate_natural_removal_arrays(arrays, context, prefix))
                diagnostics = json.loads(str(arrays["diagnostics_json"].item()))
                for prefix in ("npi_on", "npi_off", "seed_check"):
                    if not diagnostics[prefix]["converged"]:
                        errors.append(f"{key}/{prefix}: trajectory stopped before convergence")
                for prefix, phase in (("npi_on", "first"), ("npi_off", "second")):
                    observed = arrays[f"{prefix}_cumulative_fraction_by_age"][-1]
                    expected_phase = policy["evaluation"]["phases"][phase]
                    for metric in OBJECTIVES:
                        reference = expected_phase["normalized_totals"][metric]
                        relative_error = abs(float(context.objective_weights[metric] @ observed) / reference - 1.0)
                        maximum_dynamics_relative_difference = max(maximum_dynamics_relative_difference, relative_error)
                        if relative_error > settings.relative_final_tolerance:
                            warnings.append(f"{key}/{prefix}/{metric}: finite-time dynamics differ from asymptotic reference by {relative_error:.6g}")
                observed = arrays["npi_off_cumulative_fraction_by_age"][-1]
                checked = arrays["seed_check_cumulative_fraction_by_age"][-1]
                for metric in OBJECTIVES:
                    reference = policy["evaluation"]["phases"]["second"]["normalized_totals"][metric]
                    difference = abs(float(context.objective_weights[metric] @ (observed - checked))) / reference
                    maximum_seed_relative_difference = max(maximum_seed_relative_difference, difference)
                    if difference > settings.relative_final_tolerance:
                        errors.append(f"{key}/{metric}: importation sensitivity {difference:.6g} exceeds tolerance")
                first = np.asarray(policy["evaluation"]["phases"]["first"]["cumulative_infection_fraction_by_age"])
                for prefix, seed in (("npi_off", settings.importation_fraction), ("seed_check", settings.check_importation_fraction)):
                    if not np.allclose(arrays[f"{prefix}_cumulative_fraction_by_age"][0], first + seed, atol=1e-12, rtol=1e-12):
                        errors.append(f"{key}/{prefix}: reintroduction does not start from the declared first final")
                    if not np.allclose(arrays[f"{prefix}_natural_removed_fraction_by_age"][0], first, atol=1e-12, rtol=1e-12):
                        errors.append(f"{key}/{prefix}: prior natural removals are not preserved")
            trajectory_count += 1
        with (root / "trajectory_comparison.csv").open(encoding="utf-8", newline="") as stream:
            comparisons = list(csv.DictReader(stream))
        expected_comparisons = {(row["policy_id"], phase) for row in policies for phase in ("npi_on", "npi_off")}
        if len(comparisons) != 96 or {(row["policy_id"], row["phase"]) for row in comparisons} != expected_comparisons:
            errors.append("trajectory_comparison.csv must contain all 96 policy-by-phase comparisons")
        for row in comparisons:
            if row["phase"] == "npi_off" and row["strategy"] != "baseline":
                loss, cap = float(row["actual_primary_relative_loss"]), float(row["loss_cap"])
                if loss > cap + 1e-8:
                    trajectory_loss_cap_exceedances.append({"policy_id": row["policy_id"], "loss_cap": cap, "trajectory_relative_loss": loss, "excess": loss - cap})
        if trajectory_loss_cap_exceedances:
            warnings.append(f"{len(trajectory_loss_cap_exceedances)} simulated NPI-off comparisons exceed their analytical final-state loss cap; both definitions are reported separately")
    receipt = {
        "schema_version": "1.0", "status": "invalid" if errors else ("valid_with_warnings" if warnings else "valid"),
        "scope": "full" if require_trajectories else "optimization", "validated_at_utc": datetime.now(timezone.utc).isoformat(),
        "policy_count": len(policies), "strict_replay_count": len(policies), "trajectory_count": trajectory_count,
        "candidate_replay_count": candidate_replay_count,
        "error_count": len(errors), "errors": errors, "warning_count": len(warnings), "warnings": warnings,
        "maximum_seed_relative_difference": maximum_seed_relative_difference,
        "maximum_dynamics_relative_difference": maximum_dynamics_relative_difference,
        "trajectory_loss_cap_exceedances": trajectory_loss_cap_exceedances,
    }
    write_json(root / "validation.json", receipt)
    return receipt


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=DEFAULT_CONFIG)
    parser.add_argument("--optimization-only", action="store_true")
    args = parser.parse_args()
    result = validate(args.config, require_trajectories=not args.optimization_only)
    print(json.dumps(result, indent=2))
    if result["error_count"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
