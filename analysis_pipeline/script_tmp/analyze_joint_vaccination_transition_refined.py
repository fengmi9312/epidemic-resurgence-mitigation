"""Compare validated joint-grid refinements with immutable seed results, without smoothing."""
from __future__ import annotations

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import gzip
import hashlib
import json
from pathlib import Path
import time

import numpy as np
import pandas as pd

from experiments.joint_vaccination_transition.refinement_configuration import DEFAULT_CONFIG, ROOT, load_manifest, load_settings, seed_binding
from experiments.joint_vaccination_transition.refinement_run import check_local_gate

KEYS = ["profile", "objective", "r0", "total_index", "budget_index"]
UNITS = {"cumulative_infections": (100.0, "percentage points of population"), "deaths": (100000.0, "deaths per 100,000 population"), "yll": (100000.0, "YLL per 100,000 population")}
KNOWN = {(68, 31), (85, 29), (83, 40), (83, 43)}


def owned(path, owner=ROOT):
    path = Path(path).absolute()
    if not path.is_relative_to(owner) or path.resolve() != path:
        raise ValueError(f"unowned or linked path: {path}")
    return path


def digest(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def read_json(path):
    with (gzip.open if str(path).endswith(".gz") else open)(path, "rt", encoding="utf-8-sig") as stream:
        return json.load(stream)


def stats(values):
    values = np.asarray(values, dtype=float)
    values = values[np.isfinite(values)]
    if not values.size:
        return {"count": 0}
    return {"count": int(values.size), "min": float(values.min()), "mean": float(values.mean()), "median": float(np.median(values)), "p90": float(np.quantile(values, .9)), "p95": float(np.quantile(values, .95)), "p99": float(np.quantile(values, .99)), "max": float(values.max())}


def coordinate(row):
    return {k: (int(row[k]) if k in ("r0", "total_index", "budget_index") else str(row[k])) for k in KEYS}


def direction(values):
    values = np.asarray(values, dtype=float)
    return {**stats(values), "positive_count": int((values > 1e-8).sum()), "negative_count": int((values < -1e-8).sum()), "zero_count": int((np.abs(values) <= 1e-8).sum())}


def jump_stats(group, column):
    """Compare identical adjacent shortage pairs with positive old and new allocation."""
    group = group.sort_values(["budget_index", "total_index"])
    if len(group) != 10201:
        raise ValueError("adjacency requires a full grid")
    amount = "vaccine_used" if column == "vaccine_preference_pp" else "npi_total"
    common = ((group.chosen_method != "analytic_sufficient") & (group[amount] > 1e-10) & (group["old_" + amount] > 1e-10)).to_numpy().reshape(101, 101)
    output = {}
    for label, axis in (("intensity_axis", 1), ("budget_axis", 0)):
        mask = (common[:, :-1] & common[:, 1:]) if axis == 1 else (common[:-1, :] & common[1:, :])
        pair = {}
        for version, key in (("old", "old_" + column), ("new", column)):
            jumps = np.abs(np.diff(group[key].to_numpy().reshape(101, 101), axis=axis))[mask]
            pair[version] = {**stats(jumps), **{f"count_gt_{cutoff:g}_pp": int((jumps > cutoff).sum()) for cutoff in (.5, 1., 2., 5.)}}
        output[label] = pair
    return output


def summarize_group(group, objective):
    factor, unit = UNITS[objective]
    gain = factor * (group.old_joint_final - group.joint_final)
    sequential_gain = factor * (group.sequential_final - group.joint_final)
    old_sequential_gain = factor * (group.old_sequential_final - group.old_joint_final)
    shortage = group.chosen_method != "analytic_sufficient"
    largest = group.loc[gain.idxmax()]
    result = {"cell_count": len(group), "unit": unit, "improvement_threshold_in_reported_units": 1e-6,
              "improved_gt_1e_minus_6_units": int((gain > 1e-6).sum()), "worsened_gt_1e_minus_6_units": int((gain < -1e-6).sum()),
              "old_minus_new": stats(gain), "largest_improvement_coordinate": coordinate(largest),
              "largest_improvement_old": float(factor * largest.old_joint_final), "largest_improvement_new": float(factor * largest.joint_final),
              "shortage_cells": int(shortage.sum()), "old_joint_gain_over_sequential": stats(old_sequential_gain[shortage]), "new_joint_gain_over_sequential": stats(sequential_gain[shortage]),
              "old_historical_warning_cells": int((group.old_warning_count > 0).sum()), "new_historical_warning_cells": int((group.warning_count > 0).sum()),
              "new_refinement_warning_cells": int((group.refinement_warning_count > 0).sum()),
              "max_neighbor_scaled_gap": float(group.final_neighbor_scaled_gap.max()), "final_policy_jump": stats(group.loc[shortage, "final_policy_jump"])}
    if "old_refinement_warning_count" in group:
        result["seed_refinement_warning_cells"] = int((group.old_refinement_warning_count > 0).sum())
    if "final_local_scaled_gap" in group:
        result["local_audit"] = {"coverage_count": int(shortage.sum()), "skipped_sufficient_count": int((~shortage).sum()),
                                  "max_scaled_gap": float(group.final_local_scaled_gap.max()),
                                  "expected_distinct_starts": int(group.final_local_expected_starts.sum()),
                                  "attempted_distinct_starts": int(group.final_local_starts_attempted.sum()),
                                  "unsuccessful_search_calls": int(group.final_local_unsuccessful_count.sum())}
    result["physical_outcome_changes"] = {}
    for outcome, (physical_factor, physical_unit) in UNITS.items():
        field = "joint_" + outcome + "_per_capita"
        change = physical_factor * (group["old_" + field] - group[field])
        result["physical_outcome_changes"][outcome] = {"unit": physical_unit, "old_minus_new": stats(change),
            "decreased_gt_1e_minus_6_units": int((change > 1e-6).sum()), "increased_gt_1e_minus_6_units": int((change < -1e-6).sum())}
    for field, amount in (("vaccine_preference_pp", "vaccine_used"), ("npi_preference_pp", "npi_total")):
        active = shortage & (group[amount] > 1e-10)
        result[field] = {"shortage_positive_allocation_new": direction(group.loc[active, field]),
                         "shortage_positive_allocation_old": direction(group.loc[shortage & (group["old_" + amount] > 1e-10), "old_" + field]),
                         "new_minus_old": stats(group.loc[shortage, field] - group.loc[shortage, "old_" + field]),
                         "cells_changed_gt_1_pp": int((np.abs(group.loc[shortage, field] - group.loc[shortage, "old_" + field]) > 1).sum())}
    result["transitional_intensity_percent_shortage"] = stats(100 * group.loc[shortage, "npi_total"])
    return result


def row_details(task):
    """Explicit task roots and identities remain correct under Windows spawn."""
    source, new_root_text, old_root_text, pin, seed_pin, row_digest, seed_row_digest, version = task
    new_root, old_root = Path(new_root_text), Path(old_root_text)
    path = owned(new_root / "rows" / f"chunk_{source['chunk_index']:02d}" / f"{source['row_id']}.json.gz", new_root)
    if digest(path) != row_digest:
        raise ValueError("validated new row bytes changed")
    record = read_json(path)
    if record["row_id"] != source["row_id"] or record["source"] != source or record["manifest_sha256"] != pin or record["seed_generation_manifest_sha256"] != seed_pin or record["seed_row_sha256"] != seed_row_digest:
        raise ValueError("row identity mismatch")
    historical, seed_refinement, new = Counter(), Counter(), Counter()
    counters = Counter()
    for cell in record["cells"]:
        detail = cell.get("grid_refinement", {})
        historical.update(cell["search_warnings"])
        new.update(detail.get("warnings", []))
        counters["historical_warning_cells"] += bool(cell["search_warnings"])
        counters["refinement_warning_cells"] += bool(detail.get("warnings", []))
        for key in ("search_limit_count", "local_unsuccessful_count", "strong_search_calls", "evaluation_failure_count"):
            counters[key] += detail.get(key, 0)
        counters["refinement_cell_visits"] += detail.get("visits", 0)
        if version == "v3_refinement":
            preserved = cell["seed_refinement_diagnostics"]
            if preserved["version"] != "v2_refinement" or preserved["generation_manifest_sha256"] != seed_pin:
                raise ValueError("preserved v2 search diagnostics have the wrong identity")
            seed_warnings = preserved["grid_refinement"].get("warnings", [])
            seed_refinement.update(seed_warnings)
            counters["seed_refinement_warning_cells"] += bool(seed_warnings)
            for key in ("search_limit_count", "local_unsuccessful_count", "strong_search_calls", "evaluation_failure_count", "visits"):
                counters["seed_refinement_" + key] += preserved["grid_refinement"].get(key, 0)
            if cell["chosen_method"] != "analytic_sufficient":
                expected = detail["final_local_expected_starts"]
                attempted = detail["final_local_starts_attempted"]
                if not 1 <= expected <= 5 or attempted != expected:
                    raise ValueError("local audit did not optimize every distinct start")
                counters["local_audit_coverage_count"] += 1
            else:
                expected, attempted = detail["final_local_expected_starts"], detail["final_local_starts_attempted"]
                if expected != 0 or attempted != 0 or detail["final_local_scaled_gap"] != 0:
                    raise ValueError("analytic cell has unexpected local audit activity")
                counters["local_audit_skipped_sufficient_count"] += 1
            counters["local_audit_expected_distinct_starts"] += expected
            counters["local_audit_attempted_distinct_starts"] += attempted
            counters["local_audit_unsuccessful_count"] += detail["final_local_unsuccessful_count"]
    known = []
    coordinates = sorted(b for i, b in KNOWN if i == source["total_index"])
    if source["profile"] == "v6" and source["r0"] == 5 and source["objective"] == "cumulative_infections" and coordinates:
        old_path = owned(old_root / path.relative_to(new_root), old_root)
        if digest(old_path) != seed_row_digest:
            raise ValueError("validated known-coordinate seed row changed")
        old_record = read_json(old_path)
        if old_record["manifest_sha256"] != seed_pin or old_record["source"] != source:
            raise ValueError("known-coordinate seed identity mismatch")
        for j in coordinates:
            item = {"profile": source["profile"], "objective": source["objective"], "r0": source["r0"], "total_index": source["total_index"], "budget_index": j}
            for label, row in (("old", old_record), ("new", record)):
                cell = row["cells"][j]
                item[label] = {"joint": {k: cell["joint"][k] for k in ("coverage8", "screening4", "npi_total", "vaccine_used", "rt_after_transition", "totals_per_capita")},
                               "historical_warnings": cell["search_warnings"], "refinement_warnings": cell.get("grid_refinement", {}).get("warnings", []),
                               "local_audit": {k: v for k, v in cell.get("grid_refinement", {}).items() if k.startswith("final_local_")},
                               "sequential_burden_percent": 100 * cell["sequential"]["objective_per_capita"]}
            known.append(item)
    return historical, seed_refinement, new, counters, known


def validated_inputs(settings):
    """Bind analysis to accepted artifacts, including archived-version receipts."""
    new_root, old_root, old_final = settings.output_root, settings.seed_root, settings.seed_revision_root
    manifest = load_manifest(settings)
    pin = digest(new_root / "input_manifest.json")
    config_record = next(r for r in manifest["scientific_code_records"] if r["path"] == settings.config_path.relative_to(ROOT).as_posix())
    if digest(settings.config_path) != config_record["sha256"]:
        raise ValueError("analysis configuration differs from the frozen manifest")
    gate, old_gate = read_json(new_root / "validation.json"), read_json(old_final / "validation.json")
    for result in (gate, old_gate):
        if result["error_count"] or result["status"] not in ("valid", "valid_with_warnings") or result["row_count"] != settings.row_count or result["cell_count"] != settings.cell_count:
            raise ValueError("analysis requires complete passed old and new final gates")
    if any(gate.get(k) != v for k, v in {"manifest_sha256": pin, **seed_binding(settings)}.items()):
        raise ValueError("new final gate has inconsistent source identities")
    if digest(old_root / "input_manifest.json") != settings.pins["generation_manifest_sha256"] or old_gate["manifest_sha256"] != settings.pins["generation_manifest_sha256"]:
        raise ValueError("seed generation identity changed")
    if digest(old_final / "validation.json") != settings.pins["validation_sha256"]:
        raise ValueError("seed validation changed")
    if "validation_revision_sha256" in settings.pins:
        if digest(old_final / "revision.json") != settings.pins["validation_revision_sha256"] or old_gate.get("validation_revision_sha256") != settings.pins["validation_revision_sha256"]:
            raise ValueError("seed validation revision changed")
    cells, old_cells = read_json(new_root / "cells_validation.json"), read_json(old_final / "cells_validation.json")
    for owner, result_root, final, cell_gate, manifest_pin in ((new_root, new_root, gate, cells, pin), (old_root, old_final, old_gate, old_cells, settings.pins["generation_manifest_sha256"])):
        if digest(result_root / "cells_validation.json") != final["cells_validation_sha256"] or digest(owner / "prepared.json.gz") != final["prepared_sha256"] or digest(result_root / "summary.csv.gz") != final["summary_sha256"]:
            raise ValueError("validated result links changed")
        if cell_gate["error_count"] or cell_gate["status"] not in ("valid", "valid_with_warnings") or cell_gate["manifest_sha256"] != manifest_pin or set(cell_gate["row_digests"]) != set(manifest["expected_row_ids"]):
            raise ValueError("validated row inventory or identity changed")
    if old_gate["summary_sha256"] != settings.pins["summary_sha256"] or old_cells["row_digests"] != manifest["seed_row_digests"]:
        raise ValueError("seed summary or row adoption changed")
    if settings.version == "v3_refinement":
        check_local_gate(gate, settings.cell_count, settings.refinement["acceptance_scaled_tolerance"])
        check_local_gate(cells, settings.cell_count, settings.refinement["acceptance_scaled_tolerance"])
        fields = [k for k in gate if k == "max_local_scaled_gap" or k.startswith("local_audit_")]
        if any(gate[k] != cells[k] for k in fields):
            raise ValueError("local audit certificates differ between cell and final gates")
    return manifest, pin, gate, old_gate, cells, old_cells


def analyze(config=DEFAULT_CONFIG, workers=4):
    started = time.perf_counter()
    if workers < 1:
        raise ValueError("analysis workers must be positive")
    settings = load_settings(config)
    new_root, old_root, old_final = settings.output_root, settings.seed_root, settings.seed_revision_root
    manifest, pin, gate, old_gate, cells_gate, old_cells_gate = validated_inputs(settings)
    old, new = (pd.read_csv(p).sort_values(KEYS).reset_index(drop=True) for p in (old_final / "summary.csv.gz", new_root / "summary.csv.gz"))
    if len(old) != 367236 or len(new) != 367236 or not old[KEYS].equals(new[KEYS]) or new.duplicated(KEYS).any():
        raise ValueError("old/new coordinates do not align")
    unchanged = ["first_final", "vmin", "sequential_final", "vaccine_only_final"]
    if not np.array_equal(old[unchanged].to_numpy(), new[unchanged].to_numpy(), equal_nan=True):
        raise ValueError("fixed comparators changed")
    wanted = ["joint_final", "sequential_final", "warning_count", "vaccine_preference_pp", "npi_preference_pp", "npi_total", "vaccine_used"]
    wanted += ["joint_" + outcome + "_per_capita" for outcome in UNITS]
    if "refinement_warning_count" in old:
        wanted.append("refinement_warning_count")
    combined = pd.concat([new, old[wanted].add_prefix("old_")], axis=1)
    differences = old.joint_final.to_numpy() - new.joint_final.to_numpy()
    if not np.allclose(new.seed_joint_final, old.joint_final, atol=1e-14, rtol=1e-13) or not np.allclose(new.refinement_gain, differences, atol=1e-14, rtol=1e-13):
        raise ValueError("recorded refinement gains differ from aligned summaries")
    diagnostics = ("status", "error_count", "max_neighbor_scaled_gap", "maximum_equation_residual", "maximum_replay_error", "search_warning_count", "refinement_warning_cells")
    result = {"status": "analyzed", "version": settings.version, "config": settings.config_path.relative_to(ROOT).as_posix(), "cell_count": len(combined), "manifest_sha256": pin,
              "seed_binding": seed_binding(settings), "old_summary_sha256": old_gate["summary_sha256"], "new_summary_sha256": gate["summary_sha256"],
              "analysis_source_sha256": digest(Path(__file__)), "unchanged_comparators": unchanged, "all_exactly_nonworsening": bool((differences >= 0).all()),
              "raw_per_capita_increase_max": float(max(0., -differences.min())), "improved_per_capita_gt_1e_minus_12": int((differences > 1e-12).sum()),
              "new_gate_diagnostics": {k: v for k, v in gate.items() if k in diagnostics or k == "max_local_scaled_gap" or k.startswith("local_audit_")},
              "limitations": ["Finite search; no global optimality or uniqueness certificate.", "Allocation jumps are descriptive and are not by themselves a failure or evidence of equivalent optima.", "Preference adjacency metrics use common positive-allocation shortage neighbors and never smooth or replace policies.", "Population-specific profile and objective contrasts are descriptive; initial strategies and inherited susceptibility differ."]}
    result["objectives"] = {objective: summarize_group(group, objective) for objective, group in combined.groupby("objective", sort=True)}
    result["combinations"] = []
    for (profile, objective, r0), group in combined.groupby(["profile", "objective", "r0"], sort=True):
        entry = {"profile": profile, "objective": objective, "r0": int(r0), **summarize_group(group, objective)}
        entry["adjacent_preference_jumps_pp"] = {field: jump_stats(group, field) for field in ("vaccine_preference_pp", "npi_preference_pp")}
        result["combinations"].append(entry)
    selected = combined[(combined.profile == "v6") & (combined.objective == "cumulative_infections") & (combined.r0 == 5)]
    selected = selected[[tuple(x) in KNOWN for x in selected[["total_index", "budget_index"]].to_numpy()]]
    result["known_coordinates"] = [{**coordinate(row), **{key: float(row[key]) for key in ("vaccine_budget", "vaccine_preference_pp", "old_vaccine_preference_pp", "npi_preference_pp", "old_npi_preference_pp", "final_neighbor_scaled_gap")},
                                    "old_burden_percent": 100 * float(row.old_joint_final), "new_burden_percent": 100 * float(row.joint_final), "gain_percentage_points": 100 * float(row.old_joint_final - row.joint_final),
                                    "local_audit": {k: float(row[k]) for k in new.columns if k.startswith("final_local_")}} for _, row in selected.iterrows()]
    sources = read_json(new_root / "prepared.json.gz")["rows"]
    if [s["row_id"] for s in sources] != manifest["expected_row_ids"]:
        raise ValueError("prepared source inventory changed")
    historical, seed_warnings, warnings, counters = Counter(), Counter(), Counter(), Counter()
    result["known_policy_details"] = []
    tasks = [(s, str(new_root), str(old_root), pin, settings.pins["generation_manifest_sha256"], cells_gate["row_digests"][s["row_id"]], old_cells_gate["row_digests"][s["row_id"]], settings.version) for s in sources]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for old_counts, seed_counts, new_counts, counts, known in pool.map(row_details, tasks, chunksize=8):
            historical.update(old_counts)
            seed_warnings.update(seed_counts)
            warnings.update(new_counts)
            counters.update(counts)
            result["known_policy_details"].extend(known)
    if sum(historical.values()) != gate["search_warning_count"] or counters["refinement_warning_cells"] != gate["refinement_warning_cells"]:
        raise ValueError("warning counts differ from final gate")
    if settings.version == "v3_refinement":
        for key in ("local_audit_coverage_count", "local_audit_skipped_sufficient_count", "local_audit_unsuccessful_count"):
            if counters[key] != gate[key]:
                raise ValueError("local row audit counts differ from final certificate")
        if counters["seed_refinement_warning_cells"] != int((old.refinement_warning_count > 0).sum()):
            raise ValueError("preserved v2 warning counts differ from seed summary")
        result["local_audit_certificate"] = {k: v for k, v in result["new_gate_diagnostics"].items() if k == "max_local_scaled_gap" or k.startswith("local_audit_")}
        result["local_audit_certificate"].update(expected_distinct_starts=counters["local_audit_expected_distinct_starts"], attempted_distinct_starts=counters["local_audit_attempted_distinct_starts"])
    result["warnings"] = {"historical_counts_by_type": dict(historical), "seed_refinement_counts_by_type": dict(seed_warnings), "refinement_counts_by_type": dict(warnings), **dict(counters)}
    result["analysis_seconds"] = time.perf_counter() - started
    log = ROOT / "analysis_pipeline/logs/joint_vaccination_transition" / settings.version
    destination = owned(log / "numerical_summary.json", ROOT / "analysis_pipeline/logs")
    if settings.version == "v2_refinement" and destination.exists():
        destination = owned(log / "numerical_summary_reanalysis.json", ROOT / "analysis_pipeline/logs")
    result["analysis_output"] = destination.relative_to(ROOT).as_posix()
    owned(destination.parent, ROOT / "analysis_pipeline/logs").mkdir(parents=True, exist_ok=True)
    temporary = owned(destination.with_suffix(".json.tmp"), ROOT / "analysis_pipeline/logs")
    temporary.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    temporary.replace(destination)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=DEFAULT_CONFIG)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    result = analyze(args.config, args.workers)
    print(json.dumps({key: result[key] for key in ("version", "cell_count", "all_exactly_nonworsening", "improved_per_capita_gt_1e_minus_12", "known_coordinates", "warnings", "analysis_seconds", "analysis_output")}, indent=2))
