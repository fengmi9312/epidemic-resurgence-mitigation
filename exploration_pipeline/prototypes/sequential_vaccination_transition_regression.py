"""Bounded no-A regression of formal C against the immutable nine-point pilot.

This owns new diagnostic artifacts only. Pilot B is held fixed while testing
the formal C implementation without A. This is not a single-change ablation:
formal evaluation preserves exact B bytes, DE seed slots are deduplicated, and
the default audit has a smaller stated local-start set. No old A/C endpoint is
supplied to the new search. Each search/audit runs
in a fresh process. This is not the full36 production workflow or its gate.
"""
from __future__ import annotations

import os
for _variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_variable] = "1"

import argparse
from concurrent.futures import ThreadPoolExecutor
from dataclasses import asdict, fields
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys
import time
import uuid

import numpy as np

from experiments.joint_vaccination_transition.engine import policy_vector, source_context
from experiments.joint_vaccination_transition.validation import validate_method
from experiments.sequential_vaccination_transition.configuration import load_config
from experiments.sequential_vaccination_transition.sources import load_case, load_sources
from experiments.sequential_vaccination_transition.optimization import SearchLimits, StageExecutionError, array_sha256, audit_stage, solve_stage

ROOT = Path(__file__).resolve().parents[2]
REVIEW = "exploration_pipeline/logs/sequential_vaccination_transition_pilot/v1/patch_completion_review.json"
REVIEW_SHA = "03f34cf548827ef81dfe87b9a116aac51409506fcdf3dba2a8966961db3018df"
CASES = {(i, b) for i in (74, 75, 76) for b in (24, 25, 26)}


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def owned(path, owner):
    path, owner = Path(path).resolve(), Path(owner).resolve()
    if not owner.is_relative_to(ROOT) or not path.is_relative_to(owner):
        raise ValueError("diagnostic path escapes its repository owner")
    if path.relative_to(ROOT).parts[0] in {"AnalysisData", "AnalysisDataTmp", "ExperimentalData", "ExperimentalDataTmp"}:
        raise ValueError("protected local input path")
    return path


def write_exclusive(path, value, owner):
    path = owned(path, owner)
    temporary = owned(path.with_name(path.name + "." + uuid.uuid4().hex + ".tmp"), owner)
    try:
        with temporary.open("x", encoding="utf-8") as stream:
            json.dump(value, stream, indent=2, ensure_ascii=False, allow_nan=False)
            stream.write("\n")
            stream.flush()
            os.fsync(stream.fileno())
        if os.name == "nt":
            os.rename(owned(temporary, owner), owned(path, owner))
        else:
            os.link(owned(temporary, owner), owned(path, owner))
    finally:
        if temporary.exists():
            owned(temporary, owner).unlink()


def read_pin(record):
    path = owned(ROOT / record["path"], ROOT)
    if sha256(path) != record["sha256"]:
        raise ValueError("input hash mismatch: " + record["path"])
    return json.loads(path.read_text(encoding="utf-8"))


def parse_cases(value):
    result = []
    for text in value.split(","):
        match = re.fullmatch(r"I?(\d+):B?(\d+)", text.strip(), re.IGNORECASE)
        if not match:
            raise ValueError("use I74:B25 coordinate syntax")
        result.append(tuple(map(int, match.groups())))
    if not result or len(result) != len(set(result)) or not set(result) <= CASES:
        raise ValueError("only distinct coordinates in the reviewed 3x3 patch are permitted")
    return result


def verify_code(manifest):
    for record in manifest["code_records"]:
        if sha256(owned(ROOT / record["path"], ROOT)) != record["sha256"]:
            raise ValueError("regression code/config changed during execution")


def worker(manifest_path, manifest_sha, case_name, phase, search_sha=None, audit_sha=None):
    start_wall, start_cpu = time.perf_counter(), time.process_time()
    manifest_path = owned(manifest_path, ROOT / "exploration_pipeline/outputs")
    if sha256(manifest_path) != manifest_sha:
        raise ValueError("regression manifest changed")
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    owner = owned(manifest_path.parent / case_name, manifest_path.parent)
    case = next(item for item in manifest["cases"] if item["name"] == case_name)
    output = owned(owner / (phase + ".json"), owner)
    try:
        verify_code(manifest)
        config = load_config(ROOT / manifest["config"])
        sources = load_sources(config)
        if sources.identity != manifest["source_identity"]:
            raise ValueError("formal source identity changed")
        point = load_case(sources, 12, case["initial_index"], case["budget_index"])
        settings, context = source_context(point["source"]["profile"], point["source"]["r0"])
        b = read_pin(case["pilot_B"])
        if b["error_count"] or b["status"] != "valid_with_warnings":
            raise ValueError("unaccepted pilot B cannot freeze C")
        if b["stage"] != "B" or b["source_coordinates"] != {"initial_index": case["initial_index"], "budget_index": case["budget_index"]} or b.get("freeze_before_stage_C") is not True:
            raise ValueError("pilot B coordinate or freeze contract changed")
        fixed = np.asarray(b["policy"]["coverage8"], dtype=float)
        if array_sha256(fixed) != case["fixed_coverage_sha256"] or b["frozen_coverage_sha256"] != case["fixed_coverage_sha256"]:
            raise ValueError("pilot B coverage changed")
        b_validation = validate_method(context, settings, point["source"], point["cell"]["vaccine_budget"], b["policy"])
        neighbors = [policy_vector(item["cell"]["sequential"]) for item in point["neighbors"]]
        limits = SearchLimits(**manifest["search_limits"])
        preparation_time = {"wall_seconds": time.perf_counter() - start_wall, "cpu_seconds": time.process_time() - start_cpu}
        search_pin = None
        if phase == "search":
            result = solve_stage(context, settings, point["source"], point["cell"], neighbors, "C", case["seed"], limits, fixed=fixed)
        else:
            search_path = owner / "search.json"
            search_pin = sha256(search_path)
            if search_pin != search_sha:
                raise ValueError("independent audit search pin missing or changed")
            search = json.loads(search_path.read_text(encoding="utf-8"))
            if search["error_count"] or search["fixed_coverage_sha256"] != case["fixed_coverage_sha256"]:
                raise ValueError("search did not pass the fixed-B gate")
            if phase == "history_audit":
                audit_path = owner / "audit.json"
                if sha256(audit_path) != audit_sha:
                    raise ValueError("bounded audit prerequisite pin missing or changed")
                audit = json.loads(audit_path.read_text(encoding="utf-8"))
                if audit["error_count"] or audit["status"] != "valid_with_warnings" or audit["numerical_evaluation_failure_count"] != 0 or not np.isfinite(audit["scaled_gap"]) or audit["scaled_gap"] > 1e-6 or audit["expected_distinct_starts"] != audit["attempted_distinct_starts"] or audit["search_record_sha256"] != search_pin or audit["fixed_coverage_sha256"] != case["fixed_coverage_sha256"]:
                    raise ValueError("bounded audit prerequisite failed")
            result = audit_stage(context, settings, point["source"], point["cell"], search, neighbors, limits, fixed=fixed, all_history=phase == "history_audit")
            if sha256(search_path) != search_pin:
                raise ValueError("search artifact changed during independent audit")
        verify_code(manifest)
        if sha256(manifest_path) != manifest_sha:
            raise ValueError("regression manifest changed during worker")
        if load_case(sources, 12, case["initial_index"], case["budget_index"]) != point:
            raise ValueError("loaded source rows changed during worker")
        if phase == "history_audit" and sha256(owner / "audit.json") != audit_sha:
            raise ValueError("bounded audit prerequisite changed during history comparison")
        read_pin(case["pilot_B"])
        result.update({"regression_phase": phase, "worker_pid": os.getpid(), "case_name": case_name,
                       "pilot_B_record": case["pilot_B"], "source_binding": point["binding"], "pilot_B_validation": b_validation,
                       "search_record_sha256": search_pin, "preparation_timing": preparation_time,
                       "worker_total_timing": {"wall_seconds": time.perf_counter() - start_wall, "cpu_seconds": time.process_time() - start_cpu},
                       "loaded_source_rows_reverified_unchanged": True,
                       "neighbor_scope": "old accepted v2 baseline; not a frozen final full-grid neighbor gate", "full_grid_acceptance": False})
        write_exclusive(output, result, owner)
        return 0 if result["error_count"] == 0 else 1
    except Exception as exc:
        failure = {"status": "failed", "phase": phase, "message": str(exc), "exception_type": type(exc).__name__, "worker_pid": os.getpid()}
        if isinstance(exc, StageExecutionError):
            failure["stage_diagnostic"] = exc.diagnostic
        write_exclusive(owner / (phase + ".failure.json"), failure, owner)
        return 1


def run_case(manifest_path, manifest_sha, case, timeout, deadline):
    owner = manifest_path.parent / case["name"]
    outcomes = []
    pins = {}
    phases = ["search", "audit"] + (["history_audit"] if case["compare_history_audit"] else [])
    for phase in phases:
        remaining = min(timeout, deadline - time.monotonic())
        if remaining <= 0:
            outcomes.append({"phase": phase, "status": "not_run_total_wall_limit"})
            break
        command = [sys.executable, "-B", "-m", "exploration_pipeline.prototypes.sequential_vaccination_transition_regression", "--worker-manifest", str(manifest_path), "--worker-manifest-sha", manifest_sha, "--worker-case", case["name"], "--worker-phase", phase]
        for prerequisite in ("search", "audit"):
            if prerequisite in pins:
                command.extend(["--" + prerequisite + "-sha", pins[prerequisite]])
        wall = time.perf_counter()
        with owned(owner / (phase + ".stdout.txt"), owner).open("xb") as out, owned(owner / (phase + ".stderr.txt"), owner).open("xb") as err:
            try:
                executed = subprocess.run(command, cwd=ROOT, stdout=out, stderr=err, timeout=remaining, check=False)
                item = {"phase": phase, "exit_code": executed.returncode, "wall_seconds": time.perf_counter() - wall}
            except subprocess.TimeoutExpired:
                item = {"phase": phase, "exit_code": None, "status": "failed_diagnostic_wall_limit", "wall_seconds": time.perf_counter() - wall}
        outcomes.append(item)
        if item["exit_code"] != 0:
            break
        pins[phase] = sha256(owner / (phase + ".json"))
        item["output_sha256"] = pins[phase]
    passed = len(outcomes) == len(phases) and all(item.get("exit_code") == 0 for item in outcomes)
    result = {"case_name": case["name"], "execution_passed": passed, "phases": outcomes, "full_grid_acceptance": False}
    if passed:
        if any(sha256(owner / (phase + ".json")) != digest for phase, digest in pins.items()):
            raise ValueError("completed regression evidence changed")
        search = json.loads((owner / "search.json").read_text(encoding="utf-8"))
        old_c = read_pin(case["pilot_C"])
        regression_gap = max(0.0, search["final_strict_scaled_score"] - old_c["final_strict_scaled_score"])
        result.update({"C_scaled_gap_vs_old_pilot": regression_gap, "regression_passed": regression_gap <= 1e-6,
                       "old_pilot_C_score": old_c["final_strict_scaled_score"], "new_C_score": search["final_strict_scaled_score"],
                       "new_policy": search["policy"], "old_pilot_C_policy": old_c["policy"]})
    result["status"] = "valid_with_warnings" if passed and result.get("regression_passed") else "failed"
    write_exclusive(owner / "case_result.json", result, owner)
    print(json.dumps({"case": case["name"], "status": result["status"], "phases": outcomes}, ensure_ascii=False), flush=True)
    return result


def run(config_path, cases, output, workers=2, phase_timeout=1200, total_wall_limit=5400):
    wall = time.perf_counter()
    config_path = owned(config_path, ROOT / "config/experiments")
    config = load_config(config_path)
    sources = load_sources(config)
    review = read_pin({"path": REVIEW, "sha256": REVIEW_SHA})
    if not review["complete_bounded_patch_review"]:
        raise ValueError("pilot patch review incomplete")
    output = owned(output, ROOT / "exploration_pipeline/outputs/sequential_vaccination_transition_preparation")
    output.mkdir(parents=True, exist_ok=False)
    code_paths = [Path(__file__), config_path, *(ROOT / "experiments/sequential_vaccination_transition").glob("*.py")]
    manifest = {"schema_version": "1.0", "created_at_utc": datetime.now(timezone.utc).isoformat(), "purpose": "formal C without A implementation regression; fixed accepted pilot B; not a single-change ablation",
                "differences_from_pilot": ["no A endpoint seed", "byte-preserving strict terminal evaluation", "distinct-policy DE seed slots with all candidate evidence retained", "separate process audit with a smaller declared local-start set; three all-history comparisons"],
                "source_identity": sources.identity, "pilot_review": {"path": REVIEW, "sha256": REVIEW_SHA}, "config": config_path.relative_to(ROOT).as_posix(),
                "code_records": [{"path": p.relative_to(ROOT).as_posix(), "sha256": sha256(p)} for p in sorted(code_paths)],
                "search_limits": asdict(SearchLimits(**{f.name: config["search"][f.name] for f in fields(SearchLimits)})),
                "workers": workers, "phase_wall_limit_seconds": phase_timeout, "total_wall_limit_seconds": total_wall_limit,
                "full_grid_acceptance": False, "production_B_computed_in_this_run": False, "cases": []}
    for i, b in cases:
        name = f"I{i:03d}_B{b:03d}"
        stages = {s["stage"]: s for s in review["stages"] if s["coordinate"] == {"total_index": i, "budget_index": b}}
        b_pin = {key: stages["B"][key] for key in ("path", "sha256")}
        c_pin = {key: stages["C"][key] for key in ("path", "sha256")}
        b_record, c_record = read_pin(b_pin), read_pin(c_pin)
        run_path = Path(b_pin["path"]).parent.parent / "run_manifest.json"
        run_pin = next(pin for pin in review["input_file_pins"] if pin["path"] == run_path.as_posix())
        pilot_manifest = read_pin(run_pin)
        if pilot_manifest["search_limits"] != manifest["search_limits"] or pilot_manifest["seed"] != config["seed"]:
            raise ValueError("isolation regression must retain pilot limits and seed")
        if b_record["error_count"] or c_record["error_count"]:
            raise ValueError("pilot stage failed")
        owned(output / name, output).mkdir(exist_ok=False)
        manifest["cases"].append({"name": name, "initial_index": i, "budget_index": b, "seed": config["seed"] + 12 * 1000000 + i * 1000 + b + 200000033,
                                  "pilot_B": b_pin, "pilot_C": c_pin, "fixed_coverage_sha256": array_sha256(b_record["policy"]["coverage8"]), "compare_history_audit": b == 25})
    manifest_path = output / "run_manifest.json"
    write_exclusive(manifest_path, manifest, output)
    manifest_sha = sha256(manifest_path)
    deadline = time.monotonic() + total_wall_limit
    with ThreadPoolExecutor(max_workers=workers) as pool:
        results = list(pool.map(lambda case: run_case(manifest_path, manifest_sha, case, phase_timeout, deadline), manifest["cases"]))
    verify_code(manifest)
    if sha256(manifest_path) != manifest_sha:
        raise ValueError("regression manifest changed")
    for case in manifest["cases"]:
        read_pin(case["pilot_B"])
        read_pin(case["pilot_C"])
    result = {"status": "valid_with_warnings" if all(r["status"] == "valid_with_warnings" for r in results) else "failed", "cases": results,
              "source_and_code_pins_unchanged": load_sources(config).identity == sources.identity, "wall_seconds": time.perf_counter() - wall,
              "independent_review_complete": False, "full_grid_acceptance": False, "production_ready": False}
    if not result["source_and_code_pins_unchanged"]:
        result["status"] = "failed"
    write_exclusive(output / "regression_result.json", result, output)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=ROOT / "config/experiments/sequential_vaccination_transition_v1.json")
    parser.add_argument("--cases")
    parser.add_argument("--output", type=Path)
    parser.add_argument("--workers", type=int, choices=(1, 2), default=2)
    parser.add_argument("--worker-manifest", type=Path)
    parser.add_argument("--worker-manifest-sha")
    parser.add_argument("--search-sha")
    parser.add_argument("--audit-sha")
    parser.add_argument("--worker-case")
    parser.add_argument("--worker-phase", choices=("search", "audit", "history_audit"))
    args = parser.parse_args()
    if args.worker_manifest:
        if not args.worker_case or not args.worker_phase or not args.worker_manifest_sha:
            parser.error("worker case and phase required")
        return worker(args.worker_manifest, args.worker_manifest_sha, args.worker_case, args.worker_phase, args.search_sha, args.audit_sha)
    if not args.cases or not args.output:
        parser.error("cases and a new exclusive output required")
    result = run(args.config, parse_cases(args.cases), args.output, args.workers)
    return 0 if result["status"] == "valid_with_warnings" else 1


if __name__ == "__main__":
    raise SystemExit(main())
