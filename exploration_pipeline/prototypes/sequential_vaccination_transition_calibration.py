"""Bounded, separately timed formal B/C kernels across 29 declared coordinates.

All sampled B searches and independent audits precede a sample-only B freeze.
This is not a production grid: neighbors are accepted v2, propagation is not
measured here, and this receipt cannot authorize a server submission.
"""
from __future__ import annotations

import os
for _variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_variable] = "1"

import argparse
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys
import time

from experiments.joint_vaccination_transition.engine import policy_vector, source_context
from experiments.sequential_vaccination_transition.artifacts import artifact_root, publish_json, read_record
from experiments.sequential_vaccination_transition.certificates import try_certificate, validate_certificate
from experiments.sequential_vaccination_transition.configuration import ROOT, load_config, owned, sha256_file
from experiments.sequential_vaccination_transition.optimization import SearchLimits, array_sha256, audit_stage, solve_stage
from experiments.sequential_vaccination_transition.sources import load_case, load_sources

BASE_CASES = ((0, 52, 17), (4, 57, 34), (8, 61, 34), (9, 64, 20), (13, 54, 17), (17, 66, 21), (18, 74, 7), (22, 85, 2), (26, 57, 17), (27, 76, 7), (31, 95, 1), (35, 50, 0))
ZERO_CASES = ((0, 52, 0), (17, 66, 0), (31, 95, 0))
BOUNDARY_CASES = ((4, 57, 68), (18, 74, 15), (26, 57, 34))
OWNER = "exploration_pipeline/outputs/sequential_vaccination_transition_preparation"
PHASE_LIMIT_SECONDS = 1200
RUN_LIMIT_SECONDS = 7200
REVIEW = "exploration_pipeline/logs/sequential_vaccination_transition_preparation/v1/completion_review.json"
REVIEW_SHA = "822eadd279a027fdaa962f86be9747241a0221305e0b5a89f1f0ffbf68854756"
CODE = ("experiments/sequential_vaccination_transition/__init__.py", "experiments/sequential_vaccination_transition/configuration.py", "experiments/sequential_vaccination_transition/sources.py", "experiments/sequential_vaccination_transition/optimization.py", "experiments/sequential_vaccination_transition/certificates.py", "experiments/sequential_vaccination_transition/artifacts.py", "exploration_pipeline/prototypes/sequential_vaccination_transition_calibration.py")


def file_record(path):
    path = owned(path)
    return {"path": path.relative_to(ROOT).as_posix(), "sha256": sha256_file(path), "bytes": path.stat().st_size}


def verify_code(manifest):
    expected = [*CODE, manifest["config"]]
    if [r.get("path") for r in manifest["code_records"]] != expected:
        raise ValueError("calibration requires its exact code/config inventory")
    for record in manifest["code_records"]:
        path = owned(record["path"])
        if sha256_file(path) != record["sha256"] or path.stat().st_size != record["bytes"]:
            raise ValueError("calibration code/config changed during execution")


def cases_for_sources(sources):
    """Declare all sample coordinates before any numeric work, without outcome selection."""
    cases = []
    entries = [(p, "base") for p in BASE_CASES] + [(p, "zero_budget") for p in ZERO_CASES] + [(p, "below_threshold") for p in BOUNDARY_CASES]
    for chunk, initial, _ in BASE_CASES[:-1]:
        vmin = sources.rows[(chunk, initial)]["vmin"]
        if vmin is None or not math.isfinite(vmin) or not 0 <= vmin <= 1:
            raise ValueError("declared sufficient-vaccine sample lacks a finite threshold")
        budget = next(b for b in range(101) if b / 100 + 1e-12 >= vmin)
        entries.append(((chunk, initial, budget), "first_sufficient_budget"))
    if len(entries) != 29 or len({p for p, _ in entries}) != 29:
        raise ValueError("calibration requires exactly 29 distinct predeclared coordinates")
    for (chunk, initial, budget), category in entries:
        source = sources.rows[(chunk, initial)]
        cases.append({"name": f"K{chunk:02d}_I{initial:03d}_B{budget:03d}", "chunk_index": chunk, "initial_index": initial, "budget_index": budget,
                      "category": category, "profile": source["profile"], "r0": source["r0"], "objective": source["objective"],
                      "source_vmin": source["vmin"], "row_id": source["row_id"], "source_sha256": hashlib.sha256(json.dumps(source, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()).hexdigest(),
                      "compare_history_audit": (chunk, initial, budget) in BOUNDARY_CASES})
    return cases


def accepted(result, audit=False):
    if result.get("status") not in ("valid", "valid_with_warnings") or type(result.get("error_count")) is not int or result["error_count"] != 0 or result.get("errors") != [] or type(result.get("numerical_evaluation_failure_count")) is not int or result["numerical_evaluation_failure_count"] != 0 or result.get("numerical_failures", []) != []:
        return False
    if audit:
        if type(result.get("expected_distinct_starts")) is not int or type(result.get("attempted_distinct_starts")) is not int or result["expected_distinct_starts"] < 0 or result["expected_distinct_starts"] != result["attempted_distinct_starts"]:
            return False
        for key in ("scaled_gap", "direct_reuse_scaled_gap"):
            value = result.get(key)
            if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value) or not 0 <= value <= 1e-6:
                return False
    return True


def calibration_owner(path):
    owner = artifact_root(path, allow_exploration=True)
    if owner == owned(OWNER) or not owner.is_relative_to(owned(OWNER)):
        raise ValueError("calibration requires its exclusive exploration owner")
    return owner


def validate_manifest(manifest, config, sources):
    if config["config_path"] != "config/experiments/sequential_vaccination_transition_v1.json" or manifest.get("schema_version") != "1.0" or manifest.get("config") != config["config_path"] or manifest.get("search_limits") != config["search"] or manifest.get("source_identity") != sources.identity:
        raise ValueError("calibration source/config/search manifest mismatch")
    if manifest.get("cases") != cases_for_sources(sources):
        raise ValueError("calibration must use its exact 29 predeclared coordinates")
    if type(manifest.get("workers")) is not int or manifest["workers"] not in (1, 2) or manifest.get("phase_wall_limit_seconds") != PHASE_LIMIT_SECONDS or manifest.get("total_wall_limit_seconds") != RUN_LIMIT_SECONDS:
        raise ValueError("calibration worker/time limits changed")
    if any(manifest.get(k) is not v for k, v in (("no_A_stage", True), ("full_grid_acceptance", False), ("production_ready", False))) or manifest.get("neighbor_scope") != "accepted_v2_baselines" or type(manifest.get("propagation_rounds")) is not int or manifest["propagation_rounds"] != 0 or type(manifest.get("retry_count")) is not int or manifest["retry_count"] != 0:
        raise ValueError("calibration scope or retry contract changed")
    review = file_record(REVIEW)
    if review["sha256"] != REVIEW_SHA or manifest.get("formal_C_review") != review:
        raise ValueError("required nine-point implementation review changed")
    verify_code(manifest)


def validate_result_binding(result, case, manifest_sha, phase):
    coordinate = {"row_id": case["row_id"], "chunk_index": case["chunk_index"], "initial_index": case["initial_index"], "budget_index": case["budget_index"]}
    metadata = result.get("calibration", {})
    actual = result.get("source_coordinates", {})
    if result.get("stage") != phase[0] or actual != coordinate or any(type(actual.get(k)) is not int for k in ("chunk_index", "initial_index", "budget_index")) or result.get("source_sha256") != case["source_sha256"] or type(result.get("vaccine_budget")) not in (float, int) or result["vaccine_budget"] != case["budget_index"] / 100:
        raise ValueError("calibration scientific result coordinate/stage/source mismatch")
    if metadata.get("manifest_sha256") != manifest_sha or metadata.get("case_name") != case["name"] or metadata.get("phase") != phase or metadata.get("full_grid_acceptance") is not False or metadata.get("neighbor_scope") != "accepted_v2_baselines" or type(metadata.get("propagation_rounds")) is not int or metadata["propagation_rounds"] != 0:
        raise ValueError("calibration result phase/manifest binding mismatch")


def worker(manifest_path, manifest_sha, case_name, phase, sample_freeze_sha=None):
    started_wall, started_cpu = time.perf_counter(), time.process_time()
    manifest_path = owned(manifest_path)
    owner = calibration_owner(manifest_path.parent)
    if manifest_path != owner / "run_manifest.json" or phase not in ("B_search", "B_audit", "C_search", "C_audit", "C_history"):
        raise ValueError("invalid worker manifest path or phase")
    if sha256_file(manifest_path) != manifest_sha:
        raise ValueError("calibration manifest hash mismatch")
    manifest = read_record(owner, file_record(manifest_path))
    config = load_config(ROOT / manifest["config"])
    sources = load_sources(config)
    validate_manifest(manifest, config, sources)
    matches = [c for c in manifest["cases"] if c["name"] == case_name]
    if len(matches) != 1 or (phase == "C_history" and not matches[0]["compare_history_audit"]):
        raise ValueError("worker case/phase is not predeclared")
    case = matches[0]
    stage = phase[0]
    output_name = case_name + "/" + phase + ".json"
    try:
        verify_code(manifest)
        point = load_case(sources, case["chunk_index"], case["initial_index"], case["budget_index"])
        settings, context = source_context(point["source"]["profile"], point["source"]["r0"])
        limits = SearchLimits(**manifest["search_limits"])
        neighbors = [policy_vector(n["cell"]["vaccine_only" if stage == "B" else "sequential"]) for n in point["neighbors"]]
        fixed, freeze_pin, prerequisites = None, None, []
        if stage == "C":
            freeze_pin = file_record(owner / "sample_B_freeze.json")
            if freeze_pin["sha256"] != sample_freeze_sha:
                raise ValueError("C requires the dispatcher-pinned sample B freeze")
            freeze = read_record(owner, freeze_pin)
            if freeze.get("kind") != "sample_only_B_freeze" or freeze.get("manifest_sha256") != manifest_sha or freeze.get("full_grid_acceptance") is not False:
                raise ValueError("invalid sample B freeze")
            if [item["case_name"] for item in freeze["cases"]] != [item["name"] for item in manifest["cases"]]:
                raise ValueError("incomplete B sample freeze")
            entry = next(c for c in freeze["cases"] if c["case_name"] == case_name)
            b = read_record(owner, entry["search"])
            ba = read_record(owner, entry["audit"])
            if not accepted(b) or not accepted(ba, True) or ba["calibration"]["search_record"] != entry["search"]:
                raise ValueError("frozen B audit did not bind accepted search")
            validate_result_binding(b, case, manifest_sha, "B_search")
            validate_result_binding(ba, case, manifest_sha, "B_audit")
            if b["calibration"]["source_binding"] != point["binding"] or ba["calibration"]["source_binding"] != point["binding"]:
                raise ValueError("frozen B source differs from actual target")
            fixed = b["policy"]["coverage8"]
            if array_sha256(fixed) != entry["coverage_sha256"] or any(v != 0 for v in b["policy"]["screening4"]):
                raise ValueError("frozen B bytes or no-NPI contract changed")
            prerequisites.extend([entry["search"], entry["audit"], freeze_pin])
        preparation = {"wall_seconds": time.perf_counter() - started_wall, "cpu_seconds": time.process_time() - started_cpu}
        search_record = None
        if phase.endswith("search"):
            result = try_certificate(context, settings, point["source"], point["cell"], stage, fixed=fixed)
            if result is None:
                seed = config["seed"] + case["chunk_index"] * 1000000 + case["initial_index"] * 1000 + case["budget_index"] + (100000019 if stage == "B" else 200000033)
                result = solve_stage(context, settings, point["source"], point["cell"], neighbors, stage, seed, limits, fixed=fixed)
        else:
            search_record = file_record(owner / case_name / (stage + "_search.json"))
            search = read_record(owner, search_record)
            if not accepted(search) or search["calibration"]["case_name"] != case_name or search["calibration"]["manifest_sha256"] != manifest_sha:
                raise ValueError("unaccepted or wrong-coordinate search")
            validate_result_binding(search, case, manifest_sha, stage + "_search")
            if search["calibration"]["source_binding"] != point["binding"] or search["calibration"]["sample_B_freeze"] != freeze_pin:
                raise ValueError("search source/freeze prerequisite changed")
            prerequisites.append(search_record)
            if phase == "C_history":
                bounded_pin = file_record(owner / case_name / "C_audit.json")
                bounded = read_record(owner, bounded_pin)
                if not case["compare_history_audit"] or not accepted(bounded, True) or bounded["calibration"]["search_record"] != search_record:
                    raise ValueError("history comparison lacks its bounded audit")
                validate_result_binding(bounded, case, manifest_sha, "C_audit")
                if bounded["calibration"]["sample_B_freeze"] != freeze_pin or bounded["calibration"]["source_binding"] != point["binding"]:
                    raise ValueError("bounded audit source/freeze changed")
                prerequisites.append(bounded_pin)
            if search.get("certificate_kind"):
                scientific_certificate = {k: v for k, v in search.items() if k != "calibration"}
                result = validate_certificate(context, settings, point["source"], point["cell"], scientific_certificate, fixed=fixed)
            else:
                result = audit_stage(context, settings, point["source"], point["cell"], search, neighbors, limits, fixed=fixed, all_history=phase == "C_history")
        validate_manifest(manifest, config, load_sources(config))
        if sha256_file(manifest_path) != manifest_sha or load_case(sources, case["chunk_index"], case["initial_index"], case["budget_index"]) != point:
            raise ValueError("manifest or actual source rows changed during phase")
        for record in prerequisites:
            read_record(owner, record)
        if stage == "C" and result.get("fixed_coverage_sha256") != array_sha256(fixed):
            raise ValueError("C result lost its frozen B byte identity")
        result["calibration"] = {"manifest_sha256": manifest_sha, "case_name": case_name, "phase": phase, "source_binding": point["binding"], "search_record": search_record,
                                 "sample_B_freeze": freeze_pin, "full_grid_acceptance": False, "neighbor_scope": "accepted_v2_baselines", "propagation_rounds": 0,
                                 "preparation_timing": preparation, "worker_total_timing_before_write": {"wall_seconds": time.perf_counter() - started_wall, "cpu_seconds": time.process_time() - started_cpu}, "pid": os.getpid()}
        validate_result_binding(result, case, manifest_sha, phase)
        publish_json(owner, output_name, result)
        return 0 if accepted(result, not phase.endswith("search")) else 1
    except Exception as exc:
        failure = {"status": "failed", "phase": phase, "case_name": case_name, "message": str(exc), "exception_type": type(exc).__name__, "manifest_sha256": manifest_sha}
        if hasattr(exc, "diagnostic"):
            failure["diagnostic"] = exc.diagnostic
        publish_json(owner, case_name + "/" + phase + ".failure.json", failure)
        return 1


def dispatch_phase(owner, manifest_sha, case, phase, deadline, sample_freeze_record=None):
    owner = calibration_owner(owner)
    if phase not in ("B_search", "B_audit", "C_search", "C_audit", "C_history") or not case["name"].startswith("K") or Path(case["name"]).name != case["name"] or any(c in case["name"] for c in ("/", "\\", ":", ".")):
        raise ValueError("invalid dispatcher coordinate or phase")
    remaining = min(PHASE_LIMIT_SECONDS, deadline - time.monotonic())
    if remaining <= 0:
        return {"case_name": case["name"], "phase": phase, "status": "not_run_total_wall_limit", "exit_code": None}
    cmd = [sys.executable, "-B", "-m", "exploration_pipeline.prototypes.sequential_vaccination_transition_calibration", "--worker-manifest", str(owner / "run_manifest.json"), "--worker-manifest-sha", manifest_sha, "--worker-case", case["name"], "--worker-phase", phase]
    if phase.startswith("C"):
        if sample_freeze_record is None:
            raise ValueError("C dispatcher lacks the accepted B freeze pin")
        read_record(owner, sample_freeze_record)
        cmd.extend(["--sample-B-freeze-sha", sample_freeze_record["sha256"]])
    started = time.perf_counter()
    case_owner = calibration_owner(owner / case["name"])
    with (case_owner / (phase + ".stdout.txt")).open("xb") as out, (case_owner / (phase + ".stderr.txt")).open("xb") as err:
        try:
            process = subprocess.run(cmd, cwd=ROOT, stdout=out, stderr=err, timeout=remaining, check=False)
            result = {"case_name": case["name"], "phase": phase, "status": "completed" if process.returncode == 0 else "failed", "exit_code": process.returncode}
        except subprocess.TimeoutExpired:
            result = {"case_name": case["name"], "phase": phase, "status": "phase_wall_limit", "exit_code": None}
    result["subprocess_wall_seconds_including_startup_and_IO"] = time.perf_counter() - started
    if result["exit_code"] == 0:
        record = file_record(owner / case["name"] / (phase + ".json"))
        if not accepted(read_record(owner, record), not phase.endswith("search")):
            result.update(status="failed_saved_gate", exit_code=1)
        validate_result_binding(read_record(owner, record), case, manifest_sha, phase)
        result["record"] = record
    publish_json(owner, case["name"] + "/" + phase + ".execution.json", result)
    print(json.dumps(result, ensure_ascii=False), flush=True)
    return result


def freeze_sample_B(owner, manifest_sha, cases, outcomes):
    """Never publish a partial B barrier, including a timed-out or missing phase."""
    expected = {(c["name"], p) for c in cases for p in ("B_search", "B_audit")}
    actual = {(o["case_name"], o["phase"]) for o in outcomes}
    if len(actual) != len(outcomes) or actual != expected or any(o.get("exit_code") != 0 for o in outcomes):
        raise ValueError("all sampled B searches and audits must pass before any C")
    ledger = {"kind": "sample_only_B_freeze", "manifest_sha256": manifest_sha, "full_grid_acceptance": False, "cases": []}
    for case in cases:
        search_pin = next(o["record"] for o in outcomes if o["case_name"] == case["name"] and o["phase"] == "B_search")
        audit_pin = next(o["record"] for o in outcomes if o["case_name"] == case["name"] and o["phase"] == "B_audit")
        search, audit = read_record(owner, search_pin), read_record(owner, audit_pin)
        if not accepted(search) or not accepted(audit, True) or audit["calibration"]["search_record"] != search_pin:
            raise ValueError("B freeze input failed")
        for item in (search, audit):
            if item["stage"] != "B" or item["calibration"]["case_name"] != case["name"] or item["calibration"]["manifest_sha256"] != manifest_sha:
                raise ValueError("B freeze input binding failed")
        validate_result_binding(search, case, manifest_sha, "B_search")
        validate_result_binding(audit, case, manifest_sha, "B_audit")
        if search["calibration"]["source_binding"] != audit["calibration"]["source_binding"] or any(x != 0 for x in search["policy"]["screening4"]):
            raise ValueError("B freeze source or no-NPI identity changed")
        ledger["cases"].append({"case_name": case["name"], "search": search_pin, "audit": audit_pin, "coverage_sha256": array_sha256(search["policy"]["coverage8"])})
    return publish_json(owner, "sample_B_freeze.json", ledger)


def run(output, workers=2):
    if type(workers) is not int or workers not in (1, 2):
        raise ValueError("calibration permits at most two single-threaded workers")
    start = time.perf_counter()
    if sha256_file(REVIEW) != REVIEW_SHA:
        raise ValueError("nine-point formal implementation review changed")
    config = load_config()
    sources = load_sources(config)
    cases = cases_for_sources(sources)
    owner = calibration_owner(output)
    owner.mkdir(parents=True, exist_ok=False)
    for case in cases:
        (owner / case["name"]).mkdir(exist_ok=False)
    manifest = {"schema_version": "1.0", "purpose": "bounded B/C kernel, analytical, independent audit and IO calibration; excludes propagation and full36 acceptance", "created_at_utc": datetime.now(timezone.utc).isoformat(),
                "config": config["config_path"], "code_records": [file_record(p) for p in (*CODE, config["config_path"])], "source_identity": sources.identity,
                "formal_C_review": file_record(REVIEW), "search_limits": config["search"], "cases": cases, "workers": workers, "phase_wall_limit_seconds": PHASE_LIMIT_SECONDS,
                "total_wall_limit_seconds": RUN_LIMIT_SECONDS, "neighbor_scope": "accepted_v2_baselines", "propagation_rounds": 0, "no_A_stage": True,
                "full_grid_acceptance": False, "production_ready": False, "retry_count": 0}
    manifest_record = publish_json(owner, "run_manifest.json", manifest)
    manifest_sha = manifest_record["sha256"]
    deadline = time.monotonic() + RUN_LIMIT_SECONDS
    outcomes = []
    failure = None
    sample_freeze_record = None
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for phase in ("B_search", "B_audit", "C_search", "C_audit", "C_history"):
            if phase == "C_search":
                try:
                    sample_freeze_record = freeze_sample_B(owner, manifest_sha, cases, outcomes)
                except ValueError as exc:
                    failure = str(exc)
                    break
            previous = {o["case_name"] for o in outcomes if o["phase"] == {"B_audit": "B_search", "C_audit": "C_search", "C_history": "C_audit"}.get(phase) and o.get("exit_code") == 0}
            selected = [c for c in cases if (phase.endswith("search") or c["name"] in previous) and (phase != "C_history" or c["compare_history_audit"])]
            outcomes.extend(pool.map(lambda c: dispatch_phase(owner, manifest_sha, c, phase, deadline, sample_freeze_record), selected))
    validate_manifest(manifest, config, load_sources(config))
    unchanged = sources.identity == load_sources(config).identity and sha256_file(owner / "run_manifest.json") == manifest_sha
    for outcome in outcomes:
        if outcome.get("record"):
            saved = read_record(owner, outcome["record"])
            case = next(c for c in cases if c["name"] == outcome["case_name"])
            validate_result_binding(saved, case, manifest_sha, outcome["phase"])
    if sample_freeze_record is not None:
        read_record(owner, sample_freeze_record)
    expected_count = len(cases) * 4 + sum(c["compare_history_audit"] for c in cases)
    result = {"status": "valid_with_warnings" if len(outcomes) == expected_count and all(o.get("exit_code") == 0 for o in outcomes) and unchanged else "failed",
              "outcomes": outcomes, "failure": failure, "expected_phases": expected_count, "completed_phases": sum(o.get("exit_code") == 0 for o in outcomes),
              "source_and_code_unchanged": unchanged, "wall_seconds": time.perf_counter() - start, "full_grid_acceptance": False, "independent_review_complete": False,
              "production_ready": False, "resources_approved": False, "server_job_ids": [], "propagation_cost_measured": False}
    result["sample_B_freeze"] = sample_freeze_record
    publish_json(owner, "calibration_result.json", result)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--workers", type=int, choices=(1, 2), default=2)
    parser.add_argument("--worker-manifest", type=Path)
    parser.add_argument("--worker-manifest-sha")
    parser.add_argument("--worker-case")
    parser.add_argument("--sample-B-freeze-sha")
    parser.add_argument("--worker-phase", choices=("B_search", "B_audit", "C_search", "C_audit", "C_history"))
    args = parser.parse_args()
    if args.worker_manifest:
        if not all((args.worker_manifest_sha, args.worker_case, args.worker_phase)):
            parser.error("worker manifest hash, case and phase required")
        return worker(args.worker_manifest, args.worker_manifest_sha, args.worker_case, args.worker_phase, args.sample_B_freeze_sha)
    if args.output is None:
        parser.error("new exclusive calibration output required")
    return 0 if run(args.output, args.workers)["status"] == "valid_with_warnings" else 1


if __name__ == "__main__":
    raise SystemExit(main())
