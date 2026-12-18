"""Collect the validated combined review and render its before/after comparison."""

import argparse
from contextlib import contextmanager
from datetime import datetime
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import time

from experiments.closure_equal_settings import client as transport
from experiments.closure_penalty.client import pull_group
from .free_screening_susceptible_critical_extension_submit import (
    BASE_NAMES, BASE_OUTPUT, LOG, MANIFEST, NEW_TARGET_COUNT, OUTPUT, PRIOR_NAMES, PRIOR_OUTPUT,
    PRIOR_TARGET_COUNT, RESULT_ROWS, ROOT, STAGES, TARGET_COUNT, scheduler,
)


DATA_NAMES = PRIOR_NAMES
PLOT_MODULE = "analysis_pipeline.script_tmp.plot_screening_v6_susceptible_critical_extension"
PLOT_RECEIPT = ROOT / "analysis_pipeline/logs/free_screening_susceptible_ensemble/critical_review_v2/plot_receipt.json"
FIGURE = ROOT / "figures/tmp/screening_v6_susceptible_critical_review_155_comparison.png"
SYNC = LOG / "synchronized.json"
COMPLETE = LOG / "completion.json"
READ = transport.read


def released_receipt(path):
    value = READ(path)
    resources = value["resources"]
    chunks = resources["chunks"]
    if (path.parent != LOG / "submissions" or not re.fullmatch(r"submission_\d{8}T\d{6}Z_\d+_released\.json", path.name)
            or value["status"] != "released" or value["manifest"] != scheduler.record(MANIFEST)
            or tuple(job["stage"] for job in value["jobs"]) != STAGES or not 1 <= chunks <= 24
            or resources["physical_tasks"] != chunks + 4
            or (resources["reviewed_rows"], resources["combined_reviewed_rows"], resources["result_rows"])
            != (NEW_TARGET_COUNT, TARGET_COUNT, RESULT_ROWS)):
        raise ValueError("require the exact released extension receipt")
    previous = None
    for job in value["jobs"]:
        if (not re.fullmatch(r"\d+", job["id"]) or job["dependency"] != previous
                or job["count"] != (chunks if job["stage"] == "compute" else 0)):
            raise ValueError("unexpected released dependency or array roster")
        previous = job["id"]
    if len(scheduler.physical(value["jobs"])) != chunks + 4:
        raise ValueError("incomplete physical task roster")
    return value


def transfer_groups(receipt):
    tasks = scheduler.physical(receipt["jobs"])
    streams = [transport.job_stream(job, index, name, log_root=LOG)
               for job, index in tasks.values() for name in ("stdout", "stderr")]
    if len(set(streams)) != 2 * len(tasks):
        raise ValueError("scheduler streams are not unique")
    return [OUTPUT / name for name in DATA_NAMES], streams


def validate_plan(plan, identity, receipt, groups):
    rows = plan["accounting"]["records"]
    tasks = scheduler.physical(receipt["jobs"])
    gate, cell, hashes = (plan[name] for name in ("validation", "cells_validation", "hashes"))
    manifest_sha = receipt["manifest"]["sha256"]
    targets_sha = hashes[transport.remote_path(OUTPUT / "targets.json")]
    new_changed = gate["new_changed_count"]
    if (plan["released_receipt"] != identity or set(rows) != set(tasks)
            or any((row["State"], row["ExitCode"], int(row["AllocCPUS"]), int(row["NNodes"]))
                   != ("COMPLETED", "0:0", tasks[job][0]["cpus"], 1) for job, row in rows.items())
            or set(hashes) != {transport.remote_path(path) for group in groups for path in group}
            or any(not re.fullmatch(r"[a-f0-9]{64}", digest) for digest in hashes.values())
            or any((check["status"], check["error_count"], check["execution_manifest_sha256"], check["targets_sha256"])
                   != ("valid", 0, manifest_sha, targets_sha) for check in (gate, cell))
            or (gate["rows"], gate["target_count"], gate["new_target_count"], cell["target_count"])
            != (RESULT_ROWS, TARGET_COUNT, NEW_TARGET_COUNT, NEW_TARGET_COUNT)
            or gate["prior_changed_count"] != PRIOR_TARGET_COUNT or gate["changed_count"] != PRIOR_TARGET_COUNT + new_changed
            or not 0 <= new_changed == cell["changed_count"] <= NEW_TARGET_COUNT
            or set(gate["files"]) != set(DATA_NAMES[:-1])):
        raise ValueError("synchronization requires all physical tasks and both scientific gates to pass")
    pins = {item["path"]: item for item in READ(MANIFEST)["baseline_files"]}
    for field, output, names in (("baseline", BASE_OUTPUT, BASE_NAMES), ("prior_review", PRIOR_OUTPUT, PRIOR_NAMES)):
        expected = {name: scheduler.record(output / name) for name in names}
        if gate[field] != expected or any(pins.get(item["path"]) != item for item in expected.values()):
            raise ValueError(f"the accepted combined outputs do not bind the immutable {field} artifacts")
    for name, item in gate["files"].items():
        path = OUTPUT / name
        if item["path"] != path.relative_to(ROOT).as_posix() or item["sha256"] != hashes[transport.remote_path(path)]:
            raise ValueError(f"scientific acceptance digest differs for {name}")


def synchronize(receipt, identity, costs, owner, resume):
    groups = transfer_groups(receipt)
    started = time.monotonic()
    if resume is None:
        paths = [transport.remote_path(path) for group in groups for path in group]
        if transport.remote(["realpath", "-m", "--", *paths], owner).splitlines() != paths:
            raise ValueError("remote transfer source resolves outside its exact data or log owner")
        validation, cells = [json.loads(transport.remote(["cat", "--", transport.remote_path(OUTPUT / name)], owner))
                             for name in ("validation.json", "cells_validation.json")]
        lines = transport.remote(["sha256sum", "--", *paths], owner, 180).splitlines()
        hashes = {name: digest for digest, name in (line.split("  ", 1) for line in lines)}
        plan = {"released_receipt": identity, "validation": validation, "cells_validation": cells,
                "hashes": hashes, "accounting": costs, "verified_utc": scheduler.now()}
    else:
        if resume.parent.parent != LOG / "client" or resume.name != "sync_plan.json":
            raise ValueError("use the exact saved synchronization plan")
        plan = READ(resume)
    validate_plan(plan, identity, receipt, groups)
    plan_path = owner / "sync_plan.json"
    scheduler.save(plan_path, plan)
    for group in groups:
        pull_group(group, plan["hashes"], owner, omit_dirs=group == groups[0])
    if READ(OUTPUT / "validation.json") != plan["validation"] or READ(OUTPUT / "cells_validation.json") != plan["cells_validation"]:
        raise ValueError("a local scientific gate differs from the verified synchronization plan")
    for name, item in plan["validation"]["files"].items():
        if scheduler.record(OUTPUT / name) != item:
            raise ValueError(f"local scientific artifact differs for {name}")
    sync = {"released_receipt": identity, "phase": "synchronized", "synchronized_utc": scheduler.now(),
            "validation": plan["validation"], "accounting": plan["accounting"],
            "synchronization_seconds": time.monotonic() - started, "transfer_plan": scheduler.record(plan_path),
            "files": [scheduler.record(path) for group in groups for path in group]}
    scheduler.save(SYNC, sync)
    return sync


def finish(sync, identity, owner, explanation):
    if sync["released_receipt"] != identity or any(scheduler.record(ROOT / item["path"]) != item for item in sync["files"]):
        raise ValueError("local synchronized data or logs differ from the released chain")
    warnings = [{"file": item, "text": scheduler.checked(ROOT / item["path"]).read_text(encoding="utf-8", errors="replace")}
                for item in sync["files"] if item["path"].endswith(".err") and item["bytes"]]
    if warnings:
        path = LOG / "stderr_review.json"
        transport.reuse(path, {"streams": warnings})
        if not explanation or not explanation.strip():
            raise ValueError(f"review nonempty scheduler stderr in {path} before plotting")
    started = time.monotonic()
    plot_run = None
    if not PLOT_RECEIPT.exists():
        result = subprocess.run([sys.executable, "-B", "-m", PLOT_MODULE], cwd=ROOT, check=False, timeout=1200,
                                capture_output=True, text=True, encoding="utf-8", errors="replace")
        plot_run = owner / "plot_run.json"
        scheduler.save(plot_run, {"returncode": result.returncode, "stdout": result.stdout, "stderr": result.stderr,
                                  "elapsed_seconds": time.monotonic() - started})
        if result.returncode:
            raise RuntimeError(f"plotting failed; see {plot_run}")
    plot = READ(PLOT_RECEIPT)
    figure = scheduler.record(FIGURE)
    expected = [scheduler.record(output / name) for output, names in
                ((BASE_OUTPUT, BASE_NAMES), (PRIOR_OUTPUT, PRIOR_NAMES), (OUTPUT, DATA_NAMES)) for name in names]
    gate = sync["validation"]
    if (plot["status"] != "complete" or plot["figure"] != figure
            or sorted(plot["sources"], key=lambda item: item["path"]) != sorted(expected, key=lambda item: item["path"])
            or (plot["reviewed_count"], plot["updated_count"], plot["prior_updated_count"], plot["new_updated_count"])
            != (TARGET_COUNT, gate["changed_count"], PRIOR_TARGET_COUNT, gate["new_changed_count"])):
        raise ValueError("comparison figure receipt differs from the verified original and combined results")
    scheduler.save(COMPLETE, {**sync, "phase": "complete", "completed_utc": scheduler.now(), "figure": figure,
                   "figure_receipt": scheduler.record(PLOT_RECEIPT), "plotting_seconds": READ(plot_run)["elapsed_seconds"] if plot_run else None,
                   "plot_run": scheduler.record(plot_run) if plot_run else None, "stderr_explanation": explanation})


@contextmanager
def collection_lock():
    path = scheduler.checked(LOG / "client" / "collection.lock")
    scheduler.directory(path.parent)
    with path.open("a+b") as stream:
        if os.name == "nt":
            import msvcrt
            stream.seek(0)
            msvcrt.locking(stream.fileno(), msvcrt.LK_NBLCK, 1)
        else:
            import fcntl
            fcntl.flock(stream.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        yield


def follow(path, owner, watch, resume, explanation):
    receipt = released_receipt(path)
    identity = scheduler.record(path)
    deadline = time.monotonic() + 24 * 3600
    if watch:
        scheduler.save(owner / "watch.json", {"released_receipt": identity, "pid": os.getpid(), "started_utc": scheduler.now()})
    while True:
        with collection_lock():
            if COMPLETE.exists():
                record = READ(COMPLETE)
                if (record["released_receipt"] != identity or record["figure"] != scheduler.record(FIGURE)
                        or record["figure_receipt"] != scheduler.record(PLOT_RECEIPT)):
                    raise ValueError("existing completion differs from the receipt or figure")
            elif SYNC.exists():
                finish(READ(SYNC), identity, owner, explanation)
            else:
                costs, rows = (None, {}) if resume else transport.parse_accounting(
                    receipt, owner, stages=STAGES, compute_stages=("compute",), log_root=LOG)
                if costs is not None:
                    start = min(datetime.fromisoformat(row["Submit"]) for row in rows.values())
                    end = max(datetime.fromisoformat(row["End"]) for row in rows.values())
                    costs["first_submit_to_last_remote_stage_seconds"] = (end - start).total_seconds()
                if costs is not None or resume:
                    finish(synchronize(receipt, identity, costs, owner, resume), identity, owner, explanation)
                else:
                    print(json.dumps({"status": "waiting", "checked_utc": scheduler.now(), "accounted": len(rows),
                                      "states": {job: item["State"] for job, item in rows.items()},
                                      "completed": sum(item["State"] == "COMPLETED" for item in rows.values()),
                                      "expected": receipt["resources"]["physical_tasks"]}), flush=True)
            if COMPLETE.exists():
                record = READ(COMPLETE)
                print(json.dumps({"status": "complete", "changed_count": record["validation"]["changed_count"],
                                  "new_changed_count": record["validation"]["new_changed_count"],
                                  "completion": scheduler.record(COMPLETE)}), flush=True)
                return
        remaining = deadline - time.monotonic()
        if not watch or remaining <= 0:
            if watch:
                print(json.dumps({"status": "watch_window_ended", "checked_utc": scheduler.now()}), flush=True)
            return
        time.sleep(min(remaining, 90))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--receipt", type=Path, required=True)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--check", action="store_true")
    mode.add_argument("--watch", action="store_true")
    mode.add_argument("--resume-sync", type=Path)
    parser.add_argument("--stderr-explanation")
    args = parser.parse_args()
    owner = scheduler.directory(LOG / "client" / f"operation_{time.time_ns()}_{os.getpid()}")
    path = scheduler.checked(ROOT / args.receipt)
    resume = scheduler.checked(ROOT / args.resume_sync) if args.resume_sync is not None else None
    follow(path, owner, args.watch, resume, args.stderr_explanation)


if __name__ == "__main__":
    main()
