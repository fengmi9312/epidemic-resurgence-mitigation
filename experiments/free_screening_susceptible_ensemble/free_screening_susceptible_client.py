"""Check and collect the exact released v6 susceptible ensemble chain."""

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
from .free_screening_susceptible_submit import CASES, LOG, MANIFEST, OUTPUT, ROOT, SAMPLES, STAGES, scheduler


R0 = list(range(2, 12))
OBJECTIVES = ["cumulative_infections", "deaths"]
DATA_NAMES = ("samples.csv", "manifest.json", "cells_validation.json", "results.csv.gz", "validation.json")
PLOT_MODULE = "analysis_pipeline.script_tmp.plot_screening_v6_susceptible_ensemble"
PLOT_RECEIPT = ROOT / "analysis_pipeline/logs/free_screening_susceptible_ensemble/v1/plot_receipt.json"
FIGURE = ROOT / "figures/tmp/screening_v6_susceptible_ensemble_final_burden.png"
SYNC = LOG / "synchronized.json"
COMPLETE = LOG / "completion.json"
READ = transport.read


def released_receipt(path):
    value = READ(path)
    if (path.parent != LOG / "submissions" or not re.fullmatch(r"submission_\d{8}T\d{6}Z_\d+_released\.json", path.name)
            or value["status"] != "released" or value["manifest"] != scheduler.record(MANIFEST)
            or tuple(job["stage"] for job in value["jobs"]) != STAGES
            or value["resources"]["physical_tasks"] != CASES + 4):
        raise ValueError("require the exact released receipt for this ensemble")
    previous = None
    for job in value["jobs"]:
        if (not re.fullmatch(r"\d+", job["id"]) or job["dependency"] != previous
                or job["count"] != (CASES if job["stage"] == "compute" else 0)):
            raise ValueError("the released dependency graph differs")
        previous = job["id"]
    if len(scheduler.physical(value["jobs"])) != CASES + 4:
        raise ValueError("incomplete physical task roster")
    return value


def transfer_groups(receipt):
    tasks = scheduler.physical(receipt["jobs"])
    data = [OUTPUT / name for name in DATA_NAMES]
    streams = [transport.job_stream(job, index, name, log_root=LOG)
               for job, index in tasks.values() for name in ("stdout", "stderr")]
    if len(set(streams)) != 2 * (CASES + 4):
        raise ValueError("scheduler streams are not unique")
    return data, streams


def validate_plan(plan, receipt, identity, groups):
    hashes = plan["hashes"]
    rows = plan["accounting"]["records"]
    gate = plan["validation"]
    cell = plan["cells_validation"]
    manifest_sha = hashes[transport.remote_path(OUTPUT / "manifest.json")]
    case_keys = [(case["objective"], case["r0"], case["rows"]) for case in cell["cases"]]
    if (plan["released_receipt"] != identity or set(rows) != set(scheduler.physical(receipt["jobs"]))
            or any((row["State"], row["ExitCode"]) != ("COMPLETED", "0:0") for row in rows.values())
            or set(hashes) != {transport.remote_path(path) for group in groups for path in group}
            or any(not re.fullmatch(r"[a-f0-9]{64}", digest) for digest in hashes.values())
            or any((payload["status"], payload["error_count"], payload["manifest_sha256"], payload["rows"])
                   != ("valid", 0, manifest_sha, CASES * SAMPLES) for payload in (gate, cell))
            or (gate["sample_count"], gate["r0_values"], gate["objectives"]) != (SAMPLES, R0, OBJECTIVES)
            or case_keys != [(objective, r0, SAMPLES) for objective in OBJECTIVES for r0 in R0]
            or set(gate["files"]) != set(DATA_NAMES[:-1])):
        raise ValueError("synchronization requires the exact graph, scheduler success and both scientific gates")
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
            raise ValueError("remote transfer source resolves outside its exact owner")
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
    validate_plan(plan, receipt, identity, groups)
    scheduler.save(owner / "sync_plan.json", plan)
    for group in groups:
        pull_group(group, plan["hashes"], owner, omit_dirs=group == groups[0])
    if READ(OUTPUT / "validation.json") != plan["validation"] or READ(OUTPUT / "cells_validation.json") != plan["cells_validation"]:
        raise ValueError("the local scientific gates differ from the verified synchronization plan")
    for name, item in plan["validation"]["files"].items():
        if scheduler.record(OUTPUT / name) != item:
            raise ValueError(f"local scientific artifact differs for {name}")
    manifest = READ(OUTPUT / "manifest.json")
    if (manifest["sample_table"] != scheduler.record(OUTPUT / "samples.csv")
            or (manifest["screening_version"], manifest["sample_count"], manifest["r0_values"], manifest["objectives"])
            != ("v6", SAMPLES, R0, OBJECTIVES)):
        raise ValueError("sample manifest differs from the synchronized experiment")
    frozen = READ(MANIFEST)
    frozen_files = {item["path"]: item for item in frozen["files"]}
    input_files = [{key: item[key] for key in ("path", "sha256", "bytes")} for item in manifest["sources"]["inputs"]]
    if (any(frozen_files[item["path"]] != item for item in (manifest["sources"]["runner"], manifest["sources"]["config"]))
            or sorted(input_files, key=lambda item: item["path"]) != frozen["inputs"]):
        raise ValueError("scientific sources differ from the released execution manifest")
    sync = {"released_receipt": identity, "phase": "synchronized", "synchronized_utc": scheduler.now(),
            "validation": plan["validation"], "accounting": plan["accounting"],
            "synchronization_seconds": time.monotonic() - started, "transfer_plan": scheduler.record(owner / "sync_plan.json"),
            "files": [scheduler.record(path) for group in groups for path in group]}
    scheduler.save(SYNC, sync)
    return sync


def finish(sync, identity, owner, explanation):
    if sync["released_receipt"] != identity or any(scheduler.record(ROOT / item["path"]) != item for item in sync["files"]):
        raise ValueError("local synchronized artifacts differ from the released chain")
    warnings = [{"file": item, "text": scheduler.checked(ROOT / item["path"]).read_text(encoding="utf-8", errors="replace")}
                for item in sync["files"] if item["path"].endswith(".err") and item["bytes"]]
    if warnings:
        transport.reuse(LOG / "stderr_review.json", {"streams": warnings})
        if not explanation or not explanation.strip():
            raise ValueError(f"review the nonempty scheduler stderr in {LOG / 'stderr_review.json'} before plotting")
    started = time.monotonic()
    plot_run = None
    if not PLOT_RECEIPT.exists():
        result = subprocess.run([sys.executable, "-B", "-m", PLOT_MODULE], cwd=ROOT, check=False, timeout=1200,
                                capture_output=True, text=True, encoding="utf-8", errors="replace")
        plot_run = owner / "plot_run.json"
        scheduler.save(plot_run, {"returncode": result.returncode, "stdout": result.stdout, "stderr": result.stderr,
                                  "elapsed_seconds": time.monotonic() - started})
        if result.returncode:
            raise RuntimeError(f"plotter failed; see {plot_run}")
    plot = READ(PLOT_RECEIPT)
    figure = scheduler.record(FIGURE)
    expected_sources = [scheduler.record(OUTPUT / name) for name in ("validation.json", "samples.csv", "results.csv.gz", "manifest.json")]
    if plot["status"] != "complete" or plot["sources"] != expected_sources or plot["figure"] != figure:
        raise ValueError("figure receipt differs from the validated ensemble")
    record = {**sync, "phase": "complete", "completed_utc": scheduler.now(), "figure": figure,
              "figure_receipt": scheduler.record(PLOT_RECEIPT), "plotting_seconds": READ(plot_run)["elapsed_seconds"] if plot_run else None,
              "plot_run": scheduler.record(plot_run) if plot_run else None, "stderr_explanation": explanation}
    scheduler.save(COMPLETE, record)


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
                if record["released_receipt"] != identity or record["figure"] != scheduler.record(FIGURE):
                    raise ValueError("existing completion differs from this receipt or figure")
            elif SYNC.exists():
                finish(READ(SYNC), identity, owner, explanation)
            else:
                costs, rows = (None, {}) if resume else transport.parse_accounting(
                    receipt, owner, stages=STAGES, compute_stages=("compute",), log_root=LOG)
                if costs is not None:
                    tasks = scheduler.physical(receipt["jobs"])
                    if any(int(row["AllocCPUS"]) != tasks[job][0]["cpus"] or int(row["NNodes"]) != 1
                           for job, row in rows.items()):
                        raise ValueError("actual scheduler allocations differ from the released resources")
                    first_submit = min(datetime.fromisoformat(row["Submit"]) for row in rows.values())
                    last_end = max(datetime.fromisoformat(row["End"]) for row in rows.values())
                    costs["first_submit_to_last_remote_stage_seconds"] = (last_end - first_submit).total_seconds()
                if costs is not None or resume:
                    finish(synchronize(receipt, identity, costs, owner, resume), identity, owner, explanation)
                else:
                    status = {"status": "waiting", "checked_utc": scheduler.now(), "accounted": len(rows),
                              "states": {job: item["State"] for job, item in rows.items()},
                              "completed": sum(item["State"] == "COMPLETED" for item in rows.values()), "expected": CASES + 4}
                    print(json.dumps(status), flush=True)
            if COMPLETE.exists():
                print(json.dumps({"status": "complete", "completion": scheduler.record(COMPLETE)}), flush=True)
                return
        if not watch:
            return
        remaining = deadline - time.monotonic()
        if remaining <= 0:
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
