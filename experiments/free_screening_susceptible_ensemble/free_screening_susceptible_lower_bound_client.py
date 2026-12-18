"""Check one released lower-bound ensemble, collect its accepted files and plot."""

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

from analysis_pipeline.script_tmp import plot_screening_v6_susceptible_lower_bound as plot
from experiments.closure_equal_settings import client as transport
from experiments.closure_equal_settings import workflow as scheduler
from experiments.closure_penalty.client import pull_group
from .free_screening_susceptible_submit import STAGES
from experiments.screening_transition_examples.run import owned


ROOT = scheduler.ROOT
LOG = plot.EXPERIMENT_LOG
OUTPUT = plot.OUTPUT
SYNC = owned(LOG / "synchronized.json")
COMPLETION = owned(LOG / "completion.json")
PHYSICAL_TASKS = len(plot.CASES) + len(STAGES) - 1


def released_receipt(path):
    value = plot.read(path)
    execution = scheduler.record(plot.EXECUTION_MANIFEST)
    if (
        path.parent != LOG / "submissions"
        or not re.fullmatch(r"submission_\d{8}T\d{6}Z_\d+_released\.json", path.name)
        or value["status"] != "released"
        or value["manifest"] != execution
        or tuple(job["stage"] for job in value["jobs"]) != STAGES
        or value["resources"]["physical_tasks"] != PHYSICAL_TASKS
        or value["resources"]["result_rows"] != len(plot.CASES) * plot.SAMPLE_COUNT
        or plot.read(plot.EXECUTION_MANIFEST)["reference_bounds"] != scheduler.record(plot.REFERENCES)
    ):
        raise ValueError("require the exact released receipt and reference file for this ensemble")
    previous = None
    for job in value["jobs"]:
        if (
            not re.fullmatch(r"\d+", job["id"])
            or job["dependency"] != previous
            or job["count"] != (len(plot.CASES) if job["stage"] == "compute" else 0)
            or job["cpus"] <= 0
        ):
            raise ValueError("the released dependency graph or allocation differs")
        previous = job["id"]
    if len(scheduler.physical(value["jobs"])) != PHYSICAL_TASKS:
        raise ValueError("incomplete physical task roster")
    return value


def transfer_groups(receipt):
    tasks = scheduler.physical(receipt["jobs"])
    data = [OUTPUT / name for name in plot.DATA_NAMES]
    streams = [transport.job_stream(job, index, name, log_root=LOG)
               for job, index in tasks.values() for name in ("stdout", "stderr")]
    if len(set(streams)) != 2 * PHYSICAL_TASKS:
        raise ValueError("scheduler streams are not unique")
    return data, streams


def validate_plan(plan, receipt, identity, groups):
    rows = plan["accounting"]["records"]
    tasks = scheduler.physical(receipt["jobs"])
    gate, cells, hashes = (plan[name] for name in ("validation", "cells_validation", "hashes"))
    if (
        plan["released_receipt"] != identity
        or set(rows) != set(tasks)
        or any((row["State"], row["ExitCode"], int(row["AllocCPUS"]), int(row["NNodes"]))
               != ("COMPLETED", "0:0", tasks[job][0]["cpus"], 1) for job, row in rows.items())
        or set(hashes) != {transport.remote_path(path) for group in groups for path in group}
        or any(not re.fullmatch(r"[a-f0-9]{64}", digest) for digest in hashes.values())
    ):
        raise ValueError("synchronization requires the exact allocation roster, successful accounting and transfer paths")
    manifest_sha = hashes[transport.remote_path(OUTPUT / "manifest.json")]
    if (
        any((check["status"], check["error_count"], check["manifest_sha256"], check["rows"])
            != ("valid", 0, manifest_sha, len(plot.CASES) * plot.SAMPLE_COUNT) for check in (gate, cells))
        or (gate["sample_count"], gate["r0_values"], gate["objectives"])
            != (plot.SAMPLE_COUNT, list(plot.R0_VALUES), list(plot.OBJECTIVES))
        or [(case["objective"], case["r0"], case["rows"]) for case in cells["cases"]]
            != [(*case, plot.SAMPLE_COUNT) for case in plot.CASES]
        or set(gate["files"]) != set(plot.DATA_NAMES[:-1])
    ):
        raise ValueError("both zero-error scientific gates must cover all 20,000 results")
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
        validation, cells = [
            json.loads(transport.remote(["cat", "--", transport.remote_path(OUTPUT / name)], owner))
            for name in ("validation.json", "cells_validation.json")
        ]
        lines = transport.remote(["sha256sum", "--", *paths], owner, 180).splitlines()
        hashes = {name: digest for digest, name in (line.split("  ", 1) for line in lines)}
        plan = {
            "released_receipt": identity, "validation": validation, "cells_validation": cells,
            "hashes": hashes, "accounting": costs, "verified_utc": scheduler.now(),
        }
    else:
        if resume.parent.parent != LOG / "client" or resume.name != "sync_plan.json":
            raise ValueError("resume from the exact saved synchronization plan")
        plan = plot.read(resume)
    validate_plan(plan, receipt, identity, groups)
    plan_path = owned(owner / "sync_plan.json")
    scheduler.save(plan_path, plan)
    for index, group in enumerate(groups):
        pull_group(group, plan["hashes"], owner, omit_dirs=index == 0)
    if (
        plot.read(OUTPUT / "validation.json") != plan["validation"]
        or plot.read(OUTPUT / "cells_validation.json") != plan["cells_validation"]
        or any(scheduler.record(OUTPUT / name) != item for name, item in plan["validation"]["files"].items())
    ):
        raise ValueError("local data or scientific gates differ from the verified synchronization plan")
    sources, gate, _ = plot.accepted_distributions()
    sync = {
        "phase": "synchronized", "released_receipt": identity, "synchronized_utc": scheduler.now(),
        "validation": gate, "accounting": plan["accounting"], "transfer_plan": scheduler.record(plan_path),
        "synchronization_seconds": time.monotonic() - started, "plot_sources": sources,
        "files": [scheduler.record(path) for group in groups for path in group],
    }
    scheduler.save(SYNC, sync)
    return sync


def finish(sync, identity, owner, explanation):
    if sync["released_receipt"] != identity or any(
        scheduler.record(owned(item["path"])) != item for item in (*sync["files"], *sync["plot_sources"])
    ):
        raise ValueError("local synchronized files differ from the released chain")
    warnings = [
        {"file": item, "text": owned(item["path"]).read_text(encoding="utf-8", errors="replace")}
        for item in sync["files"] if item["path"].endswith(".err") and item["bytes"]
    ]
    if warnings:
        warning_path = owned(LOG / "stderr_review.json")
        transport.reuse(warning_path, {"streams": warnings})
        if not explanation or not explanation.strip():
            raise ValueError(f"review nonempty scheduler stderr in {warning_path} before plotting")
    plot_run = None
    if not plot.RECEIPT.exists():
        started = time.monotonic()
        result = subprocess.run(
            [sys.executable, "-B", "-m", plot.__name__], cwd=ROOT, capture_output=True,
            check=False, text=True, encoding="utf-8", errors="replace", timeout=1200,
        )
        plot_run = owned(owner / "plot_run.json")
        scheduler.save(plot_run, {"returncode": result.returncode, "stdout": result.stdout, "stderr": result.stderr,
                                  "elapsed_seconds": time.monotonic() - started})
        if result.returncode:
            raise RuntimeError(f"plotting failed; see {plot_run}")
    preview = plot.read(plot.RECEIPT)
    figure = scheduler.record(plot.FIGURE)
    if preview["status"] != "complete" or preview["sources"] != sync["plot_sources"] or preview["figure"] != figure:
        raise ValueError("preview receipt differs from the validated inputs or figure")
    scheduler.save(COMPLETION, {
        **sync, "phase": "complete", "completed_utc": scheduler.now(), "figure": figure,
        "figure_receipt": scheduler.record(plot.RECEIPT), "stderr_explanation": explanation,
        "plot_run": scheduler.record(plot_run) if plot_run else None,
        "plotting_seconds": plot.read(plot_run)["elapsed_seconds"] if plot_run else None,
    })


@contextmanager
def collection_lock():
    path = owned(LOG / "client" / "collection.lock")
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


def check(path, resume, explanation):
    receipt = released_receipt(path)
    identity = scheduler.record(path)
    owner = scheduler.directory(owned(LOG / "client" / f"operation_{time.time_ns()}_{os.getpid()}"))
    with collection_lock():
        if not COMPLETION.exists():
            if SYNC.exists():
                sync = plot.read(SYNC)
            elif resume is not None:
                sync = synchronize(receipt, identity, None, owner, resume)
            else:
                costs, rows = transport.parse_accounting(
                    receipt, owner, stages=STAGES, compute_stages=("compute",), log_root=LOG,
                )
                if costs is None:
                    return {"status": "waiting", "accounted": len(rows), "expected": PHYSICAL_TASKS,
                            "states": {job: row["State"] for job, row in rows.items()},
                            "completed": sum(row["State"] == "COMPLETED" for row in rows.values())}
                start = min(datetime.fromisoformat(row["Submit"]) for row in rows.values())
                end = max(datetime.fromisoformat(row["End"]) for row in rows.values())
                costs["first_submit_to_last_remote_stage_seconds"] = (end - start).total_seconds()
                sync = synchronize(receipt, identity, costs, owner, None)
            finish(sync, identity, owner, explanation)
        completion = plot.read(COMPLETION)
        if (
            completion["phase"] != "complete"
            or completion["released_receipt"] != identity
            or completion["figure"] != scheduler.record(plot.FIGURE)
            or completion["figure_receipt"] != scheduler.record(plot.RECEIPT)
        ):
            raise ValueError("existing completion differs from the released receipt or preview")
        return {"status": "complete", "completion": scheduler.record(COMPLETION), "figure": completion["figure"]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--receipt", type=Path, required=True)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--check", action="store_true")
    modes.add_argument("--resume-sync", type=Path)
    parser.add_argument("--stderr-explanation")
    args = parser.parse_args()
    resume = owned(args.resume_sync) if args.resume_sync is not None else None
    print(json.dumps(check(owned(args.receipt), resume, args.stderr_explanation)), flush=True)


if __name__ == "__main__":
    main()
