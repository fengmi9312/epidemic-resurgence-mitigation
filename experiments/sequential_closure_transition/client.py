"""Publish an immutable runtime, submit once, and collect verified closure previews."""

import argparse
import json
import os
from pathlib import Path
import subprocess
import sys
import time

from experiments.closure_equal_settings import client as transport
from experiments.closure_equal_settings import workflow as scheduler
from experiments.closure_penalty.client import pull_group

from .workflow import ARTIFACTS, BASE_CONFIG, CONFIG, LOG, MANIFEST, OUTPUT, OWNER, ROOT, RUNTIME, SOURCE, SOURCE_NAMES, STAGES, VERSION, check_aggregate, read


REQUEST = LOG / "deployment_request.json"
PREVIEWS = ROOT / "figures/tmp/sequential_closure_transition_r0_2"
PLOT_RECEIPT = ROOT / "analysis_pipeline/logs" / OWNER / "plot_receipt.json"
SUPPORT_FILES = (
    "__init__.py", "closure_equal_settings/workflow.py", "screening_profiles.py",
    "screening_transition_examples/scheduled_dynamics.py", "screening_transition_examples/run.py",
    "screening_penalty_case_study/trajectories.py", "free_screening_dynamics/configuration.py", "free_screening_dynamics/model.py",
)


def stage():
    from . import science, trajectory

    if tuple(science.OBJECTIVES) != ("cumulative_infections", "deaths") or science.SIDE != 101:
        raise ValueError("unexpected sequential closure scientific grid")
    if (trajectory.EXAMPLE_INITIAL_INDEX, trajectory.EXAMPLE_BUDGET_INDEX) != (60, 10):
        raise ValueError("unexpected trajectory coordinates")
    code = [*(ROOT / "src").rglob("*.py"), *(ROOT / "experiments/first_opt_dynamics").glob("*.py"),
            *(ROOT / "experiments/second_wave_dynamics").glob("*.py")]
    code.extend(ROOT / "experiments" / name for name in SUPPORT_FILES)
    code.extend(ROOT / "experiments/sequential_closure_transition" / name for name in ("workflow.py", "job.sbatch", "science.py", "trajectory.py"))
    frozen = []
    for path in sorted(code):
        content = scheduler.checked(path).read_bytes()
        destination = scheduler.checked(RUNTIME / path.relative_to(ROOT))
        if destination.exists():
            if destination.read_bytes() != content:
                raise ValueError(f"immutable runtime snapshot differs: {destination}")
        else:
            scheduler.directory(destination.parent)
            with scheduler.checked(destination).open("xb") as stream:
                stream.write(content)
        frozen.append(scheduler.record(destination))
    files = [scheduler.record(CONFIG), *frozen]
    inputs = [BASE_CONFIG, *(ROOT / name for name in read(BASE_CONFIG)["inputs"].values()), *(SOURCE / name for name in SOURCE_NAMES)]
    inputs = sorted((scheduler.record(path) for path in inputs), key=lambda item: item["path"])
    transport.reuse(MANIFEST, {"version": VERSION, "files": files, "inputs": inputs})
    transport.reuse(REQUEST, {"schema_version": 2, "scope": "sequential_closure_r0_2_v1", "files": [*files, scheduler.record(MANIFEST)], "inputs": inputs})
    print(json.dumps({"request": scheduler.record(REQUEST), "manifest": scheduler.record(MANIFEST), "frozen_files": len(files)}), flush=True)


def submit(owner):
    request = scheduler.record(REQUEST)
    deployment = next((path for path in sorted((LOG / "deployment").glob("*/receipt.json"), reverse=True)
                       if (receipt := read(path))["status"] == "deployed" and receipt["request"] == request), None)
    if deployment is None:
        raise ValueError("verified publication for this exact runtime is missing")
    manifest = scheduler.record(MANIFEST)
    scheduler.save(LOG / "client/submission_attempt.json", {"deployment": scheduler.record(deployment), "manifest": manifest,
                   "started_utc": scheduler.now()})
    root = scheduler.REMOTE.as_posix()
    remote = transport.remote(["env", f"FIRST_OPT_PROJECT_ROOT={root}", f"PYTHONPATH={transport.remote_path(RUNTIME)}",
                               "PYTHONNOUSERSITE=1", "PYTHONDONTWRITEBYTECODE=1", f"{root}/.conda-env/bin/python",
                               "-P", "-B", "-m", "experiments.sequential_closure_transition.workflow", "submit", manifest["sha256"]], owner, 300)
    published = json.loads(remote.strip().splitlines()[-1])
    expected = published["receipt"]
    receipt = scheduler.checked(ROOT / expected["path"])
    if (receipt.parent != LOG / "submissions" or not receipt.name.endswith("_released.json")
            or published["manifest"]["manifest_sha256"] != manifest["sha256"]):
        raise ValueError("wrong release receipt owner or digest")
    content = transport.remote(["cat", "--", transport.remote_path(receipt)], owner).encode("utf-8")
    scheduler.directory(receipt.parent)
    with scheduler.checked(receipt).open("xb") as stream:
        stream.write(content)
    if scheduler.record(receipt) != expected:
        raise ValueError("release receipt bytes differ")
    scheduler.save(LOG / "handoff_released.json", {"phase": "released", **published, "deployment": scheduler.record(deployment)})
    print(json.dumps(published), flush=True)


def transfer_plan(receipt, costs, owner, path=None):
    tasks = scheduler.physical(receipt["jobs"])
    groups = ([OUTPUT / name for name in (*ARTIFACTS, "validation.json")],
              [transport.job_stream(job, index, name, log_root=LOG) for job, index in tasks.values() for name in ("stdout", "stderr")],
              [LOG / "receipts" / f"{job['stage']}_{key}.json" for key, (job, _) in tasks.items()])
    paths = [transport.remote_path(path) for group in groups for path in group]
    digest = receipt["manifest"]["manifest_sha256"]
    if path is None:
        gate = json.loads(transport.remote(["cat", "--", transport.remote_path(OUTPUT / "validation.json")], owner))
        if transport.remote(["realpath", "-m", "--", *paths], owner).splitlines() != paths:
            raise ValueError("a transfer path resolves outside the declared owner")
        raw = transport.remote(["sha256sum", "--", *paths], owner, 180)
        hashes = {name: checksum for checksum, name in (line.split("  ", 1) for line in raw.splitlines())}
    else:
        if path.name != "sync_plan.json" or path.parent.parent != LOG / "client":
            raise ValueError("use the exact transfer plan for this run")
        plan = read(path)
        gate, hashes, costs = (plan[key] for key in ("validation", "hashes", "accounting"))
    if ((gate["status"], gate["error_count"], gate["cells"], gate["manifest_sha256"]) != ("valid", 0, receipt["manifest"]["cells"], digest)
            or set(gate["artifacts"]) != set(ARTIFACTS) or set(hashes) != set(paths) or set(costs["records"]) != set(tasks)
            or any((row["State"], row["ExitCode"]) != ("COMPLETED", "0:0") for row in costs["records"].values())):
        raise ValueError("the transfer plan does not match a validated completed chain")
    for name, expected in gate["artifacts"].items():
        destination = scheduler.checked(OUTPUT / name)
        if expected["path"] != destination.relative_to(ROOT).as_posix() or hashes[transport.remote_path(destination)] != expected["sha256"]:
            raise ValueError(f"transfer digest differs from acceptance for {name}")
    scheduler.save(owner / "sync_plan.json", {"validation": gate, "hashes": hashes, "accounting": costs})
    return groups, gate, hashes, costs


def synchronize(receipt, costs, owner, plan=None):
    started = time.monotonic()
    groups, gate, hashes, costs = transfer_plan(receipt, costs, owner, plan)
    for index, group in enumerate(groups):
        pull_group(group, hashes, owner, omit_dirs=index == 0)
    if read(OUTPUT / "validation.json") != gate:
        raise ValueError("the local final gate differs from the verified transfer plan")
    check_aggregate(gate["manifest_sha256"], gate)
    for path in groups[2]:
        stage = read(path)
        if stage["status"] != "complete" or stage["manifest_sha256"] != gate["manifest_sha256"] or path.stem != f"{stage['stage']}_{stage['job_token']}":
            raise ValueError(f"stage receipt identity differs: {path.name}")
    result = {"phase": "synchronized", "validated_utc": scheduler.now(), "synchronization_seconds": time.monotonic() - started,
              "accounting": costs, "validation": gate, "files": [scheduler.record(path) for group in groups for path in group]}
    scheduler.save(LOG / "synchronized.json", result)
    return result


def finish(sync, explanation):
    for item in sync["files"]:
        if scheduler.record(ROOT / item["path"]) != item:
            raise ValueError("a synchronized file changed")
    stderr = [entry for entry in sync["files"] if entry["bytes"] and entry["path"].endswith(".err")]
    if stderr:
        review = [{"path": item["path"], "text": scheduler.checked(ROOT / item["path"]).read_text(encoding="utf-8", errors="replace")} for item in stderr]
        transport.reuse(LOG / "stderr_review.json", {"streams": review})
        if not explanation:
            raise ValueError("review recorded nonempty scheduler stderr before plotting")
    started = time.monotonic()
    if not PLOT_RECEIPT.exists():
        subprocess.run([sys.executable, "-B", "-m", "analysis_pipeline.scripts.plot_sequential_closure_transition",
                        "--input-directory", str(OUTPUT), "--output-directory", str(PREVIEWS),
                        "--include-budget-slices"], cwd=ROOT, check=True, timeout=1200)
    figures = sorted(PREVIEWS.glob("*.png"))
    if len(figures) != 10:
        raise ValueError("ten closure preview images are required")
    records = [scheduler.record(path) for path in figures]
    plot = read(PLOT_RECEIPT)
    if (plot["status"] != "complete" or plot["error_count"] != 0 or plot["manifest_sha256"] != sync["validation"]["manifest_sha256"]
            or sorted((item["figure"] for item in plot["artifacts"]), key=lambda item: item["path"]) != records):
        raise ValueError("figure receipt does not match the accepted dataset or rendered images")
    completed = {**sync, "phase": "complete", "plotting_seconds": time.monotonic() - started,
                 "figure_receipt": scheduler.record(PLOT_RECEIPT), "figures": records,
                 "stderr_explanation": explanation, "completed_utc": scheduler.now()}
    scheduler.save(LOG / "completion.json", completed)
    print(json.dumps({"status": "complete", "completion": scheduler.record(LOG / "completion.json")}), flush=True)


def follow(path, owner, watch, plan, explanation):
    receipt = read(path)
    if (path.parent != LOG / "submissions" or not path.name.endswith("_released.json") or receipt["status"] != "released"
            or receipt["manifest"]["manifest_sha256"] != scheduler.record(MANIFEST)["sha256"]
            or tuple(job["stage"] for job in receipt["jobs"]) != STAGES):
        raise ValueError("use this run's exact released receipt")
    if (LOG / "completion.json").is_file():
        print(json.dumps({"status": "complete", "completion": scheduler.record(LOG / "completion.json")}), flush=True)
        return
    if (LOG / "synchronized.json").is_file():
        finish(read(LOG / "synchronized.json"), explanation)
        return
    if plan is not None:
        finish(synchronize(receipt, None, owner, plan), explanation)
        return
    if watch:
        scheduler.save(LOG / "client/watch_claim.json", {"receipt": scheduler.record(path), "pid": os.getpid(), "started_utc": scheduler.now()})
    deadline = time.monotonic() + 20 * 3600
    while True:
        costs, rows = transport.parse_accounting(receipt, owner, stages=STAGES, compute_stages=("compute",), log_root=LOG)
        if costs is not None:
            finish(synchronize(receipt, costs, owner), explanation)
            return
        print(json.dumps({"status": "waiting", "checked_utc": scheduler.now(), "accounted": len(rows),
                          "completed": sum(row["State"] == "COMPLETED" for row in rows.values()),
                          "expected": len(scheduler.physical(receipt["jobs"]))}), flush=True)
        if not watch or time.monotonic() >= deadline:
            return
        time.sleep(60)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--stage", action="store_true")
    mode.add_argument("--submit", action="store_true")
    mode.add_argument("--receipt", type=Path)
    parser.add_argument("--watch", action="store_true")
    parser.add_argument("--resume-sync", type=Path)
    parser.add_argument("--stderr-explanation")
    args = parser.parse_args()
    if (args.watch or args.resume_sync or args.stderr_explanation) and args.receipt is None:
        parser.error("follow-up options require the released receipt")
    if args.stage:
        stage()
        return
    owner = scheduler.directory(LOG / "client" / f"operation_{time.time_ns()}_{os.getpid()}")
    if args.submit:
        submit(owner)
    else:
        plan = scheduler.checked(args.resume_sync.resolve()) if args.resume_sync else None
        follow(scheduler.checked(args.receipt.resolve()), owner, args.watch, plan, args.stderr_explanation)


if __name__ == "__main__":
    main()
