"""Deploy, submit, and synchronize the contact-weighted closure penalty study."""

import argparse
import csv
import gzip
import json
import os
from pathlib import Path
import subprocess
import sys
import time

from experiments.closure_equal_settings import client as transport
from experiments.closure_equal_settings import workflow as scheduler
from .workflow import ARTIFACTS, BASE_CONFIG, COMPUTE, CONFIG, GRID_POINTS, LOG, MANIFEST, OUTPUT, ROOT, RUNTIME, STAGES, SWEEP_ROWS, VERSION


REQUEST = LOG / "deployment_request.json"
LOCAL_RESULT_NAMES = (*ARTIFACTS, "validation.json")


def stage():
    code = [*(ROOT / "src").rglob("*.py"), *(ROOT / "experiments/second_wave_dynamics").glob("*.py")]
    code.append(ROOT / "experiments/closure_equal_settings/workflow.py")
    code.extend(ROOT / "experiments/closure_penalty" / name for name in ("workflow.py", "job.sbatch", "science.py", "sweep.py", "scan.py"))
    copies = {RUNTIME / source.relative_to(ROOT): source for source in code}
    for basis, version in (("contact", "v1"), ("equal", "v1_equal_settings")):
        for name in ("summary.csv", "run_metadata.json", "validation.json"):
            copies[RUNTIME / "references" / basis / name] = ROOT / "outputs/second_wave_dynamics" / version / name
    for destination, source in sorted(copies.items()):
        contents = scheduler.checked(source).read_bytes()
        destination = scheduler.checked(destination)
        if destination.exists():
            if destination.read_bytes() != contents:
                raise ValueError(f"existing immutable snapshot differs: {destination}")
        else:
            scheduler.directory(destination.parent)
            with destination.open("xb") as stream:
                stream.write(contents)
    files = [scheduler.record(CONFIG), *(scheduler.record(path) for path in sorted(copies))]
    inputs = [scheduler.record(BASE_CONFIG), *(scheduler.record(ROOT / value) for value in transport.read(BASE_CONFIG)["inputs"].values())]
    inputs.sort(key=lambda item: item["path"])
    transport.reuse(MANIFEST, {"version": VERSION, "files": files, "inputs": inputs})
    transport.reuse(REQUEST, {"schema_version": 2, "scope": "closure_penalty_contact_v1", "files": [*files, scheduler.record(MANIFEST)], "inputs": inputs})
    print(json.dumps({"request": scheduler.record(REQUEST), "manifest": scheduler.record(MANIFEST), "runtime_file_count": len(files)}), flush=True)


def submit(owner):
    wanted = scheduler.record(REQUEST)
    deployment = next((path for path in sorted((LOG / "deployment").glob("*/receipt.json"), reverse=True)
                       if (item := transport.read(path))["status"] == "deployed" and item["request"] == wanted), None)
    if deployment is None:
        raise ValueError("the exact additive publication must pass before submitting")
    manifest = scheduler.record(MANIFEST)
    scheduler.save(LOG / "client/submission_attempt.json", {"deployment": scheduler.record(deployment), "manifest": manifest,
                   "started_utc": scheduler.now()})
    root = scheduler.REMOTE.as_posix()
    results = transport.remote(["env", f"FIRST_OPT_PROJECT_ROOT={root}", f"CLOSURE_PENALTY_PROJECT_ROOT={root}",
                                f"PYTHONPATH={transport.remote_path(RUNTIME)}", "PYTHONNOUSERSITE=1", "PYTHONDONTWRITEBYTECODE=1",
                                f"{root}/.conda-env/bin/python", "-P", "-B", "-m", "experiments.closure_penalty.workflow", "submit",
                                manifest["sha256"]], owner, 260).strip().splitlines()
    published = json.loads(results[-1])
    expected = published["receipt"]
    receipt = scheduler.checked(ROOT / expected["path"])
    if receipt.parent != LOG / "submissions" or not receipt.name.endswith("_released.json") or published["manifest"]["manifest_sha256"] != manifest["sha256"]:
        raise ValueError("wrong release receipt owner or digest")
    content = transport.remote(["cat", "--", transport.remote_path(receipt)], owner).encode("utf-8")
    scheduler.directory(receipt.parent)
    with receipt.open("xb") as stream:
        stream.write(content)
    if scheduler.record(receipt) != expected:
        raise ValueError("release receipt bytes differ")
    scheduler.save(LOG / "handoff_released.json", {"phase": "released", **published, "deployment": scheduler.record(deployment)})
    print(json.dumps(published), flush=True)


def _known_files(receipt):
    tasks = scheduler.physical(receipt["jobs"])
    streams = [transport.job_stream(job, index, name, log_root=LOG) for job, index in tasks.values() for name in ("stdout", "stderr")]
    stage_receipts = [LOG / "receipts" / f"{job['stage']}_{key}.json" for key, (job, _) in tasks.items()]
    outputs = [OUTPUT / name for name in LOCAL_RESULT_NAMES]
    return outputs, streams, stage_receipts


def validate_gate(gate, manifest_digest):
    if (gate.get("status") not in ("valid", "valid_with_warnings") or gate.get("error_count") != 0
        or gate.get("manifest_sha256") != manifest_digest or gate.get("grid_points") != GRID_POINTS
        or gate.get("sweep_rows") != SWEEP_ROWS or set(gate.get("artifacts", ())) != set(ARTIFACTS)):
        raise ValueError("the exact closure penalty scientific gate did not pass")


def pull_group(paths, hashes, owner, *, omit_dirs=False):
    directory = scheduler.directory(paths[0].parent)
    if any(path.parent != directory for path in paths):
        raise ValueError("transfer group has multiple owners")
    pending = {path.name for path in paths if not scheduler.checked(path).exists()}
    for path in paths:
        if path.name not in pending and scheduler.record(path)["sha256"] != hashes[transport.remote_path(path)]:
            raise ValueError(f"existing local file differs: {path}")
    if pending:
        expected_files = {f"f {path.name}" for path in paths}
        actual = transport.remote(["find", transport.remote_path(directory), "-mindepth", "1", "-maxdepth", "1", "-printf", "%y %f\n"], owner)
        inventory = {entry for entry in actual.splitlines() if not (omit_dirs and entry.startswith("d "))}
        if inventory != expected_files:
            raise ValueError("unexpected file or link in the exact remote transfer owner")
        text = str(directory)
        destination = "/mnt/" + text[0].lower() + "/" + text[3:].replace("\\", "/") + "/"
        filters = ["--exclude", "*/"] if omit_dirs else []
        options = ["-z", *filters, f"{transport.TARGET}:{transport.remote_path(directory)}/", destination]
        preview = transport.papp(["rsync", "--dry-run", *options], owner, 180)
        listed = {line for line in preview.splitlines() if line not in ("", "./", "receiving incremental file list")}
        if not pending <= listed <= {path.name for path in paths}:
            raise ValueError("transfer preview differs from the accepted file allowlist")
        transport.papp(["rsync", *options], owner, 900)
    if any(scheduler.record(path)["sha256"] != hashes[transport.remote_path(path)] for path in paths):
        raise ValueError("a synchronized artifact hash differs")


def synchronize(receipt, costs, owner, plan_path=None):
    started = time.monotonic()
    groups = _known_files(receipt)
    paths = [path for group in groups for path in group]
    remote_paths = [transport.remote_path(path) for path in paths]
    digest = receipt["manifest"]["manifest_sha256"]
    if plan_path is None:
        gate = json.loads(transport.remote(["cat", "--", transport.remote_path(OUTPUT / "validation.json")], owner))
        validate_gate(gate, digest)
        if transport.remote(["realpath", "-m", "--", *remote_paths], owner).splitlines() != remote_paths:
            raise ValueError("a requested synchronized file resolves outside its declared owner")
        raw = transport.remote(["sha256sum", "--", *remote_paths], owner, 180)
        hashes = {path: checksum for checksum, path in (line.split("  ", 1) for line in raw.splitlines())}
        scheduler.save(owner / "sync_plan.json", {"validation": gate, "hashes": hashes, "accounting": costs})
    else:
        plan_path = scheduler.checked(plan_path.resolve())
        if plan_path.name != "sync_plan.json" or plan_path.parent.parent != LOG / "client":
            raise ValueError("recovery requires this run's exact synchronization plan")
        plan = transport.read(plan_path)
        gate, hashes, costs = (plan[name] for name in ("validation", "hashes", "accounting"))
        validate_gate(gate, digest)
        scheduler.save(owner / "sync_recovery.json", {"source": scheduler.record(plan_path), "started_utc": scheduler.now()})
    if set(hashes) != set(remote_paths) or set(costs["records"]) != set(scheduler.physical(receipt["jobs"])) or any(
        value["State"] != "COMPLETED" or value["ExitCode"] != "0:0" for value in costs["records"].values()
    ):
        raise ValueError("the transfer plan differs from the fully completed chain")
    for name, expected in gate["artifacts"].items():
        path = OUTPUT / name
        if hashes[transport.remote_path(path)] != expected["sha256"]:
            raise ValueError(f"the remote checksum differs from validation for {name}")
    for index, group in enumerate(groups):
        pull_group(group, hashes, owner, omit_dirs=index == 0)
    if transport.read(OUTPUT / "validation.json") != gate or any(scheduler.record(OUTPUT / name) != entry for name, entry in gate["artifacts"].items()):
        raise ValueError("local validation or aggregate file identity differs")
    with gzip.open(OUTPUT / "summary.csv.gz", "rt", encoding="utf-8", newline="") as stream:
        if sum(1 for _ in csv.reader(stream)) - 1 != SWEEP_ROWS:
            raise ValueError("local sweep row count differs")
    sync = {"phase": "synchronized", "validated_utc": scheduler.now(), "synchronization_seconds": time.monotonic() - started,
            "accounting": costs, "validation": gate, "files": [scheduler.record(path) for path in paths]}
    scheduler.save(LOG / "synchronized.json", sync)
    return sync


def finish(sync, explanation):
    for item in sync["files"]:
        if scheduler.record(ROOT / item["path"]) != item:
            raise ValueError("a verified synchronized file changed")
    warnings = [item for item in sync["files"] if item["bytes"] and item["path"].endswith(".err")]
    if warnings:
        review = [{"path": item["path"], "content": scheduler.checked(ROOT / item["path"]).read_text(encoding="utf-8", errors="replace")}
                  for item in warnings]
        transport.reuse(LOG / "stderr_review.json", {"streams": review})
        if not explanation:
            raise ValueError("read retained scheduler stderr before continuing any local render")
    started = time.monotonic()
    subprocess.run([sys.executable, "-B", "-m", "analysis_pipeline.scripts.plot_closure_penalty", "--separate-boundary-slices"],
                   cwd=ROOT, check=True, timeout=1200)
    final = {**sync, "phase": "complete", "plotting_seconds": time.monotonic() - started, "stderr_explanation": explanation,
             "completed_utc": scheduler.now()}
    scheduler.save(LOG / "completion.json", final)
    print(json.dumps({"status": "complete", "completion": scheduler.record(LOG / "completion.json")}), flush=True)


def follow(path, owner, watch, plan, explanation):
    receipt = transport.read(path)
    if (path.parent != LOG / "submissions" or path.name.endswith("_released.json") is False or receipt["status"] != "released"
        or receipt["manifest"]["manifest_sha256"] != scheduler.record(MANIFEST)["sha256"] or tuple(job["stage"] for job in receipt["jobs"]) != STAGES):
        raise ValueError("use the exact released closure penalty receipt")
    if (LOG / "completion.json").is_file():
        print(json.dumps({"status": "complete", "completion": scheduler.record(LOG / "completion.json")}), flush=True)
        return
    if (LOG / "synchronized.json").is_file():
        finish(transport.read(LOG / "synchronized.json"), explanation)
        return
    if plan is not None:
        finish(synchronize(receipt, None, owner, plan), explanation)
        return
    if watch:
        scheduler.save(LOG / "client/watch_claim.json", {"receipt": scheduler.record(path), "pid": os.getpid(), "started_utc": scheduler.now()})
    deadline = time.monotonic() + 28800
    while True:
        costs, rows = transport.parse_accounting(receipt, owner, stages=STAGES, compute_stages=COMPUTE, log_root=LOG)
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
        parser.error("follow-up options require a release receipt")
    if args.stage:
        stage()
        return
    owner = scheduler.directory(LOG / "client" / f"operation_{time.time_ns()}_{os.getpid()}")
    if args.submit:
        submit(owner)
    else:
        follow(scheduler.checked(args.receipt.resolve()), owner, args.watch, args.resume_sync, args.stderr_explanation)


if __name__ == "__main__":
    main()
