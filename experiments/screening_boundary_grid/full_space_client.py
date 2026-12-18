"""Serial existing-client submission, one-shot sync, or bounded background follow-up."""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
import os
from pathlib import Path, PurePosixPath
import subprocess
import sys
import time

from experiments.screening_boundary_grid.full_space import LOG, MANIFEST, OUTPUT, REMOTE, ROOT, checked, publish_json, read_json, record, verify_manifest

TARGET = "t6s009077@bscc-t6"
REMOTE_ROOT = PurePosixPath(REMOTE.as_posix())
FIELDS = "JobID,State,ExitCode,Submit,Start,End,ElapsedRaw,AllocCPUS,NNodes,TotalCPU,CPUTimeRAW"


def papp(arguments, owner, timeout=90):
    started = time.monotonic()
    result = subprocess.run(["wsl.exe", "--exec", "/usr/local/bin/papp_cloud", *arguments], capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=timeout)
    publish_json(owner / f"command_{time.time_ns()}.json", {"argv": arguments, "returncode": result.returncode, "stdout": result.stdout, "stderr": result.stderr, "elapsed_seconds": time.monotonic() - started})
    if result.returncode:
        raise RuntimeError(f"existing papp client failed; no automatic retry: {result.stderr[-1500:]}")
    return result.stdout


def remote(arguments, owner, timeout=90):
    return papp(["ssh", TARGET, "--", *arguments], owner, timeout)


def save_handoff(value):
    path = checked(LOG / "handoff.json")
    checked(path.parent).mkdir(parents=True, exist_ok=True)
    temporary = checked(path.with_suffix(".json.part"))
    with temporary.open("w", encoding="utf-8") as stream:
        json.dump({**value, "updated_utc": datetime.now(timezone.utc).isoformat()}, stream, indent=2, ensure_ascii=True)
    checked(temporary)
    checked(path)
    os.replace(temporary, path)


def accounting(receipt, raw):
    rows = {}
    for line in raw.splitlines():
        parts = line.split("|")
        if len(parts) >= len(FIELDS.split(",")):
            rows[parts[0]] = dict(zip(FIELDS.split(","), parts))
    expected = []
    for job in receipt["jobs"]:
        expected += [job["id"] + f"_{i}" for i in range(receipt["resources"]["chunks"])] if job["stage"] == "compute" else [job["id"]]
    failed = [key for key in expected if key in rows and (rows[key]["State"].split()[0] not in ("COMPLETED", "PENDING", "RUNNING", "CONFIGURING", "COMPLETING", "REQUEUED", "SUSPENDED") or (rows[key]["State"] == "COMPLETED" and rows[key]["ExitCode"] != "0:0"))]
    if failed:
        raise RuntimeError(f"scheduler task failed; no resubmission or cancellation: {failed}")
    complete = all(key in rows and rows[key]["State"] == "COMPLETED" and rows[key]["ExitCode"] == "0:0" for key in expected)
    parent = next(job["id"] for job in receipt["jobs"] if job["stage"] == "compute")
    if complete and parent in rows and (rows[parent]["State"] != "COMPLETED" or rows[parent]["ExitCode"] != "0:0"):
        raise ValueError("compute array parent did not complete successfully")
    costs = None
    if complete:
        costs = {"allocation_cpu_hours": sum(int(rows[key]["CPUTimeRAW"]) for key in expected) / 3600, "node_hours": sum(int(rows[key]["NNodes"]) * int(rows[key]["ElapsedRaw"]) for key in expected) / 3600, "physical_task_count": len(expected), "method": "individual physical allocations only; no array-parent or batch/extern-step duplication", "records": [rows[key] for key in expected]}
        def seconds_between(first, last):
            try:
                return (datetime.fromisoformat(last) - datetime.fromisoformat(first)).total_seconds()
            except (TypeError, ValueError):
                return None
        compute = [key for key in expected if key.startswith(parent + "_")]
        serial = [key for key in expected if key not in compute]
        costs.update(queue_seconds_by_task={key: seconds_between(rows[key]["Submit"], rows[key]["Start"]) for key in expected}, compute_max_allocation_elapsed_seconds=max(int(rows[key]["ElapsedRaw"]) for key in compute), compute_calendar_window_seconds=seconds_between(min(rows[key]["Start"] for key in compute), max(rows[key]["End"] for key in compute)), first_submit_to_last_compute_seconds=seconds_between(min(rows[key]["Submit"] for key in expected), max(rows[key]["End"] for key in compute)), preflight_elapsed_seconds=int(rows[serial[0]]["ElapsedRaw"]), hard_validation_and_aggregation_elapsed_seconds=sum(int(rows[key]["ElapsedRaw"]) for key in serial[1:]), scheduler_clock="timestamps retained as returned; differences use the same scheduler clock")
    return complete, costs


def wsl_path(path):
    path = str(checked(path))
    if len(path) < 3 or path[1:3] != ":\\":
        raise ValueError("expected a repository path on a Windows drive")
    return "/mnt/" + path[0].lower() + "/" + path[3:].replace("\\", "/")


def synchronize(receipt, owner):
    manifest = verify_manifest(MANIFEST)
    digest = record(MANIFEST)["sha256"]
    if receipt["status"] != "released" or receipt["manifest_sha256"] != digest:
        raise ValueError("released submission identity differs")
    raw = remote(["sacct", "-X", "-n", "-P", "-j", ",".join(j["id"] for j in receipt["jobs"]), "-o", FIELDS], owner)
    complete, costs = accounting(receipt, raw)
    if not complete:
        return False
    remote_output = str(REMOTE_ROOT / OUTPUT.relative_to(ROOT).as_posix())
    validation = json.loads(remote(["cat", "--", remote_output + "/validation.json"], owner))
    if validation["status"] != "valid" or validation["error_count"] or validation["manifest_sha256"] != digest or validation["point_count"] != 101 ** 4:
        raise ValueError("remote full-space scientific gate has not passed")
    started = time.monotonic()
    for relative in (OUTPUT.relative_to(ROOT), LOG.relative_to(ROOT)):
        source = str(REMOTE_ROOT / relative.as_posix())
        resolved = remote(["realpath", "-m", source], owner).strip()
        if resolved != source or not PurePosixPath(resolved).is_relative_to(REMOTE_ROOT):
            raise ValueError("remote sync source leaves the authorized root")
        destination = checked(ROOT / relative)
        # papp's -a selects its API gateway; it is not rsync archive mode.
        # Client/handoff records exist only locally and are preserved without --delete.
        args = ["-z", "--exclude", "/runtime/", f"{TARGET}:{source}/", wsl_path(destination) + "/"]
        papp(["rsync", "--dry-run", *args], owner, 300)
        checked(destination).mkdir(parents=True, exist_ok=True)
        papp(["rsync", *args], owner, 7200)
    sync_seconds = time.monotonic() - started
    aggregate = read_json(OUTPUT / "aggregate.json")
    local_validation = read_json(OUTPUT / "validation.json")
    if local_validation != validation or record(OUTPUT / "aggregate.json") != validation["aggregate"] or record(OUTPUT / "feasible.npz") != aggregate["feasible"]:
        raise ValueError("local validation or aggregate hash differs")
    for item in aggregate["prefixes"]:
        current = record(ROOT / item["path"])
        if any(current[key] != item[key] for key in ("path", "bytes", "sha256")):
            raise ValueError("transferred full-grid prefix digest differs")
    import numpy as np
    with np.load(OUTPUT / "feasible.npz", allow_pickle=False) as arrays:
        counts = [int((arrays["post_final"] <= (1 + cap) * manifest["reference_score"]).sum()) for cap in (.01, .02, .05)]
        if counts != validation["counts"] or str(arrays["manifest_sha256"].item()) != digest:
            raise ValueError("local tolerance counts differ")
        np.testing.assert_allclose(arrays["susceptible_on_by_age"] @ np.asarray(manifest["population_weights"]), arrays["susceptible_on_total"], atol=1e-12, rtol=0)
    stderr_files = sorted((LOG / "slurm").glob("*.err"))
    nonempty = [{**record(path), "text": path.read_text(encoding="utf-8", errors="replace")} for path in stderr_files if path.stat().st_size]
    if nonempty:
        publish_json(owner / "stderr_review_required.json", {"status": "needs_review", "files": nonempty})
        raise RuntimeError("nonempty scheduler stderr retained for review before plotting")
    plot_started = time.monotonic()
    subprocess.run([sys.executable, "-B", "-m", "analysis_pipeline.script_tmp.plot_screening_full_space_susceptible"], cwd=ROOT, check=True)
    result = {"phase": "complete", "manifest_sha256": digest, "counts": counts, "synchronization_seconds": sync_seconds, "plotting_seconds": time.monotonic() - plot_started, "accounting": costs, "local_validation": record(OUTPUT / "validation.json"), "plot_receipt": record(ROOT / "analysis_pipeline/logs/screening_boundary_grid/full_space_v1/plot_receipt.json")}
    publish_json(owner / "sync_complete.json", result)
    save_handoff(result)
    return True


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--submit", action="store_true")
    parser.add_argument("--receipt", type=Path)
    parser.add_argument("--watch", action="store_true")
    parser.add_argument("--interval", type=int, default=300)
    args = parser.parse_args()
    if os.name != "nt":
        raise ValueError("use only the existing Windows/WSL papp client")
    owner = checked(LOG / "client" / f"operation_{datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ')}_{os.getpid()}")
    owner.mkdir(parents=True, exist_ok=False)
    try:
        if args.submit:
            request = checked(LOG / "client/submission_request.json")
            with request.open("x", encoding="utf-8") as stream:
                json.dump({"manifest": record(MANIFEST), "client_source": record(__file__), "launcher_source": record(ROOT / "experiments/screening_boundary_grid/full_space_launch.sh"), "plotter_source": record(ROOT / "analysis_pipeline/script_tmp/plot_screening_full_space_susceptible.py"), "status": "requested_no_automatic_repeat"}, stream)
            verify_manifest(MANIFEST)
            text = remote(["bash", str(REMOTE_ROOT / "experiments/screening_boundary_grid/full_space_launch.sh")], owner, 300)
            result = json.loads(text.strip().splitlines()[-1])
            if result["status"] != "released":
                raise ValueError("submission release was not confirmed")
            path = ROOT / result["receipt"]["path"]
            checked(path.parent).mkdir(parents=True, exist_ok=True)
            content = remote(["cat", "--", str(REMOTE_ROOT / path.relative_to(ROOT).as_posix())], owner)
            with checked(path).open("xb") as stream:
                stream.write(content.encode("utf-8"))
            if record(path) != result["receipt"]:
                raise ValueError("released receipt digest differs")
            save_handoff({"phase": "submitted", "receipt": record(path), "jobs": result["jobs"]})
            print(json.dumps({"receipt": str(path), "jobs": result["jobs"]}), flush=True)
            return
        if args.receipt is None:
            raise ValueError("one explicit released receipt is required")
        receipt = read_json(checked(args.receipt))
        if args.watch:
            with checked(LOG / "client/watch_claim.json").open("x", encoding="utf-8") as stream:
                json.dump({"pid": os.getpid(), "receipt": record(args.receipt)}, stream)
        deadline = time.monotonic() + 24 * 3600
        while True:
            if synchronize(receipt, owner):
                return
            save_handoff({"phase": "running_or_queued", "receipt": record(args.receipt)})
            if not args.watch or time.monotonic() >= deadline:
                return
            time.sleep(max(120, args.interval))
    except Exception as error:
        save_handoff({"phase": "needs_attention", "error": str(error), "owner": str(owner), "no_retry_cancel_or_auth_changes": True})
        raise


if __name__ == "__main__":
    main()
