"""Submit the deployed graph once or synchronize one accepted tolerance result."""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
import os
from pathlib import Path, PurePosixPath
import subprocess
import sys
import time

from .full_space_client import FIELDS, REMOTE_ROOT, TARGET, accounting, papp, remote, wsl_path
from .penalty_tolerances import GRID, LOG, MANIFEST, OUTPUT, ROOT, SCANS, checked, publish_json, read_json, record, verify_manifest


def _handoff(value):
    path = checked(LOG / "handoff.json")
    temporary = checked(path.with_name(f"handoff_{os.getpid()}.part"))
    temporary.write_text(json.dumps({**value, "updated_utc": datetime.now(timezone.utc).isoformat()}, indent=2) + "\n", encoding="utf-8")
    os.replace(checked(temporary), checked(path))


def _submit(owner):
    verify_manifest()
    request = record(LOG / "deployment_request.json")
    deployments = sorted((LOG / "deployment").glob("*/receipt.json"), reverse=True)
    deployment = next((path for path in deployments if (saved := read_json(path))["status"] == "deployed" and saved["request"] == request), None)
    if deployment is None:
        raise ValueError("the exact additive deployment has not passed verification")
    with checked(LOG / "client/submission_request.json").open("x", encoding="utf-8") as record_file:
        json.dump({"manifest": record(MANIFEST), "deployment": record(deployment), "status": "requested"}, record_file)
    text = remote(["env", f"PYTHONPATH={REMOTE_ROOT}", "PYTHONDONTWRITEBYTECODE=1", "PYTHONNOUSERSITE=1", str(REMOTE_ROOT / ".conda-env/bin/python"),
                   "-B", "-m", "experiments.screening_boundary_grid.penalty_tolerance_submit"], owner, 240)
    result = json.loads(text.strip().splitlines()[-1])
    if result["status"] != "released":
        raise ValueError("no confirmed release")
    relative_path = PurePosixPath(result["receipt"]["path"])
    path = checked(LOG / "submissions" / relative_path.name)
    if path.relative_to(ROOT).as_posix() != str(relative_path):
        raise ValueError("submission receipt path leaves its owner")
    content = remote(["cat", "--", str(REMOTE_ROOT / relative_path)], owner)
    checked(path.parent).mkdir(parents=True, exist_ok=True)
    with path.open("xb") as stream:
        stream.write(content.encode("utf-8"))
    if record(path) != result["receipt"] or read_json(path)["manifest_sha256"] != record(MANIFEST)["sha256"]:
        raise ValueError("released receipt digest or identity differs")
    _handoff({"phase": "submitted", "receipt": record(path), "jobs": result["jobs"], "resources": result["resources"],
              "deployment": record(deployment), "execution_seconds": [item["elapsed_seconds"] for item in read_json(deployment)["commands"]]})
    print(json.dumps({"receipt": record(path), "jobs": result["jobs"], "resources": result["resources"]}), flush=True)


def _pull(relative, owner, exclusions):
    source = (REMOTE_ROOT / relative).as_posix()
    if remote(["realpath", "-m", source], owner).strip() != source:
        raise ValueError("remote synchronization source resolves unexpectedly")
    destination = checked(ROOT / relative)
    checked(destination).mkdir(parents=True, exist_ok=True)
    arguments = ["-z", *[arg for excluded in exclusions for arg in ("--exclude", excluded)],
                 f"{TARGET}:{source}/", wsl_path(destination) + "/"]
    papp(["rsync", "--dry-run", *arguments], owner, 300)
    papp(["rsync", *arguments], owner, 5400)


def _verify_logs(receipt):
    for job in receipt["jobs"]:
        indices = range(receipt["resources"]["chunks"]) if job["stage"] == "compute" else (None,)
        for i in indices:
            for key in ("stdout", "stderr"):
                absolute = job[key].replace("%j", job["id"]).replace("%A", job["id"]).replace("%a", str(i))
                path = ROOT / PurePosixPath(absolute).relative_to(REMOTE_ROOT)
                if not path.is_relative_to(LOG / "slurm") or not path.is_file():
                    raise ValueError("required scheduler stream was not synchronized")
                if key == "stderr" and path.stat().st_size:
                    raise ValueError(f"inspect the nonempty scheduler stderr before plotting: {path}")


def _sync(receipt, receipt_record, owner):
    manifest = verify_manifest()
    digest = record(MANIFEST)["sha256"]
    if receipt["status"] != "released" or receipt["manifest_sha256"] != digest:
        raise ValueError("unexpected released receipt")
    ids = ",".join(job["id"] for job in receipt["jobs"])
    complete, costs = accounting(receipt, remote(["sacct", "-X", "-n", "-P", "-j", ids, "-o", FIELDS], owner))
    if not complete:
        return False

    validation_path = OUTPUT / "validation.json"
    gate = json.loads(remote(["cat", "--", str(REMOTE_ROOT / validation_path.relative_to(ROOT).as_posix())], owner))
    if gate["status"] != "valid" or gate["error_count"] or gate["manifest_sha256"] != digest or gate["points_per_r0"] != GRID**4:
        raise ValueError("remote scientific gate did not accept the complete grids")
    started = time.monotonic()
    _pull(OUTPUT.relative_to(ROOT).as_posix(), owner, ("prefixes/",))
    _pull(LOG.relative_to(ROOT).as_posix(), owner, ("/runtime/", "/deployment/", "/client/"))
    synchronization_seconds = time.monotonic() - started
    aggregate = OUTPUT / "aggregate.json"
    cells = OUTPUT / "cells_validation.json"
    if gate != read_json(validation_path) or gate["aggregate"] != record(aggregate) or read_json(aggregate)["cells_validation"] != record(cells):
        raise ValueError("synchronized result receipts differ")
    expected = [(r0, objective) for r0 in SCANS for objective in SCANS[r0]]
    if [(item["r0"], item["objective"]) for item in gate["cases"]] != expected or gate["cases"] != read_json(aggregate)["cases"]:
        raise ValueError("eligible result case inventory differs")
    for item in gate["cases"]:
        if record(ROOT / item["feasible"]["path"]) != item["feasible"]:
            raise ValueError("synchronized eligible aggregate digest differs")
    _verify_logs(receipt)

    plot_start = time.monotonic()
    figures = []
    for r0, objective in expected:
        subprocess.run([sys.executable, "-B", "-m", "analysis_pipeline.scripts.plot_screening_penalty_v6_c",
                        "--objective", objective, "--r0", str(r0), "--tolerance-overview"], cwd=ROOT, check=True)
        suffix = "d" if objective == "deaths" else "c"
        tag = "_r0_9" if r0 == 9 else ""
        figures.append(record(ROOT / f"figures/plots/penalty_v6_{suffix}/screening_penalty_v6_{suffix}{tag}_tolerance_overview.png"))
    completion = {"phase": "complete", "receipt": receipt_record, "accounting": costs, "science_gate": record(validation_path), "cases": gate["cases"],
                  "synchronization_seconds": synchronization_seconds, "plotting_seconds": time.monotonic() - plot_start, "figures": figures}
    publish_json(LOG / "completion.json", completion)
    _handoff(completion)
    return True


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--submit", action="store_true")
    mode.add_argument("--receipt", type=Path)
    parser.add_argument("--watch", action="store_true")
    args = parser.parse_args()
    if os.name != "nt" or (args.submit and args.watch):
        parser.error("use the existing Windows/WSL client with one operation")
    owner = checked(LOG / "client" / f"operation_{time.time_ns()}_{os.getpid()}")
    owner.mkdir(parents=True, exist_ok=False)
    identity = {}
    try:
        if args.submit:
            _submit(owner)
            return
        receipt_path = checked(args.receipt)
        if receipt_path.parent != LOG / "submissions":
            raise ValueError("use the exact receipt inside this run owner")
        receipt = read_json(receipt_path)
        receipt_record = record(receipt_path)
        identity = {"receipt": receipt_record, "jobs": receipt["jobs"], "resources": receipt["resources"]}
        if (LOG / "completion.json").is_file():
            print(json.dumps(read_json(LOG / "completion.json")["figures"]), flush=True)
            return
        if args.watch:
            with checked(LOG / "client/watch_claim.json").open("x", encoding="utf-8") as stream:
                json.dump({"pid": os.getpid(), "receipt": receipt_record}, stream)
        deadline = time.monotonic() + 24 * 3600
        while not _sync(receipt, receipt_record, owner):
            _handoff({"phase": "running_or_queued", **identity})
            if not args.watch or time.monotonic() >= deadline:
                return
            time.sleep(600)
    except Exception as error:
        _handoff({"phase": "requires_review", **identity, "owner": owner.relative_to(ROOT).as_posix(), "error": str(error)})
        raise


if __name__ == "__main__":
    main()
