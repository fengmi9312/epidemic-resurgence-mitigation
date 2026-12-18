"""Stage, submit once, and retrieve verified equal-setting closure output."""

import argparse
import csv
from datetime import datetime
import gzip
import json
import os
from pathlib import Path
import re
import shlex
import subprocess
import sys
import time

from .workflow import COMPUTE, CONFIG, LOG, MANIFEST, OUTPUT, REMOTE, ROOT, RUNTIME, STAGES, VERSION, checked, directory, now, physical, record, save


TARGET = "t6s009077@bscc-t6"
CLIENT = ("wsl.exe", "--exec", "/usr/local/bin/papp_cloud")
REQUEST = LOG / "deployment_request.json"
OUTPUT_NAMES = ("fixed_validation.json", "continuation_validation.json", "run_metadata.json", "validation.json", "summary.csv.gz", "age_distributions.csv.gz")
ACCOUNT_FIELDS = ("JobID", "State", "ExitCode", "Submit", "Start", "End", "ElapsedRaw", "AllocCPUS", "NNodes", "CPUTimeRAW")
ACTIVE = {"PENDING", "RUNNING", "CONFIGURING", "COMPLETING", "REQUEUED", "SUSPENDED", "RESIZING"}


def read(path):
    return json.loads(checked(path).read_text(encoding="utf-8"))


def reuse(path, contents):
    path = checked(path)
    if path.exists():
        if read(path) != contents:
            raise ValueError(f"existing immutable record differs: {path}")
    else:
        save(path, contents)


def stage():
    code = [*(ROOT / "src").rglob("*.py"), *(ROOT / "experiments/first_opt_dynamics").glob("*.py"),
            *(ROOT / "experiments/first_opt_dynamics/slurm").glob("*.sbatch")]
    code += [ROOT / "experiments/second_wave_dynamics" / name for name in ("__init__.py", "configuration.py", "model.py")]
    code += [ROOT / "experiments/closure_equal_settings" / name for name in ("workflow.py", "job.sbatch")]
    for source in sorted(code):
        target = checked(RUNTIME / source.relative_to(ROOT))
        contents = checked(source).read_bytes()
        if target.exists():
            if target.read_bytes() != contents:
                raise ValueError(f"scientific snapshot source changed: {source}")
        else:
            directory(target.parent)
            with target.open("xb") as stream:
                stream.write(contents)
    files = [record(CONFIG), *(record(RUNTIME / source.relative_to(ROOT)) for source in sorted(code))]
    inputs = sorted((record(ROOT / value) for value in read(CONFIG)["inputs"].values()), key=lambda item: item["path"])
    reuse(MANIFEST, {"version": VERSION, "files": files, "inputs": inputs})
    reuse(REQUEST, {"schema_version": 2, "scope": "closure_equal_settings_v1", "files": [*files, record(MANIFEST)], "inputs": inputs})
    print(json.dumps({"request": record(REQUEST), "runtime_file_count": len(files), "manifest": record(MANIFEST)}), flush=True)


def papp(arguments, owner, timeout=120):
    started = time.monotonic()
    try:
        result = subprocess.run([*CLIENT, *arguments], capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=timeout)
    except subprocess.TimeoutExpired as error:
        save(owner / f"timeout_{time.time_ns()}.json", {"argv": arguments, "timeout_seconds": timeout,
             "stdout": (error.stdout or b"").decode("utf-8", errors="replace"), "stderr": (error.stderr or b"").decode("utf-8", errors="replace")})
        raise
    save(owner / f"command_{time.time_ns()}.json", {"argv": arguments, "returncode": result.returncode,
         "stdout": result.stdout, "stderr": result.stderr, "elapsed_seconds": time.monotonic() - started})
    if result.returncode:
        raise RuntimeError(f"ParaCloud returned {result.returncode}. {result.stderr[-1300:]} {result.stdout[-800:]}")
    return result.stdout


def remote(arguments, owner, timeout=120):
    program = f"cd {shlex.quote(REMOTE.as_posix())} && exec {shlex.join([str(arg) for arg in arguments])}"
    return papp(["ssh", TARGET, "--", shlex.join(["bash", "-ec", program])], owner, timeout)


def remote_path(path):
    return REMOTE.as_posix() + "/" + checked(path).relative_to(ROOT).as_posix()


def submit(owner, pilot_seconds, recovered_command=None):
    wanted = record(REQUEST)
    deployment = next((item for item in sorted((LOG / "deployment").glob("*/receipt.json"), reverse=True)
                       if (receipt := read(item))["status"] == "deployed" and receipt["request"] == wanted), None)
    if deployment is None or not (0 < pilot_seconds < 3600):
        raise ValueError("a verified deployment and bounded measured pilot are required")
    manifest = record(MANIFEST)
    attempt = {"deployment": record(deployment), "manifest": manifest, "started_utc": now()}
    original = LOG / "client/submission_attempt.json"
    if recovered_command is None:
        save(original, attempt)
    else:
        recovered_command = checked(recovered_command.resolve())
        failed = read(recovered_command)
        if (recovered_command.parent.parent != LOG / "client" or read(original)["manifest"] != manifest
                or failed["returncode"] != 1 or failed["stdout"].strip()
                or f"cd: {REMOTE}: No such file or directory" not in failed["stderr"]
                or not failed["argv"][:3] == ["ssh", TARGET, "--"]
                or "experiments.closure_equal_settings.workflow submit" not in failed["argv"][-1]
                or manifest["sha256"] not in failed["argv"][-1]):
            raise ValueError("recovery requires the exact command that stopped at cd before invoking the submitter")
        save(LOG / "client/submission_path_recovery.json", {**attempt, "failed_command": record(recovered_command)})
    remote_root = REMOTE.as_posix()
    output = remote(["env", f"FIRST_OPT_PROJECT_ROOT={remote_root}", f"PYTHONPATH={remote_path(RUNTIME)}", "PYTHONNOUSERSITE=1", "PYTHONDONTWRITEBYTECODE=1",
                     f"{remote_root}/.conda-env/bin/python", "-P", "-B", "-m", "experiments.closure_equal_settings.workflow", "submit",
                     record(MANIFEST)["sha256"], str(pilot_seconds)], owner, 240)
    published = json.loads(output.strip().splitlines()[-1])
    name = published["receipt"]["path"]
    path = checked(ROOT / name)
    if path.parent != LOG / "submissions" or not path.name.endswith("_released.json"):
        raise ValueError("release receipt is outside its owner")
    content = remote(["cat", "--", remote_path(path)], owner)
    directory(path.parent)
    with path.open("xb") as stream:
        stream.write(content.encode("utf-8"))
    if record(path) != published["receipt"]:
        raise ValueError("local release receipt bytes differ")
    save(LOG / "handoff_released.json", {"phase": "released", **published, "deployment": record(deployment)})
    print(json.dumps(published), flush=True)


def parse_accounting(receipt, owner, *, stages=STAGES, compute_stages=COMPUTE, log_root=LOG):
    expected = physical(receipt["jobs"])
    job_ids = ",".join(job["id"] for job in receipt["jobs"])
    raw = remote(["sacct", "-X", "-n", "-P", "-j", job_ids, "-o", ",".join(ACCOUNT_FIELDS)], owner)
    rows = {}
    for line in raw.splitlines():
        fields = line.split("|")
        if fields[0] in expected:
            if len(fields) != len(ACCOUNT_FIELDS) or fields[0] in rows:
                raise ValueError("invalid or duplicate physical allocation accounting")
            rows[fields[0]] = dict(zip(ACCOUNT_FIELDS, fields))
    failed = []
    for key, row in rows.items():
        state = row["State"].split()[0].rstrip("+")
        if state not in ACTIVE | {"COMPLETED"} or (state == "COMPLETED" and row["ExitCode"] != "0:0"):
            failed.append(key)
            if row["Start"] not in ("", "Unknown", "None", "N/A"):
                streams = [job_stream(*expected[key], name, log_root=log_root) for name in ("stderr", "stdout")]
                output = remote(["tail", "-c", "16000", "--", *(remote_path(path) for path in streams)], owner)
                save(owner / f"failure_{key}.json", {"accounting": row, "paths": [remote_path(path) for path in streams], "tail": output})
    if failed:
        raise RuntimeError(f"failed physical scheduler tasks: {failed}")
    if set(rows) != set(expected) or any(row["State"] != "COMPLETED" for row in rows.values()):
        return None, rows

    def seconds(first, last):
        return (datetime.fromisoformat(last) - datetime.fromisoformat(first)).total_seconds()

    active = [row for key, row in rows.items() if expected[key][0]["stage"] in compute_stages]
    elapsed = {stage: max(int(row["ElapsedRaw"]) for key, row in rows.items() if expected[key][0]["stage"] == stage) for stage in stages}
    costs = {"physical_task_count": len(rows), "records": rows,
             "queue_seconds_by_task": {key: seconds(row["Submit"], row["Start"]) for key, row in rows.items()},
             "longest_allocation_seconds_by_stage": elapsed,
             "compute_active_critical_path_seconds": sum(elapsed[stage] for stage in compute_stages),
             "compute_calendar_seconds": seconds(min(row["Start"] for row in active), max(row["End"] for row in active)),
             "first_submit_to_last_compute_seconds": seconds(min(row["Submit"] for row in rows.values()), max(row["End"] for row in active)),
             "validation_and_aggregation_seconds": sum(elapsed[stage] for stage in stages if stage not in compute_stages),
             "allocation_cpu_hours": sum(int(row["CPUTimeRAW"]) for row in rows.values()) / 3600,
             "node_hours": sum(int(row["NNodes"]) * int(row["ElapsedRaw"]) for row in rows.values()) / 3600,
             "method": "physical allocations only; CPUTimeRAW and NNodes times ElapsedRaw"}
    return costs, rows


def job_stream(job, index, name, *, log_root=LOG):
    expanded = job[name].replace("%j", job["id"]).replace("%A", job["id"]).replace("%a", str(index))
    relative = expanded.removeprefix(REMOTE.as_posix() + "/")
    path = checked(ROOT / relative)
    if path.parent != log_root / "slurm" or remote_path(path) != expanded:
        raise ValueError("scheduler stream is outside its owner")
    return path


def scientific_gates(read_gate, manifest):
    gates = {name: read_gate(name) for name in ("fixed_validation.json", "continuation_validation.json", "validation.json", "run_metadata.json")}
    for name, info in gates.items():
        if info.get("config_sha256") != manifest["config_sha256"] or info.get("code_sha256") != manifest["code_sha256"] or info.get("version") != VERSION:
            raise ValueError(f"wrong scientific provenance in {name}")
        if name != "run_metadata.json" and (info.get("error_count") != 0 or info.get("status") not in ("valid", "valid_with_warnings")):
            raise ValueError(f"scientific gate did not pass: {name}")
    final = gates["validation.json"]
    if (final["summary_rows"], final["age_distribution_rows"]) != (20402, 816080) or gates["run_metadata.json"].get("closure_resource_basis") != "equal_settings":
        raise ValueError("wrong result shape or closure resource definition")
    return gates


def pull(paths, hashes, owner):
    pending = []
    for path in paths:
        directory(path.parent)
        if path.exists():
            if record(path)["sha256"] != hashes[remote_path(path)]:
                raise ValueError(f"existing local file has different bytes: {path}")
        else:
            pending.append(path)
    if pending:
        target_dir = pending[0].parent
        if any(path.parent != target_dir for path in paths):
            raise ValueError("result transfer must have one destination owner")
        text = str(target_dir)
        destination = "/mnt/" + text[0].lower() + "/" + text[3:].replace("\\", "/") + "/"
        excluded = ("fixed", "continuation") if target_dir == OUTPUT else ()
        expected = {f"f {path.name}" for path in paths} | {f"d {name}" for name in excluded}
        actual = remote(["find", remote_path(target_dir), "-mindepth", "1", "-maxdepth", "1", "-printf", "%y %f\n"], owner)
        if set(actual.splitlines()) != expected:
            raise ValueError("unexpected file or link in the exact remote transfer owner")
        filter_args = ["--exclude", "*/"] if excluded else []
        options = ["-z", *filter_args, f"{TARGET}:{remote_path(target_dir)}/", destination]
        preview = papp(["rsync", "--dry-run", *options], owner, 180)
        listed = {line for line in preview.splitlines() if line not in ("", "./", "receiving incremental file list")}
        if not {path.name for path in pending} <= listed <= {path.name for path in paths}:
            raise ValueError("transfer preview differs from the accepted file allowlist")
        papp(["rsync", *options], owner, 300)
    if any(record(path)["sha256"] != hashes[remote_path(path)] for path in paths):
        raise ValueError("transferred aggregate or scheduler stream hash differs")


def synchronize(receipt, costs, owner, old_plan=None):
    started = time.monotonic()
    manifest = receipt["manifest"]
    streams = [job_stream(job, index, stream) for job, index in physical(receipt["jobs"]).values() for stream in ("stdout", "stderr")]
    result_paths = [OUTPUT / name for name in OUTPUT_NAMES]
    run_receipts = [LOG / "receipts" / f"{job['stage']}_{job['id']}_{index}.json"
                    for job, index in physical(receipt["jobs"]).values() if index is not None]
    paths = [*result_paths, *streams, *run_receipts]
    remote_paths = [remote_path(path) for path in paths]
    if old_plan is None:
        accepted = scientific_gates(lambda name: json.loads(remote(["cat", "--", remote_path(OUTPUT / name)], owner)), manifest)
        if remote(["realpath", "-m", "--", *remote_paths], owner).splitlines() != remote_paths:
            raise ValueError("a synchronized file resolves unexpectedly")
        raw = remote(["sha256sum", "--", *remote_paths], owner, 180)
        hashes = {path: digest for digest, path in (line.split("  ", 1) for line in raw.splitlines())}
        save(owner / "sync_plan.json", {"accepted_gates": accepted, "hashes": hashes, "accounting": costs})
    else:
        old_plan = checked(old_plan.resolve())
        if old_plan.name != "sync_plan.json" or old_plan.parent.parent != LOG / "client":
            raise ValueError("recovery requires an exact existing synchronization plan")
        previous = read(old_plan)
        accepted = scientific_gates(previous["accepted_gates"].__getitem__, manifest)
        hashes, costs = previous["hashes"], previous["accounting"]
        if set(costs["records"]) != set(physical(receipt["jobs"])) or any(
            row["State"] != "COMPLETED" or row["ExitCode"] != "0:0" for row in costs["records"].values()
        ):
            raise ValueError("recovery plan does not contain this chain's successful accounting")
        save(owner / "sync_recovery.json", {"previous": record(old_plan), "started_utc": now()})
    if set(hashes) != set(remote_paths):
        raise ValueError("remote hash inventory differs")
    for group in (result_paths, streams, run_receipts):
        pull(group, hashes, owner)
    if scientific_gates(lambda name: read(OUTPUT / name), manifest) != accepted:
        raise ValueError("local gates differ from the server")
    metadata = accepted["run_metadata.json"]
    for name in ("summary", "age_distributions"):
        expected = metadata["artifacts"][name]
        path = checked(ROOT / expected["path"])
        if path.parent != OUTPUT or record(path) != {key: expected[key] for key in ("path", "sha256", "bytes")}:
            raise ValueError("aggregate digest differs from its validated metadata")
        with gzip.open(path, "rt", encoding="utf-8", newline="") as stream:
            if sum(1 for _ in csv.reader(stream)) - 1 != expected["rows"]:
                raise ValueError("aggregate row count differs from its validated metadata")
    synchronized = {"phase": "synchronized", "at_utc": now(), "receipt_manifest": manifest,
                    "synchronization_seconds": time.monotonic() - started, "accounting": costs,
                    "validation": accepted["validation.json"], "files": [record(path) for path in paths]}
    reuse(LOG / "synchronized.json", synchronized)
    return synchronized


def finish_local(sync, explanation):
    for item in sync["files"]:
        if record(ROOT / item["path"]) != item:
            raise ValueError("a verified local file changed")
    streams = [item for item in sync["files"] if item["path"].endswith(".err") and item["bytes"]]
    if streams:
        review = [{"path": item["path"], "content": checked(ROOT / item["path"]).read_text(encoding="utf-8", errors="replace")}
                  for item in streams]
        reuse(LOG / "stderr_review.json", {"streams": review})
        if not explanation:
            raise ValueError("read the retained nonempty scheduler stderr before continuing")
    started = time.monotonic()
    subprocess.run([sys.executable, "-B", "-m", "analysis_pipeline.scripts.plot_closure_equal_settings", "--family", "fixed"], cwd=ROOT, check=True, timeout=900)
    complete = {**sync, "phase": "complete", "plotting_seconds": time.monotonic() - started,
                "stderr_explanation": explanation, "completion_utc": now()}
    save(LOG / "completion.json", complete)
    print(json.dumps({"status": "complete", "completion": record(LOG / "completion.json")}), flush=True)


def check_run(path, owner, watch, explanation, old_plan=None):
    descriptor = record(path)
    receipt = read(path)
    if (path.parent != LOG / "submissions" or not path.name.endswith("_released.json") or receipt["status"] != "released"
            or receipt["manifest"]["manifest_sha256"] != record(MANIFEST)["sha256"] or tuple(job["stage"] for job in receipt["jobs"]) != STAGES):
        raise ValueError("use this run's complete released receipt")
    if (LOG / "completion.json").is_file():
        print(json.dumps({"status": "complete", "completion": record(LOG / "completion.json")}), flush=True)
        return
    if (LOG / "synchronized.json").is_file():
        finish_local(read(LOG / "synchronized.json"), explanation)
        return
    if old_plan is not None:
        finish_local(synchronize(receipt, None, owner, old_plan), explanation)
        return
    if watch:
        save(LOG / "client/watch_claim.json", {"receipt": descriptor, "pid": os.getpid(), "started_utc": now()})
    deadline = time.monotonic() + 5400
    while True:
        costs, rows = parse_accounting(receipt, owner)
        if costs is not None:
            finish_local(synchronize(receipt, costs, owner), explanation)
            return
        print(json.dumps({"status": "waiting", "checked_utc": now(), "accounted": len(rows),
                          "completed": sum(row["State"] == "COMPLETED" for row in rows.values()), "expected": len(physical(receipt["jobs"]))}), flush=True)
        if not watch or time.monotonic() >= deadline:
            return
        time.sleep(60)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--stage", action="store_true")
    mode.add_argument("--submit", type=float, metavar="PILOT_SECONDS")
    mode.add_argument("--receipt", type=Path)
    parser.add_argument("--watch", action="store_true")
    parser.add_argument("--stderr-explanation")
    parser.add_argument("--recover-client-cd", type=Path)
    parser.add_argument("--resume-sync", type=Path)
    args = parser.parse_args()
    if args.recover_client_cd and args.submit is None:
        parser.error("--recover-client-cd requires --submit")
    if args.resume_sync and (args.receipt is None or args.watch):
        parser.error("--resume-sync requires --receipt and a single transfer operation")
    if args.stage:
        stage()
    else:
        owner = directory(LOG / "client" / f"operation_{time.time_ns()}_{os.getpid()}")
        if args.submit is not None:
            submit(owner, args.submit, args.recover_client_cd)
        else:
            check_run(checked(args.receipt.resolve()), owner, args.watch, args.stderr_explanation, args.resume_sync)


if __name__ == "__main__":
    main()
