"""Prepare and execute the isolated chunk-16 targeted primary-death repair."""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import re
import time

for _name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[_name] = "1"

from . import repair16_spots as repair
from . import simple_grid as grid
from . import simple_run as base


ROOT = Path(__file__).resolve().parents[2]
VERSION = "v2_restart_repair16_spots_r1"
CONFIG = f"config/experiments/sequential_vaccination_transition_{VERSION}.json"
MANIFEST = f"config/experiments/sequential_vaccination_transition_{VERSION}.manifest.json"
BASE_MANIFEST = "config/experiments/sequential_vaccination_transition_v2_restart.manifest.json"
BASE_MANIFEST_SHA = "f820c9718e4f1eb8fc81e80f8b3edebc0f8b961322a8a07aff36121b8b708848"
BASE_RECEIPT = "logs/sequential_vaccination_transition/v2_restart/submissions/submission_20261102T084528Z_174527_released.json"
BASE_RECEIPT_SHA = "1cb3c0609c1dddf7f0d38e6e9aa07bede4c893344ee24ae724f8d07cf367d9e9"
PAIR_MANIFEST = "config/experiments/sequential_vaccination_transition_v2_restart_repair0_12_r1.manifest.json"
PAIR_MANIFEST_SHA = "a0d3657a705423b3ce88a015789be36f4ca2310410350ec3694b6464e72b40c0"
PAIR_RECEIPT = "logs/sequential_vaccination_transition/v2_restart_repair0_12_r1/submissions/submission_20261104T015732Z_131090.json"
PAIR_RECEIPT_SHA = "8a45222726da60a062e335921c44056d0935934736ee32b166b5d6cc895df6d6"
POLICY = "docs/SequentialRepair16Spots.md"
STAGES = ("preflight", "search", "freeze-search", "propagate", "freeze-propagate", "audit", "validate")
NEW_CODE = tuple("experiments/sequential_vaccination_transition/" + name for name in (
    "repair16_spots.py", "repair16_spots_run.py", "slurm/submit_repair16_spots.py", "slurm/run_repair16_spots.sbatch"
))


def record(path):
    return base.record(path)


def _exact_record(path, digest):
    item = record(path)
    if item["sha256"] != digest:
        raise ValueError("frozen predecessor changed: " + path)
    return item


def load_config(path=CONFIG):
    if grid.owned(ROOT / path) != ROOT / CONFIG:
        raise ValueError("spot repair uses its explicit configuration")
    config = base.read_json(path)
    if (config.get("schema_version"), config.get("study"), config.get("version"), config.get("chunk_index")) != ("1.0", "sequential_vaccination_transition", VERSION, 16):
        raise ValueError("wrong targeted repair identity")
    for key, prefix in (("output_root", "outputs"), ("log_root", "logs")):
        if config.get(key) != f"{prefix}/sequential_vaccination_transition/{VERSION}":
            raise ValueError("targeted repair owners changed")
    if config.get("base_config") != base.CONFIG or config.get("base_manifest_sha256") != BASE_MANIFEST_SHA:
        raise ValueError("targeted repair base lineage changed")
    if config.get("base_chunk_record") != {"path": "outputs/sequential_vaccination_transition/v2_restart/chunks/chunk_16/chunk.json", "bytes": 20395, "sha256": "ea18f9005973d3e0f4f9d8f36d20093d3b4dc963ca2a587436196071db6f70cf"}:
        raise ValueError("targeted repair original chunk pin changed")
    scheduler = config.get("scheduler", {})
    if scheduler.get("partition") != "v6_384" or scheduler.get("array_concurrency") != 12 or set(scheduler.get("resources", {})) != set(STAGES):
        raise ValueError("targeted repair scheduler graph changed")
    for resource in scheduler["resources"].values():
        if set(resource) != {"cpus", "memory_gib", "hours"} or any(type(value) is not int or value <= 0 for value in resource.values()):
            raise ValueError("finite positive scheduler resources required")
    # The scientific contract is validated again against actual sources.
    repair.target_coordinates(config)
    return {**config, "config_sha256": record(CONFIG)["sha256"]}


def _inventory():
    base_manifest_record = _exact_record(BASE_MANIFEST, BASE_MANIFEST_SHA)
    base_receipt_record = _exact_record(BASE_RECEIPT, BASE_RECEIPT_SHA)
    pair_manifest_record = _exact_record(PAIR_MANIFEST, PAIR_MANIFEST_SHA)
    pair_receipt_record = _exact_record(PAIR_RECEIPT, PAIR_RECEIPT_SHA)
    old = base.read_json(BASE_MANIFEST)
    code = {item["path"]: item for item in old["code_records"]}
    for path in NEW_CODE:
        item = record(path)
        if item["path"] in code and code[item["path"]] != item:
            raise ValueError("conflicting targeted code pin")
        code[item["path"]] = item
    for item in code.values():
        if record(item["path"]) != item:
            raise ValueError("protected scientific code changed: " + item["path"])
    dependencies = [base_manifest_record, base_receipt_record, pair_manifest_record, pair_receipt_record, record(POLICY)]
    if len({item["path"] for item in dependencies}) != len(dependencies):
        raise ValueError("duplicate targeted dependency")
    return [code[key] for key in sorted(code)], dependencies


def scientific_contract(config):
    return {"chunk_index": 16, "profile": "v6", "r0": 5.0, "objective": "deaths", "target_region": config["target_region"],
            "target_cell_count": 552, "shard_count": 12, "cells_per_shard": 46,
            "B": "reuse byte-identical accepted vaccination", "selection": "strict primary-death improvement only",
            "strict_improvement_epsilon": config["strict_improvement_epsilon"], "audit_scaled_gap_limit": config["audit_scaled_gap_limit"],
            "search": config["search"], "propagation": config["propagation"], "audit": config["audit"],
            "audit_candidate_adoption": False, "visual_smoothing": False, "secondary_selection_applied": False,
            "global_optimality_certified": False, "automatic_retry": False, "automatic_cancel": False}


def prepare(config):
    code, dependencies = _inventory()
    value = {"schema_version": "1.0", "study": config["study"], "version": VERSION, "created_at_utc": datetime.now(timezone.utc).isoformat(),
             "config_record": record(CONFIG), "code_records": code, "dependency_records": dependencies,
             "base_chunk_record": config["base_chunk_record"], "scientific_contract": scientific_contract(config)}
    return grid.write_json(ROOT / MANIFEST, value)


def verify_manifest(config, expected, manifest_path=MANIFEST):
    if grid.owned(ROOT / manifest_path) != ROOT / MANIFEST or not re.fullmatch(r"[0-9a-f]{64}", expected or ""):
        raise ValueError("explicit targeted manifest path and SHA256 required")
    item = record(MANIFEST)
    if item["sha256"] != expected:
        raise ValueError("deployed targeted manifest bytes changed")
    value = grid.read_record(item)
    code, dependencies = _inventory()
    required = {"schema_version": "1.0", "study": config["study"], "version": VERSION, "config_record": record(CONFIG),
                "code_records": code, "dependency_records": dependencies, "base_chunk_record": config["base_chunk_record"],
                "scientific_contract": scientific_contract(config)}
    if any(value.get(key) != expected_value for key, expected_value in required.items()):
        raise ValueError("targeted manifest contract changed")
    base.verify_manifest(base.load_config(), BASE_MANIFEST_SHA)
    return value, item


def base_config():
    return {**base.load_config(), "manifest_sha256": BASE_MANIFEST_SHA}


def preflight(config, original, sources, manifest, manifest_record):
    from .simple_grid import verify_combination
    started = time.perf_counter()
    base.read_gate(original, "preflight")
    verified = verify_combination(original, sources, 16, ROOT / original["output_root"], numerical=False)
    if verified["record"] != config["base_chunk_record"]:
        raise ValueError("full original chunk verification differs from the pinned compact result")
    adoption = repair.adopt(config, original, sources)
    grid.write_json(ROOT / config["output_root"] / "input_manifest.json", manifest)
    return grid.write_json(ROOT / config["output_root"] / "preflight.json", {
        "status": "valid_with_warnings", "error_count": 0, "errors": [], "manifest_sha256": manifest_record["sha256"],
        "chunk_index": 16, "target_cell_count": 552, "source_identity": sources.identity, "original_chunk": verified["record"],
        "adoption": adoption, "B_recomputed": False, "outside_target_recomputed": False,
        "scientific_work_started": False, "wall_seconds": time.perf_counter() - started})


def read_gate(config, name):
    path = ROOT / config["output_root"] / (name + (".json.gz" if name.endswith("_freeze") else ".json"))
    record_value = record(path)
    value = grid.read_record(record_value)
    if value.get("status", "valid_with_warnings") not in ("valid", "valid_with_warnings") or value.get("error_count", 0) != 0 or value.get("errors", []) != []:
        raise ValueError("target prerequisite failed: " + name)
    return record_value, value


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", default=CONFIG)
    parser.add_argument("--manifest", default=MANIFEST)
    parser.add_argument("--manifest-sha256", default=os.environ.get("SEQUENTIAL_SPOT_MANIFEST_SHA256"))
    parser.add_argument("--stage", required=True, choices=("prepare", *STAGES))
    parser.add_argument("--shard", type=int)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    if args.config != CONFIG or args.manifest != MANIFEST or not 1 <= args.workers <= 48:
        parser.error("exact targeted config/manifest and 1..48 workers required")
    array_stage = args.stage in ("search", "propagate", "audit")
    if array_stage != (args.shard is not None) or (args.shard is not None and not 0 <= args.shard < 12):
        parser.error("array stages require exactly one shard in 0..11")
    config = load_config(args.config)
    if args.stage == "prepare":
        print(json.dumps(prepare(config), sort_keys=True))
        return 0
    manifest, manifest_record = verify_manifest(config, args.manifest_sha256, args.manifest)
    config = {**config, "manifest_sha256": args.manifest_sha256}
    original = base_config()
    sources = base.load_sources(original)
    if args.stage == "preflight":
        result = preflight(config, original, sources, manifest, manifest_record)
    else:
        preflight_record = record(ROOT / config["output_root"] / "preflight.json")
        preflight_value = grid.read_record(preflight_record)
        if preflight_value.get("manifest_sha256") != args.manifest_sha256 or preflight_value.get("error_count") != 0:
            raise ValueError("accepted targeted preflight is required")
        if args.stage == "search":
            result = repair.run_shard(config, original, sources, "search", args.shard, args.workers)
        elif args.stage == "freeze-search":
            result = repair.freeze(config, original, sources, "search")
        elif args.stage == "propagate":
            freeze = record(ROOT / config["output_root"] / "chunks/chunk_16/search_freeze.json.gz")
            result = repair.run_shard(config, original, sources, "propagate", args.shard, args.workers, freeze)
        elif args.stage == "freeze-propagate":
            result = repair.freeze(config, original, sources, "propagate")
        elif args.stage == "audit":
            freeze = record(ROOT / config["output_root"] / "chunks/chunk_16/propagate_freeze.json.gz")
            result = repair.run_shard(config, original, sources, "audit", args.shard, args.workers, freeze)
        else:
            result = repair.validate(config, original, sources)
    print(json.dumps(result, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
