"""Reuse rigorously matching fixed-total continuations, when available."""

from __future__ import annotations

import csv
import gzip
import json
from pathlib import Path

import numpy as np

from experiments.first_opt_screening_dynamics.io import read_json_gz, write_json_atomic
from experiments.first_opt_screening_dynamics.storage import canonical_sha256, stage_shard_manifest
from .configuration import OBJECTIVES, Settings, ensure_writable, sha256_file


SCREENING_COLUMNS = ("0_19", "20_39", "40_59", "60_plus")


def reuse_path(settings: Settings) -> Path:
    return settings.output_root / "reuse_manifest.json"


def _validated_old_summary(settings: Settings) -> tuple[Path, dict] | None:
    root = settings.old_fixed_root
    receipt_path = root / "validation.json"
    metadata_path = root / "run_metadata.json"
    continuation_validation_path = root / "continuation_validation.json"
    if not receipt_path.is_file() or not metadata_path.is_file() or not continuation_validation_path.is_file():
        return None
    receipt = json.loads(receipt_path.read_text(encoding="utf-8"))
    metadata = json.loads(metadata_path.read_text(encoding="utf-8"))
    continuation_validation = json.loads(continuation_validation_path.read_text(encoding="utf-8"))
    summary_path = root / "summary.csv.gz"
    if receipt.get("status") not in {"valid", "valid_with_warnings"} or receipt.get("error_count") != 0 or receipt.get("summary_rows") != 30603 or receipt.get("config_sha256") != sha256_file(settings.continuation_config) or metadata.get("artifacts", {}).get("summary", {}).get("sha256") != sha256_file(summary_path):
        raise ValueError("existing fixed-total study is present but its validated summary is incompatible")
    if continuation_validation.get("status") not in {"valid", "valid_with_warnings"} or continuation_validation.get("error_count") != 0 or continuation_validation.get("validated_cell_count") != 30603 or continuation_validation.get("config_sha256") != receipt["config_sha256"] or continuation_validation.get("code_sha256") != receipt["code_sha256"] or continuation_validation.get("shards") != stage_shard_manifest(settings.continuation_settings, "continuation"):
        raise ValueError("existing fixed-total continuation validation or shard digests are incompatible")
    return summary_path, {"validation_sha256": sha256_file(receipt_path), "continuation_validation_sha256": sha256_file(continuation_validation_path), "summary_sha256": sha256_file(summary_path), "code_sha256": receipt["code_sha256"], "config_sha256": receipt["config_sha256"]}


def _source_policy(settings: Settings, objective: str, r0_index: int) -> tuple[dict, str]:
    path = settings.source_root / "cells" / f"{objective}__r0_{10 + r0_index:03d}.json"
    digest = sha256_file(path)
    cell = json.loads(path.read_text(encoding="utf-8"))
    identity = cell.get("identity", {})
    if cell.get("schema_version") != "1.0" or cell.get("status") != "complete" or identity.get("version") != settings.version or identity.get("objective") != objective or identity.get("r0_index") != r0_index or cell.get("provenance") != {"config_sha256": sha256_file(settings.source_config), "code_sha256": settings.source_receipt["code_sha256"]}:
        raise ValueError(f"invalid saved free-screening cell: {path}")
    return cell["result"]["matched_total_first_opt"], digest


def create_reuse_manifest(settings: Settings) -> dict:
    old = _validated_old_summary(settings)
    candidates: dict[tuple[str, int, int], tuple[dict, str]] = {}
    old_receipt = None
    if old is not None:
        summary_path, old_receipt = old
        source_policies = {(objective, r0_index): _source_policy(settings, objective, r0_index) for objective in OBJECTIVES for r0_index in range(101)}
        with gzip.open(summary_path, "rt", encoding="utf-8", newline="") as stream:
            for row in csv.DictReader(stream):
                objective, r0_index, total_index = row["objective"], int(row["r0_index"]), int(row["total_index"])
                if objective not in OBJECTIVES or not 0 <= r0_index < 101 or not 0 <= total_index <= 100:
                    continue
                policy, source_digest = source_policies[(objective, r0_index)]
                rates = policy["evaluation"]["screening_rates"]
                old_rates = [float(row[f"first_opt_screening_{label}"]) for label in SCREENING_COLUMNS]
                source_total = float(policy["screening_total"])
                if abs(source_total - total_index / 100) <= 1e-8 and np.allclose(rates, old_rates, rtol=0, atol=1e-8):
                    candidates[(objective, r0_index, total_index)] = (policy, source_digest)
    reused: dict[str, dict] = {}
    if candidates:
        for shard_path in sorted((settings.old_fixed_root / "continuation" / "shards").glob("*.json.gz")):
            shard = read_json_gz(shard_path)
            if shard.get("stage") != "continuation" or shard.get("provenance") != {"config_sha256": old_receipt["config_sha256"], "code_sha256": old_receipt["code_sha256"]}:
                raise ValueError(f"existing continuation shard provenance differs: {shard_path}")
            for cell in shard["cells"]:
                identity = cell["identity"]
                key = (identity["objective"], identity["r0_index"], identity["total_index"])
                if key not in candidates:
                    continue
                policy, source_digest = candidates[key]
                source_first = np.asarray(policy["evaluation"]["phases"]["first"]["cumulative_infection_fraction_by_age"], dtype=float)
                old_first = np.asarray(cell["minimum_vaccination"]["phases"]["first"]["cumulative_infection_fraction_by_age"], dtype=float)
                if source_first.shape != (8,) or old_first.shape != (8,) or not np.allclose(source_first, old_first, rtol=2e-10, atol=2e-9):
                    continue
                name = f"{key[0]}__r0_{10 + key[1]:03d}"
                reused[name] = {
                    "source_cell_sha256": source_digest,
                    "old_coordinate": {"objective": key[0], "r0_index": key[1], "total_index": key[2]},
                    "old_shard": shard_path.relative_to(settings.old_fixed_root).as_posix(),
                    "old_shard_sha256": sha256_file(shard_path),
                    "old_cell_sha256": canonical_sha256(cell),
                    "minimum_vaccination": cell["minimum_vaccination"],
                    "buffer_screening": cell["buffer_screening"],
                }
    payload = {
        "schema_version": "1.0",
        "version": settings.version,
        "config_sha256": settings.config_sha256,
        "code_sha256": settings.code_sha256,
        "source_validation_sha256": settings.source_validation_sha256,
        "source_summary_sha256": settings.source_summary_sha256,
        "old_study": old_receipt,
        "candidate_count": len(candidates),
        "reused_count": len(reused),
        "reused": reused,
    }
    path = reuse_path(settings)
    if not path.is_file() or json.loads(path.read_text(encoding="utf-8")) != payload:
        ensure_writable(path)
        write_json_atomic(path, payload)
    return payload


def load_reuse_manifest(settings: Settings) -> dict:
    payload = json.loads(reuse_path(settings).read_text(encoding="utf-8"))
    if payload.get("schema_version") != "1.0" or payload.get("version") != settings.version or payload.get("config_sha256") != settings.config_sha256 or payload.get("code_sha256") != settings.code_sha256 or payload.get("source_validation_sha256") != settings.source_validation_sha256 or payload.get("source_summary_sha256") != settings.source_summary_sha256 or payload.get("reused_count") != len(payload.get("reused", {})):
        raise ValueError("reuse manifest has stale or incompatible provenance")
    return payload


__all__ = ["create_reuse_manifest", "load_reuse_manifest", "reuse_path"]
