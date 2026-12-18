"""Promote and apply the validated v6 cumulative-objective transition revision.

The original aggregate remains immutable. ``summary.csv`` in the companion
revision is a 1,766-row patch table, not a replacement aggregate. All outcome
metrics are recomputed from the saved eight-age states of the revised policy;
deaths and YLL are evaluated outcomes, not separately reoptimized objectives.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

from experiments.first_opt_screening_dynamics.configuration import code_sha256, load_settings
from experiments.first_opt_screening_dynamics.model import build_experiment_context, terminal_state_payload
from src.epidemiology import effective_reproduction_number


ROOT = Path(__file__).resolve().parents[2]
CONFIG = ROOT / "config/experiments/first_opt_screening_dynamics_v6.json"
BASE = ROOT / "outputs/first_opt_screening_dynamics/v6"
REVISION = BASE / "transition_refinement_v1"
LOG = ROOT / "logs/first_opt_screening_dynamics/v6/transition_refinement_v1"
SOURCE = ROOT / "exploration_pipeline/outputs/screening_transition_threshold_refinement/v1"
SOURCE_LOG = ROOT / "exploration_pipeline/logs/screening_transition_threshold_refinement/v1"
PROTOTYPE = ROOT / "exploration_pipeline/prototypes/screening_transition_threshold_refinement.py"
BANDS = ("0_19", "20_39", "40_59", "60_plus")
KEYS = ["r0_index", "total_index"]
WARNING = "transition_refinement_has_no_search_consensus_or_secondary_selection_certificate"
LOG_NAMES = {"validation.json": "source_validation.json", "review.json": "source_review.json", "extra_direction_review.json": "extra_direction_review.json"}


def _sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def _repo_path(path):
    resolved = (ROOT / str(path).replace("\\", "/")).resolve()
    if not resolved.is_relative_to(ROOT):
        raise ValueError(f"artifact escapes repository: {path}")
    return resolved


def _write_exact(path, content, owner):
    path, owner = path.resolve(), owner.resolve()
    if not owner.is_relative_to(ROOT) or not path.is_relative_to(owner):
        raise ValueError("promotion write escapes artifact owner")
    if any(part in {"AnalysisData", "AnalysisDataTmp", "ExperimentalData", "ExperimentalDataTmp"} for part in path.relative_to(ROOT).parts):
        raise ValueError("promotion write enters a read-only directory")
    if path.exists():
        if path.read_bytes() != content:
            raise ValueError(f"refusing to overwrite a different revision artifact: {path}")
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    # Recheck after directory creation, including any existing symbolic links.
    if not path.resolve().is_relative_to(owner):
        raise ValueError("promotion destination changed ownership")
    with path.open("xb") as stream:
        stream.write(content)


def _json_bytes(record):
    return (json.dumps(record, indent=2, sort_keys=True, allow_nan=False) + "\n").encode("utf-8")


def _assert_close(actual, expected, label, atol=1e-8):
    if not np.allclose(actual, expected, atol=atol, rtol=1e-11, equal_nan=False):
        raise ValueError(f"revision mismatch: {label}")


def _base_inputs(expected_sources):
    for name, expected in expected_sources.items():
        if _sha(_repo_path(name)) != expected:
            raise ValueError(f"original source fingerprint changed: {name}")
    metadata, validation = _json(BASE / "run_metadata.json"), _json(BASE / "validation.json")
    if validation.get("error_count") != 0 or not str(validation.get("status")).startswith("valid"):
        raise ValueError("original aggregate lacks valid validation")
    if _sha(CONFIG) != metadata["config_sha256"] or code_sha256(CONFIG) != metadata["code_sha256"]:
        raise ValueError("original model or configuration fingerprint changed")
    for item in [*metadata["inputs"], *metadata["artifacts"].values()]:
        if _sha(_repo_path(item["path"])) != item["sha256"]:
            raise ValueError(f"original input or aggregate fingerprint changed: {item['path']}")
    rows = pd.read_csv(BASE / "summary.csv.gz")
    rows = rows.loc[rows.objective.eq("cumulative_infections")].copy()
    _check_grid(rows)
    return rows, metadata, validation


def _check_grid(rows):
    expected = {(r, i) for r in range(101) for i in range(101)}
    actual = set(map(tuple, rows[KEYS].to_numpy()))
    if len(rows) != 10201 or actual != expected or not rows.objective.eq("cumulative_infections").all():
        raise ValueError("revision requires the complete original 101 by 101 cumulative-infections grid")


def _check_receipts(validation, review, extra):
    if validation.get("status") != "passed" or validation.get("mode") != "band" or validation.get("selected_cells") != 1766 or validation.get("rt_band") != [1, 1.6]:
        raise ValueError("refinement has no complete passed 1,766-cell receipt")
    if review.get("status") != "passed" or review.get("complete_unique_band_cells") != 1766:
        raise ValueError("refinement review is incomplete")
    for key in ("all_policy_bounds_and_age_state_ordering", "all_weighted_burdens_and_rt_recomputed"):
        if review.get(key) is not True:
            raise ValueError(f"refinement review failed: {key}")
    if review.get("independent_terminal_replay_cells", 0) < 5 or review.get("maximum_terminal_replay_error", 1) > 1e-8:
        raise ValueError("independent terminal replay review failed")
    if len(extra.get("samples", [])) != 3 or extra.get("additional_random_directions", 0) < 32:
        raise ValueError("additional-direction review is incomplete")
    for sample in extra["samples"]:
        _assert_close(sample["extra_improvement_pp"], 100 * (sample["base_final"] - sample["extra_directions_final"]), "extra-direction improvement")
    if any(item.get("global_optimality_certified") is not False for item in (validation, review, extra)):
        raise ValueError("revision must not claim a global optimality certificate")


def _canonical_patch(base, curves, cell_directory, fingerprint):
    selected = base.loc[(base.buffer_rt_before > 1 + 1e-10) & (base.buffer_rt_before <= 1.6)].set_index(KEYS)
    indices = pd.MultiIndex.from_frame(curves[KEYS])
    if len(selected) != 1766 or len(curves) != 1766 or indices.has_duplicates or set(indices) != set(selected.index):
        raise ValueError("refinement coordinates do not exactly cover the selected threshold band")
    expected_names = {f"r{int(r):03d}_i{int(i):03d}.json" for r, i in indices}
    if {path.name for path in cell_directory.glob("*.json")} != expected_names:
        raise ValueError("refinement checkpoints are missing or contain unexpected cells")
    context = build_experiment_context(load_settings(CONFIG), 1.0)
    records = []
    for curve in curves.sort_values(KEYS).to_dict("records"):
        key = (int(curve["r0_index"]), int(curve["total_index"]))
        old = selected.loc[key]
        cell = _json(cell_directory / f"r{key[0]:03d}_i{key[1]:03d}.json")
        if curve["fingerprint"] != fingerprint or cell["fingerprint"] != fingerprint:
            raise ValueError(f"cell fingerprint mismatch: {key}")
        for name, value in curve.items():
            if isinstance(value, (float, int)) and not isinstance(value, bool):
                _assert_close(value, cell[name], f"CSV/checkpoint {key}/{name}", atol=1e-12)
            elif value != cell[name]:
                raise ValueError(f"CSV/checkpoint mismatch: {key}/{name}")
        if cell["global_optimality_certified"] is not False:
            raise ValueError("cell incorrectly claims global optimality")
        _assert_close([cell["r0"], cell["initial_intensity"], cell["old_final"], cell["old_total"], cell["rt_before"]],
                      [old.r0, old.target_screening_total, old.buffer_third_cumulative_infections_normalized, old.buffer_screening_total, old.buffer_rt_before], f"original values {key}")
        states = [np.asarray(cell[f"{phase}_by_age"], dtype=float) for phase in ("first", "second", "third")]
        payloads = [terminal_state_payload(context, state) for state in states]
        if any(np.any(later < earlier - 1e-12) for earlier, later in zip(states, states[1:])):
            raise ValueError(f"cumulative age states decrease: {key}")
        _assert_close([p["normalized_totals"]["cumulative_infections"] for p in payloads], [cell["first_final"], cell["second_final"], cell["new_final"]], f"cumulative state totals {key}")
        for metric in ("cumulative_infections", "deaths", "yll"):
            for scale in ("normalized", "absolute"):
                _assert_close(payloads[0][f"{scale}_totals"][metric], old[f"first_opt_first_{metric}_{scale}"], f"unchanged first state {key}/{metric}/{scale}")
        if cell["new_final"] > cell["old_final"] + 1e-10:
            raise ValueError(f"refinement worsens incumbent: {key}")
        _assert_close(cell["improvement_pp"], 100 * (cell["old_final"] - cell["new_final"]), f"improvement {key}")
        rates = np.array([cell[f"screening_{band}"] for band in BANDS])
        if not np.isfinite(rates).all() or np.any((rates < 0) | (rates > 1)):
            raise ValueError(f"refined screening policy outside bounds: {key}")
        _assert_close(context.screening_resource_weights @ rates, cell["new_total"], f"screening total {key}")
        for state, name in ((states[0], "rt_before"), (states[1], "rt_after")):
            rt = effective_reproduction_number(np.asarray(context.initial_state.total) - state, context.open_parameters.transmission_matrix * cell["r0"], context.open_parameters.effective_infectiousness)
            _assert_close(rt, cell[name], f"reopened Rt {key}/{name}")
        warnings = json.loads(old.qc_warnings) if isinstance(old.qc_warnings, str) else []
        # Preserve original QC as explicitly historical, not a fresh certificate.
        warnings = [f"original_aggregate: {warning}" for warning in warnings] + [WARNING]
        record = dict(r0_index=key[0], total_index=key[1], r0=cell["r0"], target_screening_total=cell["initial_intensity"])
        record.update({f"buffer_screening_{band}": float(value) for band, value in zip(BANDS, rates)})
        record.update(buffer_screening_total=cell["new_total"], buffer_rt_before=cell["rt_before"], buffer_rt_after=cell["rt_after"],
                      buffer_search_agreement=False, buffer_secondary_selection_agreement=False, buffer_selection_agreement=False,
                      buffer_retry_used=False, buffer_selected_primary_gap_normalized=0.0, buffer_method="threshold_ray_multistart_refinement",
                      buffer_elapsed_seconds=cell["elapsed_seconds"], qc_passed=False, qc_warnings=json.dumps(warnings))
        for phase, payload in zip(("second", "third"), payloads[1:]):
            for scale in ("normalized", "absolute"):
                record.update({f"buffer_{phase}_{metric}_{scale}": value for metric, value in payload[f"{scale}_totals"].items()})
        records.append(record)
    return pd.DataFrame(records)


def _check_patch(actual, expected):
    actual, expected = actual.sort_values(KEYS).reset_index(drop=True), expected.sort_values(KEYS).reset_index(drop=True)
    if list(actual.columns) != list(expected.columns) or actual.shape != expected.shape:
        raise ValueError("canonical patch schema or shape mismatch")
    for column in expected:
        if pd.api.types.is_numeric_dtype(expected[column]) and not pd.api.types.is_bool_dtype(expected[column]):
            _assert_close(actual[column], expected[column], f"canonical patch {column}", atol=1e-10)
        elif not actual[column].equals(expected[column]):
            raise ValueError(f"canonical patch values mismatch: {column}")


def _validated_revision():
    if not (REVISION / "validation.json").is_file():
        raise FileNotFoundError("promoted transition revision is required; run python -B -m analysis_pipeline.scripts.screening_transition_refinement")
    metadata, receipt = _json(REVISION / "run_metadata.json"), _json(REVISION / "validation.json")
    if receipt.get("status") != "passed" or receipt.get("error_count") != 0 or receipt.get("validated_cells") != 1766 or receipt.get("run_metadata_sha256") != _sha(REVISION / "run_metadata.json"):
        raise ValueError("promoted transition validation receipt is invalid")
    for item in metadata["artifacts"]:
        path = _repo_path(item["path"])
        if not path.is_relative_to(REVISION) and not path.is_relative_to(LOG):
            raise ValueError("revision manifest references an unexpected artifact owner")
        if _sha(path) != item["sha256"] or path.stat().st_size != item["bytes"]:
            raise ValueError(f"promoted revision artifact changed: {item['path']}")
    validation, review, extra = [_json(LOG / name) for name in LOG_NAMES.values()]
    _check_receipts(validation, review, extra)
    base, _, _ = _base_inputs(metadata["original_sources"])
    curves = pd.read_csv(REVISION / "source_curves.csv")
    if _sha(REVISION / "source_curves.csv") != validation["csv_sha256"] or metadata["source_fingerprint"] != validation["fingerprint"]:
        raise ValueError("promoted source CSV fingerprint mismatch")
    expected = _canonical_patch(base, curves, REVISION / "cells", metadata["source_fingerprint"])
    patch = pd.read_csv(REVISION / "summary.csv")
    _check_patch(patch, expected)
    return base, patch, {**metadata, "validation": receipt, "revision_path": str(REVISION.relative_to(ROOT)), "summary_sha256": _sha(REVISION / "summary.csv")}


def apply_transition_refinement(rows: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    """Apply the mandatory validated patch to an untouched cumulative grid."""
    _check_grid(rows)
    base, patch, info = _validated_revision()
    original = base.set_index(KEYS).sort_index()
    supplied = rows.set_index(KEYS).sort_index()
    for column in original:
        if column not in supplied:
            raise ValueError(f"input grid omits original column: {column}")
        if pd.api.types.is_numeric_dtype(original[column]):
            if not np.allclose(original[column], supplied[column], rtol=1e-11, atol=1e-10, equal_nan=True):
                raise ValueError(f"input grid is not the original aggregate: {column}")
        elif not original[column].equals(supplied[column]):
            raise ValueError(f"input grid is not the original aggregate: {column}")
    updated = rows.copy().set_index(KEYS)
    patch = patch.set_index(KEYS)
    fields = [name for name in patch if name.startswith("buffer_") or name in ("qc_passed", "qc_warnings")]
    updated.loc[patch.index, fields] = patch[fields]
    updated = updated.reset_index()[rows.columns]
    updated.index = rows.index
    return updated, info


def promote_revision():
    validation, review, extra = [_json(SOURCE_LOG / name) for name in LOG_NAMES]
    _check_receipts(validation, review, extra)
    base, base_metadata, base_validation = _base_inputs(validation["sources"])
    if _sha(SOURCE / "summary.csv") != validation["csv_sha256"]:
        raise ValueError("diagnostic CSV differs from its passed receipt")
    expected_fingerprint = hashlib.sha256(json.dumps({"source": validation["sources"], "script": _sha(PROTOTYPE), "rt_max": 1.6}, sort_keys=True).encode()).hexdigest()
    if expected_fingerprint != validation["fingerprint"]:
        raise ValueError("diagnostic source/prototype fingerprint differs")
    curves = pd.read_csv(SOURCE / "summary.csv")
    patch = _canonical_patch(base, curves, SOURCE / "cells", validation["fingerprint"])
    copies = [(SOURCE / "summary.csv", REVISION / "source_curves.csv")]
    copies += [(path, REVISION / "cells" / path.name) for path in sorted((SOURCE / "cells").glob("*.json"))]
    copies += [(SOURCE_LOG / source, LOG / destination) for source, destination in LOG_NAMES.items()]
    for source, destination in copies:
        _write_exact(destination, source.read_bytes(), LOG if destination.is_relative_to(LOG) else REVISION)
        if _sha(source) != _sha(destination):
            raise ValueError(f"promoted copy differs from source: {source}")
    _write_exact(REVISION / "summary.csv", patch.to_csv(index=False, lineterminator="\n").encode("utf-8"), REVISION)
    artifacts = [destination for _, destination in copies] + [REVISION / "summary.csv"]
    metadata = {
        "schema_version": "1.0", "study": "first_opt_screening_dynamics", "version": "v6/transition_refinement_v1",
        "objective": "cumulative_infections", "patch_rows": 1766, "base_grid_rows": 10201,
        "scope": "buffer policies and their second/third cumulative states for 1 + 1e-10 < reopened Rt <= 1.6",
        "original_sources": validation["sources"], "original_code_sha256": base_metadata["code_sha256"],
        "source_fingerprint": validation["fingerprint"], "source_prototype_sha256": _sha(PROTOTYPE),
        "promotion_module_sha256": _sha(Path(__file__)), "global_optimality_certified": False,
        "secondary_selection_applied": False, "search_consensus_established": False,
        "method": "threshold_ray_multistart_refinement",
        "metric_contract": "All normalized and absolute cumulative-infection/death/YLL outcomes are evaluated from saved eight-age second/third states; only cumulative infections were optimized.",
        "immutability_contract": "Original aggregate, metadata, validation and shards remain unchanged; summary.csv is a canonical 1766-row buffer-only overlay. source_curves.csv, cells and source receipts are byte-exact copies.",
        "original_validation_warnings": base_validation.get("warnings", []),
        "quality_warning": WARNING,
        "artifacts": [{"path": str(path.relative_to(ROOT)).replace("\\", "/"), "bytes": path.stat().st_size, "sha256": _sha(path)} for path in artifacts],
    }
    _write_exact(REVISION / "run_metadata.json", _json_bytes(metadata), REVISION)
    receipt = {"status": "passed", "error_count": 0, "validated_cells": 1766, "run_metadata_sha256": _sha(REVISION / "run_metadata.json"),
               "checks": ["original fingerprints", "complete unique threshold-band coordinates", "source receipts and CSV hash", "all checkpoint fingerprints", "policy bounds and weighted totals", "ordered age states", "all second/third metric totals", "reopened reproduction numbers", "original first state unchanged", "exact evidence copies"],
               "global_optimality_certified": False, "secondary_selection_applied": False}
    _write_exact(REVISION / "validation.json", _json_bytes(receipt), REVISION)
    return _validated_revision()[2]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-only", action="store_true", help="Validate the installed companion revision without writing or rerunning optimization.")
    args = parser.parse_args()
    info = _validated_revision()[2] if args.check_only else promote_revision()
    print(json.dumps({"status": "passed", "revision_path": info["revision_path"], "patch_rows": info["patch_rows"], "summary_sha256": info["summary_sha256"], "global_optimality_certified": False}, indent=2))


if __name__ == "__main__":
    main()
