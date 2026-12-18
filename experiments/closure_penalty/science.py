"""Shared source, weight, and strict terminal-state contracts for closure penalties."""

from __future__ import annotations

from contextlib import contextmanager
import csv
from dataclasses import dataclass, replace
from functools import lru_cache
import hashlib
import json
import os
from pathlib import Path
import subprocess
from uuid import uuid4

import numpy as np

from experiments.second_wave_dynamics.configuration import ModelSettings
from experiments.second_wave_dynamics.model import PolicyEvaluator, build_experiment_context


ROOT = Path(os.environ.get("CLOSURE_PENALTY_PROJECT_ROOT", Path(__file__).resolve().parents[2]))
REMOTE = Path("/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics")
OUTPUT = ROOT / "outputs" / "closure_penalty" / "contact_v1"
LOG = ROOT / "logs" / "closure_penalty" / "contact_v1"
CONFIG = ROOT / "config" / "experiments" / "closure_penalty_contact_v1.json"
R0_VALUES = tuple(index / 10 for index in range(10, 111))
OBJECTIVES = ("cumulative_infections", "deaths")
SETTINGS = ("school", "work", "other")
CAPS = (0.01, 0.02, 0.05)
PENALTIES = ("total", "fairness", "first_final")


def checked(path: Path) -> Path:
    path = Path(path)
    resolved = (Path(subprocess.run(["realpath", "-m", "--", str(path)], check=True, capture_output=True, text=True, timeout=8).stdout.strip())
                if ROOT == REMOTE else path.resolve())
    if path != resolved or not resolved.is_relative_to(ROOT):
        raise ValueError(f"unexpected project path {path}")
    return resolved


def directory(path: Path) -> Path:
    path = checked(path)
    if not path.is_dir():
        directory(path.parent)
        checked(path).mkdir(exist_ok=True)
    return path


@contextmanager
def atomic_path(path: Path, *, replace: bool = False):
    path = checked(path)
    directory(path.parent)
    temporary = checked(path.with_name(f".{path.name}.{uuid4().hex}.tmp"))
    try:
        yield temporary
        with checked(temporary).open("rb") as stream:
            os.fsync(stream.fileno())
        if replace:
            os.replace(checked(temporary), checked(path))
        else:
            os.link(checked(temporary), checked(path))
    finally:
        if temporary.exists():
            checked(temporary).unlink()


def read_json(path: Path) -> dict:
    return json.loads(checked(path).read_text(encoding="utf-8"))


def save_json(path: Path, value, *, replace: bool = False) -> None:
    with atomic_path(path, replace=replace) as temporary:
        with checked(temporary).open("x", encoding="utf-8") as stream:
            json.dump(value, stream, indent=2, ensure_ascii=True, allow_nan=False)
            stream.write("\n")


def record(path: Path) -> dict:
    path = checked(path)
    with path.open("rb") as stream:
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
    return {"path": path.relative_to(ROOT).as_posix(), "bytes": path.stat().st_size, "sha256": digest}


@dataclass(frozen=True)
class ClosureInputs:
    region_code: str
    contact_variant: str
    input_paths: dict[str, Path]
    model: ModelSettings
    resource_basis: str = "contact_volume"


@dataclass(frozen=True)
class Study:
    settings: ClosureInputs
    reference_candidates: dict[str, Path]
    sweep: dict
    scan: dict
    base_config: Path


@lru_cache(maxsize=1)
def load_study() -> Study:
    raw = read_json(CONFIG)
    if (raw["schema_version"], raw["study"], raw["version"], raw["resource_basis"], tuple(raw["objectives"]), tuple(raw["loss_caps"])) != (
        1, "closure_penalty", "contact_v1", "contact_volume", OBJECTIVES, CAPS
    ):
        raise ValueError("unexpected closure penalty configuration")
    base_config = checked(ROOT / raw["base_config"])
    base = read_json(base_config)
    base_study = base["study"]
    if (base_study["name"], base_study["version"], base_study["region_code"], base_study["contact_variant"]) != (
        "second_wave_dynamics", "v1", "840", "reciprocal"
    ) or base_study.get("resource_basis", "contact_volume") != "contact_volume":
        raise ValueError("penalty study must reuse US reciprocal contact-volume closure inputs")
    model = dict(base["model"])
    if model.pop("second_wave_seed_contract") != "infinitesimal reintroduction, major-outbreak branch":
        raise ValueError("wrong terminal withdrawal convention")
    paths = {name: checked(ROOT / value) for name, value in base["inputs"].items()}
    if (not all(path.is_relative_to(ROOT / "data_assets" / "processed") for path in paths.values())
            or not 0 < model["strict_ctol"] < model["search_ctol"]):
        raise ValueError("invalid formal closure inputs or solver tolerances")
    references = {name: checked(ROOT / path) for name, path in raw["references"].items()}
    if set(references) != {"contact", "equal"} or not all(path.is_relative_to(LOG / "runtime" / "references") for path in references.values()):
        raise ValueError("reference paths must use the new pinned runtime")
    if raw["scan"] != {"r0": [3, 9], "count_per_dimension": 101}:
        raise ValueError("unexpected complete-grid settings")
    return Study(ClosureInputs("840", "reciprocal", paths, ModelSettings(**model)), references, raw["sweep"], raw["scan"], base_config)


def plot_weights(mixing) -> np.ndarray:
    """Use the operation order in plot_npi_off_closure.py."""
    if tuple(mixing.setting_names) != ("home", *SETTINGS) or len(mixing.age_labels) != 8:
        raise ValueError("expected home/school/work/other contact matrices for eight ages")
    setting_contacts = mixing.contact_rates_by_setting.sum(axis=-1)
    population = mixing.populations
    non_home_contacts = setting_contacts[1:]
    setting_volumes = non_home_contacts @ population
    if np.any(setting_contacts.sum(axis=0) <= 0) or np.any(setting_volumes <= 0) or not np.isfinite(setting_volumes).all():
        raise ValueError("invalid population-weighted contact volumes")
    weights = setting_volumes / setting_volumes.sum()
    weights.setflags(write=False)
    return weights


def build_evaluator(study: Study, r0: float):
    context = build_experiment_context(study.settings, float(r0))
    weights = plot_weights(context.mixing)
    if not np.allclose(context.resource_weights, weights, rtol=0, atol=1e-12):
        raise ValueError("formal model and plot resource weights disagree")
    context = replace(context, resource_weights=weights)
    return context, PolicyEvaluator(context, study.settings)


def check_formal_totals(study: Study, context) -> dict:
    """Pin both reference artifacts and independently repeat the formal plot checks."""
    references = {}
    records = {}
    max_error = 0.0
    weights = context.resource_weights
    contact = record(study.settings.input_paths["mixing_dataset"])
    formal = read_json(study.base_config)
    expected_keys = {(index, objective) for index in range(len(R0_VALUES)) for objective in OBJECTIVES}
    for source, path in study.reference_candidates.items():
        source_files = {name: record(path / name) for name in ("summary.csv", "run_metadata.json", "validation.json")}
        meta = read_json(path / "run_metadata.json")
        validation = read_json(path / "validation.json")
        expected_version = "v1" if source == "contact" else "v1_equal_settings"
        accepted = {"valid", "valid_with_warnings"} if source == "contact" else {"valid"}
        if (meta["version"] != expected_version or meta["study"] != "second_wave_dynamics" or validation["status"] not in accepted
                or validation["error_count"] != 0 or validation["config_sha256"] != meta["config_sha256"]
                or validation["artifacts"]["summary"]["sha256"] != source_files["summary.csv"]["sha256"]
                or meta["artifacts"]["summary"]["sha256"] != source_files["summary.csv"]["sha256"]):
            raise ValueError(f"unverified {source} closure reference artifacts")
        if meta["config"]["model"] != formal["model"] or meta["config"]["inputs"] != formal["inputs"]:
            raise ValueError(f"{source} closure reference uses different scientific inputs")
        if not any(item["name"] == "mixing_dataset" and all(item[key] == contact[key] for key in contact) for item in meta["inputs"]):
            raise ValueError(f"{source} closure reference uses a different contact matrix")
        with checked(path / "summary.csv").open(encoding="utf-8", newline="") as stream:
            rows = list(csv.DictReader(stream))
        if len(rows) != validation["artifacts"]["summary"]["rows"]:
            raise ValueError(f"incomplete {source} reference table")
        candidates = {}
        for row in rows:
            saved_weights = np.array([float(row[f"resource_weight_{setting}"]) for setting in SETTINGS])
            displayed_weights = weights if source == "contact" else np.full(3, 1.0 / 3.0)
            if not np.allclose(saved_weights, displayed_weights, rtol=0, atol=1e-9):
                raise ValueError(f"{source} closure reference weights differ")
            policies = []
            for prefix in ("second_opt", "matched_total_first_opt"):
                rates = np.array([float(row[f"{prefix}_closure_{setting}"]) for setting in SETTINGS])
                if not np.isfinite(rates).all() or np.any((rates < 0) | (rates > 1)):
                    raise ValueError(f"invalid {source} reference strategy")
                total = float(rates @ weights)
                saved = float(row[f"{prefix}_closure_total" if source == "contact" else f"{prefix}_contact_total"])
                max_error = max(max_error, abs(total - saved))
                if abs(total - saved) > 1e-9:
                    raise ValueError(f"{source} reference total disagrees with plotting calculation")
                policies.append(rates)
            if row["objective"] in OBJECTIVES:
                index = int(row["r0_index"])
                key = (index, row["objective"])
                if key in candidates or not 0 <= index < len(R0_VALUES) or float(row["r0"]) != R0_VALUES[index]:
                    raise ValueError(f"invalid {source} reference coordinate")
                candidates[key] = tuple(policies)
        if set(candidates) != expected_keys:
            raise ValueError(f"missing {source} closure reference cells")
        references[source] = candidates
        records[source] = source_files
    return {"weights": weights.tolist(), "contact_input": contact, "references": references, "reference_records": records, "maximum_absolute_total_residual": max_error}


def load_references(study: Study, context):
    return check_formal_totals(study, context)["references"]


def allocation_metrics(rates: np.ndarray, weights: np.ndarray) -> tuple[float, float | None, float]:
    total = float(rates @ weights)
    if total > 0.0:
        shares = weights * rates / total
        inequality = float(np.sum((shares - weights) ** 2 / weights))
    else:
        inequality = None
    return total, inequality, 100.0 * (total - float(rates.mean()))
