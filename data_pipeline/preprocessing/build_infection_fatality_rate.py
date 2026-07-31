"""Build auditable age-specific IFR curves from the pinned Levin source XML."""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
from typing import Any
from uuid import uuid4

import numpy as np
import pandas as pd
import yaml

from data_pipeline.acquisition.acquire_infection_fatality_rate import SOURCE_DOI, SOURCE_PMCID, extract_model_spec_from_xml, sha256_file


REPO_ROOT = Path(__file__).resolve().parents[2]
READ_ONLY_REPO_DIRS = tuple(REPO_ROOT / name for name in ("AnalysisData", "AnalysisDataTmp", "ExperimentalData", "ExperimentalDataTmp", "Figure"))
WPP_AGE_LABELS = tuple([f"{start}-{start + 4}" for start in range(0, 100, 5)] + ["100+"])
WPP_REPRESENTATIVE_AGES = np.r_[np.arange(2.5, 100.0, 5.0), 102.5]


def require_writable_repo_output(value: str | Path) -> Path:
    path = Path(value).resolve()
    try:
        path.relative_to(REPO_ROOT)
    except ValueError as exc:
        raise ValueError(f"IFR output must stay inside the repository: {path}") from exc
    if any(path == root or root in path.parents for root in READ_ONLY_REPO_DIRS):
        raise ValueError(f"IFR output cannot be written under a read-only project directory: {path}")
    return path


def resolve_path(value: str | Path) -> Path:
    path = Path(value)
    return path.resolve() if path.is_absolute() else (REPO_ROOT / path).resolve()


def display_source_path(path: Path) -> str:
    resolved = path.resolve()
    try:
        return resolved.relative_to(REPO_ROOT).as_posix()
    except ValueError:
        return str(resolved)


def load_config(path: Path) -> dict[str, Any]:
    return yaml.safe_load(path.read_text(encoding="utf-8"))["infection_fatality_rate_preprocessing"]


def levin_ifr_fraction(age: np.ndarray, intercept: float, age_slope: float, min_age: float, max_age: float) -> np.ndarray:
    evaluation_age = np.clip(np.asarray(age, dtype=float), min_age, max_age)
    return np.power(10.0, intercept + age_slope * evaluation_age) / 100.0


def build_ifr_curves(source_xml: Path, config: dict[str, Any]) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, Any]]:
    spec = extract_model_spec_from_xml(source_xml)
    processing = config["processing"]
    expected = (
        float(processing["log10_ifr_percent_intercept"]),
        float(processing["log10_ifr_percent_age_slope"]),
        float(processing["reported_min_age_years"]),
        float(processing["reported_max_age_years"]),
    )
    observed = (
        float(spec["log10_ifr_percent_intercept"]),
        float(spec["log10_ifr_percent_age_slope"]),
        float(spec["reported_min_age_years"]),
        float(spec["reported_max_age_years"]),
    )
    if observed != expected:
        raise ValueError(f"IFR config/source mismatch: expected {expected}, found {observed}")
    intercept, slope, min_age, max_age = observed

    integer_ages = np.arange(int(min_age), int(max_age) + 1, dtype=float)
    integer_ifr = levin_ifr_fraction(integer_ages, intercept, slope, min_age, max_age)
    integer_curve = pd.DataFrame({
        "age_years": integer_ages.astype(int),
        "evaluation_age_years": integer_ages,
        "ifr_fraction": integer_ifr,
        "ifr_percent": 100.0 * integer_ifr,
    })

    evaluation_ages = np.clip(WPP_REPRESENTATIVE_AGES, min_age, max_age)
    wpp_ifr = levin_ifr_fraction(WPP_REPRESENTATIVE_AGES, intercept, slope, min_age, max_age)
    wpp_curve = pd.DataFrame({
        "age_group": WPP_AGE_LABELS,
        "representative_age_years": WPP_REPRESENTATIVE_AGES,
        "evaluation_age_years": evaluation_ages,
        "ifr_fraction": wpp_ifr,
        "ifr_percent": 100.0 * wpp_ifr,
    })
    if not integer_curve["ifr_fraction"].is_monotonic_increasing or not wpp_curve["ifr_fraction"].is_monotonic_increasing:
        raise ValueError("Levin IFR curves must be monotonically increasing")
    if not ((integer_curve["ifr_fraction"] > 0) & (integer_curve["ifr_fraction"] < 1)).all():
        raise ValueError("Levin IFR fractions must lie strictly between zero and one")

    metadata = {
        "schema_version": str(config["dataset"]["schema_version"]),
        "dataset_name": str(config["dataset"]["name"]),
        "version": str(config["dataset"]["version"]),
        "created_at_utc": datetime.now(timezone.utc).isoformat(),
        "source_doi": SOURCE_DOI,
        "source_pmcid": SOURCE_PMCID,
        "source_xml": display_source_path(source_xml),
        "source_xml_sha256": sha256_file(source_xml),
        "formula": spec["formula"],
        "log10_ifr_percent_intercept": intercept,
        "log10_ifr_percent_age_slope": slope,
        "reported_age_range_years": [min_age, max_age],
        "out_of_range_policy": "clip representative ages to the paper's reported 5-95 year range",
        "ifr_definition": "probability of death conditional on SARS-CoV-2 infection",
        "ifr_fraction_units": "deaths per infection",
        "ifr_percent_units": "percent of infections",
        "interpretation": "pre-vaccine meta-regression benchmark; not a contemporary forecast",
        "integer_age_row_count": len(integer_curve),
        "wpp_five_year_row_count": len(wpp_curve),
    }
    return integer_curve, wpp_curve, metadata


def _csv_payload(frame: pd.DataFrame) -> bytes:
    return frame.to_csv(index=False, lineterminator="\n", float_format="%.12g").encode("utf-8")


def write_outputs(integer_path: Path, wpp_path: Path, metadata_path: Path, integer_curve: pd.DataFrame, wpp_curve: pd.DataFrame, metadata: dict[str, Any], *, overwrite: bool) -> None:
    targets = [require_writable_repo_output(path) for path in (integer_path, wpp_path, metadata_path)]
    existing = [path for path in targets if path.exists()]
    if existing and not overwrite:
        raise FileExistsError(f"Refusing to overwrite IFR outputs: {existing}")
    integer_payload = _csv_payload(integer_curve)
    wpp_payload = _csv_payload(wpp_curve)
    metadata = dict(metadata)
    metadata["outputs"] = {
        "integer_age_curve": {"path": targets[0].relative_to(REPO_ROOT).as_posix(), "bytes": len(integer_payload), "sha256": hashlib.sha256(integer_payload).hexdigest()},
        "wpp_five_year_curve": {"path": targets[1].relative_to(REPO_ROOT).as_posix(), "bytes": len(wpp_payload), "sha256": hashlib.sha256(wpp_payload).hexdigest()},
    }
    payloads = [integer_payload, wpp_payload, (json.dumps(metadata, ensure_ascii=False, indent=2) + "\n").encode("utf-8")]
    staged: list[tuple[Path, Path]] = []
    try:
        for target, payload in zip(targets, payloads, strict=True):
            target.parent.mkdir(parents=True, exist_ok=True)
            stage = target.with_name(f".{target.name}.partial-{uuid4().hex}")
            stage.write_bytes(payload)
            staged.append((stage, target))
        for stage, target in staged:
            stage.replace(target)
    finally:
        for stage, _ in staged:
            stage.unlink(missing_ok=True)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", default="config/preprocessing/infection_fatality_rate.yaml")
    parser.add_argument("--overwrite", action="store_true")
    args = parser.parse_args(argv)
    config = load_config(resolve_path(args.config))
    outputs = config["outputs"]
    integer_curve, wpp_curve, metadata = build_ifr_curves(resolve_path(config["inputs"]["source_xml"]), config)
    write_outputs(
        resolve_path(outputs["integer_age_curve"]),
        resolve_path(outputs["wpp_five_year_curve"]),
        resolve_path(outputs["metadata"]),
        integer_curve,
        wpp_curve,
        metadata,
        overwrite=args.overwrite,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
