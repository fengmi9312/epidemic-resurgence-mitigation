"""Validate processed Levin age-specific IFR curves and write a receipt."""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd


REPO_ROOT = Path(__file__).resolve().parents[2]
READ_ONLY_REPO_DIRS = tuple(REPO_ROOT / name for name in ("AnalysisData", "AnalysisDataTmp", "ExperimentalData", "ExperimentalDataTmp", "Figure"))


def require_writable_repo_output(value: str | Path) -> Path:
    path = Path(value).resolve()
    try:
        path.relative_to(REPO_ROOT)
    except ValueError as exc:
        raise ValueError(f"validation output must stay inside the repository: {path}") from exc
    if any(path == root or root in path.parents for root in READ_ONLY_REPO_DIRS):
        raise ValueError(f"validation output cannot be written under a read-only project directory: {path}")
    return path


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--integer-age-curve", required=True)
    parser.add_argument("--wpp-five-year-curve", required=True)
    parser.add_argument("--metadata", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args(argv)

    integer_path = Path(args.integer_age_curve).resolve()
    wpp_path = Path(args.wpp_five_year_curve).resolve()
    metadata_path = Path(args.metadata).resolve()
    integer_curve = pd.read_csv(integer_path)
    wpp_curve = pd.read_csv(wpp_path)
    metadata = json.loads(metadata_path.read_text(encoding="utf-8"))

    if integer_curve["age_years"].tolist() != list(range(5, 96)):
        raise ValueError("integer IFR curve must contain every age from 5 through 95")
    expected_labels = [f"{start}-{start + 4}" for start in range(0, 100, 5)] + ["100+"]
    if wpp_curve["age_group"].tolist() != expected_labels:
        raise ValueError("WPP IFR curve has an unexpected age-group contract")
    for frame in (integer_curve, wpp_curve):
        values = frame["ifr_fraction"].to_numpy(dtype=float)
        if np.any(~np.isfinite(values)) or np.any(values <= 0.0) or np.any(values >= 1.0):
            raise ValueError("IFR fractions must be finite probabilities")
        if np.any(np.diff(values) < 0.0):
            raise ValueError("IFR fractions must be monotonically increasing")
        if not np.allclose(frame["ifr_percent"].to_numpy(dtype=float), 100.0 * values, rtol=1e-10, atol=1e-12):
            raise ValueError("IFR percent/fraction columns are inconsistent")
    if metadata.get("source_doi") != "10.1007/s10654-020-00698-1" or metadata.get("source_pmcid") != "PMC7721859":
        raise ValueError("IFR metadata source identifiers are invalid")
    if metadata.get("reported_age_range_years") != [5.0, 95.0]:
        raise ValueError("IFR metadata age range is invalid")
    if metadata["outputs"]["integer_age_curve"]["sha256"] != sha256_file(integer_path):
        raise ValueError("integer IFR curve hash does not match metadata")
    if metadata["outputs"]["wpp_five_year_curve"]["sha256"] != sha256_file(wpp_path):
        raise ValueError("WPP IFR curve hash does not match metadata")

    receipt = {
        "status": "valid",
        "validated_at_utc": datetime.now(timezone.utc).isoformat(),
        "schema_version": metadata.get("schema_version"),
        "source_doi": metadata["source_doi"],
        "source_pmcid": metadata["source_pmcid"],
        "integer_age_row_count": len(integer_curve),
        "wpp_five_year_row_count": len(wpp_curve),
        "ifr_fraction_min": float(integer_curve["ifr_fraction"].min()),
        "ifr_fraction_max": float(integer_curve["ifr_fraction"].max()),
    }
    output = require_writable_repo_output(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(receipt, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
