"""Validate country life-expectancy and YLL-weight preprocessing outputs."""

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
ANCHOR_AGES = [0, 1, *range(5, 85, 5), 85]
YLL_AGE_LABELS = [*[f"{start}-{start + 4}" for start in range(0, 85, 5)], "85+"]
MODEL_AGE_LABELS = [*[f"{start}-{start + 9}" for start in range(0, 70, 10)], "70+"]


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def require_writable_repo_output(value: str | Path) -> Path:
    path = Path(value).resolve()
    try:
        path.relative_to(REPO_ROOT)
    except ValueError as exc:
        raise ValueError(f"validation output must stay inside the repository: {path}") from exc
    if any(path == root or root in path.parents for root in READ_ONLY_REPO_DIRS):
        raise ValueError(f"validation output cannot be written under a read-only project directory: {path}")
    return path


def _validate_key_contract(frame: pd.DataFrame, age_column: str, expected_ages: list[object], country_count: int) -> None:
    if len(frame) != country_count * len(expected_ages):
        raise ValueError(f"Unexpected row count for {age_column}: {len(frame)}")
    if frame.duplicated(["region_code", age_column]).any():
        raise ValueError(f"Duplicate region/age keys in {age_column}")
    for _, country in frame.groupby("region_code"):
        if country[age_column].tolist() != expected_ages:
            raise ValueError(f"Unexpected age ordering in {age_column}")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--country-age-life-expectancy", required=True)
    parser.add_argument("--wpp-age-yll-weights", required=True)
    parser.add_argument("--model-age-yll-weights", required=True)
    parser.add_argument("--metadata", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args(argv)

    anchor_path = Path(args.country_age_life_expectancy).resolve()
    wpp_path = Path(args.wpp_age_yll_weights).resolve()
    model_path = Path(args.model_age_yll_weights).resolve()
    metadata_path = Path(args.metadata).resolve()
    anchors = pd.read_csv(anchor_path, dtype={"region_code": str, "life_table_country_code": str})
    wpp = pd.read_csv(wpp_path, dtype={"region_code": str, "age_group": str})
    model = pd.read_csv(model_path, dtype={"region_code": str, "age_group": str})
    metadata = json.loads(metadata_path.read_text(encoding="utf-8"))
    country_count = int(metadata["country_count"])
    if country_count != 150 or metadata.get("who_country_count") != 148 or metadata.get("taiwan_fallback_country_count") != 1 or metadata.get("hong_kong_fallback_country_count") != 1:
        raise ValueError("Expected 150 model regions covered by 148 WHO tables, Taiwan, and Hong Kong")

    anchors = anchors.sort_values(["region_code", "anchor_age_years"]).reset_index(drop=True)
    wpp["age_group"] = pd.Categorical(wpp["age_group"], YLL_AGE_LABELS, ordered=True)
    wpp = wpp.sort_values(["region_code", "age_group"]).reset_index(drop=True)
    wpp["age_group"] = wpp["age_group"].astype(object)
    model["age_group"] = pd.Categorical(model["age_group"], MODEL_AGE_LABELS, ordered=True)
    model = model.sort_values(["region_code", "age_group"]).reset_index(drop=True)
    model["age_group"] = model["age_group"].astype(object)
    _validate_key_contract(anchors, "anchor_age_years", ANCHOR_AGES, country_count)
    _validate_key_contract(wpp, "age_group", YLL_AGE_LABELS, country_count)
    _validate_key_contract(model, "age_group", MODEL_AGE_LABELS, country_count)

    for _, country in anchors.groupby("region_code"):
        values = country["remaining_life_expectancy_years"].to_numpy(dtype=float)
        ages = country["anchor_age_years"].to_numpy(dtype=float)
        if np.any(~np.isfinite(values)) or np.any(values <= 0.0) or np.any(np.diff(ages + values) < -1.0e-8):
            raise ValueError("Life-expectancy anchors must imply non-decreasing conditional expected age at death")
    for frame in (wpp, model):
        population = frame["population_count"].to_numpy(dtype=float)
        ifr = frame["ifr_fraction"].to_numpy(dtype=float)
        yll = frame["expected_yll_per_infection_years"].to_numpy(dtype=float)
        if np.any(~np.isfinite(population)) or np.any(population <= 0.0):
            raise ValueError("Population counts must be finite and positive")
        if np.any(~np.isfinite(ifr)) or np.any(ifr <= 0.0) or np.any(ifr >= 1.0):
            raise ValueError("IFR fractions must be finite probabilities")
        if np.any(~np.isfinite(yll)) or np.any(yll <= 0.0):
            raise ValueError("YLL per infection must be finite and positive")
    if not np.allclose(wpp["expected_yll_per_infection_years"], wpp["ifr_fraction"] * wpp["remaining_life_expectancy_years"], rtol=1.0e-9, atol=1.0e-12):
        raise ValueError("WPP-age YLL values do not equal IFR times remaining life expectancy")
    if not np.allclose(model["expected_yll_per_death_years"], model["expected_yll_per_infection_years"] / model["ifr_fraction"], rtol=1.0e-9, atol=1.0e-12):
        raise ValueError("Model-age YLL-per-death values are inconsistent")
    if not wpp.loc[wpp["age_group"].eq("85+"), "open_age_group"].astype(bool).all() or wpp.loc[~wpp["age_group"].eq("85+"), "open_age_group"].astype(bool).any():
        raise ValueError("Only the 85+ group may be marked as open")
    if anchors.loc[anchors["region_code"].eq("158"), "life_table_country_code"].unique().tolist() != ["TWN"]:
        raise ValueError("Taiwan did not use the configured official fallback")
    if anchors.loc[anchors["region_code"].eq("344"), "life_table_country_code"].unique().tolist() != ["HKG"]:
        raise ValueError("Hong Kong did not use the configured official fallback")

    input_paths = {anchor_path: "country_age_life_expectancy", wpp_path: "wpp_age_yll_weights", model_path: "model_age_yll_weights"}
    for path, key in input_paths.items():
        if metadata["outputs"][key]["sha256"] != sha256_file(path):
            raise ValueError(f"Output hash does not match metadata: {key}")
    receipt = {
        "status": "valid", "validated_at_utc": datetime.now(timezone.utc).isoformat(), "schema_version": metadata.get("schema_version"),
        "country_count": country_count, "who_country_count": metadata["who_country_count"], "taiwan_fallback_country_count": metadata["taiwan_fallback_country_count"], "hong_kong_fallback_country_count": metadata["hong_kong_fallback_country_count"],
        "country_age_life_expectancy_row_count": len(anchors), "wpp_age_yll_weight_row_count": len(wpp), "model_age_yll_weight_row_count": len(model),
        "remaining_life_expectancy_range_years": [float(anchors["remaining_life_expectancy_years"].min()), float(anchors["remaining_life_expectancy_years"].max())],
        "expected_yll_per_infection_range_years": [float(wpp["expected_yll_per_infection_years"].min()), float(wpp["expected_yll_per_infection_years"].max())],
        "open_age_group_policy": metadata["open_age_group_policy"],
    }
    output = require_writable_repo_output(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(receipt, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
