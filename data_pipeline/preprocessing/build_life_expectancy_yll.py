"""Build country/age life-expectancy tables and auditable YLL weights."""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import re
import unicodedata
from typing import Any
from uuid import uuid4

import numpy as np
import pandas as pd
import pdfplumber
import yaml

from data_pipeline.acquisition.acquire_age_region_inputs import sha256_file


REPO_ROOT = Path(__file__).resolve().parents[2]
READ_ONLY_REPO_DIRS = tuple(REPO_ROOT / name for name in ("AnalysisData", "AnalysisDataTmp", "ExperimentalData", "ExperimentalDataTmp", "Figure"))
WHO_AGE_ANCHORS = {
    "AGEGROUP_YEARS00-01": 0,
    "AGEGROUP_YEARS01-04": 1,
    **{f"AGEGROUP_YEARS{start:02d}-{start + 4:02d}": start for start in range(5, 85, 5)},
    "AGEGROUP_YEARS85PLUS": 85,
}
WPP_AGE_LABELS = tuple([f"{start}-{start + 4}" for start in range(0, 100, 5)] + ["100+"])
YLL_AGE_LABELS = tuple([f"{start}-{start + 4}" for start in range(0, 85, 5)] + ["85+"])
YLL_REPRESENTATIVE_AGES = np.r_[np.arange(2.5, 85.0, 5.0), 85.0]
DEFAULT_MODEL_AGE_LABELS = tuple([f"{start}-{start + 9}" for start in range(0, 70, 10)] + ["70+"])
WHO_ALIASES_BY_M49 = {"528": "NLD", "792": "TUR", "826": "GBR"}
TAIWAN_M49 = "158"
HONG_KONG_M49 = "344"


def resolve_path(value: str | Path) -> Path:
    path = Path(value)
    return path.resolve() if path.is_absolute() else (REPO_ROOT / path).resolve()


def require_writable_repo_output(value: str | Path) -> Path:
    path = Path(value).resolve()
    try:
        path.relative_to(REPO_ROOT)
    except ValueError as exc:
        raise ValueError(f"life-expectancy output must stay inside the repository: {path}") from exc
    if any(path == root or root in path.parents for root in READ_ONLY_REPO_DIRS):
        raise ValueError(f"life-expectancy output cannot be written under a read-only project directory: {path}")
    return path


def display_path(path: Path) -> str:
    try:
        return path.resolve().relative_to(REPO_ROOT).as_posix()
    except ValueError:
        return str(path.resolve())


def load_config(path: Path) -> dict[str, Any]:
    return yaml.safe_load(path.read_text(encoding="utf-8"))["life_expectancy_preprocessing"]


def _odata_rows(path: Path) -> list[dict[str, Any]]:
    payload = json.loads(path.read_text(encoding="utf-8-sig"))
    rows = payload.get("value") if isinstance(payload, dict) else None
    if not isinstance(rows, list):
        raise ValueError(f"OData payload does not contain a value array: {path}")
    return rows


def _normalize_country_name(value: str) -> str:
    ascii_value = unicodedata.normalize("NFKD", value).encode("ascii", "ignore").decode("ascii")
    return re.sub(r"[^a-z0-9]+", "", ascii_value.lower())


def load_model_regions(catalogue_path: Path) -> pd.DataFrame:
    with np.load(catalogue_path, allow_pickle=False) as dataset:
        codes = np.asarray(dataset["region_codes"]).astype(str)
        names = np.asarray(dataset["region_names"]).astype(str)
    if len(codes) != len(names) or len(set(codes)) != len(codes):
        raise ValueError("age-region catalogue has invalid region alignment")
    return pd.DataFrame({"region_code": codes, "region_name": names}).sort_values("region_code").reset_index(drop=True)


def parse_taiwan_life_table(workbook_path: Path) -> dict[int, float]:
    frame = pd.read_excel(workbook_path, sheet_name=0, header=None)
    rows = frame.iloc[5:102, [0, 6]].copy()
    result: dict[int, float] = {}
    for raw_age, raw_value in rows.itertuples(index=False, name=None):
        if str(raw_age).strip() == "85+":
            age = 85
        elif isinstance(raw_age, (int, float)) and float(raw_age).is_integer():
            age = int(raw_age)
        else:
            continue
        value = float(raw_value)
        if not np.isfinite(value) or value <= 0.0:
            raise ValueError(f"Invalid Taiwan remaining life expectancy at age {age}")
        result[age] = value
    if sorted(result) != list(range(86)):
        raise ValueError("Taiwan total-population life table must contain ages 0-84 and 85+")
    values = np.array([result[age] for age in range(86)])
    if np.any(np.diff(np.arange(86) + values) < -1.0e-8):
        raise ValueError("Taiwan conditional expected age at death must be non-decreasing")
    return result


def _extract_hong_kong_sex_table(document: pdfplumber.PDF, sex: str) -> dict[int, dict[str, float]]:
    title = f"Hong Kong life table for {sex}, 2019"
    pages = [page for page in document.pages if title in (page.extract_text() or "")]
    if len(pages) < 2:
        raise ValueError(f"Expected Hong Kong 2019 {sex} life-table pages, found {len(pages)}")
    result: dict[int, dict[str, float]] = {}
    boundaries = (80.0, 150.0, 235.0, 320.0, 390.0, 480.0)
    for page in pages:
        page_words = page.extract_words()
        age_words = [word for word in page_words if float(word["x0"]) < boundaries[0] and re.fullmatch(r"\d{1,3}\+?", str(word["text"]))]
        for age_word in age_words:
            row_top = float(age_word["top"])
            words = [word for word in page_words if abs(float(word["top"]) - row_top) < 2.0]
            columns = [[] for _ in range(7)]
            for word in sorted(words, key=lambda item: float(item["x0"])):
                x = float(word["x0"])
                column = next((index for index, boundary in enumerate(boundaries) if x < boundary), 6)
                columns[column].append(str(word["text"]))
            values = ["".join(column) for column in columns]
            if not re.fullmatch(r"\d{1,3}\+?", values[0]) or not re.fullmatch(r"0?\.\d+|1\.0+", values[1]):
                continue
            age = int(values[0].rstrip("+"))
            if age > 100:
                continue
            try:
                survivors = float(values[2])
                total_person_years = float(values[5])
                printed_expectancy = float(re.match(r"\d+(?:\.\d+)?", values[6]).group())
            except (ValueError, AttributeError) as exc:
                raise ValueError(f"Could not parse Hong Kong {sex} life-table row at age {age}: {values}") from exc
            if age in result:
                raise ValueError(f"Duplicate Hong Kong {sex} life-table row at age {age}")
            calculated_expectancy = total_person_years / survivors
            if abs(calculated_expectancy - printed_expectancy) > 0.011:
                raise ValueError(f"Hong Kong {sex} life-table columns are inconsistent at age {age}")
            result[age] = {"survivors": survivors, "total_person_years": total_person_years}
    if not set(range(101)).issubset(result):
        missing = sorted(set(range(101)).difference(result))
        raise ValueError(f"Hong Kong {sex} life table is missing ages: {missing}")
    return result


def parse_hong_kong_life_tables(pdf_path: Path) -> dict[int, float]:
    with pdfplumber.open(pdf_path) as document:
        male = _extract_hong_kong_sex_table(document, "males")
        female = _extract_hong_kong_sex_table(document, "females")
    combined = {
        age: (male[age]["total_person_years"] + female[age]["total_person_years"]) / (male[age]["survivors"] + female[age]["survivors"])
        for age in range(101)
    }
    values = np.array([combined[age] for age in range(101)])
    if np.any(~np.isfinite(values)) or np.any(values <= 0.0) or np.any(np.diff(np.arange(101) + values) < -1.0e-8):
        raise ValueError("Combined Hong Kong life table is numerically invalid")
    return combined


def build_country_life_anchors(who_life_path: Path, who_country_path: Path, taiwan_path: Path, hong_kong_path: Path, model_regions: pd.DataFrame) -> pd.DataFrame:
    life_rows = _odata_rows(who_life_path)
    country_rows = _odata_rows(who_country_path)
    country_titles = {str(row["Code"]): str(row["Title"]).strip() for row in country_rows if row.get("Code") and row.get("Title")}
    normalized_to_code: dict[str, str] = {}
    for code, title in country_titles.items():
        key = _normalize_country_name(title)
        if key in normalized_to_code and normalized_to_code[key] != code:
            raise ValueError(f"WHO country titles are ambiguous after normalization: {title}")
        normalized_to_code[key] = code

    by_country: dict[str, dict[int, tuple[str, float]]] = {}
    for row in life_rows:
        age_code = str(row.get("Dim2"))
        if age_code not in WHO_AGE_ANCHORS:
            raise ValueError(f"Unexpected WHO age group: {age_code}")
        country_code = str(row.get("SpatialDim"))
        age = WHO_AGE_ANCHORS[age_code]
        value = float(row["NumericValue"])
        country = by_country.setdefault(country_code, {})
        if age in country:
            raise ValueError(f"Duplicate WHO life-table anchor for {country_code}, age {age}")
        country[age] = (age_code, value)

    taiwan = parse_taiwan_life_table(taiwan_path)
    hong_kong = parse_hong_kong_life_tables(hong_kong_path) if HONG_KONG_M49 in set(model_regions["region_code"].astype(str)) else None
    records: list[dict[str, Any]] = []
    unmatched: list[tuple[str, str]] = []
    for region in model_regions.itertuples(index=False):
        m49 = str(region.region_code).zfill(3)
        if m49 == TAIWAN_M49:
            source = "Taiwan Ministry of the Interior 2019 abridged life table"
            source_code = "TWN"
            anchors = {age: (age_code, taiwan[age]) for age_code, age in WHO_AGE_ANCHORS.items()}
        elif m49 == HONG_KONG_M49:
            source = "Hong Kong Census and Statistics Department 2019 sex-combined period life table"
            source_code = "HKG"
            anchors = {age: (age_code, hong_kong[age]) for age_code, age in WHO_AGE_ANCHORS.items()}
        else:
            source_code = WHO_ALIASES_BY_M49.get(m49, normalized_to_code.get(_normalize_country_name(str(region.region_name)), ""))
            if source_code not in by_country:
                unmatched.append((m49, str(region.region_name)))
                continue
            source = "WHO Global Health Observatory 2019 period life table"
            anchors = by_country[source_code]
        if sorted(anchors) != sorted(WHO_AGE_ANCHORS.values()):
            raise ValueError(f"Life table for {region.region_name} does not contain all 19 standard anchors")
        ordered_values = np.array([anchors[age][1] for age in sorted(anchors)])
        ordered_ages = np.array(sorted(anchors), dtype=float)
        if np.any(~np.isfinite(ordered_values)) or np.any(ordered_values <= 0.0) or np.any(np.diff(ordered_ages + ordered_values) < -1.0e-8):
            raise ValueError(f"Invalid remaining-life-expectancy curve for {region.region_name}")
        for age in sorted(anchors):
            source_age_group, value = anchors[age]
            records.append({
                "region_code": m49,
                "region_name": str(region.region_name),
                "life_table_source": source,
                "life_table_country_code": source_code,
                "source_age_group": source_age_group,
                "anchor_age_years": age,
                "remaining_life_expectancy_years": value,
            })
    if unmatched:
        raise ValueError(f"No life table could be matched for model regions: {unmatched}")
    result = pd.DataFrame.from_records(records)
    if len(result) != 19 * len(model_regions):
        raise ValueError("Unexpected country life-table row count")
    return result


def load_wpp_population(workbook_path: Path, reference_year: int, region_codes: set[str]) -> dict[str, np.ndarray]:
    frame = pd.read_excel(workbook_path, sheet_name="ESTIMATES", header=16, dtype=object)
    required = {"Variant", "Country code", "Type", "Reference date (as of 1 July)", *WPP_AGE_LABELS}
    missing = sorted(required.difference(frame.columns))
    if missing:
        raise ValueError(f"WPP workbook is missing columns: {missing}")
    selected = frame[
        frame["Variant"].astype(str).eq("Estimates")
        & frame["Type"].astype(str).eq("Country/Area")
        & pd.to_numeric(frame["Reference date (as of 1 July)"], errors="coerce").eq(reference_year)
    ]
    result: dict[str, np.ndarray] = {}
    for _, row in selected.iterrows():
        raw_code = str(row["Country code"]).strip()
        code = raw_code[:-2] if raw_code.endswith(".0") else raw_code
        code = code.zfill(3)
        if code not in region_codes:
            continue
        counts = pd.to_numeric(row[list(WPP_AGE_LABELS)], errors="coerce").to_numpy(dtype=float) * 1000.0
        if np.any(~np.isfinite(counts)) or np.any(counts < 0.0) or counts.sum() <= 0.0:
            raise ValueError(f"Invalid WPP population vector for region {code}")
        result[code] = counts
    missing_codes = sorted(region_codes.difference(result))
    if missing_codes:
        raise ValueError(f"WPP population is missing model region codes: {missing_codes}")
    return result


def _aggregate_source_age_inputs(population: np.ndarray, ifr: np.ndarray, anchor_ages: np.ndarray, life_expectancy: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    if population.shape != (21,) or ifr.shape != (21,):
        raise ValueError("WPP population and IFR vectors must each contain 21 age groups")
    block_population = np.r_[population[:17], population[17:].sum()]
    old_population = population[17:].sum()
    old_ifr = float(np.dot(population[17:], ifr[17:]) / old_population)
    block_ifr = np.r_[ifr[:17], old_ifr]
    block_life = np.r_[np.interp(YLL_REPRESENTATIVE_AGES[:-1], anchor_ages, life_expectancy), life_expectancy[anchor_ages == 85][0]]
    return block_population, block_ifr, block_life


def build_yll_weights(life_anchors: pd.DataFrame, population_by_code: dict[str, np.ndarray], ifr_frame: pd.DataFrame, model_age_labels: tuple[str, ...] = DEFAULT_MODEL_AGE_LABELS) -> tuple[pd.DataFrame, pd.DataFrame]:
    if ifr_frame["age_group"].astype(str).tolist() != list(WPP_AGE_LABELS):
        raise ValueError("IFR input does not follow the 21-group WPP age contract")
    ifr = ifr_frame["ifr_fraction"].to_numpy(dtype=float)
    if np.any(~np.isfinite(ifr)) or np.any(ifr <= 0.0) or np.any(ifr >= 1.0):
        raise ValueError("IFR fractions must be finite probabilities")
    if tuple(model_age_labels) != DEFAULT_MODEL_AGE_LABELS:
        raise ValueError(f"Expected model age labels {DEFAULT_MODEL_AGE_LABELS}, got {tuple(model_age_labels)}")

    block_records: list[dict[str, Any]] = []
    model_records: list[dict[str, Any]] = []
    for (region_code, region_name), country in life_anchors.groupby(["region_code", "region_name"], sort=True):
        country = country.sort_values("anchor_age_years")
        anchor_ages = country["anchor_age_years"].to_numpy(dtype=float)
        life = country["remaining_life_expectancy_years"].to_numpy(dtype=float)
        population, block_ifr, block_life = _aggregate_source_age_inputs(population_by_code[str(region_code)], ifr, anchor_ages, life)
        yll_per_infection = block_ifr * block_life
        source = country["life_table_source"].iloc[0]
        source_code = country["life_table_country_code"].iloc[0]
        for index, age_group in enumerate(YLL_AGE_LABELS):
            block_records.append({
                "region_code": str(region_code), "region_name": str(region_name), "life_table_source": source, "life_table_country_code": source_code,
                "age_group": age_group, "representative_age_years": YLL_REPRESENTATIVE_AGES[index], "population_count": population[index],
                "remaining_life_expectancy_years": block_life[index], "ifr_fraction": block_ifr[index], "expected_yll_per_infection_years": yll_per_infection[index],
                "open_age_group": age_group == "85+",
            })
        model_members = [np.array([2 * index, 2 * index + 1]) for index in range(7)] + [np.arange(14, 18)]
        for age_group, members in zip(model_age_labels, model_members, strict=True):
            total_population = population[members].sum()
            model_ifr = float(np.dot(population[members], block_ifr[members]) / total_population)
            model_yll = float(np.dot(population[members], yll_per_infection[members]) / total_population)
            model_records.append({
                "region_code": str(region_code), "region_name": str(region_name), "age_group": age_group, "population_count": total_population,
                "ifr_fraction": model_ifr, "expected_yll_per_infection_years": model_yll, "expected_yll_per_death_years": model_yll / model_ifr,
            })
    return pd.DataFrame.from_records(block_records), pd.DataFrame.from_records(model_records)


def build_dataset(config: dict[str, Any]) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, dict[str, Any]]:
    inputs = {name: resolve_path(value) for name, value in config["inputs"].items()}
    regions = load_model_regions(inputs["age_region_catalogue"])
    anchors = build_country_life_anchors(inputs["who_life_expectancy_json"], inputs["who_country_dimension_json"], inputs["taiwan_life_table_workbook"], inputs["hong_kong_life_tables_pdf"], regions)
    population = load_wpp_population(inputs["population_workbook"], int(config["processing"]["population_reference_year"]), set(regions["region_code"]))
    ifr_frame = pd.read_csv(inputs["wpp_five_year_ifr"], dtype={"age_group": str})
    wpp_weights, model_weights = build_yll_weights(anchors, population, ifr_frame, tuple(config["processing"]["model_age_labels"]))
    metadata = {
        "schema_version": str(config["dataset"]["schema_version"]), "dataset_name": str(config["dataset"]["name"]), "version": str(config["dataset"]["version"]),
        "created_at_utc": datetime.now(timezone.utc).isoformat(), "life_table_reference_year": int(config["processing"]["life_table_reference_year"]),
        "population_reference_year": int(config["processing"]["population_reference_year"]), "sex": str(config["processing"]["sex"]),
        "sources": {name: {"path": display_path(path), "sha256": sha256_file(path)} for name, path in inputs.items()},
        "country_count": len(regions), "who_country_count": int((~anchors["life_table_country_code"].isin(["TWN", "HKG"])).groupby(anchors["region_code"]).first().sum()), "taiwan_fallback_country_count": int(anchors["region_code"].eq(TAIWAN_M49).any()), "hong_kong_fallback_country_count": int(anchors["region_code"].eq(HONG_KONG_M49).any()),
        "hong_kong_sex_combination": "combine male and female life tables with equal radix using (T_x_male + T_x_female) / (l_x_male + l_x_female)",
        "life_expectancy_interpolation": "linear interpolation of published e_x anchors at five-year age-group midpoints",
        "open_age_group_policy": str(config["processing"]["open_age_group_policy"]),
        "yll_per_infection_formula": "IFR_fraction * remaining_life_expectancy_years",
        "model_group_aggregation": "population-weighted expected deaths and YLL per infection; YLL per death is their ratio",
        "row_counts": {"country_age_life_expectancy": len(anchors), "wpp_age_yll_weights": len(wpp_weights), "model_age_yll_weights": len(model_weights)},
    }
    return anchors, wpp_weights, model_weights, metadata


def _csv_payload(frame: pd.DataFrame) -> bytes:
    return frame.to_csv(index=False, lineterminator="\n", float_format="%.12g").encode("utf-8")


def write_outputs(paths: list[Path], frames: list[pd.DataFrame], metadata: dict[str, Any], overwrite: bool) -> None:
    targets = [require_writable_repo_output(path) for path in paths]
    existing = [path for path in targets if path.exists()]
    if existing and not overwrite:
        raise FileExistsError(f"Refusing to overwrite life-expectancy outputs: {existing}")
    frame_payloads = [_csv_payload(frame) for frame in frames]
    output_keys = ("country_age_life_expectancy", "wpp_age_yll_weights", "model_age_yll_weights")
    metadata = dict(metadata)
    metadata["outputs"] = {key: {"path": target.relative_to(REPO_ROOT).as_posix(), "bytes": len(payload), "sha256": hashlib.sha256(payload).hexdigest()} for key, target, payload in zip(output_keys, targets[:3], frame_payloads, strict=True)}
    payloads = [*frame_payloads, (json.dumps(metadata, ensure_ascii=False, indent=2) + "\n").encode("utf-8")]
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
    parser.add_argument("--config", default="config/preprocessing/life_expectancy.yaml")
    parser.add_argument("--overwrite", action="store_true")
    args = parser.parse_args(argv)
    config = load_config(resolve_path(args.config))
    anchors, wpp_weights, model_weights, metadata = build_dataset(config)
    outputs = config["outputs"]
    write_outputs(
        [resolve_path(outputs[name]) for name in ("country_age_life_expectancy", "wpp_age_yll_weights", "model_age_yll_weights", "metadata")],
        [anchors, wpp_weights, model_weights], metadata, args.overwrite,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
