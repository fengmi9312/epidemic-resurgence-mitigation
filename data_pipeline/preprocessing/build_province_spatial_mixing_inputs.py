"""Build province-level spatial-mixing workbooks from Baidu and NBS raw assets."""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
from pathlib import Path
import sys
from typing import Any

import numpy as np
import pandas as pd
import yaml


REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from data_pipeline.preprocessing import direct_formula_core as core
from data_pipeline.preprocessing.build_spatial_mixing_inputs import derive_smoke, read_optional_sheet, write_spatial_mixing_workbook
from src.data_loaders import SpatialMixingInputs, load_spatial_mixing_inputs


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", required=True, help="Province preprocessing YAML configuration.")
    parser.add_argument("--profile", choices=("complete", "smoke", "all"), default="all")
    parser.add_argument("--overwrite", action="store_true")
    return parser.parse_args()


def load_config(path: Path) -> dict[str, Any]:
    with path.open("r", encoding="utf-8") as handle:
        document = yaml.safe_load(handle)
    config = document.get("province_preprocessing", document)
    for section in ("dataset", "inputs", "processing", "profiles", "outputs"):
        if section not in config:
            raise ValueError(f"Missing province preprocessing config section: {section}")
    if config["processing"].get("rank_data_type") != "provincerank":
        raise ValueError("Province preprocessing requires rank_data_type: provincerank")
    if config["processing"].get("effective_density_mode") != "uniform":
        raise ValueError("The current province baseline supports only uniform effective density")
    if float(config["processing"].get("effective_density_value", 0.0)) <= 0.0:
        raise ValueError("effective_density_value must be positive")
    return config


def resolve_path(value: str | Path) -> Path:
    path = Path(value)
    return path.resolve() if path.is_absolute() else (REPO_ROOT / path).resolve()


def _normalize_code(value: object) -> str:
    text = str(value).strip()
    if text.endswith(".0") and text[:-2].isdigit():
        text = text[:-2]
    return text.zfill(6) if text.isdigit() else text


def load_province_population_lookup(path: Path, manifest_df: pd.DataFrame) -> pd.DataFrame:
    required = {
        "province_code",
        "province_name_zh",
        "province_name_source",
        "admin_level",
        "reference_year",
        "resident_population_wan",
    }
    population = pd.read_csv(path, encoding="utf-8-sig", dtype=object)
    missing = sorted(required.difference(population.columns))
    if missing:
        raise ValueError(f"Province population CSV is missing columns: {missing}")

    population["province_code"] = population["province_code"].map(_normalize_code)
    population["province_name_zh"] = population["province_name_zh"].map(core.clean_text)
    population["resident_population_wan"] = pd.to_numeric(
        population["resident_population_wan"], errors="raise"
    )
    if population["province_code"].duplicated().any():
        raise ValueError("Province population codes must be unique")
    if (population["resident_population_wan"] <= 0.0).any():
        raise ValueError("Province populations must be positive")

    manifest = manifest_df[["unit_code", "unit_name", "unit_type", "unit_norm"]].copy()
    manifest["unit_code"] = manifest["unit_code"].map(_normalize_code)
    if set(population["province_code"]) != set(manifest["unit_code"]):
        missing_population = sorted(set(manifest["unit_code"]) - set(population["province_code"]))
        extra_population = sorted(set(population["province_code"]) - set(manifest["unit_code"]))
        raise ValueError(
            "Province population/manifest code mismatch: "
            f"missing={missing_population}, extra={extra_population}"
        )

    merged = manifest.merge(
        population,
        left_on="unit_code",
        right_on="province_code",
        how="inner",
        validate="one_to_one",
    )
    name_mismatch = merged["unit_name"].map(core.clean_text) != merged["province_name_zh"]
    if name_mismatch.any():
        pairs = merged.loc[name_mismatch, ["unit_code", "unit_name", "province_name_zh"]]
        raise ValueError(f"Province names do not align:\n{pairs.to_string(index=False)}")

    merged["city_name"] = merged["province_name_zh"]
    merged["city_norm"] = merged["city_name"].map(core.normalize_city_name)
    merged["population_persons"] = merged["resident_population_wan"] * 10000.0
    return merged.sort_values("unit_code").reset_index(drop=True)


def build_province_reference(population_df: pd.DataFrame) -> pd.DataFrame:
    provinces = population_df.rename(columns={"unit_code": "city_code"}).copy()
    provinces["city_name"] = provinces["province_name_zh"]
    provinces["city_norm"] = provinces["city_name"].map(core.normalize_city_name)
    provinces["lng"] = np.nan
    provinces["lat"] = np.nan
    total_population = float(provinces["population_persons"].sum())
    provinces["population_share"] = provinces["population_persons"] / total_population
    columns = [
        "city_code",
        "unit_type",
        "city_name",
        "city_norm",
        "province_name_source",
        "province_name_zh",
        "admin_level",
        "reference_year",
        "resident_population_wan",
        "population_persons",
        "population_share",
        "lng",
        "lat",
    ]
    return provinces[columns].sort_values("city_code").reset_index(drop=True)


def build_province_city_params(province_df: pd.DataFrame, effective_density_value: float) -> pd.DataFrame:
    out = province_df.copy()
    out["city_name_zh"] = out["city_name"]
    out["province_code"] = out["city_code"]
    out["population_counts"] = out["population_persons"].astype(float)
    out["populations"] = out["population_counts"] / out["population_counts"].sum()
    out["effective_density"] = float(effective_density_value)
    out["city_name_en"] = out["city_name_zh"].map(core.transliterate_name)
    out["province_name_en"] = out["city_name_en"]
    out["city_name_model"] = out["city_name_zh"].map(lambda name: f"{name} ({name})")
    out["effective_density_source"] = "uniform_theoretical_baseline"
    out["retained_residence_share"] = 1.0
    return out


def build_source_coverage(cities: pd.DataFrame) -> pd.DataFrame:
    return cities[["city_code", "city_name_zh"]].assign(
        spatial_unit_level="province_level_unit",
        has_mobility=True,
        has_population=True,
        has_coordinate=False,
        has_yearbook=False,
        has_population_yearbook=True,
        effective_density_source="uniform_theoretical_baseline",
    )


def build_complete(config: dict[str, Any]) -> dict[str, object]:
    inputs = config["inputs"]
    processing = config["processing"]
    mobility_dir = resolve_path(inputs["mobility_dir"])
    population_path = resolve_path(inputs["population_csv"])
    manifest_df = core.load_manifest_df(str(mobility_dir))
    if set(manifest_df["unit_type"]) != {"province_level_unit"}:
        raise ValueError("Province mobility manifest must contain only province_level_unit rows")
    scope_filter = core.build_scope_filter(manifest_df, "all")
    history_df, rank_df = core.load_all_mobility_data(
        str(mobility_dir),
        scope_filter,
        rank_data_type=processing["rank_data_type"],
    )
    in_index, out_index = core.build_indices(history_df)
    move_in_od = core.build_move_in_od(rank_df, in_index, scope_filter)
    move_out_od = core.build_move_out_od(rank_df, out_index, scope_filter)
    population_df = load_province_population_lookup(population_path, manifest_df)
    min_fij = float(processing["min_fij"])
    raw_detail = core.build_model_dataset(
        move_in_od,
        move_out_od,
        population_df,
        coordinate_df=None,
        include_self_flows=False,
        min_fij=min_fij,
    )
    observed_pairs = core.aggregate_pair_means(raw_detail)
    expected_pairs = len(population_df) * (len(population_df) - 1)
    if min_fij <= 0.0 and len(observed_pairs) != expected_pairs:
        raise ValueError(
            f"Expected {expected_pairs} directed province pairs, got {len(observed_pairs)}"
        )

    province_df = build_province_reference(population_df)
    complete_pairs, probability_checks = core.build_complete_direct_probability_df(
        province_df,
        observed_pairs,
        probability_scale_factor=float(processing["probability_scale_factor"]),
    )
    city_params = build_province_city_params(
        province_df,
        effective_density_value=float(processing["effective_density_value"]),
    )
    artifacts = core.build_residence_contact_artifacts(complete_pairs, city_params)
    cities = artifacts["city_params_df"].copy()
    cities["retained_residence_share"] = 1.0
    return {
        "cities": cities,
        "residence": artifacts["probability_matrix"],
        "contacts": artifacts["contacts_matrix"],
        "observed_pairs": observed_pairs,
        "probability_checks": probability_checks,
        "source_coverage": build_source_coverage(cities),
        "raw_row_count": len(raw_detail),
        "mobility_dir": str(mobility_dir),
        "population_path": str(population_path),
        "population_total_persons": float(cities["population_counts"].sum()),
        "observed_pair_count": int(len(observed_pairs)),
        "observed_pair_n_days_min": int(observed_pairs["n_days"].min()),
        "observed_pair_n_days_max": int(observed_pairs["n_days"].max()),
        "observed_pair_below_full_window": int(
            (observed_pairs["n_days"] < int(processing["expected_observation_days"])).sum()
        ),
    }


def base_metadata(config: dict[str, Any], profile: str, group_count: int) -> dict[str, object]:
    return {
        "dataset_name": config["dataset"]["name"],
        "schema_version": config["dataset"]["schema_version"],
        "dataset_version": config["dataset"]["version"],
        "profile": profile,
        "created_at_utc": datetime.now(timezone.utc).isoformat(),
        "spatial_unit_level": "province_level_unit",
        "group_count": int(group_count),
        "province_count": int(group_count),
        "city_count": int(group_count),
        "inputs": config["inputs"],
        "processing": config["processing"],
        "profile_config": config["profiles"][profile],
        "residence_orientation": "rows=activity/destination province; columns=residence/origin province",
        "effective_density_assumption": "uniform theoretical baseline; no province density data used",
    }


def main() -> int:
    args = parse_args()
    config = load_config(resolve_path(args.config))
    outputs = {key: resolve_path(value) for key, value in config["outputs"].items()}
    if args.profile in {"complete", "all"}:
        complete = build_complete(config)
        metadata = base_metadata(config, "complete", len(complete["cities"]))
        metadata.update(
            {
                "raw_date_specific_rows": int(complete["raw_row_count"]),
                "source_mobility_dir": complete["mobility_dir"],
                "source_population_csv": complete["population_path"],
                "population_total_persons": complete["population_total_persons"],
                "observed_pair_count": complete["observed_pair_count"],
                "observed_pair_n_days_min": complete["observed_pair_n_days_min"],
                "observed_pair_n_days_max": complete["observed_pair_n_days_max"],
                "observed_pair_below_full_window": complete["observed_pair_below_full_window"],
                "origin_offdiag_probability_sum_min": float(
                    complete["probability_checks"]["offdiag_probability_sum"].min()
                ),
                "origin_offdiag_probability_sum_max": float(
                    complete["probability_checks"]["offdiag_probability_sum"].max()
                ),
            }
        )
        write_spatial_mixing_workbook(
            workbook_path=outputs["complete_workbook"],
            metadata_path=outputs["complete_metadata"],
            cities=complete["cities"],
            residence=complete["residence"],
            contacts=complete["contacts"],
            observed_pairs=complete["observed_pairs"],
            probability_checks=complete["probability_checks"],
            metadata=metadata,
            overwrite=args.overwrite,
            source_coverage=complete["source_coverage"],
        )

    if args.profile in {"smoke", "all"}:
        complete_data: SpatialMixingInputs = load_spatial_mixing_inputs(outputs["complete_workbook"])
        smoke_count = int(config["profiles"]["smoke"]["city_count"])
        smoke = derive_smoke(complete_data, smoke_count)
        selected_codes = set(smoke["cities"]["city_code"].astype(str))
        observed = read_optional_sheet(outputs["complete_workbook"], "observed_pairs")
        if {"origin_code", "dest_code"}.issubset(observed.columns):
            observed = observed[
                observed["origin_code"].astype(str).str.zfill(6).isin(selected_codes)
                & observed["dest_code"].astype(str).str.zfill(6).isin(selected_codes)
            ]
        checks = pd.DataFrame(
            {
                "city_code": smoke["cities"]["city_code"],
                "offdiag_probability_sum": smoke["residence"].sum(axis=0)
                - np.diag(smoke["residence"]),
                "diagonal_probability": np.diag(smoke["residence"]),
                "total_probability": smoke["residence"].sum(axis=0),
            }
        )
        metadata = base_metadata(config, "smoke", smoke_count)
        metadata["source_complete_workbook"] = str(outputs["complete_workbook"])
        write_spatial_mixing_workbook(
            workbook_path=outputs["smoke_workbook"],
            metadata_path=outputs["smoke_metadata"],
            cities=smoke["cities"],
            residence=smoke["residence"],
            contacts=smoke["contacts"],
            observed_pairs=observed,
            probability_checks=checks,
            metadata=metadata,
            overwrite=args.overwrite,
            source_coverage=build_source_coverage(smoke["cities"]),
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
