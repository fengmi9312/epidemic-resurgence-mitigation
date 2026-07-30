"""Build complete and smoke spatial-mixing input workbooks from raw assets."""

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
from src.data_loaders import SpatialMixingInputs, load_spatial_mixing_inputs


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", required=True, help="Preprocessing YAML configuration.")
    parser.add_argument("--profile", choices=("complete", "smoke", "all"), default="all")
    parser.add_argument("--overwrite", action="store_true")
    return parser.parse_args()


def load_config(path: Path) -> dict[str, Any]:
    with path.open("r", encoding="utf-8") as handle:
        config = yaml.safe_load(handle)
    config = config.get("preprocessing", config)
    for section in ("dataset", "inputs", "processing", "profiles", "outputs"):
        if section not in config:
            raise ValueError(f"Missing preprocessing config section: {section}")
    return config


def resolve_path(value: str) -> Path:
    path = Path(value)
    return path.resolve() if path.is_absolute() else (REPO_ROOT / path).resolve()


def _matrix_frame(matrix: np.ndarray, city_codes: list[str]) -> pd.DataFrame:
    frame = pd.DataFrame(np.asarray(matrix, dtype=float), columns=city_codes)
    frame.insert(0, "city_code", city_codes)
    return frame


def _metadata_frame(metadata: dict[str, object]) -> pd.DataFrame:
    rows = []
    for key, value in metadata.items():
        if isinstance(value, (dict, list, tuple)):
            value = json.dumps(value, ensure_ascii=False, sort_keys=True)
        rows.append({"key": key, "value": value})
    return pd.DataFrame(rows)


def write_spatial_mixing_workbook(*, workbook_path: Path, metadata_path: Path, cities: pd.DataFrame, residence: np.ndarray, contacts: np.ndarray, observed_pairs: pd.DataFrame, probability_checks: pd.DataFrame, metadata: dict[str, object], overwrite: bool, source_coverage: pd.DataFrame | None = None) -> None:
    if workbook_path.exists() and not overwrite:
        raise FileExistsError(f"Refusing to overwrite existing workbook: {workbook_path}")
    workbook_path.parent.mkdir(parents=True, exist_ok=True)
    metadata_path.parent.mkdir(parents=True, exist_ok=True)
    cities = cities.reset_index(drop=True).copy()
    cities["city_index"] = np.arange(len(cities), dtype=int)
    cities["city_code"] = cities["city_code"].astype(str).str.zfill(6)
    city_codes = cities["city_code"].tolist()
    with pd.ExcelWriter(workbook_path, engine="openpyxl") as writer:
        _metadata_frame(metadata).to_excel(writer, sheet_name="metadata", index=False)
        cities.to_excel(writer, sheet_name="cities", index=False)
        _matrix_frame(residence, city_codes).to_excel(writer, sheet_name="residence", index=False)
        _matrix_frame(contacts, city_codes).to_excel(writer, sheet_name="contacts", index=False)
        observed_pairs.to_excel(writer, sheet_name="observed_pairs", index=False)
        probability_checks.to_excel(writer, sheet_name="probability_checks", index=False)
        coverage = source_coverage
        if coverage is None:
            coverage = cities[["city_code", "city_name_zh"]].assign(
                has_mobility=True,
                has_population=True,
                has_coordinate=True,
                has_yearbook=True,
            )
        coverage.to_excel(writer, sheet_name="source_coverage", index=False)
    metadata_path.write_text(json.dumps(metadata, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def build_complete(config: dict[str, Any]) -> dict[str, object]:
    inputs = config["inputs"]
    processing = config["processing"]
    mobility_dir = resolve_path(inputs["mobility_dir"])
    manifest_df = core.load_manifest_df(str(mobility_dir))
    scope_filter = core.build_scope_filter(manifest_df, processing["scope"])
    history_df, cityrank_df = core.load_all_mobility_data(str(mobility_dir), scope_filter)
    in_index, out_index = core.build_indices(history_df)
    move_in_od = core.build_move_in_od(cityrank_df, in_index, scope_filter)
    move_out_od = core.build_move_out_od(cityrank_df, out_index, scope_filter)
    population_df = core.load_population_lookup(str(resolve_path(inputs["population_csv"])), scope_filter.allowed_unit_norms)
    coordinate_df = core.load_coordinate_lookup(str(resolve_path(inputs["coordinate_csv"])), scope_filter.allowed_unit_norms)
    raw_detail = core.build_model_dataset(
        move_in_od, move_out_od, population_df, coordinate_df,
        include_self_flows=False, min_fij=float(processing["min_fij"]),
    )
    observed_pairs = core.aggregate_pair_means(raw_detail)
    city_df = core.build_city_reference(manifest_df, scope_filter, population_df, coordinate_df)
    complete_pairs, probability_checks = core.build_complete_direct_probability_df(
        city_df, observed_pairs,
        probability_scale_factor=float(processing["probability_scale_factor"]),
    )
    contact_city_info = core.build_contact_city_info(city_df, str(resolve_path(inputs["built_up_area_xls"])))
    city_params = core.build_residence_contact_city_params(contact_city_info)
    artifacts = core.build_residence_contact_artifacts(complete_pairs, city_params)
    cities = artifacts["city_params_df"].copy()
    cities["retained_residence_share"] = 1.0
    return {
        "cities": cities,
        "residence": artifacts["probability_matrix"],
        "contacts": artifacts["contacts_matrix"],
        "observed_pairs": observed_pairs,
        "probability_checks": probability_checks,
        "raw_row_count": len(raw_detail),
        "mobility_dir": str(mobility_dir),
    }


def derive_smoke(complete: SpatialMixingInputs, city_count: int) -> dict[str, object]:
    if city_count < 1 or city_count > complete.n_groups:
        raise ValueError(f"smoke city_count must be in [1, {complete.n_groups}]")
    cities = complete.cities.copy()
    ranking = cities.assign(_code=cities["city_code"].astype(str)).sort_values(
        ["population_counts", "_code"], ascending=[False, True], kind="stable"
    )
    selected = ranking.index[:city_count].to_numpy(dtype=int)
    residence = complete.residence[np.ix_(selected, selected)].copy()
    retained = residence.sum(axis=0)
    for column, share in enumerate(retained):
        if share <= 0.0:
            residence[:, column] = 0.0
            residence[column, column] = 1.0
        else:
            residence[:, column] /= share
    cities = cities.iloc[selected].reset_index(drop=True).drop(columns=["_code"], errors="ignore")
    population_counts = complete.population_counts[selected]
    populations = population_counts / population_counts.sum()
    effective_density = complete.effective_density[selected]
    present = residence @ populations
    contacts = residence.T @ ((effective_density / present)[:, None] * residence)
    cities["population_counts"] = population_counts
    cities["populations"] = populations
    cities["effective_density"] = effective_density
    cities["retained_residence_share"] = retained
    cities["effective_present_population_share"] = present
    cities["effective_present_population_counts"] = present * population_counts.sum()
    return {"cities": cities, "residence": residence, "contacts": contacts}


def base_metadata(config: dict[str, Any], profile: str, city_count: int) -> dict[str, object]:
    return {
        "dataset_name": config["dataset"]["name"],
        "schema_version": config["dataset"]["schema_version"],
        "dataset_version": config["dataset"]["version"],
        "profile": profile,
        "created_at_utc": datetime.now(timezone.utc).isoformat(),
        "city_count": int(city_count),
        "inputs": config["inputs"],
        "processing": config["processing"],
        "profile_config": config["profiles"][profile],
    }


def read_optional_sheet(path: Path, sheet_name: str) -> pd.DataFrame:
    try:
        return pd.read_excel(path, sheet_name=sheet_name)
    except ValueError:
        return pd.DataFrame()


def main() -> int:
    args = parse_args()
    config = load_config(resolve_path(args.config))
    outputs = {key: resolve_path(value) for key, value in config["outputs"].items()}
    complete_payload: dict[str, object] | None = None
    if args.profile in {"complete", "all"}:
        complete_payload = build_complete(config)
        metadata = base_metadata(config, "complete", len(complete_payload["cities"]))
        metadata["raw_date_specific_rows"] = int(complete_payload["raw_row_count"])
        metadata["source_mobility_dir"] = complete_payload["mobility_dir"]
        write_spatial_mixing_workbook(
            workbook_path=outputs["complete_workbook"], metadata_path=outputs["complete_metadata"],
            cities=complete_payload["cities"], residence=complete_payload["residence"],
            contacts=complete_payload["contacts"], observed_pairs=complete_payload["observed_pairs"],
            probability_checks=complete_payload["probability_checks"], metadata=metadata,
            overwrite=args.overwrite,
        )
    if args.profile in {"smoke", "all"}:
        complete = load_spatial_mixing_inputs(outputs["complete_workbook"])
        smoke_count = int(config["profiles"]["smoke"]["city_count"])
        smoke = derive_smoke(complete, smoke_count)
        selected_codes = set(smoke["cities"]["city_code"].astype(str))
        observed = read_optional_sheet(outputs["complete_workbook"], "observed_pairs")
        if {"origin_code", "dest_code"}.issubset(observed.columns):
            observed = observed[
                observed["origin_code"].astype(str).str.zfill(6).isin(selected_codes)
                & observed["dest_code"].astype(str).str.zfill(6).isin(selected_codes)
            ]
        checks = pd.DataFrame({
            "city_code": smoke["cities"]["city_code"],
            "offdiag_probability_sum": smoke["residence"].sum(axis=0) - np.diag(smoke["residence"]),
            "diagonal_probability": np.diag(smoke["residence"]),
            "total_probability": smoke["residence"].sum(axis=0),
        })
        metadata = base_metadata(config, "smoke", smoke_count)
        metadata["source_complete_workbook"] = str(outputs["complete_workbook"])
        write_spatial_mixing_workbook(
            workbook_path=outputs["smoke_workbook"], metadata_path=outputs["smoke_metadata"],
            cities=smoke["cities"], residence=smoke["residence"], contacts=smoke["contacts"],
            observed_pairs=observed, probability_checks=checks, metadata=metadata,
            overwrite=args.overwrite,
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
