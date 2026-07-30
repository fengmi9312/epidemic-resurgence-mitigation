"""Build model-ready Prem/WPP age-by-contact-setting mixing datasets."""

from __future__ import annotations

import argparse
from dataclasses import dataclass
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import sys
from typing import Any

import numpy as np
import pandas as pd
import yaml


REPO_ROOT = Path(__file__).resolve().parents[2]
READ_ONLY_REPO_DIRS = tuple(REPO_ROOT / name for name in ("AnalysisData", "AnalysisDataTmp", "ExperimentalData", "ExperimentalDataTmp", "Figure"))
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from src.data_loaders import EXPECTED_SETTING_NAMES, load_age_region_mixing_dataset


PREM_AGE_LABELS = tuple([f"{start}-{start + 4}" for start in range(0, 75, 5)] + ["75+"])
AGE_LABELS = tuple([f"{start}-{start + 9}" for start in range(0, 70, 10)] + ["70+"])
AGE_GROUP_INDEX = np.repeat(np.arange(len(AGE_LABELS)), 2)
SOURCE_AGE_COLUMNS = tuple([f"{start}-{start + 4}" for start in range(0, 100, 5)] + ["100+"])
CONTACT_VARIANTS = ("published", "reciprocal")
CONTACT_FILE_STEMS = {
    "all": "MUestimates_all_locations",
    "home": "MUestimates_home",
    "school": "MUestimates_school",
    "work": "MUestimates_work",
    "other": "MUestimates_other_locations",
}
CONTACT_TO_WPP_ALIASES = {
    "Bolivia (Plurinational State of": "Bolivia (Plurinational State of)",
    "Czech Republic": "Czechia",
    "Hong Kong SAR, China": "China, Hong Kong SAR",
    "Lao People's Democratic Republi": "Lao People's Democratic Republic",
    "Taiwan": "China, Taiwan Province of China",
    "TFYR of Macedonia": "North Macedonia",
    "United Kingdom of Great Britain": "United Kingdom",
    "Venezuela (Bolivarian Republic": "Venezuela (Bolivarian Republic of)",
}


@dataclass(frozen=True)
class RawContactRegion:
    source_region_name: str
    source_part: int
    source_layout: str
    contact_rates_by_setting: np.ndarray
    all_locations_max_abs_error: float


@dataclass(frozen=True)
class PopulationRegion:
    region_code: str
    region_name: str
    population_counts: np.ndarray


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", required=True, help="Age-region preprocessing YAML configuration.")
    parser.add_argument("--profile", choices=("complete", "smoke", "all"), default="all")
    parser.add_argument("--overwrite", action="store_true")
    return parser.parse_args()


def resolve_path(value: str | Path) -> Path:
    path = Path(value)
    return path.resolve() if path.is_absolute() else (REPO_ROOT / path).resolve()


def require_writable_repo_output(value: str | Path) -> Path:
    """Resolve an output path and enforce this repository's write boundary."""
    path = resolve_path(value)
    try:
        path.relative_to(REPO_ROOT)
    except ValueError as error:
        raise ValueError(f"age-region outputs must stay inside the repository: {path}") from error
    if any(path == root or root in path.parents for root in READ_ONLY_REPO_DIRS):
        raise ValueError(f"age-region outputs cannot be written under a read-only project directory: {path}")
    return path


def repository_display_path(path: Path) -> str:
    """Return a portable repository-relative path when possible."""
    try:
        return path.resolve().relative_to(REPO_ROOT).as_posix()
    except ValueError:
        return str(path.resolve())


def sha256_file(path: Path) -> str:
    """Return a streaming SHA-256 digest for one provenance input."""
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def load_config(path: Path) -> dict[str, Any]:
    with path.open("r", encoding="utf-8") as handle:
        document = yaml.safe_load(handle)
    config = document.get("age_region_preprocessing", document)
    for section in ("dataset", "inputs", "processing", "profiles", "outputs"):
        if section not in config:
            raise ValueError(f"Missing age-region preprocessing config section: {section}")
    if str(config["dataset"].get("schema_version")) != "3.0" or str(config["dataset"].get("version")) != "v3":
        raise ValueError("the eight-age-group processed contract requires schema_version 3.0 and version v3")
    if tuple(config["processing"].get("setting_order", ())) != EXPECTED_SETTING_NAMES:
        raise ValueError(f"setting_order must equal {EXPECTED_SETTING_NAMES}")
    if int(config["processing"].get("population_reference_year", -1)) != 2015:
        raise ValueError("this dataset version requires population_reference_year: 2015")
    if tuple(config["processing"].get("contact_variants", ())) != CONTACT_VARIANTS:
        raise ValueError(f"contact_variants must equal {CONTACT_VARIANTS}")
    if config["processing"].get("default_contact_variant") != "reciprocal":
        raise ValueError("default_contact_variant must be reciprocal")
    if tuple(config["processing"].get("output_age_labels", ())) != AGE_LABELS:
        raise ValueError(f"output_age_labels must equal {AGE_LABELS}")
    for name in ("reciprocity_rtol", "reciprocity_atol"):
        value = float(config["processing"].get(name, -1.0))
        if not np.isfinite(value) or value < 0.0:
            raise ValueError(f"{name} must be finite and non-negative")
    for profile in ("complete", "smoke"):
        npz = require_writable_repo_output(config["outputs"][f"{profile}_npz"])
        metadata = require_writable_repo_output(config["outputs"][f"{profile}_metadata"])
        if metadata != npz.with_suffix(".metadata.json"):
            raise ValueError(f"{profile}_metadata must equal the NPZ path with suffix .metadata.json")
    for name, value in config["outputs"].items():
        require_writable_repo_output(value)
    return config


def parse_contact_frame(frame: pd.DataFrame, *, source: str) -> tuple[np.ndarray, str]:
    """Parse either a 16x16 numeric sheet or a sheet with an X1..X16 header."""
    cleaned = frame.dropna(axis=0, how="all").dropna(axis=1, how="all")
    expected_header = [f"X{index}" for index in range(1, 17)]
    if cleaned.shape == (17, 16) and cleaned.iloc[0].astype(str).tolist() == expected_header:
        values = cleaned.iloc[1:].copy()
        layout = "x_header_row"
    elif cleaned.shape == (16, 16):
        values = cleaned.copy()
        layout = "numeric_only"
    else:
        raise ValueError(f"Unexpected contact sheet layout in {source}: shape={cleaned.shape}")
    try:
        matrix = values.apply(pd.to_numeric, errors="raise").to_numpy(dtype=float)
    except (TypeError, ValueError) as error:
        raise ValueError(f"Contact sheet contains non-numeric values in {source}") from error
    if not np.all(np.isfinite(matrix)) or np.any(matrix < 0.0):
        raise ValueError(f"Contact sheet must contain finite non-negative values in {source}")
    return matrix, layout


def _contact_workbook_path(contact_dir: Path, kind: str, part: int) -> Path:
    return contact_dir / f"{CONTACT_FILE_STEMS[kind]}_{part}.xlsx"


def load_contact_catalog(contact_dir: Path, *, consistency_atol: float) -> list[RawContactRegion]:
    """Load all 152 Prem regions while validating the five workbook families."""
    workbooks: dict[tuple[str, int], pd.ExcelFile] = {}
    try:
        for kind in CONTACT_FILE_STEMS:
            for part in (1, 2):
                path = _contact_workbook_path(contact_dir, kind, part)
                if not path.is_file():
                    raise FileNotFoundError(f"Prem contact workbook not found: {path}")
                workbooks[(kind, part)] = pd.ExcelFile(path)

        records: list[RawContactRegion] = []
        seen_names: set[str] = set()
        for part in (1, 2):
            reference_names = workbooks[("all", part)].sheet_names
            for kind in CONTACT_FILE_STEMS:
                if workbooks[(kind, part)].sheet_names != reference_names:
                    raise ValueError(f"Prem {kind} part {part} country sheets do not match all_locations")
            for source_region_name in reference_names:
                if source_region_name in seen_names:
                    raise ValueError(f"Duplicate Prem region sheet: {source_region_name!r}")
                seen_names.add(source_region_name)
                matrices: dict[str, np.ndarray] = {}
                layouts: set[str] = set()
                for kind, workbook_stem in CONTACT_FILE_STEMS.items():
                    frame = pd.read_excel(workbooks[(kind, part)], sheet_name=source_region_name, header=None)
                    source = f"{workbook_stem}_{part}.xlsx[{source_region_name}]"
                    matrix, layout = parse_contact_frame(frame, source=source)
                    matrices[kind] = matrix
                    layouts.add(layout)
                if len(layouts) != 1:
                    raise ValueError(f"Prem sheet layouts disagree across settings for {source_region_name!r}")
                rates = np.stack([matrices[name] for name in EXPECTED_SETTING_NAMES], axis=0)
                max_abs_error = float(np.max(np.abs(matrices["all"] - rates.sum(axis=0))))
                if max_abs_error > consistency_atol:
                    raise ValueError(
                        f"Prem all_locations differs from the four-setting sum for {source_region_name!r}: "
                        f"max_abs_error={max_abs_error}"
                    )
                records.append(
                    RawContactRegion(
                        source_region_name=source_region_name,
                        source_part=part,
                        source_layout=next(iter(layouts)),
                        contact_rates_by_setting=rates,
                        all_locations_max_abs_error=max_abs_error,
                    )
                )
    finally:
        for workbook in workbooks.values():
            workbook.close()
    return records


def aggregate_population_age_groups(source_counts_thousands: np.ndarray) -> np.ndarray:
    """Aggregate WPP's 21 groups to Prem's 16 groups and convert to persons."""
    values = np.asarray(source_counts_thousands, dtype=float)
    if values.shape != (21,):
        raise ValueError("WPP population row must contain 21 five-year age groups")
    if not np.all(np.isfinite(values)) or np.any(values < 0.0):
        raise ValueError("WPP population values must be finite and non-negative")
    aggregated = np.concatenate([values[:15], np.asarray([values[15:].sum()])]) * 1000.0
    if np.any(aggregated <= 0.0):
        raise ValueError("aggregated WPP population groups must be positive")
    return aggregated


def aggregate_prem_age_groups(contact_rates_by_setting: np.ndarray, population_counts: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Aggregate 16 Prem five-year groups into eight population-weighted groups.

    For source groups ``i, j`` and output groups ``A, B``, directed contact
    flows are aggregated first and then converted back to per-person rates:

    ``N_A = sum_(i in A) N_i`` and
    ``C_AB = sum_(i in A, j in B) N_i C_ij / N_A``.

    This preserves the total directed contact flow separately for every
    setting. Adjacent source groups are paired, so the last output group is
    ``70+`` because the source's final two groups are ``70-74`` and ``75+``.
    """
    rates = np.asarray(contact_rates_by_setting, dtype=float)
    counts = np.asarray(population_counts, dtype=float)
    expected_shape = (len(EXPECTED_SETTING_NAMES), len(PREM_AGE_LABELS), len(PREM_AGE_LABELS))
    if rates.shape != expected_shape:
        raise ValueError(f"contact_rates_by_setting must have shape {expected_shape}")
    if counts.shape != (len(PREM_AGE_LABELS),):
        raise ValueError(f"population_counts must have shape ({len(PREM_AGE_LABELS)},)")
    if not np.all(np.isfinite(rates)) or np.any(rates < 0.0):
        raise ValueError("contact rates must contain finite non-negative values")
    if not np.all(np.isfinite(counts)) or np.any(counts <= 0.0):
        raise ValueError("population counts must contain finite positive values")

    membership = np.zeros((len(PREM_AGE_LABELS), len(AGE_LABELS)), dtype=float)
    membership[np.arange(len(PREM_AGE_LABELS)), AGE_GROUP_INDEX] = 1.0
    aggregated_counts = membership.T @ counts
    directed_flows = counts[None, :, None] * rates
    aggregated_flows = np.einsum("ia,sij,jb->sab", membership, directed_flows, membership, optimize=True)
    aggregated_rates = aggregated_flows / aggregated_counts[None, :, None]

    if not np.allclose(aggregated_flows.sum(axis=(1, 2)), directed_flows.sum(axis=(1, 2)), rtol=1.0e-12, atol=1.0e-8):
        raise ValueError("age aggregation must preserve total directed contact flow in every setting")
    return aggregated_rates, aggregated_counts


def balance_contact_rates_by_population(contact_rates_by_setting: np.ndarray, population_counts: np.ndarray, *, reciprocity_rtol: float = 1.0e-12, reciprocity_atol: float = 1.0e-8) -> np.ndarray:
    """Return setting-specific rates satisfying population-weighted reciprocity.

    Rows identify participant age ``i`` and columns identify contacted-person age
    ``j``.  For every setting, directed contact flows are ``F_ij = N_i C_ij``;
    the balanced flow is ``0.5 * (F + F.T)`` and is converted back to per-person
    rates by dividing row ``i`` by ``N_i``.  The published input is never
    modified.
    """
    rates = np.asarray(contact_rates_by_setting, dtype=float)
    counts = np.asarray(population_counts, dtype=float)
    if rates.ndim != 3 or rates.shape[1] != rates.shape[2]:
        raise ValueError("contact_rates_by_setting must have shape (n_settings, n_ages, n_ages)")
    if counts.shape != (rates.shape[1],):
        raise ValueError("population_counts must have shape (n_ages,)")
    if not np.all(np.isfinite(rates)) or np.any(rates < 0.0):
        raise ValueError("contact rates must contain finite non-negative values")
    if not np.all(np.isfinite(counts)) or np.any(counts <= 0.0):
        raise ValueError("population counts must contain finite positive values")
    if not np.isfinite(reciprocity_rtol) or reciprocity_rtol < 0.0:
        raise ValueError("reciprocity_rtol must be finite and non-negative")
    if not np.isfinite(reciprocity_atol) or reciprocity_atol < 0.0:
        raise ValueError("reciprocity_atol must be finite and non-negative")

    directed_flows = counts[None, :, None] * rates
    reciprocal_flows = 0.5 * (directed_flows + directed_flows.transpose(0, 2, 1))
    reciprocal_rates = reciprocal_flows / counts[None, :, None]
    reconstructed_flows = counts[None, :, None] * reciprocal_rates
    if not np.all(np.isfinite(reciprocal_rates)) or np.any(reciprocal_rates < 0.0):
        raise ValueError("population-weighted reciprocity produced invalid contact rates")
    if not np.allclose(
        reconstructed_flows,
        reconstructed_flows.transpose(0, 2, 1),
        rtol=reciprocity_rtol,
        atol=reciprocity_atol,
    ):
        raise ValueError("population-weighted reciprocal contact flows failed the configured tolerance")
    if not np.allclose(
        np.diagonal(reciprocal_rates, axis1=1, axis2=2),
        np.diagonal(rates, axis1=1, axis2=2),
        rtol=reciprocity_rtol,
        atol=reciprocity_atol,
    ):
        raise ValueError("population-weighted reciprocity must preserve within-age contact rates")
    if not np.allclose(
        reconstructed_flows.sum(axis=(1, 2)),
        directed_flows.sum(axis=(1, 2)),
        rtol=reciprocity_rtol,
        atol=reciprocity_atol,
    ):
        raise ValueError("population-weighted reciprocity must preserve total contact flow in every setting")
    return reciprocal_rates


def summarize_contact_reciprocity(contact_rates_by_setting: np.ndarray, population_counts: np.ndarray) -> dict[str, Any]:
    """Summarize pairwise flow imbalance across regions and settings."""
    rates = np.asarray(contact_rates_by_setting, dtype=float)
    counts = np.asarray(population_counts, dtype=float)
    if rates.ndim != 4 or rates.shape[1] != len(EXPECTED_SETTING_NAMES) or rates.shape[2] != rates.shape[3]:
        raise ValueError("contact rates must have shape (n_regions, n_settings, n_ages, n_ages)")
    if counts.shape != (rates.shape[0], rates.shape[2]):
        raise ValueError("population counts do not match the contact-rate catalogue")

    flows = counts[:, None, :, None] * rates
    reverse_flows = flows.transpose(0, 1, 3, 2)
    absolute_imbalance = np.abs(flows - reverse_flows)
    combined_flow = flows + reverse_flows
    upper_triangle = np.triu(np.ones((rates.shape[2], rates.shape[3]), dtype=bool), k=1)
    positive_pairs = upper_triangle[None, None, :, :] & (combined_flow > 0.0)
    normalized = np.divide(
        absolute_imbalance,
        combined_flow,
        out=np.zeros_like(absolute_imbalance),
        where=combined_flow > 0.0,
    )
    values = normalized[positive_pairs]
    per_setting: dict[str, dict[str, float | int]] = {}
    for setting_index, setting_name in enumerate(EXPECTED_SETTING_NAMES):
        setting_mask = positive_pairs[:, setting_index]
        setting_values = normalized[:, setting_index][setting_mask]
        per_setting[setting_name] = _summarize_imbalance_values(setting_values)
    summary = _summarize_imbalance_values(values)
    summary["max_absolute_flow_imbalance"] = float(np.max(absolute_imbalance))
    summary["by_setting"] = per_setting
    return summary


def summarize_contact_variant_change(published_rates: np.ndarray, reciprocal_rates: np.ndarray, population_counts: np.ndarray) -> dict[str, Any]:
    """Summarize how much the model-consistent derived variant changes rates."""
    published = np.asarray(published_rates, dtype=float)
    reciprocal = np.asarray(reciprocal_rates, dtype=float)
    counts = np.asarray(population_counts, dtype=float)
    if published.shape != reciprocal.shape or published.ndim != 4:
        raise ValueError("published and reciprocal contact catalogues must have the same four-dimensional shape")
    if counts.shape != (published.shape[0], published.shape[2]):
        raise ValueError("population counts do not match the contact catalogues")

    difference = reciprocal - published
    published_norm = float(np.linalg.norm(published.ravel()))
    relative_frobenius_change = float(np.linalg.norm(difference.ravel()) / published_norm) if published_norm > 0.0 else 0.0
    published_flows = counts[:, None, :, None] * published
    reciprocal_flows = counts[:, None, :, None] * reciprocal
    published_volumes = published_flows.sum(axis=(2, 3))
    volume_relative_error = np.divide(
        np.abs(reciprocal_flows.sum(axis=(2, 3)) - published_volumes),
        published_volumes,
        out=np.zeros_like(published_volumes),
        where=published_volumes > 0.0,
    )
    published_diagonal = np.diagonal(published, axis1=2, axis2=3)
    reciprocal_diagonal = np.diagonal(reciprocal, axis1=2, axis2=3)
    return {
        "relative_frobenius_change": relative_frobenius_change,
        "max_absolute_rate_change": float(np.max(np.abs(difference))),
        "max_absolute_diagonal_rate_change": float(np.max(np.abs(reciprocal_diagonal - published_diagonal))),
        "max_relative_population_weighted_contact_volume_change": float(np.max(volume_relative_error)),
        "invariants": [
            "within-age diagonal rates are preserved",
            "total population-weighted contact flow is preserved separately for every region and setting",
        ],
    }


def _summarize_imbalance_values(values: np.ndarray) -> dict[str, float | int]:
    if values.size == 0:
        return {
            "positive_unordered_pair_count": 0,
            "median_normalized_pair_imbalance": 0.0,
            "p90_normalized_pair_imbalance": 0.0,
            "max_normalized_pair_imbalance": 0.0,
        }
    return {
        "positive_unordered_pair_count": int(values.size),
        "median_normalized_pair_imbalance": float(np.median(values)),
        "p90_normalized_pair_imbalance": float(np.quantile(values, 0.9)),
        "max_normalized_pair_imbalance": float(np.max(values)),
    }


def load_population_catalog(workbook_path: Path, *, reference_year: int) -> dict[str, PopulationRegion]:
    """Load one WPP estimates year, keyed by canonical country/area name."""
    frame = pd.read_excel(workbook_path, sheet_name="ESTIMATES", header=16, dtype=object)
    required = {"Variant", "Region, subregion, country or area *", "Country code", "Type", "Reference date (as of 1 July)", *SOURCE_AGE_COLUMNS}
    missing = sorted(required.difference(frame.columns))
    if missing:
        raise ValueError(f"WPP workbook is missing columns: {missing}")
    selected = frame[
        frame["Variant"].astype(str).eq("Estimates")
        & frame["Type"].astype(str).eq("Country/Area")
        & pd.to_numeric(frame["Reference date (as of 1 July)"], errors="coerce").eq(reference_year)
    ].copy()
    if selected.empty:
        raise ValueError(f"WPP workbook contains no Country/Area estimates for {reference_year}")
    name_column = "Region, subregion, country or area *"
    if selected[name_column].duplicated().any():
        raise ValueError(f"WPP country names are not unique for {reference_year}")

    result: dict[str, PopulationRegion] = {}
    for row in selected.itertuples(index=False, name=None):
        values = dict(zip(frame.columns, row, strict=True))
        region_name = str(values[name_column]).strip()
        code_text = str(values["Country code"]).strip()
        if code_text.endswith(".0") and code_text[:-2].isdigit():
            code_text = code_text[:-2]
        if not code_text.isdigit():
            raise ValueError(f"Invalid WPP country code for {region_name!r}: {values['Country code']!r}")
        source_counts = pd.to_numeric(pd.Series([values[name] for name in SOURCE_AGE_COLUMNS]), errors="coerce").to_numpy(dtype=float)
        result[region_name] = PopulationRegion(
            region_code=code_text.zfill(3),
            region_name=region_name,
            population_counts=aggregate_population_age_groups(source_counts),
        )
    return result


def resolve_population_region_name(source_region_name: str) -> tuple[str, str]:
    """Resolve known Prem/WPP naming differences without fuzzy matching."""
    stripped = source_region_name.strip()
    if stripped in CONTACT_TO_WPP_ALIASES:
        return CONTACT_TO_WPP_ALIASES[stripped], "explicit_alias"
    if stripped != source_region_name:
        return stripped, "trimmed_exact"
    return stripped, "exact"


def align_contact_and_population(contact_regions: list[RawContactRegion], population_by_name: dict[str, PopulationRegion]) -> tuple[dict[str, np.ndarray], list[dict[str, Any]], list[dict[str, Any]]]:
    """Align Prem regions to WPP records and retain auditable exclusions."""
    aligned: list[tuple[RawContactRegion, PopulationRegion]] = []
    coverage: list[dict[str, Any]] = []
    exclusions: list[dict[str, Any]] = []
    for contact in contact_regions:
        population_name, match_method = resolve_population_region_name(contact.source_region_name)
        population = population_by_name.get(population_name)
        if population is None:
            exclusion = {
                "source_region_name": contact.source_region_name,
                "population_region_name": population_name,
                "reason": "population_not_available_in_wpp_age_table",
            }
            exclusions.append(exclusion)
            coverage.append(
                {
                    "source_region_name": contact.source_region_name,
                    "population_region_name": population_name,
                    "region_code": None,
                    "source_part": contact.source_part,
                    "source_layout": contact.source_layout,
                    "match_method": "unmatched",
                    "included": False,
                    "reason": exclusion["reason"],
                }
            )
            continue
        aligned.append((contact, population))
        coverage.append(
            {
                "source_region_name": contact.source_region_name,
                "population_region_name": population.region_name,
                "region_code": population.region_code,
                "source_part": contact.source_part,
                "source_layout": contact.source_layout,
                "match_method": match_method,
                "included": True,
                "reason": None,
            }
        )

    aligned.sort(key=lambda pair: int(pair[1].region_code))
    region_codes = np.asarray([population.region_code for _, population in aligned], dtype=str)
    if len(set(region_codes.tolist())) != len(region_codes):
        raise ValueError("aligned WPP region codes are not unique")
    population_counts = np.stack([population.population_counts for _, population in aligned], axis=0)
    arrays = {
        "region_codes": region_codes,
        "region_names": np.asarray([population.region_name for _, population in aligned], dtype=str),
        "source_region_names": np.asarray([contact.source_region_name for contact, _ in aligned], dtype=str),
        "age_labels": np.asarray(PREM_AGE_LABELS, dtype=str),
        "setting_names": np.asarray(EXPECTED_SETTING_NAMES, dtype=str),
        "population_counts": population_counts,
        "populations": population_counts / population_counts.sum(axis=1, keepdims=True),
        "contact_rates_published_by_setting": np.stack([contact.contact_rates_by_setting for contact, _ in aligned], axis=0),
    }
    return arrays, coverage, exclusions


def aggregate_aligned_age_groups(arrays: dict[str, np.ndarray]) -> dict[str, np.ndarray]:
    """Derive the eight-group processed catalogue from aligned Prem arrays."""
    source_counts = np.asarray(arrays["population_counts"], dtype=float)
    source_rates = np.asarray(arrays["contact_rates_published_by_setting"], dtype=float)
    if source_counts.ndim != 2 or source_counts.shape[1] != len(PREM_AGE_LABELS):
        raise ValueError("aligned population_counts must use the 16 Prem age groups")
    expected_rate_shape = (source_counts.shape[0], len(EXPECTED_SETTING_NAMES), len(PREM_AGE_LABELS), len(PREM_AGE_LABELS))
    if source_rates.shape != expected_rate_shape:
        raise ValueError(f"aligned contact rates must have shape {expected_rate_shape}")

    aggregated = [
        aggregate_prem_age_groups(region_rates, region_counts)
        for region_rates, region_counts in zip(source_rates, source_counts, strict=True)
    ]
    population_counts = np.stack([counts for _, counts in aggregated], axis=0)
    result = dict(arrays)
    result.update(
        {
            "age_labels": np.asarray(AGE_LABELS, dtype=str),
            "population_counts": population_counts,
            "populations": population_counts / population_counts.sum(axis=1, keepdims=True),
            "contact_rates_published_by_setting": np.stack([rates for rates, _ in aggregated], axis=0),
        }
    )
    return result


def _created_at_utc() -> str:
    return datetime.now(timezone.utc).isoformat()


def build_complete(config: dict[str, Any]) -> tuple[dict[str, np.ndarray], dict[str, Any]]:
    inputs = config["inputs"]
    processing = config["processing"]
    contact_dir = resolve_path(inputs["contact_dir"])
    population_workbook = resolve_path(inputs["population_workbook"])
    contact_regions = load_contact_catalog(
        contact_dir,
        consistency_atol=float(processing["all_locations_consistency_atol"]),
    )
    population_by_name = load_population_catalog(
        population_workbook,
        reference_year=int(processing["population_reference_year"]),
    )
    arrays, coverage, exclusions = align_contact_and_population(contact_regions, population_by_name)
    arrays = aggregate_aligned_age_groups(arrays)
    published_rates = arrays["contact_rates_published_by_setting"]
    reciprocal_rates = np.stack(
        [
            balance_contact_rates_by_population(
                region_rates,
                region_population,
                reciprocity_rtol=float(processing["reciprocity_rtol"]),
                reciprocity_atol=float(processing["reciprocity_atol"]),
            )
            for region_rates, region_population in zip(published_rates, arrays["population_counts"], strict=True)
        ],
        axis=0,
    )
    arrays["contact_rates_reciprocal_by_setting"] = reciprocal_rates
    expected_source_count = int(processing["expected_contact_region_count"])
    expected_region_count = int(processing["expected_matched_region_count"])
    expected_exclusions = set(processing["expected_excluded_regions"])
    actual_exclusions = {item["source_region_name"] for item in exclusions}
    if len(contact_regions) != expected_source_count:
        raise ValueError(f"Expected {expected_source_count} Prem regions, found {len(contact_regions)}")
    if len(arrays["region_codes"]) != expected_region_count:
        raise ValueError(f"Expected {expected_region_count} aligned regions, found {len(arrays['region_codes'])}")
    if actual_exclusions != expected_exclusions:
        raise ValueError(f"Unexpected excluded Prem regions: expected={sorted(expected_exclusions)}, actual={sorted(actual_exclusions)}")
    max_abs_error = max(region.all_locations_max_abs_error for region in contact_regions)
    raw_input_paths = [
        _contact_workbook_path(contact_dir, kind, part)
        for kind in CONTACT_FILE_STEMS
        for part in (1, 2)
    ] + [population_workbook]
    metadata = {
        "dataset_name": config["dataset"]["name"],
        "schema_version": str(config["dataset"]["schema_version"]),
        "dataset_version": str(config["dataset"]["version"]),
        "profile": "complete",
        "created_at_utc": _created_at_utc(),
        "region_count": int(arrays["region_codes"].size),
        "age_count": len(AGE_LABELS),
        "age_labels": list(AGE_LABELS),
        "setting_names": list(EXPECTED_SETTING_NAMES),
        "contact_variants": list(CONTACT_VARIANTS),
        "default_contact_variant": str(processing["default_contact_variant"]),
        "contact_source": "Prem et al. (2017), age-and-location-specific matrices for 152 countries",
        "contact_rate_units": "mean contacts per person per day",
        "contact_matrix_orientation": "rows=participant age; columns=contacted-person age",
        "contact_balance_policy": "store a flow-preserving eight-group aggregation of the published matrices as a first-class sensitivity variant and derive a separate model-consistent reciprocal variant under WPP 2019 populations",
        "contact_reciprocity_method": "population-weighted pairwise reciprocity correction by arithmetic contact-flow symmetrization (Arregui et al., Method 1)",
        "contact_reciprocity_formula": "for each setting s: F_s = diag(N) C_s; F_s* = 0.5 (F_s + F_s^T); C_s* = diag(N)^-1 F_s*",
        "contact_reciprocity_applied_separately_by_setting": True,
        "contact_reciprocity_population_basis": "WPP 2019 population counts for the configured reference year, aggregated to eight ten-year age groups",
        "contact_reciprocity_interpretation": "model-consistent derived variant under WPP 2019-2015 demography, not a replacement for or correction of the published source truth; source-demography projection methods are unavailable without the original Prem population basis",
        "contact_reciprocity_rtol": float(processing["reciprocity_rtol"]),
        "contact_reciprocity_atol": float(processing["reciprocity_atol"]),
        "contact_reciprocity_diagnostic_definition": "abs(N_i*C_ij - N_j*C_ji) / (N_i*C_ij + N_j*C_ji), evaluated once per positive-flow unordered age pair",
        "contact_reciprocity_diagnostics": {
            "published": summarize_contact_reciprocity(published_rates, arrays["population_counts"]),
            "reciprocal": summarize_contact_reciprocity(reciprocal_rates, arrays["population_counts"]),
        },
        "contact_variant_change_diagnostics": summarize_contact_variant_change(
            published_rates,
            reciprocal_rates,
            arrays["population_counts"],
        ),
        "population_source": "United Nations World Population Prospects 2019, POP/7-1",
        "population_reference_year": int(processing["population_reference_year"]),
        "population_source_units": "thousands of persons",
        "population_output_units": "persons",
        "source_contact_age_count": len(PREM_AGE_LABELS),
        "source_contact_age_labels": list(PREM_AGE_LABELS),
        "population_age_aggregation": "WPP five-year groups first aligned to Prem's 16 groups, then adjacent Prem groups paired as 0-9 through 60-69 and 70+",
        "contact_age_aggregation_method": "for each setting: aggregate directed flows F_ij = N_i C_ij over source pairs, then divide each output row A by N_A",
        "contact_age_aggregation_formula": "N_A = sum_{i in A} N_i; C_AB = sum_{i in A, j in B} N_i C_ij / N_A",
        "contact_age_aggregation_applied_separately_by_setting": True,
        "all_locations_storage_policy": "validation_only_not_stored",
        "all_locations_consistency_atol": float(processing["all_locations_consistency_atol"]),
        "all_locations_max_abs_error": float(max_abs_error),
        "source_region_count": len(contact_regions),
        "excluded_regions": exclusions,
        "source_coverage": coverage,
        "inputs": inputs,
        "input_files": [
            {"path": repository_display_path(path), "sha256": sha256_file(path)}
            for path in raw_input_paths
        ],
    }
    return arrays, metadata


def derive_smoke(complete_path: Path, regions: list[str]) -> tuple[dict[str, np.ndarray], dict[str, Any]]:
    """Select an explicit ordered smoke subset from the validated complete NPZ."""
    complete = load_age_region_mixing_dataset(complete_path)
    selected = [complete.select(region) for region in regions]
    codes = [item.region_code for item in selected]
    if len(set(codes)) != len(codes):
        raise ValueError("smoke region selectors must resolve to distinct regions")
    index_by_code = {str(code): index for index, code in enumerate(complete.region_codes)}
    selected_indices = [index_by_code[code] for code in codes]
    population_counts = np.stack([item.population_counts for item in selected], axis=0)
    arrays = {
        "region_codes": np.asarray(codes, dtype=str),
        "region_names": np.asarray([item.region_name for item in selected], dtype=str),
        "source_region_names": np.asarray([item.source_region_name for item in selected], dtype=str),
        "age_labels": np.asarray(complete.age_labels, dtype=str),
        "setting_names": np.asarray(complete.setting_names, dtype=str),
        "population_counts": population_counts,
        "populations": population_counts / population_counts.sum(axis=1, keepdims=True),
        "contact_rates_published_by_setting": np.asarray(complete.contact_rates_published_by_setting[selected_indices], dtype=float).copy(),
        "contact_rates_reciprocal_by_setting": np.asarray(complete.contact_rates_reciprocal_by_setting[selected_indices], dtype=float).copy(),
    }
    metadata = dict(complete.metadata)
    metadata.update(
        {
            "profile": "smoke",
            "created_at_utc": _created_at_utc(),
            "region_count": len(selected),
            "selected_regions": [
                {"region_code": item.region_code, "region_name": item.region_name, "source_region_name": item.source_region_name}
                for item in selected
            ],
            "source_complete_npz": repository_display_path(complete.source_path),
            "contact_reciprocity_diagnostics": {
                "published": summarize_contact_reciprocity(arrays["contact_rates_published_by_setting"], population_counts),
                "reciprocal": summarize_contact_reciprocity(arrays["contact_rates_reciprocal_by_setting"], population_counts),
            },
            "contact_variant_change_diagnostics": summarize_contact_variant_change(
                arrays["contact_rates_published_by_setting"],
                arrays["contact_rates_reciprocal_by_setting"],
                population_counts,
            ),
        }
    )
    return arrays, metadata


def write_age_region_mixing_dataset(npz_path: Path, metadata_path: Path, arrays: dict[str, np.ndarray], metadata: dict[str, Any], *, overwrite: bool) -> None:
    """Write a compressed, pickle-free NPZ and its auditable metadata JSON."""
    npz_path = require_writable_repo_output(npz_path)
    metadata_path = require_writable_repo_output(metadata_path)
    existing = [path for path in (npz_path, metadata_path) if path.exists()]
    if existing and not overwrite:
        raise FileExistsError(f"Refusing to overwrite age-region outputs: {existing}")
    npz_path.parent.mkdir(parents=True, exist_ok=True)
    metadata_path.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(npz_path, **arrays)
    metadata_path.write_text(json.dumps(metadata, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def main() -> int:
    args = parse_args()
    config = load_config(resolve_path(args.config))
    outputs = {key: require_writable_repo_output(value) for key, value in config["outputs"].items()}
    if args.profile in {"complete", "all"}:
        arrays, metadata = build_complete(config)
        write_age_region_mixing_dataset(
            outputs["complete_npz"], outputs["complete_metadata"], arrays, metadata,
            overwrite=args.overwrite,
        )
    if args.profile in {"smoke", "all"}:
        arrays, metadata = derive_smoke(
            outputs["complete_npz"],
            regions=[str(value) for value in config["profiles"]["smoke"]["regions"]],
        )
        write_age_region_mixing_dataset(
            outputs["smoke_npz"], outputs["smoke_metadata"], arrays, metadata,
            overwrite=args.overwrite,
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
