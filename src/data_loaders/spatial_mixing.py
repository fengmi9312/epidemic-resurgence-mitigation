"""Load validated spatial-mixing input workbooks for epidemic models."""

from __future__ import annotations

from dataclasses import dataclass
import json
from pathlib import Path

import numpy as np
import pandas as pd


REQUIRED_CITY_COLUMNS = (
    "city_index", "city_code", "city_name_zh", "city_name_model",
    "population_counts", "populations", "effective_density",
)


@dataclass(frozen=True)
class SpatialMixingInputs:
    """Model-ready arrays and their aligned city registry."""

    residence: np.ndarray
    population_counts: np.ndarray
    populations: np.ndarray
    effective_density: np.ndarray
    contacts: np.ndarray
    city_codes: np.ndarray
    city_names: np.ndarray
    city_names_zh: np.ndarray
    cities: pd.DataFrame
    metadata: dict[str, object]
    source_path: Path

    @property
    def n_groups(self) -> int:
        return int(self.population_counts.shape[0])


def _normalize_code(value: object) -> str:
    text = str(value).strip()
    if text.endswith(".0") and text[:-2].isdigit():
        text = text[:-2]
    return text.zfill(6) if text.isdigit() else text


def _read_metadata(path: Path) -> dict[str, object]:
    frame = pd.read_excel(path, sheet_name="metadata", dtype=object)
    if not {"key", "value"}.issubset(frame.columns):
        raise ValueError("metadata sheet must contain key and value columns")
    result: dict[str, object] = {}
    for row in frame.itertuples(index=False):
        value = row.value
        if isinstance(value, str):
            try:
                value = json.loads(value)
            except json.JSONDecodeError:
                pass
        result[str(row.key)] = value
    return result


def _read_matrix(path: Path, sheet_name: str, expected_codes: list[str]) -> np.ndarray:
    frame = pd.read_excel(path, sheet_name=sheet_name, dtype=object)
    if frame.shape[1] != len(expected_codes) + 1:
        raise ValueError(f"{sheet_name} must have one row-code column and one column per city")
    row_codes = frame.iloc[:, 0].map(_normalize_code).tolist()
    column_codes = [_normalize_code(value) for value in frame.columns[1:]]
    if row_codes != expected_codes or column_codes != expected_codes:
        raise ValueError(f"{sheet_name} city codes do not match cities sheet order")
    return frame.iloc[:, 1:].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)


def load_spatial_mixing_inputs(path: str | Path) -> SpatialMixingInputs:
    """Load a processed spatial-mixing workbook and enforce its contract."""
    source_path = Path(path).resolve()
    if not source_path.is_file():
        raise FileNotFoundError(f"Spatial-mixing input workbook not found: {source_path}")
    cities = pd.read_excel(source_path, sheet_name="cities", dtype=object).copy()
    missing = [name for name in REQUIRED_CITY_COLUMNS if name not in cities.columns]
    if missing:
        raise ValueError(f"cities sheet is missing required columns: {missing}")
    cities["city_index"] = pd.to_numeric(cities["city_index"], errors="raise").astype(int)
    if not np.array_equal(cities["city_index"].to_numpy(), np.arange(len(cities))):
        raise ValueError("city_index must be consecutive and start at zero")
    cities["city_code"] = cities["city_code"].map(_normalize_code)
    if cities["city_code"].duplicated().any():
        raise ValueError("city_code must be unique")
    city_codes = cities["city_code"].tolist()
    residence = _read_matrix(source_path, "residence", city_codes)
    contacts = _read_matrix(source_path, "contacts", city_codes)
    if not np.all(np.isfinite(residence)) or np.any(residence < 0.0):
        raise ValueError("residence must contain finite non-negative values")
    if not np.allclose(residence.sum(axis=0), 1.0, atol=1e-8, rtol=0.0):
        raise ValueError("residence columns must sum to one")
    if not np.all(np.isfinite(contacts)) or np.any(contacts < 0.0):
        raise ValueError("contacts must contain finite non-negative values")
    if not np.allclose(contacts, contacts.T, atol=1e-8, rtol=1e-8):
        raise ValueError("contacts must be symmetric")
    population_counts = pd.to_numeric(cities["population_counts"], errors="raise").to_numpy(dtype=float)
    populations = pd.to_numeric(cities["populations"], errors="raise").to_numpy(dtype=float)
    effective_density = pd.to_numeric(cities["effective_density"], errors="raise").to_numpy(dtype=float)
    if np.any(population_counts <= 0.0) or not np.all(np.isfinite(population_counts)):
        raise ValueError("population_counts must be finite and positive")
    if not np.allclose(populations, population_counts / population_counts.sum(), atol=1e-10, rtol=0.0):
        raise ValueError("populations must equal normalized population_counts")
    if np.any(effective_density <= 0.0) or not np.all(np.isfinite(effective_density)):
        raise ValueError("effective_density must be finite and positive")
    present = residence @ populations
    expected_contacts = residence.T @ ((effective_density / present)[:, None] * residence)
    if not np.allclose(contacts, expected_contacts, atol=1e-8, rtol=1e-8):
        raise ValueError("contacts do not match residence/population/effective-density inputs")
    city_names = cities["city_name_model"].astype(str).to_numpy(dtype=object)
    if any(" (" not in name or not name.endswith(")") for name in city_names):
        raise ValueError('city_name_model entries must use the format "City (Province)"')
    return SpatialMixingInputs(
        residence=residence, population_counts=population_counts, populations=populations,
        effective_density=effective_density, contacts=contacts,
        city_codes=np.asarray(city_codes, dtype=object), city_names=city_names,
        city_names_zh=cities["city_name_zh"].astype(str).to_numpy(dtype=object),
        cities=cities, metadata=_read_metadata(source_path), source_path=source_path,
    )
