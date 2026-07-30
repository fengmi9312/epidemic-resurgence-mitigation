"""Load validated age-by-contact-setting mixing datasets."""

from __future__ import annotations

from dataclasses import dataclass
import json
from pathlib import Path
from typing import Any

import numpy as np
from numpy.typing import NDArray


EXPECTED_SETTING_NAMES = ("home", "school", "work", "other")
LEGACY_AGE_LABELS = tuple([f"{start}-{start + 4}" for start in range(0, 75, 5)] + ["75+"])
EXPECTED_AGE_LABELS = tuple([f"{start}-{start + 9}" for start in range(0, 70, 10)] + ["70+"])
AGE_LABELS_BY_SCHEMA_VERSION = {"2.0": LEGACY_AGE_LABELS, "3.0": EXPECTED_AGE_LABELS}
EXPECTED_CONTACT_VARIANTS = ("published", "reciprocal")
DEFAULT_CONTACT_VARIANT = "reciprocal"
RECIPROCITY_NORMALIZED_TOLERANCE = 1e-12


@dataclass(frozen=True)
class AgeRegionMixingInputs:
    """Model-ready age mixing inputs for one selected region."""

    region_code: str
    region_name: str
    source_region_name: str
    age_labels: tuple[str, ...]
    setting_names: tuple[str, ...]
    population_counts: NDArray[np.float64]
    populations: NDArray[np.float64]
    contact_variant: str
    contact_rates_by_setting: NDArray[np.float64]
    total_contact_rates: NDArray[np.float64]
    contact_rates_published_by_setting: NDArray[np.float64]
    contact_rates_reciprocal_by_setting: NDArray[np.float64]


@dataclass(frozen=True)
class AgeRegionMixingDataset:
    """Validated catalogue of region-specific age mixing inputs."""

    region_codes: NDArray[np.str_]
    region_names: NDArray[np.str_]
    source_region_names: NDArray[np.str_]
    age_labels: tuple[str, ...]
    setting_names: tuple[str, ...]
    population_counts: NDArray[np.float64]
    populations: NDArray[np.float64]
    contact_rates_published_by_setting: NDArray[np.float64]
    contact_rates_reciprocal_by_setting: NDArray[np.float64]
    metadata: dict[str, Any]
    source_path: Path

    @property
    def n_regions(self) -> int:
        return int(self.region_codes.size)

    @property
    def n_ages(self) -> int:
        return len(self.age_labels)

    @property
    def default_contact_variant(self) -> str:
        return str(self.metadata["default_contact_variant"])

    @property
    def reciprocal_max_normalized_imbalance(self) -> float:
        return _population_weighted_reciprocity_residual(
            self.contact_rates_reciprocal_by_setting,
            self.population_counts,
        )

    def select(self, region: str | int, contact_variant: str | None = None) -> AgeRegionMixingInputs:
        """Select one region and one auditable contact-rate variant."""
        index = _resolve_region_index(self, region)
        variant = _resolve_contact_variant(contact_variant, default=self.default_contact_variant)
        published_rates = np.asarray(self.contact_rates_published_by_setting[index], dtype=float).copy()
        reciprocal_rates = np.asarray(self.contact_rates_reciprocal_by_setting[index], dtype=float).copy()
        rates = (published_rates if variant == "published" else reciprocal_rates).copy()
        return AgeRegionMixingInputs(
            region_code=str(self.region_codes[index]),
            region_name=str(self.region_names[index]),
            source_region_name=str(self.source_region_names[index]),
            age_labels=self.age_labels,
            setting_names=self.setting_names,
            population_counts=np.asarray(self.population_counts[index], dtype=float).copy(),
            populations=np.asarray(self.populations[index], dtype=float).copy(),
            contact_variant=variant,
            contact_rates_by_setting=rates,
            total_contact_rates=rates.sum(axis=0),
            contact_rates_published_by_setting=published_rates,
            contact_rates_reciprocal_by_setting=reciprocal_rates,
        )


def _metadata_path_for(source_path: Path) -> Path:
    return source_path.with_suffix(".metadata.json")


def _read_metadata(path: Path) -> dict[str, Any]:
    if not path.is_file():
        raise FileNotFoundError(f"Age-region metadata file not found: {path}")
    with path.open("r", encoding="utf-8") as handle:
        metadata = json.load(handle)
    if not isinstance(metadata, dict):
        raise ValueError("age-region metadata must be a JSON object")
    return metadata


def _as_string_vector(value: np.ndarray, *, name: str) -> NDArray[np.str_]:
    array = np.asarray(value)
    if array.ndim != 1:
        raise ValueError(f"{name} must be a one-dimensional array")
    if array.dtype.kind not in {"U", "S"}:
        raise ValueError(f"{name} must use a non-object string dtype")
    result = array.astype(str)
    if np.any(np.char.str_len(result) == 0):
        raise ValueError(f"{name} cannot contain empty strings")
    return result


def _resolve_contact_variant(value: str | None, *, default: str) -> str:
    variant = default if value is None else str(value).strip().casefold()
    if variant not in EXPECTED_CONTACT_VARIANTS:
        raise ValueError(f"contact_variant must be one of {EXPECTED_CONTACT_VARIANTS}; found {value!r}")
    return variant


def _population_weighted_reciprocity_residual(contact_rates: np.ndarray, population_counts: np.ndarray) -> float:
    flows = population_counts[:, None, :, None] * contact_rates
    reverse_flows = np.swapaxes(flows, -1, -2)
    absolute_residual = np.abs(flows - reverse_flows)
    scale = np.abs(flows) + np.abs(reverse_flows)
    normalized = np.divide(absolute_residual, scale, out=np.zeros_like(absolute_residual), where=scale > 0.0)
    return float(np.max(normalized, initial=0.0))


def _validate_dataset_arrays(arrays: dict[str, np.ndarray], metadata: dict[str, Any], source_path: Path) -> AgeRegionMixingDataset:
    required = {
        "region_codes", "region_names", "source_region_names", "age_labels",
        "setting_names", "population_counts", "populations",
        "contact_rates_published_by_setting", "contact_rates_reciprocal_by_setting",
    }
    missing = sorted(required.difference(arrays))
    if missing:
        raise ValueError(f"age-region NPZ is missing arrays: {missing}")

    region_codes = _as_string_vector(arrays["region_codes"], name="region_codes")
    region_names = _as_string_vector(arrays["region_names"], name="region_names")
    source_region_names = _as_string_vector(arrays["source_region_names"], name="source_region_names")
    age_labels_array = _as_string_vector(arrays["age_labels"], name="age_labels")
    setting_names_array = _as_string_vector(arrays["setting_names"], name="setting_names")
    age_labels = tuple(age_labels_array.tolist())
    setting_names = tuple(setting_names_array.tolist())
    population_counts = np.asarray(arrays["population_counts"], dtype=float)
    populations = np.asarray(arrays["populations"], dtype=float)
    published_contact_rates = np.asarray(arrays["contact_rates_published_by_setting"], dtype=float)
    reciprocal_contact_rates = np.asarray(arrays["contact_rates_reciprocal_by_setting"], dtype=float)

    n_regions = region_codes.size
    n_ages = len(age_labels)
    if len(set(region_codes.tolist())) != n_regions:
        raise ValueError("region_codes must be unique")
    if len(set(region_names.tolist())) != n_regions:
        raise ValueError("region_names must be unique")
    if len(set(source_region_names.tolist())) != n_regions:
        raise ValueError("source_region_names must be unique")
    if region_names.size != n_regions or source_region_names.size != n_regions:
        raise ValueError("all region registry arrays must have the same length")
    if any(len(code) != 3 or not code.isdigit() for code in region_codes):
        raise ValueError("region_codes must be three-digit M49 strings")
    schema_version = str(metadata.get("schema_version", ""))
    expected_age_labels = AGE_LABELS_BY_SCHEMA_VERSION.get(schema_version)
    if expected_age_labels is None:
        raise ValueError(f"age-region metadata schema_version must be one of {tuple(AGE_LABELS_BY_SCHEMA_VERSION)}")
    if age_labels != expected_age_labels:
        raise ValueError(f"age_labels must equal {expected_age_labels} for schema_version {schema_version!r}")
    if setting_names != EXPECTED_SETTING_NAMES:
        raise ValueError(f"setting_names must equal {EXPECTED_SETTING_NAMES}")
    if population_counts.shape != (n_regions, n_ages):
        raise ValueError("population_counts must have shape (n_regions, n_ages)")
    if populations.shape != (n_regions, n_ages):
        raise ValueError("populations must have shape (n_regions, n_ages)")
    expected_contact_shape = (n_regions, len(setting_names), n_ages, n_ages)
    if published_contact_rates.shape != expected_contact_shape:
        raise ValueError(f"contact_rates_published_by_setting must have shape {expected_contact_shape}")
    if reciprocal_contact_rates.shape != expected_contact_shape:
        raise ValueError(f"contact_rates_reciprocal_by_setting must have shape {expected_contact_shape}")
    if not np.all(np.isfinite(population_counts)) or np.any(population_counts <= 0.0):
        raise ValueError("population_counts must contain finite positive values")
    if not np.all(np.isfinite(populations)) or np.any(populations <= 0.0):
        raise ValueError("populations must contain finite positive values")
    if not np.allclose(populations.sum(axis=1), 1.0, atol=1e-12, rtol=0.0):
        raise ValueError("each populations row must sum to one")
    expected_populations = population_counts / population_counts.sum(axis=1, keepdims=True)
    if not np.allclose(populations, expected_populations, atol=1e-12, rtol=0.0):
        raise ValueError("populations must equal row-normalized population_counts")
    for name, contact_rates in (
        ("contact_rates_published_by_setting", published_contact_rates),
        ("contact_rates_reciprocal_by_setting", reciprocal_contact_rates),
    ):
        if not np.all(np.isfinite(contact_rates)) or np.any(contact_rates < 0.0):
            raise ValueError(f"{name} must contain finite non-negative values")
        if np.any(contact_rates.sum(axis=(1, 2, 3)) <= 0.0):
            raise ValueError(f"every region in {name} must have a positive total contact rate")

    reciprocity_residual = _population_weighted_reciprocity_residual(reciprocal_contact_rates, population_counts)
    if reciprocity_residual > RECIPROCITY_NORMALIZED_TOLERANCE:
        raise ValueError(
            "contact_rates_reciprocal_by_setting violates population-weighted reciprocity: "
            f"maximum normalized flow imbalance {reciprocity_residual:.3e} exceeds "
            f"{RECIPROCITY_NORMALIZED_TOLERANCE:.1e}"
        )

    expected_metadata = {
        "region_count": n_regions,
        "age_count": n_ages,
        "age_labels": list(age_labels),
        "setting_names": list(setting_names),
    }
    for key in (
        "dataset_name", "schema_version", "profile", "population_reference_year", "excluded_regions", "input_files",
        "contact_variants", "default_contact_variant",
    ):
        if key not in metadata:
            raise ValueError(f"age-region metadata is missing {key!r}")
    if metadata["contact_variants"] != list(EXPECTED_CONTACT_VARIANTS):
        raise ValueError(f"metadata 'contact_variants' must equal {list(EXPECTED_CONTACT_VARIANTS)}")
    if metadata["default_contact_variant"] != DEFAULT_CONTACT_VARIANT:
        raise ValueError(f"metadata 'default_contact_variant' must equal {DEFAULT_CONTACT_VARIANT!r}")
    input_files = metadata["input_files"]
    if not isinstance(input_files, list) or not input_files:
        raise ValueError("metadata 'input_files' must be a non-empty list")
    for item in input_files:
        if not isinstance(item, dict) or not isinstance(item.get("path"), str) or not item["path"]:
            raise ValueError("every metadata input file must contain a non-empty path")
        digest = item.get("sha256")
        if not isinstance(digest, str) or len(digest) != 64 or any(character not in "0123456789abcdef" for character in digest.lower()):
            raise ValueError("every metadata input file must contain a SHA-256 digest")
    for key, expected in expected_metadata.items():
        if key not in metadata:
            raise ValueError(f"age-region metadata is missing {key!r}")
        if metadata[key] != expected:
            raise ValueError(f"metadata {key!r} does not match the NPZ arrays")

    return AgeRegionMixingDataset(
        region_codes=region_codes,
        region_names=region_names,
        source_region_names=source_region_names,
        age_labels=age_labels,
        setting_names=setting_names,
        population_counts=population_counts,
        populations=populations,
        contact_rates_published_by_setting=published_contact_rates,
        contact_rates_reciprocal_by_setting=reciprocal_contact_rates,
        metadata=metadata,
        source_path=source_path,
    )


def _resolve_region_index(dataset: AgeRegionMixingDataset, region: str | int) -> int:
    text = str(region).strip()
    if not text:
        raise ValueError("region cannot be empty")
    if text.isdigit():
        code = text.zfill(3)
        matches = np.flatnonzero(dataset.region_codes == code)
    else:
        folded = text.casefold()
        canonical = np.asarray([value.casefold() for value in dataset.region_names], dtype=str)
        source = np.asarray([value.strip().casefold() for value in dataset.source_region_names], dtype=str)
        matches = np.flatnonzero((canonical == folded) | (source == folded))
    if matches.size == 0:
        raise KeyError(f"region not found in age-region dataset: {region!r}")
    if matches.size > 1:
        raise ValueError(f"region selector is ambiguous: {region!r}")
    return int(matches[0])


def load_age_region_mixing_dataset(path: str | Path) -> AgeRegionMixingDataset:
    """Load and validate a complete or smoke age-region NPZ catalogue."""
    source_path = Path(path).resolve()
    if not source_path.is_file():
        raise FileNotFoundError(f"Age-region mixing NPZ not found: {source_path}")
    metadata = _read_metadata(_metadata_path_for(source_path))
    with np.load(source_path, allow_pickle=False) as archive:
        arrays = {name: archive[name] for name in archive.files}
    return _validate_dataset_arrays(arrays, metadata, source_path)


def load_age_region_mixing_inputs(path: str | Path, region: str | int, contact_variant: str | None = None) -> AgeRegionMixingInputs:
    """Load one region's model-ready population and four setting matrices."""
    return load_age_region_mixing_dataset(path).select(region, contact_variant=contact_variant)


__all__ = [
    "AgeRegionMixingDataset",
    "AgeRegionMixingInputs",
    "DEFAULT_CONTACT_VARIANT",
    "EXPECTED_AGE_LABELS",
    "EXPECTED_CONTACT_VARIANTS",
    "EXPECTED_SETTING_NAMES",
    "load_age_region_mixing_dataset",
    "load_age_region_mixing_inputs",
]
