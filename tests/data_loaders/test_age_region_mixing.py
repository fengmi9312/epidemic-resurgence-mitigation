"""Tests for validated age-region NPZ loading and region selection."""

from __future__ import annotations

import json

import numpy as np
import pytest

from data_pipeline.preprocessing.build_age_region_mixing_inputs import REPO_ROOT, require_writable_repo_output, write_age_region_mixing_dataset
from src.data_loaders import DEFAULT_CONTACT_VARIANT, EXPECTED_CONTACT_VARIANTS, EXPECTED_SETTING_NAMES, load_age_region_mixing_dataset, load_age_region_mixing_inputs
from src.data_loaders.age_region_mixing import EXPECTED_AGE_LABELS, LEGACY_AGE_LABELS


def _valid_arrays(age_labels: tuple[str, ...] = EXPECTED_AGE_LABELS) -> dict[str, np.ndarray]:
    n_ages = len(age_labels)
    population_counts = np.stack(
        [10.0 + np.arange(n_ages, dtype=float), 20.0 + np.arange(n_ages, dtype=float)],
        axis=0,
    )
    published_rates = 0.05 + np.arange(2 * 4 * n_ages * n_ages, dtype=float).reshape(2, 4, n_ages, n_ages) / 1000.0
    published_flows = population_counts[:, None, :, None] * published_rates
    reciprocal_flows = 0.5 * (published_flows + np.swapaxes(published_flows, -1, -2))
    reciprocal_rates = reciprocal_flows / population_counts[:, None, :, None]
    return {
        "region_codes": np.asarray(["156", "508"]),
        "region_names": np.asarray(["China", "Mozambique"]),
        "source_region_names": np.asarray(["China", "Mozambique"]),
        "age_labels": np.asarray(age_labels),
        "setting_names": np.asarray(EXPECTED_SETTING_NAMES),
        "population_counts": population_counts,
        "populations": population_counts / population_counts.sum(axis=1, keepdims=True),
        "contact_rates_published_by_setting": published_rates,
        "contact_rates_reciprocal_by_setting": reciprocal_rates,
    }


def _valid_metadata(age_labels: tuple[str, ...] = EXPECTED_AGE_LABELS, *, schema_version: str = "3.0") -> dict[str, object]:
    return {
        "dataset_name": "age_region_mixing_inputs",
        "schema_version": schema_version,
        "profile": "smoke",
        "region_count": 2,
        "age_count": len(age_labels),
        "age_labels": list(age_labels),
        "setting_names": list(EXPECTED_SETTING_NAMES),
        "contact_variants": list(EXPECTED_CONTACT_VARIANTS),
        "default_contact_variant": DEFAULT_CONTACT_VARIANT,
        "population_reference_year": 2015,
        "excluded_regions": [
            {"source_region_name": "Andorra"},
            {"source_region_name": "Monaco"},
        ],
        "input_files": [{"path": "data_assets/raw/example.xlsx", "sha256": "0" * 64}],
    }


def test_public_loader_defaults_to_reciprocal_and_retains_both_variants(tmp_path):
    npz_path = tmp_path / "smoke.npz"
    metadata_path = tmp_path / "smoke.metadata.json"
    arrays = _valid_arrays()
    write_age_region_mixing_dataset(npz_path, metadata_path, arrays, _valid_metadata(), overwrite=False)

    dataset = load_age_region_mixing_dataset(npz_path)
    china = load_age_region_mixing_inputs(npz_path, "156")
    mozambique = dataset.select("Mozambique", contact_variant="published")

    assert EXPECTED_SETTING_NAMES == ("home", "school", "work", "other")
    assert dataset.n_regions == 2
    assert dataset.n_ages == 8
    assert dataset.default_contact_variant == "reciprocal"
    assert dataset.reciprocal_max_normalized_imbalance <= 1e-12
    assert china.region_name == "China"
    assert china.setting_names == EXPECTED_SETTING_NAMES
    assert china.contact_variant == "reciprocal"
    assert china.contact_rates_by_setting.shape == (4, 8, 8)
    np.testing.assert_allclose(china.contact_rates_by_setting, arrays["contact_rates_reciprocal_by_setting"][0])
    np.testing.assert_allclose(china.contact_rates_published_by_setting, arrays["contact_rates_published_by_setting"][0])
    np.testing.assert_allclose(china.contact_rates_reciprocal_by_setting, arrays["contact_rates_reciprocal_by_setting"][0])
    np.testing.assert_allclose(china.total_contact_rates, china.contact_rates_by_setting.sum(axis=0))
    assert mozambique.region_code == "508"
    assert mozambique.contact_variant == "published"
    np.testing.assert_allclose(mozambique.contact_rates_by_setting, arrays["contact_rates_published_by_setting"][1])


def test_public_loader_supports_explicit_variant_and_rejects_unknown_variant(tmp_path):
    npz_path = tmp_path / "smoke.npz"
    metadata_path = tmp_path / "smoke.metadata.json"
    arrays = _valid_arrays()
    write_age_region_mixing_dataset(npz_path, metadata_path, arrays, _valid_metadata(), overwrite=False)

    published = load_age_region_mixing_inputs(npz_path, "China", contact_variant="published")
    reciprocal = load_age_region_mixing_inputs(npz_path, "China", contact_variant="reciprocal")

    assert published.contact_variant == "published"
    assert reciprocal.contact_variant == "reciprocal"
    assert not np.allclose(published.contact_rates_by_setting, reciprocal.contact_rates_by_setting)
    with pytest.raises(ValueError, match="contact_variant must be one of"):
        load_age_region_mixing_inputs(npz_path, "China", contact_variant="balanced")


def test_public_loader_retains_legacy_v2_sixteen_age_group_compatibility(tmp_path):
    npz_path = tmp_path / "legacy.npz"
    metadata_path = tmp_path / "legacy.metadata.json"
    arrays = _valid_arrays(LEGACY_AGE_LABELS)
    write_age_region_mixing_dataset(npz_path, metadata_path, arrays, _valid_metadata(LEGACY_AGE_LABELS, schema_version="2.0"), overwrite=False)

    dataset = load_age_region_mixing_dataset(npz_path)

    assert dataset.n_ages == 16
    assert dataset.age_labels == LEGACY_AGE_LABELS


def test_loader_rejects_metadata_array_mismatch(tmp_path):
    npz_path = tmp_path / "complete.npz"
    metadata_path = tmp_path / "complete.metadata.json"
    arrays = _valid_arrays()
    metadata = _valid_metadata()
    metadata["region_count"] = 3
    np.savez_compressed(npz_path, **arrays)
    metadata_path.write_text(json.dumps(metadata), encoding="utf-8")

    with pytest.raises(ValueError, match="region_count"):
        load_age_region_mixing_dataset(npz_path)


def test_loader_requires_both_auditable_contact_variants(tmp_path):
    npz_path = tmp_path / "complete.npz"
    metadata_path = tmp_path / "complete.metadata.json"
    arrays = _valid_arrays()
    del arrays["contact_rates_reciprocal_by_setting"]
    np.savez_compressed(npz_path, **arrays)
    metadata_path.write_text(json.dumps(_valid_metadata()), encoding="utf-8")

    with pytest.raises(ValueError, match="contact_rates_reciprocal_by_setting"):
        load_age_region_mixing_dataset(npz_path)


def test_loader_rejects_population_fractions_not_derived_from_counts(tmp_path):
    npz_path = tmp_path / "complete.npz"
    metadata_path = tmp_path / "complete.metadata.json"
    arrays = _valid_arrays()
    arrays["populations"][0, 0] += 0.01
    arrays["populations"][0, 1] -= 0.01
    np.savez_compressed(npz_path, **arrays)
    metadata_path.write_text(json.dumps(_valid_metadata()), encoding="utf-8")

    with pytest.raises(ValueError, match="row-normalized"):
        load_age_region_mixing_dataset(npz_path)


def test_loader_rejects_reciprocal_variant_with_unbalanced_population_weighted_flows(tmp_path):
    npz_path = tmp_path / "complete.npz"
    metadata_path = tmp_path / "complete.metadata.json"
    arrays = _valid_arrays()
    arrays["contact_rates_reciprocal_by_setting"][0, 0, 0, 1] *= 1.01
    np.savez_compressed(npz_path, **arrays)
    metadata_path.write_text(json.dumps(_valid_metadata()), encoding="utf-8")

    with pytest.raises(ValueError, match="population-weighted reciprocity"):
        load_age_region_mixing_dataset(npz_path)


@pytest.mark.parametrize(
    ("metadata_key", "metadata_value", "message"),
    [
        ("schema_version", "1.0", "schema_version"),
        ("contact_variants", ["reciprocal", "published"], "contact_variants"),
        ("default_contact_variant", "published", "default_contact_variant"),
    ],
)
def test_loader_rejects_invalid_contract_metadata(tmp_path, metadata_key, metadata_value, message):
    npz_path = tmp_path / "complete.npz"
    metadata_path = tmp_path / "complete.metadata.json"
    np.savez_compressed(npz_path, **_valid_arrays())
    metadata = _valid_metadata()
    metadata[metadata_key] = metadata_value
    metadata_path.write_text(json.dumps(metadata), encoding="utf-8")

    with pytest.raises(ValueError, match=message):
        load_age_region_mixing_dataset(npz_path)


def test_processed_outputs_must_stay_inside_writable_repository_paths():
    allowed = REPO_ROOT / "data_assets" / "processed" / "age_region_mixing_inputs" / "example.npz"
    assert require_writable_repo_output(allowed) == allowed.resolve()
    with pytest.raises(ValueError, match="inside the repository"):
        require_writable_repo_output(REPO_ROOT.parent / "outside.npz")
    with pytest.raises(ValueError, match="read-only"):
        require_writable_repo_output(REPO_ROOT / "AnalysisData" / "forbidden.npz")
