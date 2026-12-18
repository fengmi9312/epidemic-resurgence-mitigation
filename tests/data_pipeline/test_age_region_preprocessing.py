"""Tests for Prem/WPP age-region preprocessing adapters."""

from __future__ import annotations

from pathlib import Path
import sys

import numpy as np
import pandas as pd
import yaml

from data_pipeline.preprocessing.build_age_region_mixing_inputs import AGE_LABELS, PopulationRegion, RawContactRegion, aggregate_aligned_age_groups, aggregate_population_age_groups, aggregate_prem_age_groups, align_contact_and_population, balance_contact_rates_by_population, parse_args, parse_contact_frame, resolve_population_region_name


ROOT = Path(__file__).resolve().parents[2]


def test_age_region_cli_builds_the_complete_catalogue_without_profiles(monkeypatch):
    monkeypatch.setattr(sys, "argv", ["build_age_region_mixing_inputs.py", "--config", "inputs.yaml"])

    arguments = parse_args()

    assert arguments.config == "inputs.yaml"
    assert not hasattr(arguments, "profile")


def test_active_config_exposes_only_complete_age_region_outputs():
    document = yaml.safe_load((ROOT / "config/preprocessing/age_region_mixing_inputs.yaml").read_text(encoding="utf-8"))
    config = document["age_region_preprocessing"]

    assert "profiles" not in config
    assert set(config["outputs"]) == {"complete_npz", "complete_metadata", "complete_validation"}


def test_data_rules_track_the_shared_file_helpers():
    source = (ROOT / "workflow/rules/data.smk").read_text(encoding="utf-8")

    assert 'DATA_FILE_OPS = "data_pipeline/file_ops.py"' in source
    for rule_name in (
        "age_region_mixing_complete",
        "validate_age_region_mixing_complete",
        "build_infection_fatality_rate",
        "validate_infection_fatality_rate",
        "build_life_expectancy_yll",
        "validate_life_expectancy_yll",
    ):
        rule = source.split(f"rule {rule_name}:", 1)[1].split("\n\nrule ", 1)[0]
        assert "file_ops=DATA_FILE_OPS" in rule


def test_contact_parser_detects_headered_and_headerless_source_layouts():
    matrix = np.arange(16 * 16, dtype=float).reshape(16, 16)
    header = pd.DataFrame([[f"X{index}" for index in range(1, 17)]])
    headered = pd.concat([header, pd.DataFrame(matrix)], ignore_index=True)

    parsed_headered, headered_layout = parse_contact_frame(headered, source="part1")
    parsed_headerless, headerless_layout = parse_contact_frame(pd.DataFrame(matrix), source="part2")

    np.testing.assert_array_equal(parsed_headered, matrix)
    np.testing.assert_array_equal(parsed_headerless, matrix)
    assert headered_layout == "x_header_row"
    assert headerless_layout == "numeric_only"


def test_population_aggregation_keeps_first_fifteen_groups_and_sums_75_plus():
    source_thousands = np.arange(1.0, 22.0)

    result = aggregate_population_age_groups(source_thousands)

    assert result.shape == (16,)
    np.testing.assert_allclose(result[:15], source_thousands[:15] * 1000.0)
    assert result[-1] == source_thousands[15:].sum() * 1000.0


def test_prem_age_aggregation_preserves_population_and_setting_contact_flows():
    population_counts = np.arange(1.0, 17.0)
    rates = 0.1 + np.arange(4 * 16 * 16, dtype=float).reshape(4, 16, 16) / 1000.0

    aggregated_rates, aggregated_counts = aggregate_prem_age_groups(rates, population_counts)

    assert aggregated_rates.shape == (4, 8, 8)
    np.testing.assert_array_equal(aggregated_counts, population_counts.reshape(8, 2).sum(axis=1))
    source_flows = population_counts[None, :, None] * rates
    aggregated_flows = aggregated_counts[None, :, None] * aggregated_rates
    np.testing.assert_allclose(aggregated_flows.sum(axis=(1, 2)), source_flows.sum(axis=(1, 2)))
    expected_first_to_second = source_flows[:, 0:2, 2:4].sum(axis=(1, 2)) / aggregated_counts[0]
    np.testing.assert_allclose(aggregated_rates[:, 0, 1], expected_first_to_second)


def test_age_aggregation_commutes_with_population_weighted_reciprocity():
    population_counts = np.arange(10.0, 26.0)
    rates = 0.05 + np.arange(4 * 16 * 16, dtype=float).reshape(4, 16, 16) / 500.0

    aggregated_published, aggregated_counts = aggregate_prem_age_groups(rates, population_counts)
    balance_after_aggregation = balance_contact_rates_by_population(aggregated_published, aggregated_counts)
    balanced_source = balance_contact_rates_by_population(rates, population_counts)
    aggregate_after_balance, _ = aggregate_prem_age_groups(balanced_source, population_counts)

    np.testing.assert_allclose(balance_after_aggregation, aggregate_after_balance, rtol=1.0e-12, atol=1.0e-12)


def test_pairwise_reciprocity_uses_population_weighted_flows_for_each_setting():
    population_counts = np.array([80.0, 20.0])
    published = np.array([
        [[1.0, 2.0], [1.0, 3.0]],
        [[4.0, 0.5], [3.0, 2.0]],
    ])
    original = published.copy()

    reciprocal = balance_contact_rates_by_population(published, population_counts)

    expected = np.array([
        [[1.0, 1.125], [4.5, 3.0]],
        [[4.0, 0.625], [2.5, 2.0]],
    ])
    np.testing.assert_array_equal(published, original)
    np.testing.assert_allclose(reciprocal, expected, rtol=0.0, atol=1e-15)
    np.testing.assert_allclose(population_counts[None, :, None] * reciprocal, (population_counts[None, :, None] * reciprocal).transpose(0, 2, 1), rtol=0.0, atol=1e-13)
    np.testing.assert_allclose(np.diagonal(reciprocal, axis1=1, axis2=2), np.diagonal(published, axis1=1, axis2=2))
    np.testing.assert_allclose(balance_contact_rates_by_population(published.sum(axis=0, keepdims=True), population_counts)[0], reciprocal.sum(axis=0))
    assert not np.allclose(reciprocal, published + published.transpose(0, 2, 1))
    assert not np.allclose(reciprocal, 0.5 * (published + published.transpose(0, 2, 1)))


def test_alignment_uses_explicit_aliases_and_records_missing_population_regions():
    rates = np.ones((4, 16, 16), dtype=float)
    contacts = [
        RawContactRegion("China", 1, "x_header_row", rates, 0.0),
        RawContactRegion("Mozambique", 2, "numeric_only", rates * 2.0, 0.0),
        RawContactRegion("Czech Republic", 1, "x_header_row", rates * 3.0, 0.0),
        RawContactRegion("Andorra", 1, "x_header_row", rates * 4.0, 0.0),
        RawContactRegion("Monaco", 1, "x_header_row", rates * 5.0, 0.0),
    ]
    population = {
        "China": PopulationRegion("156", "China", np.arange(1.0, 17.0)),
        "Mozambique": PopulationRegion("508", "Mozambique", np.arange(2.0, 18.0)),
        "Czechia": PopulationRegion("203", "Czechia", np.arange(3.0, 19.0)),
    }

    arrays, coverage, exclusions = align_contact_and_population(contacts, population)
    aggregated = aggregate_aligned_age_groups(arrays)

    assert arrays["region_codes"].tolist() == ["156", "203", "508"]
    assert arrays["contact_rates_published_by_setting"].shape == (3, 4, 16, 16)
    assert aggregated["age_labels"].tolist() == list(AGE_LABELS)
    assert aggregated["population_counts"].shape == (3, 8)
    assert aggregated["contact_rates_published_by_setting"].shape == (3, 4, 8, 8)
    np.testing.assert_allclose(aggregated["population_counts"].sum(axis=1), arrays["population_counts"].sum(axis=1))
    assert {item["source_region_name"] for item in exclusions} == {"Andorra", "Monaco"}
    czech = next(item for item in coverage if item["source_region_name"] == "Czech Republic")
    assert czech["population_region_name"] == "Czechia"
    assert czech["match_method"] == "explicit_alias"


def test_known_excel_truncations_resolve_without_fuzzy_matching():
    assert resolve_population_region_name("Lao People's Democratic Republi") == (
        "Lao People's Democratic Republic",
        "explicit_alias",
    )
    assert resolve_population_region_name("Venezuela (Bolivarian Republic ") == (
        "Venezuela (Bolivarian Republic of)",
        "explicit_alias",
    )
