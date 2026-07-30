"""Tests for province-level spatial-mixing preprocessing adapters."""

from __future__ import annotations

import pandas as pd

from data_pipeline.preprocessing import direct_formula_core as core
from data_pipeline.preprocessing.build_province_spatial_mixing_inputs import build_province_city_params, build_province_reference, build_source_coverage, load_province_population_lookup


def test_mobility_reader_selects_provincerank_without_cityrank(tmp_path):
    path = tmp_path / "北京市_110000_2024_11_mobility.csv"
    pd.DataFrame(
        [
            {
                "date": "20241101",
                "unit_code": "110000",
                "unit_name": "北京市",
                "move_type": "move_out",
                "data_type": "historycurve",
                "counterpart_name": "migration_scale_index",
                "value": "10.0",
            },
            {
                "date": "20241101",
                "unit_code": "110000",
                "unit_name": "北京市",
                "move_type": "move_out",
                "data_type": "cityrank",
                "counterpart_name": "石家庄市",
                "value": "20.0",
            },
            {
                "date": "20241101",
                "unit_code": "110000",
                "unit_name": "北京市",
                "move_type": "move_out",
                "data_type": "provincerank",
                "counterpart_name": "河北省",
                "value": "40.0",
            },
        ]
    ).to_csv(path, index=False, encoding="utf-8-sig")
    scope = core.ScopeFilter(
        scope="all",
        label="test",
        allowed_unit_codes={"110000", "130000"},
        allowed_unit_norms={"北京市", "河北省"},
        manifest_count=2,
    )

    history, rank = core.read_one_mobility_csv(
        str(path), scope, rank_data_type="provincerank"
    )
    _, default_rank = core.read_one_mobility_csv(str(path), scope)

    assert history["data_type"].tolist() == ["historycurve"]
    assert rank["data_type"].tolist() == ["provincerank"]
    assert rank["counterpart_name"].tolist() == ["河北省"]
    assert default_rank["data_type"].tolist() == ["cityrank"]


def test_province_population_adapter_uses_codes_and_uniform_density(tmp_path):
    population_path = tmp_path / "province_population.csv"
    pd.DataFrame(
        {
            "province_code": ["110000", "130000"],
            "province_name_zh": ["北京市", "河北省"],
            "province_name_source": ["北京", "河北"],
            "admin_level": ["province_level_unit", "province_level_unit"],
            "reference_year": [2024, 2024],
            "resident_population_wan": [2183, 7378],
        }
    ).to_csv(population_path, index=False, encoding="utf-8-sig")
    manifest = pd.DataFrame(
        {
            "unit_code": ["110000", "130000"],
            "unit_name": ["北京市", "河北省"],
            "unit_type": ["province_level_unit", "province_level_unit"],
            "unit_norm": ["北京市", "河北省"],
        }
    )

    population = load_province_population_lookup(population_path, manifest)
    reference = build_province_reference(population)
    params = build_province_city_params(reference, effective_density_value=1.0)
    coverage = build_source_coverage(params)

    assert params["city_code"].tolist() == ["110000", "130000"]
    assert params["population_counts"].tolist() == [21_830_000.0, 73_780_000.0]
    assert params["effective_density"].tolist() == [1.0, 1.0]
    assert params["city_name_model"].tolist() == ["北京市 (北京市)", "河北省 (河北省)"]
    assert abs(params["populations"].sum() - 1.0) < 1e-12
    assert coverage["has_mobility"].all()
    assert coverage["has_population"].all()
    assert not coverage["has_coordinate"].any()
    assert not coverage["has_yearbook"].any()
    assert coverage["has_population_yearbook"].all()
