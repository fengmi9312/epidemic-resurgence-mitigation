"""Tests for deterministic complete-to-smoke profile derivation."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from data_pipeline.preprocessing.build_spatial_mixing_inputs import derive_smoke
from src.data_loaders import SpatialMixingInputs


def test_smoke_profile_selects_top_population_and_renormalizes_residence():
    cities = pd.DataFrame(
        {
            "city_index": [0, 1, 2],
            "city_code": ["110000", "120000", "130100"],
            "city_name_zh": ["北京", "天津", "石家庄"],
            "city_name_model": ["Beijing (Beijing)", "Tianjin (Tianjin)", "Shijiazhuang (Hebei)"],
            "population_counts": [60.0, 20.0, 40.0],
            "populations": [0.5, 1 / 6, 1 / 3],
            "effective_density": [1.0, 1.5, 0.8],
        }
    )
    residence = np.array([[0.8, 0.1, 0.1], [0.1, 0.8, 0.1], [0.1, 0.1, 0.8]])
    data = SpatialMixingInputs(
        residence=residence,
        population_counts=cities["population_counts"].to_numpy(),
        populations=cities["populations"].to_numpy(),
        effective_density=cities["effective_density"].to_numpy(),
        contacts=np.eye(3), city_codes=cities["city_code"].to_numpy(),
        city_names=cities["city_name_model"].to_numpy(), city_names_zh=cities["city_name_zh"].to_numpy(),
        cities=cities, metadata={}, source_path=Path("synthetic.xlsx"),
    )

    smoke = derive_smoke(data, 2)

    assert smoke["cities"]["city_code"].tolist() == ["110000", "130100"]
    np.testing.assert_allclose(smoke["residence"].sum(axis=0), np.ones(2))
    np.testing.assert_allclose(smoke["cities"]["retained_residence_share"], [0.9, 0.9])
    np.testing.assert_allclose(smoke["contacts"], smoke["contacts"].T)
