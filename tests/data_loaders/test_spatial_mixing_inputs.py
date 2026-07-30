"""Tests for processed spatial-mixing input workbook loading."""

from __future__ import annotations

import numpy as np
import pandas as pd

from data_pipeline.preprocessing.build_spatial_mixing_inputs import write_spatial_mixing_workbook
from src.data_loaders import load_spatial_mixing_inputs


def test_workbook_round_trip_preserves_aligned_model_inputs(tmp_path):
    cities = pd.DataFrame(
        {
            "city_code": ["110000", "120000"],
            "city_name_zh": ["北京市", "天津市"],
            "city_name_model": ["Beijing (Beijing)", "Tianjin (Tianjin)"],
            "population_counts": [60.0, 40.0],
            "populations": [0.6, 0.4],
            "effective_density": [1.0, 1.5],
            "retained_residence_share": [1.0, 1.0],
        }
    )
    residence = np.array([[0.8, 0.2], [0.2, 0.8]])
    populations = cities["populations"].to_numpy()
    density = cities["effective_density"].to_numpy()
    present = residence @ populations
    contacts = residence.T @ ((density / present)[:, None] * residence)
    workbook = tmp_path / "complete.xlsx"
    metadata = tmp_path / "complete.metadata.json"
    write_spatial_mixing_workbook(
        workbook_path=workbook,
        metadata_path=metadata,
        cities=cities,
        residence=residence,
        contacts=contacts,
        observed_pairs=pd.DataFrame(),
        probability_checks=pd.DataFrame(),
        metadata={"profile": "complete", "schema_version": "1.0"},
        overwrite=False,
    )

    loaded = load_spatial_mixing_inputs(workbook)

    assert loaded.n_groups == 2
    assert loaded.city_codes.tolist() == ["110000", "120000"]
    np.testing.assert_allclose(loaded.residence, residence)
    np.testing.assert_allclose(loaded.contacts, contacts)
    assert loaded.metadata["profile"] == "complete"
