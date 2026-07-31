from __future__ import annotations

import hashlib

import numpy as np
import pytest

from data_pipeline.acquisition import acquire_infection_fatality_rate as acquisition
from data_pipeline.preprocessing import build_infection_fatality_rate as preprocessing


def source_xml() -> bytes:
    return b'''<?xml version="1.0" encoding="UTF-8"?>
<article><front><article-meta>
<article-id pub-id-type="pmcid">PMC7721859</article-id>
<article-id pub-id-type="doi">10.1007/s10654-020-00698-1</article-id>
<title-group><article-title>Assessing the age specificity of infection fatality rates for COVID-19: systematic review, meta-analysis, and public policy implications</article-title></title-group>
</article-meta></front><body>
<disp-formula id="Equa"><math><mrow>log10IFR=-3.27+0.0524*age</mrow></math></disp-formula>
<p>The relationship is evident across all ages from 5 to 95 years.</p>
</body></article>'''


class FakeResponse:
    def __init__(self, payload: bytes):
        self.payload = payload
        self.url = acquisition.SOURCE_URL
        self.status_code = 200
        self.headers = {"Content-Type": "application/xml"}

    def raise_for_status(self) -> None:
        return None

    def iter_content(self, chunk_size: int):
        yield self.payload

    def close(self) -> None:
        return None


class FakeSession:
    def __init__(self, payload: bytes):
        self.payload = payload

    def get(self, url: str, **kwargs) -> FakeResponse:
        assert url == acquisition.SOURCE_URL
        return FakeResponse(self.payload)


def test_ifr_acquisition_validates_and_atomically_publishes(monkeypatch, tmp_path):
    payload = source_xml()
    monkeypatch.setattr(acquisition, "RAW_DATA_ROOT", tmp_path / "data_assets" / "raw")
    monkeypatch.setattr(acquisition, "EXPECTED_SOURCE_SHA256", hashlib.sha256(payload).hexdigest())

    target, metadata = acquisition.acquire_infection_fatality_rate(session=FakeSession(payload))

    assert (target / acquisition.SOURCE_FILENAME).read_bytes() == payload
    assert (target / "_SUCCESS").exists()
    assert metadata["model_specification"]["log10_ifr_percent_intercept"] == -3.27
    assert metadata["model_specification"]["reported_max_age_years"] == 95
    assert not list(acquisition.RAW_DATA_ROOT.glob(".infection_fatality_rate.partial-*"))


def test_ifr_acquisition_rejects_hash_mismatch(monkeypatch, tmp_path):
    payload = source_xml()
    monkeypatch.setattr(acquisition, "RAW_DATA_ROOT", tmp_path / "data_assets" / "raw")
    monkeypatch.setattr(acquisition, "EXPECTED_SOURCE_SHA256", "0" * 64)

    with pytest.raises(ValueError, match="hash mismatch"):
        acquisition.acquire_infection_fatality_rate(session=FakeSession(payload))

    assert not acquisition.dataset_dir().exists()
    assert not list(acquisition.RAW_DATA_ROOT.glob(".infection_fatality_rate.partial-*"))


def test_ifr_preprocessing_builds_integer_and_wpp_curves(tmp_path):
    source = tmp_path / "source.xml"
    source.write_bytes(source_xml())
    config = {
        "dataset": {"name": "test_ifr", "schema_version": "1.0", "version": "v1"},
        "processing": {
            "log10_ifr_percent_intercept": -3.27,
            "log10_ifr_percent_age_slope": 0.0524,
            "reported_min_age_years": 5,
            "reported_max_age_years": 95,
        },
    }

    integer_curve, wpp_curve, metadata = preprocessing.build_ifr_curves(source, config)

    assert integer_curve["age_years"].tolist() == list(range(5, 96))
    assert wpp_curve["age_group"].tolist() == list(preprocessing.WPP_AGE_LABELS)
    assert wpp_curve.iloc[0]["evaluation_age_years"] == 5.0
    assert wpp_curve.iloc[-1]["evaluation_age_years"] == 95.0
    assert np.all(np.diff(integer_curve["ifr_fraction"]) > 0.0)
    assert metadata["formula"] == "log10(IFR_percent) = -3.27 + 0.0524 * age"
