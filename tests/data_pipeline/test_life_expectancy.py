from __future__ import annotations

from io import BytesIO
import hashlib
import json

import numpy as np
from openpyxl import Workbook
import pandas as pd

from data_pipeline.acquisition import acquire_life_expectancy as acquisition
from data_pipeline.preprocessing import build_life_expectancy_yll as preprocessing


def _taiwan_workbook_bytes() -> bytes:
    workbook = Workbook()
    sheet = workbook.active
    for row, label in enumerate(("0M", "1M", "2M", "3M", "6M"), start=6):
        sheet.cell(row=row, column=1, value=label)
        sheet.cell(row=row, column=7, value=81.0)
    for age in range(85):
        row = 11 + age
        sheet.cell(row=row, column=1, value=age)
        sheet.cell(row=row, column=7, value=81.0 - 0.8 * age)
    sheet.cell(row=102, column=1, value="85+")
    sheet.cell(row=102, column=7, value=13.0)
    payload = BytesIO()
    workbook.save(payload)
    workbook.close()
    return payload.getvalue()


def _who_rows(country_code: str = "AAA") -> list[dict[str, object]]:
    return [
        {"IndicatorCode": acquisition.WHO_INDICATOR_CODE, "SpatialDim": country_code, "TimeDim": 2019, "Dim1": "SEX_BTSX", "Dim2": age_code, "NumericValue": 82.0 - 0.85 * age}
        for age_code, age in preprocessing.WHO_AGE_ANCHORS.items()
    ]


class FakeResponse:
    def __init__(self, url: str, payload: bytes, content_type: str):
        self.url = url
        self.payload = payload
        self.status_code = 200
        self.headers = {"Content-Type": content_type}

    def raise_for_status(self) -> None:
        return None

    def iter_content(self, chunk_size: int):
        yield self.payload

    def close(self) -> None:
        return None


class FakeSession:
    def __init__(self, payloads: dict[str, tuple[bytes, str]]):
        self.payloads = payloads

    def get(self, url: str, **kwargs) -> FakeResponse:
        payload, content_type = self.payloads[url]
        return FakeResponse(url, payload, content_type)


def test_life_expectancy_acquisition_validates_and_publishes(monkeypatch, tmp_path):
    life_payload = json.dumps({"value": _who_rows()}, separators=(",", ":")).encode()
    country_payload = json.dumps({"value": [{"Code": "AAA", "Title": "Alpha"}]}, separators=(",", ":")).encode()
    taiwan_payload = _taiwan_workbook_bytes()
    hong_kong_payload = b"%PDF-1.4\nsynthetic test PDF\n%%EOF\n"
    monkeypatch.setattr(acquisition, "RAW_DATA_ROOT", tmp_path / "raw")
    monkeypatch.setattr(acquisition, "EXPECTED_WHO_LIFE_SHA256", acquisition._canonical_rows_sha256(_who_rows()))
    monkeypatch.setattr(acquisition, "EXPECTED_WHO_COUNTRY_SHA256", acquisition._canonical_rows_sha256([{"Code": "AAA", "Title": "Alpha"}]))
    monkeypatch.setattr(acquisition, "EXPECTED_TAIWAN_SHA256", hashlib.sha256(taiwan_payload).hexdigest())
    monkeypatch.setattr(acquisition, "EXPECTED_HONG_KONG_SHA256", hashlib.sha256(hong_kong_payload).hexdigest())
    monkeypatch.setattr(acquisition, "EXPECTED_WHO_ROW_COUNT", 19)
    monkeypatch.setattr(acquisition, "EXPECTED_WHO_COUNTRY_COUNT", 1)
    session = FakeSession({
        acquisition.WHO_LIFE_URL: (life_payload, "application/json"),
        acquisition.WHO_COUNTRY_URL: (country_payload, "application/json"),
        acquisition.TAIWAN_MOI_OFFICIAL_URL: (taiwan_payload, "application/vnd.openxmlformats-officedocument.spreadsheetml.sheet"),
        acquisition.HONG_KONG_CENSTATD_OFFICIAL_URL: (hong_kong_payload, "application/pdf"),
    })

    target, metadata = acquisition.acquire_life_expectancy(session=session)

    assert (target / acquisition.WHO_LIFE_FILENAME).read_bytes() == life_payload
    assert (target / acquisition.TAIWAN_FILENAME).read_bytes() == taiwan_payload
    assert (target / "_SUCCESS").exists()
    assert metadata["validation"]["who_row_count"] == 19
    assert not list(acquisition.RAW_DATA_ROOT.glob(".life_expectancy.partial-*"))


def test_country_mapping_uses_who_and_taiwan_fallback(tmp_path):
    who_life = tmp_path / "life.json"
    who_country = tmp_path / "countries.json"
    taiwan = tmp_path / "taiwan.xlsx"
    who_life.write_text(json.dumps({"value": _who_rows()}), encoding="utf-8")
    who_country.write_text(json.dumps({"value": [{"Code": "AAA", "Title": "Alpha"}]}), encoding="utf-8")
    taiwan.write_bytes(_taiwan_workbook_bytes())
    regions = pd.DataFrame({"region_code": ["001", "158"], "region_name": ["Alpha", "China, Taiwan Province of China"]})

    anchors = preprocessing.build_country_life_anchors(who_life, who_country, taiwan, tmp_path / "unused.pdf", regions)

    assert len(anchors) == 38
    assert anchors.loc[anchors["region_code"].eq("001"), "life_table_country_code"].unique().tolist() == ["AAA"]
    assert anchors.loc[anchors["region_code"].eq("158"), "life_table_country_code"].unique().tolist() == ["TWN"]
    assert anchors.groupby("region_code")["anchor_age_years"].apply(list).tolist() == [list(preprocessing.WHO_AGE_ANCHORS.values())] * 2


def test_yll_weights_preserve_open_age_and_population_weighted_model_contract():
    anchors = pd.DataFrame([
        {"region_code": "001", "region_name": "Alpha", "life_table_source": "test", "life_table_country_code": "AAA", "source_age_group": code, "anchor_age_years": age, "remaining_life_expectancy_years": 82.0 - 0.85 * age}
        for code, age in preprocessing.WHO_AGE_ANCHORS.items()
    ])
    population = np.arange(1.0, 22.0) * 1000.0
    ifr = np.linspace(0.001, 0.021, 21)
    ifr_frame = pd.DataFrame({"age_group": preprocessing.WPP_AGE_LABELS, "ifr_fraction": ifr})

    wpp, model = preprocessing.build_yll_weights(anchors, {"001": population}, ifr_frame)

    old = wpp.iloc[-1]
    expected_old_ifr = np.dot(population[17:], ifr[17:]) / population[17:].sum()
    assert old["age_group"] == "85+"
    assert old["population_count"] == population[17:].sum()
    assert np.isclose(old["ifr_fraction"], expected_old_ifr)
    assert old["remaining_life_expectancy_years"] == anchors.iloc[-1]["remaining_life_expectancy_years"]
    assert np.allclose(wpp["expected_yll_per_infection_years"], wpp["ifr_fraction"] * wpp["remaining_life_expectancy_years"])
    assert model.iloc[-1]["population_count"] == population[14:].sum()
    assert np.allclose(model["expected_yll_per_death_years"], model["expected_yll_per_infection_years"] / model["ifr_fraction"])
