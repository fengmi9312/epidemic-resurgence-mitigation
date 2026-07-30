import csv
from io import BytesIO
import json

from PIL import Image
import pytest
import requests

from data_pipeline.acquisition import acquire_baidu_province_migration
from data_pipeline.acquisition import acquire_nbs_province_population as nbs


def make_jpeg(size=(2, 3)):
    buffer = BytesIO()
    Image.new("RGB", size, color=(255, 255, 255)).save(buffer, format="JPEG")
    return buffer.getvalue()


def test_population_registry_has_exact_31_unit_coverage_and_expected_totals():
    validation = nbs.validate_population_records()
    baidu_units = acquire_baidu_province_migration.build_mainland_province_units()
    expected_population_by_code = {
        "110000": 2183,
        "120000": 1364,
        "130000": 7378,
        "140000": 3446,
        "150000": 2388,
        "210000": 4155,
        "220000": 2317,
        "230000": 3029,
        "310000": 2480,
        "320000": 8526,
        "330000": 6670,
        "340000": 6123,
        "350000": 4193,
        "360000": 4502,
        "370000": 10080,
        "410000": 9785,
        "420000": 5834,
        "430000": 6539,
        "440000": 12780,
        "450000": 5013,
        "460000": 1048,
        "500000": 3190,
        "510000": 8364,
        "520000": 3860,
        "530000": 4655,
        "540000": 370,
        "610000": 3953,
        "620000": 2458,
        "630000": 593,
        "640000": 729,
        "650000": 2623,
    }

    assert validation["actual_unit_count"] == 31
    assert validation["province_sum_wan"] == 140628
    assert validation["national_total_wan"] == 140828
    assert validation["national_minus_province_sum_wan"] == 200
    assert validation["province_rows_include_active_servicemen"] is False
    assert {record.province_code for record in nbs.PROVINCE_POPULATIONS} == {
        unit["unit_code"] for unit in baidu_units
    }
    assert {
        record.province_code: record.province_name_zh
        for record in nbs.PROVINCE_POPULATIONS
    } == {unit["unit_code"]: unit["unit_name"] for unit in baidu_units}
    assert {
        record.province_code: record.resident_population_wan
        for record in nbs.PROVINCE_POPULATIONS
    } == expected_population_by_code


def test_population_rows_keep_source_precision_and_province_scope():
    rows = nbs.build_population_rows()

    assert rows[0]["province_code"] == "110000"
    assert rows[0]["province_name_source"] == "北京"
    assert rows[0]["province_name_zh"] == "北京市"
    assert rows[0]["resident_population_wan"] == 2183
    assert rows[-1]["province_name_zh"] == "新疆维吾尔自治区"
    assert all(row["reference_year"] == 2024 for row in rows)
    assert all(row["unit_source"] == "万人" for row in rows)
    assert all(row["includes_active_servicemen"] is False for row in rows)


def test_validate_population_records_rejects_duplicate_codes():
    records = tuple(list(nbs.PROVINCE_POPULATIONS[:-1]) + [nbs.PROVINCE_POPULATIONS[0]])

    with pytest.raises(ValueError, match="unique"):
        nbs.validate_population_records(records)


def test_download_falls_back_to_archived_official_image():
    payload = make_jpeg()

    class FakeResponse:
        status_code = 200
        content = payload
        headers = {"Content-Type": "image/jpeg"}

        def raise_for_status(self):
            return None

    class FakeSession:
        def __init__(self):
            self.calls = []

        def get(self, url, headers, timeout):
            self.calls.append((url, headers, timeout))
            if len(self.calls) == 1:
                raise requests.ConnectionError("origin unavailable")
            return FakeResponse()

    session = FakeSession()
    result, receipt = nbs.download_official_table_image(
        session=session,
        expected_sha256=None,
        expected_dimensions=(2, 3),
    )

    assert result == payload
    assert [attempt["status"] for attempt in receipt["attempts"]] == [
        "failed",
        "succeeded",
    ]
    assert receipt["source_kind"] == "internet_archive_official_snapshot"
    assert receipt["retrieval_url"] == nbs.WAYBACK_TABLE_URL


def test_publish_snapshot_writes_auditable_atomic_bundle(monkeypatch, tmp_path):
    raw_root = tmp_path / "data_assets" / "raw"
    raw_root.mkdir(parents=True)
    monkeypatch.setattr(nbs, "RAW_DATA_ROOT", raw_root)
    target = raw_root / "snapshot"
    payload = make_jpeg()
    retrieval = {
        "retrieval_url": "https://example.test/source.jpg",
        "source_kind": "test",
        "attempts": [{"status": "succeeded"}],
    }

    published, metadata = nbs.publish_snapshot(
        target,
        payload,
        retrieval,
        expected_sha256=None,
        expected_dimensions=(2, 3),
    )

    assert published == target.resolve()
    assert (published / "source_table_C02-05.jpg").read_bytes() == payload
    assert (published / "_SUCCESS").exists()
    assert metadata["status"] == "completed"
    assert metadata["normalized_csv"]["row_count"] == 31

    with open(published / "province_population.csv", encoding="utf-8-sig", newline="") as handle:
        rows = list(csv.DictReader(handle))
    assert len(rows) == 31
    assert rows[0]["province_code"] == "110000"
    assert rows[-1]["province_code"] == "650000"

    with open(published / "acquisition_metadata.json", encoding="utf-8") as handle:
        saved_metadata = json.load(handle)
    assert saved_metadata["source_table_id"] == "2-5"
    assert saved_metadata["validation"]["national_minus_province_sum_wan"] == 200
    assert not list(raw_root.glob(".snapshot.partial-*"))


def test_publish_snapshot_removes_staging_directory_after_failure(monkeypatch, tmp_path):
    raw_root = tmp_path / "data_assets" / "raw"
    raw_root.mkdir(parents=True)
    monkeypatch.setattr(nbs, "RAW_DATA_ROOT", raw_root)

    def fail_while_writing(*args, **kwargs):
        raise RuntimeError("simulated write failure")

    monkeypatch.setattr(nbs, "write_staging_bundle", fail_while_writing)
    with pytest.raises(RuntimeError, match="simulated write failure"):
        nbs.publish_snapshot(
            raw_root / "snapshot",
            make_jpeg(),
            {"retrieval_url": "https://example.test/source.jpg"},
            expected_sha256=None,
            expected_dimensions=(2, 3),
        )

    assert not (raw_root / "snapshot").exists()
    assert not list(raw_root.glob(".snapshot.partial-*"))


def test_output_path_must_be_new_and_below_raw_root(monkeypatch, tmp_path):
    raw_root = tmp_path / "data_assets" / "raw"
    raw_root.mkdir(parents=True)
    monkeypatch.setattr(nbs, "RAW_DATA_ROOT", raw_root)

    assert nbs.resolve_output_dir(raw_root / "new") == (raw_root / "new").resolve()
    with pytest.raises(ValueError):
        nbs.resolve_output_dir(raw_root)
    with pytest.raises(ValueError):
        nbs.resolve_output_dir(tmp_path / "outside")

    existing = raw_root / "existing"
    existing.mkdir()
    with pytest.raises(FileExistsError):
        nbs.resolve_output_dir(existing)


def test_source_image_hash_mismatch_requires_review():
    with pytest.raises(ValueError, match="hash changed"):
        nbs.validate_source_image(
            make_jpeg(),
            expected_sha256="0" * 64,
            expected_dimensions=(2, 3),
        )
