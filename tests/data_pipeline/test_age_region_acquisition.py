from __future__ import annotations

from io import BytesIO
import json
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile

import pytest
import requests

from data_pipeline.acquisition import acquire_age_region_inputs as acquisition


def make_xlsx_payload(label: str) -> bytes:
    buffer = BytesIO()
    with ZipFile(buffer, "w", compression=ZIP_DEFLATED) as workbook:
        workbook.writestr("[Content_Types].xml", f"<Types>{label}</Types>")
    return buffer.getvalue()


def make_contact_archive(payloads: dict[str, bytes], *, missing: str | None = None, duplicate: str | None = None) -> bytes:
    buffer = BytesIO()
    with ZipFile(buffer, "w", compression=ZIP_DEFLATED) as archive:
        for filename, payload in payloads.items():
            if filename != missing:
                archive.writestr(f"contact_matrices_152_countries/{filename}", payload)
        if duplicate is not None:
            archive.writestr(f"duplicate/{duplicate}", payloads[duplicate])
        archive.writestr("contact_matrices_152_countries/unused_notes.txt", "not a model input")
        archive.writestr("contact_matrices_152_countries/unused.xlsx", make_xlsx_payload("unused"))
    return buffer.getvalue()


class FakeResponse:
    def __init__(self, url: str, payload: bytes, status_code: int = 200):
        self.url = url
        self.payload = payload
        self.status_code = status_code
        self.headers = {"Content-Type": "application/octet-stream"}
        self.closed = False

    def raise_for_status(self) -> None:
        if self.status_code >= 400:
            raise requests.HTTPError(f"status {self.status_code}")

    def iter_content(self, chunk_size: int):
        for start in range(0, len(self.payload), chunk_size):
            yield self.payload[start : start + chunk_size]

    def close(self) -> None:
        self.closed = True


class FakeSession:
    def __init__(self, payloads: dict[str, bytes | int | BaseException]):
        self.payloads = payloads
        self.calls: list[str] = []

    def get(self, url: str, **kwargs) -> FakeResponse:
        self.calls.append(url)
        if url not in self.payloads:
            raise requests.ConnectionError(f"No fake payload for {url}")
        result = self.payloads[url]
        if isinstance(result, BaseException):
            raise result
        if isinstance(result, int):
            return FakeResponse(url, b"", status_code=result)
        return FakeResponse(url, result)


@pytest.fixture
def fake_sources(monkeypatch, tmp_path):
    contact_payloads = {
        filename: make_xlsx_payload(filename)
        for filename in acquisition.EXPECTED_CONTACT_SHA256
    }
    contact_hashes = {
        filename: acquisition.sha256_bytes(payload)
        for filename, payload in contact_payloads.items()
    }
    population_payload = make_xlsx_payload("WPP 2019 population")
    monkeypatch.setattr(acquisition, "RAW_DATA_ROOT", tmp_path / "data_assets" / "raw")
    monkeypatch.setattr(acquisition, "EXPECTED_CONTACT_SHA256", contact_hashes)
    monkeypatch.setattr(acquisition, "EXPECTED_POPULATION_SHA256", acquisition.sha256_bytes(population_payload))
    return contact_payloads, population_payload


def test_acquisition_publishes_only_pinned_inputs_with_receipts(fake_sources):
    contact_payloads, population_payload = fake_sources
    contact_archive = make_contact_archive(contact_payloads)
    session = FakeSession(
        {
            acquisition.PREM_DOWNLOAD_URL: contact_archive,
            acquisition.WPP_LEGACY_WORKBOOK_URL: population_payload,
        }
    )

    contact_dir, population_dir, contact_metadata, population_metadata = acquisition.acquire_age_region_inputs(session=session)

    workbook_dir = contact_dir / acquisition.CONTACT_WORKBOOK_DIRNAME
    assert sorted(path.name for path in workbook_dir.iterdir()) == sorted(contact_payloads)
    assert (contact_dir / acquisition.CONTACT_ARCHIVE_FILENAME).read_bytes() == contact_archive
    assert (population_dir / acquisition.POPULATION_WORKBOOK_FILENAME).read_bytes() == population_payload
    assert (contact_dir / "_SUCCESS").exists()
    assert (population_dir / "_SUCCESS").exists()
    assert contact_metadata["validation"]["actual_workbook_count"] == len(contact_payloads)
    assert population_metadata["downstream_preprocessing_reference_year"] == 2015
    assert json.loads((contact_dir / "acquisition_metadata.json").read_text(encoding="utf-8"))["validation"]["status"] == "passed"
    assert json.loads((population_dir / "acquisition_metadata.json").read_text(encoding="utf-8"))["validation"]["status"] == "passed"
    assert not list(acquisition.RAW_DATA_ROOT.glob(".age_region_inputs.partial-*"))


def test_contact_archive_rejects_missing_required_workbook(fake_sources, tmp_path):
    contact_payloads, _ = fake_sources
    missing = next(iter(contact_payloads))
    archive_path = tmp_path / "missing.zip"
    archive_path.write_bytes(make_contact_archive(contact_payloads, missing=missing))

    with pytest.raises(ValueError, match="missing required workbooks"):
        acquisition.inspect_contact_archive(archive_path)


def test_contact_archive_rejects_duplicate_required_basename(fake_sources, tmp_path):
    contact_payloads, _ = fake_sources
    duplicate = next(iter(contact_payloads))
    archive_path = tmp_path / "duplicate.zip"
    archive_path.write_bytes(make_contact_archive(contact_payloads, duplicate=duplicate))

    with pytest.raises(ValueError, match="duplicate workbook basename"):
        acquisition.inspect_contact_archive(archive_path)


def test_contact_archive_rejects_hash_mismatch(fake_sources, tmp_path):
    contact_payloads, _ = fake_sources
    filename = next(iter(contact_payloads))
    contact_payloads[filename] = make_xlsx_payload("changed upstream content")
    archive_path = tmp_path / "changed.zip"
    archive_path.write_bytes(make_contact_archive(contact_payloads))

    with pytest.raises(ValueError, match="hash mismatch"):
        acquisition.inspect_contact_archive(archive_path)


def test_failed_acquisition_removes_staging_and_publishes_nothing(fake_sources):
    contact_payloads, population_payload = fake_sources
    missing = next(iter(contact_payloads))
    invalid_archive = make_contact_archive(contact_payloads, missing=missing)
    session = FakeSession(
        {
            acquisition.PREM_DOWNLOAD_URL: invalid_archive,
            acquisition.PREM_DATASET_DOI: invalid_archive,
            acquisition.WPP_LEGACY_WORKBOOK_URL: population_payload,
        }
    )

    with pytest.raises(RuntimeError, match="All source downloads failed"):
        acquisition.acquire_age_region_inputs(session=session)

    assert not acquisition.contact_dataset_dir().exists()
    assert not acquisition.population_dataset_dir().exists()
    assert not list(acquisition.RAW_DATA_ROOT.glob(".age_region_inputs.partial-*"))


def test_wpp_download_falls_back_to_archived_official_snapshot(fake_sources, tmp_path):
    _, population_payload = fake_sources
    session = FakeSession(
        {
            acquisition.WPP_LEGACY_WORKBOOK_URL: 404,
            acquisition.WPP_ARCHIVED_OFFICIAL_WORKBOOK_URL: population_payload,
        }
    )
    destination = tmp_path / acquisition.POPULATION_WORKBOOK_FILENAME

    receipt = acquisition.download_verified(acquisition.WPP_SOURCE_CANDIDATES, destination, acquisition.validate_population_workbook, session=session)

    assert destination.read_bytes() == population_payload
    assert receipt["source_kind"] == "internet_archive_official_un_snapshot"
    assert [attempt["status"] for attempt in receipt["attempts"]] == ["failed", "succeeded"]
    assert session.calls == [acquisition.WPP_LEGACY_WORKBOOK_URL, acquisition.WPP_ARCHIVED_OFFICIAL_WORKBOOK_URL]


def test_second_dataset_publish_failure_rolls_back_first_dataset(fake_sources, monkeypatch):
    contact_payloads, population_payload = fake_sources
    session = FakeSession(
        {
            acquisition.PREM_DOWNLOAD_URL: make_contact_archive(contact_payloads),
            acquisition.WPP_LEGACY_WORKBOOK_URL: population_payload,
        }
    )
    original_replace = Path.replace
    replace_count = 0

    def fail_second_replace(self, target):
        nonlocal replace_count
        replace_count += 1
        if replace_count == 2:
            raise OSError("simulated population publish failure")
        return original_replace(self, target)

    monkeypatch.setattr(Path, "replace", fail_second_replace)

    with pytest.raises(OSError, match="simulated population publish failure"):
        acquisition.acquire_age_region_inputs(session=session)

    assert not acquisition.contact_dataset_dir().exists()
    assert not acquisition.population_dataset_dir().exists()
    assert not list(acquisition.RAW_DATA_ROOT.glob(".age_region_inputs.partial-*"))
    assert not (acquisition.RAW_DATA_ROOT / acquisition.ACQUISITION_LOCK_FILENAME).exists()


def test_existing_raw_directory_is_never_overwritten(fake_sources):
    contact_dir = acquisition.contact_dataset_dir()
    contact_dir.mkdir(parents=True)
    sentinel = contact_dir / "keep.txt"
    sentinel.write_text("existing raw data", encoding="utf-8")
    session = FakeSession({})

    with pytest.raises(FileExistsError, match="Refusing to overwrite"):
        acquisition.acquire_age_region_inputs(session=session)

    assert sentinel.read_text(encoding="utf-8") == "existing raw data"
    assert session.calls == []
    assert not (acquisition.RAW_DATA_ROOT / acquisition.ACQUISITION_LOCK_FILENAME).exists()
