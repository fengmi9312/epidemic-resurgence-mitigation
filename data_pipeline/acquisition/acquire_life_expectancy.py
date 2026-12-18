"""Acquire pinned 2019 period-life-expectancy inputs used for YLL weights."""

from __future__ import annotations

import argparse
from contextlib import contextmanager
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import shutil
from typing import Any
from uuid import uuid4
from zipfile import is_zipfile

from openpyxl import load_workbook
import requests

from data_pipeline.acquisition.acquire_age_region_inputs import SourceCandidate, download_verified
from data_pipeline.file_ops import sha256_file


PROJECT_ROOT = Path(__file__).resolve().parents[2]
RAW_DATA_ROOT = PROJECT_ROOT / "data_assets" / "raw"
DATASET_DIRNAME = "life_expectancy"
ACQUISITION_LOCK_FILENAME = ".life_expectancy.acquire.lock"

WHO_INDICATOR_CODE = "LIFE_0000000035"
WHO_LIFE_URL = "https://ghoapi.azureedge.net/api/LIFE_0000000035?$filter=TimeDim%20eq%202019%20and%20Dim1%20eq%20%27SEX_BTSX%27&$count=true"
WHO_COUNTRY_URL = "https://ghoapi.azureedge.net/api/DIMENSION/COUNTRY/DimensionValues"
TAIWAN_MOI_OFFICIAL_URL = "https://ws.moi.gov.tw/Download.ashx?u=LzAwMS9VcGxvYWQvT2xkRmlsZS9zaXRlX25vZGVfZmlsZS84OTk0LzEwOOW5tOWFqOWci3dlYi54bHN4&n=MTA45bm05YWo5ZyLd2ViLnhsc3g%3D&icon=..xlsx"
TAIWAN_MOI_ARCHIVE_URL = "https://web.archive.org/web/20210617213543id_/https://ws.moi.gov.tw/Download.ashx?u=LzAwMS9VcGxvYWQvT2xkRmlsZS9zaXRlX25vZGVfZmlsZS84OTk0LzEwOOW5tOWFqOWci3dlYi54bHN4%26n=MTA45bm05YWo5ZyLd2ViLnhsc3g%253D%26icon=..xlsx"
HONG_KONG_CENSTATD_OFFICIAL_URL = "https://www.censtatd.gov.hk/en/data/stat_report/product/B1120016/att/B1120016082020XXXXB0100.pdf"
HONG_KONG_CENSTATD_ARCHIVE_URL = "https://web.archive.org/web/20220207211253id_/https://www.censtatd.gov.hk/en/data/stat_report/product/B1120016/att/B1120016082020XXXXB0100.pdf"

WHO_LIFE_FILENAME = "who_gho_life_expectancy_2019_both_sexes.json"
WHO_COUNTRY_FILENAME = "who_gho_country_dimension_values.json"
TAIWAN_FILENAME = "taiwan_moi_life_table_2019.xlsx"
HONG_KONG_FILENAME = "hong_kong_censtatd_life_tables_2014_2069.pdf"
EXPECTED_WHO_LIFE_SHA256 = "1f5dc1dd1134230a441b42b2144818a2ad72ac22e9719fc3fc2bd5ccce5e215d"
EXPECTED_WHO_COUNTRY_SHA256 = "987b54e4da3fdccc13c36f765bbf7deaec17aecba7e3627367bda93cc14e4dd7"
EXPECTED_TAIWAN_SHA256 = "a4ebb81179744b5389d936446e33d0459e65d863ddb190218bcb62acdc421e06"
EXPECTED_HONG_KONG_SHA256 = "ea771156e6e8e7489b6782038ea207a3d2774deee68f0571b8a86984769b74a3"
EXPECTED_WHO_ROW_COUNT = 3724
EXPECTED_WHO_COUNTRY_COUNT = 196
EXPECTED_WHO_AGE_GROUP_COUNT = 19

WHO_LIFE_SOURCES = (SourceCandidate("who_gho_odata_api", WHO_LIFE_URL),)
WHO_COUNTRY_SOURCES = (SourceCandidate("who_gho_odata_api", WHO_COUNTRY_URL),)
TAIWAN_SOURCES = (
    SourceCandidate("taiwan_moi_official", TAIWAN_MOI_OFFICIAL_URL),
    SourceCandidate("internet_archive_taiwan_moi_snapshot", TAIWAN_MOI_ARCHIVE_URL),
)
HONG_KONG_SOURCES = (
    SourceCandidate("hong_kong_censtatd_official", HONG_KONG_CENSTATD_OFFICIAL_URL),
    SourceCandidate("internet_archive_hong_kong_censtatd_snapshot", HONG_KONG_CENSTATD_ARCHIVE_URL),
)


def dataset_dir() -> Path:
    return RAW_DATA_ROOT / DATASET_DIRNAME


def _load_odata_rows(path: Path) -> list[dict[str, Any]]:
    try:
        payload = json.loads(path.read_text(encoding="utf-8-sig"))
    except (UnicodeDecodeError, json.JSONDecodeError) as exc:
        raise ValueError(f"WHO payload is not valid JSON: {path}") from exc
    rows = payload.get("value") if isinstance(payload, dict) else None
    if not isinstance(rows, list) or not all(isinstance(row, dict) for row in rows):
        raise ValueError(f"WHO payload does not contain an OData value array: {path}")
    return rows


def _canonical_rows_sha256(rows: list[dict[str, Any]]) -> str:
    payload = json.dumps(rows, ensure_ascii=False, sort_keys=True, separators=(",", ":")).encode("utf-8")
    return hashlib.sha256(payload).hexdigest()


def validate_who_life_json(path: Path) -> None:
    rows = _load_odata_rows(path)
    actual_hash = _canonical_rows_sha256(rows)
    if actual_hash != EXPECTED_WHO_LIFE_SHA256:
        raise ValueError(f"WHO life-expectancy content hash mismatch: expected {EXPECTED_WHO_LIFE_SHA256}, got {actual_hash}")
    if len(rows) != EXPECTED_WHO_ROW_COUNT:
        raise ValueError(f"Unexpected WHO life-expectancy row count: {len(rows)}")
    countries = {str(row.get("SpatialDim")) for row in rows}
    age_groups = {str(row.get("Dim2")) for row in rows}
    if len(countries) != EXPECTED_WHO_COUNTRY_COUNT or len(age_groups) != EXPECTED_WHO_AGE_GROUP_COUNT:
        raise ValueError("Unexpected WHO country or age-group coverage")
    if any(row.get("IndicatorCode") != WHO_INDICATOR_CODE or row.get("TimeDim") != 2019 or row.get("Dim1") != "SEX_BTSX" for row in rows):
        raise ValueError("WHO payload does not match the pinned indicator/year/sex query")
    if any(not isinstance(row.get("NumericValue"), (int, float)) or float(row["NumericValue"]) <= 0.0 for row in rows):
        raise ValueError("WHO remaining-life-expectancy values must be positive numbers")


def validate_who_country_json(path: Path) -> None:
    rows = _load_odata_rows(path)
    actual_hash = _canonical_rows_sha256(rows)
    if actual_hash != EXPECTED_WHO_COUNTRY_SHA256:
        raise ValueError(f"WHO country-dimension content hash mismatch: expected {EXPECTED_WHO_COUNTRY_SHA256}, got {actual_hash}")
    if len(rows) < EXPECTED_WHO_COUNTRY_COUNT:
        raise ValueError("WHO country dimension is unexpectedly small")
    codes = [str(row.get("Code", "")) for row in rows]
    if len(codes) != len(set(codes)) or any(not code for code in codes):
        raise ValueError("WHO country dimension contains missing or duplicate codes")


def validate_taiwan_workbook(path: Path) -> None:
    actual_hash = sha256_file(path)
    if actual_hash != EXPECTED_TAIWAN_SHA256:
        raise ValueError(f"Taiwan life-table hash mismatch: expected {EXPECTED_TAIWAN_SHA256}, got {actual_hash}")
    if not is_zipfile(path):
        raise ValueError("Taiwan life-table payload is not an XLSX container")
    workbook = load_workbook(path, read_only=True, data_only=True)
    try:
        sheet = workbook[workbook.sheetnames[0]]
        values = list(sheet.iter_rows(min_row=6, max_row=102, min_col=1, max_col=7, values_only=True))
    finally:
        workbook.close()
    annual_ages = [row[0] for row in values if isinstance(row[0], int)]
    if annual_ages != list(range(85)) or values[-1][0] != "85+":
        raise ValueError("Taiwan workbook does not contain the expected total-population ages 0-84 and 85+")
    life_table_rows = [row for row in values if isinstance(row[0], int) or row[0] == "85+"]
    if any(not isinstance(row[6], (int, float)) or float(row[6]) <= 0.0 for row in life_table_rows):
        raise ValueError("Taiwan remaining-life-expectancy values must be positive numbers")


def validate_hong_kong_pdf(path: Path) -> None:
    actual_hash = sha256_file(path)
    if actual_hash != EXPECTED_HONG_KONG_SHA256:
        raise ValueError(f"Hong Kong life-table PDF hash mismatch: expected {EXPECTED_HONG_KONG_SHA256}, got {actual_hash}")
    payload = path.read_bytes()
    if not payload.startswith(b"%PDF-") or b"%%EOF" not in payload[-4096:]:
        raise ValueError("Hong Kong life-table source is not a complete PDF")


@contextmanager
def _acquisition_lock():
    lock_path = RAW_DATA_ROOT / ACQUISITION_LOCK_FILENAME
    try:
        descriptor = os.open(lock_path, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o644)
    except FileExistsError as exc:
        raise RuntimeError(f"Another life-expectancy acquisition appears to be running: {lock_path}") from exc
    try:
        os.write(descriptor, f"pid={os.getpid()}\nstarted_at_utc={datetime.now(timezone.utc).isoformat()}\n".encode())
        yield
    finally:
        os.close(descriptor)
        lock_path.unlink(missing_ok=True)


def _file_receipt(path: Path) -> dict[str, Any]:
    return {"path": path.name, "bytes": path.stat().st_size, "sha256": sha256_file(path)}


def acquire_life_expectancy(timeout: float = 120.0, session: requests.Session | None = None) -> tuple[Path, dict[str, Any]]:
    """Download, validate, and atomically publish all life-table sources."""
    RAW_DATA_ROOT.mkdir(parents=True, exist_ok=True)
    target = dataset_dir()
    with _acquisition_lock():
        if target.exists():
            raise FileExistsError(f"Refusing to overwrite existing raw life-expectancy directory: {target}")
        staging = RAW_DATA_ROOT / f".{DATASET_DIRNAME}.partial-{uuid4().hex}"
        staging.mkdir()
        published = False
        try:
            who_life = staging / WHO_LIFE_FILENAME
            who_country = staging / WHO_COUNTRY_FILENAME
            taiwan = staging / TAIWAN_FILENAME
            hong_kong = staging / HONG_KONG_FILENAME
            life_retrieval = download_verified(WHO_LIFE_SOURCES, who_life, validate_who_life_json, timeout=timeout, session=session)
            country_retrieval = download_verified(WHO_COUNTRY_SOURCES, who_country, validate_who_country_json, timeout=timeout, session=session)
            taiwan_retrieval = download_verified(TAIWAN_SOURCES, taiwan, validate_taiwan_workbook, timeout=timeout, session=session)
            hong_kong_retrieval = download_verified(HONG_KONG_SOURCES, hong_kong, validate_hong_kong_pdf, timeout=timeout, session=session)
            acquired_at_utc = datetime.now(timezone.utc).isoformat()
            metadata = {
                "schema_version": "1.0",
                "dataset_name": "country_period_life_expectancy_2019",
                "status": "completed",
                "reference_year": 2019,
                "sex": "both sexes",
                "who_indicator_code": WHO_INDICATOR_CODE,
                "source_organizations": ["World Health Organization", "Taiwan Ministry of the Interior", "Hong Kong Census and Statistics Department"],
                "source_urls": {"who_life_expectancy": WHO_LIFE_URL, "who_country_dimension": WHO_COUNTRY_URL, "taiwan_official": TAIWAN_MOI_OFFICIAL_URL, "taiwan_archived_official_snapshot": TAIWAN_MOI_ARCHIVE_URL, "hong_kong_official": HONG_KONG_CENSTATD_OFFICIAL_URL, "hong_kong_archived_official_snapshot": HONG_KONG_CENSTATD_ARCHIVE_URL},
                "acquired_at_utc": acquired_at_utc,
                "retrieval": {"who_life_expectancy": life_retrieval, "who_country_dimension": country_retrieval, "taiwan_life_table": taiwan_retrieval, "hong_kong_life_tables": hong_kong_retrieval},
                "files": {"who_life_expectancy": _file_receipt(who_life), "who_country_dimension": _file_receipt(who_country), "taiwan_life_table": _file_receipt(taiwan), "hong_kong_life_tables": _file_receipt(hong_kong)},
                "validation": {"who_row_count": EXPECTED_WHO_ROW_COUNT, "who_country_count": EXPECTED_WHO_COUNTRY_COUNT, "who_age_group_count": EXPECTED_WHO_AGE_GROUP_COUNT, "who_life_canonical_content_sha256": EXPECTED_WHO_LIFE_SHA256, "who_country_canonical_content_sha256": EXPECTED_WHO_COUNTRY_SHA256, "status": "passed"},
            }
            (staging / "acquisition_metadata.json").write_text(json.dumps(metadata, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
            staging.replace(target)
            published = True
            (target / "_SUCCESS").write_text("", encoding="utf-8")
            return target, metadata
        except BaseException:
            cleanup = target if published else staging
            if cleanup.exists():
                shutil.rmtree(cleanup)
            raise


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--timeout", type=float, default=120.0)
    args = parser.parse_args(argv)
    if args.timeout <= 0:
        parser.error("--timeout must be positive")
    target, metadata = acquire_life_expectancy(timeout=args.timeout)
    print(f"Life-expectancy source acquisition completed: {target}")
    print(f"WHO rows: {metadata['validation']['who_row_count']}; Taiwan fallback included")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
