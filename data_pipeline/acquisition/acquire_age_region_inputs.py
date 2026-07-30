"""Acquire the pinned Prem 2017 and WPP 2019 age-region raw inputs.

The acquisition layer only downloads, verifies, and preserves source files.
Selecting the 2015 population rows, aggregating ages, reconciling country names,
and deriving reciprocal contact matrices remain preprocessing responsibilities.
"""

from __future__ import annotations

import argparse
from contextlib import contextmanager
from dataclasses import dataclass
from datetime import datetime, timezone
import hashlib
from io import BytesIO
import json
import os
from pathlib import Path, PurePosixPath
import shutil
from typing import Callable, Mapping
from uuid import uuid4
from zipfile import BadZipFile, ZipFile, is_zipfile

import requests


PROJECT_ROOT = Path(__file__).resolve().parents[2]
RAW_DATA_ROOT = PROJECT_ROOT / "data_assets" / "raw"

CONTACT_DATASET_DIRNAME = "contact_by_age"
CONTACT_WORKBOOK_DIRNAME = "contact_matrices_152_countries"
CONTACT_ARCHIVE_FILENAME = "prem2017_s1_dataset.zip"
POPULATION_DATASET_DIRNAME = "population_by_age"
POPULATION_WORKBOOK_FILENAME = "WPP2019_POP_F07_1_POPULATION_BY_AGE_BOTH_SEXES.xlsx"
ACQUISITION_LOCK_FILENAME = ".age_region_inputs.acquire.lock"
PREPROCESSING_REFERENCE_YEAR = 2015

PREM_ARTICLE_DOI = "https://doi.org/10.1371/journal.pcbi.1005697"
PREM_DATASET_DOI = "https://doi.org/10.1371/journal.pcbi.1005697.s002"
PREM_DOWNLOAD_URL = "https://journals.plos.org/ploscompbiol/article/file?id=10.1371%2Fjournal.pcbi.1005697.s002&type=supplementary"
WPP_LEGACY_WORKBOOK_URL = "https://population.un.org/wpp/Download/Files/1_Indicators%20(Standard)/EXCEL_FILES/1_Population/WPP2019_POP_F07_1_POPULATION_BY_AGE_BOTH_SEXES.xlsx"
WPP_CANONICAL_ARCHIVE_URL = "https://population.un.org/wpp/assets/Excel%20Files/5_Archive/WPP2019-Excel-files.zip"
WPP_ARCHIVED_OFFICIAL_WORKBOOK_URL = "https://web.archive.org/web/20210304015523id_/https://population.un.org/wpp/Download/Files/1_Indicators%20(Standard)/EXCEL_FILES/1_Population/WPP2019_POP_F07_1_POPULATION_BY_AGE_BOTH_SEXES.xlsx"
WPP_PINNED_MIRROR_URL = "https://raw.githubusercontent.com/kieshaprem/synthetic-contact-matrices/7fcb6985dbc3070cdcb3e5daa5f6b26ce2605d69/generate_synthetic_matrices/input/pop/WPP2019_POP_F07_1_POPULATION_BY_AGE_BOTH_SEXES.xlsx"

EXPECTED_CONTACT_SHA256 = {
    "MUestimates_all_locations_1.xlsx": "52c8b1e01c1198d6b2ccde0e5d5a7304b690574753583410f7ce227a01ba38e3",
    "MUestimates_all_locations_2.xlsx": "0248c661ff05bf8e1353a88d4f9738bfdecf1888debb56bfd45f98c34877c84f",
    "MUestimates_home_1.xlsx": "29759803b2f3749a225f96afcff2dca29fcacb5ef5b04290ad6c45550018eea3",
    "MUestimates_home_2.xlsx": "5a48b524e5ffe3113744cab76fb7c2692a29d69c361637c3bc3f8f3b315e180d",
    "MUestimates_school_1.xlsx": "6a0e5f75f0057f4b6f2a8abc8413e4bc78f0ed81a677b7b5f93a5d2859ff2ad1",
    "MUestimates_school_2.xlsx": "b26b261167da1f5d8caacbac146ede14bfbac86a459987625ab908d1418341c9",
    "MUestimates_work_1.xlsx": "1c9c23c198bb995e7d561cb72ab5cb0be13b623ec8313647459c7b8ebb308e53",
    "MUestimates_work_2.xlsx": "33a1461d4956dd4957217f3f7e7b01033904905acc5751871e99a82c559e3609",
    "MUestimates_other_locations_1.xlsx": "77141890f110b43ba0762c67e75e30649f106b78cf4bf92d7041b20cc94565c6",
    "MUestimates_other_locations_2.xlsx": "5aeb14a2a5f1c3173919623b141bcdbf3c10af2f2dc9c459f1bf20303e11cff4",
}
EXPECTED_POPULATION_SHA256 = "44c36641af9174f62d16552008d75db3dc79c3bd14bb8a4a60af40e5f2bc58ff"

REQUEST_HEADERS = {
    "User-Agent": "Mozilla/5.0 (compatible; Analysis-of-Second-Wave-Dynamics data acquisition)",
    "Accept": "application/zip,application/vnd.openxmlformats-officedocument.spreadsheetml.sheet,application/octet-stream,*/*;q=0.8",
}


@dataclass(frozen=True)
class SourceCandidate:
    source_kind: str
    url: str


PREM_SOURCE_CANDIDATES = (
    SourceCandidate("plos_official_supplement", PREM_DOWNLOAD_URL),
    SourceCandidate("doi_official_redirect", PREM_DATASET_DOI),
)
WPP_SOURCE_CANDIDATES = (
    SourceCandidate("un_official_retired_single_workbook_url", WPP_LEGACY_WORKBOOK_URL),
    SourceCandidate("internet_archive_official_un_snapshot", WPP_ARCHIVED_OFFICIAL_WORKBOOK_URL),
    SourceCandidate("prem_author_repository_pinned_fallback", WPP_PINNED_MIRROR_URL),
)


def sha256_bytes(payload: bytes) -> str:
    return hashlib.sha256(payload).hexdigest()


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def contact_dataset_dir() -> Path:
    return RAW_DATA_ROOT / CONTACT_DATASET_DIRNAME


def population_dataset_dir() -> Path:
    return RAW_DATA_ROOT / POPULATION_DATASET_DIRNAME


def _response_receipt(candidate: SourceCandidate, response: requests.Response, attempts: list[dict[str, object]]) -> dict[str, object]:
    return {
        "source_kind": candidate.source_kind,
        "requested_url": candidate.url,
        "final_url": str(getattr(response, "url", candidate.url)),
        "http_status": int(response.status_code),
        "content_type": response.headers.get("Content-Type"),
        "etag": response.headers.get("ETag"),
        "last_modified": response.headers.get("Last-Modified"),
        "attempts": attempts,
    }


def download_verified(candidates: tuple[SourceCandidate, ...], destination: Path, validator: Callable[[Path], None], timeout: float = 120.0, session: requests.Session | None = None) -> dict[str, object]:
    owns_client = session is None
    client = session or requests.Session()
    destination.parent.mkdir(parents=True, exist_ok=True)
    attempts: list[dict[str, object]] = []
    try:
        for candidate in candidates:
            attempt: dict[str, object] = {"source_kind": candidate.source_kind, "url": candidate.url}
            response = None
            try:
                response = client.get(candidate.url, headers=REQUEST_HEADERS, timeout=timeout, stream=True, allow_redirects=True)
                attempt["http_status"] = int(response.status_code)
                response.raise_for_status()
                with destination.open("wb") as handle:
                    for chunk in response.iter_content(chunk_size=1024 * 1024):
                        if chunk:
                            handle.write(chunk)
                if destination.stat().st_size == 0:
                    raise ValueError("Downloaded file is empty")
                validator(destination)
            except (requests.RequestException, OSError, ValueError, BadZipFile) as exc:
                destination.unlink(missing_ok=True)
                attempt.update({"status": "failed", "error_type": type(exc).__name__, "error": str(exc)})
                attempts.append(attempt)
                continue
            else:
                attempt["status"] = "succeeded"
                attempts.append(attempt)
                return _response_receipt(candidate, response, attempts)
            finally:
                if response is not None:
                    response.close()

        raise RuntimeError(f"All source downloads failed: {json.dumps(attempts, ensure_ascii=False)}")
    finally:
        if owns_client:
            client.close()


def _contact_member_map(archive_path: Path, expected_hashes: Mapping[str, str]) -> dict[str, object]:
    if not is_zipfile(archive_path):
        raise ValueError("Prem source payload is not a ZIP archive")

    expected_names = set(expected_hashes)
    members: dict[str, object] = {}
    with ZipFile(archive_path) as archive:
        for info in archive.infolist():
            basename = PurePosixPath(info.filename).name
            if info.is_dir() or basename not in expected_names:
                continue
            if basename in members:
                raise ValueError(f"Prem archive contains duplicate workbook basename: {basename}")
            members[basename] = info

    missing = sorted(expected_names - set(members))
    if missing:
        raise ValueError(f"Prem archive is missing required workbooks: {missing}")
    return members


def inspect_contact_archive(archive_path: Path, expected_hashes: Mapping[str, str] | None = None) -> list[dict[str, object]]:
    expected_hashes = EXPECTED_CONTACT_SHA256 if expected_hashes is None else expected_hashes
    members = _contact_member_map(archive_path, expected_hashes)
    records = []
    with ZipFile(archive_path) as archive:
        for filename, expected_sha256 in expected_hashes.items():
            info = members[filename]
            payload = archive.read(info)
            actual_sha256 = sha256_bytes(payload)
            if actual_sha256 != expected_sha256:
                raise ValueError(f"Prem workbook hash mismatch for {filename}: expected {expected_sha256}, got {actual_sha256}")
            if not is_zipfile(BytesIO(payload)):
                raise ValueError(f"Prem workbook is not a valid XLSX container: {filename}")
            records.append({"path": f"{CONTACT_WORKBOOK_DIRNAME}/{filename}", "archive_member": info.filename, "bytes": len(payload), "sha256": actual_sha256})
    return records


def extract_contact_workbooks(archive_path: Path, output_dir: Path, expected_hashes: Mapping[str, str] | None = None) -> list[dict[str, object]]:
    expected_hashes = EXPECTED_CONTACT_SHA256 if expected_hashes is None else expected_hashes
    records = inspect_contact_archive(archive_path, expected_hashes)
    members = _contact_member_map(archive_path, expected_hashes)
    output_dir.mkdir(parents=True)
    with ZipFile(archive_path) as archive:
        for filename in expected_hashes:
            (output_dir / filename).write_bytes(archive.read(members[filename]))
    return records


def validate_population_workbook(path: Path, expected_sha256: str | None = None) -> None:
    expected_sha256 = EXPECTED_POPULATION_SHA256 if expected_sha256 is None else expected_sha256
    actual_sha256 = sha256_file(path)
    if actual_sha256 != expected_sha256:
        raise ValueError(f"WPP workbook hash mismatch: expected {expected_sha256}, got {actual_sha256}")
    if not is_zipfile(path):
        raise ValueError("WPP source payload is not a valid XLSX container")


def _write_json(path: Path, value: dict[str, object]) -> None:
    path.write_text(json.dumps(value, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def _write_contact_metadata(dataset_dir: Path, retrieval: dict[str, object], files: list[dict[str, object]], acquired_at_utc: str) -> dict[str, object]:
    archive_path = dataset_dir / CONTACT_ARCHIVE_FILENAME
    metadata = {
        "schema_version": "1.0",
        "dataset_name": "prem2017_age_location_contact_matrices",
        "status": "completed",
        "source_organization": "PLOS Computational Biology",
        "source_title": "Projecting social contact matrices in 152 countries using contact surveys and demographic data",
        "source_article_doi": PREM_ARTICLE_DOI,
        "source_dataset_doi": PREM_DATASET_DOI,
        "source_license": "Creative Commons Attribution License (CC BY)",
        "acquired_at_utc": acquired_at_utc,
        "retrieval": retrieval,
        "source_archive": {"path": CONTACT_ARCHIVE_FILENAME, "bytes": archive_path.stat().st_size, "sha256": sha256_file(archive_path)},
        "extracted_workbooks": files,
        "validation": {"expected_workbook_count": len(EXPECTED_CONTACT_SHA256), "actual_workbook_count": len(files), "all_sha256_matches": True, "status": "passed"},
    }
    _write_json(dataset_dir / "acquisition_metadata.json", metadata)
    return metadata


def _write_population_metadata(dataset_dir: Path, retrieval: dict[str, object], acquired_at_utc: str) -> dict[str, object]:
    workbook_path = dataset_dir / POPULATION_WORKBOOK_FILENAME
    metadata = {
        "schema_version": "1.0",
        "dataset_name": "wpp2019_population_by_age_both_sexes",
        "status": "completed",
        "source_organization": "United Nations, Department of Economic and Social Affairs, Population Division",
        "source_title": "World Population Prospects 2019, POP/7-1: Population by age groups, both sexes",
        "source_revision": "World Population Prospects 2019",
        "source_canonical_archive_url": WPP_CANONICAL_ARCHIVE_URL,
        "source_legacy_single_workbook_url": WPP_LEGACY_WORKBOOK_URL,
        "source_archived_official_workbook_url": WPP_ARCHIVED_OFFICIAL_WORKBOOK_URL,
        "retrieval_fallback_author_repository_url": WPP_PINNED_MIRROR_URL,
        "source_license": "Creative Commons Attribution 3.0 IGO (CC BY 3.0 IGO)",
        "acquired_at_utc": acquired_at_utc,
        "retrieval": retrieval,
        "workbook": {"path": POPULATION_WORKBOOK_FILENAME, "bytes": workbook_path.stat().st_size, "sha256": sha256_file(workbook_path)},
        "downstream_preprocessing_reference_year": PREPROCESSING_REFERENCE_YEAR,
        "validation": {"expected_sha256": EXPECTED_POPULATION_SHA256, "actual_sha256": sha256_file(workbook_path), "is_xlsx_container": True, "status": "passed"},
    }
    _write_json(dataset_dir / "acquisition_metadata.json", metadata)
    return metadata


def _ensure_new_targets(contact_target: Path, population_target: Path) -> None:
    existing = [str(path) for path in (contact_target, population_target) if path.exists()]
    if existing:
        raise FileExistsError(f"Refusing to overwrite existing raw data directories: {existing}")


@contextmanager
def _acquisition_lock():
    lock_path = RAW_DATA_ROOT / ACQUISITION_LOCK_FILENAME
    try:
        descriptor = os.open(lock_path, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o644)
    except FileExistsError as exc:
        raise RuntimeError(f"Another age-region acquisition appears to be running; lock file exists: {lock_path}") from exc

    try:
        os.write(descriptor, f"pid={os.getpid()}\nstarted_at_utc={datetime.now(timezone.utc).isoformat()}\n".encode("utf-8"))
        yield
    finally:
        os.close(descriptor)
        lock_path.unlink(missing_ok=True)


def _cleanup_failed_publish(published: list[Path], staging_root: Path) -> list[str]:
    failures = []
    for path in [*reversed(published), staging_root]:
        try:
            if path.exists():
                shutil.rmtree(path)
        except OSError as exc:
            failures.append(f"{path}: {type(exc).__name__}: {exc}")
    remaining = [str(path) for path in [*published, staging_root] if path.exists()]
    if remaining:
        failures.append(f"paths remain after rollback: {remaining}")
    return failures


def acquire_age_region_inputs(timeout: float = 120.0, session: requests.Session | None = None) -> tuple[Path, Path, dict[str, object], dict[str, object]]:
    contact_target = contact_dataset_dir()
    population_target = population_dataset_dir()
    RAW_DATA_ROOT.mkdir(parents=True, exist_ok=True)
    with _acquisition_lock():
        _ensure_new_targets(contact_target, population_target)
        staging_root = RAW_DATA_ROOT / f".age_region_inputs.partial-{uuid4().hex}"
        contact_stage = staging_root / CONTACT_DATASET_DIRNAME
        population_stage = staging_root / POPULATION_DATASET_DIRNAME
        contact_stage.mkdir(parents=True)
        population_stage.mkdir(parents=True)
        published: list[Path] = []

        try:
            contact_archive = contact_stage / CONTACT_ARCHIVE_FILENAME
            contact_retrieval = download_verified(PREM_SOURCE_CANDIDATES, contact_archive, inspect_contact_archive, timeout=timeout, session=session)
            contact_files = extract_contact_workbooks(contact_archive, contact_stage / CONTACT_WORKBOOK_DIRNAME)

            population_workbook = population_stage / POPULATION_WORKBOOK_FILENAME
            population_retrieval = download_verified(WPP_SOURCE_CANDIDATES, population_workbook, validate_population_workbook, timeout=timeout, session=session)

            acquired_at_utc = datetime.now(timezone.utc).isoformat()
            contact_metadata = _write_contact_metadata(contact_stage, contact_retrieval, contact_files, acquired_at_utc)
            population_metadata = _write_population_metadata(population_stage, population_retrieval, acquired_at_utc)

            _ensure_new_targets(contact_target, population_target)
            contact_stage.replace(contact_target)
            published.append(contact_target)
            population_stage.replace(population_target)
            published.append(population_target)
            for target in (contact_target, population_target):
                (target / "_SUCCESS").write_text("", encoding="utf-8")
            staging_root.rmdir()
        except BaseException as exc:
            rollback_failures = _cleanup_failed_publish(published, staging_root)
            if rollback_failures:
                raise RuntimeError(f"Age-region acquisition failed and rollback was incomplete: {rollback_failures}") from exc
            raise

    return contact_target, population_target, contact_metadata, population_metadata


def positive_float(value: str) -> float:
    parsed = float(value)
    if parsed <= 0:
        raise argparse.ArgumentTypeError("value must be positive")
    return parsed


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Acquire the pinned Prem 2017 contact workbooks and WPP 2019 population-by-age workbook used by the 2015 age-region preprocessing chain.")
    parser.add_argument("--timeout", type=positive_float, default=120.0, help="Timeout in seconds for each source request (default: 120).")
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    contact_dir, population_dir, contact_metadata, population_metadata = acquire_age_region_inputs(timeout=args.timeout)
    print(f"Prem contact inputs acquired: {contact_dir}")
    print(f"WPP population input acquired: {population_dir}")
    print(f"Verified contact workbooks: {contact_metadata['validation']['actual_workbook_count']}")
    print(f"Population preprocessing reference year: {population_metadata['downstream_preprocessing_reference_year']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
