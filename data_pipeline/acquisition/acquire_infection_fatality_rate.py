"""Acquire the pinned Levin et al. (2020) age-specific IFR source XML."""

from __future__ import annotations

import argparse
from contextlib import contextmanager
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
from typing import Any
from uuid import uuid4
import xml.etree.ElementTree as ET

import requests


PROJECT_ROOT = Path(__file__).resolve().parents[2]
RAW_DATA_ROOT = PROJECT_ROOT / "data_assets" / "raw"
DATASET_DIRNAME = "infection_fatality_rate"
SOURCE_FILENAME = "levin2020_pmc_full_text.xml"
ACQUISITION_LOCK_FILENAME = ".infection_fatality_rate.acquire.lock"

SOURCE_URL = "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC7721859/fullTextXML"
SOURCE_DOI = "10.1007/s10654-020-00698-1"
SOURCE_PMCID = "PMC7721859"
SOURCE_TITLE = "Assessing the age specificity of infection fatality rates for COVID-19: systematic review, meta-analysis, and public policy implications"
EXPECTED_SOURCE_SHA256 = "4f4cd50ed61bb074391206bf09c8b0f4a91a16103a3c197a5929a7031a56550a"
EXPECTED_INTERCEPT = -3.27
EXPECTED_AGE_SLOPE = 0.0524
EXPECTED_MIN_AGE = 5
EXPECTED_MAX_AGE = 95

REQUEST_HEADERS = {
    "User-Agent": "Mozilla/5.0 (compatible; Containment-of-Second-Wave-Dynamics data acquisition)",
    "Accept": "application/xml,text/xml;q=0.9,*/*;q=0.1",
}


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _normalized_text(element: ET.Element) -> str:
    return re.sub(r"\s+", " ", "".join(element.itertext())).strip()


def extract_model_spec_from_xml(path: Path) -> dict[str, Any]:
    """Extract and validate the published metaregression contract."""
    try:
        root = ET.parse(path).getroot()
    except ET.ParseError as exc:
        raise ValueError(f"Levin source is not valid XML: {path}") from exc

    article_ids = {
        str(element.attrib.get("pub-id-type", "")).lower(): _normalized_text(element)
        for element in root.findall(".//article-id")
    }
    if article_ids.get("pmcid") != SOURCE_PMCID:
        raise ValueError(f"Unexpected PMCID: {article_ids.get('pmcid')!r}")
    if article_ids.get("doi") != SOURCE_DOI:
        raise ValueError(f"Unexpected DOI: {article_ids.get('doi')!r}")

    title_element = root.find(".//article-title")
    if title_element is None or _normalized_text(title_element) != SOURCE_TITLE:
        raise ValueError("Unexpected Levin article title")

    formula_element = root.find(".//disp-formula[@id='Equa']")
    if formula_element is None:
        raise ValueError("Levin metaregression formula element was not found")
    formula_text = re.sub(r"\s+", "", "".join(formula_element.itertext()))
    formula_match = re.search(r"log10(?:\(IFR\)|IFR)=([-−])([0-9.]+)\+([0-9.]+)[*∗×]?age", formula_text)
    if formula_match is None:
        raise ValueError(f"Could not parse Levin metaregression formula: {formula_text!r}")
    intercept = -float(formula_match.group(2))
    age_slope = float(formula_match.group(3))

    article_text = re.sub(r"\s+", " ", " ".join(root.itertext()))
    age_match = re.search(r"all ages from\s+([0-9]+)\s+to\s+([0-9]+)\s+years", article_text, flags=re.IGNORECASE)
    if age_match is None:
        raise ValueError("Could not locate the reported IFR age range")
    min_age, max_age = (int(age_match.group(1)), int(age_match.group(2)))

    observed = (intercept, age_slope, min_age, max_age)
    expected = (EXPECTED_INTERCEPT, EXPECTED_AGE_SLOPE, EXPECTED_MIN_AGE, EXPECTED_MAX_AGE)
    if observed != expected:
        raise ValueError(f"Unexpected Levin metaregression specification: expected {expected}, got {observed}")
    return {
        "log10_ifr_percent_intercept": intercept,
        "log10_ifr_percent_age_slope": age_slope,
        "reported_min_age_years": min_age,
        "reported_max_age_years": max_age,
        "formula": "log10(IFR_percent) = -3.27 + 0.0524 * age",
    }


def validate_source_xml(path: Path, expected_sha256: str | None = None) -> dict[str, Any]:
    expected_sha256 = EXPECTED_SOURCE_SHA256 if expected_sha256 is None else expected_sha256
    actual_sha256 = sha256_file(path)
    if actual_sha256 != expected_sha256:
        raise ValueError(f"Levin source hash mismatch: expected {expected_sha256}, got {actual_sha256}")
    return extract_model_spec_from_xml(path)


def dataset_dir() -> Path:
    return RAW_DATA_ROOT / DATASET_DIRNAME


def _write_json(path: Path, value: dict[str, Any]) -> None:
    path.write_text(json.dumps(value, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


@contextmanager
def _acquisition_lock():
    lock_path = RAW_DATA_ROOT / ACQUISITION_LOCK_FILENAME
    try:
        descriptor = os.open(lock_path, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o644)
    except FileExistsError as exc:
        raise RuntimeError(f"Another IFR acquisition appears to be running; lock file exists: {lock_path}") from exc
    try:
        os.write(descriptor, f"pid={os.getpid()}\nstarted_at_utc={datetime.now(timezone.utc).isoformat()}\n".encode())
        yield
    finally:
        os.close(descriptor)
        lock_path.unlink(missing_ok=True)


def acquire_infection_fatality_rate(timeout: float = 120.0, session: requests.Session | None = None) -> tuple[Path, dict[str, Any]]:
    """Download, validate, and atomically publish the raw IFR source."""
    target = dataset_dir()
    if target.exists():
        raise FileExistsError(f"Refusing to overwrite existing raw IFR directory: {target}")
    RAW_DATA_ROOT.mkdir(parents=True, exist_ok=True)
    owns_client = session is None
    client = session or requests.Session()
    with _acquisition_lock():
        staging = RAW_DATA_ROOT / f".{DATASET_DIRNAME}.partial-{uuid4().hex}"
        staging.mkdir()
        published = False
        response = None
        try:
            response = client.get(SOURCE_URL, headers=REQUEST_HEADERS, timeout=timeout, stream=True, allow_redirects=True)
            response.raise_for_status()
            source_path = staging / SOURCE_FILENAME
            with source_path.open("wb") as handle:
                for chunk in response.iter_content(chunk_size=1024 * 1024):
                    if chunk:
                        handle.write(chunk)
            model_spec = validate_source_xml(source_path)
            acquired_at_utc = datetime.now(timezone.utc).isoformat()
            metadata = {
                "schema_version": "1.0",
                "dataset_name": "levin2020_age_specific_infection_fatality_rate",
                "status": "completed",
                "source_organization": "PubMed Central via Europe PMC",
                "source_title": SOURCE_TITLE,
                "source_doi": SOURCE_DOI,
                "source_pmcid": SOURCE_PMCID,
                "source_url": SOURCE_URL,
                "source_license": "Open-access article; see source XML license metadata",
                "acquired_at_utc": acquired_at_utc,
                "retrieval": {
                    "requested_url": SOURCE_URL,
                    "final_url": str(getattr(response, "url", SOURCE_URL)),
                    "http_status": int(response.status_code),
                    "content_type": response.headers.get("Content-Type"),
                },
                "source_file": {"path": SOURCE_FILENAME, "bytes": source_path.stat().st_size, "sha256": sha256_file(source_path)},
                "model_specification": model_spec,
                "validation": {"expected_sha256": EXPECTED_SOURCE_SHA256, "status": "passed"},
            }
            _write_json(staging / "acquisition_metadata.json", metadata)
            staging.replace(target)
            published = True
            (target / "_SUCCESS").write_text("", encoding="utf-8")
            return target, metadata
        except BaseException:
            if published and target.exists():
                shutil.rmtree(target)
            elif staging.exists():
                shutil.rmtree(staging)
            raise
        finally:
            if response is not None:
                response.close()
            if owns_client:
                client.close()


def positive_float(value: str) -> float:
    parsed = float(value)
    if parsed <= 0:
        raise argparse.ArgumentTypeError("value must be positive")
    return parsed


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--timeout", type=positive_float, default=120.0)
    args = parser.parse_args(argv)
    target, metadata = acquire_infection_fatality_rate(timeout=args.timeout)
    print(f"IFR source acquisition completed: {target}")
    print(f"Source SHA-256: {metadata['source_file']['sha256']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
