"""Acquire the 2024 mainland province population table from China Statistical Yearbook 2025.

The yearbook publishes table 2-5 as a JPEG rather than a machine-readable
table.  This module therefore keeps the official image as the raw source and
publishes a pinned, independently verified transcription for the 31 mainland
province-level units.  The image hash prevents the transcription from being
silently reused if the source table ever changes.
"""

from __future__ import annotations

import argparse
import csv
from dataclasses import dataclass
from datetime import datetime, timezone
import hashlib
from io import BytesIO, StringIO
import json
from pathlib import Path
import re
import shutil
from typing import Any
from uuid import uuid4

from PIL import Image
import requests


PROJECT_ROOT = Path(__file__).resolve().parents[2]
RAW_DATA_ROOT = PROJECT_ROOT / "data_assets" / "raw"

REFERENCE_YEAR = 2024
SOURCE_ORGANIZATION = "国家统计局"
SOURCE_TITLE = "中国统计年鉴2025"
SOURCE_TABLE_ID = "2-5"
SOURCE_TABLE_TITLE = "分地区年末人口数"
SOURCE_INDEX_URL = "https://www.stats.gov.cn/sj/ndsj/2025/indexch.htm"
SOURCE_TABLE_URL = "https://www.stats.gov.cn/sj/ndsj/2025/html/C02-05.jpg"
WAYBACK_TIMESTAMP = "20260503054304"
WAYBACK_TABLE_URL = (
    "https://web.archive.org/web/20260503054304id_/"
    "https://www.stats.gov.cn/sj/ndsj/2025/html/C02-05.jpg"
)
INDEPENDENT_VERIFICATION_URL = (
    "https://tjj.gansu.gov.cn/tjj/c117468/202505/174143566/files/"
    "b46bda090ad947cfa645f6cb8398e656.pdf"
)
SOURCE_NOTE = "全国总人口包括现役军人数，分地区数据中未包括。"
EXPECTED_IMAGE_SHA256 = "6afd253cf5acbab9205abb9cbdcd6aae2cff977420a94f9d338f83b7f50bf32c"
EXPECTED_IMAGE_DIMENSIONS = (924, 1468)
NATIONAL_TOTAL_WAN = 140828
EXPECTED_PROVINCE_SUM_WAN = 140628

HEADERS = {
    "User-Agent": (
        "Mozilla/5.0 (Windows NT 10.0; Win64; x64) "
        "AppleWebKit/537.36 (KHTML, like Gecko) Chrome/126.0 Safari/537.36"
    ),
    "Accept": "image/avif,image/webp,image/apng,image/svg+xml,image/*,*/*;q=0.8",
}

CSV_FIELDS = [
    "province_code",
    "province_name_zh",
    "province_name_source",
    "admin_level",
    "reference_year",
    "reference_period",
    "indicator_name_source",
    "value_source",
    "unit_source",
    "resident_population_wan",
    "includes_active_servicemen",
    "source_note",
]


@dataclass(frozen=True)
class ProvincePopulation:
    province_code: str
    province_name_source: str
    province_name_zh: str
    resident_population_wan: int


PROVINCE_POPULATIONS = (
    ProvincePopulation("110000", "北京", "北京市", 2183),
    ProvincePopulation("120000", "天津", "天津市", 1364),
    ProvincePopulation("130000", "河北", "河北省", 7378),
    ProvincePopulation("140000", "山西", "山西省", 3446),
    ProvincePopulation("150000", "内蒙古", "内蒙古自治区", 2388),
    ProvincePopulation("210000", "辽宁", "辽宁省", 4155),
    ProvincePopulation("220000", "吉林", "吉林省", 2317),
    ProvincePopulation("230000", "黑龙江", "黑龙江省", 3029),
    ProvincePopulation("310000", "上海", "上海市", 2480),
    ProvincePopulation("320000", "江苏", "江苏省", 8526),
    ProvincePopulation("330000", "浙江", "浙江省", 6670),
    ProvincePopulation("340000", "安徽", "安徽省", 6123),
    ProvincePopulation("350000", "福建", "福建省", 4193),
    ProvincePopulation("360000", "江西", "江西省", 4502),
    ProvincePopulation("370000", "山东", "山东省", 10080),
    ProvincePopulation("410000", "河南", "河南省", 9785),
    ProvincePopulation("420000", "湖北", "湖北省", 5834),
    ProvincePopulation("430000", "湖南", "湖南省", 6539),
    ProvincePopulation("440000", "广东", "广东省", 12780),
    ProvincePopulation("450000", "广西", "广西壮族自治区", 5013),
    ProvincePopulation("460000", "海南", "海南省", 1048),
    ProvincePopulation("500000", "重庆", "重庆市", 3190),
    ProvincePopulation("510000", "四川", "四川省", 8364),
    ProvincePopulation("520000", "贵州", "贵州省", 3860),
    ProvincePopulation("530000", "云南", "云南省", 4655),
    ProvincePopulation("540000", "西藏", "西藏自治区", 370),
    ProvincePopulation("610000", "陕西", "陕西省", 3953),
    ProvincePopulation("620000", "甘肃", "甘肃省", 2458),
    ProvincePopulation("630000", "青海", "青海省", 593),
    ProvincePopulation("640000", "宁夏", "宁夏回族自治区", 729),
    ProvincePopulation("650000", "新疆", "新疆维吾尔自治区", 2623),
)


def sha256_bytes(payload: bytes) -> str:
    return hashlib.sha256(payload).hexdigest()


def validate_population_records(records: tuple[ProvincePopulation, ...] = PROVINCE_POPULATIONS) -> dict[str, Any]:
    if len(records) != 31:
        raise ValueError(f"Expected 31 province-level records, got {len(records)}")

    codes = [record.province_code for record in records]
    source_names = [record.province_name_source for record in records]
    canonical_names = [record.province_name_zh for record in records]
    if len(set(codes)) != 31 or len(set(source_names)) != 31 or len(set(canonical_names)) != 31:
        raise ValueError("Province codes and names must each be unique")
    if any(re.fullmatch(r"\d{2}0000", code) is None for code in codes):
        raise ValueError("Every province code must be a six-digit province-level code")
    if any(record.resident_population_wan <= 0 for record in records):
        raise ValueError("Every province population must be positive")

    province_sum_wan = sum(record.resident_population_wan for record in records)
    if province_sum_wan != EXPECTED_PROVINCE_SUM_WAN:
        raise ValueError(
            f"Expected province sum {EXPECTED_PROVINCE_SUM_WAN}, got {province_sum_wan}"
        )

    return {
        "expected_unit_count": 31,
        "actual_unit_count": len(records),
        "unique_code_count": len(set(codes)),
        "province_sum_wan": province_sum_wan,
        "national_total_wan": NATIONAL_TOTAL_WAN,
        "national_minus_province_sum_wan": NATIONAL_TOTAL_WAN - province_sum_wan,
        "national_total_includes_active_servicemen": True,
        "province_rows_include_active_servicemen": False,
        "status": "passed",
    }


def build_population_rows(records: tuple[ProvincePopulation, ...] = PROVINCE_POPULATIONS) -> list[dict[str, Any]]:
    validate_population_records(records)
    rows = []
    for record in records:
        rows.append(
            {
                "province_code": record.province_code,
                "province_name_zh": record.province_name_zh,
                "province_name_source": record.province_name_source,
                "admin_level": "province_level_unit",
                "reference_year": REFERENCE_YEAR,
                "reference_period": "year_end",
                "indicator_name_source": "年末人口数",
                "value_source": str(record.resident_population_wan),
                "unit_source": "万人",
                "resident_population_wan": record.resident_population_wan,
                "includes_active_servicemen": False,
                "source_note": SOURCE_NOTE,
            }
        )
    return rows


def validate_source_image(payload: bytes, expected_sha256: str | None = EXPECTED_IMAGE_SHA256, expected_dimensions: tuple[int, int] | None = EXPECTED_IMAGE_DIMENSIONS) -> dict[str, Any]:
    if not payload.startswith(b"\xff\xd8\xff"):
        raise ValueError("Source payload is not a JPEG image")

    with Image.open(BytesIO(payload)) as image:
        image_format = image.format
        dimensions = image.size
        image.verify()

    if image_format != "JPEG":
        raise ValueError(f"Expected JPEG source image, got {image_format}")
    if expected_dimensions is not None and dimensions != expected_dimensions:
        raise ValueError(
            f"Expected source dimensions {expected_dimensions}, got {dimensions}"
        )

    digest = sha256_bytes(payload)
    if expected_sha256 is not None and digest != expected_sha256:
        raise ValueError(
            "Official table image hash changed; the pinned transcription must be reviewed "
            f"before use (expected {expected_sha256}, got {digest})"
        )

    return {
        "bytes": len(payload),
        "sha256": digest,
        "mime_type": "image/jpeg",
        "format": image_format,
        "width_px": dimensions[0],
        "height_px": dimensions[1],
    }


def download_official_table_image(session: requests.Session | None = None, timeout: float = 45.0, expected_sha256: str | None = EXPECTED_IMAGE_SHA256, expected_dimensions: tuple[int, int] | None = EXPECTED_IMAGE_DIMENSIONS) -> tuple[bytes, dict[str, Any]]:
    client = session or requests.Session()
    candidates = (
        ("official_origin", SOURCE_TABLE_URL),
        ("internet_archive_official_snapshot", WAYBACK_TABLE_URL),
    )
    attempts = []

    for source_kind, url in candidates:
        attempt: dict[str, Any] = {"source_kind": source_kind, "url": url}
        try:
            response = client.get(url, headers=HEADERS, timeout=timeout)
            attempt["http_status"] = response.status_code
            response.raise_for_status()
            image_info = validate_source_image(
                response.content,
                expected_sha256=expected_sha256,
                expected_dimensions=expected_dimensions,
            )
        except (requests.RequestException, ValueError) as exc:
            attempt["status"] = "failed"
            attempt["error_type"] = type(exc).__name__
            attempt["error"] = str(exc)
            attempts.append(attempt)
            continue

        attempt["status"] = "succeeded"
        attempt["content_type"] = response.headers.get("Content-Type")
        attempt["etag"] = response.headers.get("ETag")
        attempt["last_modified"] = response.headers.get("Last-Modified")
        attempts.append(attempt)
        return response.content, {
            "retrieval_url": url,
            "source_kind": source_kind,
            "attempts": attempts,
            "image": image_info,
        }

    raise RuntimeError(
        "Unable to retrieve the official table image from either the origin or "
        f"the archived snapshot: {json.dumps(attempts, ensure_ascii=False)}"
    )


def default_output_dir() -> Path:
    run_tag = datetime.now().strftime("%Y%m%d_%H%M%S")
    return RAW_DATA_ROOT / f"nbs_mainland_province_population_{REFERENCE_YEAR}_{run_tag}"


def resolve_output_dir(output_dir: str | Path) -> Path:
    path = Path(output_dir)
    if not path.is_absolute():
        path = PROJECT_ROOT / path

    path = path.resolve()
    raw_root = RAW_DATA_ROOT.resolve()
    if path == raw_root or raw_root not in path.parents:
        raise ValueError(f"Output directory must be a subdirectory of {raw_root}")
    if path.exists():
        raise FileExistsError(f"Refusing to overwrite raw snapshot path: {path}")
    return path


def serialize_population_csv(rows: list[dict[str, Any]]) -> bytes:
    buffer = StringIO(newline="")
    writer = csv.DictWriter(buffer, fieldnames=CSV_FIELDS, lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return b"\xef\xbb\xbf" + buffer.getvalue().encode("utf-8")


def write_staging_bundle(staging: Path, image_payload: bytes, retrieval: dict[str, Any], expected_sha256: str | None = EXPECTED_IMAGE_SHA256, expected_dimensions: tuple[int, int] | None = EXPECTED_IMAGE_DIMENSIONS) -> dict[str, Any]:
    validation = validate_population_records()
    image_info = validate_source_image(
        image_payload,
        expected_sha256=expected_sha256,
        expected_dimensions=expected_dimensions,
    )
    rows = build_population_rows()
    csv_payload = serialize_population_csv(rows)

    image_name = "source_table_C02-05.jpg"
    csv_name = "province_population.csv"
    metadata_name = "acquisition_metadata.json"
    acquired_at = datetime.now(timezone.utc).isoformat()

    (staging / image_name).write_bytes(image_payload)
    (staging / csv_name).write_bytes(csv_payload)

    metadata = {
        "schema_version": "1.0",
        "dataset_name": "nbs_mainland_province_population",
        "status": "completed",
        "source_organization": SOURCE_ORGANIZATION,
        "source_title": SOURCE_TITLE,
        "source_table_id": SOURCE_TABLE_ID,
        "source_table_title": SOURCE_TABLE_TITLE,
        "source_index_url": SOURCE_INDEX_URL,
        "source_table_url": SOURCE_TABLE_URL,
        "source_table_format": "JPEG",
        "reference_year": REFERENCE_YEAR,
        "reference_period": "year_end",
        "source_unit": "万人",
        "scope": "31 mainland province-level units; Hong Kong, Macao, and Taiwan excluded",
        "source_note": SOURCE_NOTE,
        "acquired_at_utc": acquired_at,
        "extraction_method": (
            "Pinned human-verified transcription of the official image table; the "
            "source-image SHA-256 is enforced before publication."
        ),
        "retrieval": {
            **retrieval,
            "official_origin_url": SOURCE_TABLE_URL,
            "wayback_timestamp": WAYBACK_TIMESTAMP,
        },
        "source_image": {"path": image_name, **image_info},
        "normalized_csv": {
            "path": csv_name,
            "bytes": len(csv_payload),
            "sha256": sha256_bytes(csv_payload),
            "encoding": "utf-8-sig",
            "row_count": len(rows),
        },
        "independent_verification": {
            "organization": "甘肃省统计局、国家统计局甘肃调查总队",
            "title": "甘肃统计提要2025",
            "table": "全国各省（区、市）人口和城镇化率（2024年末）",
            "pages": [104, 105],
            "url": INDEPENDENT_VERIFICATION_URL,
            "status": "all_31_values_matched",
        },
        "validation": validation,
    }
    (staging / metadata_name).write_text(
        json.dumps(metadata, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
    )
    (staging / "_SUCCESS").write_text("", encoding="utf-8")
    return metadata


def publish_snapshot(output_dir: str | Path, image_payload: bytes, retrieval: dict[str, Any], expected_sha256: str | None = EXPECTED_IMAGE_SHA256, expected_dimensions: tuple[int, int] | None = EXPECTED_IMAGE_DIMENSIONS) -> tuple[Path, dict[str, Any]]:
    target = resolve_output_dir(output_dir)
    target.parent.mkdir(parents=True, exist_ok=True)
    staging = target.parent / f".{target.name}.partial-{uuid4().hex}"
    staging.mkdir()

    try:
        metadata = write_staging_bundle(
            staging,
            image_payload,
            retrieval,
            expected_sha256=expected_sha256,
            expected_dimensions=expected_dimensions,
        )
        staging.replace(target)
    except BaseException:
        shutil.rmtree(staging, ignore_errors=True)
        raise
    return target, metadata


def acquire_snapshot(output_dir: str | Path | None = None, timeout: float = 45.0, session: requests.Session | None = None) -> tuple[Path, dict[str, Any]]:
    target = output_dir or default_output_dir()
    resolve_output_dir(target)
    image_payload, retrieval = download_official_table_image(
        session=session,
        timeout=timeout,
    )
    return publish_snapshot(target, image_payload, retrieval)


def positive_float(value: str) -> float:
    parsed = float(value)
    if parsed <= 0:
        raise argparse.ArgumentTypeError("value must be positive")
    return parsed


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Acquire China Statistical Yearbook 2025 table 2-5 and publish the "
            "verified 2024 mainland province population snapshot."
        )
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        help="New snapshot directory under data_assets/raw (default: timestamped).",
    )
    parser.add_argument("--timeout", type=positive_float, default=45.0)
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    output_dir, metadata = acquire_snapshot(
        output_dir=args.output_dir,
        timeout=args.timeout,
    )
    print(f"Province population snapshot completed: {output_dir}")
    print(
        "Rows: {actual_unit_count}; province sum: {province_sum_wan} 万人; "
        "national reference: {national_total_wan} 万人".format(
            **metadata["validation"]
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
