# -*- coding: utf-8 -*-
"""
批量抓取中国地级市城市中心坐标。

默认数据流
-----------
1. 从项目根目录 `data_assets/raw/` 下最近一次生成的
   `data_mainland_partition_*/unit_manifest.csv` 读取城市清单；
2. 仅保留 `prefecture_level_city` 和四个直辖市 `municipality`；
3. 调用高德 Web 服务 API 的“行政区域查询”接口，按 adcode 获取 `center`；
4. 输出为 CSV，并附带近似 WGS84 坐标，方便 GIS / 绘图使用。

重要说明
-----------
- 高德接口返回的 `center` 是 GCJ-02 坐标系。
- 根据高德官方文档，省/市/区县级别返回的 `center` 不一定是几何中心：
  若政府机构位于面内，则返回政府坐标；否则返回繁华点坐标。
- 因此本脚本抓到的是“城市中心点 / 行政中心点”，不是严格的几何质心。

使用示例
-----------
1. 设置 API Key（任选其一）
   PowerShell:
       $env:AMAP_API_KEY = "你的高德 Web Service Key"

2. 执行脚本
   python data_pipeline/acquisition/acquire_amap_city_centers.py

3. 自定义输出路径
   python data_pipeline/acquisition/acquire_amap_city_centers.py --output-csv data_assets\\raw\\city_centers\\prefecture_level_city_centers.csv
"""

from __future__ import annotations

import argparse
import csv
import glob
import math
import os
from pathlib import Path
import sys
import time
from dataclasses import dataclass
from datetime import datetime
from typing import Iterable

import requests

PROJECT_ROOT = Path(__file__).resolve().parents[2]
DATA_ASSETS_ROOT = PROJECT_ROOT / "data_assets"
RAW_DATA_ROOT = DATA_ASSETS_ROOT / "raw"
BASE_DIR = str(RAW_DATA_ROOT)
DEFAULT_OUTPUT_DIR = os.path.join(BASE_DIR, "city_centers")
DEFAULT_OUTPUT_CSV = os.path.join(
    DEFAULT_OUTPUT_DIR, "prefecture_level_city_centers.csv"
)
DISTRICT_API_URL = "https://restapi.amap.com/v3/config/district"
DEFAULT_TIMEOUT = 20
DEFAULT_SLEEP_SECONDS = 0.25
DEFAULT_MAX_RETRIES = 3
TARGET_UNIT_TYPES = {"prefecture_level_city", "municipality"}

REQUEST_HEADERS = {
    "User-Agent": (
        "Mozilla/5.0 (Windows NT 10.0; Win64; x64) "
        "AppleWebKit/537.36 (KHTML, like Gecko) "
        "Chrome/124.0 Safari/537.36"
    )
}

OUTPUT_FIELDS = [
    "unit_code",
    "unit_name",
    "unit_type",
    "province_code",
    "province_name",
    "amap_name",
    "amap_level",
    "amap_adcode",
    "amap_citycode",
    "gcj02_lng",
    "gcj02_lat",
    "wgs84_lng",
    "wgs84_lat",
    "source",
    "fetched_at",
]


class AMapAPIError(RuntimeError):
    """Raised when AMap returns an error or unusable payload."""


@dataclass(frozen=True)
class CityUnit:
    unit_code: str
    unit_name: str
    unit_type: str
    province_code: str
    province_name: str


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Crawl center coordinates for every prefecture-level city in China."
    )
    parser.add_argument(
        "--manifest-csv",
        default=None,
        help=(
            "Path to unit_manifest.csv. If omitted, the script will automatically "
            "pick the newest data_mainland_partition_*/unit_manifest.csv."
        ),
    )
    parser.add_argument(
        "--output-csv",
        default=DEFAULT_OUTPUT_CSV,
        help="Output CSV path.",
    )
    parser.add_argument(
        "--api-key",
        default=os.environ.get("AMAP_API_KEY", ""),
        help="AMap Web Service API key. Defaults to env var AMAP_API_KEY.",
    )
    parser.add_argument(
        "--sleep-seconds",
        type=float,
        default=DEFAULT_SLEEP_SECONDS,
        help="Delay between requests to reduce rate-limit pressure.",
    )
    parser.add_argument(
        "--max-retries",
        type=int,
        default=DEFAULT_MAX_RETRIES,
        help="Max retries per city when API request fails.",
    )
    parser.add_argument(
        "--timeout",
        type=int,
        default=DEFAULT_TIMEOUT,
        help="HTTP request timeout in seconds.",
    )
    parser.add_argument(
        "--overwrite",
        action="store_true",
        help="Overwrite existing output CSV instead of resuming.",
    )
    return parser.parse_args()


def find_latest_unit_manifest(base_dir: str) -> str:
    candidates = glob.glob(
        os.path.join(base_dir, "data_mainland_partition_*", "unit_manifest.csv")
    )
    if not candidates:
        raise FileNotFoundError(
            "未找到 data_mainland_partition_*/unit_manifest.csv，请通过 --manifest-csv 指定路径。"
        )
    candidates.sort(key=os.path.getmtime, reverse=True)
    return candidates[0]


def load_city_units(manifest_csv: str) -> list[CityUnit]:
    units: list[CityUnit] = []
    seen_codes: set[str] = set()

    with open(manifest_csv, "r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        required = {
            "unit_code",
            "unit_name",
            "unit_type",
            "province_code",
            "province_name",
        }
        missing = required - set(reader.fieldnames or [])
        if missing:
            raise ValueError(
                f"manifest 缺少必要字段: {', '.join(sorted(missing))}"
            )

        for row in reader:
            unit_type = (row.get("unit_type") or "").strip()
            if unit_type not in TARGET_UNIT_TYPES:
                continue

            unit_code = (row.get("unit_code") or "").strip()
            if not unit_code or unit_code in seen_codes:
                continue
            seen_codes.add(unit_code)

            units.append(
                CityUnit(
                    unit_code=unit_code,
                    unit_name=(row.get("unit_name") or "").strip(),
                    unit_type=unit_type,
                    province_code=(row.get("province_code") or "").strip(),
                    province_name=(row.get("province_name") or "").strip(),
                )
            )

    units.sort(key=lambda item: item.unit_code)
    return units


def load_completed_codes(output_csv: str) -> set[str]:
    if not os.path.exists(output_csv):
        return set()

    completed: set[str] = set()
    with open(output_csv, "r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        for row in reader:
            unit_code = (row.get("unit_code") or "").strip()
            if unit_code:
                completed.add(unit_code)
    return completed


def ensure_output_file(output_csv: str, overwrite: bool) -> None:
    os.makedirs(os.path.dirname(output_csv), exist_ok=True)
    if overwrite or not os.path.exists(output_csv):
        with open(output_csv, "w", encoding="utf-8-sig", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=OUTPUT_FIELDS)
            writer.writeheader()


def append_row(output_csv: str, row: dict[str, object]) -> None:
    with open(output_csv, "a", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=OUTPUT_FIELDS)
        writer.writerow(row)


def parse_center(center: str) -> tuple[float, float]:
    parts = [part.strip() for part in center.split(",")]
    if len(parts) != 2:
        raise ValueError(f"非法 center 格式: {center!r}")
    lng = float(parts[0])
    lat = float(parts[1])
    return lng, lat


def out_of_china(lng: float, lat: float) -> bool:
    return not (73.66 < lng < 135.05 and 3.86 < lat < 53.55)


def transform_lat(lng: float, lat: float) -> float:
    ret = (
        -100.0
        + 2.0 * lng
        + 3.0 * lat
        + 0.2 * lat * lat
        + 0.1 * lng * lat
        + 0.2 * math.sqrt(abs(lng))
    )
    ret += (
        (20.0 * math.sin(6.0 * lng * math.pi) + 20.0 * math.sin(2.0 * lng * math.pi))
        * 2.0
        / 3.0
    )
    ret += (
        (20.0 * math.sin(lat * math.pi) + 40.0 * math.sin(lat / 3.0 * math.pi))
        * 2.0
        / 3.0
    )
    ret += (
        (160.0 * math.sin(lat / 12.0 * math.pi) + 320 * math.sin(lat * math.pi / 30.0))
        * 2.0
        / 3.0
    )
    return ret


def transform_lng(lng: float, lat: float) -> float:
    ret = (
        300.0
        + lng
        + 2.0 * lat
        + 0.1 * lng * lng
        + 0.1 * lng * lat
        + 0.1 * math.sqrt(abs(lng))
    )
    ret += (
        (20.0 * math.sin(6.0 * lng * math.pi) + 20.0 * math.sin(2.0 * lng * math.pi))
        * 2.0
        / 3.0
    )
    ret += (
        (20.0 * math.sin(lng * math.pi) + 40.0 * math.sin(lng / 3.0 * math.pi))
        * 2.0
        / 3.0
    )
    ret += (
        (150.0 * math.sin(lng / 12.0 * math.pi) + 300.0 * math.sin(lng / 30.0 * math.pi))
        * 2.0
        / 3.0
    )
    return ret


def gcj02_to_wgs84(lng: float, lat: float) -> tuple[float, float]:
    if out_of_china(lng, lat):
        return lng, lat

    a = 6378245.0
    ee = 0.00669342162296594323
    dlat = transform_lat(lng - 105.0, lat - 35.0)
    dlng = transform_lng(lng - 105.0, lat - 35.0)
    radlat = lat / 180.0 * math.pi
    magic = math.sin(radlat)
    magic = 1 - ee * magic * magic
    sqrt_magic = math.sqrt(magic)
    dlat = (dlat * 180.0) / ((a * (1 - ee)) / (magic * sqrt_magic) * math.pi)
    dlng = (dlng * 180.0) / (a / sqrt_magic * math.cos(radlat) * math.pi)
    mg_lat = lat + dlat
    mg_lng = lng + dlng
    return lng * 2 - mg_lng, lat * 2 - mg_lat


def build_session() -> requests.Session:
    session = requests.Session()
    session.headers.update(REQUEST_HEADERS)
    return session


def select_best_district(districts: Iterable[dict], city: CityUnit) -> dict:
    district_list = list(districts)
    if not district_list:
        raise AMapAPIError(f"{city.unit_name} 没有返回任何行政区结果。")

    for district in district_list:
        if (district.get("adcode") or "").strip() == city.unit_code:
            return district

    for district in district_list:
        if (district.get("name") or "").strip() == city.unit_name:
            return district

    raise AMapAPIError(
        f"{city.unit_name} 返回了结果，但没有找到匹配 adcode={city.unit_code} 的记录。"
    )


def fetch_city_center(session: requests.Session, city: CityUnit, api_key: str, timeout: int, max_retries: int) -> dict[str, object]:
    last_error: Exception | None = None

    for attempt in range(1, max_retries + 1):
        try:
            response = session.get(
                DISTRICT_API_URL,
                params={
                    "key": api_key,
                    "keywords": city.unit_code,
                    "subdistrict": 0,
                    "extensions": "base",
                    "output": "JSON",
                },
                timeout=timeout,
            )
            response.raise_for_status()
            payload = response.json()

            if str(payload.get("status")) != "1":
                raise AMapAPIError(
                    f"AMap API 返回失败: info={payload.get('info')}, "
                    f"infocode={payload.get('infocode')}"
                )

            district = select_best_district(payload.get("districts") or [], city)
            center = (district.get("center") or "").strip()
            if not center:
                raise AMapAPIError(f"{city.unit_name} 返回结果缺少 center 字段。")

            gcj02_lng, gcj02_lat = parse_center(center)
            wgs84_lng, wgs84_lat = gcj02_to_wgs84(gcj02_lng, gcj02_lat)

            fetched_at = datetime.now().isoformat(timespec="seconds")
            return {
                "unit_code": city.unit_code,
                "unit_name": city.unit_name,
                "unit_type": city.unit_type,
                "province_code": city.province_code,
                "province_name": city.province_name,
                "amap_name": (district.get("name") or "").strip(),
                "amap_level": (district.get("level") or "").strip(),
                "amap_adcode": (district.get("adcode") or "").strip(),
                "amap_citycode": (district.get("citycode") or "").strip(),
                "gcj02_lng": f"{gcj02_lng:.6f}",
                "gcj02_lat": f"{gcj02_lat:.6f}",
                "wgs84_lng": f"{wgs84_lng:.6f}",
                "wgs84_lat": f"{wgs84_lat:.6f}",
                "source": "AMap district API center",
                "fetched_at": fetched_at,
            }
        except (requests.RequestException, ValueError, AMapAPIError) as exc:
            last_error = exc
            if attempt >= max_retries:
                break
            time.sleep(min(2.0, 0.5 * attempt))

    raise AMapAPIError(
        f"{city.unit_name} 抓取失败，已重试 {max_retries} 次: {last_error}"
    )


def main() -> int:
    args = parse_args()

    if not args.api_key:
        print(
            "缺少高德 Web Service Key。请通过 --api-key 传入，"
            "或先设置环境变量 AMAP_API_KEY。",
            file=sys.stderr,
        )
        return 1

    manifest_csv = args.manifest_csv or find_latest_unit_manifest(BASE_DIR)
    output_csv = os.path.abspath(args.output_csv)

    print(f"使用城市清单: {manifest_csv}")
    print(f"输出 CSV: {output_csv}")

    city_units = load_city_units(manifest_csv)
    print(f"待抓取城市数: {len(city_units)}")

    ensure_output_file(output_csv, overwrite=args.overwrite)
    completed_codes = set() if args.overwrite else load_completed_codes(output_csv)
    if completed_codes:
        print(f"检测到已有结果 {len(completed_codes)} 条，将断点续跑。")

    session = build_session()
    success_count = 0
    skip_count = 0
    fail_count = 0

    for index, city in enumerate(city_units, start=1):
        if city.unit_code in completed_codes:
            skip_count += 1
            print(
                f"[{index}/{len(city_units)}] 跳过 {city.unit_name} ({city.unit_code})，"
                "结果已存在。"
            )
            continue

        print(f"[{index}/{len(city_units)}] 抓取 {city.unit_name} ({city.unit_code}) ...")
        try:
            row = fetch_city_center(
                session=session,
                city=city,
                api_key=args.api_key,
                timeout=args.timeout,
                max_retries=args.max_retries,
            )
            append_row(output_csv, row)
            success_count += 1
            print(
                f"  成功: GCJ-02=({row['gcj02_lng']}, {row['gcj02_lat']}), "
                f"WGS84≈({row['wgs84_lng']}, {row['wgs84_lat']})"
            )
        except AMapAPIError as exc:
            fail_count += 1
            print(f"  失败: {exc}", file=sys.stderr)

        if args.sleep_seconds > 0:
            time.sleep(args.sleep_seconds)

    print("")
    print(
        f"完成。新增成功 {success_count} 条，跳过 {skip_count} 条，失败 {fail_count} 条。"
    )
    print(f"结果文件: {output_csv}")
    return 0 if fail_count == 0 else 2


if __name__ == "__main__":
    raise SystemExit(main())
