import requests
import json
import re
import time
import os
import csv
import calendar
from datetime import datetime, timedelta
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import threading
import gb2260

PROJECT_ROOT = Path(__file__).resolve().parents[2]
DATA_ASSETS_ROOT = PROJECT_ROOT / "data_assets"
RAW_DATA_ROOT = DATA_ASSETS_ROOT / "raw"
BASE_URL = "http://huiyan.baidu.com/migration"
TARGET_YEAR = "2024"
TARGET_MONTH = "11"
RUN_TAG = datetime.now().strftime("%Y%m%d_%H%M")
BASE_DIR = str(RAW_DATA_ROOT)
DATA_DIR = os.path.join(
    BASE_DIR,
    f"data_mainland_partition_{TARGET_YEAR}{TARGET_MONTH}_{RUN_TAG}",
)
EARLIEST_DATE = "20190112"

MAINLAND_PROVINCE_PREFIXES = {
    "11", "12", "13", "14", "15",
    "21", "22", "23",
    "31", "32", "33", "34", "35", "36", "37",
    "41", "42", "43", "44", "45", "46",
    "50", "51", "52", "53", "54",
    "61", "62", "63", "64", "65",
}

MUNICIPALITY_PREFIXES = {"11", "12", "31", "50"}

DEPRECATED_UNIT_CODES = {
    "139000",  # historical aggregate code, returns empty
    "371200",  # 莱芜市 merged into 济南市
    "419000",  # 河南省直辖县级行政区划 aggregate
    "429000",  # 湖北省直辖县级行政区划 aggregate
    "469000",  # 海南省直辖县级行政区划 aggregate
    "542100",  # 昌都地区 -> 昌都市
    "542200",  # 山南地区 -> 山南市
    "542400",  # 那曲地区 -> 那曲市
    "542600",  # 林芝地区 -> 林芝市
    "652100",  # 吐鲁番地区 -> 吐鲁番市
    "652200",  # 哈密地区 -> 哈密市
    "659000",  # 新疆兵团直辖县级行政区划 aggregate
}

MANUAL_UNIT_OVERRIDES = [
    {
        "unit_code": "419001",
        "unit_name": "济源市",
        "unit_type": "direct_county_level_unit",
        "api_dt": "city",
        "province_code": "410000",
        "province_name": "河南省",
    },
    {
        "unit_code": "429004",
        "unit_name": "仙桃市",
        "unit_type": "direct_county_level_unit",
        "api_dt": "city",
        "province_code": "420000",
        "province_name": "湖北省",
    },
    {
        "unit_code": "429005",
        "unit_name": "潜江市",
        "unit_type": "direct_county_level_unit",
        "api_dt": "city",
        "province_code": "420000",
        "province_name": "湖北省",
    },
    {
        "unit_code": "429006",
        "unit_name": "天门市",
        "unit_type": "direct_county_level_unit",
        "api_dt": "city",
        "province_code": "420000",
        "province_name": "湖北省",
    },
    {
        "unit_code": "429021",
        "unit_name": "神农架林区",
        "unit_type": "direct_county_level_unit",
        "api_dt": "city",
        "province_code": "420000",
        "province_name": "湖北省",
    },
    {
        "unit_code": "460400",
        "unit_name": "儋州市",
        "unit_type": "prefecture_level_city",
        "api_dt": "city",
        "province_code": "460000",
        "province_name": "海南省",
    },
    {
        "unit_code": "469001",
        "unit_name": "五指山市",
        "unit_type": "direct_county_level_unit",
        "api_dt": "city",
        "province_code": "460000",
        "province_name": "海南省",
    },
    {
        "unit_code": "469002",
        "unit_name": "琼海市",
        "unit_type": "direct_county_level_unit",
        "api_dt": "city",
        "province_code": "460000",
        "province_name": "海南省",
    },
    {
        "unit_code": "469005",
        "unit_name": "文昌市",
        "unit_type": "direct_county_level_unit",
        "api_dt": "city",
        "province_code": "460000",
        "province_name": "海南省",
    },
    {
        "unit_code": "469006",
        "unit_name": "万宁市",
        "unit_type": "direct_county_level_unit",
        "api_dt": "city",
        "province_code": "460000",
        "province_name": "海南省",
    },
    {
        "unit_code": "469007",
        "unit_name": "东方市",
        "unit_type": "direct_county_level_unit",
        "api_dt": "city",
        "province_code": "460000",
        "province_name": "海南省",
    },
    {
        "unit_code": "469021",
        "unit_name": "定安县",
        "unit_type": "direct_county_level_unit",
        "api_dt": "city",
        "province_code": "460000",
        "province_name": "海南省",
    },
    {
        "unit_code": "469022",
        "unit_name": "屯昌县",
        "unit_type": "direct_county_level_unit",
        "api_dt": "city",
        "province_code": "460000",
        "province_name": "海南省",
    },
    {
        "unit_code": "469023",
        "unit_name": "澄迈县",
        "unit_type": "direct_county_level_unit",
        "api_dt": "city",
        "province_code": "460000",
        "province_name": "海南省",
    },
    {
        "unit_code": "469024",
        "unit_name": "临高县",
        "unit_type": "direct_county_level_unit",
        "api_dt": "city",
        "province_code": "460000",
        "province_name": "海南省",
    },
    {
        "unit_code": "469025",
        "unit_name": "白沙黎族自治县",
        "unit_type": "direct_county_level_unit",
        "api_dt": "city",
        "province_code": "460000",
        "province_name": "海南省",
    },
    {
        "unit_code": "469026",
        "unit_name": "昌江黎族自治县",
        "unit_type": "direct_county_level_unit",
        "api_dt": "city",
        "province_code": "460000",
        "province_name": "海南省",
    },
    {
        "unit_code": "469027",
        "unit_name": "乐东黎族自治县",
        "unit_type": "direct_county_level_unit",
        "api_dt": "city",
        "province_code": "460000",
        "province_name": "海南省",
    },
    {
        "unit_code": "469028",
        "unit_name": "陵水黎族自治县",
        "unit_type": "direct_county_level_unit",
        "api_dt": "city",
        "province_code": "460000",
        "province_name": "海南省",
    },
    {
        "unit_code": "469029",
        "unit_name": "保亭黎族苗族自治县",
        "unit_type": "direct_county_level_unit",
        "api_dt": "city",
        "province_code": "460000",
        "province_name": "海南省",
    },
    {
        "unit_code": "469030",
        "unit_name": "琼中黎族苗族自治县",
        "unit_type": "direct_county_level_unit",
        "api_dt": "city",
        "province_code": "460000",
        "province_name": "海南省",
    },
    {
        "unit_code": "540300",
        "unit_name": "昌都市",
        "unit_type": "prefecture_level_city",
        "api_dt": "city",
        "province_code": "540000",
        "province_name": "西藏自治区",
    },
    {
        "unit_code": "540400",
        "unit_name": "林芝市",
        "unit_type": "prefecture_level_city",
        "api_dt": "city",
        "province_code": "540000",
        "province_name": "西藏自治区",
    },
    {
        "unit_code": "540500",
        "unit_name": "山南市",
        "unit_type": "prefecture_level_city",
        "api_dt": "city",
        "province_code": "540000",
        "province_name": "西藏自治区",
    },
    {
        "unit_code": "540600",
        "unit_name": "那曲市",
        "unit_type": "prefecture_level_city",
        "api_dt": "city",
        "province_code": "540000",
        "province_name": "西藏自治区",
    },
    {
        "unit_code": "650400",
        "unit_name": "吐鲁番市",
        "unit_type": "prefecture_level_city",
        "api_dt": "city",
        "province_code": "650000",
        "province_name": "新疆维吾尔自治区",
    },
    {
        "unit_code": "650500",
        "unit_name": "哈密市",
        "unit_type": "prefecture_level_city",
        "api_dt": "city",
        "province_code": "650000",
        "province_name": "新疆维吾尔自治区",
    },
    {
        "unit_code": "659001",
        "unit_name": "石河子市",
        "unit_type": "direct_county_level_unit",
        "api_dt": "city",
        "province_code": "650000",
        "province_name": "新疆维吾尔自治区",
    },
    {
        "unit_code": "659002",
        "unit_name": "阿拉尔市",
        "unit_type": "direct_county_level_unit",
        "api_dt": "city",
        "province_code": "650000",
        "province_name": "新疆维吾尔自治区",
    },
    {
        "unit_code": "659003",
        "unit_name": "图木舒克市",
        "unit_type": "direct_county_level_unit",
        "api_dt": "city",
        "province_code": "650000",
        "province_name": "新疆维吾尔自治区",
    },
    {
        "unit_code": "659004",
        "unit_name": "五家渠市",
        "unit_type": "direct_county_level_unit",
        "api_dt": "city",
        "province_code": "650000",
        "province_name": "新疆维吾尔自治区",
    },
    {
        "unit_code": "659005",
        "unit_name": "北屯市",
        "unit_type": "direct_county_level_unit",
        "api_dt": "city",
        "province_code": "650000",
        "province_name": "新疆维吾尔自治区",
    },
    {
        "unit_code": "659006",
        "unit_name": "铁门关市",
        "unit_type": "direct_county_level_unit",
        "api_dt": "city",
        "province_code": "650000",
        "province_name": "新疆维吾尔自治区",
    },
    {
        "unit_code": "659007",
        "unit_name": "双河市",
        "unit_type": "direct_county_level_unit",
        "api_dt": "city",
        "province_code": "650000",
        "province_name": "新疆维吾尔自治区",
    },
    {
        "unit_code": "659008",
        "unit_name": "可克达拉市",
        "unit_type": "direct_county_level_unit",
        "api_dt": "city",
        "province_code": "650000",
        "province_name": "新疆维吾尔自治区",
    },
    {
        "unit_code": "659009",
        "unit_name": "昆玉市",
        "unit_type": "direct_county_level_unit",
        "api_dt": "city",
        "province_code": "650000",
        "province_name": "新疆维吾尔自治区",
    },
    {
        "unit_code": "659010",
        "unit_name": "胡杨河市",
        "unit_type": "direct_county_level_unit",
        "api_dt": "city",
        "province_code": "650000",
        "province_name": "新疆维吾尔自治区",
    },
    {
        "unit_code": "659011",
        "unit_name": "新星市",
        "unit_type": "direct_county_level_unit",
        "api_dt": "city",
        "province_code": "650000",
        "province_name": "新疆维吾尔自治区",
    },
    {
        "unit_code": "659012",
        "unit_name": "白杨市",
        "unit_type": "direct_county_level_unit",
        "api_dt": "city",
        "province_code": "650000",
        "province_name": "新疆维吾尔自治区",
    },
]

_thread_local = threading.local()


class Registry:
    provinces = {}
    units = {}
    # unit_code -> {
    #   "unit_code": str,
    #   "unit_name": str,
    #   "unit_type": str,
    #   "api_dt": str,
    #   "province_code": str,
    #   "province_name": str
    # }


def get_session():
    if not hasattr(_thread_local, "session"):
        session = requests.Session()
        session.headers.update({
            "User-Agent": (
                "Mozilla/5.0 (Macintosh; Intel Mac OS X 10_15_7) "
                "AppleWebKit/537.36 (KHTML, like Gecko) "
                "Chrome/122.0.0.0 Safari/537.36"
            ),
            "Referer": "https://qianxi.baidu.com/",
        })
        _thread_local.session = session
    return _thread_local.session


def sanitize_filename(name: str) -> str:
    return re.sub(r'[\\/:*?"<>|]+', "_", name)


def generate_date_range(start_date: str, end_date: str):
    start_dt = datetime.strptime(start_date, "%Y%m%d")
    end_dt = datetime.strptime(end_date, "%Y%m%d")

    dates = []
    current = start_dt
    while current <= end_dt:
        dates.append(current.strftime("%Y%m%d"))
        current += timedelta(days=1)
    return dates


def get_timestamp():
    return str(int(time.time() * 1000))


def parse_jsonp(text: str):
    match = re.search(r'^[^(]*\((.*)\)\s*;?\s*$', text, flags=re.S)
    if match:
        return json.loads(match.group(1))

    try:
        return json.loads(text)
    except json.JSONDecodeError:
        pass

    match = re.search(r'{.*}', text, flags=re.S)
    if match:
        return json.loads(match.group(0))

    raise ValueError("Cannot parse JSON or JSONP response")


def request_json(endpoint: str, params: dict, timeout: int = 30, max_retries: int = 3):
    url = f"{BASE_URL}/{endpoint}.jsonp"
    last_error = None

    for attempt in range(1, max_retries + 1):
        try:
            session = get_session()
            response = session.get(url, params=params, timeout=timeout)
            response.raise_for_status()
            payload = parse_jsonp(response.text)
            if isinstance(payload, dict) and payload.get("errno") not in (None, 0, "0"):
                raise ValueError(
                    f"{endpoint} returned errno={payload.get('errno')}: "
                    f"{payload.get('errmsg', 'unknown API error')}"
                )
            return payload
        except Exception as exc:
            last_error = exc
            print(f"[Retry {attempt}/{max_retries}] {endpoint} failed: {exc}")
            time.sleep(1.0 * attempt)

    raise last_error


def safe_get_division(code: str):
    try:
        return gb2260.get(code)
    except Exception:
        return None


def get_mainland_provinces():
    provinces = {}
    missing_codes = []

    for prefix in sorted(MAINLAND_PROVINCE_PREFIXES):
        province_code = f"{prefix}0000"
        div = safe_get_division(province_code)
        if not div or not getattr(div, "is_province", False):
            missing_codes.append(province_code)
            continue
        provinces[province_code] = div.name

    if missing_codes:
        raise RuntimeError(
            "Could not resolve mainland province codes from gb2260: "
            + ", ".join(missing_codes)
        )

    return provinces


def get_lastdate():
    data = request_json("lastdate", params={})
    lastdate = data["data"]["lastdate"]
    print(f"Latest API date: {lastdate}")
    return lastdate


def normalize_date_range(start_date: str, end_date: str, lastdate: str):
    start_dt = datetime.strptime(start_date, "%Y%m%d")
    end_dt = datetime.strptime(end_date, "%Y%m%d")
    last_dt = datetime.strptime(lastdate, "%Y%m%d")
    earliest_dt = datetime.strptime(EARLIEST_DATE, "%Y%m%d")

    if start_dt < earliest_dt:
        start_dt = earliest_dt
    if end_dt > last_dt:
        end_dt = last_dt
    if start_dt > end_dt:
        raise ValueError("Invalid date range: start_date is later than end_date")

    return start_dt.strftime("%Y%m%d"), end_dt.strftime("%Y%m%d")


def classify_prefecture_unit(div) -> str:
    name = getattr(div, "name", "") or ""

    if name.endswith("自治州"):
        return "autonomous_prefecture"
    if name.endswith("地区"):
        return "prefecture"
    if name.endswith("盟"):
        return "league"
    if name.endswith("市"):
        return "prefecture_level_city"
    if name == "市辖区":
        return "municipality_proxy"

    return "prefecture_level_unit"


def add_unit(unit_code: str, unit_name: str, unit_type: str, api_dt: str, province_code: str, province_name: str):
    if unit_code in Registry.units:
        return

    Registry.units[unit_code] = {
        "unit_code": unit_code,
        "unit_name": unit_name,
        "unit_type": unit_type,
        "api_dt": api_dt,
        "province_code": province_code,
        "province_name": province_name,
    }


def apply_manual_unit_overrides():
    for unit_code in DEPRECATED_UNIT_CODES:
        Registry.units.pop(unit_code, None)

    for unit in MANUAL_UNIT_OVERRIDES:
        add_unit(
            unit_code=unit["unit_code"],
            unit_name=unit["unit_name"],
            unit_type=unit["unit_type"],
            api_dt=unit["api_dt"],
            province_code=unit["province_code"],
            province_name=Registry.provinces.get(unit["province_code"], unit["province_name"]),
        )


def load_provinces():
    Registry.provinces.update(get_mainland_provinces())


def load_partition_units():
    print("Loading mainland partition units")

    Registry.provinces.clear()
    Registry.units.clear()
    load_provinces()

    for province_code, province_name in Registry.provinces.items():
        prefix = province_code[:2]
        if prefix in MUNICIPALITY_PREFIXES:
            add_unit(
                unit_code=province_code,
                unit_name=province_name,
                unit_type="municipality",
                api_dt="province",
                province_code=province_code,
                province_name=province_name,
            )

    for province_code, province_name in Registry.provinces.items():
        prefix = province_code[:2]
        if prefix in MUNICIPALITY_PREFIXES:
            continue

        for yy in range(1, 100):
            pref_code = f"{prefix}{yy:02d}00"
            div = safe_get_division(pref_code)

            if not div:
                continue
            if not getattr(div, "is_prefecture", False):
                continue

            unit_name = getattr(div, "name", None)
            if not unit_name:
                continue

            unit_type = classify_prefecture_unit(div)

            add_unit(
                unit_code=pref_code,
                unit_name=unit_name,
                unit_type=unit_type,
                api_dt="city",
                province_code=province_code,
                province_name=province_name,
            )

    for province_code, province_name in Registry.provinces.items():
        prefix = province_code[:2]
        if prefix in MUNICIPALITY_PREFIXES:
            continue

        for yy in range(90, 100):
            for zz in range(1, 100):
                county_code = f"{prefix}{yy:02d}{zz:02d}"
                div = safe_get_division(county_code)

                if not div:
                    continue
                if not getattr(div, "is_county", False):
                    continue

                county_name = getattr(div, "name", None)
                if not county_name:
                    continue

                prefecture = getattr(div, "prefecture", None)
                prefecture_code = getattr(prefecture, "code", None) if prefecture else None

                if prefecture_code is not None:
                    continue

                add_unit(
                    unit_code=county_code,
                    unit_name=county_name,
                    unit_type="direct_county_level_unit",
                    api_dt="city",
                    province_code=province_code,
                    province_name=province_name,
                )

    apply_manual_unit_overrides()

    Registry.units = dict(sorted(Registry.units.items(), key=lambda x: x[0]))
    print(f"Loaded {len(Registry.units)} partition units")


def save_unit_manifest(units=None, output_dir=None):
    target_dir = Path(DATA_DIR if output_dir is None else output_dir)
    target_dir.mkdir(parents=True, exist_ok=True)
    manifest_path = target_dir / "unit_manifest.csv"

    rows = list(Registry.units.values()) if units is None else list(units)
    fieldnames = [
        "unit_code",
        "unit_name",
        "unit_type",
        "api_dt",
        "province_code",
        "province_name",
    ]

    with open(manifest_path, "w", encoding="utf-8-sig", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)

    print(f"Saved manifest: {manifest_path}")
    return manifest_path


def fetch_rank_data(unit_code: str, api_dt: str, move_type: str, date: str, data_type: str):
    params = {
        "dt": api_dt,
        "id": unit_code,
        "type": move_type,
        "date": date,
        "callback": get_timestamp(),
    }
    return request_json(data_type, params=params)


def fetch_history_curve(unit_code: str, api_dt: str, move_type: str):
    params = {
        "dt": api_dt,
        "id": unit_code,
        "type": move_type,
        "callback": get_timestamp(),
    }
    return request_json("historycurve", params=params)


def extract_list_safely(resp_json: dict):
    if not isinstance(resp_json, dict):
        return []

    data = resp_json.get("data", {})
    if isinstance(data, dict):
        if isinstance(data.get("list"), list):
            return data["list"]
        if isinstance(data.get("info"), list):
            return data["info"]

    return []


def normalize_curve_date(date_value) -> str:
    if date_value is None:
        return ""

    text = str(date_value).strip()
    if not text:
        return ""

    digits = re.sub(r"\D", "", text)
    if len(digits) >= 8:
        return digits[:8]
    return text


def pick_first_present(item: dict, *keys: str):
    for key in keys:
        if key in item and item[key] not in (None, ""):
            return item[key]
    return ""


def extract_history_curve_items(resp_json: dict):
    if not isinstance(resp_json, dict):
        return []

    data = resp_json.get("data", {})
    curve = None
    if isinstance(data, dict):
        if "list" in data:
            curve = data.get("list")
        elif "info" in data:
            curve = data.get("info")

    items = []
    if isinstance(curve, dict):
        for raw_date, raw_value in curve.items():
            date_norm = normalize_curve_date(raw_date)
            if not date_norm:
                continue
            items.append(
                {
                    "date": date_norm,
                    "value": raw_value,
                    "raw_item": {"date": raw_date, "value": raw_value},
                }
            )
        return items

    if isinstance(curve, list):
        for item in curve:
            if isinstance(item, dict):
                raw_date = pick_first_present(
                    item,
                    "date",
                    "dt",
                    "time",
                    "day",
                    "name",
                    "label",
                )
                date_norm = normalize_curve_date(raw_date)
                if not date_norm:
                    continue
                raw_value = pick_first_present(
                    item,
                    "value",
                    "index",
                    "num",
                    "count",
                    "value_str",
                )
                items.append(
                    {
                        "date": date_norm,
                        "value": raw_value,
                        "raw_item": item,
                    }
                )
        return items

    return []


def flatten_rank_rows(date: str, unit_meta: dict, move_type: str, data_type: str, items: list):
    rows = []

    for idx, item in enumerate(items, start=1):
        if not isinstance(item, dict):
            rows.append({
                "date": date,
                "unit_code": unit_meta["unit_code"],
                "unit_name": unit_meta["unit_name"],
                "unit_type": unit_meta["unit_type"],
                "province_code": unit_meta["province_code"],
                "province_name": unit_meta["province_name"],
                "api_dt": unit_meta["api_dt"],
                "move_type": move_type,
                "data_type": data_type,
                "rank": idx,
                "counterpart_name": str(item),
                "value": "",
                "raw_json": json.dumps(item, ensure_ascii=False),
            })
            continue

        counterpart_name = (
            item.get("city_name")
            or item.get("province_name")
            or item.get("name")
            or item.get("city")
            or item.get("province")
            or item.get("label")
            or ""
        )

        value = pick_first_present(item, "value", "percent", "ratio", "num", "count")

        rows.append({
            "date": date,
            "unit_code": unit_meta["unit_code"],
            "unit_name": unit_meta["unit_name"],
            "unit_type": unit_meta["unit_type"],
            "province_code": unit_meta["province_code"],
            "province_name": unit_meta["province_name"],
            "api_dt": unit_meta["api_dt"],
            "move_type": move_type,
            "data_type": data_type,
            "rank": idx,
            "counterpart_name": counterpart_name,
            "value": value,
            "raw_json": json.dumps(item, ensure_ascii=False),
        })

    return rows


def flatten_history_rows(unit_meta: dict, move_type: str, items: list):
    rows = []

    for item in items:
        rows.append(
            {
                "date": item["date"],
                "unit_code": unit_meta["unit_code"],
                "unit_name": unit_meta["unit_name"],
                "unit_type": unit_meta["unit_type"],
                "province_code": unit_meta["province_code"],
                "province_name": unit_meta["province_name"],
                "api_dt": unit_meta["api_dt"],
                "move_type": move_type,
                "data_type": "historycurve",
                "rank": "",
                "counterpart_name": "migration_scale_index",
                "value": item["value"],
                "raw_json": json.dumps(item["raw_item"], ensure_ascii=False),
            }
        )

    return rows


def save_json(filepath: str, data):
    with open(filepath, "w", encoding="utf-8") as f:
        json.dump(data, f, ensure_ascii=False, indent=2)


def save_csv(filepath: str, rows: list):
    fieldnames = [
        "date",
        "unit_code",
        "unit_name",
        "unit_type",
        "province_code",
        "province_name",
        "api_dt",
        "move_type",
        "data_type",
        "rank",
        "counterpart_name",
        "value",
        "raw_json",
    ]
    with open(filepath, "w", encoding="utf-8-sig", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def fetch_one_unit_history_curve(unit_meta: dict, target_dates: list[str]):
    result = {
        "historycurve": {"move_in": None, "move_out": None},
        "rows": [],
        "errors": [],
    }
    target_date_set = set(str(date) for date in target_dates)

    for move_type in ["move_in", "move_out"]:
        try:
            resp_json = fetch_history_curve(
                unit_code=unit_meta["unit_code"],
                api_dt=unit_meta["api_dt"],
                move_type=move_type,
            )
            result["historycurve"][move_type] = resp_json
            items = extract_history_curve_items(resp_json)
            if unit_meta["api_dt"] == "province" and not items:
                raise ValueError(
                    f"Empty or malformed province historycurve response for {move_type}"
                )
            if target_date_set:
                if unit_meta["api_dt"] == "province":
                    available_dates = {item["date"] for item in items}
                    missing_dates = sorted(target_date_set - available_dates)
                    if missing_dates:
                        raise ValueError(
                            f"Province historycurve is missing {len(missing_dates)} target dates"
                        )
                items = [item for item in items if item["date"] in target_date_set]
            result["rows"].extend(flatten_history_rows(unit_meta, move_type, items))
        except Exception as exc:
            result["historycurve"][move_type] = {"error": str(exc)}
            result["errors"].append(f"{move_type}-historycurve: {exc}")

    return result


def fetch_one_unit_one_day(unit_meta: dict, date: str):
    result = {
        "date": date,
        "unit_code": unit_meta["unit_code"],
        "unit_name": unit_meta["unit_name"],
        "cityrank": {"move_in": None, "move_out": None},
        "provincerank": {"move_in": None, "move_out": None},
        "rows": [],
        "errors": [],
    }

    for move_type in ["move_in", "move_out"]:
        for data_type in ["cityrank", "provincerank"]:
            try:
                resp_json = fetch_rank_data(
                    unit_code=unit_meta["unit_code"],
                    api_dt=unit_meta["api_dt"],
                    move_type=move_type,
                    date=date,
                    data_type=data_type,
                )

                if data_type == "cityrank":
                    result["cityrank"][move_type] = resp_json
                else:
                    result["provincerank"][move_type] = resp_json

                items = extract_list_safely(resp_json)
                if unit_meta["api_dt"] == "province" and not items:
                    raise ValueError(
                        f"Empty or malformed province {data_type} response for {move_type}"
                    )
                result["rows"].extend(
                    flatten_rank_rows(date, unit_meta, move_type, data_type, items)
                )

            except Exception as exc:
                if data_type == "cityrank":
                    result["cityrank"][move_type] = {"error": str(exc)}
                else:
                    result["provincerank"][move_type] = {"error": str(exc)}

                result["errors"].append(f"{move_type}-{data_type}: {exc}")

    return result


def crawl_one_unit(unit_meta: dict, dates: list, max_workers_per_unit: int = 8, output_dir=None, target_year=None, target_month=None):
    if not dates:
        raise ValueError("dates must contain at least one date")
    if max_workers_per_unit < 1:
        raise ValueError("max_workers_per_unit must be positive")

    unit_code = unit_meta["unit_code"]
    unit_name = unit_meta["unit_name"]
    target_dir = Path(DATA_DIR if output_dir is None else output_dir)
    year_token = f"{int(TARGET_YEAR if target_year is None else target_year):04d}"
    month_token = f"{int(TARGET_MONTH if target_month is None else target_month):02d}"

    print(f"Start unit: {unit_name} ({unit_code}, {unit_meta['unit_type']}, dt={unit_meta['api_dt']})")

    unit_json = {
        "unit_code": unit_meta["unit_code"],
        "unit_name": unit_meta["unit_name"],
        "unit_type": unit_meta["unit_type"],
        "province_code": unit_meta["province_code"],
        "province_name": unit_meta["province_name"],
        "api_dt": unit_meta["api_dt"],
        "date_range": [dates[0], dates[-1]],
        "move_types": ["move_in", "move_out"],
        "data_types": ["cityrank", "provincerank", "historycurve"],
        "historycurve": {"move_in": None, "move_out": None},
        "dates": {},
        "errors": [],
    }

    unit_rows = []
    history_result = fetch_one_unit_history_curve(unit_meta, dates)
    unit_json["historycurve"] = history_result["historycurve"]
    unit_rows.extend(history_result["rows"])

    if history_result["errors"]:
        unit_json["errors"].extend(history_result["errors"])
        print(f"  {unit_name} historycurve finished with errors: {' | '.join(history_result['errors'])}")
    else:
        print(f"  {unit_name} historycurve finished")

    with ThreadPoolExecutor(max_workers=max_workers_per_unit) as executor:
        future_to_date = {
            executor.submit(fetch_one_unit_one_day, unit_meta, date): date
            for date in dates
        }

        finished = 0
        total = len(future_to_date)

        for future in as_completed(future_to_date):
            date = future_to_date[future]
            finished += 1

            try:
                result = future.result()
                unit_json["dates"][date] = {
                    "cityrank": result["cityrank"],
                    "provincerank": result["provincerank"],
                }
                unit_rows.extend(result["rows"])

                if result["errors"]:
                    unit_json["errors"].extend(
                        f"{date}: {error}" for error in result["errors"]
                    )
                    print(f"  [{finished}/{total}] {unit_name} {date} finished with errors: {' | '.join(result['errors'])}")
                else:
                    print(f"  [{finished}/{total}] {unit_name} {date} finished")

            except Exception as exc:
                unit_json["errors"].append(f"{date}: task failed: {exc}")
                unit_json["dates"][date] = {
                    "cityrank": {"move_in": {"error": str(exc)}, "move_out": {"error": str(exc)}},
                    "provincerank": {"move_in": {"error": str(exc)}, "move_out": {"error": str(exc)}},
                }
                print(f"  [{finished}/{total}] {unit_name} {date} failed: {exc}")

    unit_json["dates"] = {
        date: unit_json["dates"][date] for date in sorted(unit_json["dates"])
    }
    unit_rows.sort(
        key=lambda row: (
            str(row["date"]),
            str(row["data_type"]),
            str(row["move_type"]),
            int(row["rank"]) if str(row["rank"]).isdigit() else 0,
        )
    )

    target_dir.mkdir(parents=True, exist_ok=True)
    base = sanitize_filename(f"{unit_name}_{unit_code}_{year_token}_{month_token}_mobility")
    json_path = target_dir / f"{base}.json"
    csv_path = target_dir / f"{base}.csv"

    save_json(json_path, unit_json)
    save_csv(csv_path, unit_rows)

    print(f"Saved files: {json_path} | {csv_path}")
    return {
        "unit_code": unit_code,
        "unit_name": unit_name,
        "json_path": json_path.name,
        "csv_path": csv_path.name,
        "row_count": len(unit_rows),
        "error_count": len(unit_json["errors"]),
        "errors": unit_json["errors"],
    }


def crawl_units_by_month(units, year: int, month: int, output_dir, max_workers_per_unit: int = 8, unit_limit: int = None):
    if year < 1000 or year > 9999:
        raise ValueError("year must contain four digits")
    if month < 1 or month > 12:
        raise ValueError("month must be between 1 and 12")
    if max_workers_per_unit < 1:
        raise ValueError("max_workers_per_unit must be positive")
    if unit_limit is not None and unit_limit < 1:
        raise ValueError("unit_limit must be positive when provided")

    selected_units = list(units)
    if unit_limit is not None:
        selected_units = selected_units[:unit_limit]
    if not selected_units:
        raise ValueError("units must contain at least one unit")

    lastdate = get_lastdate()
    month_last_day = calendar.monthrange(year, month)[1]
    raw_start_date = f"{year:04d}{month:02d}01"
    raw_end_date = f"{year:04d}{month:02d}{month_last_day:02d}"
    start_date, end_date = normalize_date_range(raw_start_date, raw_end_date, lastdate)
    dates = generate_date_range(start_date, end_date)

    target_dir = Path(output_dir)
    target_dir.mkdir(parents=True, exist_ok=True)
    save_unit_manifest(selected_units, output_dir=target_dir)

    metadata_path = target_dir / "acquisition_metadata.json"
    metadata = {
        "schema_version": 1,
        "source": "Baidu Qianxi migration public endpoints",
        "source_base_url": BASE_URL,
        "requested_year": year,
        "requested_month": month,
        "date_range": [start_date, end_date],
        "api_lastdate_at_start": lastdate,
        "unit_count": len(selected_units),
        "max_workers_per_unit": max_workers_per_unit,
        "started_at": datetime.now().astimezone().isoformat(),
        "completed_at": None,
        "status": "running",
        "data_types": ["cityrank", "provincerank", "historycurve"],
        "move_types": ["move_in", "move_out"],
        "historycurve_note": (
            "Per-unit JSON preserves the complete curve returned by the API; "
            "flattened CSV rows are restricted to date_range."
        ),
        "unit_summaries": [],
        "error_count": None,
        "failure": None,
        "expected_logical_request_count": len(selected_units) * (len(dates) * 4 + 2),
    }
    save_json(metadata_path, metadata)

    print(f"Date range: {start_date} - {end_date}")
    print(f"Unit count: {len(selected_units)}")
    print(f"Workers per unit: {max_workers_per_unit}")
    print(f"Output directory: {target_dir}")

    unit_summaries = []
    try:
        for idx, unit_meta in enumerate(selected_units, start=1):
            print(f"[{idx}/{len(selected_units)}] Processing {unit_meta['unit_name']}")
            unit_summaries.append(
                crawl_one_unit(
                    unit_meta,
                    dates,
                    max_workers_per_unit=max_workers_per_unit,
                    output_dir=target_dir,
                    target_year=year,
                    target_month=month,
                )
            )
    except Exception as exc:
        metadata["completed_at"] = datetime.now().astimezone().isoformat()
        metadata["status"] = "failed"
        metadata["failure"] = f"{type(exc).__name__}: {exc}"
        metadata["unit_summaries"] = unit_summaries
        metadata["error_count"] = sum(item["error_count"] for item in unit_summaries)
        save_json(metadata_path, metadata)
        raise

    metadata["completed_at"] = datetime.now().astimezone().isoformat()
    metadata["unit_summaries"] = unit_summaries
    metadata["error_count"] = sum(item["error_count"] for item in unit_summaries)
    metadata["status"] = (
        "completed" if metadata["error_count"] == 0 else "completed_with_errors"
    )
    save_json(metadata_path, metadata)

    print(
        f"All unit files saved. Units: {len(unit_summaries)}; "
        f"request errors: {metadata['error_count']}"
    )
    return metadata


def crawl_mainland_partition_by_month(max_workers_per_unit: int = 8, unit_limit: int = None):
    load_partition_units()
    units = list(Registry.units.values())
    return crawl_units_by_month(
        units,
        year=int(TARGET_YEAR),
        month=int(TARGET_MONTH),
        output_dir=DATA_DIR,
        max_workers_per_unit=max_workers_per_unit,
        unit_limit=unit_limit,
    )


if __name__ == "__main__":
    MAX_WORKERS_PER_UNIT = 8
    UNIT_LIMIT = None  # set an integer for testing, e.g. 10

    crawl_mainland_partition_by_month(
        max_workers_per_unit=MAX_WORKERS_PER_UNIT,
        unit_limit=UNIT_LIMIT,
    )
