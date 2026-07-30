# -*- coding: utf-8 -*-
"""
从红黑人口库栏目页批量抓取全国城市/地级行政区常住人口与面积

安装:
    pip install requests beautifulsoup4 pandas lxml tenacity

输出:
    1) data_assets/raw/population_data/population_records.csv
       - 栏目页原始抓取结果
       - 包含市、自治州、地区、盟等
    2) data_assets/raw/population_data/population_records_only_city.csv
       - 只保留名称以“市”结尾的记录

说明:
1. 只抓栏目分页，不进入详情页
2. 自动翻页，直到最后一页
3. 兼容 “3190.47万” 和 “402.45万人”
4. 自动把 “[广东]广州市” 拆成:
   - province = 广东
   - city_name = 广州市
5. 三沙市若面积缺失，则强制补为 27 km²
"""

from __future__ import annotations

import os
from pathlib import Path
import re
import time
from urllib.parse import urljoin

import pandas as pd
import requests
from bs4 import BeautifulSoup
from tenacity import retry, stop_after_attempt, wait_fixed

PROJECT_ROOT = Path(__file__).resolve().parents[2]
DATA_ASSETS_ROOT = PROJECT_ROOT / "data_assets"
RAW_DATA_ROOT = DATA_ASSETS_ROOT / "raw"
BASE_URL = "https://www.hongheiku.com"
CATEGORY_URL = "https://www.hongheiku.com/category/shijirenkou"

OUTPUT_DIR = os.path.join(str(RAW_DATA_ROOT), "population_data")
OUTPUT_ALL_CSV = os.path.join(OUTPUT_DIR, "population_records.csv")
OUTPUT_CITY_CSV = os.path.join(OUTPUT_DIR, "population_records_only_city.csv")

HEADERS = {
    "User-Agent": (
        "Mozilla/5.0 (Windows NT 10.0; Win64; x64) "
        "AppleWebKit/537.36 (KHTML, like Gecko) "
        "Chrome/123.0 Safari/537.36"
    ),
    "Accept-Language": "zh-CN,zh;q=0.9,en;q=0.8",
}

REQUEST_TIMEOUT = 20
SLEEP_SEC = 0.8


@retry(stop=stop_after_attempt(3), wait=wait_fixed(2))
def fetch(url: str) -> str:
    resp = requests.get(url, headers=HEADERS, timeout=REQUEST_TIMEOUT)
    resp.raise_for_status()
    resp.encoding = resp.apparent_encoding or resp.encoding
    return resp.text


def clean_text(text: str) -> str:
    text = "" if text is None else str(text)
    text = text.replace("\u3000", " ")
    text = text.replace("\xa0", " ")
    text = re.sub(r"\s+", " ", text)
    return text.strip()


def split_region_name(region_text: str) -> tuple[str | None, str]:
    """
    [四川]成都市 -> (四川, 成都市)
    [各省]北京市 -> (各省, 北京市)
    广州市 -> (None, 广州市)
    """
    region_text = clean_text(region_text)
    m = re.match(r"^\[([^\]]+)\](.+)$", region_text)
    if m:
        return m.group(1).strip(), m.group(2).strip()
    return None, region_text


def get_next_page_url(soup: BeautifulSoup) -> str | None:
    a = soup.select_one("a[rel='next']")
    if a and a.get("href"):
        return urljoin(BASE_URL, a["href"])

    for a in soup.find_all("a", href=True):
        if clean_text(a.get_text()) == "下一页":
            return urljoin(BASE_URL, a["href"])
    return None


def extract_records_from_page(html: str) -> list[dict]:
    """
    直接从整页全文中做全局正则提取，兼容:
    1 [各省]重庆市 3190.47万 82370km²
    129 [台湾]新北市 402.45万人 2052km²
    93 [四川]凉山彝族自治州 491.1万 60294.4km²
    以及三沙市这种面积缺失但后面仍出现 km² 的情况
    """
    soup = BeautifulSoup(html, "lxml")
    text = soup.get_text(" ", strip=True)
    text = clean_text(text)

    pattern = re.compile(
        r"(?<!\d)"
        r"(?P<rank>\d{1,3})\s+"
        r"(?P<region>\[[^\]]+\][^\s]+)\s+"
        r"(?P<pop>\d+(?:\.\d+)?)万人?\s+"
        r"(?:(?P<area>\d+(?:\.\d+)?)\s*)?km(?:²|2)",
        flags=re.IGNORECASE,
    )

    records = []
    seen = set()

    for m in pattern.finditer(text):
        rank = int(m.group("rank"))
        region_text = m.group("region")
        pop_wan = float(m.group("pop"))
        area_raw = m.group("area")

        area_sqkm = float(area_raw) if area_raw is not None else None

        province, city_name = split_region_name(region_text)
        city_name = clean_text(city_name)

        if city_name == "三沙市" and area_sqkm is None:
            area_sqkm = 27.0

        key = (rank, city_name)
        if key in seen:
            continue
        seen.add(key)

        records.append({
            "rank": rank,
            "province": province,
            "city_name": city_name,
            "resident_population_wan": pop_wan,
            "area_sqkm": area_sqkm,
            "raw_match": m.group(0),
        })

    return records


def scrape_all_pages() -> pd.DataFrame:
    page_url = CATEGORY_URL
    seen_pages = set()
    all_rows = []

    while page_url and page_url not in seen_pages:
        print(f"抓取列表页: {page_url}")
        seen_pages.add(page_url)

        html = fetch(page_url)
        soup = BeautifulSoup(html, "lxml")

        rows = extract_records_from_page(html)
        print(f"  本页提取: {len(rows)} 条")
        all_rows.extend(rows)

        page_url = get_next_page_url(soup)
        time.sleep(SLEEP_SEC)

    df = pd.DataFrame(all_rows)
    if df.empty:
        return df

    df = (
        df.sort_values(["rank", "city_name"])
          .drop_duplicates(subset=["rank"], keep="first")
          .reset_index(drop=True)
    )
    return df


def filter_only_city(df: pd.DataFrame) -> pd.DataFrame:
    """
    只保留名称以“市”结尾的记录
    """
    if df.empty:
        return df.copy()

    out = df[df["city_name"].astype(str).str.endswith("市", na=False)].copy()
    out = out.sort_values(["rank", "city_name"]).reset_index(drop=True)
    return out


def main():
    os.makedirs(OUTPUT_DIR, exist_ok=True)

    df_all = scrape_all_pages()

    if df_all.empty:
        print("\n没有抓到任何数据。")
        print("建议检查:")
        print("1. 网络是否可访问该网站")
        print("2. 网站是否返回了异常页面")
        print("3. 可临时打印页面前 2000 字符检查实际返回内容")
        return

    df_city = filter_only_city(df_all)

    df_all.to_csv(OUTPUT_ALL_CSV, index=False, encoding="utf-8-sig")
    df_city.to_csv(OUTPUT_CITY_CSV, index=False, encoding="utf-8-sig")

    print(f"\n已输出: {OUTPUT_ALL_CSV}")
    print(f"原始记录数: {len(df_all)}")

    print(f"\n已输出: {OUTPUT_CITY_CSV}")
    print(f"仅城市记录数: {len(df_city)}")

    sansha = df_all[df_all["city_name"] == "三沙市"]
    if not sansha.empty:
        print("\n三沙市记录:")
        print(sansha.to_string(index=False))

    print("\n原始结果前 20 条:")
    print(df_all.head(20).to_string(index=False))

    print("\n仅城市结果前 20 条:")
    print(df_city.head(20).to_string(index=False))


if __name__ == "__main__":
    main()
