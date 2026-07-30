# -*- coding: utf-8 -*-
"""Reusable direct-formula calculations for residence/contact artifacts.

Filesystem locations are supplied by callers. The workflow entry points are
``build_spatial_mixing_inputs.py`` for cities and
``build_province_spatial_mixing_inputs.py`` for province-level units.

For each observed off-diagonal city pair j -> i:

    F_ij = sqrt(
        move_out_index_j * share_out(j -> i)
        * move_in_index_i * share_in(i <- j)
    )

    P_ij = F_ij * scale_factor / population_j

The diagonal probability is back-filled as:

    P_jj = 1 - sum_{i != j} P_ij

so that each origin column sums to 1.
"""

from __future__ import annotations

import glob
import json
import os
import re
import subprocess
from collections import defaultdict
from dataclasses import dataclass

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
import numpy as np
import pandas as pd

try:
    from pypinyin import lazy_pinyin
except ImportError:
    lazy_pinyin = None


def configure_matplotlib_fonts() -> str | None:
    candidate_fonts = [
        "Microsoft YaHei",
        "SimHei",
        "Microsoft JhengHei",
        "Noto Sans CJK SC",
        "Arial Unicode MS",
    ]
    available_fonts = {font.name for font in font_manager.fontManager.ttflist}
    for font_name in candidate_fonts:
        if font_name in available_fonts:
            plt.rcParams["font.family"] = "sans-serif"
            plt.rcParams["font.sans-serif"] = [font_name, "DejaVu Sans"]
            plt.rcParams["axes.unicode_minus"] = False
            return font_name
    plt.rcParams["axes.unicode_minus"] = False
    return None


MATPLOTLIB_CJK_FONT = configure_matplotlib_fonts()
ANNOTATION_FONT_FAMILY = "sans-serif" if MATPLOTLIB_CJK_FONT else "monospace"

BUILT_UP_AREA_PRIMARY_REL_TOL = 0.15
BUILT_UP_AREA_PRIMARY_ABS_TOL = 5.0
PREFECTURE_SCOPE_TYPES = {"prefecture_level_city", "municipality"}
SUPPORTED_RANK_DATA_TYPES = {"cityrank", "provincerank"}
CITY_ALIASES = {
    "昌都地区": "昌都市",
    "哈密地区": "哈密市",
    "林芝地区": "林芝市",
    "那曲地区": "那曲市",
    "山南地区": "山南市",
    "吐鲁番地区": "吐鲁番市",
}
BUILT_UP_AREA_NAME_ALIASES = {
    "北京": "北京市",
    "天津": "天津市",
    "上海": "上海市",
    "重庆": "重庆市",
}
TRANSLITERATION_OVERRIDES = {
    "北京市": "Beijing",
    "天津市": "Tianjin",
    "上海市": "Shanghai",
    "重庆市": "Chongqing",
    "香港": "Hong Kong",
    "澳门": "Macau",
}
PROVINCE_SUPERGROUP_OVERRIDES = {
    "北京市": "京津冀",
    "天津市": "京津冀",
    "河北": "京津冀",
    "上海市": "长三角",
    "江苏": "长三角",
    "浙江": "长三角",
    "重庆市": "成渝",
    "四川": "成渝",
}
# Beijing: the 2024 yearbook does not provide Beijing's built-up area, so we
# fall back to the 2020 Beijing Statistical Yearbook value (城镇建设用地 1599 km²).
BEIJING_BUILT_UP_AREA_OVERRIDE_SQKM = 1599.0
# Sansha: tiny island city with negligible built-up footprint.
SANSHA_BUILT_UP_AREA_OVERRIDE_SQKM = 3.08
EXCLUDED_FROM_ROAD_AREA_FALLBACK = {"三沙市"}
PROVINCE_NEIGHBOR_BLOCKS = (
    ("北京市", "天津市", "河北"),
    ("上海市", "江苏"),
    ("重庆市", "四川"),
)
@dataclass(frozen=True)
class ScopeFilter:
    scope: str
    label: str
    allowed_unit_codes: set[str]
    allowed_unit_norms: set[str]
    manifest_count: int


def clean_text(value: object) -> str:
    text = "" if value is None else str(value)
    text = text.replace("\u3000", " ")
    text = text.replace("\xa0", " ")
    text = " ".join(text.split())
    return text.strip()


def normalize_city_name(name: object) -> str:
    city = clean_text(name).replace(" ", "")
    return CITY_ALIASES.get(city, city)


def remove_admin_suffix(name: object) -> str:
    text = clean_text(name)
    suffixes = [
        "维吾尔自治区",
        "壮族自治区",
        "回族自治区",
        "特别行政区",
        "自治州",
        "自治区",
        "行政区划",
        "地区",
        "省",
        "市",
        "盟",
        "县",
    ]
    for suffix in suffixes:
        if text.endswith(suffix):
            return text[: -len(suffix)]
    return text


def transliterate_name(name: object) -> str:
    text = clean_text(name)
    if not text:
        return ""

    if text in TRANSLITERATION_OVERRIDES:
        return TRANSLITERATION_OVERRIDES[text]

    stripped = remove_admin_suffix(text)
    if stripped in TRANSLITERATION_OVERRIDES:
        return TRANSLITERATION_OVERRIDES[stripped]

    if lazy_pinyin is None:
        return stripped or text

    syllables = lazy_pinyin(stripped, errors="ignore")
    if not syllables:
        return stripped or text
    return "".join(part.capitalize() for part in syllables)


def normalize_yearbook_city_name(name: object) -> str:
    city = clean_text(name).replace(" ", "")
    city = BUILT_UP_AREA_NAME_ALIASES.get(city, city)
    return normalize_city_name(city)


def list_mobility_csv_files(input_dir: str, allowed_unit_codes: set[str] | None = None) -> list[str]:
    csv_files = sorted(glob.glob(os.path.join(input_dir, "*_mobility.csv")))
    if allowed_unit_codes is None:
        if not csv_files:
            raise FileNotFoundError(f"No *_mobility.csv files found under: {input_dir}")
        return csv_files

    filtered_files: list[str] = []
    code_pattern = re.compile(r"_(\d{6})_\d{4}_\d{2}_mobility\.csv$")
    for file_path in csv_files:
        match = code_pattern.search(os.path.basename(file_path))
        if match and match.group(1) in allowed_unit_codes:
            filtered_files.append(file_path)

    if not filtered_files:
        raise FileNotFoundError(
            f"No *_mobility.csv files matched the requested scope under: {input_dir}"
        )
    return filtered_files


def load_manifest_df(input_dir: str) -> pd.DataFrame:
    manifest_path = os.path.join(input_dir, "unit_manifest.csv")
    if not os.path.exists(manifest_path):
        raise FileNotFoundError(f"unit_manifest.csv not found under: {input_dir}")

    df = pd.read_csv(
        manifest_path,
        dtype=str,
        usecols=["unit_code", "unit_name", "unit_type"],
        encoding="utf-8-sig",
    )
    df["unit_code"] = df["unit_code"].map(clean_text)
    df["unit_name"] = df["unit_name"].map(clean_text)
    df["unit_type"] = df["unit_type"].map(clean_text)
    df["unit_norm"] = df["unit_name"].map(normalize_city_name)
    df = df.drop_duplicates(subset=["unit_code"]).reset_index(drop=True)
    return df


def build_scope_filter(manifest_df: pd.DataFrame, scope: str) -> ScopeFilter:
    if scope == "all":
        selected = manifest_df.copy()
        label = "all manifest units"
    elif scope == "prefecture_only":
        selected = manifest_df[manifest_df["unit_type"].isin(PREFECTURE_SCOPE_TYPES)].copy()
        label = "prefecture-level cities + municipalities"
    else:
        raise ValueError(f"Unsupported scope: {scope}")

    return ScopeFilter(
        scope=scope,
        label=label,
        allowed_unit_codes=set(selected["unit_code"].tolist()),
        allowed_unit_norms=set(selected["unit_norm"].tolist()),
        manifest_count=int(len(selected)),
    )


def read_one_mobility_csv(file_path: str, scope_filter: ScopeFilter, *, rank_data_type: str = "cityrank") -> tuple[pd.DataFrame, pd.DataFrame]:
    if rank_data_type not in SUPPORTED_RANK_DATA_TYPES:
        raise ValueError(f"Unsupported rank data type: {rank_data_type}")
    usecols = [
        "date",
        "unit_code",
        "unit_name",
        "move_type",
        "data_type",
        "counterpart_name",
        "value",
    ]
    df = pd.read_csv(
        file_path,
        dtype=str,
        usecols=usecols,
        encoding="utf-8-sig",
    )

    if df.empty:
        return pd.DataFrame(), pd.DataFrame()

    for column in ["date", "unit_code", "unit_name", "move_type", "data_type", "counterpart_name"]:
        df[column] = df[column].map(clean_text)

    df["value"] = pd.to_numeric(df["value"], errors="coerce")
    df = df.dropna(subset=["date", "unit_code", "unit_name", "move_type", "data_type", "value"])
    if df.empty:
        return pd.DataFrame(), pd.DataFrame()

    df = df[df["unit_code"].isin(scope_filter.allowed_unit_codes)].copy()
    if df.empty:
        return pd.DataFrame(), pd.DataFrame()

    df["unit_norm"] = df["unit_name"].map(normalize_city_name)
    df["counterpart_norm"] = df["counterpart_name"].map(normalize_city_name)

    history_df = df[df["data_type"] == "historycurve"].copy()
    rank_df = df[df["data_type"] == rank_data_type].copy()
    return history_df, rank_df


def load_all_mobility_data(input_dir: str, scope_filter: ScopeFilter, *, rank_data_type: str = "cityrank") -> tuple[pd.DataFrame, pd.DataFrame]:
    if rank_data_type not in SUPPORTED_RANK_DATA_TYPES:
        raise ValueError(f"Unsupported rank data type: {rank_data_type}")
    history_frames: list[pd.DataFrame] = []
    rank_frames: list[pd.DataFrame] = []

    csv_files = list_mobility_csv_files(input_dir, scope_filter.allowed_unit_codes)
    total_files = len(csv_files)

    for file_index, file_path in enumerate(csv_files, start=1):
        file_name = os.path.basename(file_path)
        print(f"[{file_index}/{total_files}] Reading {file_name}")
        history_df, rank_df = read_one_mobility_csv(
            file_path,
            scope_filter,
            rank_data_type=rank_data_type,
        )
        if not history_df.empty:
            history_frames.append(history_df)
        if not rank_df.empty:
            rank_frames.append(rank_df)

    if not history_frames or not rank_frames:
        raise ValueError(
            "Failed to load usable historycurve/"
            f"{rank_data_type} data from input directory."
        )

    history_all = pd.concat(history_frames, ignore_index=True)
    rank_all = pd.concat(rank_frames, ignore_index=True)
    return history_all, rank_all


def build_indices(history_df: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    history_df = history_df.copy()
    history_df = history_df[history_df["counterpart_name"] == "migration_scale_index"].copy()
    if history_df.empty:
        raise ValueError("No historycurve migration_scale_index rows found.")

    deduped = (
        history_df.sort_values(["date", "unit_code", "move_type"])
        .drop_duplicates(subset=["date", "unit_code", "move_type"], keep="last")
        .copy()
    )

    in_index = deduped[deduped["move_type"] == "move_in"][
        ["date", "unit_code", "unit_name", "unit_norm", "value"]
    ].rename(
        columns={
            "unit_code": "dest_code",
            "unit_name": "dest_name",
            "unit_norm": "dest_norm",
            "value": "move_in_index",
        }
    )

    out_index = deduped[deduped["move_type"] == "move_out"][
        ["date", "unit_code", "unit_name", "unit_norm", "value"]
    ].rename(
        columns={
            "unit_code": "origin_code",
            "unit_name": "origin_name",
            "unit_norm": "origin_norm",
            "value": "move_out_index",
        }
    )
    return in_index, out_index


def build_move_in_od(cityrank_df: pd.DataFrame, in_index: pd.DataFrame, scope_filter: ScopeFilter) -> pd.DataFrame:
    move_in = cityrank_df[cityrank_df["move_type"] == "move_in"].copy()
    move_in = move_in.rename(
        columns={
            "unit_code": "dest_code",
            "unit_name": "dest_name",
            "unit_norm": "dest_norm",
            "counterpart_name": "origin_name_from_in",
            "counterpart_norm": "origin_norm",
            "value": "share_in_percent",
        }
    )

    move_in = move_in[
        move_in["origin_norm"].isin(scope_filter.allowed_unit_norms)
        & move_in["dest_norm"].isin(scope_filter.allowed_unit_norms)
    ].copy()

    move_in["share_in_fraction"] = move_in["share_in_percent"] / 100.0
    merged = move_in.merge(
        in_index[["date", "dest_code", "move_in_index"]],
        on=["date", "dest_code"],
        how="left",
        validate="many_to_one",
    )
    merged = merged.dropna(subset=["move_in_index", "share_in_fraction", "origin_norm", "dest_norm"])
    merged["scale_from_move_in"] = merged["move_in_index"] * merged["share_in_fraction"]
    keep_cols = [
        "date",
        "origin_norm",
        "dest_norm",
        "origin_name_from_in",
        "dest_name",
        "dest_code",
        "share_in_percent",
        "move_in_index",
        "scale_from_move_in",
    ]
    return merged[keep_cols]


def build_move_out_od(cityrank_df: pd.DataFrame, out_index: pd.DataFrame, scope_filter: ScopeFilter) -> pd.DataFrame:
    move_out = cityrank_df[cityrank_df["move_type"] == "move_out"].copy()
    move_out = move_out.rename(
        columns={
            "unit_code": "origin_code",
            "unit_name": "origin_name",
            "unit_norm": "origin_norm",
            "counterpart_name": "dest_name_from_out",
            "counterpart_norm": "dest_norm",
            "value": "share_out_percent",
        }
    )

    move_out = move_out[
        move_out["origin_norm"].isin(scope_filter.allowed_unit_norms)
        & move_out["dest_norm"].isin(scope_filter.allowed_unit_norms)
    ].copy()

    move_out["share_out_fraction"] = move_out["share_out_percent"] / 100.0
    merged = move_out.merge(
        out_index[["date", "origin_code", "move_out_index"]],
        on=["date", "origin_code"],
        how="left",
        validate="many_to_one",
    )
    merged = merged.dropna(subset=["move_out_index", "share_out_fraction", "origin_norm", "dest_norm"])
    merged["scale_from_move_out"] = merged["move_out_index"] * merged["share_out_fraction"]
    keep_cols = [
        "date",
        "origin_norm",
        "dest_norm",
        "origin_name",
        "origin_code",
        "dest_name_from_out",
        "share_out_percent",
        "move_out_index",
        "scale_from_move_out",
    ]
    return merged[keep_cols]


def load_population_lookup(population_csv: str, allowed_unit_norms: set[str]) -> pd.DataFrame:
    df = pd.read_csv(population_csv, encoding="utf-8-sig")
    df["province"] = df["province"].astype(str).str.strip()
    df["city_name"] = df["city_name"].astype(str).str.strip()
    df["area_sqkm"] = pd.to_numeric(df["area_sqkm"], errors="coerce")
    df["city_norm"] = df["city_name"].map(normalize_city_name)
    df["resident_population_wan"] = pd.to_numeric(df["resident_population_wan"], errors="coerce")
    df = df.dropna(subset=["city_norm", "resident_population_wan", "area_sqkm"]).copy()
    df = df[df["area_sqkm"] > 0.0].copy()
    df["population_persons"] = df["resident_population_wan"] * 10000.0
    df = df[df["city_norm"].isin(allowed_unit_norms)].copy()
    df = df.sort_values(["city_norm", "city_name"]).drop_duplicates(subset=["city_norm"], keep="first")
    return df[
        [
            "province",
            "city_name",
            "city_norm",
            "resident_population_wan",
            "population_persons",
            "area_sqkm",
        ]
    ].reset_index(drop=True)


def load_coordinate_lookup(coordinate_csv: str, allowed_unit_norms: set[str]) -> pd.DataFrame:
    df = pd.read_csv(coordinate_csv, encoding="utf-8-sig")
    df["unit_name"] = df["unit_name"].astype(str).str.strip()
    df["city_norm"] = df["unit_name"].map(normalize_city_name)
    df["wgs84_lng"] = pd.to_numeric(df["wgs84_lng"], errors="coerce")
    df["wgs84_lat"] = pd.to_numeric(df["wgs84_lat"], errors="coerce")
    df = df.dropna(subset=["city_norm", "wgs84_lng", "wgs84_lat"]).copy()
    df = df[df["city_norm"].isin(allowed_unit_norms)].copy()
    df = df.sort_values(["city_norm", "unit_name"]).drop_duplicates(subset=["city_norm"], keep="first")
    return df[["unit_name", "city_norm", "wgs84_lng", "wgs84_lat"]].reset_index(drop=True)


def load_excel_sheet_via_pandas(workbook_path: str, sheet_name: str) -> pd.DataFrame:
    try:
        df = pd.read_excel(workbook_path, sheet_name=sheet_name, header=None)
    except ImportError as exc:
        raise RuntimeError("pandas xls reader is unavailable") from exc
    return df


def load_excel_sheet_via_excel_com(workbook_path: str, sheet_name: str) -> pd.DataFrame:
    if os.name != "nt":
        raise RuntimeError("Excel COM fallback is only available on Windows.")

    escaped_path = os.path.abspath(workbook_path).replace("'", "''")
    escaped_sheet = sheet_name.replace("'", "''")
    ps_script = f"""
[Console]::OutputEncoding = [System.Text.Encoding]::UTF8
$ErrorActionPreference = 'Stop'
$path = '{escaped_path}'
$sheetName = '{escaped_sheet}'
$excel = $null
$workbook = $null
try {{
    $excel = New-Object -ComObject Excel.Application
    $excel.Visible = $false
    $excel.DisplayAlerts = $false
    $workbook = $excel.Workbooks.Open($path, 0, $true)
    $worksheet = $workbook.Worksheets.Item($sheetName)
    $usedRange = $worksheet.UsedRange
    $rowCount = [int]$usedRange.Rows.Count
    $colCount = [int]$usedRange.Columns.Count
    $values = $usedRange.Value2
    $rows = New-Object System.Collections.Generic.List[object]
    for ($r = 1; $r -le $rowCount; $r++) {{
        $obj = [ordered]@{{}}
        for ($c = 1; $c -le $colCount; $c++) {{
            if ($rowCount -eq 1 -and $colCount -eq 1) {{
                $value = $values
            }} elseif ($rowCount -eq 1) {{
                $value = $values[$c]
            }} elseif ($colCount -eq 1) {{
                $value = $values[$r]
            }} else {{
                $value = $values[$r, $c]
            }}
            if ($null -eq $value) {{
                $obj["C$c"] = $null
            }} else {{
                $obj["C$c"] = [string]$value
            }}
        }}
        $rows.Add([PSCustomObject]$obj)
    }}
    $rows | ConvertTo-Json -Compress -Depth 3
}} finally {{
    if ($workbook -ne $null) {{ $workbook.Close($false) }}
    if ($excel -ne $null) {{ $excel.Quit() }}
}}
""".strip()

    completed = subprocess.run(
        ["powershell", "-NoProfile", "-Command", ps_script],
        check=True,
        capture_output=True,
        text=True,
        encoding="utf-8",
    )
    payload = completed.stdout.strip()
    if not payload:
        return pd.DataFrame()

    records = json.loads(payload)
    if isinstance(records, dict):
        records = [records]

    df = pd.DataFrame(records)
    if df.empty:
        return df

    df.columns = list(range(df.shape[1]))
    return df


def load_excel_sheet_via_oledb(workbook_path: str, sheet_name: str) -> pd.DataFrame:
    if os.name != "nt":
        raise RuntimeError("PowerShell OLEDB fallback is only available on Windows.")

    escaped_path = os.path.abspath(workbook_path).replace("'", "''")
    escaped_sheet = sheet_name.replace("'", "''")
    ps_script = f"""
[Console]::OutputEncoding = [System.Text.Encoding]::UTF8
$path = '{escaped_path}'
$sheet = '{escaped_sheet}$'
$connStr = "Provider=Microsoft.ACE.OLEDB.12.0;Data Source=$path;Extended Properties='Excel 8.0;HDR=No;IMEX=1'"
$conn = New-Object System.Data.OleDb.OleDbConnection($connStr)
$conn.Open()
try {{
    $cmd = $conn.CreateCommand()
    $cmd.CommandText = "SELECT * FROM [$sheet]"
    $adapter = New-Object System.Data.OleDb.OleDbDataAdapter($cmd)
    $dt = New-Object System.Data.DataTable
    [void]$adapter.Fill($dt)

    $rows = foreach ($dr in $dt.Rows) {{
        $obj = [ordered]@{{}}
        foreach ($col in $dt.Columns) {{
            $value = $dr[$col]
            if ($value -eq $null) {{
                $obj[$col.ColumnName] = $null
            }} else {{
                $obj[$col.ColumnName] = [string]$value
            }}
        }}
        [PSCustomObject]$obj
    }}

    $rows | ConvertTo-Json -Compress -Depth 3
}} finally {{
    $conn.Close()
}}
""".strip()

    completed = subprocess.run(
        ["powershell", "-NoProfile", "-Command", ps_script],
        check=True,
        capture_output=True,
        text=True,
        encoding="utf-8",
    )
    payload = completed.stdout.strip()
    if not payload:
        return pd.DataFrame()

    records = json.loads(payload)
    if isinstance(records, dict):
        records = [records]

    df = pd.DataFrame(records)
    if df.empty:
        return df

    df.columns = list(range(df.shape[1]))
    return df


def load_yearbook_sheet(workbook_path: str, sheet_name: str) -> pd.DataFrame:
    loaders = (
        load_excel_sheet_via_pandas,
        load_excel_sheet_via_excel_com,
        load_excel_sheet_via_oledb,
    )
    last_error: Exception | None = None

    for loader in loaders:
        try:
            df = loader(workbook_path, sheet_name)
        except Exception as exc:  # pragma: no cover - platform/dependency fallback
            last_error = exc
            continue
        if not df.empty:
            df = df.copy()
            df.columns = list(range(df.shape[1]))
        return df

    raise RuntimeError(
        f"Failed to load sheet {sheet_name!r} from {workbook_path!r}. "
        f"Last error: {last_error}"
    )


def choose_best_yearbook_rows(df: pd.DataFrame) -> pd.DataFrame:
    if df.empty:
        return df.copy()

    scored = df.copy()
    scored["name_pref"] = scored["yearbook_city_name"].map(
        lambda value: 1 if clean_text(value).endswith("市") else 0
    )
    scored["non_missing_count"] = scored.notna().sum(axis=1)
    scored = scored.sort_values(
        ["city_norm", "name_pref", "non_missing_count", "yearbook_city_name"],
        ascending=[True, False, False, True],
    )
    scored = scored.drop_duplicates(subset=["city_norm"], keep="first").copy()
    return scored.drop(columns=["name_pref", "non_missing_count"])


def load_built_up_area_table(built_up_area_xls: str, city_df: pd.DataFrame) -> pd.DataFrame:
    city_norms = set(city_df["city_norm"].tolist())

    roads_raw = load_yearbook_sheet(built_up_area_xls, "8-2")
    metrics_raw = load_yearbook_sheet(built_up_area_xls, "1-2")

    if roads_raw.shape[1] < 6:
        raise ValueError("Sheet 8-2 does not contain the expected road columns.")
    if metrics_raw.shape[1] < 8:
        raise ValueError("Sheet 1-2 does not contain the expected road-density columns.")

    roads = pd.DataFrame(
        {
            "yearbook_city_name": roads_raw.iloc[:, 0].map(clean_text),
            "road_area_total_10k_sqm": pd.to_numeric(roads_raw.iloc[:, 3], errors="coerce"),
            "road_length_built_km": pd.to_numeric(roads_raw.iloc[:, 2], errors="coerce"),
            "road_area_built_10k_sqm": pd.to_numeric(roads_raw.iloc[:, 5], errors="coerce"),
        }
    )
    roads["city_norm"] = roads["yearbook_city_name"].map(normalize_yearbook_city_name)
    roads = roads[roads["city_norm"].isin(city_norms)].copy()
    roads = choose_best_yearbook_rows(roads)

    metrics = pd.DataFrame(
        {
            "yearbook_city_name": metrics_raw.iloc[:, 0].map(clean_text),
            "road_area_per_capita_sqm": pd.to_numeric(metrics_raw.iloc[:, 5], errors="coerce"),
            "road_network_density_km_per_sqkm": pd.to_numeric(metrics_raw.iloc[:, 6], errors="coerce"),
            "road_area_rate_pct": pd.to_numeric(metrics_raw.iloc[:, 7], errors="coerce"),
        }
    )
    metrics["city_norm"] = metrics["yearbook_city_name"].map(normalize_yearbook_city_name)
    metrics = metrics[metrics["city_norm"].isin(city_norms)].copy()
    metrics = choose_best_yearbook_rows(metrics)

    built_up = city_df[["city_norm", "city_name", "area_sqkm"]].copy()
    built_up = built_up.merge(
        roads.drop(columns=["yearbook_city_name"]),
        on="city_norm",
        how="left",
    )
    built_up = built_up.merge(
        metrics.drop(columns=["yearbook_city_name"]),
        on="city_norm",
        how="left",
    )

    road_area_ratio_mask = (
        built_up["road_area_total_10k_sqm"].notna()
        & built_up["road_area_built_10k_sqm"].notna()
        & (built_up["road_area_total_10k_sqm"] > 0.0)
        & (built_up["road_area_built_10k_sqm"] > 0.0)
    )
    if not road_area_ratio_mask.any():
        raise ValueError(
            "No cities contain both road_area_total_10k_sqm and road_area_built_10k_sqm."
        )

    road_area_total_sum = float(
        built_up.loc[road_area_ratio_mask, "road_area_total_10k_sqm"].sum()
    )
    road_area_built_sum = float(
        built_up.loc[road_area_ratio_mask, "road_area_built_10k_sqm"].sum()
    )
    if road_area_total_sum <= 0.0 or road_area_built_sum <= 0.0:
        raise ValueError("Road-area totals used for imputation must be positive.")

    road_area_total_to_built_ratio = road_area_total_sum / road_area_built_sum
    road_area_fallback_mask = (
        built_up["road_area_built_10k_sqm"].isna()
        & built_up["road_area_total_10k_sqm"].notna()
        & (built_up["road_area_total_10k_sqm"] > 0.0)
        & (~built_up["city_name"].isin(EXCLUDED_FROM_ROAD_AREA_FALLBACK))
    )
    built_up.loc[road_area_fallback_mask, "road_area_built_10k_sqm"] = built_up.loc[
        road_area_fallback_mask, "road_area_total_10k_sqm"
    ] / road_area_total_to_built_ratio
    built_up["built_up_road_area_10k_sqm"] = built_up["road_area_built_10k_sqm"]

    built_up["built_up_area_primary_sqkm"] = (
        built_up["road_length_built_km"] / built_up["road_network_density_km_per_sqkm"]
    )
    built_up["built_up_area_secondary_sqkm"] = (
        built_up["road_area_built_10k_sqm"] / built_up["road_area_rate_pct"]
    )

    invalid_primary = (
        built_up["road_length_built_km"].isna()
        | built_up["road_network_density_km_per_sqkm"].isna()
        | (built_up["road_length_built_km"] <= 0.0)
        | (built_up["road_network_density_km_per_sqkm"] <= 0.0)
    )
    invalid_secondary = (
        built_up["road_area_built_10k_sqm"].isna()
        | built_up["road_area_rate_pct"].isna()
        | (built_up["road_area_built_10k_sqm"] <= 0.0)
        | (built_up["road_area_rate_pct"] <= 0.0)
    )
    built_up.loc[invalid_primary, "built_up_area_primary_sqkm"] = np.nan
    built_up.loc[invalid_secondary, "built_up_area_secondary_sqkm"] = np.nan

    built_up["built_up_area_sqkm"] = built_up["built_up_area_primary_sqkm"]
    fallback_mask = (
        built_up["built_up_area_sqkm"].isna()
        & built_up["built_up_area_secondary_sqkm"].notna()
    )
    built_up.loc[fallback_mask, "built_up_area_sqkm"] = built_up.loc[
        fallback_mask, "built_up_area_secondary_sqkm"
    ]

    built_up.loc[
        built_up["city_name"] == "北京市",
        "built_up_area_sqkm",
    ] = BEIJING_BUILT_UP_AREA_OVERRIDE_SQKM

    sansha_mask = (
        (built_up["city_name"] == "三沙市")
        & built_up["built_up_area_sqkm"].isna()
    )
    built_up.loc[sansha_mask, "built_up_area_sqkm"] = SANSHA_BUILT_UP_AREA_OVERRIDE_SQKM

    both_mask = (
        built_up["built_up_area_primary_sqkm"].notna()
        & built_up["built_up_area_secondary_sqkm"].notna()
    )
    built_up["built_up_area_validation_abs_diff_sqkm"] = np.nan
    built_up["built_up_area_validation_rel_diff"] = np.nan
    built_up.loc[both_mask, "built_up_area_validation_abs_diff_sqkm"] = (
        built_up.loc[both_mask, "built_up_area_primary_sqkm"]
        - built_up.loc[both_mask, "built_up_area_secondary_sqkm"]
    ).abs()
    built_up.loc[both_mask, "built_up_area_validation_rel_diff"] = (
        built_up.loc[both_mask, "built_up_area_validation_abs_diff_sqkm"]
        / built_up.loc[both_mask, ["built_up_area_primary_sqkm", "built_up_area_secondary_sqkm"]]
        .max(axis=1)
        .replace(0.0, np.nan)
    )

    warn_mask = (
        built_up["built_up_area_validation_abs_diff_sqkm"].notna()
        & (
            (built_up["built_up_area_validation_rel_diff"] > BUILT_UP_AREA_PRIMARY_REL_TOL)
            & (built_up["built_up_area_validation_abs_diff_sqkm"] > BUILT_UP_AREA_PRIMARY_ABS_TOL)
        )
    )
    if warn_mask.any():
        warn_cities = built_up.loc[warn_mask, "city_name"].tolist()
        print(
            "Built-up area validation warning for cities with large primary/secondary "
            f"differences: {warn_cities[:20]}"
        )

    return built_up


def build_model_dataset(move_in_od: pd.DataFrame, move_out_od: pd.DataFrame, population_df: pd.DataFrame, coordinate_df: pd.DataFrame | None, include_self_flows: bool, min_fij: float) -> pd.DataFrame:
    detail_df = move_in_od.merge(
        move_out_od,
        on=["date", "origin_norm", "dest_norm"],
        how="inner",
        validate="one_to_one",
    )
    if not include_self_flows:
        detail_df = detail_df[detail_df["origin_norm"] != detail_df["dest_norm"]].copy()

    detail_df["flow_from_move_in"] = detail_df["scale_from_move_in"].astype(float)
    detail_df["flow_from_move_out"] = detail_df["scale_from_move_out"].astype(float)
    detail_df["F_ij"] = np.sqrt(detail_df["flow_from_move_in"] * detail_df["flow_from_move_out"])
    detail_df = detail_df[detail_df["F_ij"] > max(min_fij, 0.0)].copy()
    detail_df["log_F_ij"] = np.log(detail_df["F_ij"])

    population_subset = population_df[
        ["city_name", "city_norm", "resident_population_wan", "population_persons"]
    ]
    origin_pop = population_subset.rename(
        columns={
            "city_name": "origin_population_name",
            "city_norm": "origin_norm",
            "resident_population_wan": "origin_population_wan",
            "population_persons": "origin_population_persons",
        }
    )
    dest_pop = population_subset.rename(
        columns={
            "city_name": "dest_population_name",
            "city_norm": "dest_norm",
            "resident_population_wan": "dest_population_wan",
            "population_persons": "dest_population_persons",
        }
    )
    detail_df = detail_df.merge(origin_pop, on="origin_norm", how="inner", validate="many_to_one")
    detail_df = detail_df.merge(dest_pop, on="dest_norm", how="inner", validate="many_to_one")
    if coordinate_df is None:
        detail_df["origin_coord_name"] = pd.NA
        detail_df["origin_lng"] = np.nan
        detail_df["origin_lat"] = np.nan
        detail_df["dest_coord_name"] = pd.NA
        detail_df["dest_lng"] = np.nan
        detail_df["dest_lat"] = np.nan
    else:
        origin_coord = coordinate_df.rename(
            columns={
                "unit_name": "origin_coord_name",
                "city_norm": "origin_norm",
                "wgs84_lng": "origin_lng",
                "wgs84_lat": "origin_lat",
            }
        )
        dest_coord = coordinate_df.rename(
            columns={
                "unit_name": "dest_coord_name",
                "city_norm": "dest_norm",
                "wgs84_lng": "dest_lng",
                "wgs84_lat": "dest_lat",
            }
        )
        detail_df = detail_df.merge(origin_coord, on="origin_norm", how="inner", validate="many_to_one")
        detail_df = detail_df.merge(dest_coord, on="dest_norm", how="inner", validate="many_to_one")
    detail_df["origin_name"] = detail_df["origin_population_name"].fillna(detail_df["origin_name"])
    detail_df["dest_name"] = detail_df["dest_population_name"].fillna(detail_df["dest_name"])
    detail_df["is_self_flow"] = detail_df["origin_norm"] == detail_df["dest_norm"]
    return detail_df.reset_index(drop=True)


def aggregate_pair_means(raw_detail_df: pd.DataFrame) -> pd.DataFrame:
    group_cols = [
        "origin_code",
        "origin_name",
        "origin_norm",
        "origin_population_wan",
        "origin_population_persons",
        "origin_lng",
        "origin_lat",
        "dest_code",
        "dest_name",
        "dest_norm",
        "dest_population_wan",
        "dest_population_persons",
        "dest_lng",
        "dest_lat",
        "is_self_flow",
    ]
    mean_df = (
        raw_detail_df.groupby(group_cols, as_index=False, dropna=False)
        .agg(
            n_days=("date", "nunique"),
            mean_move_out_index=("move_out_index", "mean"),
            mean_share_out_percent=("share_out_percent", "mean"),
            mean_flow_from_move_out=("flow_from_move_out", "mean"),
            mean_move_in_index=("move_in_index", "mean"),
            mean_share_in_percent=("share_in_percent", "mean"),
            mean_flow_from_move_in=("flow_from_move_in", "mean"),
            F_ij=("F_ij", "mean"),
        )
    )
    mean_df["log_F_ij"] = np.log(mean_df["F_ij"])
    return mean_df.sort_values(["origin_name", "dest_name"]).reset_index(drop=True)


def build_contact_city_info(city_df: pd.DataFrame, built_up_area_xls: str) -> pd.DataFrame:
    built_up_df = load_built_up_area_table(built_up_area_xls, city_df)
    merged = city_df.merge(
        built_up_df[
            [
                "city_norm",
                "built_up_area_sqkm",
                "built_up_road_area_10k_sqm",
                "road_area_per_capita_sqm",
            ]
        ],
        on="city_norm",
        how="left",
        validate="one_to_one",
    )
    merged["city_name_zh"] = merged["city_name"]
    merged["province_name_zh"] = np.where(
        merged["unit_type"] == "municipality",
        merged["city_name"],
        merged["population_province"],
    )
    merged["city_name_en"] = merged["city_name_zh"].map(transliterate_name)
    merged["province_name_en"] = merged["province_name_zh"].map(transliterate_name)
    merged["population_persons_contact"] = merged["population_persons"]

    numeric_cols = [
        "population_persons_contact",
        "area_sqkm",
        "built_up_area_sqkm",
        "built_up_road_area_10k_sqm",
        "road_area_per_capita_sqm",
    ]
    for col in numeric_cols:
        merged[col] = pd.to_numeric(merged[col], errors="coerce")

    if merged["built_up_area_sqkm"].isna().any():
        missing_rows = merged.loc[
            merged["built_up_area_sqkm"].isna(),
            "city_name",
        ].tolist()
        raise ValueError(
            "Built-up area table could not provide built-up area for cities: "
            + ", ".join(sorted(missing_rows))
        )

    return merged.reset_index(drop=True)


def build_residence_contact_city_params(contact_city_info_df: pd.DataFrame) -> pd.DataFrame:
    out = contact_city_info_df.copy()
    population_counts = out["population_persons"].to_numpy(dtype=float)
    road_data_available = (
        out["built_up_road_area_10k_sqm"].notna()
        & out["road_area_per_capita_sqm"].notna()
    ).to_numpy(dtype=bool)

    built_up_population_proxy = population_counts.copy()
    built_up_population_proxy[road_data_available] = (
        out.loc[road_data_available, "built_up_road_area_10k_sqm"].to_numpy(dtype=float)
        * 10000.0
        / out.loc[road_data_available, "road_area_per_capita_sqm"].to_numpy(dtype=float)
    )
    if np.any(built_up_population_proxy <= 0.0):
        bad = out.loc[built_up_population_proxy <= 0.0, "city_name"].tolist()
        raise ValueError(
            f"built_up_population_proxy must be positive for all cities; bad cities: {bad}"
        )
    if np.any(road_data_available & (built_up_population_proxy > population_counts)):
        bad = out.loc[
            road_data_available & (built_up_population_proxy > population_counts),
            "city_name",
        ].tolist()
        raise ValueError(
            "built_up_population_proxy must not exceed population_persons for cities with road data; "
            f"bad cities: {bad}"
        )

    built_up_areas = out["built_up_area_sqkm"].to_numpy(dtype=float)
    city_areas = out["area_sqkm"].to_numpy(dtype=float)
    non_built_population = population_counts - built_up_population_proxy
    non_built_areas = city_areas - built_up_areas

    non_built_invalid = non_built_areas <= 0.0
    if np.any(non_built_invalid):
        bad = out.loc[non_built_invalid, "city_name"].tolist()
        raise ValueError(
            "built_up_area_sqkm >= area_sqkm for some cities, making non-built-up area "
            f"non-positive and effective-density computation impossible; bad cities: {bad}"
        )

    effective_density = (
        (built_up_population_proxy / built_up_areas) * (built_up_population_proxy / population_counts)
        + (non_built_population / non_built_areas) * (non_built_population / population_counts)
    ) / 10000.0
    if np.any(~np.isfinite(effective_density)) or np.any(effective_density <= 0.0):
        bad = out.loc[
            (~np.isfinite(effective_density)) | (effective_density <= 0.0),
            "city_name",
        ].tolist()
        raise ValueError(
            f"effective_density must be positive and finite for all cities; bad cities: {bad}"
        )

    total_population = float(population_counts.sum())
    out["population_counts"] = population_counts
    out["populations"] = population_counts / total_population
    out["built_up_population_proxy"] = built_up_population_proxy
    out["non_built_population"] = non_built_population
    out["non_built_area_sqkm"] = non_built_areas
    out["effective_density"] = effective_density
    out["city_name_model"] = out.apply(
        lambda row: f"{row['city_name_en']} ({row['province_name_en']})",
        axis=1,
    )
    return out


def _spectral_order(weights: np.ndarray, labels: list[str]) -> list[int]:
    n_groups = int(weights.shape[0])
    if n_groups <= 1:
        return list(range(n_groups))

    matrix = np.array(weights, dtype=float, copy=True)
    matrix[np.isnan(matrix)] = 0.0
    np.fill_diagonal(matrix, 0.0)

    if np.allclose(matrix, 0.0):
        return sorted(range(n_groups), key=lambda idx: labels[idx])

    degree = matrix.sum(axis=1)
    laplacian = np.diag(degree) - matrix
    eigenvalues, eigenvectors = np.linalg.eigh(laplacian)

    positive = [idx for idx, value in enumerate(eigenvalues) if value > 1e-10]
    if not positive:
        return sorted(range(n_groups), key=lambda idx: (-degree[idx], labels[idx]))

    fiedler = eigenvectors[:, positive[0]]
    return list(np.argsort(fiedler, kind="stable"))


def _build_province_neighbor_blocks(provinces: set[str]) -> list[tuple[str, ...]]:
    remaining = set(provinces)
    blocks: list[tuple[str, ...]] = []

    for block in PROVINCE_NEIGHBOR_BLOCKS:
        present = tuple(province for province in block if province in remaining)
        if present:
            blocks.append(present)
            remaining.difference_update(present)

    for province in sorted(remaining):
        blocks.append((province,))

    return blocks


def build_totmat_grouped_order(contacts_matrix: np.ndarray, populations: np.ndarray, city_params_df: pd.DataFrame) -> list[int]:
    totmat = np.asarray(contacts_matrix, dtype=float) * np.asarray(populations, dtype=float)[None, :]
    symmetric = np.array(totmat, dtype=float, copy=True)
    symmetric[np.isnan(symmetric)] = 0.0
    np.fill_diagonal(symmetric, 0.0)
    symmetric = symmetric + symmetric.T

    province_to_indices: dict[str, list[int]] = defaultdict(list)
    city_labels: dict[int, str] = {}

    for idx, row in city_params_df.reset_index(drop=True).iterrows():
        province = clean_text(row["province_name_zh"])
        province_to_indices[province].append(idx)
        city_labels[idx] = clean_text(row["city_name_zh"])

    province_blocks = _build_province_neighbor_blocks(set(province_to_indices))
    block_labels = ["|".join(block) for block in province_blocks]
    block_weight = np.zeros((len(province_blocks), len(province_blocks)), dtype=float)
    for i, block_i in enumerate(province_blocks):
        idx_i = [idx for province in block_i for idx in province_to_indices[province]]
        for j, block_j in enumerate(province_blocks):
            idx_j = [idx for province in block_j for idx in province_to_indices[province]]
            block_weight[i, j] = symmetric[np.ix_(idx_i, idx_j)].sum()

    block_order_idx = _spectral_order(block_weight, block_labels)
    ordered_blocks = [province_blocks[idx] for idx in block_order_idx]

    final_order: list[int] = []
    for block in ordered_blocks:
        province_weight = np.zeros((len(block), len(block)), dtype=float)
        for i, province_i in enumerate(block):
            idx_i = province_to_indices[province_i]
            for j, province_j in enumerate(block):
                idx_j = province_to_indices[province_j]
                province_weight[i, j] = symmetric[np.ix_(idx_i, idx_j)].sum()

        province_order_idx = _spectral_order(province_weight, list(block))
        ordered_provinces = [block[idx] for idx in province_order_idx]

        for province in ordered_provinces:
            group_indices = province_to_indices[province]
            submatrix = symmetric[np.ix_(group_indices, group_indices)]
            sublabels = [city_labels[idx] for idx in group_indices]
            city_order = _spectral_order(submatrix, sublabels)
            final_order.extend(group_indices[idx] for idx in city_order)

    return final_order


def build_residence_contact_artifacts(complete_df: pd.DataFrame, city_params_df: pd.DataFrame) -> dict[str, object]:
    ordered_city_names = city_params_df["city_name"].tolist()
    probability_df = (
        complete_df.pivot(index="dest_name", columns="origin_name", values="hybrid_P_ij")
        .reindex(index=ordered_city_names, columns=ordered_city_names)
    )
    if probability_df.isna().any().any():
        raise ValueError("Probability matrix contains missing city pairs after reindexing.")

    probability_matrix = probability_df.to_numpy(dtype=float)
    population_counts = city_params_df["population_counts"].to_numpy(dtype=float)
    populations = city_params_df["populations"].to_numpy(dtype=float)
    effective_density = city_params_df["effective_density"].to_numpy(dtype=float)
    if np.any(~np.isfinite(probability_matrix)) or np.any(probability_matrix < 0.0):
        raise ValueError("Probability matrix must contain only finite non-negative values.")

    effective_presence = probability_matrix @ populations
    if np.any(effective_presence <= 0.0):
        bad = city_params_df.loc[effective_presence <= 0.0, "city_name"].tolist()
        raise ValueError(
            "Each residence row must have a positive population-weighted mass; "
            f"bad cities: {bad}"
        )
    normalized_effective_density = effective_density / effective_presence
    contacts_matrix = probability_matrix.T @ (normalized_effective_density[:, None] * probability_matrix)
    order = build_totmat_grouped_order(
        contacts_matrix=contacts_matrix,
        populations=populations,
        city_params_df=city_params_df,
    )

    probability_matrix = probability_matrix[np.ix_(order, order)]
    contacts_matrix = contacts_matrix[np.ix_(order, order)]
    population_counts = population_counts[order]
    populations = populations[order]
    effective_density = effective_density[order]
    effective_presence = effective_presence[order]
    city_params_out = city_params_df.iloc[order].reset_index(drop=True).copy()
    ordered_city_names = city_params_out["city_name"].tolist()

    probability_df = pd.DataFrame(
        probability_matrix,
        index=ordered_city_names,
        columns=ordered_city_names,
    )
    contacts_df = pd.DataFrame(
        contacts_matrix,
        index=ordered_city_names,
        columns=ordered_city_names,
    )
    city_params_out["effective_present_population_share"] = effective_presence
    city_params_out["effective_present_population_counts"] = effective_presence * population_counts.sum()

    return {
        "city_params_df": city_params_out,
        "probability_df": probability_df,
        "probability_matrix": probability_matrix,
        "contacts_df": contacts_df,
        "contacts_matrix": contacts_matrix,
        "population_counts": population_counts,
        "populations": populations,
        "effective_density": effective_density,
        "city_names_model": city_params_out["city_name_model"].to_numpy(dtype=object),
        "city_names_zh": np.asarray(ordered_city_names, dtype=object),
        "order": tuple(order),
    }


def build_city_reference(manifest_df: pd.DataFrame, scope_filter: ScopeFilter, population_df: pd.DataFrame, coordinate_df: pd.DataFrame) -> pd.DataFrame:
    manifest_scope = manifest_df[manifest_df["unit_code"].isin(scope_filter.allowed_unit_codes)].copy()
    manifest_scope = manifest_scope[["unit_code", "unit_name", "unit_type", "unit_norm"]].drop_duplicates(
        subset=["unit_code"], keep="first"
    )
    city_df = manifest_scope.merge(
        population_df.rename(
            columns={
                "city_norm": "unit_norm",
                "city_name": "population_city_name",
                "province": "population_province",
                "population_persons": "population_persons",
                "resident_population_wan": "resident_population_wan",
                "area_sqkm": "area_sqkm",
            }
        ),
        on="unit_norm",
        how="inner",
        validate="one_to_one",
    )
    city_df = city_df.merge(
        coordinate_df.rename(
            columns={
                "city_norm": "unit_norm",
                "unit_name": "coordinate_city_name",
                "wgs84_lng": "lng",
                "wgs84_lat": "lat",
            }
        ),
        on="unit_norm",
        how="inner",
        validate="one_to_one",
    )
    city_df["city_name"] = city_df["population_city_name"].fillna(city_df["unit_name"])
    city_df = city_df.rename(columns={"unit_code": "city_code", "unit_norm": "city_norm"})
    city_df = city_df[
        [
            "city_code",
            "unit_type",
            "city_name",
            "city_norm",
            "population_province",
            "resident_population_wan",
            "population_persons",
            "area_sqkm",
            "lng",
            "lat",
        ]
    ].copy()
    total_population = float(city_df["population_persons"].sum())
    city_df["population_share"] = city_df["population_persons"] / total_population
    return city_df.sort_values(["city_code", "city_name"]).reset_index(drop=True)


def build_complete_pair_df(city_df: pd.DataFrame) -> pd.DataFrame:
    origin_df = city_df.rename(
        columns={
            "city_code": "origin_code",
            "city_name": "origin_name",
            "city_norm": "origin_norm",
            "resident_population_wan": "origin_population_wan",
            "population_persons": "origin_population_persons",
            "population_share": "origin_population_share",
            "lng": "origin_lng",
            "lat": "origin_lat",
        }
    )
    dest_df = city_df.rename(
        columns={
            "city_code": "dest_code",
            "city_name": "dest_name",
            "city_norm": "dest_norm",
            "resident_population_wan": "dest_population_wan",
            "population_persons": "dest_population_persons",
            "population_share": "dest_population_share",
            "lng": "dest_lng",
            "lat": "dest_lat",
        }
    )
    complete_df = origin_df.merge(dest_df, how="cross")
    complete_df["is_self_flow"] = complete_df["origin_norm"] == complete_df["dest_norm"]
    return complete_df


def build_top_column_sum_df(matrix: np.ndarray, city_names: list[str] | np.ndarray, *, top_k: int = 20) -> pd.DataFrame:
    arr = np.asarray(matrix, dtype=float)
    if arr.ndim != 2 or arr.shape[0] != arr.shape[1]:
        raise ValueError("matrix must be square.")
    names = [str(name) for name in list(city_names)]
    if len(names) != arr.shape[0]:
        raise ValueError("city_names length must match matrix size.")

    column_sums = arr.sum(axis=0)
    top_k = max(1, min(int(top_k), len(names)))
    order = np.argsort(-column_sums)[:top_k]
    return pd.DataFrame(
        {
            "rank": np.arange(1, top_k + 1, dtype=int),
            "city_index": order.astype(int),
            "city_name": [names[idx] for idx in order],
            "column_sum": column_sums[order].astype(float),
        }
    )


def _apply_matrix_ticks(ax: plt.Axes, n_groups: int, *, target_count: int = 16) -> None:
    if n_groups <= target_count:
        tick_positions = list(range(n_groups))
    else:
        tick_positions = sorted(
            set(int(pos) for pos in np.linspace(0, n_groups - 1, num=target_count))
        )
    ax.set_xticks(tick_positions)
    ax.set_yticks(tick_positions)
    ax.set_xticklabels([str(pos) for pos in tick_positions], rotation=90)
    ax.set_yticklabels([str(pos) for pos in tick_positions])


def _mark_top_columns(ax: plt.Axes, ranking_df: pd.DataFrame) -> None:
    for row in ranking_df.itertuples(index=False):
        idx = int(row.city_index)
        ax.axvline(idx, color="#33d6ff", linewidth=0.55, alpha=0.35)
        ax.text(
            idx,
            -3.0,
            str(int(row.rank)),
            color="#33d6ff",
            fontsize=6,
            ha="center",
            va="bottom",
            clip_on=False,
        )


def _format_top20_lines(ranking_df: pd.DataFrame, *, value_label: str) -> str:
    lines = [f"Top 20 by column sum of {value_label}"]
    for row in ranking_df.itertuples(index=False):
        lines.append(f"{int(row.rank):2d}. {row.city_name} ({float(row.column_sum):.4g})")
    return "\n".join(lines)


def plot_totmat_heatmap(contacts_matrix: np.ndarray, populations: np.ndarray, city_names: list[str] | np.ndarray, output_path: str) -> pd.DataFrame:
    contacts = np.asarray(contacts_matrix, dtype=float)
    pops = np.asarray(populations, dtype=float)
    if contacts.ndim != 2 or contacts.shape[0] != contacts.shape[1]:
        raise ValueError("contacts_matrix must be a square matrix for totmat plotting.")
    if pops.ndim != 1 or pops.shape[0] != contacts.shape[0]:
        raise ValueError("populations must be a vector aligned with contacts_matrix.")

    totmat = contacts * pops[None, :]
    ranking_df = build_top_column_sum_df(totmat, city_names, top_k=20)

    fig, ax = plt.subplots(figsize=(16.5, 10), constrained_layout=True)
    image = ax.imshow(totmat, cmap="inferno", aspect="auto")
    cbar = fig.colorbar(image, ax=ax, shrink=0.86)
    cbar.set_label("totmat")

    ax.set_title("Gravity-Derived Totmat Heatmap")
    ax.set_xlabel("Origin / City Index")
    ax.set_ylabel("Destination / City Index")
    _apply_matrix_ticks(ax, contacts.shape[0])
    _mark_top_columns(ax, ranking_df)
    fig.text(
        0.84,
        0.5,
        _format_top20_lines(ranking_df, value_label="totmat"),
        ha="left",
        va="center",
        fontsize=8,
        family=ANNOTATION_FONT_FAMILY,
    )

    fig.savefig(output_path, dpi=180)
    plt.close(fig)
    return ranking_df


def plot_contacts_heatmap(contacts_matrix: np.ndarray, city_names: list[str] | np.ndarray, output_path: str) -> pd.DataFrame:
    contacts = np.asarray(contacts_matrix, dtype=float)
    if contacts.ndim != 2 or contacts.shape[0] != contacts.shape[1]:
        raise ValueError("contacts_matrix must be a square matrix for contacts plotting.")

    ranking_df = build_top_column_sum_df(contacts, city_names, top_k=20)

    fig, ax = plt.subplots(figsize=(16.5, 10), constrained_layout=True)
    image = ax.imshow(contacts, cmap="inferno", aspect="auto")
    cbar = fig.colorbar(image, ax=ax, shrink=0.86)
    cbar.set_label("contacts")

    ax.set_title("Gravity-Derived Contacts Heatmap")
    ax.set_xlabel("Origin / City Index")
    ax.set_ylabel("Destination / City Index")
    _apply_matrix_ticks(ax, contacts.shape[0])
    _mark_top_columns(ax, ranking_df)
    fig.text(
        0.84,
        0.5,
        _format_top20_lines(ranking_df, value_label="contacts"),
        ha="left",
        va="center",
        fontsize=8,
        family=ANNOTATION_FONT_FAMILY,
    )

    fig.savefig(output_path, dpi=180)
    plt.close(fig)
    return ranking_df


PROBABILITY_TOL = 1e-10


def safe_pearson_corr(x: np.ndarray, y: np.ndarray) -> float:
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    if x.size < 2:
        return float("nan")
    if np.allclose(x, x[0]) or np.allclose(y, y[0]):
        return float("nan")
    return float(np.corrcoef(x, y)[0, 1])


def compute_share_metrics(predicted: np.ndarray, actual: np.ndarray) -> dict[str, float]:
    predicted = np.asarray(predicted, dtype=float)
    actual = np.asarray(actual, dtype=float)
    error = predicted - actual
    return {
        "pearson_corr": safe_pearson_corr(predicted, actual),
        "rmse": float(np.sqrt(np.mean(error ** 2))),
        "mae": float(np.mean(np.abs(error))),
        "max_abs_error": float(np.max(np.abs(error))),
    }


def build_complete_direct_probability_df(city_df: pd.DataFrame, observed_pair_df: pd.DataFrame, *, probability_scale_factor: float) -> tuple[pd.DataFrame, pd.DataFrame]:
    if probability_scale_factor <= 0.0:
        raise ValueError("probability_scale_factor must be positive.")

    observed_df = observed_pair_df.rename(
        columns={
            "F_ij": "observed_F_ij",
            "log_F_ij": "observed_log_F_ij",
        }
    ).copy()

    complete_df = build_complete_pair_df(city_df).merge(
        observed_df[
            [
                "origin_norm",
                "dest_norm",
                "n_days",
                "mean_move_out_index",
                "mean_share_out_percent",
                "mean_flow_from_move_out",
                "mean_move_in_index",
                "mean_share_in_percent",
                "mean_flow_from_move_in",
                "observed_F_ij",
                "observed_log_F_ij",
            ]
        ],
        on=["origin_norm", "dest_norm"],
        how="left",
        validate="one_to_one",
    )

    complete_df["is_observed_pair"] = complete_df["observed_F_ij"].notna()
    complete_df["formula_F_ij"] = np.where(
        complete_df["is_self_flow"],
        0.0,
        complete_df["observed_F_ij"].fillna(0.0),
    )
    origin_population = complete_df["origin_population_persons"].to_numpy(dtype=float)
    complete_df["formula_P_ij_offdiag"] = np.where(
        complete_df["is_self_flow"],
        0.0,
        complete_df["formula_F_ij"].to_numpy(dtype=float) * float(probability_scale_factor) / origin_population,
    )

    origin_validation_df = (
        complete_df.groupby(
            ["origin_code", "origin_name", "origin_norm", "origin_population_persons"],
            as_index=False,
            dropna=False,
        )
        .agg(
            observed_offdiag_pair_count=("is_observed_pair", lambda s: int(np.sum(np.asarray(s, dtype=bool)))),
            total_offdiag_formula_F_ij=("formula_F_ij", "sum"),
            offdiag_probability_sum=("formula_P_ij_offdiag", "sum"),
        )
    )
    origin_validation_df["diagonal_probability"] = 1.0 - origin_validation_df["offdiag_probability_sum"]

    negative_mask = origin_validation_df["diagonal_probability"] < -PROBABILITY_TOL
    if negative_mask.any():
        bad_rows = origin_validation_df.loc[
            negative_mask,
            ["origin_name", "offdiag_probability_sum", "diagonal_probability"],
        ]
        preview = ", ".join(
            f"{row.origin_name}(offdiag={row.offdiag_probability_sum:.6f}, diag={row.diagonal_probability:.6f})"
            for row in bad_rows.head(10).itertuples(index=False)
        )
        raise ValueError(
            "Some cities have off-diagonal probability sums above 1 under the requested "
            f"scale factor {probability_scale_factor:.12g}. Examples: {preview}"
        )

    origin_validation_df["diagonal_probability"] = origin_validation_df["diagonal_probability"].clip(lower=0.0)
    origin_validation_df["total_probability"] = (
        origin_validation_df["offdiag_probability_sum"] + origin_validation_df["diagonal_probability"]
    )

    diagonal_probability_map = origin_validation_df.set_index("origin_norm")["diagonal_probability"].to_dict()
    complete_df["formula_P_ij"] = complete_df["formula_P_ij_offdiag"]
    self_mask = complete_df["is_self_flow"].to_numpy(dtype=bool)
    complete_df.loc[self_mask, "formula_P_ij"] = complete_df.loc[self_mask, "origin_norm"].map(
        diagonal_probability_map
    )
    complete_df["formula_P_ij"] = complete_df["formula_P_ij"].astype(float)

    origin_probability_total = complete_df.groupby("origin_norm", dropna=False)["formula_P_ij"].sum()
    if not np.allclose(origin_probability_total.to_numpy(dtype=float), 1.0, atol=1e-9, rtol=0.0):
        bad = origin_probability_total[~np.isclose(origin_probability_total, 1.0, atol=1e-9, rtol=0.0)]
        preview = ", ".join(f"{name}={value:.12f}" for name, value in bad.head(10).items())
        raise ValueError(f"Final origin probability columns do not sum to 1. Examples: {preview}")

    complete_df["hybrid_P_ij"] = complete_df["formula_P_ij"]
    return complete_df, origin_validation_df.sort_values("origin_name").reset_index(drop=True)


def build_flow_share_validation(complete_df: pd.DataFrame, *, axis: str) -> tuple[pd.DataFrame, dict[str, float]]:
    if axis not in {"origin", "dest"}:
        raise ValueError(f"Unsupported axis: {axis}")

    if axis == "origin":
        group_cols = ["origin_code", "origin_name", "origin_norm", "origin_population_persons"]
        rename_map = {
            "origin_code": "city_code",
            "origin_name": "city_name",
            "origin_norm": "city_norm",
            "origin_population_persons": "population_persons",
            "formula_F_ij": "total_flow",
            "formula_P_ij_offdiag": "offdiag_probability_sum",
        }
    else:
        group_cols = ["dest_code", "dest_name", "dest_norm", "dest_population_persons"]
        rename_map = {
            "dest_code": "city_code",
            "dest_name": "city_name",
            "dest_norm": "city_norm",
            "dest_population_persons": "population_persons",
            "formula_F_ij": "total_flow",
            "formula_P_ij_offdiag": "offdiag_probability_sum",
        }

    validation_df = (
        complete_df.groupby(group_cols, as_index=False, dropna=False)
        .agg(
            formula_F_ij=("formula_F_ij", "sum"),
            formula_P_ij_offdiag=("formula_P_ij_offdiag", "sum"),
        )
        .rename(columns=rename_map)
    )

    total_population = float(validation_df["population_persons"].sum())
    total_flow = float(validation_df["total_flow"].sum())
    total_offdiag_probability = float(validation_df["offdiag_probability_sum"].sum())

    validation_df["population_share"] = validation_df["population_persons"] / total_population
    if total_flow > 0.0:
        validation_df["flow_share"] = validation_df["total_flow"] / total_flow
    else:
        validation_df["flow_share"] = np.nan
    if total_offdiag_probability > 0.0:
        validation_df["offdiag_probability_share"] = (
            validation_df["offdiag_probability_sum"] / total_offdiag_probability
        )
    else:
        validation_df["offdiag_probability_share"] = np.nan

    validation_df["flow_share_error"] = validation_df["flow_share"] - validation_df["population_share"]
    validation_df["offdiag_probability_share_error"] = (
        validation_df["offdiag_probability_share"] - validation_df["population_share"]
    )

    flow_metrics = compute_share_metrics(
        validation_df["flow_share"].to_numpy(dtype=float),
        validation_df["population_share"].to_numpy(dtype=float),
    )
    prob_metrics = compute_share_metrics(
        validation_df["offdiag_probability_share"].to_numpy(dtype=float),
        validation_df["population_share"].to_numpy(dtype=float),
    )
    summary = {
        f"{axis}_flow_share_pearson_corr": flow_metrics["pearson_corr"],
        f"{axis}_flow_share_rmse": flow_metrics["rmse"],
        f"{axis}_flow_share_mae": flow_metrics["mae"],
        f"{axis}_flow_share_max_abs_error": flow_metrics["max_abs_error"],
        f"{axis}_offdiag_probability_share_pearson_corr": prob_metrics["pearson_corr"],
        f"{axis}_offdiag_probability_share_rmse": prob_metrics["rmse"],
        f"{axis}_offdiag_probability_share_mae": prob_metrics["mae"],
        f"{axis}_offdiag_probability_share_max_abs_error": prob_metrics["max_abs_error"],
    }
    return validation_df.sort_values("city_name").reset_index(drop=True), summary


if __name__ == "__main__":
    raise SystemExit(
        "This module contains reusable preprocessing calculations. Run the "
        "Snakemake target 'preprocessing' or build_spatial_mixing_inputs.py instead."
    )
