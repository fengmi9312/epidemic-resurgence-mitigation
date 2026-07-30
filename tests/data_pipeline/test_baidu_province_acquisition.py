import csv
import json

import pytest

from data_pipeline.acquisition import acquire_baidu_migration as baidu
from data_pipeline.acquisition import acquire_baidu_province_migration as province_acquisition


def test_mainland_province_units_cover_all_31_units():
    units = province_acquisition.build_mainland_province_units()

    assert len(units) == 31
    assert len({unit["unit_code"] for unit in units}) == 31
    assert {unit["unit_code"][:2] for unit in units} == baidu.MAINLAND_PROVINCE_PREFIXES
    assert all(unit["unit_code"] == unit["province_code"] for unit in units)
    assert all(unit["unit_name"] == unit["province_name"] for unit in units)
    assert all(unit["unit_type"] == "province_level_unit" for unit in units)
    assert all(unit["api_dt"] == "province" for unit in units)


def test_monthly_runner_passes_explicit_scope_and_writes_receipt(monkeypatch, tmp_path):
    unit = province_acquisition.build_mainland_province_units()[0]
    calls = []

    monkeypatch.setattr(baidu, "get_lastdate", lambda: "20241130")

    def fake_crawl_one_unit(unit_meta, dates, max_workers_per_unit, output_dir, target_year, target_month):
        calls.append(
            {
                "unit_meta": unit_meta,
                "dates": dates,
                "max_workers_per_unit": max_workers_per_unit,
                "output_dir": output_dir,
                "target_year": target_year,
                "target_month": target_month,
            }
        )
        return {
            "unit_code": unit_meta["unit_code"],
            "unit_name": unit_meta["unit_name"],
            "json_path": str(output_dir / "unit.json"),
            "csv_path": str(output_dir / "unit.csv"),
            "row_count": 1,
            "error_count": 0,
            "errors": [],
        }

    monkeypatch.setattr(baidu, "crawl_one_unit", fake_crawl_one_unit)

    metadata = baidu.crawl_units_by_month(
        [unit],
        year=2024,
        month=11,
        output_dir=tmp_path,
        max_workers_per_unit=3,
    )

    assert len(calls) == 1
    assert calls[0]["dates"][0] == "20241101"
    assert calls[0]["dates"][-1] == "20241130"
    assert len(calls[0]["dates"]) == 30
    assert calls[0]["target_year"] == 2024
    assert calls[0]["target_month"] == 11
    assert calls[0]["max_workers_per_unit"] == 3
    assert metadata["date_range"] == ["20241101", "20241130"]
    assert metadata["unit_count"] == 1
    assert metadata["error_count"] == 0

    with open(tmp_path / "unit_manifest.csv", encoding="utf-8-sig", newline="") as handle:
        manifest_rows = list(csv.DictReader(handle))
    assert manifest_rows == [unit]

    with open(tmp_path / "acquisition_metadata.json", encoding="utf-8") as handle:
        saved_metadata = json.load(handle)
    assert saved_metadata["completed_at"] is not None
    assert saved_metadata["unit_summaries"][0]["unit_code"] == unit["unit_code"]


def test_cli_rejects_invalid_month():
    with pytest.raises(SystemExit) as exc_info:
        province_acquisition.parse_args(["--month", "13"])
    assert exc_info.value.code == 2


def test_real_unit_crawler_uses_province_scope_and_writes_json_csv(monkeypatch, tmp_path):
    unit = province_acquisition.build_mainland_province_units()[0]
    rank_calls = []
    history_calls = []

    def fake_fetch_rank_data(unit_code, api_dt, move_type, date, data_type):
        rank_calls.append((unit_code, api_dt, move_type, date, data_type))
        counterpart_key = "city_name" if data_type == "cityrank" else "province_name"
        return {
            "errno": 0,
            "errmsg": "SUCCESS",
            "data": {"list": [{counterpart_key: "counterpart", "value": 0}]},
        }

    def fake_fetch_history_curve(unit_code, api_dt, move_type):
        history_calls.append((unit_code, api_dt, move_type))
        return {
            "errno": 0,
            "errmsg": "SUCCESS",
            "data": {"list": {"20241101": 0.0, "20241102": 2.0}},
        }

    monkeypatch.setattr(baidu, "fetch_rank_data", fake_fetch_rank_data)
    monkeypatch.setattr(baidu, "fetch_history_curve", fake_fetch_history_curve)

    summary = baidu.crawl_one_unit(
        unit,
        ["20241101"],
        max_workers_per_unit=1,
        output_dir=tmp_path,
        target_year=2024,
        target_month=11,
    )

    assert summary["error_count"] == 0
    assert len(rank_calls) == 4
    assert {
        (call[2], call[4]) for call in rank_calls
    } == {
        ("move_in", "cityrank"),
        ("move_in", "provincerank"),
        ("move_out", "cityrank"),
        ("move_out", "provincerank"),
    }
    assert all(call[0] == "110000" and call[1] == "province" for call in rank_calls)
    assert all(call[3] == "20241101" for call in rank_calls)
    assert len(history_calls) == 2
    assert all(call[0] == "110000" and call[1] == "province" for call in history_calls)

    with open(tmp_path / summary["json_path"], encoding="utf-8") as handle:
        saved_json = json.load(handle)
    assert saved_json["api_dt"] == "province"
    assert saved_json["date_range"] == ["20241101", "20241101"]
    assert list(saved_json["dates"]) == ["20241101"]
    assert "20241102" in saved_json["historycurve"]["move_in"]["data"]["list"]
    assert saved_json["errors"] == []

    with open(tmp_path / summary["csv_path"], encoding="utf-8-sig", newline="") as handle:
        saved_rows = list(csv.DictReader(handle))
    assert len(saved_rows) == 6
    assert {row["date"] for row in saved_rows} == {"20241101"}
    assert {row["data_type"] for row in saved_rows} == {
        "cityrank",
        "provincerank",
        "historycurve",
    }
    assert all(row["value"] not in ("", None) for row in saved_rows)


def test_prepare_output_dir_enforces_raw_snapshot_boundary(monkeypatch, tmp_path):
    raw_root = tmp_path / "data_assets" / "raw"
    raw_root.mkdir(parents=True)
    monkeypatch.setattr(baidu, "RAW_DATA_ROOT", raw_root)

    accepted = province_acquisition.prepare_output_dir(raw_root / "new_snapshot")
    assert accepted == (raw_root / "new_snapshot").resolve()

    with pytest.raises(ValueError):
        province_acquisition.prepare_output_dir(raw_root)
    with pytest.raises(ValueError):
        province_acquisition.prepare_output_dir(tmp_path / "outside_raw")

    nonempty = raw_root / "nonempty_snapshot"
    nonempty.mkdir()
    (nonempty / "existing.txt").write_text("existing", encoding="utf-8")
    with pytest.raises(FileExistsError):
        province_acquisition.prepare_output_dir(nonempty)


def test_empty_province_rank_payload_is_recorded_as_an_error(monkeypatch):
    unit = province_acquisition.build_mainland_province_units()[0]
    monkeypatch.setattr(
        baidu,
        "fetch_rank_data",
        lambda **kwargs: {"errno": 0, "errmsg": "SUCCESS", "data": {}},
    )

    result = baidu.fetch_one_unit_one_day(unit, "20241101")

    assert len(result["errors"]) == 4
    assert result["rows"] == []
