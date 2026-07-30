"""Acquire a monthly Baidu Qianxi snapshot for mainland province-level units."""

import argparse
from datetime import datetime
from pathlib import Path

if __package__:
    from . import acquire_baidu_migration as baidu
else:  # Support direct execution from this directory.
    import acquire_baidu_migration as baidu


DEFAULT_YEAR = int(baidu.TARGET_YEAR)
DEFAULT_MONTH = int(baidu.TARGET_MONTH)
DEFAULT_MAX_WORKERS_PER_UNIT = 8


def build_mainland_province_units():
    units = []
    for province_code, province_name in baidu.get_mainland_provinces().items():
        units.append(
            {
                "unit_code": province_code,
                "unit_name": province_name,
                "unit_type": "province_level_unit",
                "api_dt": "province",
                "province_code": province_code,
                "province_name": province_name,
            }
        )

    if len(units) != len(baidu.MAINLAND_PROVINCE_PREFIXES):
        raise RuntimeError(
            "Province registry is incomplete: "
            f"expected {len(baidu.MAINLAND_PROVINCE_PREFIXES)}, got {len(units)}"
        )

    return units


def default_output_dir(year: int, month: int):
    run_tag = datetime.now().strftime("%Y%m%d_%H%M%S")
    return baidu.RAW_DATA_ROOT / f"data_mainland_provinces_{year:04d}{month:02d}_{run_tag}"


def prepare_output_dir(output_dir):
    path = Path(output_dir)
    if not path.is_absolute():
        path = baidu.PROJECT_ROOT / path

    path = path.resolve()
    raw_root = baidu.RAW_DATA_ROOT.resolve()
    if path == raw_root or raw_root not in path.parents:
        raise ValueError(f"Output directory must be a subdirectory of {raw_root}")
    if path.exists() and any(path.iterdir()):
        raise FileExistsError(
            f"Refusing to overwrite non-empty raw snapshot directory: {path}"
        )

    path.mkdir(parents=True, exist_ok=True)
    return path


def positive_int(value: str):
    parsed = int(value)
    if parsed < 1:
        raise argparse.ArgumentTypeError("value must be a positive integer")
    return parsed


def four_digit_year(value: str):
    parsed = int(value)
    if parsed < 1000 or parsed > 9999:
        raise argparse.ArgumentTypeError("year must contain four digits")
    return parsed


def parse_args(argv=None):
    parser = argparse.ArgumentParser(
        description=(
            "Acquire city rankings, province rankings, and migration-scale "
            "history for all 31 mainland province-level units."
        )
    )
    parser.add_argument("--year", type=four_digit_year, default=DEFAULT_YEAR)
    parser.add_argument("--month", type=int, choices=range(1, 13), default=DEFAULT_MONTH)
    parser.add_argument(
        "--output-dir",
        type=Path,
        help="New snapshot directory under data_assets/raw (default: timestamped).",
    )
    parser.add_argument(
        "--max-workers-per-unit",
        type=positive_int,
        default=DEFAULT_MAX_WORKERS_PER_UNIT,
    )
    parser.add_argument(
        "--unit-limit",
        type=positive_int,
        help="Only acquire the first N provinces; intended for a live smoke check.",
    )
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    output_dir = prepare_output_dir(
        args.output_dir or default_output_dir(args.year, args.month)
    )
    units = build_mainland_province_units()
    metadata = baidu.crawl_units_by_month(
        units,
        year=args.year,
        month=args.month,
        output_dir=output_dir,
        max_workers_per_unit=args.max_workers_per_unit,
        unit_limit=args.unit_limit,
    )

    if metadata["error_count"]:
        print(
            f"Snapshot completed with {metadata['error_count']} request errors: "
            f"{output_dir}"
        )
        return 1

    print(f"Province snapshot completed successfully: {output_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
