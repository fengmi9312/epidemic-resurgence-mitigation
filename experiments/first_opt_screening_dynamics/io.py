"""Small atomic I/O helpers for the first-opt formal experiment."""

from __future__ import annotations

import csv
import gzip
import hashlib
import io
import json
import os
from pathlib import Path
from typing import Any, Iterable
import uuid


def sha256_file(path: str | Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read_json_gz(path: str | Path) -> dict[str, Any]:
    with gzip.open(Path(path), "rt", encoding="utf-8") as stream:
        value = json.load(stream)
    if not isinstance(value, dict):
        raise ValueError(f"expected a JSON object in {path}")
    return value


def _temporary_path(destination: Path) -> Path:
    return destination.with_name(f".{destination.name}.{os.getpid()}.{uuid.uuid4().hex}.tmp")


def _commit_atomic(temporary: Path, destination: Path, *, replace: bool) -> None:
    if replace:
        os.replace(temporary, destination)
        return
    os.link(temporary, destination)
    temporary.unlink()


def write_json_gz_atomic(path: str | Path, value: Any, *, replace: bool = True) -> None:
    destination = Path(path)
    destination.parent.mkdir(parents=True, exist_ok=True)
    temporary = _temporary_path(destination)
    try:
        with temporary.open("xb") as raw:
            with gzip.GzipFile(fileobj=raw, mode="wb", filename="", mtime=0) as compressed:
                with io.TextIOWrapper(compressed, encoding="utf-8", newline="\n") as text:
                    json.dump(value, text, ensure_ascii=False, sort_keys=True, separators=(",", ":"), allow_nan=False)
                    text.write("\n")
            raw.flush()
            os.fsync(raw.fileno())
        _commit_atomic(temporary, destination, replace=replace)
    finally:
        temporary.unlink(missing_ok=True)


def write_json_atomic(path: str | Path, value: Any) -> None:
    destination = Path(path)
    destination.parent.mkdir(parents=True, exist_ok=True)
    temporary = _temporary_path(destination)
    try:
        with temporary.open("x", encoding="utf-8", newline="\n") as stream:
            json.dump(value, stream, ensure_ascii=False, indent=2, sort_keys=True, allow_nan=False)
            stream.write("\n")
            stream.flush()
            os.fsync(stream.fileno())
        _commit_atomic(temporary, destination, replace=True)
    finally:
        temporary.unlink(missing_ok=True)


def write_csv_gz_atomic(path: str | Path, rows: Iterable[dict[str, Any]], fieldnames: tuple[str, ...]) -> int:
    destination = Path(path)
    destination.parent.mkdir(parents=True, exist_ok=True)
    temporary = _temporary_path(destination)
    count = 0
    try:
        with temporary.open("xb") as raw:
            with gzip.GzipFile(fileobj=raw, mode="wb", filename="", mtime=0) as compressed:
                with io.TextIOWrapper(compressed, encoding="utf-8", newline="") as text:
                    writer = csv.DictWriter(text, fieldnames=fieldnames, extrasaction="raise")
                    writer.writeheader()
                    for row in rows:
                        writer.writerow(row)
                        count += 1
            raw.flush()
            os.fsync(raw.fileno())
        _commit_atomic(temporary, destination, replace=True)
    finally:
        temporary.unlink(missing_ok=True)
    return count


__all__ = ["read_json_gz", "sha256_file", "write_csv_gz_atomic", "write_json_atomic", "write_json_gz_atomic"]
