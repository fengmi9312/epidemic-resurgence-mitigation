"""Small atomic I/O helpers for the first-opt formal experiment."""

from __future__ import annotations

import csv
import gzip
import hashlib
import io
import json
import os
from pathlib import Path
import subprocess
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


def _check_server_paths(*paths: Path) -> None:
    server_root = os.environ.get("FIRST_OPT_PROJECT_ROOT")
    if not server_root:
        return
    root = Path(server_root)
    resolved = subprocess.check_output(["realpath", "-m", "--", *map(str, paths)], text=True).splitlines()
    if len(resolved) != len(paths) or not root.is_absolute() or any(not Path(path).is_relative_to(root) for path in resolved):
        raise ValueError(f"first-opt write path escapes the authorized project root: {paths}")


def _make_parent(parent: Path) -> None:
    if not os.environ.get("FIRST_OPT_PROJECT_ROOT"):
        parent.mkdir(parents=True, exist_ok=True)
        return
    if not parent.is_dir():
        _check_server_paths(parent)
        if not parent.parent.is_dir():
            _make_parent(parent.parent)
        _check_server_paths(parent)
        parent.mkdir(exist_ok=True)


def _prepare_temporary(destination: Path) -> Path:
    temporary = _temporary_path(destination)
    _check_server_paths(destination, temporary)
    _make_parent(destination.parent)
    _check_server_paths(temporary)
    return temporary


def _remove_temporary(temporary: Path) -> None:
    _check_server_paths(temporary)
    temporary.unlink(missing_ok=True)


def _commit_atomic(temporary: Path, destination: Path, *, replace: bool) -> None:
    _check_server_paths(temporary, destination)
    if replace:
        os.replace(temporary, destination)
        return
    os.link(temporary, destination)


def write_json_gz_atomic(path: str | Path, value: Any, *, replace: bool = True) -> None:
    destination = Path(path)
    temporary = _prepare_temporary(destination)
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
        _remove_temporary(temporary)


def write_json_atomic(path: str | Path, value: Any) -> None:
    destination = Path(path)
    temporary = _prepare_temporary(destination)
    try:
        with temporary.open("x", encoding="utf-8", newline="\n") as stream:
            json.dump(value, stream, ensure_ascii=False, indent=2, sort_keys=True, allow_nan=False)
            stream.write("\n")
            stream.flush()
            os.fsync(stream.fileno())
        _commit_atomic(temporary, destination, replace=True)
    finally:
        _remove_temporary(temporary)


def write_csv_gz_atomic(path: str | Path, rows: Iterable[dict[str, Any]], fieldnames: tuple[str, ...]) -> int:
    destination = Path(path)
    temporary = _prepare_temporary(destination)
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
        _remove_temporary(temporary)
    return count


__all__ = ["read_json_gz", "sha256_file", "write_csv_gz_atomic", "write_json_atomic", "write_json_gz_atomic"]
