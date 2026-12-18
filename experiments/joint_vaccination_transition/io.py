"""Atomic owned output writes with resolved-path checks at every mutation."""
from __future__ import annotations

import csv
import gzip
import io
import json
import os
from pathlib import Path
import uuid

from .configuration import safe_write_path


def _paths(path):
    destination = safe_write_path(path)
    parent = safe_write_path(destination.parent)
    parent.mkdir(parents=True, exist_ok=True)
    destination = safe_write_path(destination)
    temporary = safe_write_path(parent / f".{destination.name}.{os.getpid()}.{uuid.uuid4().hex}.tmp")
    return destination, temporary


def _replace(temporary, destination):
    temporary = safe_write_path(temporary)
    destination = safe_write_path(destination)
    os.replace(temporary, destination)


def _cleanup(temporary):
    if temporary.exists():
        safe_write_path(temporary).unlink()


def write_json_atomic(path, value):
    destination, temporary = _paths(path)
    try:
        with safe_write_path(temporary).open("x", encoding="utf-8", newline="\n") as stream:
            json.dump(value, stream, ensure_ascii=False, indent=2, sort_keys=True, allow_nan=False)
            stream.write("\n")
            stream.flush()
            os.fsync(stream.fileno())
        _replace(temporary, destination)
    finally:
        _cleanup(temporary)


def write_json_gz_atomic(path, value):
    destination, temporary = _paths(path)
    try:
        with safe_write_path(temporary).open("xb") as raw:
            with gzip.GzipFile(fileobj=raw, mode="wb", filename="", mtime=0) as compressed:
                with io.TextIOWrapper(compressed, encoding="utf-8", newline="\n") as stream:
                    json.dump(value, stream, ensure_ascii=False, sort_keys=True, separators=(",", ":"), allow_nan=False)
                    stream.write("\n")
            raw.flush()
            os.fsync(raw.fileno())
        _replace(temporary, destination)
    finally:
        _cleanup(temporary)


def write_csv_gz_atomic(path, rows, fieldnames):
    destination, temporary = _paths(path)
    count = 0
    try:
        with safe_write_path(temporary).open("xb") as raw:
            with gzip.GzipFile(fileobj=raw, mode="wb", filename="", mtime=0) as compressed:
                with io.TextIOWrapper(compressed, encoding="utf-8", newline="") as stream:
                    writer = csv.DictWriter(stream, fieldnames=fieldnames, extrasaction="raise")
                    writer.writeheader()
                    for row in rows:
                        writer.writerow(row)
                        count += 1
            raw.flush()
            os.fsync(raw.fileno())
        _replace(temporary, destination)
    finally:
        _cleanup(temporary)
    return count
