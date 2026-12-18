"""Immutable owned artifacts and structural epoch/frozen-B contracts.

This module does no model evaluation or scheduler work. A structurally valid
freeze inventory is not a substitute for independently verified B audit files.
"""
from __future__ import annotations

import gzip
import hashlib
import io
import json
import math
import os
from pathlib import Path, PureWindowsPath
import struct
import re
from threading import Lock
import zlib

from . import configuration


FORMAL_ROOTS = ("outputs/sequential_vaccination_transition/v1", "logs/sequential_vaccination_transition/v1")
EXPLORATION_ROOTS = ("exploration_pipeline/outputs/sequential_vaccination_transition_preparation", "exploration_pipeline/logs/sequential_vaccination_transition_preparation")


def _json_values(value):
    if value is None or type(value) in (bool, int, str):
        return
    if type(value) is float and math.isfinite(value):
        return
    if type(value) is list:
        for item in value:
            _json_values(item)
        return
    if type(value) is dict and all(type(k) is str for k in value):
        for item in value.values():
            _json_values(item)
        return
    raise ValueError("JSON requires finite numbers, string keys and explicit lists/dicts")


def canonical_json_bytes(value):
    _json_values(value)
    return json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=False, allow_nan=False).encode("utf-8")


def json_sha256(value):
    return hashlib.sha256(canonical_json_bytes(value)).hexdigest()


def _pairs(items):
    result = {}
    for key, value in items:
        if key in result:
            raise ValueError("duplicate JSON key")
        result[key] = value
    return result


def _decode(payload):
    def invalid_constant(value):
        raise ValueError(f"non-finite JSON constant: {value}")
    result = json.loads(payload.decode("utf-8"), object_pairs_hook=_pairs, parse_constant=invalid_constant)
    _json_values(result)
    return result


def _no_links(path):
    repo = configuration.ROOT.resolve()
    if not path.is_relative_to(repo):
        raise ValueError("artifact path escapes repository")
    for part in (repo, *path.relative_to(repo).parents):
        # Relative parents are checked below using their repository prefix.
        candidate = part if part.is_absolute() else repo / part
        if candidate.is_symlink() or getattr(candidate, "is_junction", lambda: False)():
            raise ValueError("artifact path contains a symbolic link or junction")
    if path.is_symlink() or getattr(path, "is_junction", lambda: False)():
        raise ValueError("artifact path contains a symbolic link or junction")
    if path.resolve() != path:
        raise ValueError("artifact path changes when resolved")
    return path


def _repo_path(path):
    path = Path(path)
    if ".." in path.parts or ":" in str(path).replace(path.anchor, ""):
        raise ValueError("ambiguous artifact path")
    repo = configuration.ROOT.resolve()
    return _no_links(path if path.is_absolute() else repo / path)


def artifact_root(path, *, allow_exploration=False):
    """Validate an explicit new owner without creating it."""
    path = _repo_path(path)
    repo = configuration.ROOT.resolve()
    relative = path.relative_to(repo).as_posix()
    if relative in FORMAL_ROOTS:
        return path
    if allow_exploration is True and any(relative.startswith(prefix + "/") for prefix in EXPLORATION_ROOTS):
        return path
    raise ValueError("artifact root is not an authorized independent sequential owner")


def _root(path):
    # Passing a root to an I/O API is an explicit choice by its caller.
    return artifact_root(path, allow_exploration=True)


def _relative(value):
    if type(value) is not str or not value or "\\" in value or ":" in value or value.startswith("/"):
        raise ValueError("artifact file path must be unambiguous and relative")
    if PureWindowsPath(value).drive or any(p in ("", ".", "..") for p in value.split("/")):
        raise ValueError("artifact file path must be unambiguous and relative")
    return value


def _destination(root, relative_path):
    root = _root(root)
    path = _no_links(root / _relative(relative_path))
    if not path.is_relative_to(root):
        raise ValueError("artifact file escaped its owner")
    if not (path.name.endswith(".json") or path.name.endswith(".json.gz")):
        raise ValueError("artifact must have .json or .json.gz suffix")
    return path


def _record_shape(record):
    if type(record) is not dict or set(record) != {"path", "sha256", "bytes"}:
        raise ValueError("artifact record requires path, sha256 and bytes")
    _relative(record["path"])
    if not configuration.valid_digest(record["sha256"]) or type(record["bytes"]) is not int or record["bytes"] < 0:
        raise ValueError("invalid artifact digest or byte count")


def _record_path(root, record):
    _record_shape(record)
    root = _root(root)
    path = _repo_path(record["path"])
    if not path.is_relative_to(root):
        raise ValueError("artifact record escaped its explicit owner")
    return _destination(root, path.relative_to(root).as_posix())


class PublicationLimitError(ValueError):
    """A complete payload or an owned publication slot was refused."""

    def __init__(self, path, limit, observed_bytes, reason):
        self.path = path
        self.limit = limit
        self.cap = limit
        self.observed_bytes = observed_bytes
        self.proposed_bytes = observed_bytes
        self.reason = reason
        self.original_diagnostic_published = False
        super().__init__(f"publication refused ({reason}): {path}; limit={limit}; bytes={observed_bytes}")

    def __reduce__(self):
        return type(self), (self.path, self.limit, self.observed_bytes, self.reason)


class PublicationPolicy:
    """Exact slots derived by runtime from an authenticated release.

    This object is passed explicitly, never reconstructed from environment data.
    A child receives only its delegated row slots. Fixed exclusive temporary paths
    enforce one physical attempt even across independently deserialized copies.
    """

    __slots__ = ("_identity", "_slots", "_owner", "_spent", "_lock")

    def __init__(self, identity, slots, *, owner=None):
        fields = {"manifest_sha256", "scientific_execution_core_sha256", "source_identity_sha256", "enforcement_record", "attempt_id", "stage", "chunk_index"}
        if type(identity) is not dict or set(identity) != fields:
            raise ValueError("publication policy requires exact authenticated identity")
        for name in ("manifest_sha256", "scientific_execution_core_sha256", "source_identity_sha256"):
            if not configuration.valid_digest(identity[name]):
                raise ValueError("publication policy identity digest is invalid")
        _record_shape(identity["enforcement_record"])
        if identity["enforcement_record"]["bytes"] <= 0 or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_-]{0,63}", str(identity["attempt_id"])) or type(identity["attempt_id"]) is not str:
            raise ValueError("publication policy attempt/enforcement identity is invalid")
        stages = ("preflight", "B_compute", "B_audit", "freeze_all_B", "C_compute", "C_audit", "aggregate", "validate_aggregate")
        if identity["stage"] is not None and identity["stage"] not in stages:
            raise ValueError("publication policy stage is invalid")
        chunk = identity["chunk_index"]
        if chunk is not None and (type(chunk) is not int or not 0 <= chunk < 36):
            raise ValueError("publication policy chunk is invalid")
        if type(slots) is not dict or not slots:
            raise ValueError("publication policy requires finite explicit slots")
        for path, cap in slots.items():
            _relative(path)
            if not any(path.startswith(prefix + "/") for prefix in FORMAL_ROOTS) or type(cap) is not int or cap <= 0:
                raise ValueError("publication slot path/cap is invalid")
        if owner is not None:
            if type(owner) is not dict or set(owner) != {"epoch_index", "initial_index", "task_record"}:
                raise ValueError("worker publication owner must bind epoch, row and task")
            _integer(owner["epoch_index"], 0, 4, "worker publication epoch")
            _integer(owner["initial_index"], 0, 100, "worker publication row")
            _record_shape(owner["task_record"])
        self._identity = canonical_json_bytes(identity)
        self._slots = dict(sorted(slots.items()))
        self._owner = canonical_json_bytes(owner)
        self._spent = set()
        self._lock = Lock()

    @property
    def identity(self):
        return _decode(self._identity)

    @property
    def slots(self):
        return dict(self._slots)

    @property
    def owner(self):
        return _decode(self._owner)

    @property
    def binding_sha256(self):
        # Transport consistency only; runtime authenticates the release authority.
        return json_sha256({"identity": self.identity, "owner": self.owner, "slots": self.slots})

    def admit(self, path, length):
        _relative(path)
        if type(length) is not int or length < 0:
            raise ValueError("publication length must be a nonnegative integer")
        cap = self._slots.get(path)
        with self._lock:
            if cap is None or path in self._spent:
                raise PublicationLimitError(path, cap, length, "unowned or already attempted slot")
            self._spent.add(path)
        if length > cap:
            raise PublicationLimitError(path, cap, length, "complete payload exceeds slot cap")

    def derive(self, paths, *, owner=None):
        if type(paths) not in (list, tuple) or not paths or len(set(paths)) != len(paths):
            raise ValueError("child publication slots must be an explicit unique list")
        slots = dict(self._slots)
        with self._lock:
            if any(path not in slots or path in self._spent for path in paths):
                raise ValueError("child publication policy widens or reuses parent ownership")
            child = PublicationPolicy(self.identity, {path: slots[path] for path in paths}, owner=owner)
            # Parent may authenticate a successful row and need the shared failure slot.
            # Exclusive fixed paths enforce one physical attempt across all copies.
        return child

    def __getstate__(self):
        with self._lock:
            return self.identity, self.slots, self.owner, sorted(self._spent)

    def __setstate__(self, state):
        identity, slots, owner, spent = state
        self.__init__(identity, slots, owner=owner)
        if type(spent) is not list or len(set(spent)) != len(spent) or any(path not in slots for path in spent):
            raise ValueError("serialized publication policy spent slots are invalid")
        self._spent.update(spent)


def require_publication_policy(root, policy):
    root = _root(root)
    relative = root.relative_to(configuration.ROOT.resolve()).as_posix()
    if policy is not None and type(policy) is not PublicationPolicy:
        raise ValueError("publication policy must be the authenticated capability object")
    if relative in FORMAL_ROOTS and policy is None:
        raise ValueError("formal publication requires an authenticated publication policy")
    return policy


def _publish_no_replace(temporary, destination):
    if os.name == "nt":
        # Unlike POSIX rename, Windows rename refuses an existing destination.
        os.rename(temporary, destination)
    else:
        os.link(temporary, destination)


def publish_json(root, relative_path, value, *, policy=None):
    """Atomically create, never replace, a canonical JSON or gzip artifact.

    Windows no-replace rename or a POSIX same-directory hard link publishes the
    fully fsynced temporary file. Unsupported filesystems fail; there is no
    non-atomic or overwriting fallback.
    """
    destination = _destination(root, relative_path)
    require_publication_policy(root, policy)
    payload = canonical_json_bytes(value)
    if destination.name.endswith(".gz"):
        buffer = io.BytesIO()
        with gzip.GzipFile(fileobj=buffer, mode="wb", filename="", mtime=0) as stream:
            stream.write(payload)
        payload = buffer.getvalue()
    if policy is not None:
        policy.admit(destination.relative_to(configuration.ROOT.resolve()).as_posix(), len(payload))
    temporary = _no_links(destination.parent / f".{destination.name}.publishing.tmp")
    if destination.exists() or temporary.exists():
        raise FileExistsError(destination if destination.exists() else temporary)
    _no_links(destination.parent).mkdir(parents=True, exist_ok=True)
    # Failed write/fsync/link retains this exact one-attempt temporary. A new
    # process cannot produce unbounded UUID files by retrying the same slot.
    with temporary.open("xb") as stream:
        if stream.write(payload) != len(payload):
            raise OSError("short artifact payload write; owned temporary retained")
        stream.flush()
        os.fsync(stream.fileno())
    _no_links(temporary)
    _destination(root, relative_path)
    _publish_no_replace(temporary, destination)
    if temporary.exists():
        _no_links(temporary).unlink()
    return {"path": destination.relative_to(configuration.ROOT.resolve()).as_posix(), "sha256": hashlib.sha256(payload).hexdigest(), "bytes": len(payload)}


def read_record(root, record):
    path = _record_path(root, record)
    payload = path.read_bytes()
    if len(payload) != record["bytes"] or hashlib.sha256(payload).hexdigest() != record["sha256"]:
        raise ValueError("artifact bytes or SHA-256 changed")
    try:
        return _decode(gzip.decompress(payload) if path.name.endswith(".gz") else payload)
    except (OSError, EOFError, UnicodeError, json.JSONDecodeError, zlib.error) as exc:
        raise ValueError("invalid JSON/gzip artifact") from exc


def _integer(value, lower, upper, name):
    if type(value) is not int or not lower <= value <= upper:
        raise ValueError(f"invalid {name}")


def _binding(value):
    if type(value) is not dict or set(value) != {"manifest_sha256", "stage", "chunk_index", "round_index"}:
        raise ValueError("unknown or incomplete epoch binding")
    if not configuration.valid_digest(value["manifest_sha256"]) or value["stage"] not in ("B", "C"):
        raise ValueError("invalid epoch scientific identity")
    _integer(value["chunk_index"], 0, 35, "chunk index")
    _integer(value["round_index"], 0, 2**31 - 1, "round index")


def _coordinates(values):
    if type(values) is not list or not values:
        raise ValueError("an explicit nonempty coordinate inventory is required")
    checked = []
    for pair in values:
        if type(pair) is not list or len(pair) != 2:
            raise ValueError("coordinate must be [initial_index,budget_index]")
        for v in pair:
            _integer(v, 0, 100, "coordinate")
        checked.append(tuple(pair))
    if len(set(checked)) != len(checked):
        raise ValueError("duplicate coordinate")
    return [list(pair) for pair in sorted(checked)]


def _passed(value):
    if value.get("status") not in ("valid", "valid_with_warnings") or type(value.get("error_count")) is not int or value["error_count"] != 0 or value.get("errors") != []:
        raise ValueError("artifact hard gate did not pass")


def _epoch(root, value, expected_binding, expected_coordinates, kind):
    _binding(expected_binding)
    if kind not in ("epoch", "checkpoint") or type(value) is not dict or set(value) != {"schema_version", "kind", "binding", "coordinates", "coordinates_sha256", "records", "records_sha256"}:
        raise ValueError("unknown epoch/checkpoint schema")
    if value["schema_version"] != "1.0" or value["kind"] != kind or value["binding"] != expected_binding:
        raise ValueError("epoch binding or version mismatch")
    _binding(value["binding"])
    coordinates = _coordinates(expected_coordinates)
    coordinate_set = {tuple(pair) for pair in coordinates}
    if value["coordinates"] != coordinates or value["coordinates_sha256"] != json_sha256(coordinates):
        raise ValueError("epoch declared coordinate coverage or hash changed")
    records = value["records"]
    if type(records) is not list or value["records_sha256"] != json_sha256(records):
        raise ValueError("epoch record inventory hash changed")
    covered = []
    for entry in records:
        if type(entry) is not dict or set(entry) != {"initial_index", "budget_index", "record"}:
            raise ValueError("invalid epoch cell entry")
        pair = [entry["initial_index"], entry["budget_index"]]
        _coordinates([pair])
        covered.append(pair)
        cell = read_record(root, entry["record"])
        if type(cell) is not dict or cell.get("schema_version") != "1.0" or cell.get("binding") != expected_binding or cell.get("coordinate") != {"initial_index": pair[0], "budget_index": pair[1]}:
            raise ValueError("cell record differs from epoch binding or coordinate")
        _binding(cell["binding"])
        _coordinates([[cell["coordinate"]["initial_index"], cell["coordinate"]["budget_index"]]])
        _passed(cell)
    if covered != sorted(covered) or len({tuple(p) for p in covered}) != len(covered) or any(tuple(p) not in coordinate_set for p in covered):
        raise ValueError("epoch has duplicated, unordered or undeclared coordinates")
    if kind == "epoch" and covered != coordinates:
        raise ValueError("completed epoch requires exact coordinate coverage")
    return value


def publish_epoch(root, relative_path, binding, coordinates, records, *, kind="epoch", policy=None):
    """Publish an immutable complete epoch or explicitly partial checkpoint.

    Coordinates always declare the full intended grid. Checkpoint records are
    only its completed, individually passed subset; they are never acceptance.
    """
    coordinates = _coordinates(coordinates)
    records = sorted(records, key=lambda item: (item["initial_index"], item["budget_index"]))
    value = {"schema_version": "1.0", "kind": kind, "binding": binding, "coordinates": coordinates, "coordinates_sha256": json_sha256(coordinates), "records": records, "records_sha256": json_sha256(records)}
    _epoch(root, value, binding, coordinates, kind)
    return publish_json(root, relative_path, value, policy=policy)


def read_epoch(root, record, expected_binding, expected_coordinates, *, kind="epoch"):
    return _epoch(root, read_record(root, record), expected_binding, expected_coordinates, kind)


def _freeze_record(record):
    _record_shape(record)
    if not record["path"].startswith(FORMAL_ROOTS[0] + "/"):
        raise ValueError("frozen B records require the independent formal output owner")
    _record_path(configuration.ROOT / FORMAL_ROOTS[0], record)


def validate_B_freeze_inventory(value, expected_manifest_sha256):
    """Check the complete structural B inventory; perform no scientific replay.

    Callers must separately read/hash the row, epoch and independent audit
    records and establish that this inventory is reconstructed from them.
    Analytical cells may have zero local starts, but require explicit coverage
    and certificate counts. All 367236 cells must be independently covered.
    """
    if not configuration.valid_digest(expected_manifest_sha256):
        raise ValueError("invalid expected scientific manifest")
    if type(value) is not dict or set(value) != {"schema_version", "kind", "manifest_sha256", "stage", "chunks"} or value["schema_version"] != "1.0" or value["kind"] != "B_freeze" or value["stage"] != "B" or value["manifest_sha256"] != expected_manifest_sha256:
        raise ValueError("unknown or mismatched frozen B identity")
    chunks = value["chunks"]
    if type(chunks) is not list or len(chunks) != 36:
        raise ValueError("freeze requires exactly 36 B chunks")
    record_paths = set()
    def unique_record(record):
        _freeze_record(record)
        if record["path"] in record_paths:
            raise ValueError("duplicate B artifact path")
        record_paths.add(record["path"])
    audit_keys = {"manifest_sha256", "stage", "chunk_index", "status", "error_count", "errors", "coverage_count", "numerical_coverage_count", "analytical_coverage_count", "analytical_certificate_count", "expected_starts", "attempted_starts", "evaluation_failure_count", "max_scaled_gap", "max_direct_scaled_gap"}
    for chunk_index, chunk in enumerate(chunks):
        if type(chunk) is not dict or set(chunk) != {"chunk_index", "epoch_record", "audit_record", "audit", "rows"} or type(chunk["chunk_index"]) is not int or chunk["chunk_index"] != chunk_index:
            raise ValueError("duplicate, missing or unordered B chunk")
        unique_record(chunk["epoch_record"])
        unique_record(chunk["audit_record"])
        audit = chunk["audit"]
        if type(audit) is not dict or set(audit) != audit_keys or audit["manifest_sha256"] != expected_manifest_sha256 or audit["stage"] != "B" or type(audit["chunk_index"]) is not int or audit["chunk_index"] != chunk_index:
            raise ValueError("B independent audit identity mismatch")
        _passed(audit)
        for key in ("coverage_count", "numerical_coverage_count", "analytical_coverage_count", "analytical_certificate_count", "expected_starts", "attempted_starts", "evaluation_failure_count"):
            _integer(audit[key], 0, 2**63 - 1, key)
        if audit["coverage_count"] != 10201 or audit["evaluation_failure_count"] != 0 or audit["expected_starts"] != audit["attempted_starts"] or audit["expected_starts"] < audit["numerical_coverage_count"]:
            raise ValueError("B audit coverage, start count or evaluation failure")
        for key in ("max_scaled_gap", "max_direct_scaled_gap"):
            gap = audit[key]
            if type(gap) not in (int, float) or not math.isfinite(gap) or not 0 <= gap <= 1e-6:
                raise ValueError("B audit gap exceeds hard gate")
        rows = chunk["rows"]
        if type(rows) is not list or len(rows) != 101:
            raise ValueError("freeze requires all 101 rows per chunk")
        numerical = analytical = 0
        for initial, row in enumerate(rows):
            if type(row) is not dict or set(row) != {"initial_index", "record", "cells"} or type(row["initial_index"]) is not int or row["initial_index"] != initial:
                raise ValueError("duplicate, missing or unordered B row")
            unique_record(row["record"])
            if type(row["cells"]) is not list or len(row["cells"]) != 101:
                raise ValueError("freeze requires all 101 budgets per row")
            for budget, cell in enumerate(row["cells"]):
                if type(cell) is not dict or set(cell) != {"budget_index", "coverage8", "coverage_sha256", "audit_kind"} or type(cell["budget_index"]) is not int or cell["budget_index"] != budget:
                    raise ValueError("duplicate, missing or unordered B budget")
                coverage = cell["coverage8"]
                if type(coverage) is not list or len(coverage) != 8 or any(type(x) not in (int, float) or not math.isfinite(x) or not 0 <= x <= 1 for x in coverage):
                    raise ValueError("B coverage requires eight finite unit-interval values")
                if cell["coverage_sha256"] != hashlib.sha256(struct.pack("<8d", *coverage)).hexdigest():
                    raise ValueError("frozen B float64 bytes changed")
                if cell["audit_kind"] == "numerical":
                    numerical += 1
                elif cell["audit_kind"] == "analytical":
                    analytical += 1
                else:
                    raise ValueError("B cell lacks explicit independent audit coverage")
        if audit["numerical_coverage_count"] != numerical or audit["analytical_coverage_count"] != analytical or audit["analytical_certificate_count"] != analytical:
            raise ValueError("B numerical/analytical audit coverage is incomplete")
    return value
