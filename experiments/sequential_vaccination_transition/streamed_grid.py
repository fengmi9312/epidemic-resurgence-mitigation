"""Bounded source windows and immutable, authenticated grid row views.

Scientific authentication is owned by grid.read_grid. These views retain pins
and compact policy arrays, never decoded scientific row/history graphs.
"""
from __future__ import annotations

from collections import OrderedDict
from collections.abc import Sequence
from copy import deepcopy
from types import SimpleNamespace

import numpy as np

from . import artifacts, optimization as opt, sources as src


class SourceRows(Sequence):
    """At most three independently hash-checked accepted-v2 source rows."""

    def __init__(self, sources, chunk, side):
        self.sources, self.chunk, self.side = sources, chunk, side
        self._rows = OrderedDict()

    def __len__(self):
        return self.side

    def clear(self):
        self._rows.clear()

    def __getitem__(self, index):
        if type(index) is not int or not 0 <= index < self.side:
            raise IndexError(index)
        if index not in self._rows:
            # Evict before decoding: only two old decoded rows coexist with
            # the incoming third row and its separately budgeted codec scratch.
            if len(self._rows) == 3:
                self._rows.popitem(last=False)
            value = src.load_row(self.sources, self.sources.rows[(self.chunk, index)])
            if len(value["cells"]) != self.side:
                raise ValueError("source chunk has incomplete budget coverage")
            self._rows[index] = value
        self._rows.move_to_end(index)
        return self._rows[index]


class RecordRows(Sequence):
    """A pinned ledger; every access reopens and rehashes exactly one row."""

    def __init__(self, root, records):
        self.root = artifacts.artifact_root(root, allow_exploration=True)
        self._records = tuple(artifacts.canonical_json_bytes(entry) for entry in records)
        for index, raw in enumerate(self._records):
            entry = artifacts._decode(raw)
            if set(entry) != {"initial_index", "record"} or entry["initial_index"] != index:
                raise ValueError("row ledger must be exact and ordered")
            artifacts._record_path(self.root, entry["record"])

    def __len__(self):
        return len(self._records)

    def record(self, index):
        if type(index) is not int or not 0 <= index < len(self):
            raise IndexError(index)
        return artifacts._decode(self._records[index])["record"]

    def __getitem__(self, index):
        value = artifacts.read_record(self.root, self.record(index))
        if value.get("initial_index") != index:
            raise ValueError("row coordinate differs from its pinned ledger")
        return value


def readonly_array(value, dtype):
    """An immutable bytes backing store also prevents setflags(write=True)."""
    array = np.asarray(value, dtype=dtype)
    return np.frombuffer(array.tobytes(order="C"), dtype=dtype).reshape(array.shape)


_AUTHENTICATED = object()


class AuthenticatedRows(RecordRows):
    """Private construction occurs only after the entire epoch barrier passes."""

    def __init__(self, token, root, records, policies, numerical, polish, key):
        if token is not _AUTHENTICATED:
            raise ValueError("partial or unauthenticated grid cannot expose donors")
        super().__init__(root, records)
        self.policy_index = readonly_array(policies, "<f8")
        self.numerical_mask = readonly_array(numerical, "?")
        self.polish_improvement = readonly_array(polish, "<f8")
        self._key = artifacts.canonical_json_bytes(key)
        self._sealed = True

    def __setattr__(self, name, value):
        if getattr(self, "_sealed", False):
            raise AttributeError("authenticated grid handles are immutable")
        super().__setattr__(name, value)

    @property
    def key(self):
        return artifacts._decode(self._key)

    def policy(self, initial, budget):
        return self.policy_index[initial, budget]


class EpochBuilder:
    """Only compact arrays are mutable while scientific rows are checked."""

    def __init__(self, side):
        self.side, self.count = side, 0
        self.policies = np.empty((side, side, 12), dtype="<f8")
        self.numerical = np.zeros((side, side), dtype=bool)
        self.polish = np.zeros((side, side), dtype="<f8")

    def add(self, row):
        if row["initial_index"] != self.count or len(row["cells"]) != self.side:
            raise ValueError("epoch builder received a missing or unordered row")
        for budget, cell in enumerate(row["cells"]):
            self.policies[self.count, budget] = opt.policy_vector(cell["policy"])
            self.numerical[self.count, budget] = cell["kind"] == "numerical"
            for result in cell["rounds"]:
                if result["phase"] == "polish":
                    self.polish[self.count, budget] = result["scaled_improvement"]
        self.count += 1

    def seal(self, root, epoch_record, epoch, source_identity):
        if self.count != self.side or len(epoch["rows"]) != self.side:
            raise ValueError("complete epoch authentication is required before donor exposure")
        key = {**epoch["binding"], "epoch_record": epoch_record, "source_identity_sha256": artifacts.json_sha256(source_identity), "B_freeze_sha256": epoch["B_freeze_sha256"], "ordered_row_ledger_sha256": epoch["row_records_sha256"]}
        # The immutable manifest SHA transitively binds the independent
        # orchestration revision and exact numerical/code inventory. The stage
        # caller authenticates that complete manifest before entering grid.
        return AuthenticatedRows(_AUTHENTICATED, root, epoch["rows"], self.policies, self.numerical, self.polish, key)


def source_bundle(sources, chunk, initial, side):
    """Only source descriptors/pins for the target and adjacent rows cross IPC."""
    indices = range(max(0, initial - 1), min(side, initial + 2))
    seeds = getattr(sources, "manifest", {}).get("seed_row_digests", {})
    entries = [{"source": deepcopy(sources.rows[(chunk, i)]), "row_sha256": sources.row_digests[sources.rows[(chunk, i)]["row_id"]], "seed_row_sha256": seeds.get(sources.rows[(chunk, i)]["row_id"])} for i in indices]
    return {"entries": entries, "identity": {"source_binding": deepcopy(sources.identity.get("source_binding", {}))}, "source_identity_sha256": artifacts.json_sha256(sources.identity)}


def bundle_sources(bundle, config):
    rows, digests, seeds = {}, {}, {}
    for entry in bundle["entries"]:
        source = entry["source"]
        key = (source["chunk_index"], source["total_index"])
        if key in rows:
            raise ValueError("duplicate worker source coordinate")
        rows[key] = source
        digests[source["row_id"]] = entry["row_sha256"]
        seeds[source["row_id"]] = entry["seed_row_sha256"]
    return SimpleNamespace(config=config, rows=rows, row_digests=digests, manifest={"seed_row_digests": seeds}, identity=bundle["identity"])
