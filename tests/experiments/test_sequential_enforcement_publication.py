"""Bounded publication checks use tiny payloads and mocked scientific kernels only."""
from copy import deepcopy
import errno
import gzip
import hashlib
import io
import pickle
from pathlib import Path

import pytest

from experiments.sequential_vaccination_transition import artifacts, configuration, grid
from test_sequential_vaccination_grid import small_grid


def identity(*, manifest="a" * 64, source=None, stage="B_compute", chunk=0):
    return {"manifest_sha256": manifest, "scientific_execution_core_sha256": "b" * 64,
            "source_identity_sha256": source or "c" * 64,
            "enforcement_record": {"path": "logs/sequential_vaccination_transition/v1/releases/test/enforcement.json", "sha256": "d" * 64, "bytes": 1},
            "attempt_id": "software-test", "stage": stage, "chunk_index": chunk}


@pytest.fixture
def owner(tmp_path, monkeypatch):
    monkeypatch.setattr(configuration, "ROOT", tmp_path)
    return artifacts.artifact_root(artifacts.FORMAL_ROOTS[0])


def policy_for(root, names, cap=1000000, **kwargs):
    prefix = root.relative_to(configuration.ROOT).as_posix()
    return artifacts.PublicationPolicy(identity(**kwargs), {prefix + "/" + name: cap for name in names})


def expected_bytes(value, compressed):
    payload = artifacts.canonical_json_bytes(value)
    if compressed:
        buffer = io.BytesIO()
        with gzip.GzipFile(fileobj=buffer, mode="wb", filename="", mtime=0) as stream:
            stream.write(payload)
        payload = buffer.getvalue()
    return payload


def test_formal_writer_requires_explicit_capability_before_creating_files(owner):
    for policy in (None, {}, {"environment_trusted": True}):
        with pytest.raises(ValueError, match="policy"):
            artifacts.publish_json(owner, "result.json", {"value": 1}, policy=policy)
    assert not owner.exists()


@pytest.mark.parametrize("compressed", [False, True])
@pytest.mark.parametrize("difference", [-1, 0, 1])
def test_complete_payload_boundary_preserves_canonical_bytes(owner, compressed, difference):
    value = {"signed_zero": -0.0, "warnings": ["finite_search_does_not_certify_global_optimality", "诊断"], "history": [{"x": 1e-20}]}
    name = "result.json.gz" if compressed else "result.json"
    payload = expected_bytes(value, compressed)
    policy = policy_for(owner, [name], len(payload) + difference)
    if difference < 0:
        with pytest.raises(artifacts.PublicationLimitError) as caught:
            artifacts.publish_json(owner, name, value, policy=policy)
        assert caught.value.proposed_bytes == len(payload)
        assert caught.value.cap == len(payload) - 1
        assert caught.value.original_diagnostic_published is False
        assert not owner.exists()
    else:
        record = artifacts.publish_json(owner, name, value, policy=policy)
        assert (owner / name).read_bytes() == payload
        assert record["bytes"] == len(payload)
        assert record["sha256"] == hashlib.sha256(payload).hexdigest()
        assert artifacts.read_record(owner, record) == value
        assert not list(owner.glob(".*.publishing.tmp"))


def test_policy_does_not_admit_new_paths_or_second_attempt(owner):
    policy = policy_for(owner, ["ok.json"])
    with pytest.raises(artifacts.PublicationLimitError):
        artifacts.publish_json(owner, "unowned.json", {}, policy=policy)
    record = artifacts.publish_json(owner, "ok.json", {}, policy=policy)
    before = (owner / "ok.json").read_bytes()
    with pytest.raises(artifacts.PublicationLimitError):
        artifacts.publish_json(owner, "ok.json", {"new": 1}, policy=policy)
    with pytest.raises(FileExistsError):
        artifacts.publish_json(owner, "ok.json", {"new": 1}, policy=policy_for(owner, ["ok.json"]))
    assert (owner / "ok.json").read_bytes() == before and artifacts.read_record(owner, record) == {}


@pytest.mark.parametrize("cap", [0, -1, True, 1.5])
def test_policy_rejects_invalid_caps(owner, cap):
    with pytest.raises(ValueError):
        policy_for(owner, ["x.json"], cap)


def test_policy_snapshots_and_child_scope_cannot_expand(owner):
    parent = policy_for(owner, ["row.json", "clock.json", "failed.json"])
    prefix = owner.relative_to(configuration.ROOT).as_posix()
    task_record = {"path": prefix + "/task.json", "sha256": "a" * 64, "bytes": 1}
    child = parent.derive([prefix + "/row.json", prefix + "/failed.json"], owner={"epoch_index": 0, "initial_index": 1, "task_record": task_record})
    child.slots[prefix + "/foreign.json"] = 100
    child.identity["attempt_id"] = "foreign"
    assert prefix + "/foreign.json" not in child.slots and child.identity["attempt_id"] == "software-test"
    with pytest.raises(ValueError):
        child.derive([prefix + "/clock.json"])
    copied = pickle.loads(pickle.dumps(child))
    artifacts.publish_json(owner, "row.json", {}, policy=copied)
    with pytest.raises(FileExistsError):
        artifacts.publish_json(owner, "row.json", {}, policy=child)
    # A worker success leaves the shared failure slot available for the parent's independent validation.
    artifacts.publish_json(owner, "failed.json", {"invalid_after_parent_check": True}, policy=parent)
    with pytest.raises(FileExistsError):
        artifacts.publish_json(owner, "failed.json", {}, policy=copied)


@pytest.mark.parametrize("failure", ["short_write", "fsync", "link"])
def test_partial_or_complete_failed_temporary_is_retained_once(owner, monkeypatch, failure):
    payload = expected_bytes({"diagnostic": "complete payload"}, False)
    original_open = Path.open
    if failure == "short_write":
        class ShortWriter:
            def __init__(self, stream): self.stream = stream
            def __enter__(self): self.stream.__enter__(); return self
            def __exit__(self, *args): return self.stream.__exit__(*args)
            def write(self, data): return self.stream.write(data[:3])
        def short_open(path, *args, **kwargs):
            stream = original_open(path, *args, **kwargs)
            return ShortWriter(stream) if args and args[0] == "xb" else stream
        monkeypatch.setattr(Path, "open", short_open)
    elif failure == "fsync":
        monkeypatch.setattr(artifacts.os, "fsync", lambda fd: (_ for _ in ()).throw(OSError(errno.EDQUOT, "quota exhausted")))
    else:
        monkeypatch.setattr(artifacts, "_publish_no_replace", lambda *args: (_ for _ in ()).throw(OSError(errno.EDQUOT, "quota exhausted")))
    with pytest.raises(OSError):
        artifacts.publish_json(owner, "diagnostic.json", {"diagnostic": "complete payload"}, policy=policy_for(owner, ["diagnostic.json"]))
    temporary = owner / ".diagnostic.json.publishing.tmp"
    assert temporary.read_bytes() == (payload[:3] if failure == "short_write" else payload)
    assert not (owner / "diagnostic.json").exists()
    with pytest.raises(FileExistsError):
        artifacts.publish_json(owner, "diagnostic.json", {}, policy=policy_for(owner, ["diagnostic.json"]))
    assert list(owner.iterdir()) == [temporary]


def test_resource_exception_roundtrips_through_process_transport():
    original = artifacts.PublicationLimitError("outputs/sequential_vaccination_transition/v1/x.json", 4, 5, "cap exceeded")
    restored = pickle.loads(pickle.dumps(original))
    assert (restored.path, restored.cap, restored.proposed_bytes, restored.reason) == (original.path, 4, 5, "cap exceeded")


def chunk_policy(c, *, audit=False, cap=10000000):
    names = []
    for epoch in ([4] if audit else range(5)):
        prefix = "B/chunk_00/" + ("audit" if audit else f"epoch_{epoch:02d}")
        for i in range(grid.SIDE):
            names.extend(prefix + f"/{kind}_{i:03d}{suffix}" for kind, suffix in (("task", ".json"), ("row", ".json.gz"), ("clock", ".json"), ("failed_row", ".json.gz"), ("checkpoint", ".json"), ("failed_protocol", ".json"), ("worker_failure", ".json")))
        names.extend(prefix + "/" + name for name in ("epoch.json", "failed_epoch.json", "rescue_selection.json.gz", "rescue_selection_failed.json.gz", "audit.json", "failed_audit.json"))
    return policy_for(c.root, names, cap, manifest=c.run.sha, source=artifacts.json_sha256(c.sources.identity), stage="B_audit" if audit else "B_compute")


def formal_grid(c):
    c.root = artifacts.artifact_root(artifacts.FORMAL_ROOTS[0])
    return c


def test_mock_grid_threads_policy_through_every_epoch_and_audit(small_grid):
    c = formal_grid(small_grid)
    record = grid.compute_chunk(c.root, c.sources, c.run.sha, "B", 0, publication_policy=chunk_policy(c))
    audit_record = grid.audit_chunk(c.root, c.sources, c.run.sha, "B", 0, record, publication_policy=chunk_policy(c, audit=True))
    audit, _ = grid.read_audit(c.root, audit_record, record, c.sources, c.run.sha, "B", 0)
    assert audit["summary"]["coverage_count"] == 9
    assert len(list(c.root.rglob("task_*.json"))) == 18
    assert c.baseline == c.original


@pytest.mark.parametrize("damage", ["manifest", "source", "stage", "chunk", "row", "epoch", "task", "slots", "core", "enforcement", "attempt", "cap", "missing", "missing_digest"])
def test_worker_rejects_foreign_policy_before_kernel(small_grid, damage):
    c = formal_grid(small_grid)
    expected = grid.binding(c.run.sha, "B", 0, 0)
    descriptor = grid._row_task(c.root, c.sources, expected, 0, None, None, None, None, None, [], publication_policy=chunk_policy(c))
    if damage == "missing":
        descriptor.pop("publication_policy")
    elif damage == "missing_digest":
        descriptor.pop("publication_policy_sha256")
    else:
        old = descriptor["publication_policy"]
        ident, slots, owner = old.identity, old.slots, old.owner
        if damage == "manifest": ident["manifest_sha256"] = "f" * 64
        elif damage == "source": ident["source_identity_sha256"] = "f" * 64
        elif damage == "stage": ident["stage"] = "B_audit"
        elif damage == "chunk": ident["chunk_index"] = 1
        elif damage == "row": owner["initial_index"] = 1
        elif damage == "epoch": owner["epoch_index"] = 1
        elif damage == "task": owner["task_record"]["sha256"] = "f" * 64
        elif damage == "slots": slots[next(iter(slots)).replace("000", "001")] = 10000000
        elif damage == "core": ident["scientific_execution_core_sha256"] = "f" * 64
        elif damage == "enforcement": ident["enforcement_record"]["sha256"] = "f" * 64
        elif damage == "attempt": ident["attempt_id"] = "foreign-attempt"
        elif damage == "cap": slots[next(iter(slots))] += 1
        descriptor["publication_policy"] = artifacts.PublicationPolicy(ident, slots, owner=owner)
    with pytest.raises(ValueError, match="policy"):
        grid._publish_row_task(descriptor)
    assert c.state.calls == []
    assert not list(c.root.rglob("row_*.json.gz"))


def test_worker_payload_overflow_stops_new_batches_and_keeps_unknown_cost(small_grid):
    c = formal_grid(small_grid)
    full = chunk_policy(c)
    slots = full.slots
    slots[artifacts.FORMAL_ROOTS[0] + "/B/chunk_00/epoch_00/row_000.json.gz"] = 1
    policy = artifacts.PublicationPolicy(full.identity, slots)
    with pytest.raises(artifacts.PublicationLimitError) as caught:
        grid.compute_chunk(c.root, c.sources, c.run.sha, "B", 0, workers=1, publication_policy=policy)
    assert caught.value.cap == 1 and caught.value.proposed_bytes > 1
    assert (c.root / "B/chunk_00/epoch_00/task_000.json").exists()
    assert not (c.root / "B/chunk_00/epoch_00/task_001.json").exists()
    assert not (c.root / "B/chunk_00/epoch_00/clock_000.json").exists()
    assert not (c.root / "B/chunk_00/epoch_00/failed_epoch.json").exists()
    assert not list(c.root.rglob("*.publishing.tmp"))


@pytest.mark.parametrize("damage", ["row", "epoch", "task", "slots"])
def test_recomputed_transport_digest_cannot_substitute_actual_task_owner(small_grid, damage):
    c = formal_grid(small_grid)
    descriptor = grid._row_task(c.root, c.sources, grid.binding(c.run.sha, "B", 0, 0), 0, None, None, None, None, None, [], publication_policy=chunk_policy(c))
    old = descriptor["publication_policy"]
    owner, slots = old.owner, old.slots
    if damage == "row": owner["initial_index"] = 1
    elif damage == "epoch": owner["epoch_index"] = 1
    elif damage == "task": owner["task_record"]["sha256"] = "f" * 64
    else: slots[next(iter(slots)).replace("000", "001")] = 10000000
    descriptor["publication_policy"] = artifacts.PublicationPolicy(old.identity, slots, owner=owner)
    descriptor["publication_policy_sha256"] = descriptor["publication_policy"].binding_sha256
    with pytest.raises(ValueError, match="task, source, epoch or row ownership"):
        grid._publish_row_task(descriptor)
    assert c.state.calls == [] and not list(c.root.rglob("row_*.json.gz"))
