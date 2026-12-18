"""Independent in-memory release-graph counterexamples; no live backend."""
from copy import deepcopy

import pytest

from experiments.sequential_vaccination_transition import artifacts, runtime as rt
from tests.experiments.test_sequential_vaccination_runtime import Proofs, complete_proofs
from tests.experiments.test_sequential_vaccination_submission import resource_table


def resource_body():
    return {"scientific_revision_record": None, "transferability_record": None, "scientific_execution_core_sha256": "a" * 64, "enforcement_record": None, "measurement_records": [], "stages": resource_table(), "node_hours_requested_upper_bound": 1, "cpu_hours_requested_upper_bound": 1, "cpu_hours_accepted_ceiling": 1, "output_bytes_upper_bound": 1, "file_count_upper_bound": 1, "io_pressure_assessment": "independent synthetic fixture", "capacity_limitations": []}


@pytest.mark.parametrize("kind", list(rt.WRAPPERS))
def test_wrapper_payload_cannot_supply_approval_fields(kind):
    store = Proofs()
    version, wrapper_kind, candidate_kind, fields = rt.WRAPPERS[kind]
    body = {name: None for name in fields.split()}
    record = store.wrap(kind, body)
    value = artifacts._decode(store.read(record["path"]))
    value["production_ready"] = True
    wrong = store.put(record["path"], value)
    with pytest.raises(ValueError, match="wrapper"):
        rt.reviewed_candidate(wrong, kind, store.read)


@pytest.mark.parametrize("kind", list(rt.WRAPPERS))
def test_candidate_cannot_embed_own_review(kind):
    store = Proofs()
    fields = rt.WRAPPERS[kind][3].split()
    body = {name: None for name in fields}
    body["independent_review_record"] = {"path": rt.RELEASE_ROOT + "/" + kind + ".review.json", "sha256": "a" * 64, "bytes": 1}
    record = store.wrap(kind, body)
    with pytest.raises(ValueError, match="candidate"):
        rt.reviewed_candidate(record, kind, store.read)


@pytest.mark.parametrize("later", ["resource_plan.json", "resource_plan.candidate.json", "resource_plan.review.json", "resource_assessment.json", "resource_assessment.review.json", "RELEASE.candidate.json"])
def test_nested_current_or_descendant_records_rejected(later):
    store = Proofs()
    body = resource_body()
    body["capacity_limitations"] = [{"nested": store.put(rt.RELEASE_ROOT + "/" + later, {})}]
    record = store.wrap("resource_plan", body)
    with pytest.raises(ValueError, match="future|itself"):
        rt.reviewed_candidate(record, "resource_plan", store.read)


@pytest.mark.parametrize("damage", ["self", "wrapper", "unrelated", "omitted_check", "false_check", "wrong_subject_kind"])
def test_review_subject_and_ancestor_evidence_are_exact(damage):
    store = Proofs()
    body = resource_body()
    unrelated = store.put(rt.LOG + "/unrelated.json", {})
    def change(review):
        if damage == "self": review["evidence_records"] = [{"path": rt.RELEASE_ROOT + "/resource_plan.review.json", "sha256": "a" * 64, "bytes": 1}]
        if damage == "wrapper": review["subject_record"]["path"] = rt.RELEASE_ROOT + "/resource_plan.json"
        if damage == "unrelated": review["evidence_records"] = [unrelated]
        if damage == "omitted_check": review["checks"].pop("full_history_memory_io")
        if damage == "false_check": review["checks"]["resource_limits"] = False
        if damage == "wrong_subject_kind": review["subject_kind"] = "sequential_production_release_candidate"
    record = store.wrap("resource_plan", body, error=change)
    with pytest.raises(ValueError):
        rt.reviewed_candidate(record, "resource_plan", store.read)


def test_valid_candidate_reader_never_publishes_or_mutates():
    store = Proofs()
    record = store.wrap("resource_plan", resource_body())
    original = deepcopy(store.files)
    value = rt.reviewed_candidate(record, "resource_plan", store.read)
    assert value["kind"] == "sequential_resource_plan_candidate"
    assert store.files == original


@pytest.mark.parametrize("change", [{"error_count": False}, {"error_count": -1}, {"status": "completed"}, {"remote_root": rt.REMOTE_ROOT + "-backup"}])
def test_M1_requires_integer_zero_and_exact_remote_owner(change):
    store, manifest, metadata, identity, core = complete_proofs()
    value = artifacts._decode(store.read(metadata["path"]))
    value.update(change)
    changed = store.put(metadata["path"], value)
    with pytest.raises(ValueError):
        rt.verify_release_records(manifest, changed, store.read, identity, core)


def test_M1_cannot_include_own_record_or_future_attempt():
    for path in (rt.RELEASE_ROOT + "/M1.json", rt.LOG + "/submissions/new/accepted.json"):
        store, manifest, metadata, identity, core = complete_proofs()
        value = artifacts._decode(store.read(metadata["path"]))
        value["package_records"].append({"path": path, "sha256": "a" * 64, "bytes": 1})
        changed = store.put(metadata["path"], value)
        with pytest.raises(ValueError):
            rt.verify_release_records(manifest, changed, store.read, identity, core)


def test_realpath_boundary_uses_resolved_destination_before_mutation():
    calls = []
    def command(args, timeout):
        calls.append((args, timeout))
        return {"returncode": 0, "stdout": rt.REMOTE_ROOT + "-backup/escape\n", "stderr": ""}
    with pytest.raises(ValueError, match="boundary"):
        rt.checked_remote_path(rt.REMOTE_ROOT + "/new", command)
    assert calls == [(["realpath", "-m", rt.REMOTE_ROOT + "/new"], 30)]


def test_missing_integration_marker_fails_before_any_backend_access(monkeypatch):
    from experiments.sequential_vaccination_transition.slurm import submit
    class NeverAccess:
        def __getattr__(self, name):
            raise AssertionError("backend access before integration: " + name)
    monkeypatch.setattr(rt, "ensure_integrated", lambda: (_ for _ in ()).throw(RuntimeError("unintegrated")))
    with pytest.raises(RuntimeError, match="unintegrated"):
        submit.submit_full_dag({}, {}, "never-submitted", NeverAccess())


def test_schema2_keeps_original_observation_offsets_and_unknown_costs():
    store, manifest, metadata, identity, core = complete_proofs()
    original = deepcopy(store.files)
    bundle = rt.verify_release_records(manifest, metadata, store.read, identity, core)
    assert len(bundle["manifest"]["code_records"]) == 13
    assert bundle["resource_assessment"]["full_stage_actual_measured"] is False
    assert bundle["resource_assessment"]["unresolved_components"][0]["component"] == "rescue"
    observation = rt.load_record(bundle["resource_assessment"]["observations"][0], store.read)
    assert observation["seed_offsets"] == {"initial": 100000019}
    assert observation["scientific_execution_core_sha256"] != artifacts.json_sha256(core)
    assert store.files == original


@pytest.mark.parametrize("defect", ["relabel_old_measurement", "wrong_seed_offset", "erase_unknown", "blocking_unknown", "pretend_full_stage", "pretend_measured_component", "missing_component", "mixed_inventory"])
def test_schema2_never_repairs_missing_or_mislabelled_evidence(defect):
    store, manifest, metadata, identity, core = complete_proofs(defect)
    original = deepcopy(store.files)
    with pytest.raises(ValueError):
        rt.verify_release_records(manifest, metadata, store.read, identity, core)
    assert store.files == original


@pytest.mark.parametrize("field,value", [("worker_peak_bytes", None), ("parent_residual_bytes", False), ("disk_bytes", 0), ("wall_seconds", float("inf")), ("parent_freeze_peak_bytes", -1)])
def test_unknown_or_noninteger_enforcement_limit_is_not_zero(field, value):
    request = resource_table()["C_compute"]
    limits = {"job_memory_bytes": request["memory_mib"] * 1024 ** 2, "parent_freeze_peak_bytes": 1024, "parent_residual_bytes": 1024, "worker_peak_bytes": 1024, "margin_bytes": 1024, "disk_bytes": 1024, "wall_seconds": request["wall_seconds"]}
    limits[field] = value
    with pytest.raises(ValueError):
        rt.validate_stage_ceiling(limits, request)


def test_schema1_wrappers_cannot_be_relabelled_by_schema2_loader():
    store = Proofs()
    record = store.wrap("resource_plan", resource_body())
    value = artifacts._decode(store.read(record["path"]))
    value["schema_version"] = "1.1"
    changed = store.put(record["path"], value)
    with pytest.raises(ValueError, match="wrapper"):
        rt.reviewed_candidate(changed, "resource_plan", store.read)
