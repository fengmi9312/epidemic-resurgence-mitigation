"""Synthetic immutable proofs in memory; no release/claim or science execution."""
from copy import deepcopy
import hashlib
from pathlib import Path

import pytest

from experiments.sequential_vaccination_transition import artifacts, runtime as rt
from tests.experiments.test_sequential_vaccination_submission import resource_table


class Proofs:
    def __init__(self):
        self.files = {}

    def put(self, path, value):
        raw = value if type(value) is bytes else artifacts.canonical_json_bytes(value)
        self.files[path] = raw
        return {"path": path, "sha256": hashlib.sha256(raw).hexdigest(), "bytes": len(raw)}

    def read(self, path):
        return self.files[path]

    def wrap(self, kind, body, *, error=None):
        version, wrapper_kind, candidate_kind, _ = rt.WRAPPERS[kind]
        candidate = self.put(rt.RELEASE_ROOT + "/" + kind + ".candidate.json", {"schema_version": version, "kind": candidate_kind, **body})
        review = {"schema_version": rt.SCHEMA, "kind": "sequential_candidate_review", "subject_kind": candidate_kind, "subject_record": candidate, "reviewer_role": "independent-test-fixture", "check_contract_version": rt.SCHEMA, "status": "pass", "error_count": 0, "errors": [], "checks": dict.fromkeys(rt.REVIEW_CHECKS[kind], True), "evidence_records": [candidate], "created_at_utc": "2026-11-02T00:00:00Z"}
        if error:
            error(review)
        record = self.put(rt.RELEASE_ROOT + "/" + kind + ".review.json", review)
        return self.put(rt.RELEASE_ROOT + "/" + kind + ".json", {"schema_version": version, "kind": wrapper_kind, "candidate_record": candidate, "review_record": record})


def complete_proofs(defect=None, executable=rt.REMOTE_ROOT + "/.conda-env/bin/python"):
    store = Proofs()
    root = Path(rt.configuration.ROOT)
    snapshot = store.put(rt.SNAPSHOT_PATH, (root / rt.SNAPSHOT_PATH).read_bytes())
    old = artifacts._decode(store.read(rt.SNAPSHOT_PATH))
    base_code, base_config = old["base_code_records"], old["base_config_record"]
    for entry in old["entries"]:
        store.files[entry["preserved"]["path"]] = (root / entry["preserved"]["path"]).read_bytes()
        store.files[entry["original"]["path"]] = store.files[entry["preserved"]["path"]]
    if defect == "snapshot_bytes":
        store.files[old["entries"][0]["preserved"]["path"]] = b"corrupt"
    old_config = artifacts._decode(store.read(rt.BASE_CONFIG))
    dep_path = old_config["source"]["frozen_dependencies"]["path"]
    store.files[dep_path] = (root / dep_path).read_bytes()
    for r in artifacts._decode(store.files[dep_path])["scientific_code_records"]:
        store.files[r["path"]] = (root / r["path"]).read_bytes()
    code = []
    for path in rt.CODE:
        raw = store.files.get(path, b"# synthetic new streaming module")
        if path not in rt.UNCHANGED_CODE:
            raw += b"\n# new scientific orchestration fixture, never deployed\n"
        code.append(store.put(path, raw))
    rounds = {"propagation_rounds": 2, "polish_rounds": 1, "maximum_rescue_rounds": 1, "initial_seed_offset": 0}
    core = {"schema_version": "1.0", "study": "sequential_vaccination_transition", "version": "v1", "source_record_set_sha256": "1" * 64, "final_row_ledger_sha256": "2" * 64, "source_dependency_records_sha256": "3" * 64, "grid": old_config["grid"], "seed_recipe": {"seed": old_config["seed"], "initial_seed_offset": 0, "rescue_seed_offset": 300000047}, "search_limits": old_config["search"], "round_contract": rounds, "model_input_records_sha256": "4" * 64, "numerical_module_records": [r for r in code if r["path"] in rt.UNCHANGED_CODE]}
    if defect == "mixed_inventory":
        code = [r for r in code if not r["path"].endswith("/streamed_grid.py")]
    core_sha = artifacts.json_sha256(core)
    identity = {"row_count": 3636, "cell_count": 367236, "shortage_cell_count": 77951, "full_row_scan_performed": False}
    proof = store.put(rt.LOG + "/measurements/test_contract.txt", b"in-memory contract fixture, not production evidence")
    changed = [{"path": r["path"], "before": next((b for b in base_code if b["path"] == r["path"]), None), "after": r} for r in code if r not in base_code]
    revision = {"revision_id": "streamed_epochs_parent_freeze_v2", "base_snapshot_manifest_record": snapshot, "base_code_records": base_code, "code_records": code, "unchanged_code_records": [r for r in base_code if r["path"] in rt.UNCHANGED_CODE], "changed_code_records": [] if defect == "missing_code_delta" else changed, "source_identity_without_config_sha256": artifacts.json_sha256(identity), "scientific_execution_core_sha256": core_sha, "round_contract": rounds, "regression_records": [proof], "streaming_contract_records": [proof]}
    revision_record = store.wrap("scientific_revision", revision)
    observation = store.put(rt.LOG + "/measurements/old_sample.json", {"kind": "sequential_resource_observation", "status": "valid", "error_count": False if defect == "measurement_bool_error" else 0, "scope": "old_offset_sample", "code_records_sha256": "a" * 64, "scientific_execution_core_sha256": "b" * 64, "seed_offsets": {"initial": 100000019}, "cpu_seconds": 1., "wall_seconds": 2., "raw_measurement_records": [proof]})
    decision = {"observation_record": observation, "original_code_records_sha256": "a" * 64, "original_scientific_core_sha256": "b" * 64, "original_seed_offsets": {"initial": 100000019}, "transferable_components": ["B_initial"], "nontransferable_components": sorted(rt.RESOURCE_COMPONENTS - {"B_initial"}), "rationale": "fixture: kernel only; IO/seed not transferred", "evidence_records": [proof]}
    if defect == "relabel_old_measurement":
        decision["original_seed_offsets"] = {"initial": 0}
    transfer_record = store.wrap("transferability", {"scientific_revision_record": revision_record, "scientific_execution_core_sha256": core_sha, "decisions": [decision]})
    resources = resource_table()
    from tests.experiments.test_sequential_enforcement_runtime import enforcement_value
    enforced = enforcement_value(resources, store.put, revision_record, transfer_record, core_sha)
    if defect in ("external_usage_omitted", "external_capacity_exceeded"):
        storage_record = enforced["external_storage_evidence_records"][0]
        storage = artifacts._decode(store.read(storage_record["path"]))
        storage["external_usage_bytes_upper_bound" if defect == "external_usage_omitted" else "capacity_bytes"] = 10**18 + 1 if defect == "external_usage_omitted" else 10**17
        enforced["external_storage_evidence_records"] = [store.put(storage_record["path"], storage)]
    enforcement = store.put(rt.RELEASE_ROOT + "/enforcement.json", enforced)
    resource = {"scientific_revision_record": revision_record, "transferability_record": transfer_record, "scientific_execution_core_sha256": core_sha, "enforcement_record": enforcement, "measurement_records": [observation], "stages": resources, **{k: v for k,v in rt.allocation_bounds(resources).items() if k != "accepted_allocation_cpu_hours_upper_bound"}, "output_bytes_upper_bound": 10**18, "file_count_upper_bound": 10**9, "io_pressure_assessment": "synthetic fixture only", "capacity_limitations": ["whole-stage measurements unavailable"]}
    if defect in ("storage_project_only", "storage_exact_boundary"):
        resource["output_bytes_upper_bound"] = sum(item["max_count"] * item["max_payload_bytes"] for item in enforced["publication_slots"].values())
        resource["file_count_upper_bound"] = sum(item["max_count"] for item in enforced["publication_slots"].values())
        if defect == "storage_exact_boundary":
            storage = artifacts._decode(store.read(enforced["external_storage_evidence_records"][0]["path"]))
            resource["output_bytes_upper_bound"] += storage["external_usage_bytes_upper_bound"]
            resource["file_count_upper_bound"] += storage["external_usage_inodes_upper_bound"]
    if defect == "descendant_in_candidate":
        resource["measurement_records"] = [store.put(rt.RELEASE_ROOT + "/RELEASE.review.json", {})]
    resource_record = store.wrap("resource_plan", resource)
    config = {**old_config, "schema_version": rt.SCHEMA, "production_ready": True, "resources": {"resource_plan_record": resource_record}}
    if defect == "scientific_config_change":
        config["seed"] += 1
    config_record = store.put(rt.RELEASE_CONFIG, config)
    identity["config_sha256"] = config_record["sha256"]
    bound = store.put(rt.LOG + "/measurements/structural_bound.json", {"kind": "sequential_structural_resource_bound", "status": "pass", "error_count": 0, "scientific_execution_core_sha256": core_sha, "components": sorted(rt.RESOURCE_COMPONENTS), "assumptions": ["synthetic finite workload"], "evidence_records": [proof], "peak_bytes_upper_bound": 1024, "disk_bytes_upper_bound": 1024, "wall_seconds_ceiling": 120})
    seed = store.put(rt.LOG + "/measurements/seed.json", {"status": "pass", "error_count": 0, "scientific_execution_core_sha256": core_sha, "production_initial_seed_offset": 100000019 if defect == "wrong_seed_offset" else 0, "basis": "structural_review", "measured_production_seed_compatible": False, "workload_assumptions": ["explicit test only"], "evidence_records": [proof]})
    coverage = {k: {"basis": "structural_bound", "evidence_record": bound} for k in rt.RESOURCE_COMPONENTS}
    coverage["B_initial"] = {"basis": "observation", "evidence_record": observation}
    coverage["rescue"] = {"basis": "unresolved_allowance", "evidence_record": bound}
    if defect == "missing_component":
        coverage.pop("row_checkpoint_io")
    assessment = {"error_count": 0, "full_stage_actual_measured": False, "resources_approved": defect != "incomplete_resources", "scientific_execution_core_sha256": core_sha, "final_code_records_sha256": artifacts.json_sha256(code), "release_config_record": config_record, "scientific_revision_record": revision_record, "transferability_record": transfer_record, "resource_plan_record": resource_record, "observations": [observation], "structural_bounds": [bound], "estimates": [], "unresolved_components": [{"component": "rescue", "unknown": "unmeasured rescue cost", "consequence": "not an observation", "disposition": "accepted_conservative_allowance", "allowance_bound_record": bound}], "component_coverage": coverage, "seed_compatibility_record": seed, "enforcement_record": enforcement}
    if defect == "erase_unknown":
        assessment["unresolved_components"] = []
    if defect == "blocking_unknown":
        assessment["unresolved_components"][0]["disposition"] = "blocking"
    if defect == "pretend_full_stage":
        assessment["full_stage_actual_measured"] = True
    if defect == "pretend_measured_component":
        assessment["component_coverage"]["parent_freeze_residency"] = {"basis": "observation", "evidence_record": observation}
    assessment_record = store.wrap("resource_assessment", assessment)
    environment_record = store.put(rt.RELEASE_ROOT + "/environment.json", {"schema_version": "1.0", "kind": "sequential_environment_validation", "created_at_utc": "2026-11-02T00:00:00Z", "status": "valid", "error_count": 0, "remote_target": rt.TARGET, "remote_root": rt.REMOTE_ROOT, "python_executable": executable, "python_version": "3.12", "scheduler_cluster": "test_cluster", "scheduler_account": "test_account", "scheduler_qos": "test_qos", "package_records": [proof], "evidence_records": [proof]})
    d1 = {"schema_version": rt.SCHEMA, "kind": "sequential_guarded_deployment", "created_at_utc": "2026-11-02T00:00:00Z", "status": "completed", "error_count": 0, "remote_target": rt.TARGET, "remote_root": rt.REMOTE_ROOT, "code_records": code, "config_record": config_record, "environment_record": environment_record, "unchanged_queue_guard_passed": defect != "guard_bypass", "preview_records": [proof], "remote_verification_records": [proof]}
    if defect == "d1_future_release":
        d1["preview_records"] = [store.put(rt.RELEASE_ROOT + "/RELEASE.json", {})]
    deployment_record = store.put(rt.RELEASE_ROOT + "/D1.json", d1)
    release = {"release_id": rt.RELEASE_ID, "requested_production_ready": True, "config_record": config_record, "source_identity_sha256": artifacts.json_sha256(identity), "scientific_execution_core_sha256": core_sha, "code_records_sha256": artifacts.json_sha256(code), "round_contract": rounds, "resource_plan_record": resource_record, "resource_assessment_record": assessment_record, "scientific_revision_record": revision_record, "transferability_record": transfer_record, "environment_record": environment_record, "deployment_receipt_record": deployment_record}
    release_record = store.wrap("RELEASE", release)
    manifest_record = store.put(rt.MANIFEST_PATH, {"schema_version": rt.SCHEMA, "study": "sequential_vaccination_transition", "version": "v1", "config_record": config_record, "source_identity": identity, "scientific_execution_core": core, "code_records": code, "round_contract": rounds, "release_record": release_record, "resource_assessment_record": assessment_record})
    if defect == "m1_future_claim":
        store.put(rt.LOG + "/submission_claim.json", {"kind": "future"})
    package = [{"path": path, "sha256": hashlib.sha256(raw).hexdigest(), "bytes": len(raw)} for path, raw in store.files.items()]
    if defect == "m1_missing_manifest":
        package.remove(manifest_record)
    metadata_record = store.put(rt.RELEASE_ROOT + "/M1.json", {"schema_version": rt.SCHEMA, "kind": "sequential_release_metadata_transfer", "created_at_utc": "2026-11-02T00:00:00Z", "remote_target": rt.TARGET, "remote_root": rt.REMOTE_ROOT, "deployment_receipt_record": deployment_record, "package_records": package, "transfer_preview_records": [proof], "remote_verification_records": [proof], "status": "completed" if defect == "wrong_m1_status" else "valid", "error_count": 0})
    return store, manifest_record, metadata_record, identity, core


def test_complete_synthetic_proof_chain_is_read_only():
    store, manifest, metadata, identity, core = complete_proofs()
    before = deepcopy(store.files)
    value = rt.verify_release_records(manifest, metadata, store.read, identity, core)
    assert value["manifest_record"] == manifest and value["resources"] == resource_table()
    assert store.files == before


def test_storage_requires_project_plus_external_usage_at_exact_boundary():
    store, manifest, metadata, identity, core = complete_proofs("storage_project_only")
    with pytest.raises(ValueError, match="omits complete admitted publication"):
        rt.verify_release_records(manifest, metadata, store.read, identity, core)
    store, manifest, metadata, identity, core = complete_proofs("storage_exact_boundary")
    assert rt.verify_release_records(manifest, metadata, store.read, identity, core)["manifest_record"] == manifest


@pytest.mark.parametrize("defect", ["snapshot_bytes", "descendant_in_candidate", "scientific_config_change", "missing_code_delta", "wrong_seed_offset", "incomplete_resources", "missing_component", "measurement_bool_error", "guard_bypass", "d1_future_release", "m1_future_claim", "m1_missing_manifest", "wrong_m1_status", "mixed_inventory", "relabel_old_measurement", "erase_unknown", "blocking_unknown", "pretend_full_stage", "pretend_measured_component", "external_usage_omitted", "external_capacity_exceeded"])
def test_self_consistently_rehashed_invalid_release_is_rejected(defect):
    store, manifest, metadata, identity, core = complete_proofs(defect)
    with pytest.raises(ValueError):
        rt.verify_release_records(manifest, metadata, store.read, identity, core)


@pytest.mark.parametrize("change", [lambda r: r.update(status="pending"), lambda r: r.update(error_count=False), lambda r: r["checks"].pop("resource_limits"), lambda r: r["checks"].update(resource_limits=False), lambda r: r["subject_record"].update(sha256="f" * 64)])
def test_candidate_requires_whole_subject_and_named_independent_checks(change):
    store = Proofs()
    body = {"scientific_revision_record": {"path": rt.RELEASE_ROOT + "/scientific_revision.json", "sha256": "b" * 64, "bytes": 1}, "transferability_record": {"path": rt.RELEASE_ROOT + "/transferability.json", "sha256": "c" * 64, "bytes": 1}, "scientific_execution_core_sha256": "a" * 64, "measurement_records": [], "stages": resource_table(), "node_hours_requested_upper_bound": 1, "cpu_hours_requested_upper_bound": 1, "cpu_hours_accepted_ceiling": 1, "output_bytes_upper_bound": 1, "file_count_upper_bound": 1, "io_pressure_assessment": "test", "capacity_limitations": []}
    body["enforcement_record"] = {"path": rt.RELEASE_ROOT + "/enforcement.json", "sha256": "d" * 64, "bytes": 1}
    record = store.wrap("resource_plan", body, error=change)
    with pytest.raises(ValueError):
        rt.reviewed_candidate(record, "resource_plan", store.read)


@pytest.mark.parametrize("path", ["../outside", "C:/outside", "/tmp/out", "a//b", "a/./b", "a/../b", "a\\b"])
def test_record_paths_cannot_be_ambiguous(path):
    with pytest.raises(ValueError):
        rt.record_shape({"path": path, "sha256": "a" * 64, "bytes": 1})


def test_rebuilt_identity_cannot_be_replaced_by_saved_manifest_flags():
    store, manifest, metadata, identity, core = complete_proofs()
    identity["row_count"] = 3635
    with pytest.raises(ValueError, match="independently rebuilt"):
        rt.verify_release_records(manifest, metadata, store.read, identity, core)


@pytest.mark.parametrize("path", [rt.REMOTE_ROOT + "/../outside/python", rt.REMOTE_ROOT + "/.conda-env/./bin/python", rt.REMOTE_ROOT + "//.conda-env/bin/python", rt.REMOTE_ROOT + "-backup/.conda-env/bin/python", "/tmp/python", rt.REMOTE_ROOT + "/.conda-env\\bin\\python", 42])
def test_interpreter_proof_requires_canonical_owned_lexical_path(path):
    store, manifest, metadata, identity, core = complete_proofs(executable=path)
    with pytest.raises(ValueError):
        rt.verify_release_records(manifest, metadata, store.read, identity, core)


def test_sparse_observations_and_unknowns_remain_truthful_after_admission():
    store, manifest, metadata, identity, core = complete_proofs()
    bundle = rt.verify_release_records(manifest, metadata, store.read, identity, core)
    assessment = bundle["resource_assessment"]
    assert assessment["full_stage_actual_measured"] is False
    assert assessment["unresolved_components"][0]["component"] == "rescue"
    assert rt.resource_ceiling(bundle, "C_compute")["workers"] == 1
    assert rt.resource_ceiling(bundle, "C_compute")["job_memory_bytes"] == 256 * 1024 ** 2


@pytest.mark.parametrize("change", [lambda d:d.update(parent_freeze_peak_bytes=2**40), lambda d:d.update(parent_residual_bytes=2**40), lambda d:d.update(worker_peak_bytes=2**40), lambda d:d.update(margin_bytes=0), lambda d:d.update(wall_seconds=1)])
def test_actual_parent_worker_ceilings_are_not_inferred_from_small_samples(change):
    request = resource_table()["C_compute"]
    from tests.experiments.test_sequential_enforcement_runtime import enforcement_value
    value = enforcement_value(resource_table(), Proofs().put)["stage_limits"]["C_compute"]
    change(value)
    with pytest.raises(ValueError):
        rt.validate_stage_ceiling(value, request)


def test_schema2_parsing_preserves_old_preparation_and_never_grants_admission(tmp_path, monkeypatch):
    config = rt.configuration
    original = config.DEFAULT_CONFIG.read_bytes()
    assert tmp_path.resolve().is_relative_to(Path.cwd().resolve())
    preparation = tmp_path / rt.BASE_CONFIG
    preparation.parent.mkdir(parents=True)
    preparation.write_bytes(original)
    monkeypatch.setattr(config, "ROOT", tmp_path)
    monkeypatch.setattr(config, "DEFAULT_CONFIG", preparation)
    old = config.load_config(preparation)
    assert old["production_ready"] is False and all(v is None for v in old["resources"].values())
    release = artifacts._decode(original)
    release.update(schema_version="2.0", production_ready=False, resources={"resource_plan_record": {"path": rt.RELEASE_ROOT + "/resource_plan.json", "sha256": "a" * 64, "bytes": 1}})
    target = tmp_path / config.RELEASE_CONFIG
    target.write_bytes(artifacts.canonical_json_bytes(release))
    assert config.load_config(target)["production_ready"] is False
    release["seed"] += 1
    target.write_bytes(artifacts.canonical_json_bytes(release))
    with pytest.raises(ValueError, match="numerical/source/grid/seed"):
        config.load_config(target)
    assert preparation.read_bytes() == original
