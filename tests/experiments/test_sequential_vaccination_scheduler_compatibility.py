"""Saved metadata and mocked Slurm normalization; no live scheduler or science."""
import pytest

from experiments.sequential_vaccination_transition import runtime as rt
from tests.experiments.test_sequential_vaccination_submission import capacity_adapter, capacity_value, resource_table


def modified_adapter(*, partition=None, config=None, node=None, extra=None):
    ops = capacity_adapter(extra=extra)
    original = ops._observe
    calls = []
    def observe(args, timeout):
        calls.append(args)
        text, record = original(args, timeout)
        if args == ["scontrol", "show", "config"] and config is not None:
            text = config
        if args[:3] == ["scontrol", "show", "partition"] and partition is not None:
            values = rt.key_values(text)
            for key, value in partition.items():
                if value is None:
                    values.pop(key, None)
                else:
                    values[key] = value
            text = " ".join(key + "=" + value for key, value in values.items())
        if args[:3] == ["scontrol", "show", "node"] and node is not None:
            text = node
        return text, record
    ops._observe = observe
    return ops, calls


def target_shape_adapter(**kwargs):
    return modified_adapter(partition={"MaxMemPerNode": None, "MaxMemPerCPU": "4096", "MaxTime": "UNLIMITED", **kwargs.pop("partition", {})}, node="NodeName=n1 CPUTot=96 ThreadsPerCore=1 RealMemory=384000", **kwargs)


def memory_resources(cpus, accepted_max=None, accepted_min=None):
    resources = resource_table()
    for request in resources.values():
        request.update(workers=8, requested_cpus_per_task=cpus, accepted_cpus_min=accepted_min or cpus, accepted_cpus_max=accepted_max or cpus, memory_mib=96 * 1024)
    return resources


def test_queries_use_supported_exact_names_and_keep_supported_aliases():
    ops, calls = modified_adapter()
    ops.inspect_capacity()
    formats = [a[-1].split("=", 1)[1].split(",") for a in calls if a[0] == "sacctmgr"]
    assoc, qos = formats
    assert {"MaxTRESPerJob", "MaxTRESMinsPerJob"} <= set(assoc)
    assert {"MaxTRESPerJob", "MaxTRESMinsPerJob", "MinTRESPerJob", "MaxTRESPerNode", "MaxTRESPU", "MaxTRESPA"} <= set(qos)
    assert not {"MaxTRESPJ", "MaxTRESMinsPJ", "MinTRES"} & (set(assoc) | set(qos))


def test_saved_successful_query_is_metadata_evidence_not_complete_admission():
    # Exact minimal literals from quota_fields_20261102T0422/snapshot.json,
    # SHA256 d0119e5b0888a1ea8b36c1cfe8e24004bab481067cc0cc827121408435454159.
    # The ignored historical file is not required by a clean-clone test run.
    association_format = "format=Cluster,Account,User,Partition,QOS,MaxSubmitJobs,MaxJobs,GrpSubmitJobs,GrpJobs,GrpTRES,ParentName,MaxTRESPerJob,MaxWall,MaxTRESMinsPerJob,GrpTRESMins,GrpTRESRunMins"
    association_stdout = "bscc-t6|bscc-t6|t6s009077||normal|50||||cpu=1920||||||\n"
    qos_format = "format=Name,MaxSubmitJobsPU,MaxSubmitJobsPA,MaxJobsPU,MaxJobsPA,MaxTRESPU,MaxTRESPA,GrpTRES,GrpJobs,GrpSubmitJobs,MaxWall,MaxTRESPerJob,Flags,MinTRESPerJob,MaxTRESMinsPerJob,GrpTRESMins,GrpTRESRunMins"
    qos_stdout = "normal||||||||||||||||\n"
    visibility_status = "unavailable_or_timeout"
    data = rt.pipe_rows(association_stdout, association_format.split("=", 1)[1].split(","))
    assert data[0]["MaxSubmitJobs"] == "50" and data[0]["GrpTRES"] == "cpu=1920"
    assert data[0]["MaxTRESPerJob"] == data[0]["MaxTRESMinsPerJob"] == ""
    qos = rt.pipe_rows(qos_stdout, qos_format.split("=", 1)[1].split(","))
    assert qos[0]["Name"] == "normal"
    assert "MaxTRESPerNode" not in qos[0]
    # This previously unqueried cap is not silently filled with zero/unlimited.
    assert visibility_status != "observed"


@pytest.mark.parametrize("wall,qos,expected", [("UNLIMITED", "", None), ("UNLIMITED", "UNLIMITED", None), ("UNLIMITED", "00:03:00", 180), ("00:04:00", "", 240), ("00:04:00", "00:03:00", 180), ("00:04:00", "UNLIMITED", 240)])
def test_effective_wall_preserves_unlimited_or_tightest_finite_value(wall, qos, expected):
    ops, _ = modified_adapter(partition={"MaxTime": wall}, extra=lambda a, q: q.update(MaxWall=qos))
    capacity = ops.inspect_capacity()
    part = capacity["partitions"]["test_partition"]
    assert part["max_time_seconds"] == expected
    assert part["max_time_state"] == ("finite" if expected is not None else "unlimited")
    rt.validate_capacity(capacity, resource_table())
    if expected is not None:
        resources = resource_table()
        resources["preflight"]["wall_seconds"] = expected + 60
        with pytest.raises(ValueError, match="wall time"):
            rt.validate_capacity(capacity, resources)


@pytest.mark.parametrize("value", [None, "", "NONE", "infinite", "UNKNOWN", "00:00:00", "00:61:00"])
def test_missing_or_unknown_partition_wall_is_not_unlimited(value):
    ops, _ = modified_adapter(partition={"MaxTime": value})
    with pytest.raises(ValueError):
        ops.inspect_capacity()


@pytest.mark.parametrize("state,seconds", [("finite", None), ("unlimited", 3600), ("unknown", None), ("finite", False), ("unset", None)])
def test_normalized_wall_state_is_exact(state, seconds):
    capacity = capacity_value()
    capacity["partitions"]["test_partition"].update(max_time_state=state, max_time_seconds=seconds)
    with pytest.raises(ValueError):
        rt.validate_capacity(capacity, resource_table())


def test_actual_job_time_parser_remains_finite():
    assert rt.capacity_wall_seconds("UNLIMITED") is None
    with pytest.raises(ValueError, match="nonfinite"):
        rt.duration_seconds("UNLIMITED")


@pytest.mark.parametrize("accepted_min,accepted_max", [(8, 24), (24, 24), (8, 32)])
def test_per_cpu_memory_cannot_use_hypothetical_accepted_rounding(accepted_min, accepted_max):
    ops, _ = target_shape_adapter()
    capacity = ops.inspect_capacity()
    part = capacity["partitions"]["test_partition"]
    assert part["memory_limit"] == {"scope": "cpu", "state": "finite", "mib": 4096}
    assert part["node_memory_mib"] == 384000
    with pytest.raises(ValueError, match="explicit CPU/node memory cap"):
        rt.validate_capacity(capacity, memory_resources(8, accepted_max, accepted_min))


def test_explicit_24_cpu_boundary_passes_only_mocked_memory_dimension():
    ops, _ = target_shape_adapter()
    capacity = ops.inspect_capacity()
    rt.validate_capacity(capacity, memory_resources(24))
    resources = memory_resources(24)
    resources["C_compute"]["memory_mib"] += 1
    with pytest.raises(ValueError, match="explicit CPU/node memory cap"):
        rt.validate_capacity(capacity, resources)


@pytest.mark.parametrize("fields", [{"MaxMemPerNode": None}, {"MaxMemPerCPU": "4096"}, {"MaxMemPerNode": ""}, {"MaxMemPerNode": "0"}, {"MaxMemPerNode": "4G"}, {"MaxMemPerNode": "NONE"}])
def test_memory_scope_and_value_must_be_explicit(fields):
    ops, _ = modified_adapter(partition=fields)
    with pytest.raises(ValueError, match="memory cap"):
        ops.inspect_capacity()


@pytest.mark.parametrize("limit", [{"scope": "cpu", "state": "finite", "mib": None}, {"scope": "node", "state": "unlimited", "mib": 4096}, {"scope": "cpu", "state": "unknown", "mib": None}, {"scope": "job", "state": "finite", "mib": 4096}])
def test_normalized_memory_scope_and_state_are_not_fabricated(limit):
    capacity = capacity_value()
    capacity["partitions"]["test_partition"]["memory_limit"] = limit
    with pytest.raises(ValueError):
        rt.validate_capacity(capacity, resource_table())


def test_unlimited_cpu_memory_does_not_remove_physical_node_cap():
    ops, _ = target_shape_adapter(partition={"MaxMemPerCPU": "UNLIMITED"})
    capacity = ops.inspect_capacity()
    resources = memory_resources(24)
    resources["C_compute"]["memory_mib"] = 384001
    with pytest.raises(ValueError, match="resource headroom"):
        rt.validate_capacity(capacity, resources)


def test_finite_qos_memory_cap_remains_in_addition_to_per_cpu_cap():
    ops, _ = target_shape_adapter(extra=lambda a, q: q.update(MaxTRESPerJob="mem=65536"))
    capacity = ops.inspect_capacity()
    assert capacity["partitions"]["test_partition"]["node_memory_mib"] == 65536
    with pytest.raises(ValueError, match="resource headroom"):
        rt.validate_capacity(capacity, memory_resources(24))


@pytest.mark.parametrize("value", ["mem=4096,mem=999999", "cpu=4,garbage", "cpu=4,", "mem=1G", "cpu=0", "node=1=2", "=4"])
def test_qos_per_job_tres_is_not_silently_loosened(value):
    ops, _ = modified_adapter(extra=lambda a, q: q.update(MaxTRESPerJob=value))
    with pytest.raises(ValueError):
        ops.inspect_capacity()


@pytest.mark.parametrize("field", ["MinTRESPerJob", "MaxTRESMinsPerJob", "MaxTRESPerNode"])
def test_other_canonical_qos_constraints_remain_fail_closed(field):
    ops, _ = modified_adapter(extra=lambda a, q: q.update({field: "cpu=1"}))
    with pytest.raises(ValueError, match="supported normalization"):
        ops.inspect_capacity()


def test_wrong_single_qos_row_cannot_be_used():
    ops, _ = modified_adapter(extra=lambda a, q: q.update(Name="another_qos"))
    with pytest.raises(ValueError, match="QOS limits unresolved"):
        ops.inspect_capacity()


@pytest.mark.parametrize("tail", ["", "PrivateData = jobs\n", "PrivateData = users,accounts\n", "PrivateData = \n", "PrivateData = UNKNOWN\n", "PrivateData = none\nPrivateData = none\n"])
def test_missing_or_restricted_visibility_is_not_resolved(tail):
    ops, _ = modified_adapter(config="ClusterName = test_cluster\n" + tail)
    with pytest.raises(ValueError, match="visibility"):
        ops.inspect_capacity()


@pytest.mark.parametrize("fields,match", [({"AllowGroups": None}, "group membership"), ({"AllowGroups": "1003"}, "group membership"), ({"AllowGroups": "v6_384"}, "group membership"), ({"QoS": None}, "partition QOS"), ({"QoS": "normal"}, "partition QOS")])
def test_group_or_partition_qos_needs_separate_evidence(fields, match):
    ops, _ = modified_adapter(partition=fields)
    with pytest.raises(ValueError, match=match):
        ops.inspect_capacity()


def test_missing_ancestor_and_missing_finite_caps_still_stop():
    ops, _ = modified_adapter(extra=lambda a, q: a.pop())
    with pytest.raises(ValueError, match="ancestry"):
        ops.inspect_capacity()
    def no_caps(associations, qos):
        for row in associations:
            for key in ("MaxJobs", "GrpJobs", "GrpTRES"):
                row.pop(key, None)
        for key in ("MaxJobsPU", "MaxJobsPA", "MaxTRESPU"):
            qos.pop(key, None)
    ops, _ = modified_adapter(extra=no_caps)
    with pytest.raises(ValueError, match="finite effective"):
        ops.inspect_capacity()


def test_existing_50_limit_never_changes_complete_48_slot_admission():
    capacity = capacity_value()
    capacity["quota_scopes"][0].update(max_submit=50, current_submitted=2)
    rt.validate_capacity(capacity, resource_table())
    capacity["quota_scopes"][0]["current_submitted"] = 3
    with pytest.raises(ValueError, match="48-task"):
        rt.validate_capacity(capacity, resource_table())
