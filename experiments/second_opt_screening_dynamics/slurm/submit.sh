#!/usr/bin/env bash
: <<'USAGE'
Submit the complete fixed-total screening second-opt dependency graph.

Usage: bash experiments/second_opt_screening_dynamics/slurm/submit.sh [chunk-count]
The optional argument takes precedence over SECOND_OPT_SCREENING_CHUNK_COUNT;
the default is 20. One invocation submits compute, hard cell validation,
aggregation, and hard aggregate validation with scheduler-resident dependencies.
USAGE

set -euo pipefail

PROJECT_ROOT="/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics"
RESOLVED_ROOT="$(realpath -m "${PROJECT_ROOT}")"
if [[ "${RESOLVED_ROOT}" != "${PROJECT_ROOT}" ]]; then
    echo "Refusing to submit outside the authorized project root: ${RESOLVED_ROOT}" >&2
    exit 2
fi
cd "${RESOLVED_ROOT}"

CHUNK_COUNT="${1:-${SECOND_OPT_SCREENING_CHUNK_COUNT:-20}}"
if ! [[ "${CHUNK_COUNT}" =~ ^[1-9][0-9]*$ ]] || (( CHUNK_COUNT > 20 )); then
    echo "chunk-count must be an integer from 1 through 20" >&2
    exit 2
fi
MAX_ACTIVE="${CHUNK_COUNT}"
AUTOMATIC_FOLLOWUP_AND_LOCAL_SYNC="${SECOND_OPT_SCREENING_AUTOMATIC_FOLLOWUP_AND_LOCAL_SYNC:-true}"
if [[ "${AUTOMATIC_FOLLOWUP_AND_LOCAL_SYNC}" != "true" && "${AUTOMATIC_FOLLOWUP_AND_LOCAL_SYNC}" != "false" ]]; then
    echo "SECOND_OPT_SCREENING_AUTOMATIC_FOLLOWUP_AND_LOCAL_SYNC must be true or false" >&2
    exit 2
fi

PARTITION="${SECOND_OPT_SCREENING_PARTITION:-v6_384}"
if ! [[ "${PARTITION}" =~ ^[A-Za-z0-9_.-]+$ ]]; then
    echo "partition contains invalid characters" >&2
    exit 2
fi
if ! command -v sbatch >/dev/null || ! command -v sinfo >/dev/null; then
    echo "sbatch and sinfo must be available" >&2
    exit 2
fi
if ! sinfo -h -p "${PARTITION}" -o "%a" | grep -qx "up"; then
    echo "partition ${PARTITION} is not currently active" >&2
    exit 2
fi

RUN_VERSION="${SECOND_OPT_SCREENING_RUN_VERSION:-v5}"
case "${RUN_VERSION}" in
    v5|v6|v7) ;;
    *)
        echo "SECOND_OPT_SCREENING_RUN_VERSION must be one of v5, v6, or v7; earlier screening versions have been archived" >&2
        exit 2
        ;;
esac
CONFIG_VALUE="${SECOND_OPT_SCREENING_CONFIG:-config/experiments/second_opt_screening_dynamics_${RUN_VERSION}.json}"
if [[ "${CONFIG_VALUE}" = /* ]]; then
    CONFIG_PATH="$(realpath -m "${CONFIG_VALUE}")"
else
    CONFIG_PATH="$(realpath -m "${RESOLVED_ROOT}/${CONFIG_VALUE}")"
fi
COMPUTE_SCRIPT="$(realpath -m "${RESOLVED_ROOT}/experiments/second_opt_screening_dynamics/slurm/compute.sbatch")"
POSTPROCESS_SCRIPT="$(realpath -m "${RESOLVED_ROOT}/experiments/second_opt_screening_dynamics/slurm/postprocess.sbatch")"
OUTPUT_ROOT="$(realpath -m "${RESOLVED_ROOT}/outputs/second_opt_screening_dynamics/${RUN_VERSION}")"
SHARD_ROOT="$(realpath -m "${OUTPUT_ROOT}/second_opt/shards")"
VERSION_LOG_ROOT="$(realpath -m "${RESOLVED_ROOT}/logs/second_opt_screening_dynamics/${RUN_VERSION}")"
LOG_ROOT="$(realpath -m "${VERSION_LOG_ROOT}/slurm")"
RECEIPT_ROOT="$(realpath -m "${VERSION_LOG_ROOT}/submissions")"
CACHE_ROOT="$(realpath -m "${RESOLVED_ROOT}/.cache/second_opt_screening_dynamics/${RUN_VERSION}")"
RUNTIME_CONFIG_ROOT="$(realpath -m "${RESOLVED_ROOT}/.config/second_opt_screening_dynamics/${RUN_VERSION}")"
DATA_ROOT="$(realpath -m "${RESOLVED_ROOT}/.local/share/second_opt_screening_dynamics/${RUN_VERSION}")"
TMP_ROOT="$(realpath -m "${RESOLVED_ROOT}/.tmp/second_opt_screening_dynamics/${RUN_VERSION}")"
for path in "${CONFIG_PATH}" "${COMPUTE_SCRIPT}" "${POSTPROCESS_SCRIPT}" "${OUTPUT_ROOT}" "${SHARD_ROOT}" "${VERSION_LOG_ROOT}" "${LOG_ROOT}" "${RECEIPT_ROOT}" "${CACHE_ROOT}" "${RUNTIME_CONFIG_ROOT}" "${DATA_ROOT}" "${TMP_ROOT}"; do
    if [[ "${path}" != "${RESOLVED_ROOT}"/* ]]; then
        echo "Refusing path outside authorized project root: ${path}" >&2
        exit 2
    fi
done
if [[ ! -f "${CONFIG_PATH}" || ! -f "${COMPUTE_SCRIPT}" || ! -f "${POSTPROCESS_SCRIPT}" ]]; then
    echo "Configuration or SLURM launcher is missing" >&2
    exit 2
fi

PYTHON="${RESOLVED_ROOT}/.conda-env/bin/python"
if [[ ! -x "${PYTHON}" ]]; then
    echo "Project-local Python is unavailable: ${PYTHON}" >&2
    exit 2
fi
mkdir -p "${LOG_ROOT}" "${RECEIPT_ROOT}"

CONFIG_SHA256="$(PYTHONDONTWRITEBYTECODE=1 "${PYTHON}" -c 'import sys; from experiments.first_opt_dynamics.io import sha256_file; print(sha256_file(sys.argv[1]))' "${CONFIG_PATH}")"
CODE_SHA256="$(PYTHONDONTWRITEBYTECODE=1 "${PYTHON}" -c 'import sys; from experiments.second_opt_screening_dynamics.configuration import code_sha256; print(code_sha256(sys.argv[1]))' "${CONFIG_PATH}")"
INPUT_MANIFEST_SHA256="$(PYTHONDONTWRITEBYTECODE=1 "${PYTHON}" -c 'import hashlib, sys; from experiments.second_opt_screening_dynamics.configuration import load_settings; from experiments.first_opt_dynamics.io import sha256_file; s=load_settings(sys.argv[1]); records=[f"{name}  {sha256_file(path)}  {path.relative_to(s.config_path.parents[2]).as_posix()}\n" for name, path in sorted(s.input_paths.items())]; print(hashlib.sha256("".join(records).encode()).hexdigest())' "${CONFIG_PATH}")"
RUNTIME_VERSIONS_JSON="$(PYTHONDONTWRITEBYTECODE=1 "${PYTHON}" -c 'import json; from experiments.second_opt_screening_dynamics.configuration import runtime_versions; print(json.dumps(runtime_versions(), sort_keys=True, separators=(",", ":")))')"
if ! [[ "${CONFIG_SHA256}" =~ ^[0-9a-f]{64}$ && "${CODE_SHA256}" =~ ^[0-9a-f]{64}$ && "${INPUT_MANIFEST_SHA256}" =~ ^[0-9a-f]{64}$ ]]; then
    echo "Unable to establish code, configuration, and input provenance" >&2
    exit 2
fi
DECLARED_VERSION="$(PYTHONDONTWRITEBYTECODE=1 "${PYTHON}" -c 'import sys; from experiments.second_opt_screening_dynamics.configuration import load_settings; print(load_settings(sys.argv[1]).version)' "${CONFIG_PATH}")"
if [[ "${DECLARED_VERSION}" != "${RUN_VERSION}" ]]; then
    echo "Configuration version ${DECLARED_VERSION} does not match ${RUN_VERSION}" >&2
    exit 2
fi

SUBMITTED_AT="$(date -u +%Y-%m-%dT%H:%M:%SZ)"
STAMP="$(date -u +%Y%m%dT%H%M%SZ)"
RECEIPT_PATH="$(realpath -m "${RECEIPT_ROOT}/submission_${STAMP}_${BASHPID}.json")"
RECEIPT_TMP="$(realpath -m "${RECEIPT_PATH}.tmp")"
for path in "${RECEIPT_PATH}" "${RECEIPT_TMP}"; do
    if [[ "${path}" != "${RESOLVED_ROOT}"/* ]]; then
        echo "Refusing submission record outside authorized project root: ${path}" >&2
        exit 2
    fi
done
REQUESTED_NODE_HOURS_UPPER_BOUND=$((CHUNK_COUNT * 4 + 4 + 1 + 1))
REQUESTED_CPU_HOURS_UPPER_BOUND=$((CHUNK_COUNT * 4 * 96 + 4 * 96 + 1 * 8 + 1 * 8))
TOTAL_CELLS=30603
SHARD_SIZE=64
EXPECTED_SHARD_FILES=0
for ((chunk_index = 0; chunk_index < CHUNK_COUNT; chunk_index++)); do
    chunk_cells=$(((TOTAL_CELLS - 1 - chunk_index) / CHUNK_COUNT + 1))
    EXPECTED_SHARD_FILES=$((EXPECTED_SHARD_FILES + (chunk_cells + SHARD_SIZE - 1) / SHARD_SIZE))
done
EXPECTED_OUTPUT_FILES=$((EXPECTED_SHARD_FILES + 5))
cat >"${RECEIPT_TMP}" <<EOF
{
  "schema_version": "1.0",
  "status": "submitting",
  "submitted_at_utc": "${SUBMITTED_AT}",
  "study": "second_opt_screening_dynamics",
  "version": "${RUN_VERSION}",
  "remote_project_root": "${RESOLVED_ROOT}",
  "partition": "${PARTITION}",
  "chunk_count": ${CHUNK_COUNT},
  "maximum_active_compute_elements": ${MAX_ACTIVE},
  "config": "${CONFIG_PATH}",
  "config_sha256": "${CONFIG_SHA256}",
  "code_sha256": "${CODE_SHA256}",
  "input_manifest_sha256": "${INPUT_MANIFEST_SHA256}",
  "runtime_versions": ${RUNTIME_VERSIONS_JSON},
  "output_root": "${OUTPUT_ROOT}",
  "shard_root": "${SHARD_ROOT}",
  "log_root": "${VERSION_LOG_ROOT}",
  "slurm_log_root": "${LOG_ROOT}",
  "planned_jobs": ["compute", "cell_validation", "aggregate", "aggregate_validation"],
  "dependency_graph": "compute -> cell_validation -> aggregate -> aggregate_validation",
  "expected_outputs": {"summary_rows": 30603, "age_distribution_rows": 489648, "shard_files_clean_run": ${EXPECTED_SHARD_FILES}, "output_files_clean_run": ${EXPECTED_OUTPUT_FILES}, "output_size_upper_bound_bytes": 1073741824, "validation": "outputs/second_opt_screening_dynamics/${RUN_VERSION}/validation.json"},
  "acceptance_gate": "all jobs COMPLETED 0:0 and aggregate validation has zero hard errors",
  "critical_path_wall_time_upper_bound_hours": 10,
  "requested_node_hours_upper_bound": ${REQUESTED_NODE_HOURS_UPPER_BOUND},
  "requested_cpu_hours_upper_bound": ${REQUESTED_CPU_HOURS_UPPER_BOUND},
  "estimate_basis": "upper bound from requested SLURM wall times",
  "automatic_followup_and_local_sync_requested": ${AUTOMATIC_FOLLOWUP_AND_LOCAL_SYNC}
}
EOF
mv "${RECEIPT_TMP}" "${RECEIPT_PATH}"

submit_id() {
    local raw identifier
    raw="$(sbatch --parsable "$@")"
    identifier="${raw%%;*}"
    if ! [[ "${identifier}" =~ ^[0-9]+$ ]]; then
        echo "sbatch returned an invalid parsable job id: ${raw}" >&2
        return 2
    fi
    printf '%s' "${identifier}"
}

COMMON_EXPORT="ALL,SECOND_OPT_SCREENING_RUN_VERSION=${RUN_VERSION},SECOND_OPT_SCREENING_CONFIG=${CONFIG_PATH}"
COMPUTE_ID="$(submit_id \
    --job-name="soscr-${RUN_VERSION}-compute" \
    --partition="${PARTITION}" \
    --nodes=1 --ntasks=1 --cpus-per-task=96 --mem=375G --exclusive --time=04:00:00 \
    --chdir="${RESOLVED_ROOT}" \
    --array="0-$((CHUNK_COUNT - 1))%${MAX_ACTIVE}" \
    --output="${LOG_ROOT}/compute_%A_%a.out" \
    --error="${LOG_ROOT}/compute_%A_%a.err" \
    --export="${COMMON_EXPORT},SECOND_OPT_SCREENING_STAGE=second_opt,SECOND_OPT_SCREENING_CHUNK_COUNT=${CHUNK_COUNT},SECOND_OPT_SCREENING_BLOCK_SIZE=1" \
    "${COMPUTE_SCRIPT}")"

CELL_VALIDATION_ID="$(submit_id \
    --job-name="soscr-${RUN_VERSION}-cellval" \
    --partition="${PARTITION}" \
    --nodes=1 --ntasks=1 --cpus-per-task=96 --mem=375G --exclusive --time=04:00:00 \
    --chdir="${RESOLVED_ROOT}" \
    --dependency="afterok:${COMPUTE_ID}" --kill-on-invalid-dep=yes \
    --output="${LOG_ROOT}/cells_validation_%j.out" \
    --error="${LOG_ROOT}/cells_validation_%j.err" \
    --export="${COMMON_EXPORT},SECOND_OPT_SCREENING_STAGE=cells-validation" \
    "${POSTPROCESS_SCRIPT}")"

AGGREGATE_ID="$(submit_id \
    --job-name="soscr-${RUN_VERSION}-aggregate" \
    --partition="${PARTITION}" \
    --nodes=1 --ntasks=1 --cpus-per-task=8 --mem=64G --time=01:00:00 \
    --chdir="${RESOLVED_ROOT}" \
    --dependency="afterok:${CELL_VALIDATION_ID}" --kill-on-invalid-dep=yes \
    --output="${LOG_ROOT}/aggregate_%j.out" \
    --error="${LOG_ROOT}/aggregate_%j.err" \
    --export="${COMMON_EXPORT},SECOND_OPT_SCREENING_STAGE=aggregate" \
    "${POSTPROCESS_SCRIPT}")"

AGGREGATE_VALIDATION_ID="$(submit_id \
    --job-name="soscr-${RUN_VERSION}-aggval" \
    --partition="${PARTITION}" \
    --nodes=1 --ntasks=1 --cpus-per-task=8 --mem=64G --time=01:00:00 \
    --chdir="${RESOLVED_ROOT}" \
    --dependency="afterok:${AGGREGATE_ID}" --kill-on-invalid-dep=yes \
    --output="${LOG_ROOT}/aggregate_validation_%j.out" \
    --error="${LOG_ROOT}/aggregate_validation_%j.err" \
    --export="${COMMON_EXPORT},SECOND_OPT_SCREENING_STAGE=aggregate-validation" \
    "${POSTPROCESS_SCRIPT}")"

cat >"${RECEIPT_TMP}" <<EOF
{
  "schema_version": "1.0",
  "status": "submitted",
  "submitted_at_utc": "${SUBMITTED_AT}",
  "study": "second_opt_screening_dynamics",
  "version": "${RUN_VERSION}",
  "remote_project_root": "${RESOLVED_ROOT}",
  "partition": "${PARTITION}",
  "chunk_count": ${CHUNK_COUNT},
  "maximum_active_compute_elements": ${MAX_ACTIVE},
  "config": "${CONFIG_PATH}",
  "config_sha256": "${CONFIG_SHA256}",
  "code_sha256": "${CODE_SHA256}",
  "input_manifest_sha256": "${INPUT_MANIFEST_SHA256}",
  "runtime_versions": ${RUNTIME_VERSIONS_JSON},
  "output_root": "${OUTPUT_ROOT}",
  "shard_root": "${SHARD_ROOT}",
  "log_root": "${VERSION_LOG_ROOT}",
  "slurm_log_root": "${LOG_ROOT}",
  "launchers": {"compute": "${COMPUTE_SCRIPT}", "postprocess": "${POSTPROCESS_SCRIPT}"},
  "jobs": {
    "compute": {"id": "${COMPUTE_ID}", "job_name": "soscr-${RUN_VERSION}-compute", "array": "0-$((CHUNK_COUNT - 1))%${MAX_ACTIVE}", "resources": "1 node, 96 CPUs, 375G, exclusive", "wall_limit": "04:00:00"},
    "cell_validation": {"id": "${CELL_VALIDATION_ID}", "job_name": "soscr-${RUN_VERSION}-cellval", "resources": "1 node, 96 CPUs, 375G, exclusive", "wall_limit": "04:00:00"},
    "aggregate": {"id": "${AGGREGATE_ID}", "job_name": "soscr-${RUN_VERSION}-aggregate", "resources": "1 node, 8 CPUs, 64G", "wall_limit": "01:00:00"},
    "aggregate_validation": {"id": "${AGGREGATE_VALIDATION_ID}", "job_name": "soscr-${RUN_VERSION}-aggval", "resources": "1 node, 8 CPUs, 64G", "wall_limit": "01:00:00"}
  },
  "dependency_edges": ["${COMPUTE_ID}->${CELL_VALIDATION_ID}:afterok", "${CELL_VALIDATION_ID}->${AGGREGATE_ID}:afterok", "${AGGREGATE_ID}->${AGGREGATE_VALIDATION_ID}:afterok"],
  "expected_outputs": {"summary_rows": 30603, "age_distribution_rows": 489648, "shard_files_clean_run": ${EXPECTED_SHARD_FILES}, "output_files_clean_run": ${EXPECTED_OUTPUT_FILES}, "output_size_upper_bound_bytes": 1073741824, "validation": "outputs/second_opt_screening_dynamics/${RUN_VERSION}/validation.json"},
  "acceptance_gate": "all jobs COMPLETED 0:0 and aggregate validation has zero hard errors",
  "critical_path_wall_time_upper_bound_hours": 10,
  "requested_node_hours_upper_bound": ${REQUESTED_NODE_HOURS_UPPER_BOUND},
  "requested_cpu_hours_upper_bound": ${REQUESTED_CPU_HOURS_UPPER_BOUND},
  "estimate_basis": "upper bound from requested SLURM wall times",
  "automatic_followup_and_local_sync_requested": ${AUTOMATIC_FOLLOWUP_AND_LOCAL_SYNC}
}
EOF
mv "${RECEIPT_TMP}" "${RECEIPT_PATH}"

printf 'compute=%s cell_validation=%s aggregate=%s aggregate_validation=%s receipt=%s\n' \
    "${COMPUTE_ID}" "${CELL_VALIDATION_ID}" "${AGGREGATE_ID}" "${AGGREGATE_VALIDATION_ID}" "${RECEIPT_PATH}"
