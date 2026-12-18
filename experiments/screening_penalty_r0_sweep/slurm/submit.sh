#!/usr/bin/env bash
: <<'USAGE'
Submit the complete terminal-only v6 screening-penalty R0-sweep DAG.

Usage: bash experiments/screening_penalty_r0_sweep/slurm/submit.sh [chunk-count]
The optional count takes precedence over SCREENING_PENALTY_SWEEP_CHUNK_COUNT.
The production default is 34 and the accepted range is 1 through 47.
USAGE

set -euo pipefail

PROJECT_ROOT="/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics"
RESOLVED_ROOT="$(realpath -m "${PROJECT_ROOT}")"
if [[ "${RESOLVED_ROOT}" != "${PROJECT_ROOT}" ]]; then
    echo "Refusing to submit outside the authorized project root: ${RESOLVED_ROOT}" >&2
    exit 2
fi
cd "${RESOLVED_ROOT}"

inside_root() {
    local resolved
    resolved="$(realpath -m "$1")"
    [[ "${resolved}" == "${RESOLVED_ROOT}" || "${resolved}" == "${RESOLVED_ROOT}/"* ]]
}

CHUNK_COUNT="${1:-${SCREENING_PENALTY_SWEEP_CHUNK_COUNT:-34}}"
if ! [[ "${CHUNK_COUNT}" =~ ^[1-9][0-9]*$ ]] || (( CHUNK_COUNT > 47 )); then
    echo "chunk-count must be an integer from 1 through 47" >&2
    exit 2
fi
AUTOMATIC_FOLLOWUP_AND_LOCAL_SYNC="${SCREENING_PENALTY_SWEEP_AUTOMATIC_FOLLOWUP_AND_LOCAL_SYNC:-true}"
if [[ "${AUTOMATIC_FOLLOWUP_AND_LOCAL_SYNC}" != "true" && "${AUTOMATIC_FOLLOWUP_AND_LOCAL_SYNC}" != "false" ]]; then
    echo "SCREENING_PENALTY_SWEEP_AUTOMATIC_FOLLOWUP_AND_LOCAL_SYNC must be true or false" >&2
    exit 2
fi

PARTITION="${SCREENING_PENALTY_SWEEP_PARTITION:-v6_384}"
if ! [[ "${PARTITION}" =~ ^[A-Za-z0-9_.-]+$ ]]; then
    echo "partition contains invalid characters" >&2
    exit 2
fi
for command in sbatch squeue sinfo sacctmgr; do
    if ! command -v "${command}" >/dev/null; then
        echo "required scheduler command is unavailable: ${command}" >&2
        exit 2
    fi
done

PARTITION_SNAPSHOT="$(sinfo -h -p "${PARTITION}" -o '%a|%c|%m|%D')"
if ! printf '%s\n' "${PARTITION_SNAPSHOT}" | awk -F'|' '$1 == "up" && ($2 + 0) >= 96 && ($3 + 0) >= 384000 {ok=1} END {exit !ok}'; then
    echo "partition ${PARTITION} is not active with a 96-CPU, 375G-capable node shape" >&2
    exit 2
fi
NODE_CPUS="$(printf '%s\n' "${PARTITION_SNAPSHOT}" | awk -F'|' '$1 == "up" && ($2 + 0) >= 96 && ($3 + 0) >= 384000 {value=$2; sub(/[^0-9].*$/, "", value); print value; exit}')"
NODE_MEMORY_MIB="$(printf '%s\n' "${PARTITION_SNAPSHOT}" | awk -F'|' '$1 == "up" && ($2 + 0) >= 96 && ($3 + 0) >= 384000 {value=$3; sub(/[^0-9].*$/, "", value); print value; exit}')"

REMOTE_USER="$(id -un)"
if ! [[ "${REMOTE_USER}" =~ ^[A-Za-z0-9_.-]+$ ]]; then
    echo "unable to identify a safe scheduler user name" >&2
    exit 2
fi
ASSOC_SNAPSHOT="$(sacctmgr -nP show assoc where user="${REMOTE_USER}" format=Cluster,Account,User,Partition,GrpCPUs,MaxSubmitJobs)"
ASSOC_ACCOUNT="$(printf '%s\n' "${ASSOC_SNAPSHOT}" | awk -F'|' -v part="${PARTITION}" '$4 == part && $2 != "" {print $2; found=1; exit} $4 == "" && $2 != "" && fallback == "" {fallback=$2} END {if (!found && fallback != "") print fallback}')"
GRP_CPU_LIMIT="$(printf '%s\n' "${ASSOC_SNAPSHOT}" | awk -F'|' -v part="${PARTITION}" '$4 == part && $5 ~ /^[0-9]+$/ {print $5; found=1; exit} $4 == "" && $5 ~ /^[0-9]+$/ && fallback == "" {fallback=$5} END {if (!found && fallback != "") print fallback}')"
MAX_SUBMIT_LIMIT="$(printf '%s\n' "${ASSOC_SNAPSHOT}" | awk -F'|' -v part="${PARTITION}" '$4 == part && $6 ~ /^[0-9]+$/ {print $6; found=1; exit} $4 == "" && $6 ~ /^[0-9]+$/ && fallback == "" {fallback=$6} END {if (!found && fallback != "") print fallback}')"
if ! [[ "${ASSOC_ACCOUNT}" =~ ^[A-Za-z0-9_.-]+$ && "${GRP_CPU_LIMIT}" =~ ^[1-9][0-9]*$ && "${MAX_SUBMIT_LIMIT}" =~ ^[1-9][0-9]*$ ]]; then
    echo "unable to resolve current scheduler Account, GrpCPU, and MaxSubmit limits" >&2
    exit 2
fi
if (( GRP_CPU_LIMIT < 96 )); then
    echo "current GrpCPU=${GRP_CPU_LIMIT} cannot admit the 96-CPU hard-validation stage" >&2
    exit 2
fi

CURRENT_SUBMITTED="$(squeue -h -r -u "${REMOTE_USER}" -o '%i' | awk 'END {print NR + 0}')"
CURRENT_ACCOUNT_CPUS="$(squeue -h -r -A "${ASSOC_ACCOUNT}" -t RUNNING -o '%C' | awk '{sum += $1} END {print sum + 0}')"
REQUIRED_SUBMISSION_SLOTS=$((CHUNK_COUNT + 3))
if (( CURRENT_SUBMITTED + REQUIRED_SUBMISSION_SLOTS > MAX_SUBMIT_LIMIT )); then
    echo "submission would exceed MaxSubmit: current=${CURRENT_SUBMITTED}, requested=${REQUIRED_SUBMISSION_SLOTS}, limit=${MAX_SUBMIT_LIMIT}" >&2
    exit 2
fi
AVAILABLE_CPUS=$((GRP_CPU_LIMIT - CURRENT_ACCOUNT_CPUS))
if (( AVAILABLE_CPUS < 3 )); then
    echo "current account CPU use leaves no capacity for a three-CPU compute element" >&2
    exit 2
fi
QUOTA_MAX_ACTIVE=$((AVAILABLE_CPUS / 3))
if (( QUOTA_MAX_ACTIVE > CHUNK_COUNT )); then
    QUOTA_MAX_ACTIVE="${CHUNK_COUNT}"
fi
MAX_ACTIVE="${SCREENING_PENALTY_SWEEP_MAX_ACTIVE:-${QUOTA_MAX_ACTIVE}}"
if ! [[ "${MAX_ACTIVE}" =~ ^[1-9][0-9]*$ ]] || (( MAX_ACTIVE > QUOTA_MAX_ACTIVE || MAX_ACTIVE > CHUNK_COUNT )); then
    echo "maximum active compute elements must be 1..${QUOTA_MAX_ACTIVE} under the current GrpCPU limit" >&2
    exit 2
fi

CONFIG_VALUE="${SCREENING_PENALTY_SWEEP_CONFIG:-config/experiments/screening_penalty_r0_sweep_v6.json}"
if [[ "${CONFIG_VALUE}" = /* ]]; then
    CONFIG_PATH="$(realpath -m "${CONFIG_VALUE}")"
else
    CONFIG_PATH="$(realpath -m "${RESOLVED_ROOT}/${CONFIG_VALUE}")"
fi
COMPUTE_SCRIPT="$(realpath -m "${RESOLVED_ROOT}/experiments/screening_penalty_r0_sweep/slurm/compute.sbatch")"
POSTPROCESS_SCRIPT="$(realpath -m "${RESOLVED_ROOT}/experiments/screening_penalty_r0_sweep/slurm/postprocess.sbatch")"
OUTPUT_ROOT="$(realpath -m "${RESOLVED_ROOT}/outputs/screening_penalty_r0_sweep/v6")"
VERSION_LOG_ROOT="$(realpath -m "${RESOLVED_ROOT}/logs/screening_penalty_r0_sweep/v6")"
SLURM_LOG_ROOT="$(realpath -m "${VERSION_LOG_ROOT}/slurm")"
RECEIPT_ROOT="$(realpath -m "${VERSION_LOG_ROOT}/submissions")"
CACHE_ROOT="$(realpath -m "${RESOLVED_ROOT}/.cache/screening_penalty_r0_sweep/v6")"
RUNTIME_CONFIG_ROOT="$(realpath -m "${RESOLVED_ROOT}/.config/screening_penalty_r0_sweep/v6")"
DATA_ROOT="$(realpath -m "${RESOLVED_ROOT}/.local/share/screening_penalty_r0_sweep/v6")"
TMP_ROOT="$(realpath -m "${RESOLVED_ROOT}/.tmp/screening_penalty_r0_sweep/v6")"
for path in "${CONFIG_PATH}" "${COMPUTE_SCRIPT}" "${POSTPROCESS_SCRIPT}" "${OUTPUT_ROOT}" "${VERSION_LOG_ROOT}" "${SLURM_LOG_ROOT}" "${RECEIPT_ROOT}" "${CACHE_ROOT}" "${RUNTIME_CONFIG_ROOT}" "${DATA_ROOT}" "${TMP_ROOT}"; do
    if ! inside_root "${path}"; then
        echo "Refusing path outside the authorized project root: ${path}" >&2
        exit 2
    fi
done
if [[ ! -f "${CONFIG_PATH}" || ! -f "${COMPUTE_SCRIPT}" || ! -f "${POSTPROCESS_SCRIPT}" ]]; then
    echo "configuration or SLURM launcher is missing" >&2
    exit 2
fi

PYTHON="${RESOLVED_ROOT}/.conda-env/bin/python"
if [[ ! -x "${PYTHON}" ]]; then
    echo "Project-local Python is unavailable: ${PYTHON}" >&2
    exit 2
fi
mkdir -p "${SLURM_LOG_ROOT}" "${RECEIPT_ROOT}"

CONFIG_SHA256="$(PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1 "${PYTHON}" -c 'import sys; from experiments.screening_penalty_r0_sweep.configuration import sha256_file; print(sha256_file(sys.argv[1]))' "${CONFIG_PATH}")"
CODE_SHA256="$(PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1 "${PYTHON}" -c 'import sys; from experiments.screening_penalty_r0_sweep.configuration import code_sha256; print(code_sha256(sys.argv[1]))' "${CONFIG_PATH}")"
INPUT_MANIFEST_SHA256="$(PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1 "${PYTHON}" -c 'import hashlib,json,sys; from experiments.screening_penalty_r0_sweep.configuration import input_manifest,load_settings; value=input_manifest(load_settings(sys.argv[1])); print(hashlib.sha256(json.dumps(value,sort_keys=True,separators=(",",":")).encode()).hexdigest())' "${CONFIG_PATH}")"
RUNTIME_VERSIONS_JSON="$(PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1 "${PYTHON}" -c 'import json; from experiments.screening_penalty_r0_sweep.configuration import runtime_versions; print(json.dumps(runtime_versions(),sort_keys=True,separators=(",",":")))')"
DECLARED_STUDY_VERSION="$(PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1 "${PYTHON}" -c 'import sys; from experiments.screening_penalty_r0_sweep.configuration import load_settings; s=load_settings(sys.argv[1]); print(f"{s.name}/{s.version}")' "${CONFIG_PATH}")"
if ! [[ "${CONFIG_SHA256}" =~ ^[0-9a-f]{64}$ && "${CODE_SHA256}" =~ ^[0-9a-f]{64}$ && "${INPUT_MANIFEST_SHA256}" =~ ^[0-9a-f]{64}$ ]] || [[ "${DECLARED_STUDY_VERSION}" != "screening_penalty_r0_sweep/v6" ]]; then
    echo "unable to establish the formal v6 code, configuration, and input provenance" >&2
    exit 2
fi

SUBMITTED_AT="$(date -u +%Y-%m-%dT%H:%M:%SZ)"
STAMP="$(date -u +%Y%m%dT%H%M%SZ)"
RECEIPT_PATH="$(realpath -m "${RECEIPT_ROOT}/submission_${STAMP}_${BASHPID}.json")"
RECEIPT_TMP="$(realpath -m "${RECEIPT_PATH}.tmp")"
for path in "${RECEIPT_PATH}" "${RECEIPT_TMP}"; do
    if ! inside_root "${path}"; then
        echo "Refusing submission record outside the authorized project root: ${path}" >&2
        exit 2
    fi
done

REQUESTED_NODE_HOURS_UPPER_BOUND="$(awk -v chunks="${CHUNK_COUNT}" 'BEGIN {printf "%.1f", chunks * 3 + 3.5}')"
REQUESTED_CPU_HOURS_UPPER_BOUND="$(awk -v chunks="${CHUNK_COUNT}" 'BEGIN {printf "%.1f", chunks * 9 + 193.5}')"
MAX_SIMULTANEOUS_CPUS=$((MAX_ACTIVE * 3))
if (( MAX_SIMULTANEOUS_CPUS < 96 )); then
    MAX_SIMULTANEOUS_CPUS=96
fi

cat >"${RECEIPT_TMP}" <<EOF
{
  "schema_version": "1.0",
  "status": "submitting",
  "submitted_at_utc": "${SUBMITTED_AT}",
  "study": "screening_penalty_r0_sweep",
  "version": "v6",
  "remote_project_root": "${RESOLVED_ROOT}",
  "partition": "${PARTITION}",
  "scheduler_account": "${ASSOC_ACCOUNT}",
  "account_limits": {"grp_cpu": ${GRP_CPU_LIMIT}, "max_submit": ${MAX_SUBMIT_LIMIT}, "current_account_running_cpus": ${CURRENT_ACCOUNT_CPUS}, "current_user_submitted_jobs": ${CURRENT_SUBMITTED}},
  "partition_node_shape": {"cpus": ${NODE_CPUS}, "memory_mib": ${NODE_MEMORY_MIB}},
  "chunk_count": ${CHUNK_COUNT},
  "chunk_assignment": "r0_index modulo chunk_count",
  "maximum_active_compute_elements": ${MAX_ACTIVE},
  "config": "${CONFIG_PATH}",
  "config_sha256": "${CONFIG_SHA256}",
  "code_sha256": "${CODE_SHA256}",
  "input_manifest_sha256": "${INPUT_MANIFEST_SHA256}",
  "runtime_versions": ${RUNTIME_VERSIONS_JSON},
  "output_root": "${OUTPUT_ROOT}",
  "log_root": "${VERSION_LOG_ROOT}",
  "slurm_log_root": "${SLURM_LOG_ROOT}",
  "planned_jobs": ["compute", "cell_validation", "aggregate", "aggregate_validation"],
  "dependency_graph": "compute -> cell_validation -> aggregate -> aggregate_validation",
  "expected_outputs": {"cells": 101, "policies": 6363, "summary_rows": 6363, "penalty_comparison_rows": 25452, "age_distribution_rows": 101808, "output_files": 108, "output_size_upper_bound_bytes": 2147483648, "validation": "outputs/screening_penalty_r0_sweep/v6/validation.json"},
  "acceptance_gate": "all 34-or-configured compute elements and three serial jobs COMPLETED 0:0; cells_validation.json and validation.json have zero hard errors; synchronized local --check-only validation passes",
  "critical_path_wall_time_upper_bound_hours": 6.5,
  "typical_compute_array_wall_estimate_minutes": 66,
  "maximum_simultaneous_node_allocations_upper_bound": ${MAX_ACTIVE},
  "maximum_simultaneous_requested_cpus": ${MAX_SIMULTANEOUS_CPUS},
  "requested_node_hours_upper_bound": ${REQUESTED_NODE_HOURS_UPPER_BOUND},
  "requested_cpu_hours_upper_bound": ${REQUESTED_CPU_HOURS_UPPER_BOUND},
  "estimate_basis": "66-minute compute estimate extrapolates the measured single-R0 terminal-only case; all hour totals are upper bounds from requested SLURM limits",
  "shared_filesystem_plan": "101 resumable atomic cell JSON files plus bounded aggregate/receipt files; no full-DAG login-node scan",
  "automatic_followup_and_local_sync_requested": ${AUTOMATIC_FOLLOWUP_AND_LOCAL_SYNC},
  "post_completion_handoff": {"mode": "local wake after remote aggregate validation", "sync_launcher": "experiments/screening_penalty_r0_sweep/sync_from_server.ps1", "local_integrity_stage": "aggregate --check-only", "plot_launcher": "analysis_pipeline/script_tmp/plot_screening_penalty_r0_sweep.py", "plot_output_root": "figures/tmp", "plot_manifest": "analysis_pipeline/logs/screening_penalty_r0_sweep/render_metadata.json"}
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

COMMON_EXPORT="ALL,SCREENING_PENALTY_SWEEP_CONFIG=${CONFIG_PATH}"
COMPUTE_ID="$(submit_id \
    --job-name='sp-r0-v6-compute' \
    --partition="${PARTITION}" \
    --nodes=1 --ntasks=1 --cpus-per-task=3 --mem=16G --time=03:00:00 \
    --chdir="${RESOLVED_ROOT}" \
    --array="0-$((CHUNK_COUNT - 1))%${MAX_ACTIVE}" \
    --output="${SLURM_LOG_ROOT}/compute_%A_%a.out" \
    --error="${SLURM_LOG_ROOT}/compute_%A_%a.err" \
    --export="${COMMON_EXPORT},SCREENING_PENALTY_SWEEP_STAGE=optimize,SCREENING_PENALTY_SWEEP_CHUNK_COUNT=${CHUNK_COUNT}" \
    "${COMPUTE_SCRIPT}")"

CELL_VALIDATION_ID="$(submit_id \
    --job-name='sp-r0-v6-cellval' \
    --partition="${PARTITION}" \
    --nodes=1 --ntasks=1 --cpus-per-task=96 --mem=375G --exclusive --time=02:00:00 \
    --chdir="${RESOLVED_ROOT}" \
    --dependency="afterok:${COMPUTE_ID}" --kill-on-invalid-dep=yes \
    --output="${SLURM_LOG_ROOT}/cells_validation_%j.out" \
    --error="${SLURM_LOG_ROOT}/cells_validation_%j.err" \
    --export="${COMMON_EXPORT},SCREENING_PENALTY_SWEEP_STAGE=cells-validation" \
    "${POSTPROCESS_SCRIPT}")"

AGGREGATE_ID="$(submit_id \
    --job-name='sp-r0-v6-aggregate' \
    --partition="${PARTITION}" \
    --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=64G --time=00:30:00 \
    --chdir="${RESOLVED_ROOT}" \
    --dependency="afterok:${CELL_VALIDATION_ID}" --kill-on-invalid-dep=yes \
    --output="${SLURM_LOG_ROOT}/aggregate_%j.out" \
    --error="${SLURM_LOG_ROOT}/aggregate_%j.err" \
    --export="${COMMON_EXPORT},SCREENING_PENALTY_SWEEP_STAGE=aggregate" \
    "${POSTPROCESS_SCRIPT}")"

AGGREGATE_VALIDATION_ID="$(submit_id \
    --job-name='sp-r0-v6-aggval' \
    --partition="${PARTITION}" \
    --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=64G --time=01:00:00 \
    --chdir="${RESOLVED_ROOT}" \
    --dependency="afterok:${AGGREGATE_ID}" --kill-on-invalid-dep=yes \
    --output="${SLURM_LOG_ROOT}/aggregate_validation_%j.out" \
    --error="${SLURM_LOG_ROOT}/aggregate_validation_%j.err" \
    --export="${COMMON_EXPORT},SCREENING_PENALTY_SWEEP_STAGE=aggregate-validation" \
    "${POSTPROCESS_SCRIPT}")"

SCHEDULER_ACCEPTANCE_LINES="$(squeue -h -r --jobs "${COMPUTE_ID},${CELL_VALIDATION_ID},${AGGREGATE_ID},${AGGREGATE_VALIDATION_ID}" -o '%i|%j|%T|%r|%E|%C|%m|%l|%Z')"
SCHEDULER_ACCEPTANCE_JSON="$(printf '%s\n' "${SCHEDULER_ACCEPTANCE_LINES}" | PYTHONDONTWRITEBYTECODE=1 "${PYTHON}" -c 'import json,sys; print(json.dumps(sys.stdin.read().splitlines(),separators=(",",":")))')"
ACCEPTANCE_COMPLETE=true
for identifier in "${COMPUTE_ID}" "${CELL_VALIDATION_ID}" "${AGGREGATE_ID}" "${AGGREGATE_VALIDATION_ID}"; do
    if ! printf '%s\n' "${SCHEDULER_ACCEPTANCE_LINES}" | awk -F'|' -v identifier="${identifier}" '$1 == identifier || index($1, identifier "_") == 1 {found=1} END {exit !found}'; then
        ACCEPTANCE_COMPLETE=false
    fi
done
FINAL_STATUS="submitted"
if [[ "${ACCEPTANCE_COMPLETE}" != "true" ]]; then
    FINAL_STATUS="submitted_acceptance_incomplete"
fi

cat >"${RECEIPT_TMP}" <<EOF
{
  "schema_version": "1.0",
  "status": "${FINAL_STATUS}",
  "submitted_at_utc": "${SUBMITTED_AT}",
  "study": "screening_penalty_r0_sweep",
  "version": "v6",
  "remote_project_root": "${RESOLVED_ROOT}",
  "partition": "${PARTITION}",
  "scheduler_account": "${ASSOC_ACCOUNT}",
  "account_limits": {"grp_cpu": ${GRP_CPU_LIMIT}, "max_submit": ${MAX_SUBMIT_LIMIT}, "current_account_running_cpus": ${CURRENT_ACCOUNT_CPUS}, "current_user_submitted_jobs": ${CURRENT_SUBMITTED}},
  "partition_node_shape": {"cpus": ${NODE_CPUS}, "memory_mib": ${NODE_MEMORY_MIB}},
  "chunk_count": ${CHUNK_COUNT},
  "chunk_assignment": "r0_index modulo chunk_count",
  "maximum_active_compute_elements": ${MAX_ACTIVE},
  "config": "${CONFIG_PATH}",
  "config_sha256": "${CONFIG_SHA256}",
  "code_sha256": "${CODE_SHA256}",
  "input_manifest_sha256": "${INPUT_MANIFEST_SHA256}",
  "runtime_versions": ${RUNTIME_VERSIONS_JSON},
  "output_root": "${OUTPUT_ROOT}",
  "log_root": "${VERSION_LOG_ROOT}",
  "slurm_log_root": "${SLURM_LOG_ROOT}",
  "launchers": {"compute": "${COMPUTE_SCRIPT}", "postprocess": "${POSTPROCESS_SCRIPT}"},
  "jobs": {
    "compute": {"id": "${COMPUTE_ID}", "job_name": "sp-r0-v6-compute", "array": "0-$((CHUNK_COUNT - 1))%${MAX_ACTIVE}", "resources": "1 node, 1 task, 3 CPUs, 16G", "wall_limit": "03:00:00"},
    "cell_validation": {"id": "${CELL_VALIDATION_ID}", "job_name": "sp-r0-v6-cellval", "resources": "1 node, 1 task, 96 CPUs, 375G, exclusive", "wall_limit": "02:00:00"},
    "aggregate": {"id": "${AGGREGATE_ID}", "job_name": "sp-r0-v6-aggregate", "resources": "1 node, 1 task, 1 CPU, 64G", "wall_limit": "00:30:00"},
    "aggregate_validation": {"id": "${AGGREGATE_VALIDATION_ID}", "job_name": "sp-r0-v6-aggval", "resources": "1 node, 1 task, 1 CPU, 64G", "wall_limit": "01:00:00"}
  },
  "dependency_edges": ["${COMPUTE_ID}->${CELL_VALIDATION_ID}:afterok", "${CELL_VALIDATION_ID}->${AGGREGATE_ID}:afterok", "${AGGREGATE_ID}->${AGGREGATE_VALIDATION_ID}:afterok"],
  "scheduler_acceptance_checked_once": true,
  "scheduler_acceptance_complete": ${ACCEPTANCE_COMPLETE},
  "scheduler_acceptance_snapshot": ${SCHEDULER_ACCEPTANCE_JSON},
  "expected_outputs": {"cells": 101, "policies": 6363, "summary_rows": 6363, "penalty_comparison_rows": 25452, "age_distribution_rows": 101808, "output_files": 108, "output_size_upper_bound_bytes": 2147483648, "validation": "outputs/screening_penalty_r0_sweep/v6/validation.json"},
  "acceptance_gate": "all configured compute elements and three serial jobs COMPLETED 0:0; cells_validation.json and validation.json have zero hard errors; synchronized local --check-only validation passes",
  "critical_path_wall_time_upper_bound_hours": 6.5,
  "typical_compute_array_wall_estimate_minutes": 66,
  "maximum_simultaneous_node_allocations_upper_bound": ${MAX_ACTIVE},
  "maximum_simultaneous_requested_cpus": ${MAX_SIMULTANEOUS_CPUS},
  "requested_node_hours_upper_bound": ${REQUESTED_NODE_HOURS_UPPER_BOUND},
  "requested_cpu_hours_upper_bound": ${REQUESTED_CPU_HOURS_UPPER_BOUND},
  "estimate_basis": "66-minute compute estimate extrapolates the measured single-R0 terminal-only case; all hour totals are upper bounds from requested SLURM limits",
  "shared_filesystem_plan": "101 resumable atomic cell JSON files plus bounded aggregate/receipt files; no full-DAG login-node scan",
  "automatic_followup_and_local_sync_requested": ${AUTOMATIC_FOLLOWUP_AND_LOCAL_SYNC},
  "post_completion_handoff": {
    "mode": "local wake after remote aggregate validation",
    "sync_command": "powershell -ExecutionPolicy Bypass -File experiments/screening_penalty_r0_sweep/sync_from_server.ps1 -ComputeJobId ${COMPUTE_ID} -CellsValidationJobId ${CELL_VALIDATION_ID} -AggregateJobId ${AGGREGATE_ID} -AggregateValidationJobId ${AGGREGATE_VALIDATION_ID} -ChunkCount ${CHUNK_COUNT}",
    "local_integrity_command": "./.conda-env/python.exe -B -m experiments.screening_penalty_r0_sweep.validation --stage aggregate --check-only",
    "plot_command": "./.conda-env/python.exe -B -m analysis_pipeline.script_tmp.plot_screening_penalty_r0_sweep --dpi 240",
    "plot_output_root": "figures/tmp",
    "plot_manifest": "analysis_pipeline/logs/screening_penalty_r0_sweep/render_metadata.json"
  }
}
EOF
mv "${RECEIPT_TMP}" "${RECEIPT_PATH}"

printf 'compute=%s cell_validation=%s aggregate=%s aggregate_validation=%s acceptance=%s receipt=%s\n' \
    "${COMPUTE_ID}" "${CELL_VALIDATION_ID}" "${AGGREGATE_ID}" "${AGGREGATE_VALIDATION_ID}" "${ACCEPTANCE_COMPLETE}" "${RECEIPT_PATH}"
[[ "${ACCEPTANCE_COMPLETE}" == "true" ]]
