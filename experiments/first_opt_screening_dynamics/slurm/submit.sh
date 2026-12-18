#!/usr/bin/env bash
set -euo pipefail

PROJECT_ROOT="/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics"
RESOLVED_ROOT="$(realpath -m "${PROJECT_ROOT}")"
if [[ "${RESOLVED_ROOT}" != "${PROJECT_ROOT}" ]]; then
    echo "Refusing to submit outside the authorized project root: ${RESOLVED_ROOT}" >&2
    exit 2
fi
cd "${RESOLVED_ROOT}"

PARTITION="${FIRST_OPT_SCREENING_PARTITION:-v6_384}"
CHUNK_COUNT="${FIRST_OPT_SCREENING_CHUNK_COUNT:-20}"
RUN_VERSION="${FIRST_OPT_SCREENING_RUN_VERSION:-v5}"
CONFIG="${FIRST_OPT_SCREENING_CONFIG:-config/experiments/first_opt_screening_dynamics_${RUN_VERSION}.json}"
FIXED_TIME="04:00:00"
CONTINUATION_TIME="12:00:00"
VALIDATION_TIME="04:00:00"
AGGREGATE_TIME="01:00:00"
PYTHON="${RESOLVED_ROOT}/.conda-env/bin/python"
COMPUTE_SCRIPT="${RESOLVED_ROOT}/experiments/first_opt_screening_dynamics/slurm/compute.sbatch"
POSTPROCESS_SCRIPT="${RESOLVED_ROOT}/experiments/first_opt_screening_dynamics/slurm/postprocess.sbatch"
OUTPUT_ROOT="${RESOLVED_ROOT}/outputs/first_opt_screening_dynamics/${RUN_VERSION}"
LOG_ROOT="${RESOLVED_ROOT}/logs/first_opt_screening_dynamics/${RUN_VERSION}"
FIXED_SHARD_ROOT="${OUTPUT_ROOT}/fixed/shards"
CONTINUATION_SHARD_ROOT="${OUTPUT_ROOT}/continuation/shards"
TMP_ROOT="${RESOLVED_ROOT}/.tmp/first_opt_screening_dynamics/${RUN_VERSION}"
CACHE_ROOT="${RESOLVED_ROOT}/.cache/first_opt_screening_dynamics/${RUN_VERSION}"
CONFIG_ROOT="${RESOLVED_ROOT}/.config/first_opt_screening_dynamics/${RUN_VERSION}"
DATA_ROOT="${RESOLVED_ROOT}/.local/share/first_opt_screening_dynamics/${RUN_VERSION}"

case "${RUN_VERSION}" in
    v5|v6|v7) ;;
    *)
        echo "FIRST_OPT_SCREENING_RUN_VERSION must be one of v5, v6, or v7; earlier screening versions have been archived" >&2
        exit 2
        ;;
esac
if [[ "${CONFIG}" = /* ]]; then
    CONFIG_PATH="$(realpath -m "${CONFIG}")"
else
    CONFIG_PATH="$(realpath -m "${RESOLVED_ROOT}/${CONFIG}")"
fi

if ! [[ "${PARTITION}" =~ ^[A-Za-z0-9_-]+$ ]]; then
    echo "FIRST_OPT_SCREENING_PARTITION contains unsupported characters" >&2
    exit 2
fi
if ! [[ "${CHUNK_COUNT}" =~ ^[1-9][0-9]*$ ]] || (( CHUNK_COUNT > 20 )); then
    echo "FIRST_OPT_SCREENING_CHUNK_COUNT must be an integer from 1 through 20" >&2
    exit 2
fi
if [[ ! -x "${PYTHON}" || ! -f "${CONFIG_PATH}" || ! -f "${COMPUTE_SCRIPT}" || ! -f "${POSTPROCESS_SCRIPT}" ]]; then
    echo "Project environment, configuration, or SLURM launcher is missing" >&2
    exit 2
fi
if ! sinfo -h -p "${PARTITION}" -o "%a" | grep -qx "up"; then
    echo "Partition ${PARTITION} is not active" >&2
    exit 2
fi

for path in "${CONFIG_PATH}" "${OUTPUT_ROOT}" "${FIXED_SHARD_ROOT}" "${CONTINUATION_SHARD_ROOT}" "${LOG_ROOT}" "${LOG_ROOT}/slurm" "${LOG_ROOT}/submissions" "${TMP_ROOT}" "${CACHE_ROOT}" "${CONFIG_ROOT}" "${DATA_ROOT}"; do
    resolved="$(realpath -m "${path}")"
    if [[ "${resolved}" != "${RESOLVED_ROOT}"/* ]]; then
        echo "Refusing write path outside project root: ${resolved}" >&2
        exit 2
    fi
done
mkdir -p "${FIXED_SHARD_ROOT}" "${CONTINUATION_SHARD_ROOT}" "${LOG_ROOT}/slurm" "${LOG_ROOT}/submissions" "${TMP_ROOT}" "${CACHE_ROOT}" "${CONFIG_ROOT}" "${DATA_ROOT}"

declared_version="$(PYTHONDONTWRITEBYTECODE=1 "${PYTHON}" -c 'import sys; from experiments.first_opt_screening_dynamics.configuration import load_settings; print(load_settings(sys.argv[1]).version)' "${CONFIG_PATH}")"
if [[ "${declared_version}" != "${RUN_VERSION}" ]]; then
    echo "Configuration version ${declared_version} does not match ${RUN_VERSION}" >&2
    exit 2
fi

submitted_at="$(date -u +%Y-%m-%dT%H:%M:%SZ)"
record_stamp="$(date -u +%Y%m%dT%H%M%SZ)"
config_sha256="$(sha256sum "${CONFIG_PATH}" | awk '{print $1}')"
code_sha256="$(PYTHONDONTWRITEBYTECODE=1 "${PYTHON}" -c 'import sys; from experiments.first_opt_screening_dynamics.configuration import code_sha256; print(code_sha256(sys.argv[1]))' "${CONFIG_PATH}")"
input_manifest_sha256="$(PYTHONDONTWRITEBYTECODE=1 "${PYTHON}" -c 'import hashlib, sys; from experiments.first_opt_screening_dynamics.configuration import load_settings; from experiments.first_opt_screening_dynamics.io import sha256_file; s=load_settings(sys.argv[1]); records=[f"{name}  {sha256_file(path)}  {path.relative_to(s.config_path.parents[2]).as_posix()}\n" for name, path in sorted(s.input_paths.items())]; print(hashlib.sha256("".join(records).encode()).hexdigest())' "${CONFIG_PATH}")"
runtime_versions_json="$(PYTHONDONTWRITEBYTECODE=1 "${PYTHON}" -c 'import json; from experiments.first_opt_screening_dynamics.configuration import runtime_versions; print(json.dumps(runtime_versions(), sort_keys=True, separators=(",", ":")))')"

total_cells=30603
shard_size=64
fixed_block_count=$(((total_cells + 3) / 4))
expected_fixed_shards=0
expected_continuation_shards=0
for ((chunk_index = 0; chunk_index < CHUNK_COUNT; chunk_index++)); do
    fixed_blocks=$(((fixed_block_count - 1 - chunk_index) / CHUNK_COUNT + 1))
    fixed_cells=$((fixed_blocks * 4))
    if (( chunk_index == (fixed_block_count - 1) % CHUNK_COUNT )); then
        fixed_cells=$((fixed_cells - 1))
    fi
    continuation_cells=$(((total_cells - 1 - chunk_index) / CHUNK_COUNT + 1))
    expected_fixed_shards=$((expected_fixed_shards + (fixed_cells + shard_size - 1) / shard_size))
    expected_continuation_shards=$((expected_continuation_shards + (continuation_cells + shard_size - 1) / shard_size))
done
expected_shard_files=$((expected_fixed_shards + expected_continuation_shards))
expected_output_files=$((expected_shard_files + 6))
estimated_node_hours=$((16 * CHUNK_COUNT + 10))
estimated_cpu_hours=$((1536 * CHUNK_COUNT + 784))

record="${LOG_ROOT}/submissions/${record_stamp}_${BASHPID}_submission.json"
record_tmp="${record}.tmp"
for path in "${record}" "${record_tmp}"; do
    resolved="$(realpath -m "${path}")"
    if [[ "${resolved}" != "${RESOLVED_ROOT}"/* ]]; then
        echo "Refusing submission-record path outside project root: ${resolved}" >&2
        exit 2
    fi
done
printf '{\n  "schema_version": "1.0",\n  "status": "submitting",\n  "submitted_at_utc": "%s",\n  "project_root": "%s",\n  "study": "first_opt_screening_dynamics",\n  "version": "%s",\n  "partition": "%s",\n  "config": "%s",\n  "config_sha256": "%s",\n  "code_sha256": "%s",\n  "input_manifest_sha256": "%s",\n  "runtime_versions": %s,\n  "chunk_count": %s,\n  "array_concurrency": %s,\n  "expected_cell_count_per_compute_stage": 30603,\n  "expected_summary_rows": 30603,\n  "expected_age_distribution_rows": 1224120,\n  "expected_fixed_shard_files_clean_run": %s,\n  "expected_continuation_shard_files_clean_run": %s,\n  "expected_shard_files_clean_run": %s,\n  "expected_output_file_count_clean_run": %s,\n  "expected_aggregate_files": ["fixed_validation.json", "continuation_validation.json", "summary.csv.gz", "age_distributions.csv.gz", "run_metadata.json", "validation.json"],\n  "automatic_local_sync_requested": true,\n  "launchers": {"compute": "%s", "postprocess": "%s"},\n  "planned_jobs": ["fixed", "fixed-validation", "continuation", "continuation-validation", "aggregate", "aggregate-validation"],\n  "dependency_graph": "fixed -> fixed_validation -> continuation -> continuation_validation -> aggregate -> aggregate_validation",\n  "estimate": {"kind": "configured wall-time upper bound", "critical_path_hours": 26, "node_hours": %s, "cpu_hours": %s, "output_size_upper_bound_bytes": 2147483648},\n  "requested_resources": {"compute_array_element_count": %s, "fixed_array_element": "one exclusive node; 96 CPU; 375G; 04:00:00", "fixed_validation": "one exclusive node; 96 CPU; 375G; 04:00:00", "continuation_array_element": "one exclusive node; 96 CPU; 375G; 12:00:00", "continuation_validation": "one exclusive node; 96 CPU; 375G; 04:00:00", "aggregate_and_validation": "one node each; 8 CPU; 64G; 01:00:00"},\n  "acceptance_gate": "all jobs COMPLETED 0:0; fixed and continuation validation error_count=0; aggregate validation status valid or valid_with_warnings; aggregate hashes and row counts verified before local pull"\n}\n' \
    "${submitted_at}" "${RESOLVED_ROOT}" "${RUN_VERSION}" "${PARTITION}" "${CONFIG_PATH}" "${config_sha256}" "${code_sha256}" "${input_manifest_sha256}" "${runtime_versions_json}" "${CHUNK_COUNT}" "${CHUNK_COUNT}" \
    "${expected_fixed_shards}" "${expected_continuation_shards}" "${expected_shard_files}" "${expected_output_files}" "${COMPUTE_SCRIPT}" "${POSTPROCESS_SCRIPT}" \
    "${estimated_node_hours}" "${estimated_cpu_hours}" "${CHUNK_COUNT}" > "${record_tmp}"
mv -f "${record_tmp}" "${record}"

submit_job() {
    local raw job_id
    raw="$(sbatch --parsable "$@")"
    job_id="${raw%%;*}"
    if ! [[ "${job_id}" =~ ^[0-9]+$ ]]; then
        echo "sbatch returned a non-numeric job ID: ${raw}" >&2
        return 2
    fi
    printf '%s' "${job_id}"
}

COMMON_EXPORT="ALL,FIRST_OPT_SCREENING_RUN_VERSION=${RUN_VERSION},FIRST_OPT_SCREENING_CONFIG=${CONFIG_PATH},FIRST_OPT_SCREENING_CHUNK_COUNT=${CHUNK_COUNT}"
ARRAY_RANGE="0-$((CHUNK_COUNT - 1))%${CHUNK_COUNT}"

fixed_job="$(submit_job \
    --array="${ARRAY_RANGE}" --nodes=1 --ntasks=1 --cpus-per-task=96 --mem=375G --exclusive \
    --partition="${PARTITION}" --time="${FIXED_TIME}" --job-name="fos-${RUN_VERSION}-fixed" \
    --output="${LOG_ROOT}/slurm/fixed_%A_%a.out" --error="${LOG_ROOT}/slurm/fixed_%A_%a.err" \
    --export="${COMMON_EXPORT},FIRST_OPT_SCREENING_STAGE=fixed,FIRST_OPT_SCREENING_BLOCK_SIZE=4" \
    "${COMPUTE_SCRIPT}")"

fixed_validation_job="$(submit_job \
    --dependency="afterok:${fixed_job}" --kill-on-invalid-dep=yes \
    --nodes=1 --ntasks=1 --cpus-per-task=96 --mem=375G --exclusive \
    --partition="${PARTITION}" --time="${VALIDATION_TIME}" --job-name="fos-${RUN_VERSION}-fixed-val" \
    --output="${LOG_ROOT}/slurm/fixed_validation_%j.out" --error="${LOG_ROOT}/slurm/fixed_validation_%j.err" \
    --export="${COMMON_EXPORT},FIRST_OPT_SCREENING_STAGE=fixed-validation" \
    "${POSTPROCESS_SCRIPT}")"

continuation_job="$(submit_job \
    --dependency="afterok:${fixed_validation_job}" --kill-on-invalid-dep=yes \
    --array="${ARRAY_RANGE}" --nodes=1 --ntasks=1 --cpus-per-task=96 --mem=375G --exclusive \
    --partition="${PARTITION}" --time="${CONTINUATION_TIME}" --job-name="fos-${RUN_VERSION}-cont" \
    --output="${LOG_ROOT}/slurm/continuation_%A_%a.out" --error="${LOG_ROOT}/slurm/continuation_%A_%a.err" \
    --export="${COMMON_EXPORT},FIRST_OPT_SCREENING_STAGE=continuation,FIRST_OPT_SCREENING_BLOCK_SIZE=1" \
    "${COMPUTE_SCRIPT}")"

continuation_validation_job="$(submit_job \
    --dependency="afterok:${continuation_job}" --kill-on-invalid-dep=yes \
    --nodes=1 --ntasks=1 --cpus-per-task=96 --mem=375G --exclusive \
    --partition="${PARTITION}" --time="${VALIDATION_TIME}" --job-name="fos-${RUN_VERSION}-cont-val" \
    --output="${LOG_ROOT}/slurm/continuation_validation_%j.out" --error="${LOG_ROOT}/slurm/continuation_validation_%j.err" \
    --export="${COMMON_EXPORT},FIRST_OPT_SCREENING_STAGE=continuation-validation" \
    "${POSTPROCESS_SCRIPT}")"

aggregate_job="$(submit_job \
    --dependency="afterok:${continuation_validation_job}" --kill-on-invalid-dep=yes \
    --nodes=1 --ntasks=1 --cpus-per-task=8 --mem=64G \
    --partition="${PARTITION}" --time="${AGGREGATE_TIME}" --job-name="fos-${RUN_VERSION}-aggregate" \
    --output="${LOG_ROOT}/slurm/aggregate_%j.out" --error="${LOG_ROOT}/slurm/aggregate_%j.err" \
    --export="${COMMON_EXPORT},FIRST_OPT_SCREENING_STAGE=aggregate" \
    "${POSTPROCESS_SCRIPT}")"

aggregate_validation_job="$(submit_job \
    --dependency="afterok:${aggregate_job}" --kill-on-invalid-dep=yes \
    --nodes=1 --ntasks=1 --cpus-per-task=8 --mem=64G \
    --partition="${PARTITION}" --time="${AGGREGATE_TIME}" --job-name="fos-${RUN_VERSION}-aggregate-val" \
    --output="${LOG_ROOT}/slurm/aggregate_validation_%j.out" --error="${LOG_ROOT}/slurm/aggregate_validation_%j.err" \
    --export="${COMMON_EXPORT},FIRST_OPT_SCREENING_STAGE=aggregate-validation" \
    "${POSTPROCESS_SCRIPT}")"

printf '{\n  "schema_version": "1.0",\n  "status": "submitted",\n  "submitted_at_utc": "%s",\n  "project_root": "%s",\n  "study": "first_opt_screening_dynamics",\n  "version": "%s",\n  "partition": "%s",\n  "config": "%s",\n  "config_sha256": "%s",\n  "code_sha256": "%s",\n  "input_manifest_sha256": "%s",\n  "runtime_versions": %s,\n  "chunk_count": %s,\n  "array_concurrency": %s,\n  "expected_cell_count_per_compute_stage": 30603,\n  "expected_summary_rows": 30603,\n  "expected_age_distribution_rows": 1224120,\n  "expected_fixed_shard_files_clean_run": %s,\n  "expected_continuation_shard_files_clean_run": %s,\n  "expected_shard_files_clean_run": %s,\n  "expected_output_file_count_clean_run": %s,\n  "expected_aggregate_files": ["fixed_validation.json", "continuation_validation.json", "summary.csv.gz", "age_distributions.csv.gz", "run_metadata.json", "validation.json"],\n  "automatic_local_sync_requested": true,\n  "launchers": {"compute": "%s", "postprocess": "%s"},\n  "estimate": {"kind": "configured wall-time upper bound", "critical_path_hours": 26, "node_hours": %s, "cpu_hours": %s, "output_size_upper_bound_bytes": 2147483648},\n  "requested_resources": {"compute_array_element_count": %s, "fixed_array_element": "one exclusive node; 96 CPU; 375G; 04:00:00", "fixed_validation": "one exclusive node; 96 CPU; 375G; 04:00:00", "continuation_array_element": "one exclusive node; 96 CPU; 375G; 12:00:00", "continuation_validation": "one exclusive node; 96 CPU; 375G; 04:00:00", "aggregate_and_validation": "one node each; 8 CPU; 64G; 01:00:00"},\n  "jobs": {"fixed": "%s", "fixed_validation": "%s", "continuation": "%s", "continuation_validation": "%s", "aggregate": "%s", "aggregate_validation": "%s"},\n  "dependency_edges": ["%s->%s:afterok", "%s->%s:afterok", "%s->%s:afterok", "%s->%s:afterok", "%s->%s:afterok"],\n  "dependency_graph": "fixed -> fixed_validation -> continuation -> continuation_validation -> aggregate -> aggregate_validation",\n  "acceptance_gate": "all jobs COMPLETED 0:0; fixed and continuation validation error_count=0; aggregate validation status valid or valid_with_warnings; aggregate hashes and row counts verified before local pull"\n}\n' \
    "${submitted_at}" "${RESOLVED_ROOT}" "${RUN_VERSION}" "${PARTITION}" "${CONFIG_PATH}" "${config_sha256}" "${code_sha256}" "${input_manifest_sha256}" "${runtime_versions_json}" "${CHUNK_COUNT}" "${CHUNK_COUNT}" \
    "${expected_fixed_shards}" "${expected_continuation_shards}" "${expected_shard_files}" "${expected_output_files}" "${COMPUTE_SCRIPT}" "${POSTPROCESS_SCRIPT}" \
    "${estimated_node_hours}" "${estimated_cpu_hours}" "${CHUNK_COUNT}" "${fixed_job}" "${fixed_validation_job}" "${continuation_job}" "${continuation_validation_job}" "${aggregate_job}" "${aggregate_validation_job}" \
    "${fixed_job}" "${fixed_validation_job}" "${fixed_validation_job}" "${continuation_job}" "${continuation_job}" "${continuation_validation_job}" "${continuation_validation_job}" "${aggregate_job}" "${aggregate_job}" "${aggregate_validation_job}" > "${record_tmp}"
mv -f "${record_tmp}" "${record}"

printf 'fixed=%s\nfixed_validation=%s\ncontinuation=%s\ncontinuation_validation=%s\naggregate=%s\naggregate_validation=%s\nrecord=%s\n' \
    "${fixed_job}" "${fixed_validation_job}" "${continuation_job}" "${continuation_validation_job}" "${aggregate_job}" "${aggregate_validation_job}" "${record}"
