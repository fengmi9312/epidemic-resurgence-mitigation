#!/usr/bin/env bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=96
#SBATCH --mem=375G
#SBATCH --exclusive
#SBATCH --partition=v6_384
#SBATCH --time=12:00:00
#SBATCH --job-name=fos-compute
#SBATCH --chdir=/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics
#SBATCH --output=/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics/logs/first_opt_screening_dynamics/v5/slurm/compute_%A_%a.out
#SBATCH --error=/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics/logs/first_opt_screening_dynamics/v5/slurm/compute_%A_%a.err

set -euo pipefail

PROJECT_ROOT="/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics"
RESOLVED_ROOT="$(realpath -m "${PROJECT_ROOT}")"
if [[ "${RESOLVED_ROOT}" != "${PROJECT_ROOT}" ]]; then
    echo "Refusing to run outside the authorized project root: ${RESOLVED_ROOT}" >&2
    exit 2
fi
cd "${RESOLVED_ROOT}"

RUN_VERSION="${FIRST_OPT_SCREENING_RUN_VERSION:-v5}"
case "${RUN_VERSION}" in
    v5|v6|v7) ;;
    *)
        echo "FIRST_OPT_SCREENING_RUN_VERSION must be one of v5, v6, or v7; earlier screening versions have been archived" >&2
        exit 2
        ;;
esac

PYTHON="${RESOLVED_ROOT}/.conda-env/bin/python"
if [[ ! -x "${PYTHON}" ]]; then
    echo "Project-local Python is unavailable: ${PYTHON}" >&2
    exit 2
fi

STAGE="${FIRST_OPT_SCREENING_STAGE:-}"
case "${STAGE}" in fixed|continuation) ;; *) echo "FIRST_OPT_SCREENING_STAGE must be fixed or continuation" >&2; exit 2 ;; esac
CHUNK_INDEX="${SLURM_ARRAY_TASK_ID:-}"
CHUNK_COUNT="${FIRST_OPT_SCREENING_CHUNK_COUNT:-20}"
WORKERS="${SLURM_CPUS_PER_TASK:-0}"
if ! [[ "${CHUNK_INDEX}" =~ ^[0-9]+$ && "${CHUNK_COUNT}" =~ ^[1-9][0-9]*$ ]] || (( CHUNK_COUNT > 20 || CHUNK_INDEX >= CHUNK_COUNT )); then
    echo "SLURM array index and FIRST_OPT_SCREENING_CHUNK_COUNT are inconsistent" >&2
    exit 2
fi
if [[ "${SLURM_JOB_NUM_NODES:-0}" != "1" || "${SLURM_NTASKS:-0}" != "1" || "${WORKERS}" != "96" ]]; then
    echo "Compute requires one node, one task, and 96 CPUs" >&2
    exit 2
fi
if ! [[ "${SLURM_MEM_PER_NODE:-}" =~ ^[1-9][0-9]*$ ]] || (( SLURM_MEM_PER_NODE < 384000 )); then
    echo "Compute requires the 375G/384000 MiB full-node memory contract" >&2
    exit 2
fi

CONFIG="${FIRST_OPT_SCREENING_CONFIG:-config/experiments/first_opt_screening_dynamics_${RUN_VERSION}.json}"
if [[ "${CONFIG}" = /* ]]; then
    CONFIG_PATH="$(realpath -m "${CONFIG}")"
else
    CONFIG_PATH="$(realpath -m "${RESOLVED_ROOT}/${CONFIG}")"
fi
if [[ "${CONFIG_PATH}" != "${RESOLVED_ROOT}"/* || ! -f "${CONFIG_PATH}" ]]; then
    echo "Refusing invalid configuration path: ${CONFIG_PATH}" >&2
    exit 2
fi
DECLARED_VERSION="$(PYTHONDONTWRITEBYTECODE=1 "${PYTHON}" -c 'import sys; from experiments.first_opt_screening_dynamics.configuration import load_settings; print(load_settings(sys.argv[1]).version)' "${CONFIG_PATH}")"
if [[ "${DECLARED_VERSION}" != "${RUN_VERSION}" ]]; then
    echo "Configuration version ${DECLARED_VERSION} does not match ${RUN_VERSION}" >&2
    exit 2
fi
if [[ -n "${FIRST_OPT_SCREENING_BLOCK_SIZE:-}" ]]; then
    BLOCK_SIZE="${FIRST_OPT_SCREENING_BLOCK_SIZE}"
elif [[ "${STAGE}" == "continuation" ]]; then
    BLOCK_SIZE=1
else
    BLOCK_SIZE=4
fi
if ! [[ "${BLOCK_SIZE}" =~ ^[1-9][0-9]*$ ]]; then
    echo "FIRST_OPT_SCREENING_BLOCK_SIZE must be a positive integer" >&2
    exit 2
fi
JOB_TOKEN="${SLURM_ARRAY_JOB_ID}_${CHUNK_INDEX}"
OUTPUT_ROOT="${RESOLVED_ROOT}/outputs/first_opt_screening_dynamics/${RUN_VERSION}"
LOG_ROOT="${RESOLVED_ROOT}/logs/first_opt_screening_dynamics/${RUN_VERSION}"
SHARD_ROOT="${OUTPUT_ROOT}/${STAGE}/shards"
RECEIPT_ROOT="${LOG_ROOT}/receipts"
RECEIPT="${RECEIPT_ROOT}/${STAGE}_${JOB_TOKEN}.json"
TMPDIR="${RESOLVED_ROOT}/.tmp/first_opt_screening_dynamics/${RUN_VERSION}/${STAGE}/${JOB_TOKEN}"
CACHE_ROOT="${RESOLVED_ROOT}/.cache/first_opt_screening_dynamics/${RUN_VERSION}/${STAGE}/${JOB_TOKEN}"
CONFIG_ROOT="${RESOLVED_ROOT}/.config/first_opt_screening_dynamics/${RUN_VERSION}/${STAGE}/${JOB_TOKEN}"
DATA_ROOT="${RESOLVED_ROOT}/.local/share/first_opt_screening_dynamics/${RUN_VERSION}/${STAGE}/${JOB_TOKEN}"
for path in "${OUTPUT_ROOT}" "${SHARD_ROOT}" "${LOG_ROOT}" "${RECEIPT_ROOT}" "${RECEIPT}" "${TMPDIR}" "${CACHE_ROOT}" "${CONFIG_ROOT}" "${DATA_ROOT}"; do
    resolved="$(realpath -m "${path}")"
    if [[ "${resolved}" != "${RESOLVED_ROOT}"/* ]]; then
        echo "Refusing write path outside project root: ${resolved}" >&2
        exit 2
    fi
done
mkdir -p "${SHARD_ROOT}" "${RECEIPT_ROOT}" "${TMPDIR}" "${CACHE_ROOT}" "${CONFIG_ROOT}" "${DATA_ROOT}"

export PYTHONPATH="${RESOLVED_ROOT}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export TMPDIR TMP="${TMPDIR}" TEMP="${TMPDIR}"
export XDG_CACHE_HOME="${CACHE_ROOT}"
export XDG_CONFIG_HOME="${CONFIG_ROOT}"
export XDG_DATA_HOME="${DATA_ROOT}"
export PYTHONDONTWRITEBYTECODE=1

exec "${PYTHON}" -m experiments.first_opt_screening_dynamics.run \
    --stage "${STAGE}" \
    --config "${CONFIG_PATH}" \
    --workers "${WORKERS}" \
    --block-size "${BLOCK_SIZE}" \
    --chunk-index "${CHUNK_INDEX}" \
    --chunk-count "${CHUNK_COUNT}" \
    --receipt "${RECEIPT}"
