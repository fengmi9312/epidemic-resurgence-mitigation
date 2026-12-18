#!/usr/bin/env bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=96
#SBATCH --mem=375G
#SBATCH --exclusive
#SBATCH --chdir=/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics
#SBATCH --output=/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics/logs/second_opt_dynamics/v1/slurm/compute_%A_%a.out
#SBATCH --error=/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics/logs/second_opt_dynamics/v1/slurm/compute_%A_%a.err

set -euo pipefail

PROJECT_ROOT="/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics"
RESOLVED_ROOT="$(realpath -m "${PROJECT_ROOT}")"
if [[ "${RESOLVED_ROOT}" != "${PROJECT_ROOT}" ]]; then
    echo "Refusing to run outside the authorized project root: ${RESOLVED_ROOT}" >&2
    exit 2
fi
cd "${RESOLVED_ROOT}"

RUN_VERSION="${SECOND_OPT_RUN_VERSION:-v1}"
if [[ "${RUN_VERSION}" != "v1" ]]; then
    echo "SECOND_OPT_RUN_VERSION must be v1 for the active formal configuration" >&2
    exit 2
fi

PYTHON="${RESOLVED_ROOT}/.conda-env/bin/python"
if [[ ! -x "${PYTHON}" ]]; then
    echo "Project-local Python is unavailable: ${PYTHON}" >&2
    exit 2
fi

STAGE="${SECOND_OPT_STAGE:-}"
if [[ "${STAGE}" != "second_opt" ]]; then
    echo "SECOND_OPT_STAGE must be second_opt" >&2
    exit 2
fi
CHUNK_INDEX="${SLURM_ARRAY_TASK_ID:-}"
CHUNK_COUNT="${SECOND_OPT_CHUNK_COUNT:-20}"
BLOCK_SIZE="${SECOND_OPT_BLOCK_SIZE:-1}"
WORKERS="${SLURM_CPUS_PER_TASK:-0}"
if ! [[ "${CHUNK_INDEX}" =~ ^[0-9]+$ && "${CHUNK_COUNT}" =~ ^[1-9][0-9]*$ ]] || (( CHUNK_COUNT != 20 || CHUNK_INDEX >= CHUNK_COUNT )); then
    echo "SLURM array index requires the 20-chunk second-opt contract" >&2
    exit 2
fi
if [[ "${BLOCK_SIZE}" != "1" ]]; then
    echo "SECOND_OPT_BLOCK_SIZE must be 1" >&2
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

CONFIG="${SECOND_OPT_CONFIG:-config/experiments/second_opt_dynamics_v1.json}"
if [[ "${CONFIG}" = /* ]]; then
    CONFIG_PATH="$(realpath -m "${CONFIG}")"
else
    CONFIG_PATH="$(realpath -m "${RESOLVED_ROOT}/${CONFIG}")"
fi
if [[ "${CONFIG_PATH}" != "${RESOLVED_ROOT}"/* || ! -f "${CONFIG_PATH}" ]]; then
    echo "Refusing invalid configuration path: ${CONFIG_PATH}" >&2
    exit 2
fi

JOB_TOKEN="${SLURM_ARRAY_JOB_ID:-${SLURM_JOB_ID:-manual}}_${CHUNK_INDEX}"
OUTPUT_ROOT="${RESOLVED_ROOT}/outputs/second_opt_dynamics/${RUN_VERSION}"
SHARD_ROOT="${OUTPUT_ROOT}/second_opt/shards"
LOG_ROOT="${RESOLVED_ROOT}/logs/second_opt_dynamics/${RUN_VERSION}"
RECEIPT_ROOT="${LOG_ROOT}/receipts"
TMPDIR="${RESOLVED_ROOT}/.tmp/second_opt_dynamics/${RUN_VERSION}/${STAGE}/${JOB_TOKEN}"
CACHE_ROOT="${RESOLVED_ROOT}/.cache"
CONFIG_ROOT="${RESOLVED_ROOT}/.config"
DATA_ROOT="${RESOLVED_ROOT}/.local/share"
for path in "${OUTPUT_ROOT}" "${SHARD_ROOT}" "${LOG_ROOT}" "${RECEIPT_ROOT}" "${TMPDIR}" "${CACHE_ROOT}" "${CONFIG_ROOT}" "${DATA_ROOT}"; do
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

exec "${PYTHON}" -m experiments.second_opt_dynamics.run \
    --stage "${STAGE}" \
    --config "${CONFIG_PATH}" \
    --workers "${WORKERS}" \
    --block-size "${BLOCK_SIZE}" \
    --shard-size 64 \
    --chunk-index "${CHUNK_INDEX}" \
    --chunk-count "${CHUNK_COUNT}" \
    --receipt "${RECEIPT_ROOT}/${STAGE}_${JOB_TOKEN}.json"
