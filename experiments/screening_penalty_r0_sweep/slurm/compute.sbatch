#!/usr/bin/env bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=3
#SBATCH --mem=16G
#SBATCH --time=03:00:00
#SBATCH --chdir=/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics
#SBATCH --output=/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics/logs/screening_penalty_r0_sweep/v6/slurm/compute_%A_%a.out
#SBATCH --error=/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics/logs/screening_penalty_r0_sweep/v6/slurm/compute_%A_%a.err

set -euo pipefail

PROJECT_ROOT="/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics"
RESOLVED_ROOT="$(realpath -m "${PROJECT_ROOT}")"
if [[ "${RESOLVED_ROOT}" != "${PROJECT_ROOT}" ]]; then
    echo "Refusing to run outside the authorized project root: ${RESOLVED_ROOT}" >&2
    exit 2
fi
cd "${RESOLVED_ROOT}"

inside_root() {
    local resolved
    resolved="$(realpath -m "$1")"
    [[ "${resolved}" == "${RESOLVED_ROOT}" || "${resolved}" == "${RESOLVED_ROOT}/"* ]]
}

PYTHON="${RESOLVED_ROOT}/.conda-env/bin/python"
if [[ ! -x "${PYTHON}" ]]; then
    echo "Project-local Python is unavailable: ${PYTHON}" >&2
    exit 2
fi

STAGE="${SCREENING_PENALTY_SWEEP_STAGE:-}"
if [[ "${STAGE}" != "optimize" ]]; then
    echo "SCREENING_PENALTY_SWEEP_STAGE must be optimize" >&2
    exit 2
fi
CHUNK_INDEX="${SLURM_ARRAY_TASK_ID:-}"
CHUNK_COUNT="${SCREENING_PENALTY_SWEEP_CHUNK_COUNT:-34}"
WORKERS="${SLURM_CPUS_PER_TASK:-0}"
if ! [[ "${CHUNK_INDEX}" =~ ^[0-9]+$ && "${CHUNK_COUNT}" =~ ^[1-9][0-9]*$ ]] || (( CHUNK_COUNT > 47 || CHUNK_INDEX >= CHUNK_COUNT )); then
    echo "SLURM array index must lie below a chunk count from 1 through 47" >&2
    exit 2
fi
if [[ "${SLURM_JOB_NUM_NODES:-0}" != "1" || "${SLURM_NTASKS:-0}" != "1" || "${WORKERS}" != "3" ]]; then
    echo "Compute requires one node, one task, and three CPUs" >&2
    exit 2
fi
if ! [[ "${SLURM_MEM_PER_NODE:-}" =~ ^[1-9][0-9]*$ ]] || (( SLURM_MEM_PER_NODE < 16000 )); then
    echo "Compute requires at least 16G of node memory" >&2
    exit 2
fi

CONFIG_VALUE="${SCREENING_PENALTY_SWEEP_CONFIG:-config/experiments/screening_penalty_r0_sweep_v6.json}"
if [[ "${CONFIG_VALUE}" = /* ]]; then
    CONFIG_PATH="$(realpath -m "${CONFIG_VALUE}")"
else
    CONFIG_PATH="$(realpath -m "${RESOLVED_ROOT}/${CONFIG_VALUE}")"
fi
if ! inside_root "${CONFIG_PATH}" || [[ ! -f "${CONFIG_PATH}" ]]; then
    echo "Refusing invalid configuration path: ${CONFIG_PATH}" >&2
    exit 2
fi
DECLARED_STUDY_VERSION="$(PYTHONDONTWRITEBYTECODE=1 "${PYTHON}" -c 'import sys; from experiments.screening_penalty_r0_sweep.configuration import load_settings; s=load_settings(sys.argv[1]); print(f"{s.name}/{s.version}")' "${CONFIG_PATH}")"
if [[ "${DECLARED_STUDY_VERSION}" != "screening_penalty_r0_sweep/v6" ]]; then
    echo "Configuration is not the formal screening_penalty_r0_sweep/v6 contract" >&2
    exit 2
fi

JOB_TOKEN="${SLURM_ARRAY_JOB_ID:-${SLURM_JOB_ID:-manual}}_${CHUNK_INDEX}"
OUTPUT_ROOT="${RESOLVED_ROOT}/outputs/screening_penalty_r0_sweep/v6"
CELL_ROOT="${OUTPUT_ROOT}/cells"
LOG_ROOT="${RESOLVED_ROOT}/logs/screening_penalty_r0_sweep/v6"
RECEIPT_ROOT="${LOG_ROOT}/receipts"
RECEIPT="${RECEIPT_ROOT}/compute_${JOB_TOKEN}.json"
TMPDIR="${RESOLVED_ROOT}/.tmp/screening_penalty_r0_sweep/v6/optimize/${JOB_TOKEN}"
CACHE_ROOT="${RESOLVED_ROOT}/.cache/screening_penalty_r0_sweep/v6/optimize/${JOB_TOKEN}"
CONFIG_ROOT="${RESOLVED_ROOT}/.config/screening_penalty_r0_sweep/v6/optimize/${JOB_TOKEN}"
DATA_ROOT="${RESOLVED_ROOT}/.local/share/screening_penalty_r0_sweep/v6/optimize/${JOB_TOKEN}"
for path in "${OUTPUT_ROOT}" "${CELL_ROOT}" "${LOG_ROOT}" "${RECEIPT_ROOT}" "${RECEIPT}" "${TMPDIR}" "${CACHE_ROOT}" "${CONFIG_ROOT}" "${DATA_ROOT}"; do
    if ! inside_root "${path}"; then
        echo "Refusing write path outside the authorized project root: $(realpath -m "${path}")" >&2
        exit 2
    fi
done
mkdir -p "${CELL_ROOT}" "${RECEIPT_ROOT}" "${TMPDIR}" "${CACHE_ROOT}" "${CONFIG_ROOT}" "${DATA_ROOT}"

export PYTHONPATH="${RESOLVED_ROOT}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export TMPDIR TMP="${TMPDIR}" TEMP="${TMPDIR}"
export XDG_CACHE_HOME="${CACHE_ROOT}"
export XDG_CONFIG_HOME="${CONFIG_ROOT}"
export XDG_DATA_HOME="${DATA_ROOT}"
export PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1

exec "${PYTHON}" -m experiments.screening_penalty_r0_sweep.run \
    --stage optimize \
    --config "${CONFIG_PATH}" \
    --workers "${WORKERS}" \
    --chunk-index "${CHUNK_INDEX}" \
    --chunk-count "${CHUNK_COUNT}" \
    --receipt "${RECEIPT}"
