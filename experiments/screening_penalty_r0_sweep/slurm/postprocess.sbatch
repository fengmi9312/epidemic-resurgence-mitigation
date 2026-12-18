#!/usr/bin/env bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=64G
#SBATCH --time=02:00:00
#SBATCH --chdir=/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics
#SBATCH --output=/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics/logs/screening_penalty_r0_sweep/v6/slurm/postprocess_%j.out
#SBATCH --error=/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics/logs/screening_penalty_r0_sweep/v6/slurm/postprocess_%j.err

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
case "${STAGE}" in
    cells-validation|aggregate|aggregate-validation) ;;
    *) echo "SCREENING_PENALTY_SWEEP_STAGE must be cells-validation, aggregate, or aggregate-validation" >&2; exit 2 ;;
esac
WORKERS="${SLURM_CPUS_PER_TASK:-0}"
MEMORY_MIB="${SLURM_MEM_PER_NODE:-0}"
if [[ "${SLURM_JOB_NUM_NODES:-0}" != "1" || "${SLURM_NTASKS:-0}" != "1" ]] || ! [[ "${WORKERS}" =~ ^[1-9][0-9]*$ && "${MEMORY_MIB}" =~ ^[1-9][0-9]*$ ]]; then
    echo "Post-processing requires one node, one task, and explicit positive CPU/memory allocations" >&2
    exit 2
fi
case "${STAGE}" in
    cells-validation)
        if [[ "${WORKERS}" != "96" ]] || (( MEMORY_MIB < 384000 )); then
            echo "Cell validation requires 96 CPUs and 375G/384000 MiB" >&2
            exit 2
        fi
        ;;
    aggregate)
        if [[ "${WORKERS}" != "1" ]] || (( MEMORY_MIB < 64000 )); then
            echo "Aggregation requires one CPU and at least 64G" >&2
            exit 2
        fi
        ;;
    aggregate-validation)
        if [[ "${WORKERS}" != "1" ]] || (( MEMORY_MIB < 64000 )); then
            echo "Aggregate validation requires one CPU and at least 64G" >&2
            exit 2
        fi
        ;;
esac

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

JOB_TOKEN="${SLURM_JOB_ID:-manual}"
OUTPUT_ROOT="${RESOLVED_ROOT}/outputs/screening_penalty_r0_sweep/v6"
LOG_ROOT="${RESOLVED_ROOT}/logs/screening_penalty_r0_sweep/v6"
TMPDIR="${RESOLVED_ROOT}/.tmp/screening_penalty_r0_sweep/v6/${STAGE}/${JOB_TOKEN}"
CACHE_ROOT="${RESOLVED_ROOT}/.cache/screening_penalty_r0_sweep/v6/${STAGE}/${JOB_TOKEN}"
CONFIG_ROOT="${RESOLVED_ROOT}/.config/screening_penalty_r0_sweep/v6/${STAGE}/${JOB_TOKEN}"
DATA_ROOT="${RESOLVED_ROOT}/.local/share/screening_penalty_r0_sweep/v6/${STAGE}/${JOB_TOKEN}"
CELLS_VALIDATION="${OUTPUT_ROOT}/cells_validation.json"
SUMMARY="${OUTPUT_ROOT}/summary.csv.gz"
PENALTY_COMPARISON="${OUTPUT_ROOT}/penalty_comparison.csv.gz"
AGE_DISTRIBUTIONS="${OUTPUT_ROOT}/age_distributions.csv.gz"
FINAL_STATES="${OUTPUT_ROOT}/final_states.npz"
RUN_METADATA="${OUTPUT_ROOT}/run_metadata.json"
FINAL_VALIDATION="${OUTPUT_ROOT}/validation.json"
for path in "${OUTPUT_ROOT}" "${LOG_ROOT}" "${TMPDIR}" "${CACHE_ROOT}" "${CONFIG_ROOT}" "${DATA_ROOT}" "${CELLS_VALIDATION}" "${SUMMARY}" "${PENALTY_COMPARISON}" "${AGE_DISTRIBUTIONS}" "${FINAL_STATES}" "${RUN_METADATA}" "${FINAL_VALIDATION}"; do
    if ! inside_root "${path}"; then
        echo "Refusing write path outside the authorized project root: $(realpath -m "${path}")" >&2
        exit 2
    fi
done
mkdir -p "${OUTPUT_ROOT}" "${LOG_ROOT}" "${TMPDIR}" "${CACHE_ROOT}" "${CONFIG_ROOT}" "${DATA_ROOT}"

export PYTHONPATH="${RESOLVED_ROOT}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export TMPDIR TMP="${TMPDIR}" TEMP="${TMPDIR}"
export XDG_CACHE_HOME="${CACHE_ROOT}"
export XDG_CONFIG_HOME="${CONFIG_ROOT}"
export XDG_DATA_HOME="${DATA_ROOT}"
export PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1

case "${STAGE}" in
    cells-validation)
        exec "${PYTHON}" -m experiments.screening_penalty_r0_sweep.validation --stage cells --config "${CONFIG_PATH}" --workers "${WORKERS}"
        ;;
    aggregate)
        exec "${PYTHON}" -m experiments.screening_penalty_r0_sweep.aggregate --config "${CONFIG_PATH}"
        ;;
    aggregate-validation)
        exec "${PYTHON}" -m experiments.screening_penalty_r0_sweep.validation --stage aggregate --config "${CONFIG_PATH}"
        ;;
esac
