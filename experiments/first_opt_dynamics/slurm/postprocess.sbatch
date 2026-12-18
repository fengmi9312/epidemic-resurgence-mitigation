#!/usr/bin/env bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --chdir=/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics
#SBATCH --output=/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics/logs/first_opt_dynamics/v2/slurm/postprocess_%j.out
#SBATCH --error=/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics/logs/first_opt_dynamics/v2/slurm/postprocess_%j.err

set -euo pipefail

PROJECT_ROOT="/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics"
RESOLVED_ROOT="$(realpath -m "${PROJECT_ROOT}")"
if [[ "${RESOLVED_ROOT}" != "${PROJECT_ROOT}" ]]; then
    echo "Refusing to run outside the authorized project root: ${RESOLVED_ROOT}" >&2
    exit 2
fi
cd "${RESOLVED_ROOT}"

RUN_VERSION="${FIRST_OPT_RUN_VERSION:-v2}"
if ! [[ "${RUN_VERSION}" =~ ^v[1-9][0-9]*$ ]]; then
    echo "FIRST_OPT_RUN_VERSION must be a positive v-prefixed integer" >&2
    exit 2
fi

PYTHON="${RESOLVED_ROOT}/.conda-env/bin/python"
if [[ ! -x "${PYTHON}" ]]; then
    echo "Project-local Python is unavailable: ${PYTHON}" >&2
    exit 2
fi
STAGE="${FIRST_OPT_STAGE:-}"
case "${STAGE}" in fixed-validation|continuation-validation|aggregate|aggregate-validation) ;; *) echo "invalid FIRST_OPT_STAGE" >&2; exit 2 ;; esac
WORKERS="${SLURM_CPUS_PER_TASK:-0}"
if ! [[ "${WORKERS}" =~ ^[1-9][0-9]*$ ]] || [[ "${SLURM_JOB_NUM_NODES:-0}" != "1" || "${SLURM_NTASKS:-0}" != "1" ]]; then
    echo "Post-processing requires one node, one task, and a positive CPU allocation" >&2
    exit 2
fi

CONFIG="${FIRST_OPT_CONFIG:-config/experiments/first_opt_dynamics_v2.json}"
JOB_TOKEN="${SLURM_JOB_ID:-manual}"
OUTPUT_ROOT="${RESOLVED_ROOT}/outputs/first_opt_dynamics/${RUN_VERSION}"
LOG_ROOT="${RESOLVED_ROOT}/logs/first_opt_dynamics/${RUN_VERSION}"
TMPDIR="${RESOLVED_ROOT}/.tmp/first_opt_dynamics/${RUN_VERSION}/${STAGE}/${JOB_TOKEN}"
CACHE_ROOT="${RESOLVED_ROOT}/.cache"
CONFIG_ROOT="${RESOLVED_ROOT}/.config"
DATA_ROOT="${RESOLVED_ROOT}/.local/share"
for path in "${OUTPUT_ROOT}" "${LOG_ROOT}" "${TMPDIR}" "${CACHE_ROOT}" "${CONFIG_ROOT}" "${DATA_ROOT}"; do
    resolved="$(realpath -m "${path}")"
    if [[ "${resolved}" != "${RESOLVED_ROOT}"/* ]]; then
        echo "Refusing write path outside project root: ${resolved}" >&2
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

case "${STAGE}" in
    fixed-validation)
        exec "${PYTHON}" -m experiments.first_opt_dynamics.validation --stage fixed --config "${CONFIG}" --workers "${WORKERS}"
        ;;
    continuation-validation)
        exec "${PYTHON}" -m experiments.first_opt_dynamics.validation --stage continuation --config "${CONFIG}" --workers "${WORKERS}"
        ;;
    aggregate)
        exec "${PYTHON}" -m experiments.first_opt_dynamics.aggregate --config "${CONFIG}"
        ;;
    aggregate-validation)
        exec "${PYTHON}" -m experiments.first_opt_dynamics.validation --stage aggregate --config "${CONFIG}" --workers "${WORKERS}"
        ;;
esac
