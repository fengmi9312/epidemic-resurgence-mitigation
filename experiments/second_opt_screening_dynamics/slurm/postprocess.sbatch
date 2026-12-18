#!/usr/bin/env bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --chdir=/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics
#SBATCH --output=/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics/logs/second_opt_screening_dynamics/v5/slurm/postprocess_%j.out
#SBATCH --error=/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics/logs/second_opt_screening_dynamics/v5/slurm/postprocess_%j.err

set -euo pipefail

PROJECT_ROOT="/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics"
RESOLVED_ROOT="$(realpath -m "${PROJECT_ROOT}")"
if [[ "${RESOLVED_ROOT}" != "${PROJECT_ROOT}" ]]; then
    echo "Refusing to run outside the authorized project root: ${RESOLVED_ROOT}" >&2
    exit 2
fi
cd "${RESOLVED_ROOT}"

RUN_VERSION="${SECOND_OPT_SCREENING_RUN_VERSION:-v5}"
case "${RUN_VERSION}" in
    v5|v6|v7) ;;
    *)
        echo "SECOND_OPT_SCREENING_RUN_VERSION must be one of v5, v6, or v7; earlier screening versions have been archived" >&2
        exit 2
        ;;
esac

PYTHON="${RESOLVED_ROOT}/.conda-env/bin/python"
if [[ ! -x "${PYTHON}" ]]; then
    echo "Project-local Python is unavailable: ${PYTHON}" >&2
    exit 2
fi
STAGE="${SECOND_OPT_SCREENING_STAGE:-}"
case "${STAGE}" in
    cells-validation|aggregate|aggregate-validation) ;;
    *) echo "SECOND_OPT_SCREENING_STAGE must be cells-validation, aggregate, or aggregate-validation" >&2; exit 2 ;;
esac
WORKERS="${SLURM_CPUS_PER_TASK:-0}"
if ! [[ "${WORKERS}" =~ ^[1-9][0-9]*$ ]] || [[ "${SLURM_JOB_NUM_NODES:-0}" != "1" || "${SLURM_NTASKS:-0}" != "1" ]]; then
    echo "Post-processing requires one node, one task, and a positive CPU allocation" >&2
    exit 2
fi
if [[ "${STAGE}" == "cells-validation" ]]; then
    if [[ "${WORKERS}" != "96" ]] || ! [[ "${SLURM_MEM_PER_NODE:-}" =~ ^[1-9][0-9]*$ ]] || (( SLURM_MEM_PER_NODE < 384000 )); then
        echo "Cell validation requires 96 CPUs and the 375G/384000 MiB full-node memory contract" >&2
        exit 2
    fi
fi

CONFIG="${SECOND_OPT_SCREENING_CONFIG:-config/experiments/second_opt_screening_dynamics_${RUN_VERSION}.json}"
if [[ "${CONFIG}" = /* ]]; then
    CONFIG_PATH="$(realpath -m "${CONFIG}")"
else
    CONFIG_PATH="$(realpath -m "${RESOLVED_ROOT}/${CONFIG}")"
fi
if [[ "${CONFIG_PATH}" != "${RESOLVED_ROOT}"/* || ! -f "${CONFIG_PATH}" ]]; then
    echo "Refusing invalid configuration path: ${CONFIG_PATH}" >&2
    exit 2
fi
DECLARED_VERSION="$(PYTHONDONTWRITEBYTECODE=1 "${PYTHON}" -c 'import sys; from experiments.second_opt_screening_dynamics.configuration import load_settings; print(load_settings(sys.argv[1]).version)' "${CONFIG_PATH}")"
if [[ "${DECLARED_VERSION}" != "${RUN_VERSION}" ]]; then
    echo "Configuration version ${DECLARED_VERSION} does not match ${RUN_VERSION}" >&2
    exit 2
fi

JOB_TOKEN="${SLURM_JOB_ID:-manual}"
OUTPUT_ROOT="${RESOLVED_ROOT}/outputs/second_opt_screening_dynamics/${RUN_VERSION}"
LOG_ROOT="${RESOLVED_ROOT}/logs/second_opt_screening_dynamics/${RUN_VERSION}"
TMPDIR="${RESOLVED_ROOT}/.tmp/second_opt_screening_dynamics/${RUN_VERSION}/${STAGE}/${JOB_TOKEN}"
CACHE_ROOT="${RESOLVED_ROOT}/.cache/second_opt_screening_dynamics/${RUN_VERSION}/${STAGE}/${JOB_TOKEN}"
CONFIG_ROOT="${RESOLVED_ROOT}/.config/second_opt_screening_dynamics/${RUN_VERSION}/${STAGE}/${JOB_TOKEN}"
DATA_ROOT="${RESOLVED_ROOT}/.local/share/second_opt_screening_dynamics/${RUN_VERSION}/${STAGE}/${JOB_TOKEN}"
STAGE_VALIDATION="${OUTPUT_ROOT}/second_opt_validation.json"
SUMMARY="${OUTPUT_ROOT}/summary.csv.gz"
AGE_DISTRIBUTIONS="${OUTPUT_ROOT}/age_distributions.csv.gz"
RUN_METADATA="${OUTPUT_ROOT}/run_metadata.json"
FINAL_VALIDATION="${OUTPUT_ROOT}/validation.json"
for path in "${OUTPUT_ROOT}" "${LOG_ROOT}" "${TMPDIR}" "${CACHE_ROOT}" "${CONFIG_ROOT}" "${DATA_ROOT}" "${STAGE_VALIDATION}" "${SUMMARY}" "${AGE_DISTRIBUTIONS}" "${RUN_METADATA}" "${FINAL_VALIDATION}"; do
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
export PYTHONDONTWRITEBYTECODE=1

case "${STAGE}" in
    cells-validation)
        exec "${PYTHON}" -m experiments.second_opt_screening_dynamics.validation --stage second_opt --config "${CONFIG_PATH}" --workers "${WORKERS}"
        ;;
    aggregate)
        exec "${PYTHON}" -m experiments.second_opt_screening_dynamics.aggregate --config "${CONFIG_PATH}"
        ;;
    aggregate-validation)
        exec "${PYTHON}" -m experiments.second_opt_screening_dynamics.validation --stage aggregate --config "${CONFIG_PATH}" --workers "${WORKERS}"
        ;;
esac
