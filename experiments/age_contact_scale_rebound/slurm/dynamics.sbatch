#!/usr/bin/env bash
# Resource, partition, working-directory and log directives are explicit in the submitter.
set -euo pipefail

PROJECT_ROOT=/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics
[[ "$(realpath -m "$PROJECT_ROOT")" == "$PROJECT_ROOT" ]] || exit 2
cd "$PROJECT_ROOT"
check_path() {
    local resolved
    resolved=$(realpath -m "$1")
    [[ "$resolved" == "$PROJECT_ROOT" || "$resolved" == "$PROJECT_ROOT/"* ]] || exit 2
}

STAGE=${AGE_DYNAMICS_STAGE:?Missing stage}
case "$STAGE" in
    preflight|compute|validate-cells|aggregate|validate-aggregate) ;;
    *) echo "Unknown stage: $STAGE" >&2; exit 2 ;;
esac
TOKEN=${SLURM_JOB_ID:?Missing job ID}_${SLURM_ARRAY_TASK_ID:-serial}
[[ "$TOKEN" =~ ^[0-9]+_([0-9]+|serial)$ ]] || exit 2
RUNTIME_ROOT="$PROJECT_ROOT/logs/age_contact_scale_rebound/dynamics_v1/runtime/$TOKEN"
for suffix in tmp cache config data; do
    directory="$RUNTIME_ROOT/$suffix"
    check_path "$directory"
    mkdir -p -- "$directory"
done
export TMPDIR="$RUNTIME_ROOT/tmp" TMP="$RUNTIME_ROOT/tmp" TEMP="$RUNTIME_ROOT/tmp"
export XDG_CACHE_HOME="$RUNTIME_ROOT/cache" XDG_CONFIG_HOME="$RUNTIME_ROOT/config" XDG_DATA_HOME="$RUNTIME_ROOT/data"
export PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1 PYTHONPATH="$PROJECT_ROOT"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
PYTHON="$PROJECT_ROOT/.conda-env/bin/python"
[[ -x "$PYTHON" ]] || exit 2
arguments=(--stage "$STAGE")
if [[ "$STAGE" == compute ]]; then
    arguments+=(--chunk-index "${SLURM_ARRAY_TASK_ID:?}" --chunk-count "${AGE_DYNAMICS_CHUNKS:?}" --workers "${SLURM_CPUS_PER_TASK:?}")
fi
exec "$PYTHON" -B -m experiments.age_contact_scale_rebound.dynamics_run "${arguments[@]}"
