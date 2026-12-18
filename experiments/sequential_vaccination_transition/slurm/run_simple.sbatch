#!/usr/bin/env bash
# submit_simple.py supplies all finite resources, dependencies and log paths.
set -euo pipefail
PROJECT_ROOT=/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics
[[ "$(realpath -m "$PROJECT_ROOT")" == "$PROJECT_ROOT" ]] || exit 2
cd "$PROJECT_ROOT"
check_path() {
    local resolved
    resolved=$(realpath -m "$1")
    [[ "$resolved" == "$PROJECT_ROOT" || "$resolved" == "$PROJECT_ROOT/"* ]] || exit 2
}
STAGE=${SEQUENTIAL_SIMPLE_STAGE:?Missing stage}
case "$STAGE" in preflight|compute|validate-cells|aggregate|validate-aggregate) ;; *) exit 2 ;; esac
[[ "${SEQUENTIAL_SIMPLE_MANIFEST_SHA256:-}" =~ ^[0-9a-f]{64}$ ]] || exit 2
[[ "${SLURM_JOB_NUM_NODES:-0}" == 1 && "${SLURM_NTASKS:-0}" == 1 ]] || exit 2
WORKERS=${SEQUENTIAL_SIMPLE_WORKERS:?Missing worker count}
[[ "$WORKERS" =~ ^[1-9][0-9]*$ && "${SLURM_CPUS_PER_TASK:-}" =~ ^[1-9][0-9]*$ ]] || exit 2
(( WORKERS <= SLURM_CPUS_PER_TASK )) || exit 2
TOKEN=${SLURM_JOB_ID:?Missing job ID}_${SLURM_ARRAY_TASK_ID:-serial}
[[ "$TOKEN" =~ ^[0-9]+_([0-9]+|serial)$ ]] || exit 2
PYTHON="$PROJECT_ROOT/.conda-env/bin/python"
check_path "$PYTHON"
[[ -x "$PYTHON" ]] || exit 2
export PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1 PYTHONPATH="$PROJECT_ROOT"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 BLIS_NUM_THREADS=1
RUNTIME_ROOT="$PROJECT_ROOT/logs/sequential_vaccination_transition/v2_restart/runtime/$TOKEN"
for suffix in tmp cache config data; do
    directory="$RUNTIME_ROOT/$suffix"
    check_path "$directory"
    mkdir -p -- "$directory"
done
export TMPDIR="$RUNTIME_ROOT/tmp" TMP="$RUNTIME_ROOT/tmp" TEMP="$RUNTIME_ROOT/tmp"
export XDG_CACHE_HOME="$RUNTIME_ROOT/cache" XDG_CONFIG_HOME="$RUNTIME_ROOT/config" XDG_DATA_HOME="$RUNTIME_ROOT/data"
export MPLCONFIGDIR="$RUNTIME_ROOT/config"
CONFIG="$PROJECT_ROOT/config/experiments/sequential_vaccination_transition_v2_restart.json"
check_path "$CONFIG"
arguments=(--config "$CONFIG" --stage "$STAGE")
if [[ "$STAGE" == compute ]]; then
    [[ "${SLURM_ARRAY_TASK_ID:-}" =~ ^[0-9]+$ ]] || exit 2
    (( SLURM_ARRAY_TASK_ID < 36 )) || exit 2
    arguments+=(--chunk "$SLURM_ARRAY_TASK_ID")
fi
exec "$PYTHON" -B -m experiments.sequential_vaccination_transition.simple_run "${arguments[@]}"
