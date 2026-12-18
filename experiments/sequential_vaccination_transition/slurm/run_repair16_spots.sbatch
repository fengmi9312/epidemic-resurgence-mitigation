#!/usr/bin/env bash
# submit_repair16_spots.py supplies finite resources and the complete held graph.
set -euo pipefail
PROJECT_ROOT=/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics
[[ "$(realpath -m "$PROJECT_ROOT")" == "$PROJECT_ROOT" ]] || exit 2
cd "$PROJECT_ROOT"
check_path() {
    local resolved
    resolved=$(realpath -m "$1")
    [[ "$resolved" == "$1" && ( "$resolved" == "$PROJECT_ROOT" || "$resolved" == "$PROJECT_ROOT/"* ) ]] || exit 2
}
STAGE=${SEQUENTIAL_SPOT_STAGE:?Missing stage}
case "$STAGE" in preflight|search|freeze-search|propagate|freeze-propagate|audit|validate) ;; *) exit 2 ;; esac
[[ "${SEQUENTIAL_SPOT_MANIFEST_SHA256:-}" =~ ^[0-9a-f]{64}$ ]] || exit 2
[[ "${SLURM_JOB_NUM_NODES:-0}" == 1 && "${SLURM_NTASKS:-0}" == 1 ]] || exit 2
WORKERS=${SEQUENTIAL_SPOT_WORKERS:?Missing workers}
[[ "$WORKERS" =~ ^[1-9][0-9]*$ && "${SLURM_CPUS_PER_TASK:-}" =~ ^[1-9][0-9]*$ ]] || exit 2
(( WORKERS <= SLURM_CPUS_PER_TASK && WORKERS <= 48 )) || exit 2
case "$STAGE" in
  search|propagate|audit)
    [[ "${SLURM_ARRAY_TASK_ID:-}" =~ ^[0-9]+$ ]] || exit 2
    (( SLURM_ARRAY_TASK_ID < 12 )) || exit 2
    TOKEN=${SLURM_JOB_ID:?}_${SLURM_ARRAY_TASK_ID}
    ;;
  *)
    [[ -z "${SLURM_ARRAY_TASK_ID:-}" ]] || exit 2
    TOKEN=${SLURM_JOB_ID:?}_serial
    ;;
esac
[[ "$TOKEN" =~ ^[0-9]+_([0-9]+|serial)$ ]] || exit 2
PYTHON="$PROJECT_ROOT/.conda-env/bin/python"
RESOLVED_PYTHON=$(realpath -m "$PYTHON")
[[ "$RESOLVED_PYTHON" == "$PROJECT_ROOT/"* && -x "$PYTHON" ]] || exit 2
export PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1 PYTHONPATH="$PROJECT_ROOT"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 BLIS_NUM_THREADS=1
RUNTIME_ROOT="$PROJECT_ROOT/logs/sequential_vaccination_transition/v2_restart_repair16_spots_r1/runtime/$TOKEN"
for suffix in tmp cache config data; do
    directory="$RUNTIME_ROOT/$suffix"
    check_path "$directory"
    mkdir -p -- "$directory"
done
export TMPDIR="$RUNTIME_ROOT/tmp" TMP="$RUNTIME_ROOT/tmp" TEMP="$RUNTIME_ROOT/tmp"
export XDG_CACHE_HOME="$RUNTIME_ROOT/cache" XDG_CONFIG_HOME="$RUNTIME_ROOT/config" XDG_DATA_HOME="$RUNTIME_ROOT/data"
export MPLCONFIGDIR="$RUNTIME_ROOT/config"
CONFIG="$PROJECT_ROOT/config/experiments/sequential_vaccination_transition_v2_restart_repair16_spots_r1.json"
MANIFEST="$PROJECT_ROOT/config/experiments/sequential_vaccination_transition_v2_restart_repair16_spots_r1.manifest.json"
check_path "$CONFIG"
check_path "$MANIFEST"
arguments=(--config "$CONFIG" --manifest "$MANIFEST" --stage "$STAGE" --workers "$WORKERS" --manifest-sha256 "$SEQUENTIAL_SPOT_MANIFEST_SHA256")
case "$STAGE" in search|propagate|audit) arguments+=(--shard "$SLURM_ARRAY_TASK_ID") ;; esac
exec "$PYTHON" -B -m experiments.sequential_vaccination_transition.repair16_spots_run "${arguments[@]}"
