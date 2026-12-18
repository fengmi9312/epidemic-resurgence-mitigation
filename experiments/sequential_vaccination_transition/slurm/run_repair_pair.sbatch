#!/usr/bin/env bash
# submit_repair_pair.py supplies finite requests and the complete paired dependency chain.
set -euo pipefail
PROJECT_ROOT=/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics
[[ "$(realpath -m "$PROJECT_ROOT")" == "$PROJECT_ROOT" ]] || exit 2
cd "$PROJECT_ROOT"
check_path() {
    local resolved
    resolved=$(realpath -m "$1")
    [[ "$resolved" == "$1" && ( "$resolved" == "$PROJECT_ROOT" || "$resolved" == "$PROJECT_ROOT/"* ) ]] || exit 2
}
STAGE=${SEQUENTIAL_REPAIR_STAGE:?Missing stage}
case "$STAGE" in preflight|compute|validate-cells|aggregate|validate-aggregate) ;; *) exit 2 ;; esac
[[ "${SEQUENTIAL_REPAIR_MANIFEST_SHA256:-}" =~ ^[0-9a-f]{64}$ ]] || exit 2
[[ "${SLURM_JOB_NUM_NODES:-0}" == 1 && "${SLURM_NTASKS:-0}" == 1 && -z "${SLURM_ARRAY_TASK_ID:-}" ]] || exit 2
WORKERS=${SEQUENTIAL_REPAIR_WORKERS:?Missing workers}
[[ "$WORKERS" =~ ^[1-9][0-9]*$ && "${SLURM_CPUS_PER_TASK:-}" =~ ^[1-9][0-9]*$ ]] || exit 2
(( WORKERS <= SLURM_CPUS_PER_TASK && WORKERS <= 32 )) || exit 2
TOKEN=${SLURM_JOB_ID:?Missing job ID}
[[ "$TOKEN" =~ ^[0-9]+$ ]] || exit 2
PYTHON="$PROJECT_ROOT/.conda-env/bin/python"
# The existing interpreter may itself resolve to another binary inside the project.
RESOLVED_PYTHON=$(realpath -m "$PYTHON")
[[ "$RESOLVED_PYTHON" == "$PROJECT_ROOT/"* && -x "$PYTHON" ]] || exit 2
export PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1 PYTHONPATH="$PROJECT_ROOT"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 BLIS_NUM_THREADS=1
RUNTIME_ROOT="$PROJECT_ROOT/logs/sequential_vaccination_transition/v2_restart_repair0_12_r1/runtime/$TOKEN"
for suffix in tmp cache config data; do
    directory="$RUNTIME_ROOT/$suffix"
    check_path "$directory"
    mkdir -p -- "$directory"
done
export TMPDIR="$RUNTIME_ROOT/tmp" TMP="$RUNTIME_ROOT/tmp" TEMP="$RUNTIME_ROOT/tmp"
export XDG_CACHE_HOME="$RUNTIME_ROOT/cache" XDG_CONFIG_HOME="$RUNTIME_ROOT/config" XDG_DATA_HOME="$RUNTIME_ROOT/data"
export MPLCONFIGDIR="$RUNTIME_ROOT/config"
CONFIG="$PROJECT_ROOT/config/experiments/sequential_vaccination_transition_v2_restart_repair0_12_r1.json"
MANIFEST="$PROJECT_ROOT/config/experiments/sequential_vaccination_transition_v2_restart_repair0_12_r1.manifest.json"
check_path "$CONFIG"
check_path "$MANIFEST"
arguments=(--config "$CONFIG" --manifest "$MANIFEST" --stage "$STAGE" --workers "$WORKERS" --manifest-sha256 "$SEQUENTIAL_REPAIR_MANIFEST_SHA256")
if [[ "$STAGE" == compute ]]; then
    CHUNK=${SEQUENTIAL_REPAIR_CHUNK:?Missing repair chunk}
    [[ "$CHUNK" == 0 || "$CHUNK" == 12 ]] || exit 2
    arguments+=(--chunk "$CHUNK")
fi
exec "$PYTHON" -B -m experiments.sequential_vaccination_transition.repair_pair_run "${arguments[@]}"
