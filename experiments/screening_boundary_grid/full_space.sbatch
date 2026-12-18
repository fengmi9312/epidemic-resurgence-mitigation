#!/usr/bin/env bash
set -euo pipefail
ROOT=/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics
checked() {
    local destination
    destination="$(realpath -m "$1")"
    [[ "$destination" == "$ROOT" || "$destination" == "$ROOT/"* ]] || exit 2
    printf '%s\n' "$destination"
}
[[ "$(realpath -m "$ROOT")" == "$ROOT" ]] || exit 2
cd "$ROOT"
STAGE="$1"
MANIFEST="$2"
CHUNKS="$3"
TOKEN="${SLURM_ARRAY_JOB_ID:-${SLURM_JOB_ID}}_${SLURM_ARRAY_TASK_ID:-0}"
RUNTIME="$ROOT/logs/screening_boundary_grid/v6_r0_3_full_space_v1/runtime/$TOKEN"
for NAME in tmp cache config data; do
    DESTINATION="$(checked "$RUNTIME/$NAME")"
    mkdir -p -- "$DESTINATION"
done
export TMPDIR="$RUNTIME/tmp" TMP="$RUNTIME/tmp" TEMP="$RUNTIME/tmp"
export XDG_CACHE_HOME="$RUNTIME/cache" XDG_CONFIG_HOME="$RUNTIME/config" XDG_DATA_HOME="$RUNTIME/data"
export PYTHONPATH="$ROOT" PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
exec "$ROOT/.conda-env/bin/python" -B -m experiments.screening_boundary_grid.full_space \
    --stage "$STAGE" --manifest "$MANIFEST" --workers "${SLURM_CPUS_PER_TASK}" \
    --chunk-count "$CHUNKS" --chunk-index "${SLURM_ARRAY_TASK_ID:-0}"
