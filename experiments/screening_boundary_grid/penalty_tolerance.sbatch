#!/usr/bin/env bash
set -euo pipefail
ROOT=/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics
checked() {
    local destination
    destination="$(realpath -m "$1")"
    [[ "$destination" == "$1" && ( "$destination" == "$ROOT" || "$destination" == "$ROOT/"* ) ]] || exit 2
    printf '%s\n' "$destination"
}
cd "$(checked "$ROOT")"
token="${SLURM_JOB_ID}_${SLURM_ARRAY_TASK_ID:-0}"
runtime="$ROOT/logs/screening_boundary_grid/v6_penalty_tolerances_v1/runtime/$token"
for directory in tmp cache config data; do
    mkdir -p -- "$(checked "$runtime/$directory")"
done
export TMPDIR="$runtime/tmp" TMP="$runtime/tmp" TEMP="$runtime/tmp"
export XDG_CACHE_HOME="$runtime/cache" XDG_CONFIG_HOME="$runtime/config" XDG_DATA_HOME="$runtime/data"
export PYTHONPATH="$ROOT" PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
exec "$ROOT/.conda-env/bin/python" -B -m experiments.screening_boundary_grid.penalty_tolerances \
    --stage "$1" --workers "${SLURM_CPUS_PER_TASK}" --chunk-count "$2" --chunk-index "${SLURM_ARRAY_TASK_ID:-0}"
