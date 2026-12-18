#!/usr/bin/env bash
set -euo pipefail
ROOT=/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics
[[ "$(realpath -m "$ROOT")" == "$ROOT" ]] || exit 2
cd "$ROOT"
export PYTHONPATH="$ROOT" PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
exec "$ROOT/.conda-env/bin/python" -B -m experiments.screening_boundary_grid.full_space_submit "$@"
