#!/usr/bin/env bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=96
#SBATCH --mem=375G
#SBATCH --exclusive
#SBATCH --partition=v6_384
#SBATCH --time=12:00:00
#SBATCH --job-name=fnoc-compute
#SBATCH --chdir=/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics

set -euo pipefail
ROOT=/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics
[[ "$(realpath -m "$ROOT")" == "$ROOT" ]] || exit 2
cd "$ROOT"
VERSION="${FNOC_VERSION:?FNOC_VERSION is required}"
case "$VERSION" in v5|v6|v7) ;; *) exit 2 ;; esac
CHUNK_COUNT="${FNOC_CHUNK_COUNT:?FNOC_CHUNK_COUNT is required}"
CHUNK_INDEX="${SLURM_ARRAY_TASK_ID:?SLURM_ARRAY_TASK_ID is required}"
[[ "$CHUNK_COUNT" =~ ^[1-9][0-9]*$ && "$CHUNK_INDEX" =~ ^[0-9]+$ ]] || exit 2
(( CHUNK_COUNT <= 20 && CHUNK_INDEX < CHUNK_COUNT )) || exit 2
[[ "${SLURM_CPUS_PER_TASK:-}" == 96 && "${SLURM_NTASKS:-}" == 1 && "${SLURM_JOB_NUM_NODES:-}" == 1 ]] || exit 2
PYTHON="$ROOT/.conda-env/bin/python"
[[ -x "$PYTHON" ]] || exit 2
[[ "$(realpath -m "$PYTHON")" == "$ROOT/"* ]] || exit 2
TOKEN="${SLURM_ARRAY_JOB_ID:?}_${CHUNK_INDEX}"
OUTPUT="$ROOT/outputs/free_npi_on_screening_continuations/$VERSION"
LOG="$ROOT/logs/free_npi_on_screening_continuations/$VERSION"
TMPDIR="$ROOT/.tmp/free_npi_on_screening_continuations/$VERSION/$TOKEN"
XDG_CACHE_HOME="$ROOT/.cache/free_npi_on_screening_continuations/$VERSION/$TOKEN"
XDG_CONFIG_HOME="$ROOT/.config/free_npi_on_screening_continuations/$VERSION/$TOKEN"
XDG_DATA_HOME="$ROOT/.local/share/free_npi_on_screening_continuations/$VERSION/$TOKEN"
for target in "$OUTPUT" "$OUTPUT/cells" "$LOG" "$LOG/slurm" "$TMPDIR" "$XDG_CACHE_HOME" "$XDG_CONFIG_HOME" "$XDG_DATA_HOME"; do
    resolved="$(realpath -m "$target")"
    [[ "$resolved" == "$ROOT/"* ]] || { echo "Write path escapes authorized root: $resolved" >&2; exit 2; }
done
mkdir -p "$OUTPUT" "$LOG" "$TMPDIR" "$XDG_CACHE_HOME" "$XDG_CONFIG_HOME" "$XDG_DATA_HOME"
export PYTHONPATH="$ROOT" PYTHONDONTWRITEBYTECODE=1 TMPDIR XDG_CACHE_HOME XDG_CONFIG_HOME XDG_DATA_HOME
export TMP="$TMPDIR" TEMP="$TMPDIR"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
exec "$PYTHON" -B -m experiments.free_npi_on_screening_continuations.run --version "$VERSION" --stage compute --chunk-index "$CHUNK_INDEX" --chunk-count "$CHUNK_COUNT" --workers 96
