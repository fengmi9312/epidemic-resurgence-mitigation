# AGENTS.md

## File access rules

- **Absolute repository boundary:** Codex must never write to or modify anything
  outside this repository root. This prohibition is permanent for all work on
  this project and applies without exception to files, directories, metadata,
  temporary files, caches, logs, generated outputs, tool state, and build
  artifacts. Any operation that could write outside the repository must not be
  run; use a writable, non-read-only path inside the repository instead.
- This file is the project-level Codex rule source for this repository. Codex
  must apply these filesystem restrictions before reading, writing, formatting,
  running cleanup commands, or generating outputs with tools.
- Treat every file outside this repository root as read-only. Do not write, move,
  delete, rename, or otherwise modify files outside the project.
- Treat these directories inside the repository as read-only. Do not write, move,
  delete, rename, format, regenerate, or otherwise modify files under them:
  - `AnalysisData/`
  - `AnalysisDataTmp/`
  - `ExperimentalData/`
  - `ExperimentalDataTmp/`
  - `Figure/`
- Files and directories inside the repository, except for the read-only paths
  listed above, may be modified when required by the task.

## Operating requirements

- Before making any file edit, verify that the target path is not in a read-only
  location listed above.
- Do not indirectly modify read-only locations through temporary copies,
  generated intermediates, formatting tools, cleanup scripts, or build steps.
- If a task appears to require changing data, experimental outputs, or figures in
  a read-only location, explain the need to the user and ask for explicit
  permission before proceeding.

## Repository relocation and environment recovery

- If this repository has been moved, copied, renamed, or cloned into a new
  directory, read `environment_setup/README.md` before running Python,
  Jupyter, pytest, Snakemake, acquisition, preprocessing, or experiments.
- Project-local Conda prefix environments are path-dependent. Do not assume a
  moved `.conda-env/` or `.snakemake-env/` is valid at its new location.
- Preserve the existing worktree exactly as found. In particular, never use a
  reset, checkout, cleanup, or bulk deletion to make a relocated worktree look
  clean.
- Do not reacquire data, rerun preprocessing, or regenerate experimental
  outputs merely because the repository path changed. First verify whether the
  ignored local assets were copied as described in the migration guide.

## Code change workflow

For every code change, follow the Plan -> Implement -> Review workflow.

### Plan

- Read the relevant existing code before editing.
- Identify the files that need to change and the intended behavior.
- Check whether the change affects task scheduling, model logic, data flow,
  experiment outputs, documentation, or environment setup.
- For non-trivial changes, explain the plan before editing.

### Implement

- Keep edits scoped to the requested task.
- Follow existing module boundaries, naming style, and local patterns.
- Keep Python function signatures on one line by default, even when they exceed
  conventional line-length limits. Use a multi-line signature only when the
  full parameter list is exceptionally long or genuinely difficult to read.
- Do not introduce unrelated refactors while solving a focused task.
- Isolate special-case patches behind named functions instead of inserting long
  patch blocks into the main control flow.
- Do not modify read-only paths listed in this file.

### Review

- Run the smallest relevant verification, such as import checks, syntax checks,
  unit tests, or a focused script run.
- Check for hard-coded paths, duplicated logic, unclear side effects, oversized
  functions, and patch logic that should be isolated.
- Update `Docs/ProjectArchitecture.md` when module responsibilities, experiment
  entry points, data flow, model-control flow, or task-scheduling flow changes.
- If verification cannot be run, state why and describe the remaining risk.
