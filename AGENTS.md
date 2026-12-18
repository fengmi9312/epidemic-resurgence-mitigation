# AGENTS.md

## File access rules

### Local filesystem

- Local filesystem writes are restricted to this repository root.
- Treat every local path outside this repository root as read-only.
- Do not create, modify, move, rename, or delete files outside this repository.
- Codex may invoke the existing WSL and `papp_cloud` clients to access the
  authorized remote target, but must not install, update, or reconfigure WSL,
  ParaCloud, SSH, or related authentication components.
- If connecting requires login, token refresh, host-key confirmation, credential
  changes, or SSH configuration changes, stop and ask the user to complete that
  step manually.
- Treat these directories inside the local repository as read-only:
  - `AnalysisData/`
  - `AnalysisDataTmp/`
  - `ExperimentalData/`
  - `ExperimentalDataTmp/`
- Files and directories inside the local repository, except for the read-only
  paths listed above, may be modified when required by the task.

### Remote filesystem

- The sole authorized remote target is:
  `t6s009077@bscc-t6`
- Access this target only through the existing `papp_cloud` client.
- The only writable remote root is:
  `/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics`
- Codex may create the authorized remote root if it does not yet exist.
- Codex may create, edit, copy, move, rename, and delete files only inside the
  authorized remote root.
- All remote paths outside the authorized remote root are read-only.
- Reading system information and executing installed system commands outside the
  authorized remote root is allowed when necessary, provided those operations do
  not modify files, accounts, services, configuration, or software installations.
- Do not use `sudo` or attempt to obtain elevated privileges on the remote system.
- Do not install or modify system-wide software, packages, modules, services, or
  scheduler configuration.
- Credentials, SSH configuration, ParaCloud tokens, account configuration, and
  files outside the authorized remote root must never be modified.
- Do not write through a symbolic link if its resolved destination is outside the
  authorized remote root.
- Remote temporary files, caches, environments, logs, generated data, and outputs
  created by project commands must remain inside the authorized remote root.

### Remote path validation

- Before every remote creation, overwrite, deletion, rename, or move, resolve the
  destination with `realpath -m`.
- Verify that the resolved destination is either exactly the authorized remote
  root or is located beneath it.
- Use an exact boundary check. A path that merely begins with a similar string,
  such as:
  `/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics-backup`
  is not inside the authorized remote root.
- For moves, validate both the source and destination.
- For symbolic links, validate the final resolved destination.
- Do not use `$HOME`, `~`, unresolved environment variables, uncontrolled globs,
  or ambiguous relative paths as remote write or deletion targets.
- If the resolved path cannot be verified, do not perform the operation.

## SLURM rules

- Before every `sbatch` submission, read and follow
  `docs/ServerSubmissionPolicy.md`. It is the mandatory submission, dependency,
  handoff, monitoring, accounting, and synchronization policy.
- Codex may submit and monitor SLURM jobs on `t6s009077@bscc-t6`.
- SLURM job scripts, working directories, project environments, logs, outputs,
  checkpoints, and generated files must be located under:
  `/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics`
- Codex may use read-only scheduler inspection commands such as:
  - `squeue`
  - `sacct`
  - `sinfo`
  - `scontrol show`
- Codex may submit jobs with `sbatch` when submission is part of the user's
  requested task.
- Cancelling jobs with `scancel` requires an explicit user request.
- Codex must not modify SLURM partitions, reservations, accounts, priorities,
  limits, cluster configuration, or other users' jobs.
- Before submitting a job, verify that its working directory, output path, error
  path, and any explicitly configured cache or temporary directory remain under
  the authorized remote root.
- Prefer the currently active partition reported by `sinfo`; do not assume that
  an inactive partition can accept jobs.
- Submit all currently knowable stage transitions with scheduler-resident
  dependencies, verify scheduler acceptance once, report the job IDs and log
  paths, and end the active turn. Do not keep a foreground Codex turn open only
  to poll unchanged scheduler state.
- When the user explicitly requires automatic completion or synchronization,
  use a supported background wake/monitor mechanism. If none is available,
  hand off the job IDs and wait for a later user-resumed turn.

## Operating requirements

### Runtime artifact ownership

- Do not create a repository-root `smoke_tests/` directory.
- Data acquisition, preprocessing, and validation logs belong under
  `data_pipeline/logs/`.
- Pytest logs, temporary files, and caches belong under `tests/logs/`,
  `tests/.pytest-tmp/`, and `tests/.pytest_cache/`.
- Formal experiment results and logs belong under repository-root `outputs/`
  and `logs/`.
- Exploratory prototypes, results, and execution logs belong under
  `exploration_pipeline/prototypes/`, `exploration_pipeline/outputs/`, and
  `exploration_pipeline/logs/`.
- Formal-result analysis code, figure-source data, and analysis logs belong
  under `analysis_pipeline/scripts/`, `analysis_pipeline/outputs/`, and
  `analysis_pipeline/logs/`.
- Final curated images belong under repository-root `figures/`; plotting code
  must remain under `analysis_pipeline/scripts/`, not beside rendered images.
- The user-designated temporary screening diagnostics are a narrow exception:
  their plotting code belongs under `analysis_pipeline/script_tmp/` and their
  rendered images under `figures/tmp/`. They do not replace curated figures.
- The project has no independent smoke-test package or workflow tier. Use
  pytest for fast software checks and explicitly named normal parameters for a
  small scientific run.

- Before making any local file edit, verify that the target is inside this
  repository and is not in a read-only directory listed above.
- Before making any remote file change, verify the remote target and resolved
  path according to the remote path validation rules.
- Do not indirectly modify protected locations through temporary copies,
  generated intermediates, formatting tools, cleanup scripts, build steps,
  symlinks, or redirected output.
- Keep remote commands scoped to the authorized project directory. For normal
  project operations, change into the authorized remote root before running the
  command.
- Remote connection checks and read-only system inspection may run outside that
  directory when necessary.
- Before a remote recursive delete, recursive move, or bulk overwrite, report the
  exact resolved target and ensure the action was clearly requested by the user.
- Do not display, copy, record, or transmit passwords, private keys, access tokens,
  or other credentials.
- If a task requires modifying a local read-only path or a remote path outside the
  authorized remote root, stop and inform the user.

## Repository relocation and environment recovery

- If this repository has been moved, copied, renamed, or cloned into a new
  directory, read the environment section of `README.md` and
  `docs/ReproducibleWorkflow.md` before running Python, Jupyter, pytest,
  Snakemake, acquisition, preprocessing, or experiments.
- Project-local Conda prefix environments are path-dependent. Do not assume a
  moved `.conda-env/` or `.snakemake-env/` is valid at its new location.
- On the remote system, project-specific Conda environments, Snakemake
  environments, caches, and temporary directories must be created under the
  authorized remote root.
- Preserve the existing worktree exactly as found. Never use a reset, checkout,
  cleanup, or bulk deletion merely to make a relocated worktree look clean.
- Do not reacquire data, rerun preprocessing, or regenerate experimental outputs
  merely because the repository path changed. First verify whether the ignored
  local assets were copied as described in the migration guide.

## Documentation maintenance

- Before planning any repository-changing task, read
  `docs/DocumentationMaintenance.md` and identify the applicable rows in its
  change-to-document matrix.
- Update every required current-state document in the same task as the code,
  configuration, workflow, environment, or directory change.
- Keep `README.md` and `README.zh-CN.md` semantically synchronized whenever the
  project scope, structure, setup, commands, or status changes.
- Append or extend a dated entry in `docs/ProjectHistory.md` for every material
  change to scientific behavior, public APIs, data contracts, workflow topology,
  environment compatibility, repository structure, or artifact ownership.
- Do not put historical narrative into current-state documents. Keep the root
  README files, `docs/ProjectArchitecture.md`, and
  `docs/ReproducibleWorkflow.md` aligned with the active repository.
- During review, verify documentation links, commands, referenced paths, and
  stale names. In the final handoff, list the records updated; if no records
  changed, state why the maintenance matrix did not require an update.

## Repository change workflow

For every repository change, follow the Plan -> Implement -> Review workflow.

### Plan

- Read the relevant existing code before editing.
- Identify the files that need to change and the intended behavior.
- Check whether the change affects task scheduling, model logic, data flow,
  experiment outputs, documentation, environment setup, or SLURM execution.
- Apply the documentation matrix in `docs/DocumentationMaintenance.md` and add
  every required record to the plan.
- For non-trivial changes, explain the plan before editing.

### Implement

- Keep edits scoped to the requested task.
- Follow existing module boundaries, naming style, and local patterns.
- Prefer the shortest explicit path from scientific inputs to results. For this
  fixed age-closure study, use named functions and small data records instead
  of registries, factories, generic strategy dispatch, or configuration
  dictionaries passed through several layers.
- Preserve the five focused model capabilities as mixins: age-region contacts,
  closure control, screening, pre-vaccination state transformation, and
  epidemic dynamics. Each mixin must own one coherent set of state and behavior;
  screening owns the unit-rate survival profile and its effect on infectious
  duration but never rewrites an existing infection-age history. The
  pre-vaccination mixin owns allocation previews and recorded protected mass,
  while applying the one allowed state-changing allocation remains explicit in
  each concrete model. Keep closure and screening as parallel compositions:
  `AgeRegionClosureModel` assembles contacts, closure, pre-vaccination, and
  dynamics; `AgeRegionScreeningModel` assembles contacts, screening,
  pre-vaccination, and dynamics. Cross-capability coordination belongs in the
  respective concrete model. Do not add forwarding/helper mixins or a deep
  mixin hierarchy.
- Outside those deliberate model capabilities, add an abstraction only when it
  has at least two real callers and makes both callers easier to understand. Do
  not keep forwarding wrappers, compatibility aliases, unused extension points,
  or duplicated result fields without an active consumer.
- Keep responsibilities one-way and visible: epidemiological equations do not
  know about optimizers; optimizers do not know about experiment files;
  experiment modules assemble the two and own serialization and orchestration.
- Name variables and functions with the study's terms (`closure`, phase,
  cumulative final state, objective) so a reader can follow the model without
  decoding framework terminology.
- Keep Python function signatures on one line by default, even when they exceed
  conventional line-length limits. Use a multi-line signature only when the full
  parameter list is exceptionally long or genuinely difficult to read.
- Do not introduce unrelated refactors while solving a focused task.
- Isolate special-case patches behind named functions instead of inserting long
  patch blocks into the main control flow.
- Do not modify local read-only paths listed in this file.
- Do not write outside the authorized remote root.
- Avoid hard-coded machine-specific paths where configuration can be used
  instead.

### Review

- Run the smallest relevant verification, such as import checks, syntax checks,
  unit tests, Snakemake dry runs, or focused script runs.
- Check for hard-coded paths, duplicated logic, unclear side effects, oversized
  functions, unsafe remote paths, and patch logic that should be isolated.
- For SLURM workflows, verify resource requests, partition selection, working
  directories, log paths, output paths, and dependency relationships before
  submission.
- Update `docs/ProjectArchitecture.md` when module responsibilities, experiment
  entry points, data flow, model-control flow, or task-scheduling flow changes,
  and complete every other update required by the documentation matrix.
- If verification cannot be run, state why and describe the remaining risk.
