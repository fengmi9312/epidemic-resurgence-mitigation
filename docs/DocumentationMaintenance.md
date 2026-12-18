# Documentation Maintenance Contract

This file defines which project records must change when the repository changes.
It is the canonical documentation-update matrix. `AGENTS.md` makes this contract
mandatory for Codex work in this repository.

## Document roles

| Record | Role | Content rule |
|---|---|---|
| `README.md` | Canonical project entry point | Complete but concise current structure, scope, environment, commands, and links |
| `README.zh-CN.md` | Chinese mirror of the project entry point | Must remain semantically synchronized with `README.md` |
| `docs/RepositoryStructure.md` | Canonical Git-visible directory inventory | Every active directory, its responsibility, root entry points, and artifact flow; omit directories ignored in their entirety |
| `docs/ProjectArchitecture.md` | Detailed current-state architecture | Module responsibilities, scientific contracts, data/model/control flow, exploration/analysis/experiment entry points, and scheduling |
| `docs/ReproducibleWorkflow.md` | Operational reproduction guide | Commands, workflow targets, artifact ownership, validation, and execution policy |
| `docs/ServerSubmissionPolicy.md` | Mandatory remote execution policy | Preflight, dependencies, submission handoff, monitoring, completion, synchronization, and accounting |
| Domain README files | Local operating instructions | Details specific to `data_pipeline/`, `tests/`, `exploration_pipeline/`, `analysis_pipeline/`, or `experiments/` |
| `docs/ProjectHistory.md` | Chronological historical record | Material decisions and completed changes; never used as the current specification |
| `docs/MigrationPlan.md` | Remaining refactor work | Open migration targets and completed migration status, not general history |
| `docs/LegacyFuncMigration.md` | Legacy API mapping | Updated only when a legacy mapping or its replacement contract changes |
| `AGENTS.md` | Codex enforcement entry point | Mandatory operating and documentation-maintenance behavior |

Executable code, configuration, and workflow definitions are the behavioral
source of truth. Documentation must be corrected to match them in the same task;
documentation must not be used to justify leaving contradictory implementation
in place.

## Change-to-document matrix

An item marked “required” must be updated in the same change. “If affected” means
the file is updated only when its stated content actually changes. Any addition,
removal, rename, or ownership change of a Git-visible directory also requires
`docs/RepositoryStructure.md`.

| Repository change | README pair | Architecture | Reproducible workflow | Domain README | Project history | AGENTS/policy |
|---|---|---|---|---|---|---|
| Add, remove, rename, archive, or redefine a top-level directory | Required | Required | If artifact or command paths change | If a domain changes | Required | If a lasting rule changes |
| Add, remove, or materially change a public model/NPI/API | If project scope changes | Required | If execution changes | If affected | Required | Usually no |
| Change final-state, optimization, or model-control flow | If project scope changes | Required | If execution changes | If affected | Required | Usually no |
| Add, remove, or change a data source, schema, processed contract, or validation receipt | Required | Required | Required | Required for `data_pipeline/` | Required | If data safety rules change |
| Change `Snakefile`, rules, targets, profiles, or task scheduling | If main commands or scope change | Required | Required | If affected | Required when material | If scheduling rules change |
| Change remote submission, dependency, monitoring, completion, synchronization, or accounting policy | If primary links or commands change | If scheduling flow changes | Required | Required for affected experiment domains | Required | Required |
| Change Python, dependencies, environment manifests, platform compatibility, or accelerator policy | Required | If architecture is affected | Required | If affected | Required when material | If setup/safety rules change |
| Change a command, entry point, required setup step, or path shown to users | Required | If ownership/flow changes | Required | Required where repeated | Required when material | Usually no |
| Change log/output/cache/temp ownership or experiment provenance | Required | Required | Required | Required for affected domains | Required | Required if enforcement changes |
| Promote an exploratory prototype to a formal experiment or add an experiment stage | Required | Required | Required | Required for exploration/analysis/experiments | Required | If execution rules change |
| Retire code, data, a workflow, or a study to `archive/` | Required if active scope changes | Required | If commands/targets change | If affected | Required | If archive policy changes |
| Internal bug fix with no public contract, command, structure, or output change | Usually no | Usually no | No | No | Optional | No |
| Documentation-only wording or formatting correction | Keep mirrors synchronized | If affected | If affected | If affected | No | If the policy itself changes |

## Required Codex workflow

For every repository-changing task, Codex must:

1. Read this file during planning and identify the applicable matrix rows.
2. Inspect the current implementation and affected records before editing.
3. Update all required current-state documents in the same task as the code,
   configuration, workflow, environment, or directory change.
4. Add one concise entry to `docs/ProjectHistory.md` when the change is material.
   Extend an existing entry for the same date and topic instead of creating
   repetitive micro-entries.
5. Keep `README.md` and `README.zh-CN.md` semantically synchronized. Exact
   sentence-by-sentence translation is not required, but facts, commands, paths,
   versions, and status must agree.
6. Verify Markdown links, referenced paths, commands, and statements about the
   active repository. Search for stale old paths after moves or retirements.
7. In the final handoff, list the records updated. If no documentation changed,
   state that the matrix was checked and why no row required an update.

This workflow applies to changes made locally or synchronized from the
authorized server. A remote-only change that affects the shared project contract
must still update the tracked local records before the task is considered
complete.

## Current-state and history boundaries

- `README.md`, `README.zh-CN.md`, `docs/ProjectArchitecture.md`, and
  `docs/ReproducibleWorkflow.md` use present tense and describe only the active
  repository.
- `docs/ProjectHistory.md` explains when and why material changes occurred.
- `archive/` holds retired files but is Git-ignored, so history records must not
  depend on archive contents being present in a fresh clone.
- Do not preserve obsolete instructions in current-state documents merely for
  context. Move the decision summary to project history and remove or clearly
  label the superseded current-state text.

## History entry format

Use newest-first dates in `YYYY-MM-DD` form. Group related work under one topic:

```markdown
## YYYY-MM-DD

### Short decision or outcome

- What changed and why.
- Which durable contract or behavior resulted.
- How the result was verified, when that detail matters for reproducibility.
```

Do not record credentials, host keys, access tokens, private paths outside the
authorized project roots, raw chat transcripts, or transient debugging steps.
