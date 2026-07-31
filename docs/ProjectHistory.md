# Project History

This file records material decisions and completed changes to the project. It
is a historical record, not the source of truth for the current repository.
Current structure and behavior are documented in the root `README.md` and
`docs/ProjectArchitecture.md`.

Entries are newest first. They summarize intent, resulting contracts, and
verification rather than reproducing command transcripts or chat history.

## 2026-08-01

### Established documentation governance

- Expanded `README.md` and `README.zh-CN.md` into complete current-project entry
  points covering scientific scope, active data, module ownership, environments,
  commands, and artifact locations.
- Added this project history and `docs/DocumentationMaintenance.md`.
- Connected the documentation update matrix to `AGENTS.md`, so future Codex
  changes must assess and update affected records in the same task.

### Retired the repository-level scripts layer

- Archived the former `scripts/` directory locally as
  `archive/scripts_20260801/`.
- The archived shard merger was notebook-specific and did not justify a generic
  active script layer.
- Updated the architecture to state that the project has no active root-level
  `scripts/` directory.

### Made runtime artifacts domain-owned

- Retired repository-root `logs/` and `outputs/` directories.
- Assigned data logs to `data_pipeline/logs/`, pytest logs and temporary state
  to `tests/`, notebook logs/results to `notebooks/logs/` and
  `notebooks/outputs/`, and formal experiment artifacts to
  `experiments/logs/` and `experiments/outputs/`.
- Removed the independent `smoke_tests/` package and workflow tier. Fast
  software checks now belong in pytest; small scientific runs use ordinary,
  explicitly named notebook or experiment parameters.
- Added repository-layout regression tests for the domain-owned artifact roots.

### Consolidated the active NPI model surface

- Retained the open `nm_sir` baseline plus exactly two controlled model
  families: age-region setting closure and age-group screening.
- Archived residence-density, double-sided contact, and left-sided contact
  closure implementations, their focused tests, and dependent validation
  notebooks under `archive/retired_closure_strategies_20260801/`.
- Kept reusable closure and screening calculations separate from numerical
  optimizer backends and formal study entry points.

### Added mortality and YLL data contracts

- Added pinned Levin et al. (2020) IFR acquisition, preprocessing, metadata, and
  independent validation.
- Added 2019 life-expectancy acquisition from WHO, Taiwan MOI, and Hong Kong
  C&SD, including explicit official-source fallbacks and provenance.
- Added processing for country life-expectancy anchors, WPP-compatible age
  weights, eight model-age YLL weights, and expected YLL per infection/death.
- Integrated IFR and life-expectancy/YLL products into the active Snakemake
  preprocessing and validation DAG.

### Aligned local and server analysis environments

- Standardized the local and server-compatible manifests on Python 3.13.14 and
  the same pinned analysis dependency set.
- Kept PyTorch 2.6.0 as CPU wheels in the shared compatibility environment.
- Kept Snakemake isolated in its own project-local environment; the verified
  local workflow version is 9.22.0.

## 2026-07-31

### Reduced the active data scope to age-based inputs

- Retired spatial city/province contact acquisition, preprocessing,
  configuration, tests, workflow rules, and generated artifacts to
  `archive/spatial_contacts_20260731/`.
- Kept only age contacts, age populations, IFR, and the subsequently added life
  expectancy/YLL inputs in the active data surface.
- Re-established raw and processed age contact/population and IFR products
  through the maintained acquisition and preprocessing code paths rather than
  treating manually retained files as authoritative.

### Established the active age-region data contract

- Pinned Prem et al. (2017) setting-specific contact workbooks and WPP 2019
  population-by-age inputs.
- Defined the active v3 catalogue as 150 aligned regions, four settings, and
  eight age groups, while retaining published-derived and reciprocal contact
  variants with metadata and validation receipts.

## Earlier foundation

- Split the former mixed public utility surface into explicit packages for
  epidemiology, final-state prediction, optimization, model behavior, data
  loading, and shared support code.
- Recorded legacy-to-current API mappings and intentional contract improvements
  in `docs/LegacyFuncMigration.md`.
- Established Snakemake as the outer controller for configured data products and
  pytest as the software-correctness layer.

## Recording future changes

Follow `docs/DocumentationMaintenance.md`. Add a dated entry for material
changes to scientific behavior, public APIs, data contracts, workflow topology,
environment compatibility, repository structure, or artifact ownership. Routine
formatting, comment-only edits, and internal fixes with no durable project-level
effect do not need a history entry.
