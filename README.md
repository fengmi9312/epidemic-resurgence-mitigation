# Analysis of Second-Wave Dynamics

This repository is being organized as a reproducible research workflow. The
current implementation covers data preprocessing plus reusable function and
model testing; formal smoke runs and experiments are future stages.

Durable scientific code lives under `src/models/`, `src/final_state/`,
`src/prevaccination/`, `src/optimizers/`, `src/epidemiology/`, and
`src/data_loaders/`. Stateful models, feature-specific scientific calculations,
optimization-problem construction, and numerical optimizer backends have explicit
boundaries.
Workflow infrastructure around them is managed with Snakemake and configuration
files.

For the current architecture, see
[`docs/ProjectArchitecture.md`](docs/ProjectArchitecture.md). The legacy utility
migration is recorded in
[`docs/LegacyFuncMigration.md`](docs/LegacyFuncMigration.md).
