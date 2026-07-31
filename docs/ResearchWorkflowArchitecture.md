# Research Workflow Architecture

This repository is being organized as a reproducible research workflow for
second-wave epidemic dynamics.

The central rule is simple: preserve and maintain the model logic, and make the
surrounding research process explicit through configuration, Snakemake rules,
domain-owned logs, outputs, and provenance records.

## Current Structure

```text
config/
  project.yaml
  preprocessing/

data_assets/
  raw/
  processed/

data_pipeline/
  acquisition/
  preprocessing/
  validation/
  logs/

workflow/
  rules/
    data.smk

src/                   durable scientific libraries and models
tests/
  logs/                pytest logs
notebooks/
  validation/          exploratory and diagnostic programs
  logs/                notebook execution logs
  outputs/             notebook-generated results
experiments/
  logs/                experiment and scheduler logs
  outputs/             formal experiment results and run provenance
docs/                 architecture and reproducibility documentation
manuscript/           writing materials
```

Repository-root `logs/` and `outputs/` directories are prohibited. Runtime
artifacts stay with the domain that creates them. The project does not maintain
a separate smoke-test package, configuration tier, workflow target, or output
tree.

## Management Systems

- Environment management: `environment_setup/environment.yml`, `.conda-env`,
  and `.snakemake-env`.
- Configuration and parameter management: `config/*.yaml` and focused
  domain-specific configuration subdirectories.
- Workflow management: `Snakefile` and `workflow/rules/*.smk`.
- Model management: durable model code under `src/`.
- Data management: raw and derived scientific assets under `data_assets/`,
  data code under `data_pipeline/`, data logs under `data_pipeline/logs/`, and
  data-building rules under `workflow/rules/data.smk`.
- Experiment management: formal scientific runs under `experiments/`, with
  results under `experiments/outputs/` and logs under `experiments/logs/`.
- Validation management: deterministic properties belong in pytest, systematic
  convergence and sensitivity runs belong in configured experiments, and
  interactive inspection belongs in notebooks.
- Software testing management: pytest tests under `tests/` for function-level
  and interface-level correctness checks; file logs go to `tests/logs/`.
- Exploration management: Jupyter notebooks under `notebooks/`; reusable logic
  should move back into `src/` and Snakemake. Notebook results and logs stay in
  `notebooks/outputs/` and `notebooks/logs/`.
- Provenance management: run metadata stays beside the result it describes,
  normally as `run_metadata.json` inside a notebook or experiment output tree.
- Documentation and writing management: architecture docs under `docs/`, paper
  materials under `manuscript/`.

## Retained NPI Strategy Contract

The public model surface contains exactly two active NPI mechanisms in addition
to the open baseline `nm_sir`:

- `nm_sir_age_region_closure` selects one age-contact region and exposes four
  setting controls in the fixed order `home`, `school`, `work`, `other`. Its
  `calc_param_from_age_region_closure_strategy` method constructs
  \(M(c)=\sum_s(1-c_s)M^{(s)}\) and returns the complete contact-rate, contact
  kernel, and transmission-matrix mapping. Live simulations use
  `set_age_region_closure` and `clear_age_region_closure`.
- `nm_sir_age_region_screening` exposes continuous age-group screening and
  isolation. It changes effective infectiousness through the screening
  survival kernel while preserving the open contact matrices.

The former residence-density, double-sided direct-contact, and left-sided
direct-contact closure models are preserved only under
`archive/retired_closure_strategies_20260801/`; active code must not import
them. Optimization-problem and experiment code calls one of the two retained
NPI parameter mappings directly and places the returned values in the phase's
`FinalStateParameters`. Numerical optimizer backends remain outside the model.

Before an empirical age-contact matrix is used, its orientation and units must
be reconciled with the model's transmission convention. The current model
applies the contacted-group population weight \(p_j\), i.e.
`totmat = k * contacts * populations[None, :]`. Published age-contact matrices
are often reported as per-person contact rates and may already include the
population structure. Applying \(p_j\) again without converting that matrix to
the model's mixing-kernel convention can double count population weighting.

## Final-State Phase Contract

Final-state calculations keep population state separate from the transmission
environment:

- `EpidemicState` contains only `total`, `susceptible`, and `removed`.
- `FinalStateParameters` contains `transmission_matrix`,
  `effective_infectiousness`, and `memory_term` for exactly one phase.
- An NPI constructs a complete phase parameter object and may change any subset
  of those three parameters. Final-state prediction therefore does not assume
  that every intervention acts only through the transmission matrix.

Predictors receive one initial state and an ordered parameter object for every
phase. When two phases are separated by a terminal epidemic state, the next
state carries forward only the updated susceptible and removed populations.
No infection-age memory survives that boundary, so all later terminal-separated
phases use a zero `memory_term`.

A reopening phase is constructed from the open baseline, not from the
controlled phase: it reuses the open `transmission_matrix` and open
`effective_infectiousness`, while replacing the open phase's initial-history
memory with zero. This rule must remain explicit in experiment/problem
construction so that a controlled infectiousness value or stale first-phase
memory cannot leak into reopening.

```mermaid
flowchart LR
    State0["EpidemicState: total, susceptible, removed"] --> Phase1["controlled FinalStateParameters"]
    Open["open T and effective infectiousness"] --> NPI["NPI may modify T, effective infectiousness, and/or memory"]
    NPI --> Phase1
    Phase1 --> Terminal["terminal cumulative state"]
    Terminal --> State1["next EpidemicState: updated susceptible and removed"]
    Open --> Reopen["reopened FinalStateParameters"]
    Zero["memory = 0"] --> Reopen
    State1 --> Phase2["reopened final-state prediction"]
    Reopen --> Phase2
```

## Formal Experiment Contract

A formal experiment should have:

- an entry point under `experiments/`, with reusable scientific logic under
  `src/`;
- a config file in `config/experiments/`;
- a Snakemake target in `workflow/rules/experiments.smk`;
- parameters stored in config, not hard-coded in the module;
- an optional small explicit validation parameter set plus preflight and main
  parameter sets in the same experiment config;
- output under `experiments/outputs/<experiment>/<stage>/<parameter_set>/<version>/shard_<index>/`;
- logs under `experiments/logs/<experiment>/<stage>/<parameter_set>/<version>/`;
- `result.xlsx`, `params.yaml`, and `run_metadata.json` in each shard folder.

Fast software validation belongs in pytest. A small scientific run, when
needed, is an ordinary explicitly named experiment configuration rather than a
separate workflow tier.

## Notebook Contract

Jupyter notebooks are for exploration and inspection. They should not be the
only source of a reproducible result. When a notebook produces reusable logic,
move that logic into `src/`, declare parameters in `config/`, and expose the
step through Snakemake. Generated results belong in `notebooks/outputs/`, and
captured stdout/stderr or launcher logs belong in `notebooks/logs/`.

## Test Contract

Pytest tests under `tests/` check software behavior. They should be fast,
deterministic, and independent of large external datasets. Model tests use
small synthetic arrays to verify state updates and control parameterization;
final-state prediction and gradients are tested through external APIs with an
explicit state-only `EpidemicState` and ordered, complete
`FinalStateParameters` phases. Tests must verify that an NPI can differentiate
through each phase parameter and that terminal-separated reopening reuses the
open transmission and infectiousness parameters with zero memory. Scientific
optimization problems and generic numerical optimizer backends are tested as
separate layers.
