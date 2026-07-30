# Research Workflow Architecture

This repository is being organized as a reproducible research workflow for
second-wave epidemic dynamics.

The central rule is simple: preserve and maintain the model logic, and make the
surrounding research process explicit through configuration, Snakemake rules,
logs, outputs, and provenance records.

## Current Structure

```text
config/
  project.yaml
  paths.yaml
  resources.yaml
  experiments/        smoke, preflight, and main configs per experiment
  smoke_tests/        infrastructure smoke-test configs
  schemas/

workflow/
  rules/
    data.smk
    experiments.smk
    smoke_tests.smk
    figures.smk
    qc.smk
    reports.smk
    provenance.smk

src/second_wave_dynamics/
  models/             preserved model logic
  data_pipeline/      data acquisition, cleaning, and loading code
  experiments/        scientific modules shared by all run stages
  runtime/            shared execution and metadata helpers

validation/
  smoke_tests/        infrastructure workflow checks
  studies/            legacy diagnostics awaiting reclassification

tests/                pytest software tests
notebooks/            exploratory Jupyter notebooks
outputs/              generated workflow products
logs/                 workflow and runtime logs
docs/                 architecture and reproducibility documentation
manuscript/           writing materials
```

## Management Systems

- Environment management: `environment_setup/environment.yml`, `.conda-env`,
  and `.snakemake-env`.
- Configuration and parameter management: `config/*.yaml`,
  `config/experiments/*.yaml`, and `config/smoke_tests/*.yaml`.
- Workflow management: `Snakefile` and `workflow/rules/*.smk`.
- Model management: durable model code under `src/second_wave_dynamics/models/`.
- Data management: local assets under `data_assets/`, derived outputs under
  `outputs/data/`, and data-building rules under `workflow/rules/data.smk`.
- Experiment management: formal scientific runs under
  `src/second_wave_dynamics/experiments/`, configured by
  `config/experiments/*.yaml`.
- Smoke-test management: experiment smoke parameters live beside preflight and
  main parameters in `config/experiments/*.yaml`; generic orchestration checks
  remain under `validation/smoke_tests/`.
- Validation management: deterministic properties belong in pytest, systematic
  convergence and sensitivity runs belong in configured experiments, and
  interactive inspection belongs in notebooks. `validation/studies/` is legacy.
- Software testing management: pytest tests under `tests/` for function-level
  and interface-level correctness checks.
- Exploration management: Jupyter notebooks under `notebooks/`; reusable logic
  should move back into `src/` and Snakemake.
- Logging management: command and runtime logs under `logs/`, including
  `logs/data_pipeline/` for data acquisition, cleaning, and derived-data
  build steps.
- Output management: generated products under `outputs/`.
- Provenance management: project and run metadata under `outputs/provenance/`
  and per-run `run_metadata.json` files.
- Documentation and writing management: architecture docs under `docs/`, paper
  materials under `manuscript/`.

## Closure Strategy Contract

The model layer exposes independent closure mechanisms through explicit
methods. Each has its own mixin and public model instead of sharing a generic
`closure.py` implementation:

- `_mixins/closure_residence.py` implements `ResidenceClosureMixin`; the public
  `nm_sir_residence_closure` class lives in `sir_residence_closure_model.py`.
  Its `calc_param_from_residence_closure_strategy` method maps a closure vector
  to explicit model parameters. For residence matrix \(R\), normalized effective
  activity-location density \(d\), and location closure vector \(c\), it
  reconstructs contacts as
  \(C(c)=R^\mathsf{T}\operatorname{diag}((1-c)\odot d)R\).
- `_mixins/closure_contact.py` implements `ContactClosureMixin`; the public
  `nm_sir_contact_closure` class lives in `sir_contact_closure_model.py`. Its
  `calc_param_from_contact_closure_strategy` method maps a closure vector to
  explicit model parameters. For a group-indexed closure vector \(c\), it
  transforms the baseline contacts according to
  \(C(c)=D(1-c)C_0D(1-c)\), with
  \(D(1-c)=\operatorname{diag}(1-c)\). Thus each pairwise entry becomes
  \(C_{ij}(c)=(1-c_i)C_{0,ij}(1-c_j)\).
- `_mixins/closure_contact_left.py` implements `LeftContactClosureMixin`; the
  public `nm_sir_left_contact_closure` class lives in
  `sir_left_contact_closure_model.py`. Its
  `calc_param_from_left_contact_closure_strategy` method applies
  \(C(c)=D(1-c)C_0\), equivalently
  \(C(c)=(1-c)[:,\mathrm{None}]\odot C_0\). It therefore scales rows but leaves
  the second matrix index unscaled.

`residence_closure` is the activity-location-density construction used by the
spatial residence model. `contact_closure` is the double-sided direct
group-contact construction, while `left_contact_closure` is its single-sided
row-scaling alternative. The latter is orientation-sensitive: the scientific
meaning of its action depends on what the first matrix index represents.

Optimization-problem and experiment code calls the appropriate
`calc_param_from_*_closure_strategy` method directly, then places the returned
transmission matrix in the phase's `FinalStateParameters`. Numerical optimizer
backends remain outside the model. A time-stepped live simulation that must
mutate model state uses the matching explicit `set_*_closure` /
`clear_*_closure` pair instead.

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

- a module in `src/second_wave_dynamics/experiments/`;
- a config file in `config/experiments/`;
- a Snakemake target in `workflow/rules/experiments.smk`;
- parameters stored in config, not hard-coded in the module;
- smoke, preflight, and main parameter sets in the same experiment config;
- output under `outputs/experiments/<experiment>/<stage>/<parameter_set>/<version>/shard_<index>/` for preflight and main runs;
- `result.xlsx`, `params.yaml`, and `run_metadata.json` in each shard folder.

Experiment smoke tests call the same module and runner but write under
`outputs/smoke_tests/experiments/`. Test-only scientific implementations do not
belong in this layer.

## Smoke-Test Contract

Infrastructure smoke tests verify generic workflow plumbing. They live under
`validation/smoke_tests/` and write to
`outputs/smoke_tests/infrastructure/`. Experiment-level smoke tests use the
formal experiment module and write to `outputs/smoke_tests/experiments/`. The
current `frametest` is an infrastructure check, not a scientific experiment.

## Notebook Contract

Jupyter notebooks are for exploration and inspection. They should not be the
only source of a reproducible result. When a notebook produces reusable logic,
move that logic into `src/`, declare parameters in `config/`, and expose the
step through Snakemake.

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
