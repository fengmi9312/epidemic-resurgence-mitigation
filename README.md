# Containment of Second-Wave Dynamics

[中文说明](README.zh-CN.md)

This repository is a reproducible research project for studying how first-wave
non-pharmaceutical interventions (NPIs), reopening, screening, vaccination, and
buffer interventions affect later epidemic burden. The active implementation
combines age-structured contact data, non-Markovian SIR dynamics, multistage
final-state prediction, and constrained policy optimization.

## Current status

The project currently provides:

- reproducible acquisition, preprocessing, and validation for age contacts,
  age populations, infection fatality rates (IFR), and 2019 life expectancy/YLL
  weights;
- reusable epidemic, final-state, intervention, and optimization code under
  `src/`;
- exactly two active NPI families beyond the open baseline model:
  setting-specific age-region closure and age-group screening;
- pytest coverage for reusable software and focused scientific contracts;
- exploratory and validation studies under `notebooks/validation/`;
- empty domain-owned roots for future formal experiments.

Formal experiment entry points have not yet been promoted from notebooks into
`experiments/`. There is no active repository-level `scripts/` layer and no
independent smoke-test package or workflow tier.

## Scientific scope

The open baseline is the non-Markovian `nm_sir` model. The retained controlled
models are:

- `nm_sir_age_region_closure`: selects one region and applies four controls to
  its home, school, work, and other age-contact matrices;
- `nm_sir_age_region_screening`: applies group-specific screening and effective
  isolation while retaining the same age-contact input contract.

The stateless final-state layer supports terminal-separated intervention
phases, including controlled first waves, vaccination or buffer phases, and
complete reopening. The current analyses compare infections, deaths, and years
of life lost (YLL), with solver-independent optimization problems and explicit
numerical backends.

## Active data products

| Product | Sources | Active output |
|---|---|---|
| Age contacts and populations | Prem et al. (2017) setting matrices and WPP 2019 population-by-age data | `data_assets/processed/age_region_mixing_inputs/` |
| Infection fatality rate | Levin et al. (2020) full-text XML and published age metaregression | `data_assets/processed/infection_fatality_rate/` |
| Life expectancy and YLL | WHO 2019 life tables, Taiwan MOI, Hong Kong C&SD, WPP populations, and processed IFR | `data_assets/processed/life_expectancy/` |

The active age-region catalogue contains 150 aligned regions. Its current v3
contract aggregates the source data to eight age groups while preserving four
contact settings and both published-derived and population-reciprocal contact
variants. Raw and processed data are generated assets, are ignored by Git, and
must not be edited manually.

Live acquisition is deliberately outside the default Snakemake DAG. Acquisition
publishes pinned source snapshots with hashes and provenance; preprocessing
consumes those snapshots without silently replacing them.

## Repository structure

```text
Containment-of-Second-Wave-Dynamics/
├── config/                    project and preprocessing configuration
│   └── preprocessing/         age contacts/population, IFR, and life/YLL YAML
├── data_assets/               ignored raw and processed scientific data
│   ├── raw/
│   └── processed/
├── data_pipeline/
│   ├── acquisition/           explicit external-source download commands
│   ├── preprocessing/         deterministic scientific data builders
│   ├── validation/            independent data-product validators
│   └── logs/                  acquisition/preprocessing/validation logs
├── docs/                      architecture, workflow, history, and doc policy
├── environment_setup/         pinned local and server analysis environments
├── experiments/
│   ├── logs/                  future formal-run and scheduler logs
│   └── outputs/               future formal results and run provenance
├── figures/                   reserved curated figure area; currently empty
├── manuscript/                main text and supplementary material
├── notebooks/
│   ├── validation/            exploratory and diagnostic study programs
│   ├── logs/                  notebook execution logs
│   └── outputs/               notebook-owned results
├── reports/                   human-authored progress reports
├── src/                       reusable scientific implementation
│   ├── age_region_closure/    closure calculations and problem construction
│   ├── data_loaders/          validated scientific data loaders
│   ├── epidemiology/          stateless epidemiological calculations
│   ├── final_state/           multistage terminal-state prediction
│   ├── models/                stateful open, closure, and screening models
│   ├── optimizers/            problem contracts and numerical backends
│   ├── prevaccination/        vaccination calculations and problems
│   ├── screening/             screening calculations and problems
│   └── support/               shared numerical and utility code
├── tests/                     pytest checks, logs, cache, and temporary files
├── workflow/                  Snakemake rules and execution profiles
├── AGENTS.md                  mandatory Codex operating rules
├── Snakefile                  active data-product workflow entry point
└── pytest.ini                 test and test-artifact configuration
```

Historical implementations and source snapshots are kept locally under
`archive/`. That directory is ignored by Git, is not an import source, and is
not an active workflow layer. In particular, the former generic `scripts/`
directory has been retired to `archive/scripts_20260801/`.

The repository root must not contain shared `logs/`, `outputs/`, `scripts/`, or
`smoke_tests/` directories. Runtime artifacts belong to the domain that creates
them.

## Environment

The analysis environment is pinned by:

- `environment_setup/environment.yml` for the local workspace;
- `environment_setup/environment.server.yml` for the compatible server
  environment.

Both currently specify Python 3.13.14 and the same analysis dependency set,
including PyTorch 2.6.0 CPU wheels. The CPU build is intentional for the
currently shared compatibility environment. Snakemake is isolated from the
analysis environment; the currently installed workflow environment uses
Snakemake 9.22.0.

To recreate the local analysis environment from the repository root:

```powershell
conda env create --prefix ./.conda-env --file environment_setup/environment.yml
```

To recreate the server-compatible analysis environment, use the same
repository-local prefix with `environment.server.yml`. To recreate the separate
workflow environment:

```powershell
conda create --prefix ./.snakemake-env -c conda-forge -c bioconda snakemake=9.22.0
```

Project-local Conda prefixes are path-dependent. After moving or cloning the
repository, recreate the environments instead of assuming copied prefix
directories remain valid.

## Reproducing the data workflow

Run acquisition explicitly when raw data are absent:

```powershell
.\.conda-env\python.exe -m data_pipeline.acquisition.acquire_age_region_inputs
.\.conda-env\python.exe -m data_pipeline.acquisition.acquire_infection_fatality_rate
.\.conda-env\python.exe -m data_pipeline.acquisition.acquire_life_expectancy
```

Preview the configured DAG:

```powershell
.\.snakemake-env\Scripts\snakemake.exe --dry-run --workflow-profile workflow/profiles/local
```

Build and validate every configured data product:

```powershell
.\.snakemake-env\Scripts\snakemake.exe --workflow-profile workflow/profiles/local
```

Build only the three preprocessing chains:

```powershell
.\.snakemake-env\Scripts\snakemake.exe --workflow-profile workflow/profiles/local preprocessing
```

The default DAG covers the age-region catalogue, IFR curves, and life
expectancy/YLL weights. Data-rule logs are written under `data_pipeline/logs/`.

## Tests

```powershell
.\.conda-env\python.exe -m pytest -q
```

Pytest writes its log, temporary files, and cache below `tests/`. Fast software
checks belong in pytest. A small scientific run should use a clearly named
normal notebook or experiment parameter set rather than a separate smoke-test
framework.

## Notebooks and experiments

`notebooks/validation/` contains the active exploratory and diagnostic studies.
Their results and execution logs must stay under `notebooks/outputs/` and
`notebooks/logs/`. Reusable logic should be promoted into `src/`, parameters
into `config/`, and reproducible orchestration into Snakemake.

Formal studies belong under `experiments/`; their results, resolved parameters,
run metadata, and scheduler logs belong under `experiments/outputs/` and
`experiments/logs/`. The project does not yet expose a formal experiment entry
point.

## Runtime artifact ownership

| Owner | Logs | Outputs |
|---|---|---|
| Data pipeline | `data_pipeline/logs/` | scientific datasets under `data_assets/` |
| Tests | `tests/logs/` | pytest cache and temporary files under `tests/` |
| Notebooks | `notebooks/logs/` | `notebooks/outputs/` |
| Experiments | `experiments/logs/` | `experiments/outputs/` |

## Documentation map

- [`docs/ProjectArchitecture.md`](docs/ProjectArchitecture.md): detailed current
  architecture, scientific contracts, data flow, and notebook responsibilities.
- [`docs/ReproducibleWorkflow.md`](docs/ReproducibleWorkflow.md): executable
  commands and artifact conventions.
- [`docs/ProjectHistory.md`](docs/ProjectHistory.md): chronological record of
  material project decisions and completed refactors.
- [`docs/DocumentationMaintenance.md`](docs/DocumentationMaintenance.md): rules
  mapping repository changes to documents that must be updated in the same task.
- [`docs/LegacyFuncMigration.md`](docs/LegacyFuncMigration.md): mapping from the
  former mixed utility API to the current modules.

`README.md` and `README.zh-CN.md` describe the current project, not its history.
The detailed architecture is also a current-state document. Historical decisions
belong in `docs/ProjectHistory.md`; superseded implementations belong in the
ignored local `archive/` tree.
