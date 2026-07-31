# Reproducible Workflow

The project uses Snakemake as the outer controller for configured data products
and pytest for software correctness checks.

## Main commands

Preview the active data DAG without executing jobs:

```powershell
.\.snakemake-env\Scripts\snakemake.exe --dry-run --workflow-profile workflow/profiles/local
```

Build and validate all configured data products:

```powershell
.\.snakemake-env\Scripts\snakemake.exe --workflow-profile workflow/profiles/local
```

Run one focused data target:

```powershell
.\.snakemake-env\Scripts\snakemake.exe --workflow-profile workflow/profiles/local life_expectancy_preprocessing
```

Run software tests:

```powershell
.\.conda-env\python.exe -m pytest -q
```

Pytest writes its file log to `tests/logs/pytest.log`. Data-rule logs are under
`data_pipeline/logs/`.

## Artifact ownership

```text
data_pipeline/logs/       data acquisition, preprocessing, and validation logs
tests/logs/               pytest logs
notebooks/logs/           notebook launcher and execution logs
notebooks/outputs/        exploratory and diagnostic notebook results
experiments/logs/         formal experiment and scheduler logs
experiments/outputs/      formal experiment results and per-run provenance
```

Repository-root `logs/` and `outputs/` paths are invalid. A run should write
only inside its owning domain. Formal experiment runs should use:

```text
experiments/outputs/<experiment>/<stage>/<parameter_set>/<version>/shard_<index>/
experiments/logs/<experiment>/<stage>/<parameter_set>/<version>/
```

Each experiment run directory should contain the result, its resolved
parameters, and `run_metadata.json`.

## Validation policy

The project has no separate smoke-test workflow. Fast deterministic checks
belong in pytest. If a scientific workflow needs a small end-to-end run, define
an explicitly named small parameter set in the normal experiment configuration
and write it to the normal experiment artifact tree.

## Notebook policy

Notebooks belong under `notebooks/` and are exploratory. Reusable or
publishable logic should move into `src/`, `config/`, and Snakemake rules.
Notebook results and captured logs must remain in the notebook-owned artifact
directories listed above.
