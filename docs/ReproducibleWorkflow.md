# Reproducible Workflow

The project uses Snakemake as the outer workflow controller.

## Main Commands

Run all configured smoke tests:

```powershell
.\.snakemake-env\Scripts\snakemake.exe --workflow-profile workflow/profiles/local smoke_tests
```

Preview the DAG without executing jobs:

```powershell
.\.snakemake-env\Scripts\snakemake.exe --dry-run --workflow-profile workflow/profiles/local
```

Run only experiment-level smoke tests:

```powershell
.\.snakemake-env\Scripts\snakemake.exe --workflow-profile workflow/profiles/local experiment_smoke_tests
```

Run only the generic infrastructure smoke test:

```powershell
.\.snakemake-env\Scripts\snakemake.exe --workflow-profile workflow/profiles/local outputs/smoke_tests/infrastructure/frametest/minimal/v1/shard_0/result.xlsx
```

Run the full-data preflight configured for active experiments:

```powershell
.\.snakemake-env\Scripts\snakemake.exe --workflow-profile workflow/profiles/local experiment_preflight
```

Run enabled main experiments:

```powershell
.\.snakemake-env\Scripts\snakemake.exe --workflow-profile workflow/profiles/local formal_experiments
```

The `three_strategy` main stage is currently disabled in its config until the
full-data optimizer convergence criteria are accepted. Smoke and preflight
remain available independently.

Run software tests:

```powershell
.\.conda-env\python.exe -m pytest tests -q
```

## Output Convention

Formal experiments write to:

```text
outputs/experiments/<experiment>/<preflight|main>/<parameter_set>/<version>/shard_<index>/
```

Experiment smoke tests write to:

```text
outputs/smoke_tests/experiments/<experiment>/<parameter_set>/<version>/shard_<index>/
```

Infrastructure smoke tests write to:

```text
outputs/smoke_tests/infrastructure/<smoke_test>/<parameter_set>/<version>/shard_<index>/
```

Each run directory should contain:

- `result.xlsx`
- `params.yaml`
- `run_metadata.json`

The smoke, preflight, and main stages for one experiment are declared in the
same `config/experiments/<experiment>.yaml` file and call the same experiment
module. They differ only in enabled stage, parameter scale, and output root.

## Notebook Policy

Jupyter notebooks belong under `notebooks/` and are exploratory. They can
inspect data and prototype ideas, but reusable or publishable logic should move
into `src/`, `config/`, and Snakemake rules.
