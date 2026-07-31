# Workflow Refactor Status

The project uses a domain-owned artifact structure.

Completed decisions:

- Durable scientific logic lives under `src/`.
- Data acquisition, preprocessing, validation, and their logs live under
  `data_pipeline/`; scientific data products live under `data_assets/`.
- Pytest checks and their file logs live under `tests/`.
- Jupyter exploration, results, and execution logs live under `notebooks/`.
- Formal experiment entry points, results, and logs live under `experiments/`;
  reusable experiment logic still belongs in `src/`.
- Repository-root `logs/` and `outputs/` directories have been retired.
- There is no independent smoke-test package or workflow tier. Fast software
  checks use pytest; small scientific runs use normal experiment parameters.

Remaining refactor targets:

- Move any remaining hard-coded scientific parameters into `config/`.
- Add formal experiment Snakemake rules when an experiment is promoted from a
  notebook.
- Keep figure and report generation attached to the notebook or experiment
  output that owns the underlying result.
