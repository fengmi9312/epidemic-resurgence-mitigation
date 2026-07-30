# Workflow Refactor Status

The project now uses a formal Snakemake-oriented structure.

Completed decisions:

- The old task-based framework is no longer the organizing system.
- Core model logic lives under `src/second_wave_dynamics/models/`.
- Formal scientific experiments are reserved for
  `src/second_wave_dynamics/experiments/`.
- The previous `frametest` example is now a smoke test under
  `validation/smoke_tests/`.
- Legacy validation scripts remain under `validation/studies/` until they are
  converted into pytest checks, notebooks, or workflow-managed experiment runs.
- The three-strategy analysis now lives in
  `src/second_wave_dynamics/experiments/three_strategy.py` and shares one module
  across smoke, preflight, and main configurations.
- Jupyter exploration belongs under `notebooks/`.

Next refactor targets:

- Rename and wrap data acquisition scripts around explicit data products.
- Move hard-coded data parameters into `config/`.
- Add Snakemake rules for derived datasets and figures.
- Convert remaining `validation/studies/` scripts according to their actual
  role instead of preserving `studies` as a permanent workflow layer.
