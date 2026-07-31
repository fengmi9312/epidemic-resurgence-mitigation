# Notebooks

Use this directory for exploratory Jupyter notebooks only.

Notebook results are not workflow contracts. When an exploratory idea becomes
part of the research record, move the reusable code into `src/`, define its
parameters in `config/`, and orchestrate it through Snakemake.

Recommended naming:

- `exploration/YYYYMMDD_short_topic.ipynb`
- `validation/YYYYMMDD_short_check.ipynb`

Keep generated results under `notebooks/outputs/` and captured execution logs
under `notebooks/logs/`, not beside individual notebooks.
