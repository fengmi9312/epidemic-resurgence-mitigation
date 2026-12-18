# Data pipeline

Acquisition, preprocessing, and validation code lives in the corresponding
subdirectories. Generated scientific datasets remain under `data_assets/`;
command and validation logs belong under `data_pipeline/logs/`.

The data pipeline does not write to repository-root `logs/` or `outputs/`;
those trees belong to formal experiments. Result-only screening case-study
plotting belongs to `analysis_pipeline/scripts/plot_screening_case_study.py`;
its command and figure descriptions are documented in the
[analysis README](../analysis_pipeline/README.md).

The active age-region mixing contract is the schema-3.0 complete catalogue:
150 regions, eight age groups, four contact settings, and both the published
and population-reciprocal matrix variants. Preprocessing no longer maintains a
separate smoke dataset or a legacy schema-2.0 loader path.

The curated literature library is reproduced separately from generated model
inputs:

```powershell
.\.conda-env\python.exe data_pipeline\acquisition\download_references.py
.\.conda-env\python.exe data_pipeline\validation\validate_references.py
```

The acquisition command writes only to `references/`. Main articles receive
the exact paper-directory name, supplements retain publisher filenames, and
each `source_metadata.json` records source URLs, byte counts, and SHA-256.
Literature acquisition is intentionally excluded from the default Snakemake
DAG so a routine data build never performs live publisher requests.
