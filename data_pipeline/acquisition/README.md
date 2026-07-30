# Data acquisition

Acquisition scripts make live requests to external sources. The Baidu migration
entry points write timestamped snapshots below `data_assets/raw/`; other source
scripts may retain their own fixed-path contracts. Live acquisition is
intentionally not part of the default Snakemake preprocessing DAG: upstream
responses can change, requests can be rate-limited, and a preprocessing run
should consume an explicit raw snapshot.

## Prem/WPP age-region inputs

Restore the raw inputs used by the age-region preprocessing chain from the
repository root:

```powershell
.\.conda-env\python.exe -m data_pipeline.acquisition.acquire_age_region_inputs
```

The command downloads and verifies two fixed historical sources:

- the official PLOS S1 Dataset ZIP for Prem et al. (2017), preserving the ZIP
  and extracting only the ten `MUestimates_*.xlsx` workbooks consumed by the
  project;
- the UN World Population Prospects 2019 POP/7-1 workbook. The retired UN
  single-workbook URL is attempted first. Because UN now exposes WPP2019 only
  through a roughly 723 MB archive, the practical sources are a byte-preserving
  Internet Archive snapshot of that official URL and, if needed, a
  commit-pinned single-file mirror in the Prem author repository. The file is
  published only if its pinned SHA-256 passes.

The fixed output contract is:

- `data_assets/raw/contact_by_age/prem2017_s1_dataset.zip`;
- `data_assets/raw/contact_by_age/contact_matrices_152_countries/`, containing
  the ten verified contact workbooks;
- `data_assets/raw/population_by_age/WPP2019_POP_F07_1_POPULATION_BY_AGE_BOTH_SEXES.xlsx`;
- one `acquisition_metadata.json` and `_SUCCESS` marker in each dataset root.

Existing raw dataset directories are never overwritten. Acquisition records
the requested and final URLs, HTTP metadata, file sizes, retrieval time, and
SHA-256 hashes. It does not read or transform the workbooks. The downstream
preprocessing step selects the WPP 2019 estimate for 2015, aggregates the age
groups, aligns country names, and constructs the published and reciprocal
contact variants:

```powershell
.\.snakemake-env\Scripts\snakemake.exe --workflow-profile workflow/profiles/local age_region_preprocessing
```

## National Bureau of Statistics province population snapshot

Acquire the 2024 year-end populations of all 31 mainland province-level units
from table 2-5, *Regional Year-end Population*, in the 2025 China Statistical
Yearbook:

```powershell
.\.conda-env\python.exe -m data_pipeline.acquisition.acquire_nbs_province_population
```

The NBS yearbook publishes this table as a JPEG, not as a machine-readable
workbook. The acquisition therefore preserves the official `C02-05.jpg` image
and writes a pinned, verified transcription to `province_population.csv`. The
official-image SHA-256 is enforced before the CSV is published. If the NBS
origin closes the connection, the command falls back to the Internet Archive's
byte-preserving snapshot of that same official URL and records both attempts in
`acquisition_metadata.json`.

Each timestamped snapshot below
`data_assets/raw/nbs_mainland_province_population_2024_*/` contains:

- `source_table_C02-05.jpg`, the official yearbook table image;
- `province_population.csv`, 31 rows keyed by six-digit province code;
- `acquisition_metadata.json`, with source URLs, hashes, unit, scope, retrieval
  attempts, and validation results;
- `_SUCCESS`, written only after all checks pass.

The transcription is independently checked against pages 104-105 of *Gansu
Statistical Summary 2025*, published by the Gansu Provincial Bureau of
Statistics and the NBS Gansu Survey Office. The 31 province rows total 140,628
ten-thousand persons, while the national reference is 140,828. This 200
ten-thousand difference is expected: the national total includes active
servicemen, whereas the regional rows do not.

This is an independent province-level raw dataset. It does not replace the
city-level `data_assets/raw/population_data/` input used by the current spatial
mixing preprocessing pipeline.

## Mainland province-level Baidu migration snapshot

Run the 31-province acquisition from the repository root:

```powershell
.\.conda-env\python.exe -m data_pipeline.acquisition.acquire_baidu_province_migration --year 2024 --month 11
```

The defaults reproduce the existing mobility snapshot period, 1–30 November
2024. Use `--output-dir` to give the snapshot an explicit directory below
`data_assets/raw/`; the command refuses to overwrite a non-empty raw directory.
For a one-province live smoke check, add `--unit-limit 1`.

Each of the 31 mainland province-level units is requested with
`api_dt=province`. Both `move_in` and `move_out` are collected for:

- `cityrank`: ranked counterpart cities for each date;
- `provincerank`: ranked counterpart provinces for each date;
- `historycurve`: the province-level migration-scale index.

The snapshot contains:

- `unit_manifest.csv`, with one row per acquired province-level unit;
- one raw `.json` response bundle and one flattened `.csv` per unit;
- `acquisition_metadata.json`, recording the date range, API last date,
  concurrency, per-unit output paths, row counts, and request errors.

The per-unit JSON preserves the full `historycurve` returned by Baidu. Only the
target month's history rows are written to the flattened CSV. Values are Baidu
migration indices and ranked shares, not observed migrant headcounts.

This province snapshot currently has no preprocessing consumer. The existing
spatial-mixing builder continues to use the separately acquired mainland
partition/city snapshot.
