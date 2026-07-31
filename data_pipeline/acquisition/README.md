# Data acquisition

The active local acquisition layer contains only the inputs needed for age
contacts, age populations, infection fatality rates, and YLL weights. Acquisition is kept
outside the default Snakemake DAG so live network access remains an explicit
operation and preprocessing always consumes a pinned raw snapshot.

## Prem 2017 contacts and WPP 2019 population

From the repository root, run:

```powershell
.\.conda-env\python.exe -m data_pipeline.acquisition.acquire_age_region_inputs
```

This downloads and verifies the official PLOS S1 Dataset ZIP for Prem et al.
(2017), extracts the ten consumed `MUestimates_*.xlsx` workbooks, and retrieves
the pinned WPP 2019 POP/7-1 workbook. Outputs are published atomically below
`data_assets/raw/contact_by_age/` and `data_assets/raw/population_by_age/` with
source metadata, SHA-256 hashes, and `_SUCCESS` markers. Existing dataset
directories are never overwritten.

## Levin 2020 infection fatality rate

Run:

```powershell
.\.conda-env\python.exe -m data_pipeline.acquisition.acquire_infection_fatality_rate
```

This preserves the Europe PMC full-text XML for Levin et al. (2020), DOI
`10.1007/s10654-020-00698-1`, below
`data_assets/raw/infection_fatality_rate/`. Publication requires the pinned
source hash, article identifiers, title, age range, and reported
`log10(IFR_percent)` metaregression to match. The command records acquisition
metadata and refuses to overwrite an existing raw snapshot.

## 2019 country life expectancy

Run:

```powershell
.\.conda-env\python.exe -m data_pipeline.acquisition.acquire_life_expectancy
```

This atomically publishes WHO Global Health Observatory 2019 both-sex period
life-expectancy records and the WHO country dimension below
`data_assets/raw/life_expectancy/`. WHO responses are pinned by canonicalized
record-content hashes as well as raw-file hashes, so harmless OData context URL
encoding does not invalidate identical records. WHO has no 2019 indicator rows
for Taiwan or Hong Kong. The same snapshot therefore includes Taiwan Ministry
of the Interior's 2019 total-population life-table workbook and the Hong Kong
Census and Statistics Department's official 2019 male/female life tables.
Official URLs are attempted first; fixed Internet Archive snapshots are the
byte-verified fallback for the government sites' locally reproducible TLS
failures. All attempts and final source hashes are recorded in metadata.

The retired spatial-contact acquisition code and its prior raw snapshots are
preserved under `archive/spatial_contacts_20260731/`.
