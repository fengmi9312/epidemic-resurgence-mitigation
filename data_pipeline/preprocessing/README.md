# Spatial-mixing input preprocessing

The city-level production entry point is `build_spatial_mixing_inputs.py`. It preserves
the direct-formula calculations migrated from the archived builder while
writing a versioned workbook contract for downstream experiments.

Run the full dependency chain through Snakemake:

```powershell
.\.snakemake-env\Scripts\snakemake.exe --workflow-profile workflow/profiles/local preprocessing
```

Run only the 31-group province-level chain with:

```powershell
.\.snakemake-env\Scripts\snakemake.exe --workflow-profile workflow/profiles/local province_preprocessing
```

Build only the Prem/WPP age-by-contact-setting catalogue with:

```powershell
.\.snakemake-env\Scripts\snakemake.exe --workflow-profile workflow/profiles/local age_region_preprocessing
```

The `complete` spatial-mixing input workbook is built from raw mobility,
population, coordinate, and yearbook inputs. After validation, the `smoke`
workbook is derived by selecting the configured population-ranked city subset
and renormalizing the restricted residence columns. Both workbooks use the
same sheets and are read through
`src.data_loaders.load_spatial_mixing_inputs`.

The province-level entry point is `build_province_spatial_mixing_inputs.py`,
configured by `config/preprocessing/province_spatial_mixing_inputs.yaml`. It
uses Baidu `provincerank` rows for November 2024 and the NBS 2024 year-end
province populations. Its complete profile contains the 31 mainland
province-level units and is written under
`data_assets/processed/spatial_mixing_inputs/province_level/direct_formula/v1/`.

Province inputs intentionally use `effective_density = 1` as a theoretical
baseline because the current raw assets do not contain a defensible province
contact-density measure. The probability scale factor remains an explicit,
province-specific configuration assumption. Version `v1` reuses the city
baseline value `56137` without silently renormalizing the province matrix;
later sensitivity analyses should vary this parameter explicitly. The workbook
retains the legacy `cities`/`city_*` field names so the same validated loader
and model interface can be used without a second implementation.

Generated workbooks are data assets and must not be edited manually. Change
the YAML configuration or preprocessing code and rebuild them instead.

The age-region chain is configured by
`config/preprocessing/age_region_mixing_inputs.yaml`. It reads the five Prem
workbook families (`all`, `home`, `school`, `work`, and `other`) in both source
parts. Source part 1 contains an `X1`-through-`X16` header row, while part 2 is
a headerless numeric matrix; the builder detects the layout from every sheet
instead of applying one global Excel-header assumption. The published `all`
matrix is used only to validate the sum of the four setting-specific matrices
and is not duplicated in the processed dataset.

Population counts use the 2015 WPP estimate. WPP five-year groups are first
aligned to Prem's 16 source groups (`0-4` through `70-74`, plus `75+`), then
adjacent Prem groups are paired into the active eight groups: `0-9`, `10-19`,
..., `60-69`, and `70+`. Contact cells are not averaged. For every setting,
the builder forms directed flows `F_ij = N_i C_ij`, sums those flows over each
new age block, and divides output row `A` by its aggregated population `N_A`.
This preserves total population and total directed contact flow separately for
home, school, work, and other. WPP values are converted from thousands to
persons. Explicit country aliases handle known source-name changes and Excel's
31-character sheet-name limit. Andorra and Monaco are retained in metadata as
exclusions because the supplied WPP age workbook has no matching rows; the
complete profile therefore contains 150 regions. The smoke profile explicitly
contains China and Mozambique so both raw sheet layouts remain represented.

Age-region products are compressed, pickle-free NPZ files accompanied by a
same-stem `.metadata.json` contract. Load the full catalogue through
`src.data_loaders.load_age_region_mixing_dataset`, or select one region for a
model through `src.data_loaders.load_age_region_mixing_inputs`. The selected
input exposes setting matrices in the fixed order `home`, `school`, `work`,
`other`, along with aligned age populations. The v3 `published` variant is the
flow-preserving eight-group aggregation of Prem's published per-person,
per-day rates; `reciprocal` is its population-reciprocal derivative. The loader
also retains v2 compatibility for explicit 16-group robustness analyses.
Metadata records repository-relative source paths and SHA-256 digests for all
ten Prem workbooks and the WPP workbook; validation also checks the expected
complete or smoke profile explicitly.
