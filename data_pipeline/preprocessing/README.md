# Active input preprocessing

The active preprocessing workflow contains three reproducible chains:

- Prem 2017 setting-specific age contacts aligned with WPP 2019 age
  populations;
- Levin 2020 age-specific infection fatality rates;
- 2019 country period life expectancy and YLL weights.

After acquiring the raw inputs, build and validate all three chains with:

```powershell
.\.snakemake-env\Scripts\snakemake.exe --workflow-profile workflow/profiles/local preprocessing
```

The age-region chain writes one schema-3.0 complete NPZ catalogue below
`data_assets/processed/age_region_mixing_inputs/`. It selects the WPP 2019
estimate for 2015, aligns all 150 matched regions, aggregates Prem's 16 source
groups to the active eight groups, preserves setting-specific directed contact
flow, and provides both published-derived and population-reciprocal variants.

The IFR chain parses the pinned Levin source XML rather than relying on
hand-entered notebook constants. It writes an integer-age curve for ages 5-95
and a WPP-compatible five-year curve below
`data_assets/processed/infection_fatality_rate/levin2020/v1/`. Representative
ages outside the paper's reported 5-95 range are explicitly clipped to that
range. CSV hashes, source provenance, units, formula, and this boundary policy
are recorded in metadata and checked by an independent validation rule.

The life-expectancy chain covers all 150 regions in the active Prem/WPP
catalogue: 148 use WHO 2019 both-sex tables, Taiwan uses its Ministry of the
Interior total-population table, and Hong Kong uses official male/female tables
combined from their equal one-million radices as
`(T_x_male + T_x_female) / (l_x_male + l_x_female)`. Published `e_x` anchors
are linearly interpolated at five-year group midpoints. The open `85+` group
uses the published `e_85` without inventing 90/95/100 anchors. WPP 2015
population weights and the processed Levin IFR curve produce 18 source-age and
eight model-age YLL contracts. For each age block,
`expected_yll_per_infection = IFR_fraction * remaining_life_expectancy`; model
groups aggregate expected deaths and YLL per infection by population before
forming YLL per death. Source and output hashes, the open-age policy, coverage,
and identities are independently validated.

Generated data assets must not be edited manually. Change the YAML
configuration or preprocessing code and rebuild them. The retired spatial
mixing preprocessing chain is preserved under
`archive/spatial_contacts_20260731/`.
