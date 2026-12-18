# Shared model parameters

| Parameter | Value | Scope or definition |
|---|---|---|
| Population and mixing | United States (840), 2015 | WPP 2019 population and Prem et al. (2017) contacts with population-weighted reciprocity. |
| Model age groups (years) | 0–9, 10–19, 20–29, 30–39, 40–49, 50–59, 60–69, 70+ | Population, contacts and age-specific infection fatality risk. |
| Baseline infection and removal clocks | Weibull shape 2.826, scale 5.665 days | Both clocks use the same generation-time calibration from Ferretti et al. (2020). |
| Time grid for survival inputs | 0.01 days, 0–30 days, 3,001 samples | The model appends a terminal zero to the baseline survival input. |
| Initial infected fraction | 0.2% | Standard fixed-intensity runs. Named scenarios can specify their own initial states. |
| Later-wave final states | Infinitesimal reintroduction | Major-outbreak final state conditional on reintroduction after a terminal phase. |
| Baseline $R_0$ grid | 1–11, step 0.1 | Fixed-intensity parameter sweeps. |
| Screening age bands (years) | 0–19, 20–39, 40–59, 60+ | One normalized screening intensity in [0, 1] per band. |
| Overall screening intensity grid | 0%–100%, step 1 pp | Population-weighted mean of the age-specific intensities. |
| Reference screening profile (v6) | Weibull shape 3, scale 3.477821 days | Full intensity reduces effective infectiousness by 80%. |
| Higher effectiveness screening profile (v5) | Weibull shape 3, scale 2.615386 days | Full intensity reduces effective infectiousness by 90%. |
| Lower effectiveness screening profile (v7) | Weibull shape 3, scale 4.198179 days | Full intensity reduces effective infectiousness by 70%. |
| Age-specific IFR | Levin et al. (2020) age curve | Aggregated into the model age groups using US population weights. See Fig. S1. |
| Baseline non-home contact shares | school 19.98%, work 33.81%, other 46.21% | Weights for computing overall closure intensity. Home contacts remain open. |
| Overall closure intensity grid | 0%–100%, step 1 pp | Contact-volume-weighted mean of setting-specific contact reductions. |
| Vaccine efficacy | 90% | Fraction effectively protected among vaccinated susceptible individuals. |
| Minimum-vaccination threshold | $R_{\mathrm{eff}}^{\mathrm{post}} \leq 0.999999$ | Reproduction-number target immediately after vaccination and withdrawal. |

## Figure sources

- **S1** — The baseline total contact matrix is the elementwise sum of the Home, School, Work and Other matrices. Each entry is the mean daily contact rate from the participant age in the row to the contacted age in the column. The stacked bars sum each setting matrix across contacted ages and show how the settings contribute to each participant age group's daily contacts. [Reciprocal US contacts and population](../../../data_assets/processed/age_region_mixing_inputs/prem2017_wpp2019/v3/complete.metadata.json)
- **S2** — [v6](../../../config/experiments/first_opt_screening_dynamics_v6.json), [v5](../../../config/experiments/first_opt_screening_dynamics_v5.json), and [v7](../../../config/experiments/first_opt_screening_dynamics_v7.json). The generation-interval density uses the normalized model kernel. Screening reduction is evaluated with the same intensity in every band.
- **S1 IFR** — The underlying IFR curve is a cross-population metaregression. [Configured age-specific risk input](../../../data_assets/processed/life_expectancy/who2019_taiwanmoi2019/v1/yll_weights_model_age.csv)
- **Closure and vaccination** — [Contact-weighted closure configuration](../../../config/experiments/first_opt_dynamics_v2.json) and the vaccination settings in the screening configurations above.
