# Primary-care surveillance of acute gastroenteritis in Belgium

An R project that estimates the impact of a non-pharmaceutical
intervention (the first COVID-19 lockdown, March 2020) on weekly
acute gastroenteritis incidence in Belgium, using interrupted time
series analysis with multiple methodological upgrades over the naive
pre-post comparison.

> **Reproducibility note.** The real sentinel-network data used to
> generate the published results are not redistributable, and are
> therefore not committed. A synthetic dataset matching the real
> structure (170 weeks, 11 provinces, 7 age groups) ships with the
> repo so the entire pipeline runs end to end against it. The
> structure and scale of the simulated data are chosen to mirror the
> real data; the numbers themselves are fake.

## What this project does that a naive analysis would not

Baseline interrupted time series approaches compare pre-intervention
and post-intervention means or slopes. Our pipeline adds five
methodological layers on top:

1. **Seasonality** is modelled explicitly using Fourier terms, so the
   lockdown effect is not confounded with the winter-spring decline
   that would have happened anyway.
2. **Autocorrelation** in weekly residuals is handled with ARIMAX
   rather than assumed away, giving honest standard errors.
3. **Province-level heterogeneity** is modelled with a multilevel
   negative binomial (random intercepts, optional random slopes)
   rather than collapsing provinces to a national aggregate.
4. **Counterfactual prediction** is produced by fitting on
   pre-intervention data only and forecasting forward, with 95
   percent prediction bands.
5. **Spatial autocorrelation** in provincial standardised rates is
   quantified formally using global Moran's I and local LISA
   statistics rather than left to visual inspection of choropleth
   maps.

Direct standardisation is complemented by indirect standardisation
against three different reference populations (internal pooled,
pre-pandemic baseline, European Standard Population 2013), and the
age-grouping choice is tested with a collapsed sensitivity grouping.

## Key research questions

1. How did weekly incidence evolve 2019 to 2022, adjusted for
   seasonality and trend?
2. What portion of the observed post-lockdown decline is attributable
   to the intervention after seasonality is accounted for?
3. Is there province-level heterogeneity in the lockdown effect?
4. Are the elevated incidences observed in the Flemish provinces
   statistically distinguishable from a null spatial pattern, or
   consistent with visual noise?

## Limitations

The analysis estimates the effect of the first national lockdown
only. Belgium experienced subsequent restriction periods (autumn
2020, winter 2020-2021) that this specification does not model.
Extensions using the Oxford COVID-19 Government Response Tracker
stringency index, or an event-study design with one dummy per
restriction episode, are feasible but out of scope for this proof
of concept.

## Repository

```
R/01_generate_synthetic.R   produce a synthetic dataset matching the real structure
R/02_load_and_tidy.R        read CSV, long format, derived variables
R/03_descriptive.R          Tables 1 to 3, Figures 1 to 3
R/04_standardisation.R      direct + 3 indirect SIRs + bootstrap CIs
R/05_spatial.R              global Moran's I and local LISA on provincial SIRs
R/06_its_basic.R            baseline negative binomial ITS (replication)
R/07_its_seasonality.R      adds Fourier terms (seasonality control)
R/08_its_arimax.R           adds autocorrelation adjustment via ARIMAX
R/09_multilevel.R           hierarchical negative binomial with province random effects
R/10_counterfactual.R       pre-intervention fit forecast with prediction bands
reports/methodology.qmd     English Quarto report of the full analysis
reports/baseline_vs_upgrade.qmd   side-by-side of baseline ITS and the four upgrades
protocol/METHODS.md         pre-specified analysis plan and methodological notes
tests/testthat/             data-integrity and function-contract tests
data/synthetic/             synthetic data (committed)
data/raw/                   real data (gitignored)
data/geo/                   Belgium province shapefile (gitignored by default)
```

## Reproducibility

- Environment pinned with `renv`.
- `renv::restore()` after cloning. Then run the R scripts in order,
  or render the Quarto reports.
- Tests: `testthat::test_dir("tests/testthat")`.
- Synthetic data is seeded, so every run reproduces bit for bit.

## Methods generalise to life insurance mortality

The interrupted time series framework with seasonality adjustment,
autocorrelation correction, and multilevel heterogeneity is directly
transferable to life-insurance mortality analyses: evaluating the
mortality impact of a treatment protocol change, a benefit redesign,
or a secular trend break. Standardized Incidence Ratios computed in
this project are the exact structural analogue of the Standardized
Mortality Ratios used in life underwriting.

## Tech

R, dplyr, tidyr, lubridate, forecast, glmmTMB, lme4, sf, spdep, tmap,
ggplot2, broom.mixed, knitr, renv, Quarto, testthat.
