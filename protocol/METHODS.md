# Methodological protocol

## Objective

Quantify the effect of the first COVID-19 lockdown (18 March 2020,
Belgium) on weekly acute gastroenteritis incidence reported through
a national primary-care surveillance network, correcting for
seasonality, autocorrelation, and province-level heterogeneity.

## Study design

Interrupted time series on weekly aggregated counts, with 24 weeks
of pre-intervention data (October 2019 to mid-March 2020) and 146
weeks of post-intervention data (mid-March 2020 to end-2022).

## Outcome

Weekly number of consultations for acute gastroenteritis in the
sentinel network, by province and age group. The offset is the
population covered by the sentinel network that week.

## Analysis plan

### Standardisation (SIR)

Both standardisation approaches are computed on the same data for
side-by-side comparison. Both use the age groups as reported in the
source data: `<1, 1-4, 5-14, 15-19, 20-64, 65-84, >=85`.

**Direct standardisation** applies province-specific age-specific
rates to a standard population to produce a weighted rate that can
be compared across provinces.

**Indirect standardisation** applies reference age-specific rates to
each province's age structure to compute an expected count. The SIR
is the ratio of observed to expected counts. We compute it against
three reference populations:

1. Internal pooled 2019 to 2022 rates (primary; replicates the thesis
   framework).
2. 2019 rates only (pre-pandemic baseline; interprets SIRs as
   deviations from the pre-pandemic experience).
3. European Standard Population 2013, aggregated to our age groups
   (international-standard comparator).

Confidence intervals for SIRs are computed by non-parametric
bootstrap (1000 replicates), which gives better coverage than Wald
intervals when some age-province cells have small counts.

### Sensitivity to age-group choice

The thesis age bands are preserved as primary. A secondary grouping
collapses `<1` with `1-4` and `5-14` with `15-19` to produce
`0-4, 5-19, 20-64, 65-84, >=85`. SIRs are recomputed in the
secondary grouping; disagreement between the two groupings is
discussed in the sensitivity section.

### Interrupted time series

Four models are fitted, each more honest than the previous:

**Model 1 (baseline).** Negative binomial regression with:
- Intercept
- Linear time trend (weeks since study start)
- Binary intervention indicator (0 pre-lockdown, 1 post)
- Time-by-intervention interaction (post-intervention slope change)
- Offset `log(covered_population)`

This is what the thesis fitted. It assumes no seasonality, no
autocorrelation, and no province heterogeneity.

**Model 2 (seasonality).** Model 1 plus Fourier terms
`sin(2*pi*week/52)` and `cos(2*pi*week/52)`. These capture the
sinusoidal yearly cycle in incidence.

**Model 3 (autocorrelation).** ARIMAX with the Model 2 covariates
as external regressors. Autoregressive order is selected by AIC via
`forecast::auto.arima`. This gives honest standard errors when
residuals are serially correlated.

**Model 4 (multilevel).** Hierarchical negative binomial fitted with
`glmmTMB::glmmTMB` using province-level random intercepts and
optional random slopes on the intervention indicator. This lets us
estimate how heterogeneous the lockdown effect was across provinces.

### Counterfactual prediction

The pre-intervention subset of the data is fitted with Model 2
(seasonality model). The fitted model is then used to forecast
incidence through 2022 as if the lockdown had not happened, with
95 percent prediction bands. The gap between observed and
forecast is the counterfactual intervention effect. This
visualisation is the primary deliverable of the report.

### Spatial analysis

Global **Moran's I** is computed on the vector of provincial SIRs
using a queen-contiguity spatial weights matrix. Significance is
assessed by Monte-Carlo permutation (999 permutations).

Local **LISA** (Local Indicators of Spatial Association) statistics
are computed per province, classifying each province as one of:
high-high (hotspot), low-low (coldspot), high-low (outlier),
low-high (outlier), or non-significant.

## Pre-specified decision rules

- Seasonality retained in all models by default.
- Autocorrelation adjustment retained if ACF/PACF of Model 2
  residuals show significant autocorrelation at any lag up to 10
  weeks.
- Multilevel model retained if likelihood-ratio test versus the
  pooled model is significant (p < 0.05).
- Alpha for all inference set to 0.05.

## Not in scope

- Difference-in-differences against a condition not affected by
  lockdown behaviour. Would require an untreated control outcome
  with similar surveillance structure and is beyond this dataset.
- Synthetic control method. Same limitation.
- Fully causal identification of the behavioural versus reporting
  pathway through which the lockdown reduced observed incidence.
- Individual-level analysis. Data are only available aggregated at
  the province-week-age-group level.

## Limitations

The analysis estimates the effect of the first national lockdown
(18 March 2020) only. Belgium experienced subsequent restriction
periods (autumn 2020, winter 2020-2021) that this specification
does not model. Three natural extensions are deferred:

- An event-study design with one step-change and slope-change term
  per restriction episode. Burns degrees of freedom and becomes
  under-identified once multiple events overlap seasons.
- A continuous intervention variable drawn from the Oxford
  COVID-19 Government Response Tracker stringency index. Produces
  a rate-ratio per stringency-point interpretation and handles
  phased reopenings naturally.
- Distributed-lag specifications on the intervention indicator to
  capture the 2 to 3 week delay between a behavioural change and
  its appearance in primary-care consultation data.

This project treats the first lockdown in isolation as a proof of
concept for the layered ITS pipeline. Extending to multiple
interventions is a methodological follow-up, not a correction.
