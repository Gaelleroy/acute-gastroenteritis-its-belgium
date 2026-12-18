# 06_its_basic.R
#
# Baseline interrupted time series: the model the thesis fitted.
#
# ===================================================================
# What is an interrupted time series?
# ===================================================================
#
# You have a regularly-spaced time series of a health outcome (here
# weekly counts of acute gastroenteritis consultations), and at a
# known point in time an intervention happens (the first COVID-19
# lockdown, 18 March 2020 = study week 25). You want to know whether
# the intervention changed the LEVEL of the series (an immediate
# jump) and/or the SLOPE (a different trend going forward), holding
# the pre-intervention secular trend constant.
#
# The canonical ITS regression (Wagner et al 2002, Bernal et al 2017)
# has four terms:
#
#   y_t = b0 + b1 * time
#            + b2 * intervention
#            + b3 * time_since_intervention
#            + error
#
# where:
#   time                   = 1, 2, ..., T (study week index)
#   intervention           = 0 pre, 1 post
#   time_since_intervention = 0 pre, then 1, 2, 3, ... post
#
# Interpretation:
#   b1 = pre-intervention weekly slope (counterfactual trend)
#   b2 = immediate level change at the intervention
#   b3 = slope CHANGE after the intervention
#   post-intervention slope = b1 + b3
#
# For count data with an offset (population covered), the natural
# link is negative-binomial-log:
#
#   log(E[cases_t]) = b0 + b1 * t + b2 * I + b3 * t_post
#                     + log(population_t)
#
# The negative binomial handles overdispersion that Poisson cannot.
#
# ===================================================================
# Why this script is called "basic"
# ===================================================================
#
# It replicates the thesis exactly. It is the correct starting point
# but it makes three assumptions that we will progressively relax:
#
#   1. No seasonality. Acute gastroenteritis is highly seasonal
#      (winter peak). If we do not model seasonality, the fitted
#      pre-intervention trend will be confounded by the fact that
#      "pre" and "post" cover different seasons unevenly.
#
#   2. Independent errors. Consecutive weeks are correlated.
#      Ignoring autocorrelation yields standard errors that are too
#      small, and confidence intervals that are too narrow.
#
#   3. Pooled across provinces. Provinces differ in baseline risk,
#      reporting intensity, and possibly in the size of the lockdown
#      effect. Pooling loses this heterogeneity.
#
# 07, 08, 09 relax these in order.

suppressPackageStartupMessages({
  library(dplyr)
  library(MASS)      # glm.nb
  library(broom)
  library(tibble)
})

# -------------------------------------------------------------------
# Fit the basic ITS model
# -------------------------------------------------------------------
#
# Expects a data frame with columns:
#   studyweek              (1..T, integer)
#   post_lockdown          (0/1)
#   weeks_since_lockdown   (0 pre, 1..k post)
#   cases                  (non-negative integer, outcome)
#   population             (positive integer, offset)
#
# Can be fit on national (collapse_to_national_week) or provincial
# (collapse_to_province_week) data; by default we fit on the national
# series which is the thesis primary analysis.

fit_its_basic <- function(weekly_data) {
  stopifnot(all(c("studyweek", "post_lockdown", "weeks_since_lockdown",
                  "cases", "population") %in% names(weekly_data)))

  # glm.nb estimates the dispersion by maximum likelihood jointly
  # with the mean model. This is more honest than quasi-Poisson,
  # which only rescales the variance.
  MASS::glm.nb(
    cases ~ studyweek + post_lockdown + weeks_since_lockdown +
            offset(log(population)),
    data = weekly_data
  )
}

# Return a tidy table of coefficient estimates with interpretable
# rate ratios. For a log-link model, exp(coef) is the rate ratio.
summarise_its_basic <- function(model) {
  broom::tidy(model, conf.int = TRUE) |>
    dplyr::mutate(
      rate_ratio       = exp(.data$estimate),
      rate_ratio_lower = exp(.data$conf.low),
      rate_ratio_upper = exp(.data$conf.high),
      interpretation = dplyr::case_when(
        term == "(Intercept)"           ~ "Baseline log-rate",
        term == "studyweek"             ~ "Weekly trend pre-intervention",
        term == "post_lockdown"         ~ "Immediate level change",
        term == "weeks_since_lockdown"  ~ "Slope change post-intervention",
        TRUE                            ~ term
      )
    ) |>
    dplyr::select(term, interpretation, estimate, std.error,
                  rate_ratio, rate_ratio_lower, rate_ratio_upper, p.value)
}

# -------------------------------------------------------------------
# Residual diagnostics
# -------------------------------------------------------------------
#
# Even a "basic" model deserves to be examined before it is
# interpreted. Three diagnostics are essential:
#
#   1. Observed vs fitted trajectory. Visual sanity check.
#   2. ACF/PACF of Pearson residuals. If residuals have temporal
#      structure, the standard errors are wrong.
#   3. Dispersion ratio (sum of squared Pearson residuals / df).
#      If NB dispersion fitted well, ratio should be near 1.

its_diagnostics <- function(model, weekly_data) {
  fitted_vals <- stats::fitted(model)
  pearson_resid <- stats::residuals(model, type = "pearson")

  dispersion_ratio <-
    sum(pearson_resid^2) / stats::df.residual(model)

  acf_values <- stats::acf(pearson_resid, plot = FALSE, lag.max = 20)
  pacf_values <- stats::pacf(pearson_resid, plot = FALSE, lag.max = 20)

  list(
    fitted             = fitted_vals,
    pearson_resid      = pearson_resid,
    dispersion_ratio   = dispersion_ratio,
    acf                = acf_values,
    pacf               = pacf_values,
    aic                = stats::AIC(model),
    bic                = stats::BIC(model)
  )
}

# -------------------------------------------------------------------
# Predicted vs observed data frame for plotting
# -------------------------------------------------------------------

its_fitted_frame <- function(model, weekly_data) {
  pred <- stats::predict(model, newdata = weekly_data,
                         type = "link", se.fit = TRUE)
  tibble::tibble(
    studyweek         = weekly_data$studyweek,
    date              = weekly_data$date,
    cases_observed    = weekly_data$cases,
    population        = weekly_data$population,
    incidence_observed = weekly_data$cases / weekly_data$population *
                         100000,
    fitted_log        = pred$fit,
    fitted_rate       = exp(pred$fit) / weekly_data$population * 100000,
    fitted_lower      = exp(pred$fit - 1.96 * pred$se.fit) /
                        weekly_data$population * 100000,
    fitted_upper      = exp(pred$fit + 1.96 * pred$se.fit) /
                        weekly_data$population * 100000
  )
}
