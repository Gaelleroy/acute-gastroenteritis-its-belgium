# 07_its_seasonality.R
#
# ITS with explicit seasonality via Fourier terms.
#
# ===================================================================
# Why add seasonality?
# ===================================================================
#
# The basic ITS model (script 06) assumes a straight line through
# the pre-intervention period, broken at the intervention. But
# acute gastroenteritis has a strong, approximately sinusoidal
# annual cycle: peak in winter (norovirus, rotavirus, winter
# respiratory virus co-circulation), trough in late summer.
#
# If the pre-intervention window spans different weeks of the year
# than the post-intervention window (and it does: the thesis has
# ~24 pre-intervention weeks that cover Oct-Mar, versus ~146 post
# weeks that cover all seasons), the fitted "pre-intervention
# trend" is biased by uneven season coverage.
#
# Concretely: if your pre-period is mostly winter weeks and your
# post-period is mostly non-winter weeks, the model will blame the
# intervention for a drop that is actually just seasonality.
#
# ===================================================================
# Fourier terms, simply
# ===================================================================
#
# Any periodic function of period P can be approximated by a sum of
# sines and cosines at harmonic frequencies of P. For a weekly
# series with yearly period:
#
#   sin(2*pi*k*week/52), cos(2*pi*k*week/52)   for k = 1, 2, ...
#
# Each (sin, cos) pair at harmonic k together captures a sinusoid of
# arbitrary amplitude and phase at frequency k cycles per year.
#
# For a single dominant yearly cycle (acute gastroenteritis, flu,
# most seasonal diseases), k = 1 is usually enough. For sharper
# peaks (such as RSV) or biannual patterns, add k = 2 or k = 3.
#
# We use k = 1 and k = 2 as a default: the second harmonic captures
# any skewness of the winter peak (the peak is often sharper than a
# pure sinusoid).
#
# ===================================================================
# Why Fourier and not dummy variables for each week?
# ===================================================================
#
# Three reasons:
#
#   1. Degrees of freedom. 52 week dummies is a lot of parameters.
#      Two Fourier harmonics is four parameters.
#   2. Smoothness. Dummies give a jagged seasonal curve; Fourier is
#      smooth, which is biologically plausible.
#   3. Extrapolation. Dummies cannot predict week 53 of a 52-week
#      year. Fourier works at any fractional week.

suppressPackageStartupMessages({
  library(dplyr)
  library(MASS)
  library(broom)
  library(tibble)
})

# Add Fourier terms to a weekly data frame.
# Default to two harmonics; set n_harmonics = 1 for a single
# sinusoid.
add_fourier_terms <- function(weekly_data, n_harmonics = 2,
                              period = 52) {
  stopifnot("week" %in% names(weekly_data))

  for (k in seq_len(n_harmonics)) {
    weekly_data[[paste0("sin", k)]] <-
      sin(2 * pi * k * weekly_data$week / period)
    weekly_data[[paste0("cos", k)]] <-
      cos(2 * pi * k * weekly_data$week / period)
  }
  weekly_data
}

# Fit the seasonal ITS model.
# Same structure as fit_its_basic, plus Fourier terms.
fit_its_seasonal <- function(weekly_data, n_harmonics = 2) {
  weekly_data <- add_fourier_terms(weekly_data, n_harmonics)

  fourier_terms <- paste0(
    rep(c("sin", "cos"), n_harmonics),
    rep(seq_len(n_harmonics), each = 2)
  )
  rhs <- paste(
    c("studyweek", "post_lockdown", "weeks_since_lockdown",
      fourier_terms),
    collapse = " + "
  )
  formula <- stats::as.formula(
    paste("cases ~", rhs, "+ offset(log(population))")
  )

  MASS::glm.nb(formula, data = weekly_data)
}

# -------------------------------------------------------------------
# How to decide the number of harmonics
# -------------------------------------------------------------------
#
# Fit models with 1, 2, 3 harmonics and compare by AIC. The lowest
# AIC wins, with a preference for parsimony when AIC differences
# are within ~2 units. BIC is more aggressive about parsimony and
# can be reported as a secondary check.

compare_harmonics <- function(weekly_data, max_harmonics = 4) {
  results <- purrr::map_dfr(seq_len(max_harmonics), function(k) {
    mod <- fit_its_seasonal(weekly_data, n_harmonics = k)
    tibble::tibble(
      n_harmonics = k,
      aic         = stats::AIC(mod),
      bic         = stats::BIC(mod),
      logLik      = as.numeric(stats::logLik(mod)),
      df          = attr(stats::logLik(mod), "df")
    )
  })
  results |>
    dplyr::mutate(
      delta_aic = .data$aic - min(.data$aic),
      delta_bic = .data$bic - min(.data$bic)
    )
}

# -------------------------------------------------------------------
# Tidy summary with rate ratios
# -------------------------------------------------------------------

summarise_its_seasonal <- function(model) {
  broom::tidy(model, conf.int = TRUE) |>
    dplyr::mutate(
      rate_ratio       = exp(.data$estimate),
      rate_ratio_lower = exp(.data$conf.low),
      rate_ratio_upper = exp(.data$conf.high)
    ) |>
    dplyr::select(term, estimate, std.error,
                  rate_ratio, rate_ratio_lower, rate_ratio_upper, p.value)
}

# -------------------------------------------------------------------
# Predicted vs observed
# -------------------------------------------------------------------

its_seasonal_fitted_frame <- function(model, weekly_data,
                                      n_harmonics = 2) {
  weekly_data <- add_fourier_terms(weekly_data, n_harmonics)
  pred <- stats::predict(model, newdata = weekly_data,
                         type = "link", se.fit = TRUE)
  tibble::tibble(
    studyweek          = weekly_data$studyweek,
    date               = weekly_data$date,
    cases_observed     = weekly_data$cases,
    population         = weekly_data$population,
    incidence_observed = weekly_data$cases / weekly_data$population *
                         100000,
    fitted_rate        = exp(pred$fit) / weekly_data$population * 100000,
    fitted_lower       = exp(pred$fit - 1.96 * pred$se.fit) /
                         weekly_data$population * 100000,
    fitted_upper       = exp(pred$fit + 1.96 * pred$se.fit) /
                         weekly_data$population * 100000
  )
}

# -------------------------------------------------------------------
# Deseasonalised series for diagnostic plots
# -------------------------------------------------------------------
#
# Subtract the fitted seasonal component so the ITS structure can be
# seen cleanly. Useful for inspecting whether residual trend / step
# / slope-change terms are being captured.
#
# Procedure:
#   1. Fit full model.
#   2. Build a prediction with the seasonal coefficients zeroed.
#   3. Residual = observed - fitted_without_season gives the series
#      stripped of the yearly cycle.

deseasonalise <- function(model, weekly_data, n_harmonics = 2) {
  weekly_data <- add_fourier_terms(weekly_data, n_harmonics)

  # Copy the model and zero out the seasonal coefficients.
  coefs <- stats::coef(model)
  season_terms <- grep("^(sin|cos)", names(coefs), value = TRUE)
  coefs[season_terms] <- 0

  # Reconstruct linear predictor manually.
  design <- stats::model.matrix(model, data = weekly_data)
  lp_no_season <- as.vector(design %*% coefs) +
                  log(weekly_data$population)

  tibble::tibble(
    studyweek       = weekly_data$studyweek,
    date            = weekly_data$date,
    cases_observed  = weekly_data$cases,
    expected_no_season = exp(lp_no_season),
    deseasonalised_incidence =
      weekly_data$cases / weekly_data$population * 100000 -
      (exp(stats::predict(model, newdata = weekly_data,
                          type = "link")) -
       exp(lp_no_season)) / weekly_data$population * 100000
  )
}
