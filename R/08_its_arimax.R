# 08_its_arimax.R
#
# ITS with explicit autocorrelation adjustment via ARIMAX.
#
# ===================================================================
# Why ARIMAX
# ===================================================================
#
# The seasonal ITS of script 07 captures the mean structure well,
# but its residuals are almost certainly still autocorrelated. If
# this week's residual is positive, next week's is more likely to be
# positive too. The reasons are ordinary:
#
#   - Pathogens take weeks to spread through a population.
#   - Reporting practices carry over across weeks.
#   - Weather and behaviour have multi-week autocorrelation.
#
# When errors are autocorrelated, OLS or GLM standard errors assume
# more independent information than the data actually provide.
# Inference becomes anti-conservative: p-values too small,
# confidence intervals too narrow.
#
# Two broad remedies:
#
#   A) Robust / sandwich standard errors with an HAC estimator
#      (Newey-West type). Keep the GLM mean model as-is, patch the
#      variance.
#
#   B) Model the autocorrelation explicitly with an ARIMA structure.
#      Gives both correct standard errors AND a more efficient point
#      estimate (if the ARIMA structure is right).
#
# We take route B: ARIMAX = ARIMA with external (eXogenous)
# regressors. The ITS covariates (trend, intervention, slope change,
# Fourier terms) become external regressors; the residual structure
# is modelled as an ARIMA(p, d, q) process.
#
# ===================================================================
# Model selection for ARIMA order
# ===================================================================
#
# We use `forecast::auto.arima` which stepwise-searches (p, d, q) by
# AIC. For this application:
#   - d is almost always 0 (the series is not integrated; the trend
#     is captured by the ITS covariates, not by differencing).
#   - p and q are selected automatically. For weekly flu-like data,
#     (2, 0, 1) or (1, 0, 2) often wins.
#
# auto.arima is run WITHOUT seasonal differencing because our
# Fourier terms already handle seasonality.
#
# ===================================================================
# Caveats
# ===================================================================
#
# 1. ARIMA assumes Gaussian residuals. Count data are not Gaussian.
#    For large counts (as in our national weekly series) the normal
#    approximation is adequate after log-transforming. We model
#    log(cases / population) * 1000 (an approximate log-rate per
#    person-mille) rather than counts directly, so the Gaussian
#    assumption is more defensible.
#
#    A fully honest approach would use NB-INGARCH or GAMLSS with AR
#    terms. That is in scope for a methods extension but not the
#    primary analysis.
#
# 2. ARIMAX assumes the external regressors are stationary. The
#    linear trend (studyweek) is not stationary. In practice
#    auto.arima handles this by absorbing the trend into the mean
#    coefficient estimate rather than into the ARIMA part. If this
#    worries you, centre studyweek by subtracting its mean before
#    fitting.
#
# 3. Prediction intervals from ARIMAX are symmetric on the modelled
#    (log-rate) scale, which back-transforms to asymmetric CIs on
#    the rate scale. We report CIs on the rate scale directly.

suppressPackageStartupMessages({
  library(dplyr)
  library(forecast)
  library(tibble)
})

# Build the external regressor matrix for an ARIMAX fit.
# Includes trend, intervention, slope change, and Fourier harmonics.
build_xreg_matrix <- function(weekly_data, n_harmonics = 2,
                              period = 52) {
  x <- matrix(NA_real_, nrow = nrow(weekly_data), ncol = 0)

  x <- cbind(x,
             studyweek = weekly_data$studyweek,
             post_lockdown = weekly_data$post_lockdown,
             weeks_since_lockdown = weekly_data$weeks_since_lockdown)

  for (k in seq_len(n_harmonics)) {
    x <- cbind(x,
               sin(2 * pi * k * weekly_data$week / period),
               cos(2 * pi * k * weekly_data$week / period))
    colnames(x)[(ncol(x) - 1):ncol(x)] <-
      c(paste0("sin", k), paste0("cos", k))
  }

  x
}

# Fit the ARIMAX ITS model on log-rate.
# Returns both the fitted model and the implied rate-ratio summary.
fit_its_arimax <- function(weekly_data, n_harmonics = 2,
                           stepwise = TRUE, approximation = FALSE) {
  # Model the log-rate directly. We add a small nudge of 0.5 to cases
  # to avoid log(0) in rare weeks with zero reports (does not occur
  # at national level but may at province level).
  log_rate <- log((weekly_data$cases + 0.5) /
                  weekly_data$population * 100000)

  xreg <- build_xreg_matrix(weekly_data, n_harmonics)

  mod <- forecast::auto.arima(
    log_rate,
    xreg          = xreg,
    seasonal      = FALSE,      # Fourier handles seasonality
    stepwise      = stepwise,
    approximation = approximation,
    ic            = "aic"
  )

  list(
    model          = mod,
    log_rate       = log_rate,
    xreg           = xreg,
    order          = forecast::arimaorder(mod),
    aic            = mod$aic,
    bic            = mod$bic,
    sigma2         = mod$sigma2
  )
}

# Rate-ratio summary: ARIMAX coefficients on log-rate are already
# log-RRs, so exp() them.
summarise_its_arimax <- function(arimax_fit) {
  mod <- arimax_fit$model
  # xreg coefficients live in mod$coef with original column names.
  xreg_names <- colnames(arimax_fit$xreg)
  coefs <- mod$coef[xreg_names]
  # Robust SE via mod$var.coef if available.
  ses <- sqrt(diag(mod$var.coef)[xreg_names])

  tibble::tibble(
    term             = xreg_names,
    estimate         = coefs,
    std.error        = ses,
    rate_ratio       = exp(coefs),
    rate_ratio_lower = exp(coefs - 1.96 * ses),
    rate_ratio_upper = exp(coefs + 1.96 * ses),
    z                = coefs / ses,
    p_value          = 2 * (1 - stats::pnorm(abs(coefs / ses)))
  )
}

# Report ARIMA order and diagnostic Ljung-Box test.
arimax_diagnostics <- function(arimax_fit, lag = 20) {
  mod <- arimax_fit$model
  lb <- stats::Box.test(stats::residuals(mod),
                        lag = lag, type = "Ljung-Box")
  list(
    order              = arimax_fit$order,
    aic                = arimax_fit$aic,
    bic                = arimax_fit$bic,
    sigma2             = arimax_fit$sigma2,
    ljung_box_stat     = lb$statistic,
    ljung_box_p        = lb$p.value,
    residuals          = stats::residuals(mod)
  )
}

# -------------------------------------------------------------------
# Comparing ARIMAX to the plain seasonal model
# -------------------------------------------------------------------
#
# Because the ARIMAX is on log-rate and the GLM is on counts, direct
# AIC comparison is not valid. What we do instead:
#
#   1. Report estimated ARIMA order and sigma^2 (check residuals are
#      approximately white).
#   2. Report Ljung-Box p-value: should be > 0.05 (fail to reject
#      the null of no residual autocorrelation).
#   3. Compare the point estimates and SEs of the intervention
#      coefficient between ARIMAX and the Seasonal GLM. SEs should
#      be LARGER under ARIMAX if autocorrelation was material. If
#      they are similar, autocorrelation was not biasing inference
#      much, and the simpler GLM model can be preferred.
