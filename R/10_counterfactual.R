# 10_counterfactual.R
#
# Counterfactual prediction: what would have happened without the
# lockdown?
#
# ===================================================================
# The purpose
# ===================================================================
#
# The ITS coefficients give the intervention effect averaged over
# the whole post-intervention window. A policymaker usually wants
# the stronger visual: the counterfactual trajectory. "Here is what
# the data actually showed. Here is what the model says would have
# happened if the lockdown had not occurred. The gap is the
# cumulative effect."
#
# This is the single most important figure in the final report.
#
# ===================================================================
# The recipe
# ===================================================================
#
# 1. Fit the seasonal model (script 07) on the PRE-INTERVENTION data
#    only. Use the fit to characterise the baseline process:
#    intercept, pre-period trend, seasonality.
#
# 2. Extend the same model's design matrix into the post-intervention
#    window, but WITH post_lockdown = 0 and weeks_since_lockdown = 0.
#    This forces the model to continue as if the intervention never
#    happened.
#
# 3. Predict on this extended design with the fitted coefficients.
#    Include uncertainty by simulating from the asymptotic
#    distribution of the fitted parameters (parametric bootstrap).
#
# 4. Plot observed, fitted-counterfactual, and uncertainty band.
#
# ===================================================================
# Why not fit on the whole series and set post_lockdown = 0?
# ===================================================================
#
# Because the post-intervention data would contaminate the fit:
# the model would try to accommodate the observed drop by distorting
# the pre-intervention trend. Fitting on pre-only keeps the
# counterfactual honest.
#
# ===================================================================
# Why parametric bootstrap rather than analytic SE?
# ===================================================================
#
# For a linear predictor, mu = X %*% beta, the asymptotic variance of
# predicted mu is X %*% vcov(beta) %*% t(X). Back-transformed through
# exp(), the delta-method CIs are approximate. Parametric bootstrap
# (sample beta_b from N(beta_hat, vcov), compute mu_b, repeat) gives
# exact CIs on the rate scale for free, and can be extended to
# include NB dispersion uncertainty if desired.

suppressPackageStartupMessages({
  library(dplyr)
  library(MASS)
  library(mvtnorm)
  library(tibble)
  library(ggplot2)
})

# -------------------------------------------------------------------
# Fit the pre-intervention seasonal model
# -------------------------------------------------------------------
fit_preintervention_model <- function(weekly_data, n_harmonics = 2,
                                      period = 52) {
  pre <- weekly_data |>
    dplyr::filter(.data$post_lockdown == 0)

  for (k in seq_len(n_harmonics)) {
    pre[[paste0("sin", k)]] <- sin(2 * pi * k * pre$week / period)
    pre[[paste0("cos", k)]] <- cos(2 * pi * k * pre$week / period)
  }

  if (n_harmonics > 0) {
    fourier_rhs <- paste(
      paste0("sin", seq_len(n_harmonics)),
      paste0("cos", seq_len(n_harmonics)),
      sep = " + ", collapse = " + "
    )
    rhs <- paste("studyweek", fourier_rhs, sep = " + ")
  } else {
    rhs <- "studyweek"
  }

  f <- stats::as.formula(paste(
    "cases ~", rhs, "+ offset(log(population))"
  ))

  MASS::glm.nb(f, data = pre)
}

# -------------------------------------------------------------------
# Build the counterfactual design matrix for the full series
# -------------------------------------------------------------------
build_counterfactual_frame <- function(weekly_data, n_harmonics = 2,
                                       period = 52) {
  cf <- weekly_data
  for (k in seq_len(n_harmonics)) {
    cf[[paste0("sin", k)]] <- sin(2 * pi * k * cf$week / period)
    cf[[paste0("cos", k)]] <- cos(2 * pi * k * cf$week / period)
  }
  cf
}

# -------------------------------------------------------------------
# Parametric-bootstrap counterfactual prediction
# -------------------------------------------------------------------
#
# Returns a tidy data frame: each row is a study week with observed
# cases, counterfactual median, and 2.5 / 97.5 percentile bands.

predict_counterfactual <- function(model, weekly_data,
                                   n_harmonics = 2,
                                   B = 1000, seed = 2026) {
  set.seed(seed)

  cf <- build_counterfactual_frame(weekly_data, n_harmonics)

  # Design matrix of the fitted model, applied to the full series.
  design <- stats::model.matrix(
    stats::formula(model)[-2],  # drop LHS so we get X only
    data = cf
  )
  offset_term <- log(cf$population)

  beta_hat <- stats::coef(model)
  Sigma    <- stats::vcov(model)

  beta_samples <- mvtnorm::rmvnorm(B, mean = beta_hat, sigma = Sigma)

  # B x T matrix of linear predictors.
  lp_samples <- beta_samples %*% t(design) +
                matrix(offset_term, nrow = B,
                       ncol = length(offset_term), byrow = TRUE)

  # Expected counts per sample.
  mu_samples <- exp(lp_samples)

  # Guard against pathological bootstrap draws (see cumulative_effect
  # for the rationale).
  max_plausible <- 50 * max(cf$cases, na.rm = TRUE)
  pathological  <- apply(mu_samples, 1, function(row) any(row > max_plausible))
  mu_samples    <- mu_samples[!pathological, , drop = FALSE]

  # For a count prediction interval we would add negative-binomial
  # noise around each mu_samples draw. For a CI around the expected
  # count we just summarise mu_samples.
  summary_fun <- function(x) {
    quantile(x, c(0.025, 0.5, 0.975), na.rm = TRUE)
  }
  cf_summary <- apply(mu_samples, 2, summary_fun)

  tibble::tibble(
    studyweek        = cf$studyweek,
    date             = cf$date,
    cases_observed   = cf$cases,
    population       = cf$population,
    cf_median        = cf_summary["50%",  ],
    cf_lower         = cf_summary["2.5%", ],
    cf_upper         = cf_summary["97.5%", ],
    observed_rate    = cf$cases / cf$population * 100000,
    cf_rate_median   = cf_summary["50%",  ] / cf$population * 100000,
    cf_rate_lower    = cf_summary["2.5%", ] / cf$population * 100000,
    cf_rate_upper    = cf_summary["97.5%", ] / cf$population * 100000,
    post_lockdown    = cf$post_lockdown
  )
}

# -------------------------------------------------------------------
# Cumulative effect
# -------------------------------------------------------------------
#
# The sum of (counterfactual - observed) over the post-intervention
# window is the total number of consultations "prevented" (or
# unobserved) due to the lockdown. Confidence interval comes from
# the same bootstrap draws.

cumulative_effect <- function(model, weekly_data, n_harmonics = 2,
                              B = 1000, seed = 2026) {
  set.seed(seed)

  cf <- build_counterfactual_frame(weekly_data, n_harmonics)
  post_idx <- which(cf$post_lockdown == 1)

  design <- stats::model.matrix(stats::formula(model)[-2], data = cf)
  offset_term <- log(cf$population)

  beta_hat <- stats::coef(model)
  Sigma    <- stats::vcov(model)
  beta_samples <- mvtnorm::rmvnorm(B, mean = beta_hat, sigma = Sigma)

  lp_samples <- beta_samples %*% t(design) +
                matrix(offset_term, nrow = B,
                       ncol = length(offset_term), byrow = TRUE)
  mu_samples <- exp(lp_samples)

  # Guard against pathological bootstrap draws. On short pre-
  # intervention windows (e.g. 24 weeks) the fitted coefficient
  # covariance is nearly singular; a handful of extreme draws
  # dominate the quantile calculation. Drop replicates whose peak
  # expected count exceeds 50x the observed maximum, which is well
  # outside any plausible counterfactual.
  max_plausible <- 50 * max(cf$cases, na.rm = TRUE)
  pathological  <- apply(mu_samples, 1, function(row) any(row > max_plausible))
  mu_samples    <- mu_samples[!pathological, , drop = FALSE]

  observed_post_total <- sum(cf$cases[post_idx])
  cf_post_totals <- rowSums(mu_samples[, post_idx, drop = FALSE])
  effect_samples <- cf_post_totals - observed_post_total

  tibble::tibble(
    observed_post_total = observed_post_total,
    cf_post_median      = median(cf_post_totals),
    cf_post_lower       = quantile(cf_post_totals, 0.025),
    cf_post_upper       = quantile(cf_post_totals, 0.975),
    effect_median       = median(effect_samples),
    effect_lower        = quantile(effect_samples, 0.025),
    effect_upper        = quantile(effect_samples, 0.975),
    effect_relative     = median(effect_samples) /
                          median(cf_post_totals)
  )
}

# -------------------------------------------------------------------
# Counterfactual plot
# -------------------------------------------------------------------
plot_counterfactual <- function(cf_frame,
                                lockdown_date = as.Date("2020-03-18")) {
  ggplot2::ggplot(cf_frame,
                  ggplot2::aes(.data$date)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$cf_rate_lower,
                                      ymax = .data$cf_rate_upper),
                         alpha = 0.2, fill = "steelblue") +
    ggplot2::geom_line(ggplot2::aes(y = .data$cf_rate_median),
                       colour = "steelblue", linewidth = 0.5) +
    ggplot2::geom_line(ggplot2::aes(y = .data$observed_rate),
                       colour = "black", linewidth = 0.4) +
    ggplot2::geom_vline(xintercept = as.numeric(lockdown_date),
                        linetype = "dashed", colour = "red") +
    ggplot2::labs(
      x = NULL,
      y = "Weekly incidence per 100,000 covered",
      title = "Observed vs counterfactual (no-lockdown) incidence",
      subtitle = "Band: 95% CI from parametric bootstrap of the pre-intervention model"
    ) +
    ggplot2::theme_minimal(base_size = 11)
}
