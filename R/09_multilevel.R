# 09_multilevel.R
#
# Multilevel (hierarchical) ITS with province-level random effects.
#
# ===================================================================
# What the previous scripts missed
# ===================================================================
#
# 06-08 fit models on the NATIONAL weekly series. That gives one
# intervention effect for Belgium. But the real quantity of interest
# is often: did the lockdown affect all provinces similarly, or were
# some provinces hit harder?
#
# Option A: fit the ITS separately in each province and compare.
# This "no pooling" approach loses efficiency: each province's
# estimate uses only its own data. For small provinces (Luxembourg)
# the resulting estimates are very noisy.
#
# Option B: fit a single pooled ITS on province-week data with
# province as a fixed effect. This "complete pooling" of slopes is
# better, but still assumes all provinces share the same
# intervention effect.
#
# Option C: the hierarchical approach. Province-level random
# intercepts (each province has its own baseline rate drawn from a
# population distribution) and, optionally, random slopes on the
# intervention. Random slopes pool PARTIALLY: Luxembourg's estimate
# is shrunk toward the mean effect, with the amount of shrinkage
# determined by how precise its local estimate is. This is the
# gold-standard approach for province-level heterogeneity.
#
# ===================================================================
# Why glmmTMB
# ===================================================================
#
# - Supports negative binomial directly (family = nbinom2).
# - Supports offsets properly.
# - Handles crossed and nested random effects.
# - Fits by maximum likelihood (Laplace or adaptive Gauss-Hermite),
#   gives correct standard errors and likelihood ratio tests.
# - Faster and more stable than lme4::glmer.nb for this scale.
#
# ===================================================================
# Model specification
# ===================================================================
#
# Random intercept only:
#   cases ~ studyweek + post_lockdown + weeks_since_lockdown +
#           sin1 + cos1 + sin2 + cos2 +
#           offset(log(population)) +
#           (1 | province)
#
# Random intercept + random slope on the intervention:
#   cases ~ ... + (1 + post_lockdown | province)
#
# The latter directly estimates between-province variance in the
# intervention effect, which is the scientifically interesting
# quantity.
#
# ===================================================================
# Pre-specified model selection
# ===================================================================
#
# We fit both and compare by LRT (likelihood ratio test). If the
# random-slope model is significantly better (p < 0.05), we retain
# it and report province-specific effects as empirical Bayes
# predictions (ranef). Otherwise we report the random-intercept
# model and conclude the lockdown effect is homogeneous across
# provinces.

suppressPackageStartupMessages({
  library(dplyr)
  library(glmmTMB)
  library(broom.mixed)
  library(tibble)
})

# -------------------------------------------------------------------
# Build the Fourier terms (same as 07) at province-week level
# -------------------------------------------------------------------
add_fourier_pw <- function(province_week, n_harmonics = 2,
                           period = 52) {
  for (k in seq_len(n_harmonics)) {
    province_week[[paste0("sin", k)]] <-
      sin(2 * pi * k * province_week$week / period)
    province_week[[paste0("cos", k)]] <-
      cos(2 * pi * k * province_week$week / period)
  }
  province_week
}

# -------------------------------------------------------------------
# Fit the random-intercept model
# -------------------------------------------------------------------
fit_multilevel_ri <- function(province_week, n_harmonics = 2) {
  province_week <- add_fourier_pw(province_week, n_harmonics)

  fourier_rhs <- paste(
    paste0("sin", seq_len(n_harmonics)),
    paste0("cos", seq_len(n_harmonics)),
    sep = " + ", collapse = " + "
  )
  f <- stats::as.formula(paste(
    "cases ~ studyweek + post_lockdown + weeks_since_lockdown + ",
    fourier_rhs,
    " + offset(log(population)) + (1 | province)"
  ))

  glmmTMB::glmmTMB(f, family = glmmTMB::nbinom2, data = province_week)
}

# -------------------------------------------------------------------
# Fit the random-intercept + random-slope model
# -------------------------------------------------------------------
fit_multilevel_rs <- function(province_week, n_harmonics = 2) {
  province_week <- add_fourier_pw(province_week, n_harmonics)

  fourier_rhs <- paste(
    paste0("sin", seq_len(n_harmonics)),
    paste0("cos", seq_len(n_harmonics)),
    sep = " + ", collapse = " + "
  )
  f <- stats::as.formula(paste(
    "cases ~ studyweek + post_lockdown + weeks_since_lockdown + ",
    fourier_rhs,
    " + offset(log(population)) + (1 + post_lockdown | province)"
  ))

  glmmTMB::glmmTMB(f, family = glmmTMB::nbinom2, data = province_week)
}

# -------------------------------------------------------------------
# Likelihood ratio test: random slope vs random intercept
# -------------------------------------------------------------------
#
# The models are nested, so the LRT is valid. Caveat: testing
# variance components at the boundary of parameter space (var = 0)
# gives a chi-bar-squared distribution, not chi-square. The anova()
# p-value is conservative but accurate enough for a methods report.

compare_random_structures <- function(ri_model, rs_model) {
  anova_result <- stats::anova(ri_model, rs_model)
  tibble::tibble(
    model          = c("random-intercept", "random-slope"),
    df             = anova_result$Df,
    aic            = anova_result$AIC,
    bic            = anova_result$BIC,
    logLik         = anova_result$logLik,
    chisq          = c(NA, anova_result$Chisq[2]),
    chisq_df       = c(NA, anova_result$`Chi Df`[2]),
    p_value        = c(NA, anova_result$`Pr(>Chisq)`[2])
  )
}

# -------------------------------------------------------------------
# Province-specific intervention effects (empirical Bayes)
# -------------------------------------------------------------------
#
# For a random-slope model, the posterior mean of the province-
# specific post_lockdown coefficient is:
#   (fixed effect) + (province-level BLUP for post_lockdown)
# Both come from ranef() + fixef().

province_specific_effects <- function(rs_model) {
  fe <- glmmTMB::fixef(rs_model)$cond
  re <- glmmTMB::ranef(rs_model)$cond$province

  # Match the fixed and random effect of post_lockdown.
  fixed_effect <- fe[["post_lockdown"]]
  random_effects <- re[["post_lockdown"]]
  names(random_effects) <- rownames(re)

  tibble::tibble(
    province         = names(random_effects),
    fixed_effect     = fixed_effect,
    random_effect    = random_effects,
    total_log_rr     = fixed_effect + random_effects,
    rate_ratio       = exp(fixed_effect + random_effects)
  ) |>
    dplyr::arrange(.data$rate_ratio)
}

# -------------------------------------------------------------------
# Tidy fixed-effect summary
# -------------------------------------------------------------------
summarise_multilevel_fixef <- function(model) {
  broom.mixed::tidy(model, effects = "fixed", conf.int = TRUE) |>
    dplyr::mutate(
      rate_ratio       = exp(.data$estimate),
      rate_ratio_lower = exp(.data$conf.low),
      rate_ratio_upper = exp(.data$conf.high)
    ) |>
    dplyr::select(term, estimate, std.error,
                  rate_ratio, rate_ratio_lower, rate_ratio_upper, p.value)
}

# -------------------------------------------------------------------
# Variance components
# -------------------------------------------------------------------
#
# How large is the between-province variability in the intervention
# effect? Interpret as: the typical province is expected to have a
# lockdown effect that differs by exp(sd) from the national mean.

variance_components <- function(model) {
  vc <- glmmTMB::VarCorr(model)
  # vc is a list; we want the "cond" (conditional, i.e. not zero-
  # inflated) component.
  tibble::as_tibble(
    as.data.frame(vc[["cond"]])
  )
}
