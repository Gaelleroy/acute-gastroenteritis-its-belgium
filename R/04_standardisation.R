# 04_standardisation.R
#
# Direct AND indirect standardisation of province-level incidence
# rates, with three reference populations and a sensitivity analysis
# on age-grouping choice.
#
# This is the longest single script in the pipeline because it is the
# main teaching artifact.
#
# ===================================================================
# Background: why we standardise at all
# ===================================================================
#
# Compare two provinces: Luxembourg has an older population than
# Antwerp. Luxembourg's crude incidence of acute gastroenteritis
# could be lower not because Luxembourgers are at lower risk per
# person, but because they have fewer children (age group with
# high risk). A crude comparison would blame Antwerp for its
# demographics.
#
# Standardisation removes this confounding by comparing the two
# provinces as if they had the SAME age structure. The output is a
# rate (direct) or a ratio (indirect) that is apples to apples.
#
# ===================================================================
# Direct vs indirect: the two recipes
# ===================================================================
#
# DIRECT standardisation:
#
#   1. Compute age-specific rates in each province: r_prov_i
#   2. Take a STANDARD POPULATION with known age distribution: P_i
#   3. Direct-standardised rate = sum_i (r_prov_i * P_i) / sum_i (P_i)
#
#   Interpretation: "If this province had the same age structure as
#   the standard, what would its rate be?"
#
# INDIRECT standardisation (gives an SIR):
#
#   1. Take REFERENCE RATES (from a well-studied or pooled population):
#      r_ref_i
#   2. Apply them to this province's age structure: Expected =
#      sum_i (r_ref_i * N_prov_i)
#   3. Count Observed cases in this province.
#   4. SIR = Observed / Expected (times 100 if expressed as a
#      percentage).
#
#   Interpretation: "Compared to a reference population with these
#   age-specific rates, does this province have more or fewer cases
#   than expected given its age structure?"
#
# ===================================================================
# Why both
# ===================================================================
#
# Direct gives you a province-specific standardised rate you can plot
# and compare across years. It needs enough cases per age cell to
# give stable r_prov_i, otherwise it is noisy.
#
# Indirect gives you an SIR (a ratio), which is more stable in small
# subgroups and is the standard output of life-insurance mortality
# work (the SMR).
#
# Reporting both and showing they agree is a robustness check.
#
# ===================================================================
# Our three reference populations
# ===================================================================
#
#   reference_pooled      age-specific rates pooled across 2019 to 2022
#                         (internal reference; replicates the thesis)
#   reference_prepandemic age-specific rates from 2019 only
#                         (natural pandemic-impact interpretation)
#   reference_esp2013     European Standard Population 2013, aggregated
#                         to our age bands (international comparator)

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(purrr)
})

# -------------------------------------------------------------------
# Reference population helpers
# -------------------------------------------------------------------

# Internal pooled rates from the whole study period.
build_reference_pooled <- function(panel) {
  panel |>
    dplyr::group_by(.data$age) |>
    dplyr::summarise(
      rate_ref = sum(.data$cases) / sum(.data$population),
      .groups = "drop"
    )
}

# Pre-pandemic rates: 2019 only.
build_reference_prepandemic <- function(panel) {
  panel |>
    dplyr::filter(.data$year == 2019) |>
    dplyr::group_by(.data$age) |>
    dplyr::summarise(
      rate_ref = sum(.data$cases) / sum(.data$population),
      .groups = "drop"
    )
}

# European Standard Population 2013, aggregated to our seven age
# bands. ESP2013 is given in five-year bands summing to 100,000; we
# collapse into our wider bands (which are nearly perfect unions of
# ESP bands, so no interpolation is required).
#
# ESP2013 reference:
#   <1      1,000
#   1-4     4,000
#   5-9     5,500
#   10-14   5,500      (so 5-14 total = 11,000)
#   15-19   5,500
#   20-24   6,000
#   25-29   6,000
#   30-34   6,500
#   35-39   7,000
#   40-44   7,000
#   45-49   7,000
#   50-54   7,000
#   55-59   6,500
#   60-64   6,000      (so 20-64 total = 59,000)
#   65-69   5,500
#   70-74   5,000
#   75-79   4,000
#   80-84   2,500      (so 65-84 total = 17,000)
#   85-89   1,500
#   90+     1,000      (so >=85 total = 2,500)
build_reference_esp2013_population <- function() {
  tibble::tibble(
    age = factor(c("<1", "1-4", "5-14", "15-19", "20-64", "65-84", ">=85"),
                 levels = c("<1", "1-4", "5-14", "15-19", "20-64", "65-84", ">=85")),
    population_std = c(1000, 4000, 11000, 5500, 59000, 17000, 2500)
  )
}

# -------------------------------------------------------------------
# DIRECT standardisation
# -------------------------------------------------------------------

# Direct-standardised rate for one province.
# Uses the province's own age-specific rates and applies them to a
# standard population.
direct_rate <- function(panel_one_province, reference_population) {
  age_rates <- panel_one_province |>
    dplyr::group_by(.data$age) |>
    dplyr::summarise(
      cases = sum(.data$cases),
      population = sum(.data$population),
      rate = cases / population,
      .groups = "drop"
    )

  joined <- age_rates |>
    dplyr::inner_join(reference_population, by = "age")

  sum(joined$rate * joined$population_std) / sum(joined$population_std)
}

# Apply direct standardisation to every province.
compute_direct_sir <- function(panel, reference_population) {
  panel |>
    dplyr::group_by(.data$province) |>
    dplyr::group_modify(~ tibble::tibble(
      direct_rate_per_100k = direct_rate(.x, reference_population) * 100000
    )) |>
    dplyr::ungroup()
}

# -------------------------------------------------------------------
# INDIRECT standardisation
# -------------------------------------------------------------------

# For one province and one set of reference rates (age-specific),
# compute Observed and Expected cases, and the SIR = O / E.
indirect_sir_one <- function(panel_one_province, reference_rates) {
  age_counts <- panel_one_province |>
    dplyr::group_by(.data$age) |>
    dplyr::summarise(
      observed = sum(.data$cases),
      population = sum(.data$population),
      .groups = "drop"
    )

  joined <- age_counts |>
    dplyr::inner_join(reference_rates, by = "age")

  observed <- sum(joined$observed)
  expected <- sum(joined$rate_ref * joined$population)
  sir      <- observed / expected
  tibble::tibble(observed = observed, expected = expected, sir = sir)
}

# Apply indirect standardisation to every province.
compute_indirect_sir <- function(panel, reference_rates) {
  panel |>
    dplyr::group_by(.data$province) |>
    dplyr::group_modify(~ indirect_sir_one(.x, reference_rates)) |>
    dplyr::ungroup()
}

# -------------------------------------------------------------------
# Bootstrap confidence intervals
# -------------------------------------------------------------------
#
# Why bootstrap and not Wald?
#
# The classical SIR confidence interval uses the Poisson or normal
# approximation. When some age-province cells have few cases
# (Luxembourg, <1 year), those approximations break. The
# non-parametric bootstrap draws week-level samples with replacement
# and recomputes the SIR, giving an empirical distribution that works
# regardless of small-cell issues.
#
# We resample at the WEEK level (not the row level) to preserve the
# joint structure across provinces and age groups within a week.

bootstrap_sir <- function(panel, reference_rates, B = 1000,
                          type = c("indirect", "direct"),
                          reference_population = NULL,
                          seed = 2026) {
  type <- match.arg(type)
  set.seed(seed)

  unique_weeks <- unique(panel$studyweek)

  replicates <- purrr::map_dfr(seq_len(B), function(b) {
    weeks_b <- sample(unique_weeks, size = length(unique_weeks),
                      replace = TRUE)
    panel_b <- panel |>
      dplyr::filter(.data$studyweek %in% weeks_b)
    if (type == "indirect") {
      compute_indirect_sir(panel_b, reference_rates) |>
        dplyr::mutate(replicate = b)
    } else {
      compute_direct_sir(panel_b, reference_population) |>
        dplyr::mutate(replicate = b)
    }
  })

  summary_col <- if (type == "indirect") "sir" else "direct_rate_per_100k"

  replicates |>
    dplyr::group_by(.data$province) |>
    dplyr::summarise(
      est_lower = quantile(.data[[summary_col]], 0.025, na.rm = TRUE),
      est_upper = quantile(.data[[summary_col]], 0.975, na.rm = TRUE),
      .groups = "drop"
    )
}

# -------------------------------------------------------------------
# Sensitivity: alternative age grouping
# -------------------------------------------------------------------
#
# The thesis grouping is `<1, 1-4, 5-14, 15-19, 20-64, 65-84, >=85`.
# A common alternative collapses to `0-4, 5-19, 20-64, 65-84, >=85`.
# The function recodes age bands; every downstream standardisation
# function already works on the resulting grouping.

collapse_age_grouping <- function(panel) {
  panel |>
    dplyr::mutate(
      age = dplyr::case_when(
        .data$age %in% c("<1", "1-4")      ~ "0-4",
        .data$age %in% c("5-14", "15-19")  ~ "5-19",
        TRUE                                ~ as.character(.data$age)
      ),
      age = factor(age, levels = c("0-4", "5-19", "20-64", "65-84", ">=85"))
    ) |>
    dplyr::group_by(dplyr::across(-c(.data$cases, .data$population,
                                     .data$hospitalisations,
                                     .data$coprocultures,
                                     .data$antibiotics,
                                     .data$incidence_per_100k))) |>
    dplyr::summarise(
      cases = sum(.data$cases),
      population = sum(.data$population),
      hospitalisations = sum(.data$hospitalisations),
      coprocultures = sum(.data$coprocultures),
      antibiotics = sum(.data$antibiotics),
      .groups = "drop"
    ) |>
    dplyr::mutate(
      incidence_per_100k = ifelse(.data$population > 0,
                                  .data$cases / .data$population * 100000,
                                  NA_real_)
    )
}

# -------------------------------------------------------------------
# Convenience: full standardisation grid
# -------------------------------------------------------------------
#
# Produces a tidy data frame of SIRs and standardised rates for every
# combination of (method, reference, age grouping, province).

run_full_standardisation_grid <- function(panel, B = 500) {
  # Panels in each age grouping
  panels <- list(
    thesis_bands    = panel,
    collapsed_bands = collapse_age_grouping(panel)
  )

  # References per panel grouping
  refs <- purrr::map(panels, function(p) {
    list(
      pooled       = build_reference_pooled(p),
      prepandemic  = build_reference_prepandemic(p),
      esp2013_rate = NULL  # ESP has population weights, not rates
    )
  })

  # Indirect SIRs
  indirect_grid <- tidyr::crossing(
    age_grouping = names(panels),
    reference    = c("pooled", "prepandemic")
  ) |>
    purrr::pmap_dfr(function(age_grouping, reference) {
      p <- panels[[age_grouping]]
      r <- refs[[age_grouping]][[reference]]
      est <- compute_indirect_sir(p, r)
      ci  <- bootstrap_sir(p, r, B = B, type = "indirect")
      dplyr::left_join(est, ci, by = "province") |>
        dplyr::mutate(age_grouping = age_grouping,
                      reference    = reference,
                      method       = "indirect") |>
        dplyr::rename(estimate = sir)
    })

  # Direct standardisation against ESP2013 (only valid if the panel
  # age bands can be mapped to ESP). We do thesis bands only; the
  # collapsed bands could be added analogously.
  esp_pop <- build_reference_esp2013_population()
  direct_est <- compute_direct_sir(panel, esp_pop) |>
    dplyr::mutate(age_grouping = "thesis_bands",
                  reference = "esp2013",
                  method = "direct") |>
    dplyr::rename(estimate = direct_rate_per_100k) |>
    dplyr::mutate(observed = NA_real_, expected = NA_real_,
                  est_lower = NA_real_, est_upper = NA_real_) |>
    dplyr::select(dplyr::any_of(names(indirect_grid)))

  dplyr::bind_rows(indirect_grid, direct_est)
}
