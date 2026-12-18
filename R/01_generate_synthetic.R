# 01_generate_synthetic.R
#
# Produce a synthetic weekly panel of acute gastroenteritis counts
# that matches the shape and scale of the real sentinel-network data,
# but contains no identifiable or proprietary information.
#
# Why do we generate synthetic data at all?
#
#   Reproducibility. Anyone who clones this repo can run the entire
#   pipeline end to end without data access. The synthetic file is
#   seeded, so results are deterministic.
#
#   Teaching. The data-generating process (DGP) below makes explicit
#   the structure we expect the real analyses to recover. You should
#   be able to read this script and predict what the subsequent
#   models will find.
#
#   Methodological honesty. Running the pipeline on simulated data
#   where we know the truth lets us verify our models recover the
#   parameters we put in. If the ITS says the lockdown reduced
#   incidence by 60 percent and we simulated a 55 percent reduction,
#   the method is working as intended.
#
# The output is a single CSV at data/synthetic/panel.csv with the
# same columns as the real data and realistic order of magnitude.

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(readr)
})

set.seed(20261217)  # change the seed only if you want different data

# -------------------------------------------------------------------
# Structural choices
# -------------------------------------------------------------------

# Belgium has 11 territorial units typically used in surveillance:
# the 10 provinces plus Brussels-Capital. Brussels is technically a
# region, not a province, but for incidence calculations it is treated
# as a unit of the same hierarchical level.
provinces <- c(
  "Antwerpen", "Brussels", "BrabantWallon", "Hainaut", "Liege",
  "Limburg", "Luxembourg", "Namur", "OostVlaanderen",
  "VlaamsBrabant", "WestVlaanderen"
)

# Regions (used in some descriptive breakdowns).
# B = Brussels-Capital, V = Flanders, W = Wallonia.
province_region <- c(
  Antwerpen = "V", Brussels = "B", BrabantWallon = "W",
  Hainaut = "W", Liege = "W", Limburg = "V", Luxembourg = "W",
  Namur = "W", OostVlaanderen = "V", VlaamsBrabant = "V",
  WestVlaanderen = "V"
)

# Age groups as used in the real surveillance output. We preserve
# these exact bands so the pipeline downstream can match the real
# data without renaming.
age_groups <- c("0", "1_4", "5_14", "15_19", "20_64", "65_84", "85p")

# Study window: 2019-W40 through 2022-W52, matching the real study.
# Week numbers are ISO weeks. Year-week combinations are generated
# explicitly rather than by date arithmetic to avoid edge cases
# around 2020-W53 (ISO week count varies year to year).
week_grid <- tibble::tibble(
  year = c(rep(2019, 13), rep(2020, 53), rep(2021, 52), rep(2022, 52)),
  week = c(40:52, 1:53, 1:52, 1:52)
) |>
  dplyr::mutate(
    # time t is weeks since the start of the study
    t = dplyr::row_number(),
    # studyweek: integer 1..170
    studyweek = t
  )

n_weeks <- nrow(week_grid)  # 170 weeks

# Full panel: every combination of (week, province).
# Age-stratified counts will be generated inside each panel row.
panel <- tidyr::crossing(
  week_grid,
  province = provinces
) |>
  dplyr::mutate(region = province_region[province])

# -------------------------------------------------------------------
# Population denominators per week per province per age group
# -------------------------------------------------------------------
#
# These are the "GP-covered populations" that act as offsets in the
# regression. In the real data they are computed as (province
# population) * (participating GPs / total GPs) * (age fraction).
# For the synthetic data we pick plausible numbers: Belgian provinces
# vary from ~280k (Luxembourg) to ~1.9M (Antwerp), the sentinel
# network covers roughly 0.85 percent, and age fractions are set
# approximately to the Belgian demographic pyramid.

province_population <- c(
  Antwerpen = 1870000, Brussels = 1210000, BrabantWallon = 410000,
  Hainaut = 1340000, Liege = 1110000, Limburg = 880000,
  Luxembourg = 290000, Namur = 500000, OostVlaanderen = 1530000,
  VlaamsBrabant = 1160000, WestVlaanderen = 1210000
)

# Approximate age fractions (should sum to 1 within each province).
# These broadly match Belgian demographic data; small differences
# across provinces are ignored for simplicity.
age_fractions <- c(
  "0" = 0.011, "1_4" = 0.044, "5_14" = 0.114,
  "15_19" = 0.057, "20_64" = 0.585, "65_84" = 0.156, "85p" = 0.033
)
stopifnot(abs(sum(age_fractions) - 1) < 0.01)

# Sentinel coverage: fraction of each province's population seen by
# the network each week. Real-world coverage varies 0.5 to 1.2 percent;
# we use 0.85 percent as the baseline with mild noise per week.
mean_coverage <- 0.0085

# -------------------------------------------------------------------
# Age-specific weekly incidence (true rates)
# -------------------------------------------------------------------
#
# These are the TRUE rates we are planting in the data. Downstream
# models should recover something close to these in the baseline
# weeks. All rates are per person per week.
#
# The pattern (high in the very young and the very old, elevated in
# working-age because of childcare and occupational exposure) is the
# empirical epidemiological shape of acute gastroenteritis.

baseline_rate_by_age <- c(
  "0"     = 0.0040,
  "1_4"   = 0.0030,
  "5_14"  = 0.0012,
  "15_19" = 0.0022,
  "20_64" = 0.0020,
  "65_84" = 0.0008,
  "85p"   = 0.0012
)

# -------------------------------------------------------------------
# Time-varying effects
# -------------------------------------------------------------------
#
# These are the STRUCTURAL effects we are planting in the data.
# Models should recover something close to these.
#
#   trend: slow drift in reporting volume over the study window.
#     Reflects sentinel-network turnover and general reporting fatigue.
#     A value of 0 means no drift.
#
#   seasonality: amplitude of the sinusoidal yearly cycle on the log
#     scale. 0.4 means peaks are exp(0.4) = 49% above the yearly mean
#     and troughs are exp(-0.4) = 33% below. Peak is set at week 3
#     (late January) which is empirically where AGE peaks in Europe.
#
#   lockdown_effect: multiplicative effect of the first lockdown on
#     the hazard. 0.35 means a 65% reduction in reported incidence
#     post-lockdown. Applied as a step change starting at week 25
#     (study time index), which maps to mid-March 2020.
#
#   lockdown_slope_change: does the post-lockdown slope differ from
#     pre-lockdown? Set to a small positive value to reflect gradual
#     recovery.
#
#   overdispersion (phi): negative binomial size parameter. Smaller
#     phi means more variance beyond Poisson. 10 is typical for
#     weekly surveillance counts.

trend                 <- -0.0005  # log counts per week, slight drift
seasonality_amplitude <- 0.40     # log scale
seasonality_peak_week <- 3        # late January
lockdown_effect       <- 0.35     # 65% reduction
lockdown_slope_change <- 0.001    # mild recovery
lockdown_week         <- 25       # study-time index (mid-March 2020)
phi                   <- 10       # negative binomial size

# -------------------------------------------------------------------
# Province random effects
# -------------------------------------------------------------------
#
# In reality Flemish provinces reported more AGE than Wallonia and
# Brussels. Part of that is sentinel-network coverage heterogeneity,
# part is likely real (density, demographics, co-reporting). We
# plant a gradient explicitly so downstream multilevel models can
# recover it.

province_log_offset <- c(
  Antwerpen = 0.10, Brussels = -0.45, BrabantWallon = -0.25,
  Hainaut = -0.15, Liege = -0.10, Limburg = 0.05, Luxembourg = -0.20,
  Namur = -0.20, OostVlaanderen = 0.15, VlaamsBrabant = 0.00,
  WestVlaanderen = 0.10
)

# -------------------------------------------------------------------
# Main simulation loop
# -------------------------------------------------------------------
#
# Approach: for each (week, province, age group) combination, compute
# the true expected count under our DGP, then draw an observed count
# from a negative binomial with that mean and the fixed overdispersion.

long_panel <- tidyr::crossing(
  panel,
  age = age_groups
) |>
  dplyr::mutate(
    # Denominator for this cell
    population = round(
      province_population[province] *
        age_fractions[age] *
        mean_coverage *
        exp(rnorm(dplyr::n(), 0, 0.05))  # +/- 5% weekly jitter in coverage
    ),
    # Baseline rate for this age
    baseline_rate = baseline_rate_by_age[age],
    # Trend on log scale
    log_trend = trend * studyweek,
    # Seasonality (shifted so peak occurs at seasonality_peak_week)
    log_season = seasonality_amplitude *
      cos(2 * pi * (week - seasonality_peak_week) / 52),
    # Intervention terms
    post_lockdown = as.integer(studyweek >= lockdown_week),
    log_intervention =
      log(lockdown_effect) * post_lockdown +
      lockdown_slope_change * pmax(0, studyweek - lockdown_week),
    # Province fixed effect (random-looking but seeded)
    log_province = province_log_offset[province],
    # Assemble log of expected rate
    log_expected_rate =
      log(baseline_rate) + log_trend + log_season +
      log_intervention + log_province,
    expected_rate = exp(log_expected_rate),
    # Expected count = rate times population
    expected_count = expected_rate * population
  ) |>
  # Draw observed count from negative binomial
  dplyr::mutate(
    cases = rnbinom(dplyr::n(), size = phi, mu = expected_count)
  ) |>
  # Clean up: drop intermediate columns, keep only what the real file has
  dplyr::select(
    season = year,  # placeholder; downstream reconstructs the proper season label
    year, week, studyweek, province, region, age, population, cases
  )

# -------------------------------------------------------------------
# Hospitalisations, coprocultures, antibiotics: subclinical signals
# -------------------------------------------------------------------
#
# In the real data, roughly 2 percent of consultations lead to
# antibiotic prescription, 5 percent to coproculture, and <1 percent
# to hospitalisation, with strong age gradients (highest proportions
# at age extremes). We reproduce that structure by sampling binomial
# subsets of cases per cell with age-specific probabilities.

prop_hospi <- c("0" = 0.030, "1_4" = 0.008, "5_14" = 0.003,
                "15_19" = 0.004, "20_64" = 0.006, "65_84" = 0.018,
                "85p" = 0.040)
prop_copro <- c("0" = 0.070, "1_4" = 0.080, "5_14" = 0.030,
                "15_19" = 0.025, "20_64" = 0.040, "65_84" = 0.080,
                "85p" = 0.110)
prop_atb   <- c("0" = 0.010, "1_4" = 0.010, "5_14" = 0.012,
                "15_19" = 0.014, "20_64" = 0.020, "65_84" = 0.030,
                "85p" = 0.025)

long_panel <- long_panel |>
  dplyr::mutate(
    hospitalisations = stats::rbinom(dplyr::n(), size = cases, prob = prop_hospi[age]),
    coprocultures    = stats::rbinom(dplyr::n(), size = cases, prob = prop_copro[age]),
    antibiotics      = stats::rbinom(dplyr::n(), size = cases, prob = prop_atb[age])
  )

# -------------------------------------------------------------------
# Persist
# -------------------------------------------------------------------

dir.create("data/synthetic", showWarnings = FALSE, recursive = TRUE)
readr::write_csv(long_panel, "data/synthetic/panel_long.csv")

message(sprintf(
  "Wrote data/synthetic/panel_long.csv with %s rows (%s weeks x %s provinces x %s age groups).",
  format(nrow(long_panel), big.mark = ","),
  n_weeks, length(provinces), length(age_groups)
))

# Also persist the TRUE parameters we planted, so downstream
# validation scripts can check how close the models got to the DGP.
truth <- tibble::tibble(
  parameter = c(
    "baseline_rate_0", "baseline_rate_1_4", "baseline_rate_5_14",
    "baseline_rate_15_19", "baseline_rate_20_64",
    "baseline_rate_65_84", "baseline_rate_85p",
    "trend_per_week", "seasonality_amplitude_logscale",
    "seasonality_peak_week",
    "lockdown_multiplicative_effect",
    "lockdown_slope_change", "lockdown_week_study_time",
    "overdispersion_phi"
  ),
  value = c(
    baseline_rate_by_age["0"], baseline_rate_by_age["1_4"],
    baseline_rate_by_age["5_14"], baseline_rate_by_age["15_19"],
    baseline_rate_by_age["20_64"], baseline_rate_by_age["65_84"],
    baseline_rate_by_age["85p"],
    trend, seasonality_amplitude, seasonality_peak_week,
    lockdown_effect, lockdown_slope_change, lockdown_week, phi
  )
)
readr::write_csv(truth, "data/synthetic/truth.csv")
message("Wrote data/synthetic/truth.csv (the DGP parameters we planted).")
