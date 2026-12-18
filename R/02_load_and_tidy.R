# 02_load_and_tidy.R
#
# Read the long panel (synthetic or real, same schema) and derive the
# variables that downstream analyses need.
#
# Why have a load+tidy script at all?
#
#   Single source of truth. Every downstream script calls
#   load_panel() and gets the exact same analytic table. If a
#   variable name changes, it changes in one place.
#
#   Documented transformations. Every derived variable is defined in
#   one function with a comment explaining why it exists. Reviewers
#   and future-you can audit the chain.
#
# The real file at data/raw/panel_long.csv and the synthetic file at
# data/synthetic/panel_long.csv have the same schema, so the loader
# accepts either.

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(lubridate)
})

# Path resolution: prefer real data if present, otherwise synthetic.
default_panel_path <- function() {
  if (file.exists("data/raw/panel_long.csv")) {
    "data/raw/panel_long.csv"
  } else {
    "data/synthetic/panel_long.csv"
  }
}

# Age-group ordering and labels used throughout. The underscored
# levels match the file; the labels are prettier for plots.
AGE_LEVELS <- c("0", "1_4", "5_14", "15_19", "20_64", "65_84", "85p")
AGE_LABELS <- c("<1", "1-4", "5-14", "15-19", "20-64", "65-84", ">=85")

# The first COVID-19 lockdown in Belgium began on 18 March 2020. In
# ISO calendar that is week 12 of 2020. We encode the intervention
# as a step change at the start of that week.
LOCKDOWN_YEAR <- 2020
LOCKDOWN_WEEK <- 12

load_panel <- function(path = default_panel_path()) {
  if (!file.exists(path)) {
    stop("Panel file not found at: ", path,
         "\nRun R/01_generate_synthetic.R first.")
  }

  raw <- readr::read_csv(path, show_col_types = FALSE)

  # The generator emits the calendar-year column as `season` for
  # historical reasons. Normalise to `year` here so the rest of the
  # pipeline can speak a single vocabulary.
  if ("season" %in% names(raw) && !"year" %in% names(raw)) {
    raw <- dplyr::rename(raw, year = "season")
  }

  # studyweek is already 1..170 in the synthetic file. If a real
  # file lacks it, derive it from (year, week) ordering before the
  # mutate pipeline.
  if (!"studyweek" %in% names(raw)) {
    raw$studyweek <- dplyr::dense_rank(
      paste0(raw$year, sprintf("%02d", raw$week))
    )
  }

  raw |>
    dplyr::mutate(
      # Enforce ordered factor for age so plots and tables sort nicely.
      age = factor(.data$age, levels = AGE_LEVELS, labels = AGE_LABELS),

      # Province as factor with Flanders/Wallonia/Brussels region tag.
      province = factor(.data$province),
      region   = factor(.data$region, levels = c("V", "W", "B"),
                        labels = c("Flanders", "Wallonia", "Brussels")),

      # Binary intervention indicator for the first lockdown.
      post_lockdown = dplyr::if_else(
        .data$year > LOCKDOWN_YEAR |
          (.data$year == LOCKDOWN_YEAR & .data$week >= LOCKDOWN_WEEK),
        1L, 0L
      ),

      # Weeks since the intervention (0 for pre-intervention, then
      # 1, 2, 3, ...). Used for slope-change terms in the ITS.
      weeks_since_lockdown = pmax(0L, .data$studyweek -
                                    min(.data$studyweek[.data$post_lockdown == 1])),

      # Date (Monday of ISO week) for plotting.
      date = ISOweek_to_date(.data$year, .data$week),

      # Incidence rate per 100,000 person-weeks.
      incidence_per_100k = ifelse(
        .data$population > 0,
        .data$cases / .data$population * 100000,
        NA_real_
      )
    ) |>
    dplyr::arrange(.data$studyweek, .data$province, .data$age)
}

# Helper: convert (year, ISO week) to the Monday of that week.
# We keep this local rather than relying on ISOweek package for one
# convenience function.
ISOweek_to_date <- function(year, week) {
  # Jan 4 is always in ISO week 1 by definition.
  jan4 <- as.Date(paste0(year, "-01-04"))
  jan4_dow <- as.integer(format(jan4, "%u"))  # 1=Mon..7=Sun
  week1_mon <- jan4 - (jan4_dow - 1)
  week1_mon + (week - 1) * 7
}

# Aggregate across age groups to the week-province level.
# Useful for the national ITS which is the thesis primary analysis.
collapse_to_province_week <- function(panel) {
  panel |>
    dplyr::group_by(.data$studyweek, .data$year, .data$week, .data$date,
                    .data$province, .data$region,
                    .data$post_lockdown, .data$weeks_since_lockdown) |>
    dplyr::summarise(
      cases = sum(.data$cases, na.rm = TRUE),
      population = sum(.data$population, na.rm = TRUE),
      hospitalisations = sum(.data$hospitalisations, na.rm = TRUE),
      coprocultures = sum(.data$coprocultures, na.rm = TRUE),
      antibiotics = sum(.data$antibiotics, na.rm = TRUE),
      .groups = "drop"
    ) |>
    dplyr::mutate(
      incidence_per_100k = ifelse(
        .data$population > 0,
        .data$cases / .data$population * 100000,
        NA_real_
      )
    )
}

# Collapse further to national week level (one row per week).
collapse_to_national_week <- function(panel) {
  collapse_to_province_week(panel) |>
    dplyr::group_by(.data$studyweek, .data$year, .data$week, .data$date,
                    .data$post_lockdown, .data$weeks_since_lockdown) |>
    dplyr::summarise(
      cases = sum(.data$cases),
      population = sum(.data$population),
      hospitalisations = sum(.data$hospitalisations),
      coprocultures = sum(.data$coprocultures),
      antibiotics = sum(.data$antibiotics),
      .groups = "drop"
    ) |>
    dplyr::mutate(
      incidence_per_100k = .data$cases / .data$population * 100000
    )
}
