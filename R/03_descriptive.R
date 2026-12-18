# 03_descriptive.R
#
# Descriptive summaries that match (and extend) the thesis structure.
#
# Teaching note. There are three kinds of descriptives in an
# epidemiological study, and reviewers want to see all three:
#
#   1. Shape of the data (counts, denominators, missingness).
#      Boring but essential: if a reader cannot tell what population
#      the numerators and denominators refer to, no inference is
#      defensible.
#
#   2. Stratified summaries. Tables of outcome by stratification
#      variables (age, province, year). The thesis Tables 1 to 3.
#
#   3. Temporal signal visualisation. The thesis Figure 3 is the
#      prototype: weekly incidence plotted over time, annotated with
#      intervention markers. This is the single most important
#      diagnostic plot before any model is fitted. If you cannot see
#      the signal in the time series, no model will create one.

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(knitr)
})

# Table 1-equivalent: number of cases and incidence per year, overall
# and by age group. Replicates the thesis Tables 1 and 2 jointly.
table1_cases_by_year_age <- function(panel) {
  panel |>
    dplyr::group_by(.data$year, .data$age) |>
    dplyr::summarise(
      cases = sum(.data$cases),
      population_weeks = sum(.data$population),
      incidence_per_100k = cases / population_weeks * 100000,
      .groups = "drop"
    )
}

# Table 2-equivalent: cases per province per year.
table2_cases_by_province_year <- function(panel) {
  panel |>
    dplyr::group_by(.data$year, .data$province) |>
    dplyr::summarise(
      cases = sum(.data$cases),
      population_weeks = sum(.data$population),
      incidence_per_100k = cases / population_weeks * 100000,
      .groups = "drop"
    )
}

# Proportions of hospitalisation, coproculture, antibiotics per age.
# These are the "severity indicators" shown as thesis Figures 4 to 6.
proportions_by_age <- function(panel) {
  panel |>
    dplyr::group_by(.data$age) |>
    dplyr::summarise(
      cases = sum(.data$cases),
      p_hospi = sum(.data$hospitalisations) / cases * 100,
      p_copro = sum(.data$coprocultures)    / cases * 100,
      p_atb   = sum(.data$antibiotics)      / cases * 100,
      .groups = "drop"
    )
}

# Figure 1-equivalent: weekly national incidence over time, shaded
# by year, with lockdown vertical line.
plot_weekly_incidence <- function(panel,
                                  lockdown_date = as.Date("2020-03-18")) {
  national_week <- collapse_to_national_week(panel)
  ggplot2::ggplot(national_week,
                  ggplot2::aes(.data$date, .data$incidence_per_100k)) +
    ggplot2::geom_line(linewidth = 0.4) +
    ggplot2::geom_vline(xintercept = as.numeric(lockdown_date),
                        linetype = "dashed", colour = "red") +
    ggplot2::annotate("text", x = lockdown_date, y = Inf,
                      label = " first lockdown", hjust = 0, vjust = 1.4,
                      colour = "red", size = 3) +
    ggplot2::labs(x = NULL,
                  y = "Weekly incidence per 100,000 covered") +
    ggplot2::theme_minimal(base_size = 11)
}

# Figure 2-equivalent: weekly incidence stratified by age group.
plot_weekly_incidence_by_age <- function(panel,
                                        lockdown_date = as.Date("2020-03-18")) {
  by_age <- panel |>
    dplyr::group_by(.data$date, .data$age) |>
    dplyr::summarise(
      cases = sum(.data$cases),
      population = sum(.data$population),
      incidence_per_100k = cases / population * 100000,
      .groups = "drop"
    )
  ggplot2::ggplot(by_age,
                  ggplot2::aes(.data$date, .data$incidence_per_100k,
                               colour = .data$age)) +
    ggplot2::geom_line(linewidth = 0.4) +
    ggplot2::geom_vline(xintercept = as.numeric(lockdown_date),
                        linetype = "dashed", colour = "red") +
    ggplot2::labs(x = NULL,
                  y = "Weekly incidence per 100,000 covered",
                  colour = "Age group") +
    ggplot2::theme_minimal(base_size = 11)
}
