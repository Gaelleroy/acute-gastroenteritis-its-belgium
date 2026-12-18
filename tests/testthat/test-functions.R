# Function-contract tests. These check that core helpers return the
# right structure and behave sensibly on toy inputs.

library(testthat)
suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
})

source("../../R/02_load_and_tidy.R")
source("../../R/04_standardisation.R")
source("../../R/05_spatial.R")
source("../../R/06_its_basic.R")

# -------------------------------------------------------------------
# Standardisation
# -------------------------------------------------------------------

test_that("direct_rate recovers the reference-population average", {
  # Two age groups, equal rates: direct rate equals that common rate
  # regardless of standard-population weights.
  panel <- tibble::tibble(
    age        = factor(c("young", "old")),
    cases      = c(10, 20),
    population = c(1000, 2000)   # rate = 0.01 in both
  )
  ref <- tibble::tibble(
    age = factor(c("young", "old")),
    population_std = c(1, 3)     # arbitrary weights
  )
  expect_equal(direct_rate(panel, ref), 0.01, tolerance = 1e-10)
})

test_that("indirect SIR equals one when reference equals province", {
  panel <- tibble::tibble(
    age        = factor(c("young", "old")),
    cases      = c(10, 20),
    population = c(1000, 2000)
  )
  ref_rates <- tibble::tibble(
    age      = factor(c("young", "old")),
    rate_ref = c(10 / 1000, 20 / 2000)
  )
  out <- indirect_sir_one(panel, ref_rates)
  expect_equal(out$sir, 1, tolerance = 1e-10)
  expect_equal(out$observed, 30)
  expect_equal(out$expected, 30)
})

# -------------------------------------------------------------------
# Spatial
# -------------------------------------------------------------------

test_that("Moran's I on constant input is undefined (NaN)", {
  values <- rep(1, 5)
  W <- matrix(c(0,1,0,0,0,
                1,0,1,0,0,
                0,1,0,1,0,
                0,0,1,0,1,
                0,0,0,1,0), 5, 5, byrow = TRUE)
  W <- W / rowSums(W)
  expect_true(is.nan(morans_I(values, W)))
})

test_that("Moran's I is positive for a smooth gradient", {
  # Five units along a line with monotonically increasing values.
  values <- 1:5
  W <- matrix(c(0,1,0,0,0,
                1,0,1,0,0,
                0,1,0,1,0,
                0,0,1,0,1,
                0,0,0,1,0), 5, 5, byrow = TRUE)
  W <- W / rowSums(W)
  expect_gt(morans_I(values, W), 0)
})

test_that("build_weights_matrix rows are row-normalised", {
  provinces <- names(BELGIUM_NEIGHBOURS)
  W <- build_weights_matrix(provinces)
  expect_true(all(abs(rowSums(W) - 1) < 1e-10))
})

# -------------------------------------------------------------------
# ITS basic
# -------------------------------------------------------------------

test_that("fit_its_basic returns a glm.nb with expected terms", {
  panel <- load_panel()
  nw <- collapse_to_national_week(panel)
  mod <- fit_its_basic(nw)
  expect_s3_class(mod, "negbin")
  expect_true(all(c("(Intercept)", "studyweek", "post_lockdown",
                    "weeks_since_lockdown") %in%
                  names(stats::coef(mod))))
})

test_that("summarise_its_basic produces rate ratios on the correct scale", {
  panel <- load_panel()
  nw <- collapse_to_national_week(panel)
  mod <- fit_its_basic(nw)
  tab <- summarise_its_basic(mod)
  expect_true(all(c("term", "rate_ratio",
                    "rate_ratio_lower", "rate_ratio_upper") %in%
                  names(tab)))
  # Rate ratios are strictly positive.
  expect_true(all(tab$rate_ratio > 0))
})
