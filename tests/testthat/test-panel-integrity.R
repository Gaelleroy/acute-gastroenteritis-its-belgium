# Data integrity tests on the panel.
#
# These tests run on whichever panel load_panel() returns, which
# will usually be the synthetic file on a fresh clone. They encode
# assumptions that every downstream script relies on.

library(testthat)

source("../../R/02_load_and_tidy.R")

panel <- load_panel()

test_that("panel has all expected columns", {
  expected <- c("year", "week", "studyweek", "date",
                "province", "region", "age",
                "cases", "population",
                "hospitalisations", "coprocultures", "antibiotics",
                "post_lockdown", "weeks_since_lockdown",
                "incidence_per_100k")
  expect_true(all(expected %in% names(panel)))
})

test_that("counts are non-negative integers", {
  expect_true(all(panel$cases >= 0))
  expect_true(all(panel$hospitalisations >= 0))
  expect_true(all(panel$coprocultures >= 0))
  expect_true(all(panel$antibiotics >= 0))
})

test_that("populations are positive", {
  expect_true(all(panel$population > 0))
})

test_that("sub-counts never exceed total cases", {
  expect_true(all(panel$hospitalisations <= panel$cases))
  expect_true(all(panel$coprocultures    <= panel$cases))
  expect_true(all(panel$antibiotics      <= panel$cases))
})

test_that("age factor has 7 levels in expected order", {
  expect_equal(levels(panel$age),
               c("<1", "1-4", "5-14", "15-19",
                 "20-64", "65-84", ">=85"))
})

test_that("intervention indicators are coherent", {
  expect_true(all(panel$post_lockdown %in% c(0L, 1L)))
  # weeks_since_lockdown is zero exactly when post_lockdown is zero.
  expect_true(all((panel$weeks_since_lockdown == 0) ==
                  (panel$post_lockdown == 0)))
})

test_that("studyweek is 1..T with no gaps per (province, age)", {
  gaps <- panel |>
    dplyr::group_by(.data$province, .data$age) |>
    dplyr::summarise(
      min_sw = min(.data$studyweek),
      max_sw = max(.data$studyweek),
      n      = dplyr::n(),
      .groups = "drop"
    ) |>
    dplyr::mutate(expected = max_sw - min_sw + 1,
                  gap_free = n == expected)
  expect_true(all(gaps$gap_free))
})
