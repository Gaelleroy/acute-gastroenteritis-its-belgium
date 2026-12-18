# 05_spatial.R
#
# Spatial autocorrelation on the provincial SIRs: global Moran's I and
# local LISA statistics.
#
# ===================================================================
# What problem does this solve?
# ===================================================================
#
# After we compute an SIR for each province, we have 11 numbers (one
# per Belgian province). Two questions arise:
#
#   1. Do nearby provinces tend to have similar SIRs? If yes, the
#      intervention effect, or the baseline risk, is spatially
#      structured: it is not a province-level nuisance, it is a
#      regional phenomenon worth modelling spatially.
#
#   2. If spatial structure exists, which provinces are the hotspots,
#      coldspots, or spatial outliers?
#
# Moran's I answers (1): a single scalar summarising global spatial
# autocorrelation. LISA (Local Indicators of Spatial Association, a
# decomposition due to Anselin 1995) answers (2): each province gets
# its own local I statistic and significance.
#
# ===================================================================
# Moran's I, intuitively
# ===================================================================
#
# For a vector of province-level values x_i and a spatial weights
# matrix W (W_ij = 1 if provinces i and j share a border, 0 else,
# then row-normalised):
#
#   I = (n / S0) * sum_ij W_ij (x_i - x_bar)(x_j - x_bar) /
#                 sum_i (x_i - x_bar)^2
#
# where S0 = sum_ij W_ij. Positive I means neighbours tend to have
# similar values (clustering). Negative I means neighbours tend to
# differ (checkerboard). I = 0 means spatial randomness.
#
# Expected value under spatial randomness is -1/(n-1), not zero.
# For n = 11 provinces, E[I] = -0.1, a small negative baseline.
#
# ===================================================================
# Why permutation-based inference
# ===================================================================
#
# The analytical null distribution for I assumes normality and is
# shaky with 11 units. We use Monte-Carlo permutation: shuffle the
# SIRs across provinces 999 times, recompute I each time, and compare
# the observed I to the null distribution of shuffled Is. The p-value
# is the fraction of shuffled Is more extreme than observed, plus 1,
# over 1000.
#
# ===================================================================
# Note on the spatial weights matrix
# ===================================================================
#
# This script expects a province-level sf object with 11 features and
# a `province` column that matches the SIR table. If a real shapefile
# is unavailable (it is not committed to this repo for simplicity), a
# stylised adjacency matrix is built from a hand-coded neighbour list
# of Belgian provinces. Methodologically this is suboptimal (prefer a
# real shapefile) but didactically it keeps the pipeline runnable
# without a geospatial dependency.

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
})

# Hand-coded queen-contiguity neighbour list for the 11 Belgian
# provinces + Brussels. Each entry lists provinces that share any
# boundary segment with the key.
BELGIUM_NEIGHBOURS <- list(
  "West-Vlaanderen" = c("Oost-Vlaanderen", "Hainaut"),
  "Oost-Vlaanderen" = c("West-Vlaanderen", "Antwerpen", "Vlaams-Brabant",
                        "Hainaut"),
  "Antwerpen"       = c("Oost-Vlaanderen", "Vlaams-Brabant", "Limburg"),
  "Vlaams-Brabant"  = c("Oost-Vlaanderen", "Antwerpen", "Limburg",
                        "Brussels", "Brabant-Wallon", "Liege"),
  "Limburg"         = c("Antwerpen", "Vlaams-Brabant", "Liege"),
  "Brussels"        = c("Vlaams-Brabant"),
  "Brabant-Wallon"  = c("Vlaams-Brabant", "Hainaut", "Namur", "Liege"),
  "Hainaut"         = c("West-Vlaanderen", "Oost-Vlaanderen",
                        "Brabant-Wallon", "Namur"),
  "Namur"           = c("Hainaut", "Brabant-Wallon", "Liege", "Luxembourg"),
  "Liege"           = c("Vlaams-Brabant", "Limburg", "Brabant-Wallon",
                        "Namur", "Luxembourg"),
  "Luxembourg"      = c("Namur", "Liege")
)

# Build a row-normalised adjacency matrix from the neighbour list.
build_weights_matrix <- function(provinces,
                                 neighbours = BELGIUM_NEIGHBOURS) {
  n <- length(provinces)
  W <- matrix(0, n, n, dimnames = list(provinces, provinces))
  for (i in provinces) {
    nbrs <- intersect(neighbours[[i]], provinces)
    if (length(nbrs) > 0) W[i, nbrs] <- 1
  }
  # Row-normalise so each row sums to 1 (makes I bounded in [-1, 1]
  # under most configurations).
  row_sums <- rowSums(W)
  W <- W / ifelse(row_sums == 0, 1, row_sums)
  W
}

# Global Moran's I.
morans_I <- function(values, W) {
  n <- length(values)
  stopifnot(nrow(W) == n, ncol(W) == n)
  x_centered <- values - mean(values)
  numerator <- sum(W * outer(x_centered, x_centered))
  denominator <- sum(x_centered^2)
  S0 <- sum(W)
  (n / S0) * numerator / denominator
}

# Monte-Carlo permutation test for Moran's I.
morans_I_mc <- function(values, W, nsim = 999, seed = 2026) {
  set.seed(seed)
  observed <- morans_I(values, W)
  null_dist <- replicate(nsim, {
    morans_I(sample(values), W)
  })
  # Two-sided p-value: fraction of |null| >= |observed|, with the
  # observed value counted as one draw of the null (the +1 and /+1
  # convention of Hope 1968; it ensures p > 0 regardless of nsim).
  p_value <- (sum(abs(null_dist) >= abs(observed)) + 1) / (nsim + 1)
  list(
    observed  = observed,
    expected  = -1 / (length(values) - 1),
    p_value   = p_value,
    null_dist = null_dist
  )
}

# Local indicators of spatial association (LISA). For each province
# i, local I_i is defined so that sum_i I_i = n * I (global).
#
# LISA classification:
#   high-high : province is above mean AND its neighbours' average is
#               above mean (hotspot)
#   low-low   : below AND neighbours below (coldspot)
#   high-low  : above but neighbours below (spatial outlier)
#   low-high  : below but neighbours above (spatial outlier)
#   ns        : not significant
local_morans_I <- function(values, W, nsim = 999, seed = 2026,
                           alpha = 0.05) {
  set.seed(seed)
  n <- length(values)
  x_bar <- mean(values)
  x_centered <- values - x_bar
  # Denominator: sample variance (not sd squared times n but the sum
  # of squared deviations divided by n, Anselin's definition).
  m2 <- sum(x_centered^2) / n

  # Local I statistic for each province i.
  lag <- as.vector(W %*% values)  # spatial lag
  lag_centered <- lag - x_bar
  Ii <- (x_centered / m2) * (W %*% x_centered)
  Ii <- as.vector(Ii)

  # Conditional permutation inference: for each i, hold value i fixed
  # and permute the rest, recompute Ii many times, compare observed.
  p_values <- vapply(seq_len(n), function(i) {
    others <- values[-i]
    Wi <- W[i, -i]
    denom <- m2
    null <- replicate(nsim, {
      shuffled <- sample(others)
      (x_centered[i] / denom) * sum(Wi * (shuffled - x_bar))
    })
    (sum(abs(null) >= abs(Ii[i])) + 1) / (nsim + 1)
  }, numeric(1))

  # Classification.
  cluster <- dplyr::case_when(
    p_values >= alpha                        ~ "ns",
    x_centered > 0 & lag_centered > 0        ~ "high-high",
    x_centered < 0 & lag_centered < 0        ~ "low-low",
    x_centered > 0 & lag_centered < 0        ~ "high-low",
    x_centered < 0 & lag_centered > 0        ~ "low-high",
    TRUE                                     ~ "ns"
  )

  tibble::tibble(
    local_I  = Ii,
    lag      = lag,
    p_value  = p_values,
    cluster  = cluster
  )
}

# Convenience wrapper: given an SIR table with columns (province,
# estimate), compute global I + LISA and return a tidy data frame.
run_spatial_analysis <- function(sir_table, nsim = 999, seed = 2026) {
  stopifnot(all(c("province", "estimate") %in% names(sir_table)))

  provinces <- as.character(sir_table$province)
  values    <- sir_table$estimate

  W <- build_weights_matrix(provinces)

  global <- morans_I_mc(values, W, nsim = nsim, seed = seed)
  local  <- local_morans_I(values, W, nsim = nsim, seed = seed)

  list(
    global = tibble::tibble(
      morans_I = global$observed,
      expected = global$expected,
      p_value  = global$p_value
    ),
    local = sir_table |>
      dplyr::select(.data$province, .data$estimate) |>
      dplyr::bind_cols(local)
  )
}
