library(testthat)
source("../R/log1pexp.R")
source("detection_link_iv.R")

# ---------------------------------------------------------------------------
# Input validation
# ---------------------------------------------------------------------------

test_that("detection_link_iv errors on non-numeric ltsgr", {
  testthat::expect_error(
    detection_link_iv("a", iv = 1, pd = 0.8, alpha = 1, beta = 1, gamma = 1)
  )
})

test_that("detection_link_iv errors on missing values in ltsgr", {
  testthat::expect_error(
    detection_link_iv(c(0.1, NA, 0.3), iv = c(1, 1, 1),
                      pd = 0.8, alpha = 1, beta = 1, gamma = 1)
  )
})

test_that("detection_link_iv errors on non-finite values in ltsgr", {
  testthat::expect_error(
    detection_link_iv(c(0.1, Inf, 0.3), iv = c(1, 1, 1),
                      pd = 0.8, alpha = 1, beta = 1, gamma = 1)
  )
})

test_that("detection_link_iv errors on non-numeric iv", {
  testthat::expect_error(
    detection_link_iv(0, iv = "a", pd = 0.8, alpha = 1, beta = 1, gamma = 1)
  )
})

test_that("detection_link_iv errors on missing values in iv", {
  testthat::expect_error(
    detection_link_iv(c(0.1, 0.2), iv = c(1, NA),
                      pd = 0.8, alpha = 1, beta = 1, gamma = 1)
  )
})

test_that("detection_link_iv errors on non-finite values in iv", {
  testthat::expect_error(
    detection_link_iv(c(0.1, 0.2), iv = c(1, Inf),
                      pd = 0.8, alpha = 1, beta = 1, gamma = 1)
  )
})

test_that("detection_link_iv errors when iv has a zero entry", {
  testthat::expect_error(
    detection_link_iv(c(0.1, 0.2), iv = c(1, 0),
                      pd = 0.8, alpha = 1, beta = 1, gamma = 1),
    "strictly positive"
  )
})

test_that("detection_link_iv errors when iv has a negative entry", {
  testthat::expect_error(
    detection_link_iv(0, iv = -1, pd = 0.8, alpha = 1, beta = 1, gamma = 1),
    "strictly positive"
  )
})

test_that("detection_link_iv errors when ltsgr and iv have different lengths", {
  testthat::expect_error(
    detection_link_iv(c(0.1, 0.2), iv = c(1, 1, 1),
                      pd = 0.8, alpha = 1, beta = 1, gamma = 1)
  )
})

test_that("detection_link_iv errors when pd <= 0", {
  testthat::expect_error(
    detection_link_iv(0, iv = 1, pd = 0, alpha = 1, beta = 1, gamma = 1),
    "0 < pd <= 1"
  )
  testthat::expect_error(
    detection_link_iv(0, iv = 1, pd = -0.5, alpha = 1, beta = 1, gamma = 1),
    "0 < pd <= 1"
  )
})

test_that("detection_link_iv errors when pd > 1", {
  testthat::expect_error(
    detection_link_iv(0, iv = 1, pd = 1.01, alpha = 1, beta = 1, gamma = 1),
    "0 < pd <= 1"
  )
})

test_that("detection_link_iv errors when alpha <= 0", {
  testthat::expect_error(
    detection_link_iv(0, iv = 1, pd = 0.8, alpha = 0, beta = 1, gamma = 1),
    "strictly positive"
  )
  testthat::expect_error(
    detection_link_iv(0, iv = 1, pd = 0.8, alpha = -1, beta = 1, gamma = 1),
    "strictly positive"
  )
})

test_that("detection_link_iv errors when beta <= 0", {
  testthat::expect_error(
    detection_link_iv(0, iv = 1, pd = 0.8, alpha = 1, beta = 0, gamma = 1),
    "strictly positive"
  )
  testthat::expect_error(
    detection_link_iv(0, iv = 1, pd = 0.8, alpha = 1, beta = -1, gamma = 1),
    "strictly positive"
  )
})

test_that("detection_link_iv errors when gamma <= 0", {
  testthat::expect_error(
    detection_link_iv(0, iv = 1, pd = 0.8, alpha = 1, beta = 1, gamma = 0),
    "strictly positive"
  )
  testthat::expect_error(
    detection_link_iv(0, iv = 1, pd = 0.8, alpha = 1, beta = 1, gamma = -1),
    "strictly positive"
  )
})

test_that("detection_link_iv errors when alpha is not a single number", {
  testthat::expect_error(
    detection_link_iv(0, iv = 1, pd = 0.8, alpha = c(1, 2), beta = 1, gamma = 1)
  )
})

test_that("detection_link_iv errors when beta is not a single number", {
  testthat::expect_error(
    detection_link_iv(0, iv = 1, pd = 0.8, alpha = 1, beta = c(1, 2), gamma = 1)
  )
})

test_that("detection_link_iv errors when gamma is not a single number", {
  testthat::expect_error(
    detection_link_iv(0, iv = 1, pd = 0.8, alpha = 1, beta = 1, gamma = c(1, 2))
  )
})

test_that("detection_link_iv errors on non-logical return_prob", {
  testthat::expect_error(
    detection_link_iv(0, iv = 1, pd = 0.8, alpha = 1, beta = 1, gamma = 1,
                      return_prob = 1)
  )
  testthat::expect_error(
    detection_link_iv(0, iv = 1, pd = 0.8, alpha = 1, beta = 1, gamma = 1,
                      return_prob = "yes")
  )
})

# ---------------------------------------------------------------------------
# Output format
# ---------------------------------------------------------------------------

test_that("detection_link_iv returns a numeric vector of the same length as ltsgr", {
  ltsgr  <- seq(-3, 3, length.out = 11)
  iv     <- rep(0.5, 11)
  result <- detection_link_iv(ltsgr, iv, pd = 0.9, alpha = 1.5, beta = 1, gamma = 0.5)
  testthat::expect_true(is.numeric(result))
  testthat::expect_length(result, length(ltsgr))
  testthat::expect_true(all(is.finite(result)))
})

test_that("detection_link_iv works for a length-1 ltsgr", {
  result <- detection_link_iv(0, iv = 1, pd = 0.7, alpha = 2, beta = 1, gamma = 1)
  testthat::expect_length(result, 1L)
  testthat::expect_true(is.finite(result))
})

test_that("detection_link_iv works for a length-0 ltsgr", {
  result <- detection_link_iv(numeric(0), iv = numeric(0),
                              pd = 0.8, alpha = 1, beta = 1, gamma = 1)
  testthat::expect_length(result, 0L)
})

# ---------------------------------------------------------------------------
# Default return_prob = FALSE gives log probabilities
# ---------------------------------------------------------------------------

test_that("detection_link_iv default (return_prob = FALSE) returns log probability", {
  ltsgr <- seq(-3, 3, by = 0.5)
  iv    <- rep(0.5, length(ltsgr))
  prob  <- detection_link_iv(ltsgr, iv, pd = 0.8, alpha = 1, beta = 1, gamma = 0.5,
                             return_prob = TRUE)
  logp  <- detection_link_iv(ltsgr, iv, pd = 0.8, alpha = 1, beta = 1, gamma = 0.5)
  testthat::expect_equal(logp, log(prob), tolerance = 1e-14)
})

test_that("detection_link_iv log-scale output is <= log(pd) and negative", {
  ltsgr <- seq(-5, 5, by = 0.5)
  iv    <- rep(1, length(ltsgr))
  pd    <- 0.85
  logp  <- detection_link_iv(ltsgr, iv, pd = pd, alpha = 1, beta = 1, gamma = 0.5)
  testthat::expect_true(all(logp <= log(pd)))
  testthat::expect_true(all(logp < 0))
})

# ---------------------------------------------------------------------------
# Numerical stability: extreme exponent values
# ---------------------------------------------------------------------------

test_that("detection_link_iv log-scale is finite for extreme ltsgr", {
  # Very large positive ltsgr drives the exponent very negative; very large
  # negative ltsgr drives it very positive. Both must give finite log probs.
  ltsgr <- c(-1e6, 1e6)
  iv    <- c(1, 1)
  logp  <- detection_link_iv(ltsgr, iv, pd = 0.9, alpha = 1, beta = 1, gamma = 1)
  testthat::expect_true(all(is.finite(logp)))
})

test_that("detection_link_iv log-scale approaches log(pd) as ltsgr -> +Inf", {
  logp <- detection_link_iv(1e8, iv = 1, pd = 0.75,
                            alpha = 1, beta = 1, gamma = 1)
  testthat::expect_equal(logp, log(0.75), tolerance = 1e-6)
})

test_that("detection_link_iv log-scale is very negative as ltsgr -> -Inf", {
  logp <- detection_link_iv(-1e6, iv = 1, pd = 0.75,
                            alpha = 1, beta = 1, gamma = 1)
  testthat::expect_true(is.finite(logp))
  testthat::expect_lt(logp, -100)
})

# ---------------------------------------------------------------------------
# Correctness: analytical values (return_prob = TRUE)
# ---------------------------------------------------------------------------

test_that("detection_link_iv matches hand-computed formula (return_prob = TRUE)", {
  ltsgr <- c(-1, 0, 1, 2)
  iv    <- c(0.5, 1.0, 1.5, 2.0)
  pd    <- 0.7; alpha <- 2; beta <- 1.5; gamma <- 0.3
  exponent <- -alpha * (ltsgr / iv) + beta - gamma * (1 / iv)
  expected <- pd / (1 + exp(exponent))
  result   <- detection_link_iv(ltsgr, iv,
                                pd = pd, alpha = alpha, beta = beta, gamma = gamma,
                                return_prob = TRUE)
  testthat::expect_equal(result, expected, tolerance = 1e-15)
})

test_that("detection_link_iv returns pd/2 when exponent is zero (return_prob = TRUE)", {
  # Choose alpha=1, gamma=1, ltsgr=1, iv=1: beta = (alpha*ltsgr+gamma)/iv = 2.
  pd <- 0.6
  result <- detection_link_iv(1, iv = 1, pd = pd,
                              alpha = 1, beta = 2, gamma = 1,
                              return_prob = TRUE)
  testthat::expect_equal(result, pd / 2, tolerance = 1e-15)
})

# ---------------------------------------------------------------------------
# Correctness: inflection point (return_prob = FALSE)
# ---------------------------------------------------------------------------

test_that("detection_link_iv log-scale gives log(pd/2) when exponent is zero", {
  pd <- 0.6
  logp <- detection_link_iv(1, iv = 1, pd = pd, alpha = 1, beta = 2, gamma = 1)
  testthat::expect_equal(logp, log(pd / 2), tolerance = 1e-14)
})

# ---------------------------------------------------------------------------
# Correctness: asymptotic behavior (return_prob = TRUE)
# ---------------------------------------------------------------------------

test_that("detection_link_iv approaches pd as ltsgr -> +Inf (return_prob = TRUE)", {
  result <- detection_link_iv(1e8, iv = 1, pd = 0.75,
                              alpha = 1, beta = 1, gamma = 1,
                              return_prob = TRUE)
  testthat::expect_equal(result, 0.75, tolerance = 1e-6)
})

test_that("detection_link_iv approaches 0 as ltsgr -> -Inf (return_prob = TRUE)", {
  result <- detection_link_iv(-1e8, iv = 1, pd = 0.75,
                              alpha = 1, beta = 1, gamma = 1,
                              return_prob = TRUE)
  testthat::expect_equal(result, 0, tolerance = 1e-6)
})

# ---------------------------------------------------------------------------
# Correctness: monotonicity in ltsgr (return_prob = TRUE)
# ---------------------------------------------------------------------------

test_that("detection_link_iv is strictly increasing in ltsgr (return_prob = TRUE)", {
  ltsgr  <- seq(-5, 5, by = 0.1)
  iv     <- rep(1, length(ltsgr))
  result <- detection_link_iv(ltsgr, iv, pd = 0.9, alpha = 1, beta = 1, gamma = 0.5,
                              return_prob = TRUE)
  testthat::expect_true(all(diff(result) > 0))
})

# ---------------------------------------------------------------------------
# Correctness: output values in (0, pd] (return_prob = TRUE)
# ---------------------------------------------------------------------------

test_that("detection_link_iv returns values strictly in (0, pd] (return_prob = TRUE)", {
  ltsgr  <- c(-100, -10, -1, 0, 1, 10, 100)
  iv     <- rep(1, length(ltsgr))
  pd     <- 0.85
  result <- detection_link_iv(ltsgr, iv, pd = pd, alpha = 2, beta = 1, gamma = 0.5,
                              return_prob = TRUE)
  testthat::expect_true(all(result > 0))
  testthat::expect_true(all(result <= pd))
})

# ---------------------------------------------------------------------------
# Boundary: pd = 1 and very small positive pd
# ---------------------------------------------------------------------------

test_that("detection_link_iv accepts pd = 1", {
  testthat::expect_no_error(
    detection_link_iv(0, iv = 1, pd = 1, alpha = 1, beta = 1, gamma = 1)
  )
})

test_that("detection_link_iv accepts very small positive pd (return_prob = TRUE)", {
  result <- detection_link_iv(1e8, iv = 1, pd = 1e-10,
                              alpha = 1, beta = 1, gamma = 1,
                              return_prob = TRUE)
  testthat::expect_equal(result, 1e-10, tolerance = 1e-15)
})
