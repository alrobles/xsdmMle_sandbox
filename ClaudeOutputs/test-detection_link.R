library(testthat)
source("../R/log1pexp.R")
source("detection_link.R")

# ---------------------------------------------------------------------------
# Input validation
# ---------------------------------------------------------------------------

test_that("detection_link errors on non-numeric ltsgr", {
  testthat::expect_error(detection_link("a", pd = 0.8, b = 1, c = 0))
})

test_that("detection_link errors on missing values in ltsgr", {
  testthat::expect_error(
    detection_link(c(0.1, NA, 0.3), pd = 0.8, b = 1, c = 0)
  )
})

test_that("detection_link errors when pd <= 0", {
  testthat::expect_error(
    detection_link(0, pd = 0, b = 1, c = 0),
    "0 < pd <= 1"
  )
  testthat::expect_error(
    detection_link(0, pd = -0.5, b = 1, c = 0),
    "0 < pd <= 1"
  )
})

test_that("detection_link errors when pd > 1", {
  testthat::expect_error(
    detection_link(0, pd = 1.01, b = 1, c = 0),
    "0 < pd <= 1"
  )
})

test_that("detection_link errors when b <= 0", {
  testthat::expect_error(
    detection_link(0, pd = 0.8, b = 0, c = 0),
    "strictly positive"
  )
  testthat::expect_error(
    detection_link(0, pd = 0.8, b = -1, c = 0),
    "strictly positive"
  )
})

test_that("detection_link errors when pd is not a single number", {
  testthat::expect_error(detection_link(0, pd = c(0.5, 0.8), b = 1, c = 0))
})

test_that("detection_link errors when b is not a single number", {
  testthat::expect_error(detection_link(0, pd = 0.8, b = c(1, 2), c = 0))
})

test_that("detection_link errors when c is not a single number", {
  testthat::expect_error(detection_link(0, pd = 0.8, b = 1, c = c(0, 1)))
})

test_that("detection_link errors on non-logical return_prob", {
  testthat::expect_error(
    detection_link(0, pd = 0.8, b = 1, c = 0, return_prob = 1)
  )
  testthat::expect_error(
    detection_link(0, pd = 0.8, b = 1, c = 0, return_prob = "yes")
  )
})

# ---------------------------------------------------------------------------
# Output format
# ---------------------------------------------------------------------------

test_that("detection_link returns a numeric vector of the same length as ltsgr", {
  ltsgr  <- seq(-3, 3, length.out = 11)
  result <- detection_link(ltsgr, pd = 0.9, b = 1.5, c = 0.2)
  testthat::expect_true(is.numeric(result))
  testthat::expect_length(result, length(ltsgr))
  testthat::expect_true(all(is.finite(result)))
})

test_that("detection_link works for a length-1 ltsgr", {
  result <- detection_link(0, pd = 0.7, b = 2, c = 0)
  testthat::expect_length(result, 1L)
  testthat::expect_true(is.finite(result))
})

test_that("detection_link works for a length-0 ltsgr", {
  result <- detection_link(numeric(0), pd = 0.8, b = 1, c = 0)
  testthat::expect_length(result, 0L)
})

# ---------------------------------------------------------------------------
# Default return_prob = FALSE gives log probabilities
# ---------------------------------------------------------------------------

test_that("detection_link default (return_prob = FALSE) returns log probability", {
  ltsgr <- seq(-3, 3, by = 0.5)
  prob  <- detection_link(ltsgr, pd = 0.8, b = 2, c = 0, return_prob = TRUE)
  logp  <- detection_link(ltsgr, pd = 0.8, b = 2, c = 0)
  testthat::expect_equal(logp, log(prob), tolerance = 1e-14)
})

test_that("detection_link log-scale output is <= log(pd) and negative", {
  ltsgr <- seq(-5, 5, by = 0.5)
  pd    <- 0.85
  logp  <- detection_link(ltsgr, pd = pd, b = 1.5, c = 0)
  testthat::expect_true(all(logp <= log(pd)))
  testthat::expect_true(all(logp < 0))
})

# ---------------------------------------------------------------------------
# Numerical stability: extreme ltsgr values
# ---------------------------------------------------------------------------

test_that("detection_link log-scale is finite for extreme ltsgr", {
  # Direct prob-scale computation would overflow/underflow for these inputs.
  ltsgr <- c(-1000, 1000)
  logp  <- detection_link(ltsgr, pd = 0.9, b = 2, c = 0)
  testthat::expect_true(all(is.finite(logp)))
})

test_that("detection_link log-scale approaches log(pd) as ltsgr -> +Inf", {
  logp <- detection_link(1e6, pd = 0.75, b = 2, c = 0)
  testthat::expect_equal(logp, log(0.75), tolerance = 1e-6)
})

test_that("detection_link log-scale approaches -Inf as ltsgr -> -Inf", {
  # For very negative ltsgr the log probability should be very negative, not NaN.
  logp <- detection_link(-1e6, pd = 0.75, b = 2, c = 0)
  testthat::expect_true(is.finite(logp))
  testthat::expect_lt(logp, -100)
})

# ---------------------------------------------------------------------------
# Correctness: inflection point (return_prob = TRUE)
# ---------------------------------------------------------------------------

test_that("detection_link returns pd/2 when ltsgr = c (return_prob = TRUE)", {
  pd <- 0.8; b <- 3; cc <- 0.5
  result <- detection_link(cc, pd = pd, b = b, c = cc, return_prob = TRUE)
  testthat::expect_equal(result, pd / 2, tolerance = 1e-15)
})

test_that("detection_link inflection holds for pd = 1 (return_prob = TRUE)", {
  result <- detection_link(2, pd = 1, b = 5, c = 2, return_prob = TRUE)
  testthat::expect_equal(result, 0.5, tolerance = 1e-15)
})

# ---------------------------------------------------------------------------
# Correctness: inflection point (return_prob = FALSE)
# ---------------------------------------------------------------------------

test_that("detection_link log-scale gives log(pd/2) at inflection point", {
  pd <- 0.8; b <- 3; cc <- 0.5
  logp <- detection_link(cc, pd = pd, b = b, c = cc)
  testthat::expect_equal(logp, log(pd / 2), tolerance = 1e-14)
})

# ---------------------------------------------------------------------------
# Correctness: asymptotic behavior (return_prob = TRUE)
# ---------------------------------------------------------------------------

test_that("detection_link approaches pd for ltsgr >> c (return_prob = TRUE)", {
  result <- detection_link(1e6, pd = 0.75, b = 2, c = 0, return_prob = TRUE)
  testthat::expect_equal(result, 0.75, tolerance = 1e-10)
})

test_that("detection_link approaches 0 for ltsgr << c (return_prob = TRUE)", {
  result <- detection_link(-1e6, pd = 0.75, b = 2, c = 0, return_prob = TRUE)
  testthat::expect_equal(result, 0, tolerance = 1e-10)
})

# ---------------------------------------------------------------------------
# Correctness: monotonicity (return_prob = TRUE)
# ---------------------------------------------------------------------------

test_that("detection_link is strictly increasing in ltsgr (return_prob = TRUE)", {
  ltsgr  <- seq(-5, 5, by = 0.1)
  result <- detection_link(ltsgr, pd = 0.9, b = 1.5, c = 0, return_prob = TRUE)
  testthat::expect_true(all(diff(result) > 0))
})

# ---------------------------------------------------------------------------
# Correctness: output values in (0, pd] (return_prob = TRUE)
# ---------------------------------------------------------------------------

test_that("detection_link returns values strictly in (0, pd] (return_prob = TRUE)", {
  ltsgr  <- c(-100, -10, -1, 0, 1, 10, 100)
  pd     <- 0.85
  result <- detection_link(ltsgr, pd = pd, b = 2, c = 0, return_prob = TRUE)
  testthat::expect_true(all(result > 0))
  testthat::expect_true(all(result <= pd))
})

# ---------------------------------------------------------------------------
# Correctness: analytical values (return_prob = TRUE)
# ---------------------------------------------------------------------------

test_that("detection_link matches hand-computed values (return_prob = TRUE)", {
  pd <- 0.6; b <- 2; cc <- 1
  ltsgr    <- c(-1, 0, 1, 2, 3)
  expected <- pd / (1 + exp(-b * (ltsgr - cc)))
  result   <- detection_link(ltsgr, pd = pd, b = b, c = cc, return_prob = TRUE)
  testthat::expect_equal(result, expected, tolerance = 1e-15)
})

test_that("detection_link with pd = 1 matches standard logistic (return_prob = TRUE)", {
  b  <- 1.5; cc <- 0.3
  ltsgr    <- seq(-3, 3, by = 0.5)
  expected <- 1 / (1 + exp(-b * (ltsgr - cc)))
  result   <- detection_link(ltsgr, pd = 1, b = b, c = cc, return_prob = TRUE)
  testthat::expect_equal(result, expected, tolerance = 1e-15)
})

# ---------------------------------------------------------------------------
# Boundary: pd = 1 (allowed) vs pd just above 0 (allowed)
# ---------------------------------------------------------------------------

test_that("detection_link accepts pd = 1", {
  testthat::expect_no_error(detection_link(0, pd = 1, b = 1, c = 0))
})

test_that("detection_link accepts very small positive pd (return_prob = TRUE)", {
  result <- detection_link(1e6, pd = 1e-10, b = 1, c = 0, return_prob = TRUE)
  testthat::expect_equal(result, 1e-10, tolerance = 1e-15)
})
