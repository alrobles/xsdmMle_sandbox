library(testthat)
source("ltsgriv2x2_oneloc.R")

# Helper: build a 2x2xn_time array of diagonal matrices with given diagonal
# time series a_t (row 1) and b_t (row 2).
make_diag_At <- function(a, b) {
  n_time <- length(a)
  stopifnot(length(b) == n_time)
  At <- array(0, dim = c(2L, 2L, n_time))
  At[1L, 1L, ] <- a
  At[2L, 2L, ] <- b
  At
}

# ---------------------------------------------------------------------------
# Input validation
# ---------------------------------------------------------------------------

test_that("ltsgriv2x2_oneloc errors on bad At dimensions", {
  # 2D array
  testthat::expect_error(
    ltsgriv2x2_oneloc(array(1, dim = c(2L, 2L))),
    "'At' must be a 3-dimensional array"
  )
  # 3D but not 2x2
  testthat::expect_error(
    ltsgriv2x2_oneloc(array(1, dim = c(3L, 2L, 10L))),
    "'At' must be a 3-dimensional array"
  )
  # 4D
  testthat::expect_error(
    ltsgriv2x2_oneloc(array(1, dim = c(2L, 2L, 10L, 1L))),
    "'At' must be a 3-dimensional array"
  )
})

test_that("ltsgriv2x2_oneloc errors on missing values", {
  At <- array(1, dim = c(2L, 2L, 10L))
  At[1L, 1L, 5L] <- NA_real_
  testthat::expect_error(ltsgriv2x2_oneloc(At))
})

test_that("ltsgriv2x2_oneloc errors on negative entries", {
  At <- array(1, dim = c(2L, 2L, 10L))
  At[1L, 2L, 3L] <- -0.1
  testthat::expect_error(
    ltsgriv2x2_oneloc(At),
    "non-negative"
  )
})

test_that("ltsgriv2x2_oneloc errors when At is identically zero", {
  testthat::expect_error(
    ltsgriv2x2_oneloc(array(0, dim = c(2L, 2L, 10L))),
    "must not be identically zero"
  )
})

test_that("ltsgriv2x2_oneloc errors when max_lag is too large", {
  At <- make_diag_At(rep(2, 10), rep(1, 10))
  # max_lag = 8 > 10 - 3 = 7
  testthat::expect_error(
    ltsgriv2x2_oneloc(At, max_lag = 8L),
    "must be no greater than n_time - 3"
  )
})

test_that("ltsgriv2x2_oneloc errors when max_lag is negative", {
  At <- make_diag_At(rep(2, 10), rep(1, 10))
  testthat::expect_error(ltsgriv2x2_oneloc(At, max_lag = -1L))
})

test_that("ltsgriv2x2_oneloc errors when max_lag is non-integerish", {
  At <- make_diag_At(rep(2, 10), rep(1, 10))
  testthat::expect_error(ltsgriv2x2_oneloc(At, max_lag = 1.5))
})

# ---------------------------------------------------------------------------
# Default max_lag behavior
# ---------------------------------------------------------------------------

test_that("ltsgriv2x2_oneloc default max_lag is min(20, n_time - 3)", {
  # Small n_time: default should be n_time - 3, not 20.
  At_small <- make_diag_At(rep(2, 10), rep(1, 10))   # n_time = 10, n_time-3 = 7
  testthat::expect_equal(
    ltsgriv2x2_oneloc(At_small),
    ltsgriv2x2_oneloc(At_small, max_lag = 7L)
  )

  # Large n_time: default should be 20, not n_time - 3.
  At_large <- make_diag_At(rep(2, 50), rep(1, 50))   # n_time = 50, n_time-3 = 47
  testthat::expect_equal(
    ltsgriv2x2_oneloc(At_large),
    ltsgriv2x2_oneloc(At_large, max_lag = 20L)
  )
})

# ---------------------------------------------------------------------------
# Output format
# ---------------------------------------------------------------------------

test_that("ltsgriv2x2_oneloc returns a named numeric vector of length 2", {
  set.seed(1)
  n_time <- 50L
  At <- array(NA_real_, dim = c(2L, 2L, n_time))
  At[1L, 1L, ] <- runif(n_time, 0.5, 1.5)
  At[1L, 2L, ] <- runif(n_time, 1.0, 2.0)
  At[2L, 1L, ] <- runif(n_time, 0.2, 0.6)
  At[2L, 2L, ] <- runif(n_time, 0.5, 0.9)
  result <- ltsgriv2x2_oneloc(At, max_lag = 5L)
  testthat::expect_true(is.numeric(result))
  testthat::expect_length(result, 2L)
  testthat::expect_equal(names(result), c("ltsgr", "iv"))
  testthat::expect_true(all(is.finite(result)))
})

# ---------------------------------------------------------------------------
# Correctness: constant matrices
# ---------------------------------------------------------------------------

test_that("ltsgriv2x2_oneloc gives ltsgr = log(lambda1) and iv = 0 for constant matrices", {
  # When D_t = 0 for all t, tau^2 = 0 and theta = 0, so iv = 0 and
  # ltsgr = log(lambda1).
  A <- matrix(c(0.8, 0.3, 1.5, 0.6), nrow = 2L)
  n_time <- 20L
  At <- array(rep(A, n_time), dim = c(2L, 2L, n_time))
  lambda1 <- Re(eigen(A, symmetric = FALSE)$values[1L])
  result <- ltsgriv2x2_oneloc(At, max_lag = 0L)
  testthat::expect_equal(result["ltsgr"], c(ltsgr = log(lambda1)), tolerance = 1e-10)
  testthat::expect_equal(result["iv"],    c(iv = 0),               tolerance = 1e-10)
})

test_that("ltsgriv2x2_oneloc gives ltsgr = log(lambda1) for constant matrices, various max_lag", {
  A <- matrix(c(1.2, 0.4, 0.5, 0.7), nrow = 2L)
  n_time <- 30L
  At <- array(rep(A, n_time), dim = c(2L, 2L, n_time))
  lambda1 <- Re(eigen(A, symmetric = FALSE)$values[1L])
  for (ml in c(0L, 5L, 10L)) {
    result <- ltsgriv2x2_oneloc(At, max_lag = ml)
    testthat::expect_equal(result["ltsgr"], c(ltsgr = log(lambda1)), tolerance = 1e-10)
    testthat::expect_equal(result["iv"],    c(iv = 0),               tolerance = 1e-10)
  }
})

# ---------------------------------------------------------------------------
# Correctness: diagonal iid case, analytical result
# ---------------------------------------------------------------------------

test_that("ltsgriv2x2_oneloc matches analytical result for diagonal iid matrices", {
  # Setup: diagonal matrices At = diag(a_t, b_t) with
  #   a_t alternating: mu_a + delta, mu_a - delta, ... (n_time even)
  #   b_t constant: mu_b
  # Then:
  #   Abar = diag(mu_a, mu_b), lambda1 = mu_a (assuming mu_a > mu_b)
  #   w1 = v1 = [1, 0]^T (standard basis, already biorthonormal)
  #   D_t = diag(a_t - mu_a, 0)
  #   C_0[1,1] = mean((a_t - mu_a)^2) = delta^2  (all other entries zero)
  #   tau^2 = delta^2, theta = 0 (max_lag = 0)
  #   iv    = delta^2 / mu_a^2
  #   ltsgr = log(mu_a) - delta^2 / (2 * mu_a^2)

  mu_a  <- 2.0
  mu_b  <- 1.0
  delta <- 0.1
  n_time <- 100L  # even, so mean(a_t) = mu_a exactly

  a <- mu_a + delta * rep(c(1, -1), n_time / 2L)
  b <- rep(mu_b, n_time)
  At <- make_diag_At(a, b)

  expected_iv    <- delta^2 / mu_a^2
  expected_ltsgr <- log(mu_a) - delta^2 / (2 * mu_a^2)

  result <- ltsgriv2x2_oneloc(At, max_lag = 0L)
  testthat::expect_equal(result["ltsgr"], c(ltsgr = expected_ltsgr), tolerance = 1e-10)
  testthat::expect_equal(result["iv"],    c(iv = expected_iv),       tolerance = 1e-10)
})

# ---------------------------------------------------------------------------
# Correctness: ltsgr < log(lambda1) when there is genuine variation
# ---------------------------------------------------------------------------

test_that("ltsgriv2x2_oneloc gives ltsgr < log(lambda1) and iv > 0 with iid variation", {
  # Tuljapurkar's approximation gives ltsgr < log(lambda1) when tau^2 > 0,
  # reflecting Jensen's inequality / stochastic penalty.
  set.seed(7)
  n_time <- 200L
  At <- array(NA_real_, dim = c(2L, 2L, n_time))
  At[1L, 1L, ] <- runif(n_time, 0.5, 1.5)
  At[1L, 2L, ] <- runif(n_time, 1.0, 2.0)
  At[2L, 1L, ] <- runif(n_time, 0.2, 0.6)
  At[2L, 2L, ] <- runif(n_time, 0.5, 0.9)
  Abar    <- apply(At, MARGIN = c(1L, 2L), FUN = mean)
  lambda1 <- Re(eigen(Abar, symmetric = FALSE)$values[1L])
  result  <- ltsgriv2x2_oneloc(At, max_lag = 0L)
  testthat::expect_lt(result["ltsgr"], log(lambda1))
  testthat::expect_gt(result["iv"],    0)
})

# ---------------------------------------------------------------------------
# Correctness: max_lag = 0 is the iid approximation (theta = 0)
# ---------------------------------------------------------------------------

test_that("ltsgriv2x2_oneloc with max_lag=0 matches independently computed iv and ltsgr", {
  # For max_lag = 0, theta = 0 and:
  #   iv    = tau^2 / lambda1^2
  #   ltsgr = log(lambda1) - tau^2 / (2 * lambda1^2)
  # We verify by computing tau^2 independently and comparing.
  set.seed(3)
  n_time <- 50L
  At <- array(NA_real_, dim = c(2L, 2L, n_time))
  At[1L, 1L, ] <- runif(n_time, 0.8, 1.2)
  At[1L, 2L, ] <- runif(n_time, 0.5, 1.5)
  At[2L, 1L, ] <- runif(n_time, 0.1, 0.4)
  At[2L, 2L, ] <- runif(n_time, 0.3, 0.7)

  Abar      <- apply(At, MARGIN = c(1L, 2L), FUN = mean)
  eigeninfo <- eigen(Abar, symmetric = FALSE)
  lambdai   <- eigeninfo$values
  wi        <- eigeninfo$vectors
  vi        <- eigen(t(Abar), symmetric = FALSE)$vectors
  vi        <- vi %*% diag(1 / colSums(vi * wi))
  lambda1   <- Re(lambdai[1L])

  Dt <- At - array(Abar, dim = c(2L, 2L, n_time))
  kronstack <- array(NA_real_, dim = c(4L, 4L, n_time))
  for (t in seq_len(n_time)) {
    kronstack[, , t] <- kronecker(Dt[, , t], Dt[, , t])
  }
  C0    <- apply(kronstack, MARGIN = c(1L, 2L), FUN = mean)
  tausq <- Re(kronecker(vi[, 1L], vi[, 1L]) %*% C0 %*% kronecker(wi[, 1L], wi[, 1L]))

  expected_iv    <- as.numeric(tausq / lambda1^2)
  expected_ltsgr <- as.numeric(log(lambda1) - tausq / (2 * lambda1^2))

  result <- ltsgriv2x2_oneloc(At, max_lag = 0L)
  testthat::expect_equal(result["ltsgr"], c(ltsgr = expected_ltsgr), tolerance = 1e-12)
  testthat::expect_equal(result["iv"],    c(iv = expected_iv),       tolerance = 1e-12)
})
