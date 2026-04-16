library(testthat)
source("ltsgrivnxn_oneloc.R")
source("ltsgriv2x2_oneloc.R")

# Helper: build an n x n x n_time array of diagonal matrices given a matrix
# of diagonal time series. diag_ts is n x n_time; row i is the time series
# for the i-th diagonal entry.
make_diag_At_nxn <- function(diag_ts) {
  n      <- nrow(diag_ts)
  n_time <- ncol(diag_ts)
  At <- array(0, dim = c(n, n, n_time))
  for (i in seq_len(n)) {
    At[i, i, ] <- diag_ts[i, ]
  }
  At
}

# ---------------------------------------------------------------------------
# Input validation
# ---------------------------------------------------------------------------

test_that("ltsgrivnxn_oneloc errors on bad At dimensions", {
  # 2D array
  testthat::expect_error(
    ltsgrivnxn_oneloc(array(1, dim = c(3L, 3L))),
    "'At' must be a 3-dimensional array"
  )
  # 3D but not square
  testthat::expect_error(
    ltsgrivnxn_oneloc(array(1, dim = c(3L, 2L, 10L))),
    "'At' must be a 3-dimensional array"
  )
  # 4D
  testthat::expect_error(
    ltsgrivnxn_oneloc(array(1, dim = c(3L, 3L, 10L, 1L))),
    "'At' must be a 3-dimensional array"
  )
})

test_that("ltsgrivnxn_oneloc errors on missing values", {
  At <- array(1, dim = c(3L, 3L, 10L))
  At[1L, 2L, 5L] <- NA_real_
  testthat::expect_error(ltsgrivnxn_oneloc(At))
})

test_that("ltsgrivnxn_oneloc errors on negative entries", {
  At <- array(1, dim = c(3L, 3L, 10L))
  At[2L, 3L, 4L] <- -0.1
  testthat::expect_error(
    ltsgrivnxn_oneloc(At),
    "non-negative"
  )
})

test_that("ltsgrivnxn_oneloc errors when At is identically zero", {
  testthat::expect_error(
    ltsgrivnxn_oneloc(array(0, dim = c(3L, 3L, 10L))),
    "must not be identically zero"
  )
})

test_that("ltsgrivnxn_oneloc errors when max_lag is too large", {
  diag_ts <- matrix(rep(c(2, 1.5, 1), each = 10), nrow = 3L)
  At <- make_diag_At_nxn(diag_ts)
  # max_lag = 8 > 10 - 3 = 7
  testthat::expect_error(
    ltsgrivnxn_oneloc(At, max_lag = 8L),
    "must be no greater than n_time - 3"
  )
})

test_that("ltsgrivnxn_oneloc errors when max_lag is negative", {
  diag_ts <- matrix(rep(c(2, 1.5, 1), each = 10), nrow = 3L)
  At <- make_diag_At_nxn(diag_ts)
  testthat::expect_error(ltsgrivnxn_oneloc(At, max_lag = -1L))
})

test_that("ltsgrivnxn_oneloc errors when max_lag is non-integerish", {
  diag_ts <- matrix(rep(c(2, 1.5, 1), each = 10), nrow = 3L)
  At <- make_diag_At_nxn(diag_ts)
  testthat::expect_error(ltsgrivnxn_oneloc(At, max_lag = 1.5))
})

# ---------------------------------------------------------------------------
# Default max_lag behavior
# ---------------------------------------------------------------------------

test_that("ltsgrivnxn_oneloc default max_lag is min(20, n_time - 3)", {
  # Small n_time: default should be n_time - 3, not 20.
  diag_ts_small <- matrix(rep(c(2, 1.5, 1), each = 10), nrow = 3L)
  At_small <- make_diag_At_nxn(diag_ts_small)  # n_time = 10, n_time-3 = 7
  testthat::expect_equal(
    ltsgrivnxn_oneloc(At_small),
    ltsgrivnxn_oneloc(At_small, max_lag = 7L)
  )

  # Large n_time: default should be 20, not n_time - 3.
  diag_ts_large <- matrix(rep(c(2, 1.5, 1), each = 50), nrow = 3L)
  At_large <- make_diag_At_nxn(diag_ts_large)  # n_time = 50, n_time-3 = 47
  testthat::expect_equal(
    ltsgrivnxn_oneloc(At_large),
    ltsgrivnxn_oneloc(At_large, max_lag = 20L)
  )
})

# ---------------------------------------------------------------------------
# Output format
# ---------------------------------------------------------------------------

test_that("ltsgrivnxn_oneloc returns a named numeric vector of length 2", {
  set.seed(1)
  n      <- 3L
  n_time <- 50L
  At <- array(NA_real_, dim = c(n, n, n_time))
  At[1L, 1L, ] <- runif(n_time, 0.5, 1.5)
  At[1L, 2L, ] <- runif(n_time, 1.0, 2.0)
  At[1L, 3L, ] <- runif(n_time, 0.5, 1.0)
  At[2L, 1L, ] <- runif(n_time, 0.2, 0.6)
  At[2L, 2L, ] <- runif(n_time, 0.3, 0.7)
  At[2L, 3L, ] <- 0
  At[3L, 1L, ] <- 0
  At[3L, 2L, ] <- runif(n_time, 0.1, 0.4)
  At[3L, 3L, ] <- runif(n_time, 0.5, 0.9)
  result <- ltsgrivnxn_oneloc(At, max_lag = 5L)
  testthat::expect_true(is.numeric(result))
  testthat::expect_length(result, 2L)
  testthat::expect_equal(names(result), c("ltsgr", "iv"))
  testthat::expect_true(all(is.finite(result)))
})

# ---------------------------------------------------------------------------
# Correctness: constant matrices (3x3)
# ---------------------------------------------------------------------------

test_that("ltsgrivnxn_oneloc gives ltsgr = log(lambda1) and iv = 0 for constant 3x3 matrices", {
  # When D_t = 0 for all t, tau^2 = 0 and theta = 0, so iv = 0 and
  # ltsgr = log(lambda1).
  A <- matrix(c(0.8, 0.3, 0.1,
                1.5, 0.6, 0.0,
                0.0, 0.4, 0.7), nrow = 3L, byrow = TRUE)
  n_time <- 20L
  At <- array(rep(A, n_time), dim = c(3L, 3L, n_time))
  lambda1 <- Re(eigen(A, symmetric = FALSE)$values[1L])
  result <- ltsgrivnxn_oneloc(At, max_lag = 0L)
  testthat::expect_equal(result["ltsgr"], c(ltsgr = log(lambda1)), tolerance = 1e-10)
  testthat::expect_equal(result["iv"],    c(iv = 0),               tolerance = 1e-10)
})

test_that("ltsgrivnxn_oneloc gives ltsgr = log(lambda1) for constant 3x3 matrices, various max_lag", {
  A <- matrix(c(1.2, 0.4, 0.2,
                0.5, 0.7, 0.0,
                0.0, 0.3, 0.8), nrow = 3L, byrow = TRUE)
  n_time <- 30L
  At <- array(rep(A, n_time), dim = c(3L, 3L, n_time))
  lambda1 <- Re(eigen(A, symmetric = FALSE)$values[1L])
  for (ml in c(0L, 5L, 10L)) {
    result <- ltsgrivnxn_oneloc(At, max_lag = ml)
    testthat::expect_equal(result["ltsgr"], c(ltsgr = log(lambda1)), tolerance = 1e-10)
    testthat::expect_equal(result["iv"],    c(iv = 0),               tolerance = 1e-10)
  }
})

# ---------------------------------------------------------------------------
# Correctness: constant matrices (4x4)
# ---------------------------------------------------------------------------

test_that("ltsgrivnxn_oneloc gives ltsgr = log(lambda1) and iv = 0 for constant 4x4 matrices", {
  A <- matrix(c(0.5, 0.2, 0.1, 0.0,
                1.2, 0.6, 0.0, 0.0,
                0.0, 0.4, 0.7, 0.0,
                0.0, 0.0, 0.3, 0.8), nrow = 4L, byrow = TRUE)
  n_time <- 20L
  At <- array(rep(A, n_time), dim = c(4L, 4L, n_time))
  lambda1 <- Re(eigen(A, symmetric = FALSE)$values[1L])
  result <- ltsgrivnxn_oneloc(At, max_lag = 0L)
  testthat::expect_equal(result["ltsgr"], c(ltsgr = log(lambda1)), tolerance = 1e-10)
  testthat::expect_equal(result["iv"],    c(iv = 0),               tolerance = 1e-10)
})

# ---------------------------------------------------------------------------
# Correctness: diagonal iid case, analytical result (3x3)
# ---------------------------------------------------------------------------

test_that("ltsgrivnxn_oneloc matches analytical result for diagonal iid 3x3 matrices", {
  # Setup: diagonal matrices At = diag(a_t, b_t, c_t) with
  #   a_t alternating: mu_a + delta, mu_a - delta, ... (n_time even)
  #   b_t, c_t constant: mu_b, mu_c
  # Then:
  #   Abar = diag(mu_a, mu_b, mu_c), lambda1 = mu_a (assuming mu_a largest)
  #   w1 = v1 = e_1 = [1, 0, 0]^T (already biorthonormal for diagonal)
  #   D_t[1,1] = a_t - mu_a, all other D_t entries zero
  #   C_0 is 9x9; only [1,1] entry is E((a_t - mu_a)^2) = delta^2
  #   kron(v1,v1) = kron(w1,w1) = e_1 in R^9
  #   tausq = delta^2, theta = 0 (max_lag = 0)
  #   iv    = delta^2 / mu_a^2
  #   ltsgr = log(mu_a) - delta^2 / (2 * mu_a^2)

  mu_a  <- 3.0
  mu_b  <- 2.0
  mu_c  <- 1.0
  delta <- 0.2
  n_time <- 100L  # even, so mean(a_t) = mu_a exactly

  a <- mu_a + delta * rep(c(1, -1), n_time / 2L)
  b <- rep(mu_b, n_time)
  cc <- rep(mu_c, n_time)
  At <- make_diag_At_nxn(rbind(a, b, cc))

  expected_iv    <- delta^2 / mu_a^2
  expected_ltsgr <- log(mu_a) - delta^2 / (2 * mu_a^2)

  result <- ltsgrivnxn_oneloc(At, max_lag = 0L)
  testthat::expect_equal(result["ltsgr"], c(ltsgr = expected_ltsgr), tolerance = 1e-10)
  testthat::expect_equal(result["iv"],    c(iv = expected_iv),       tolerance = 1e-10)
})

# ---------------------------------------------------------------------------
# Correctness: ltsgr < log(lambda1) when there is genuine variation (3x3)
# ---------------------------------------------------------------------------

test_that("ltsgrivnxn_oneloc gives ltsgr < log(lambda1) and iv > 0 with iid 3x3 variation", {
  # Tuljapurkar's approximation gives ltsgr < log(lambda1) when tau^2 > 0,
  # reflecting Jensen's inequality / stochastic penalty.
  set.seed(7)
  n      <- 3L
  n_time <- 200L
  At <- array(NA_real_, dim = c(n, n, n_time))
  At[1L, 1L, ] <- runif(n_time, 0.5, 1.5)
  At[1L, 2L, ] <- runif(n_time, 1.0, 2.0)
  At[1L, 3L, ] <- runif(n_time, 0.5, 1.0)
  At[2L, 1L, ] <- runif(n_time, 0.2, 0.6)
  At[2L, 2L, ] <- runif(n_time, 0.3, 0.7)
  At[2L, 3L, ] <- 0
  At[3L, 1L, ] <- 0
  At[3L, 2L, ] <- runif(n_time, 0.1, 0.4)
  At[3L, 3L, ] <- runif(n_time, 0.5, 0.9)
  Abar    <- apply(At, MARGIN = c(1L, 2L), FUN = mean)
  lambda1 <- Re(eigen(Abar, symmetric = FALSE)$values[1L])
  result  <- ltsgrivnxn_oneloc(At, max_lag = 0L)
  testthat::expect_lt(result["ltsgr"], log(lambda1))
  testthat::expect_gt(result["iv"],    0)
})

# ---------------------------------------------------------------------------
# Correctness: max_lag = 0 matches independently computed iv and ltsgr (3x3)
# ---------------------------------------------------------------------------

test_that("ltsgrivnxn_oneloc with max_lag=0 matches independently computed iv and ltsgr for 3x3", {
  # For max_lag = 0, theta = 0 and:
  #   iv    = tau^2 / lambda1^2
  #   ltsgr = log(lambda1) - tau^2 / (2 * lambda1^2)
  # We verify by computing tau^2 independently and comparing.
  set.seed(3)
  n      <- 3L
  n_time <- 50L
  At <- array(NA_real_, dim = c(n, n, n_time))
  At[1L, 1L, ] <- runif(n_time, 0.8, 1.2)
  At[1L, 2L, ] <- runif(n_time, 0.5, 1.5)
  At[1L, 3L, ] <- runif(n_time, 0.3, 0.8)
  At[2L, 1L, ] <- runif(n_time, 0.1, 0.4)
  At[2L, 2L, ] <- runif(n_time, 0.3, 0.7)
  At[2L, 3L, ] <- 0
  At[3L, 1L, ] <- 0
  At[3L, 2L, ] <- runif(n_time, 0.1, 0.4)
  At[3L, 3L, ] <- runif(n_time, 0.3, 0.7)

  nsq       <- n^2L
  Abar      <- apply(At, MARGIN = c(1L, 2L), FUN = mean)
  eigeninfo <- eigen(Abar, symmetric = FALSE)
  lambdai   <- eigeninfo$values
  wi        <- eigeninfo$vectors
  vi        <- eigen(t(Abar), symmetric = FALSE)$vectors
  vi        <- vi %*% diag(1 / colSums(vi * wi))
  lambda1   <- Re(lambdai[1L])

  Dt <- At - array(Abar, dim = c(n, n, n_time))
  kronstack <- array(NA_real_, dim = c(nsq, nsq, n_time))
  for (t in seq_len(n_time)) {
    kronstack[, , t] <- kronecker(Dt[, , t], Dt[, , t])
  }
  C0    <- apply(kronstack, MARGIN = c(1L, 2L), FUN = mean)
  tausq <- Re(kronecker(vi[, 1L], vi[, 1L]) %*% C0 %*% kronecker(wi[, 1L], wi[, 1L]))

  expected_iv    <- as.numeric(tausq / lambda1^2)
  expected_ltsgr <- as.numeric(log(lambda1) - tausq / (2 * lambda1^2))

  result <- ltsgrivnxn_oneloc(At, max_lag = 0L)
  testthat::expect_equal(result["ltsgr"], c(ltsgr = expected_ltsgr), tolerance = 1e-12)
  testthat::expect_equal(result["iv"],    c(iv = expected_iv),       tolerance = 1e-12)
})

# ---------------------------------------------------------------------------
# Correctness: 1x1 case
# ---------------------------------------------------------------------------

test_that("ltsgrivnxn_oneloc gives ltsgr = log(lambda1) and iv = 0 for constant 1x1 matrices", {
  # When all a_t = mu, D_t = 0, so tausq = 0 and iv = 0.
  mu     <- 1.8
  n_time <- 20L
  At <- array(mu, dim = c(1L, 1L, n_time))
  result <- ltsgrivnxn_oneloc(At, max_lag = 0L)
  testthat::expect_equal(result["ltsgr"], c(ltsgr = log(mu)), tolerance = 1e-10)
  testthat::expect_equal(result["iv"],    c(iv = 0),          tolerance = 1e-10)
})

test_that("ltsgrivnxn_oneloc matches analytical result for 1x1 iid alternating series", {
  # For 1x1 matrices: a_t alternating mu + delta, mu - delta (n_time even).
  # Tuljapurkar's approximation:
  #   tausq = mean((a_t - mu)^2) = delta^2
  #   theta = 0  (no second eigenvalue/eigenvector exists for n = 1)
  #   iv    = delta^2 / mu^2
  #   ltsgr = log(mu) - delta^2 / (2 * mu^2)
  mu     <- 2.5
  delta  <- 0.3
  n_time <- 100L  # even, so mean(a_t) = mu exactly
  a <- mu + delta * rep(c(1, -1), n_time / 2L)
  At <- array(a, dim = c(1L, 1L, n_time))
  expected_iv    <- delta^2 / mu^2
  expected_ltsgr <- log(mu) - delta^2 / (2 * mu^2)
  result <- ltsgrivnxn_oneloc(At, max_lag = 0L)
  testthat::expect_equal(result["ltsgr"], c(ltsgr = expected_ltsgr), tolerance = 1e-10)
  testthat::expect_equal(result["iv"],    c(iv = expected_iv),       tolerance = 1e-10)
})

test_that("ltsgrivnxn_oneloc 1x1 ignores max_lag entirely", {
  # For n = 1, max_lag is irrelevant (theta = 0 always) and is silently
  # overridden to 0 internally. Consequently:
  #   - values that would fail validation for n > 1 must not error for n = 1
  #     (e.g. negative, larger than n_time - 3, non-integerish, NULL)
  #   - all supplied values must produce identical results
  set.seed(11)
  n_time <- 50L
  At <- array(runif(n_time, 1.0, 3.0), dim = c(1L, 1L, n_time))
  result_default <- ltsgrivnxn_oneloc(At)                        # NULL max_lag
  result_0       <- ltsgrivnxn_oneloc(At, max_lag = 0L)
  result_10      <- ltsgrivnxn_oneloc(At, max_lag = 10L)
  result_large   <- ltsgrivnxn_oneloc(At, max_lag = 999L)        # > n_time - 3
  result_neg     <- ltsgrivnxn_oneloc(At, max_lag = -5L)         # negative
  result_frac    <- ltsgrivnxn_oneloc(At, max_lag = 3.7)         # non-integerish
  for (res in list(result_0, result_10, result_large, result_neg, result_frac)) {
    testthat::expect_equal(res["ltsgr"], result_default["ltsgr"], tolerance = 1e-14)
    testthat::expect_equal(res["iv"],    result_default["iv"],    tolerance = 1e-14)
  }
})

# ---------------------------------------------------------------------------
# Cross-validation: n x n function with 2x2 input matches 2x2 function
# ---------------------------------------------------------------------------

test_that("ltsgrivnxn_oneloc matches ltsgriv2x2_oneloc when n = 2", {
  set.seed(99)
  n_time <- 80L
  At <- array(NA_real_, dim = c(2L, 2L, n_time))
  At[1L, 1L, ] <- runif(n_time, 0.5, 1.5)
  At[1L, 2L, ] <- runif(n_time, 1.0, 2.0)
  At[2L, 1L, ] <- runif(n_time, 0.2, 0.6)
  At[2L, 2L, ] <- runif(n_time, 0.5, 0.9)

  result_nxn <- ltsgrivnxn_oneloc(At, max_lag = 5L)
  result_2x2 <- ltsgriv2x2_oneloc(At, max_lag = 5L)

  testthat::expect_equal(result_nxn["ltsgr"], result_2x2["ltsgr"], tolerance = 1e-12)
  testthat::expect_equal(result_nxn["iv"],    result_2x2["iv"],    tolerance = 1e-12)
})

test_that("ltsgrivnxn_oneloc matches ltsgriv2x2_oneloc for 2x2 constant matrices", {
  A <- matrix(c(0.9, 0.4, 1.2, 0.7), nrow = 2L)
  n_time <- 25L
  At <- array(rep(A, n_time), dim = c(2L, 2L, n_time))

  for (ml in c(0L, 3L, 7L)) {
    result_nxn <- ltsgrivnxn_oneloc(At, max_lag = ml)
    result_2x2 <- ltsgriv2x2_oneloc(At, max_lag = ml)
    testthat::expect_equal(result_nxn["ltsgr"], result_2x2["ltsgr"], tolerance = 1e-12)
    testthat::expect_equal(result_nxn["iv"],    result_2x2["iv"],    tolerance = 1e-12)
  }
})
