library(testthat)
source("annual_mat_entry_r.R")
source("../R/like_neg_ltsgr_r.R")

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

# Build a minimal valid set of arguments for annual_mat_entry_r (3 locations,
# 5 times, 2 env vars, using both).
default_args <- function() {
  set.seed(1)
  n_loc  <- 3L
  n_time <- 5L
  n_env  <- 2L
  list(
    env_dat  = array(rnorm(n_loc * n_time * n_env), dim = c(n_loc, n_time, n_env)),
    env_inds = 1:2,
    mu       = c(0, 0),
    sigL     = c(1, 2),
    sigR     = c(2, 1),
    o_mat    = matrix(c(0, 1, -1, 0), 2, 2),  # 90-degree rotation, orthogonal
    mmax     = 0.8,
    log      = TRUE
  )
}

# Call annual_mat_entry_r with default_args(), overriding named elements.
call_annual_mat_entry_r <- function(...) {
  args <- default_args()
  overrides <- list(...)
  for (nm in names(overrides)) args[[nm]] <- overrides[[nm]]
  do.call(annual_mat_entry_r, args)
}

# ---------------------------------------------------------------------------
# Input validation
# ---------------------------------------------------------------------------

test_that("annual_mat_entry_r errors when env_dat is not an array", {
  testthat::expect_error(call_annual_mat_entry_r(env_dat = 1:10))
})

test_that("annual_mat_entry_r errors when env_dat is not 3-dimensional", {
  testthat::expect_error(
    call_annual_mat_entry_r(env_dat = array(1:36, c(2, 3, 2, 3))),
    "3-dimensional"
  )
})

test_that("annual_mat_entry_r errors when env_dat contains NAs", {
  a <- array(1, dim = c(2L, 3L, 2L))
  a[1L, 2L, 1L] <- NA_real_
  testthat::expect_error(call_annual_mat_entry_r(env_dat = a))
})

test_that("annual_mat_entry_r errors when env_inds is out of bounds", {
  testthat::expect_error(call_annual_mat_entry_r(env_inds = 3L))  # only 2 env vars
})

test_that("annual_mat_entry_r errors when env_inds contains duplicates", {
  testthat::expect_error(call_annual_mat_entry_r(env_inds = c(1L, 1L)))
})

test_that("annual_mat_entry_r errors when mu has wrong length", {
  testthat::expect_error(call_annual_mat_entry_r(mu = c(0, 0, 0)))
})

test_that("annual_mat_entry_r errors when sigL has a zero or negative entry", {
  testthat::expect_error(
    call_annual_mat_entry_r(sigL = c(0, 1)),
    "strictly positive"
  )
  testthat::expect_error(
    call_annual_mat_entry_r(sigL = c(-1, 1)),
    "strictly positive"
  )
})

test_that("annual_mat_entry_r errors when sigR has a zero or negative entry", {
  testthat::expect_error(
    call_annual_mat_entry_r(sigR = c(1, 0)),
    "strictly positive"
  )
})

test_that("annual_mat_entry_r errors when sigL and sigR are both Inf at the same index", {
  testthat::expect_error(
    call_annual_mat_entry_r(sigL = c(Inf, 1), sigR = c(Inf, 1)),
    "cannot both be Inf"
  )
})

test_that("annual_mat_entry_r errors when o_mat has wrong dimensions", {
  testthat::expect_error(
    call_annual_mat_entry_r(o_mat = diag(3)),
    regexp = NULL  # checkmate will supply the message
  )
})

test_that("annual_mat_entry_r errors when o_mat is not orthogonal", {
  testthat::expect_error(
    call_annual_mat_entry_r(o_mat = matrix(c(1, 1, 0, 1), 2, 2)),
    "orthogonal"
  )
})

test_that("annual_mat_entry_r errors when mmax is non-positive", {
  testthat::expect_error(call_annual_mat_entry_r(mmax = 0))
  testthat::expect_error(call_annual_mat_entry_r(mmax = -1))
})

test_that("annual_mat_entry_r errors when log is not a logical scalar", {
  testthat::expect_error(call_annual_mat_entry_r(log = 1L))
  testthat::expect_error(call_annual_mat_entry_r(log = c(TRUE, FALSE)))
})

# ---------------------------------------------------------------------------
# Output format
# ---------------------------------------------------------------------------

test_that("annual_mat_entry_r returns a finite numeric matrix of dimensions n_loc x n_time", {
  args <- default_args()
  result <- do.call(annual_mat_entry_r, args)
  n_loc  <- dim(args$env_dat)[1L]
  n_time <- dim(args$env_dat)[2L]
  testthat::expect_true(is.numeric(result))
  testthat::expect_true(is.matrix(result))
  testthat::expect_equal(dim(result), c(n_loc, n_time))
  testthat::expect_true(all(is.finite(result)))
})

test_that("annual_mat_entry_r with log=FALSE returns non-negative values", {
  result <- call_annual_mat_entry_r(log = FALSE)
  testthat::expect_true(all(result >= 0))
})

# ---------------------------------------------------------------------------
# Correctness: log=FALSE equals exp(log=TRUE)
# ---------------------------------------------------------------------------

test_that("annual_mat_entry_r log=FALSE equals exp(log=TRUE)", {
  r_log <- call_annual_mat_entry_r(log = TRUE)
  r_lin <- call_annual_mat_entry_r(log = FALSE)
  testthat::expect_equal(r_lin, exp(r_log), tolerance = 1e-12)
})

# ---------------------------------------------------------------------------
# Correctness: optimal environment gives log(m) = log(mmax) everywhere
# ---------------------------------------------------------------------------

test_that("annual_mat_entry_r gives log(mmax) when environment equals mu at all locations and times", {
  # When e_t = mu, u_t = O^T(e_t - mu) = 0, so ssq = 0 and log(m) = log(mmax).
  n_loc  <- 4L
  n_time <- 6L
  mu     <- c(3, -1)
  env_dat <- array(rep(mu, each = n_loc * n_time),
                   dim = c(n_loc, n_time, 2L))
  mmax <- 0.7
  result <- annual_mat_entry_r(env_dat, env_inds = 1:2, mu = mu,
                               sigL = c(1, 2), sigR = c(2, 3),
                               o_mat = matrix(c(0, 1, -1, 0), 2, 2),
                               mmax = mmax, log = TRUE)
  testthat::expect_equal(result, matrix(log(mmax), n_loc, n_time), tolerance = 1e-12)
})

# ---------------------------------------------------------------------------
# Correctness: 1D symmetric case, analytical formula
# ---------------------------------------------------------------------------

test_that("annual_mat_entry_r matches analytical result for 1D symmetric case", {
  # p=1, o_mat=[[1]], sigL=sigR=sig, mu=0:
  #   log(m_{k,t}) = log(mmax) - 1/2 * (env_dat[k, t, 1] / sig)^2
  set.seed(2)
  n_loc  <- 4L
  n_time <- 7L
  sig    <- 2.5
  mmax   <- 0.9
  env_dat <- array(rnorm(n_loc * n_time), dim = c(n_loc, n_time, 1L))

  result   <- annual_mat_entry_r(env_dat, env_inds = 1L, mu = 0,
                                 sigL = sig, sigR = sig,
                                 o_mat = matrix(1, 1, 1),
                                 mmax = mmax, log = TRUE)
  expected <- log(mmax) - 0.5 * (env_dat[, , 1L] / sig)^2
  testthat::expect_equal(result, expected, tolerance = 1e-12)
})

# ---------------------------------------------------------------------------
# Correctness: 1D asymmetric case, sigL and sigR used on correct sides
# ---------------------------------------------------------------------------

test_that("annual_mat_entry_r uses sigL for u <= 0 and sigR for u > 0 in 1D", {
  # Construct env_dat with known positive and negative values relative to mu.
  # Row 1, time 1: env < mu  (u < 0, should use sigL)
  # Row 2, time 1: env > mu  (u > 0, should use sigR)
  mu   <- 1.0
  sigL <- 1.0
  sigR <- 3.0
  mmax <- 1.0
  e_neg <- 0.0   # u = 0 - 1 = -1 < 0
  e_pos <- 3.0   # u = 3 - 1 =  2 > 0

  env_dat <- array(c(e_neg, e_pos), dim = c(2L, 1L, 1L))
  result  <- annual_mat_entry_r(env_dat, env_inds = 1L, mu = mu,
                                sigL = sigL, sigR = sigR,
                                o_mat = matrix(1, 1, 1),
                                mmax = mmax, log = TRUE)

  u_neg <- e_neg - mu  # -1
  u_pos <- e_pos - mu  #  2
  expected <- matrix(c(log(mmax) - 0.5 * (u_neg / sigL)^2,
                        log(mmax) - 0.5 * (u_pos / sigR)^2),
                     nrow = 2L, ncol = 1L)
  testthat::expect_equal(result, expected, tolerance = 1e-12)
})

# ---------------------------------------------------------------------------
# Correctness: saturating Inf-sigma sides
# ---------------------------------------------------------------------------

test_that("annual_mat_entry_r saturates at mmax when sigL = Inf and u <= 0", {
  # sigL = Inf means the function does not penalize deviations below mu.
  # All entries with u <= 0 should give log(m) = log(mmax).
  set.seed(3)
  n_loc  <- 5L
  n_time <- 8L
  mu     <- 0
  mmax   <- 0.6
  env_dat <- array(-abs(rnorm(n_loc * n_time)),  # all negative -> u <= 0
                   dim = c(n_loc, n_time, 1L))
  result <- annual_mat_entry_r(env_dat, env_inds = 1L, mu = mu,
                               sigL = Inf, sigR = 2,
                               o_mat = matrix(1, 1, 1),
                               mmax = mmax, log = TRUE)
  testthat::expect_equal(result, matrix(log(mmax), n_loc, n_time), tolerance = 1e-12)
})

test_that("annual_mat_entry_r saturates at mmax when sigR = Inf and u > 0", {
  set.seed(4)
  n_loc  <- 5L
  n_time <- 8L
  mu     <- 0
  mmax   <- 0.5
  env_dat <- array(abs(rnorm(n_loc * n_time)),   # all positive -> u > 0
                   dim = c(n_loc, n_time, 1L))
  result <- annual_mat_entry_r(env_dat, env_inds = 1L, mu = mu,
                               sigL = 2, sigR = Inf,
                               o_mat = matrix(1, 1, 1),
                               mmax = mmax, log = TRUE)
  testthat::expect_equal(result, matrix(log(mmax), n_loc, n_time), tolerance = 1e-12)
})

# ---------------------------------------------------------------------------
# Correctness: env_inds selects the right variables
# ---------------------------------------------------------------------------

test_that("annual_mat_entry_r using env_inds gives same result as using only those variables", {
  # Build a 3-variable env_dat; using env_inds = c(1L, 3L) should give the same
  # result as a 2-variable env_dat containing only variables 1 and 3.
  set.seed(5)
  n_loc  <- 3L
  n_time <- 6L
  env_dat_full <- array(rnorm(n_loc * n_time * 3L), dim = c(n_loc, n_time, 3L))
  env_dat_sub  <- env_dat_full[, , c(1L, 3L), drop = FALSE]
  mu   <- c(1, -1)
  sigL <- c(2, 1)
  sigR <- c(1, 3)
  o_mat <- matrix(c(0, 1, -1, 0), 2, 2)
  mmax <- 1.0

  r_full <- annual_mat_entry_r(env_dat_full, env_inds = c(1L, 3L), mu = mu,
                               sigL = sigL, sigR = sigR, o_mat = o_mat,
                               mmax = mmax, log = TRUE)
  r_sub  <- annual_mat_entry_r(env_dat_sub,  env_inds = c(1L, 2L), mu = mu,
                               sigL = sigL, sigR = sigR, o_mat = o_mat,
                               mmax = mmax, log = TRUE)
  testthat::expect_equal(r_full, r_sub, tolerance = 1e-12)
})

# ---------------------------------------------------------------------------
# Correctness: rotation invariance when sigL = sigR (symmetric)
# ---------------------------------------------------------------------------

test_that("annual_mat_entry_r result is invariant to o_mat when sigL = sigR", {
  # When sigL = sigR = sig for all i, the sum Sigma_i (u_i/sig)^2 =
  # (1/sig^2) |O^T(e - mu)|^2 = (1/sig^2) |e - mu|^2, which is independent
  # of the choice of orthogonal O.
  set.seed(6)
  n_loc  <- 4L
  n_time <- 5L
  sig    <- 1.5
  mu     <- c(0, 0)
  mmax   <- 0.8
  env_dat <- array(rnorm(n_loc * n_time * 2L), dim = c(n_loc, n_time, 2L))

  theta <- pi / 5
  o_rot <- matrix(c(cos(theta), sin(theta), -sin(theta), cos(theta)), 2, 2)

  r_id  <- annual_mat_entry_r(env_dat, env_inds = 1:2, mu = mu,
                              sigL = c(sig, sig), sigR = c(sig, sig),
                              o_mat = diag(2), mmax = mmax, log = TRUE)
  r_rot <- annual_mat_entry_r(env_dat, env_inds = 1:2, mu = mu,
                              sigL = c(sig, sig), sigR = c(sig, sig),
                              o_mat = o_rot, mmax = mmax, log = TRUE)
  testthat::expect_equal(r_rot, r_id, tolerance = 1e-10)
})

# ---------------------------------------------------------------------------
# Correctness: cross-validation against like_neg_ltsgr_r
# ---------------------------------------------------------------------------

test_that("rowMeans of annual_mat_entry_r(mmax=1, log=TRUE) equals -like_neg_ltsgr_r", {
  # like_neg_ltsgr_r computes, per location k:
  #   0.5 * mean_t( sum_i (u_{k,t,i} / sigma_i)^2 )
  # annual_mat_entry_r with mmax=1 computes log(m_{k,t}) = -0.5 * sum_i (u_{k,t,i}/sigma_i)^2
  # So rowMeans(annual_mat_entry_r(..., mmax=1, log=TRUE)) = -like_neg_ltsgr_r(...)
  set.seed(7)
  n_loc  <- 5L
  n_time <- 20L
  p      <- 2L
  env_dat <- array(rnorm(n_loc * n_time * p), dim = c(n_loc, n_time, p))
  mu      <- c(0.5, -0.5)
  sigL    <- c(1.2, 0.8)
  sigR    <- c(0.9, 1.5)
  o_mat   <- matrix(c(cos(1), sin(1), -sin(1), cos(1)), 2, 2)

  r_mat  <- rowMeans(annual_mat_entry_r(env_dat, env_inds = 1:p, mu = mu,
                                       sigL = sigL, sigR = sigR, o_mat = o_mat,
                                       mmax = 1, log = TRUE))
  r_ltsg <- -like_neg_ltsgr_r(env_dat, mu = mu, sigltil = sigL,
                               sigrtil = sigR, o_mat = o_mat)
  testthat::expect_equal(r_mat, r_ltsg, tolerance = 1e-10)
})
