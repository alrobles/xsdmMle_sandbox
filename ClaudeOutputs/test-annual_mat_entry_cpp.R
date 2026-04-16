library(testthat)
library(xsdmMle)
source("annual_mat_entry_r.R")
source("annual_mat_entry_cpp.R")  # also compiles annual_mat_entry.cpp via Rcpp::sourceCpp

# These tests verify that annual_mat_entry_cpp produces results numerically
# identical to annual_mat_entry_r (within floating-point tolerance) across a
# range of randomly generated inputs covering different dimensions, matrix
# sizes, and parameter combinations.

# ---------------------------------------------------------------------------
# Helper: generate a valid random orthogonal matrix of size p x p
# ---------------------------------------------------------------------------

rand_ortho <- function(p) {
  qr.Q(qr(matrix(rnorm(p * p), p, p)))
}

# ---------------------------------------------------------------------------
# Test 1: small case, p = 1, symmetric, log = TRUE
# ---------------------------------------------------------------------------

test_that("annual_mat_entry_cpp matches annual_mat_entry_r: p=1, symmetric, log=TRUE", {
  set.seed(101)
  n_loc  <- 5L;  n_time <- 10L;  n_env <- 1L
  env_dat <- array(rnorm(n_loc * n_time * n_env), dim = c(n_loc, n_time, n_env))
  mu   <- 0.3
  sigL <- 1.5
  sigR <- 1.5
  o_mat <- matrix(1, 1, 1)
  mmax  <- 0.7

  r_r   <- annual_mat_entry_r(env_dat, env_inds = 1L, mu = mu,
                              sigL = sigL, sigR = sigR, o_mat = o_mat,
                              mmax = mmax, log = TRUE)
  r_cpp <- annual_mat_entry_cpp(env_dat, env_inds = 1L, mu = mu,
                                sigL = sigL, sigR = sigR, o_mat = o_mat,
                                mmax = mmax, log = TRUE, num_threads = 1L)
  testthat::expect_equal(r_cpp, r_r, tolerance = 1e-10)
})

# ---------------------------------------------------------------------------
# Test 2: small case, p = 1, asymmetric, log = FALSE
# ---------------------------------------------------------------------------

test_that("annual_mat_entry_cpp matches annual_mat_entry_r: p=1, asymmetric, log=FALSE", {
  set.seed(102)
  n_loc  <- 4L;  n_time <- 8L;  n_env <- 1L
  env_dat <- array(rnorm(n_loc * n_time * n_env), dim = c(n_loc, n_time, n_env))
  mu   <- -0.5
  sigL <- 1.2
  sigR <- 2.5
  o_mat <- matrix(-1, 1, 1)  # valid 1x1 orthogonal matrix
  mmax  <- 0.9

  r_r   <- annual_mat_entry_r(env_dat, env_inds = 1L, mu = mu,
                              sigL = sigL, sigR = sigR, o_mat = o_mat,
                              mmax = mmax, log = FALSE)
  r_cpp <- annual_mat_entry_cpp(env_dat, env_inds = 1L, mu = mu,
                                sigL = sigL, sigR = sigR, o_mat = o_mat,
                                mmax = mmax, log = FALSE, num_threads = 1L)
  testthat::expect_equal(r_cpp, r_r, tolerance = 1e-10)
})

# ---------------------------------------------------------------------------
# Test 3: p = 2, rotation, asymmetric, log = TRUE
# ---------------------------------------------------------------------------

test_that("annual_mat_entry_cpp matches annual_mat_entry_r: p=2, rotation, log=TRUE", {
  set.seed(103)
  n_loc  <- 10L;  n_time <- 20L;  n_env <- 2L
  env_dat <- array(rnorm(n_loc * n_time * n_env), dim = c(n_loc, n_time, n_env))
  mu   <- c(0.2, -0.4)
  sigL <- c(1.3, 0.9)
  sigR <- c(0.8, 2.1)
  theta <- pi / 7
  o_mat <- matrix(c(cos(theta), sin(theta), -sin(theta), cos(theta)), 2, 2)
  mmax  <- 0.6

  r_r   <- annual_mat_entry_r(env_dat, env_inds = 1:2, mu = mu,
                              sigL = sigL, sigR = sigR, o_mat = o_mat,
                              mmax = mmax, log = TRUE)
  r_cpp <- annual_mat_entry_cpp(env_dat, env_inds = 1:2, mu = mu,
                                sigL = sigL, sigR = sigR, o_mat = o_mat,
                                mmax = mmax, log = TRUE, num_threads = 1L)
  testthat::expect_equal(r_cpp, r_r, tolerance = 1e-10)
})

# ---------------------------------------------------------------------------
# Test 4: p = 2, random orthogonal matrix, log = FALSE
# ---------------------------------------------------------------------------

test_that("annual_mat_entry_cpp matches annual_mat_entry_r: p=2, random o_mat, log=FALSE", {
  set.seed(104)
  n_loc  <- 8L;  n_time <- 15L;  n_env <- 2L
  env_dat <- array(rnorm(n_loc * n_time * n_env), dim = c(n_loc, n_time, n_env))
  mu    <- c(1.0, -1.0)
  sigL  <- c(2.0, 0.5)
  sigR  <- c(0.5, 3.0)
  o_mat <- rand_ortho(2)
  mmax  <- 1.2

  r_r   <- annual_mat_entry_r(env_dat, env_inds = 1:2, mu = mu,
                              sigL = sigL, sigR = sigR, o_mat = o_mat,
                              mmax = mmax, log = FALSE)
  r_cpp <- annual_mat_entry_cpp(env_dat, env_inds = 1:2, mu = mu,
                                sigL = sigL, sigR = sigR, o_mat = o_mat,
                                mmax = mmax, log = FALSE, num_threads = 1L)
  testthat::expect_equal(r_cpp, r_r, tolerance = 1e-10)
})

# ---------------------------------------------------------------------------
# Test 5: p = 3, random orthogonal matrix, log = TRUE
# ---------------------------------------------------------------------------

test_that("annual_mat_entry_cpp matches annual_mat_entry_r: p=3, random o_mat, log=TRUE", {
  set.seed(105)
  n_loc  <- 12L;  n_time <- 25L;  n_env <- 3L
  env_dat <- array(rnorm(n_loc * n_time * n_env), dim = c(n_loc, n_time, n_env))
  mu    <- c(0.5, -0.3, 1.1)
  sigL  <- c(1.5, 0.8, 2.0)
  sigR  <- c(0.7, 2.2, 1.0)
  o_mat <- rand_ortho(3)
  mmax  <- 0.85

  r_r   <- annual_mat_entry_r(env_dat, env_inds = 1:3, mu = mu,
                              sigL = sigL, sigR = sigR, o_mat = o_mat,
                              mmax = mmax, log = TRUE)
  r_cpp <- annual_mat_entry_cpp(env_dat, env_inds = 1:3, mu = mu,
                                sigL = sigL, sigR = sigR, o_mat = o_mat,
                                mmax = mmax, log = TRUE, num_threads = 1L)
  testthat::expect_equal(r_cpp, r_r, tolerance = 1e-10)
})

# ---------------------------------------------------------------------------
# Test 6: env_inds selects a subset of env variables (p < n_env)
# ---------------------------------------------------------------------------

test_that("annual_mat_entry_cpp matches annual_mat_entry_r: env_inds subset", {
  set.seed(106)
  n_loc  <- 6L;  n_time <- 12L;  n_env <- 4L
  env_dat <- array(rnorm(n_loc * n_time * n_env), dim = c(n_loc, n_time, n_env))
  env_inds <- c(1L, 4L)
  mu    <- c(0.1, -0.2)
  sigL  <- c(1.1, 1.8)
  sigR  <- c(2.0, 0.9)
  o_mat <- rand_ortho(2)
  mmax  <- 0.75

  r_r   <- annual_mat_entry_r(env_dat, env_inds = env_inds, mu = mu,
                              sigL = sigL, sigR = sigR, o_mat = o_mat,
                              mmax = mmax, log = TRUE)
  r_cpp <- annual_mat_entry_cpp(env_dat, env_inds = env_inds, mu = mu,
                                sigL = sigL, sigR = sigR, o_mat = o_mat,
                                mmax = mmax, log = TRUE, num_threads = 1L)
  testthat::expect_equal(r_cpp, r_r, tolerance = 1e-10)
})

# ---------------------------------------------------------------------------
# Test 7: Inf sigma on one side (saturation)
# ---------------------------------------------------------------------------

test_that("annual_mat_entry_cpp matches annual_mat_entry_r: Inf sigL", {
  set.seed(107)
  n_loc  <- 5L;  n_time <- 10L;  n_env <- 1L
  env_dat <- array(rnorm(n_loc * n_time * n_env), dim = c(n_loc, n_time, n_env))
  mu   <- 0.0
  sigL <- Inf
  sigR <- 1.5
  o_mat <- matrix(1, 1, 1)
  mmax  <- 0.8

  r_r   <- annual_mat_entry_r(env_dat, env_inds = 1L, mu = mu,
                              sigL = sigL, sigR = sigR, o_mat = o_mat,
                              mmax = mmax, log = TRUE)
  r_cpp <- annual_mat_entry_cpp(env_dat, env_inds = 1L, mu = mu,
                                sigL = sigL, sigR = sigR, o_mat = o_mat,
                                mmax = mmax, log = TRUE, num_threads = 1L)
  testthat::expect_equal(r_cpp, r_r, tolerance = 1e-10)
})

# ---------------------------------------------------------------------------
# Test 8: larger input, multi-threaded
# ---------------------------------------------------------------------------

test_that("annual_mat_entry_cpp matches annual_mat_entry_r: larger input, multi-threaded", {
  set.seed(108)
  n_loc  <- 50L;  n_time <- 40L;  n_env <- 3L
  env_dat <- array(rnorm(n_loc * n_time * n_env), dim = c(n_loc, n_time, n_env))
  mu    <- c(0.0, 1.0, -1.0)
  sigL  <- c(1.0, 2.0, 0.5)
  sigR  <- c(2.0, 0.5, 1.5)
  o_mat <- rand_ortho(3)
  mmax  <- 0.95

  r_r   <- annual_mat_entry_r(env_dat, env_inds = 1:3, mu = mu,
                              sigL = sigL, sigR = sigR, o_mat = o_mat,
                              mmax = mmax, log = TRUE)
  r_cpp <- annual_mat_entry_cpp(env_dat, env_inds = 1:3, mu = mu,
                                sigL = sigL, sigR = sigR, o_mat = o_mat,
                                mmax = mmax, log = TRUE)  # use default num_threads
  testthat::expect_equal(r_cpp, r_r, tolerance = 1e-10)
})

# ---------------------------------------------------------------------------
# Test 9: output dimensions are correct
# ---------------------------------------------------------------------------

test_that("annual_mat_entry_cpp returns a matrix of dimensions n_loc x n_time", {
  set.seed(109)
  n_loc  <- 7L;  n_time <- 11L;  n_env <- 2L
  env_dat <- array(rnorm(n_loc * n_time * n_env), dim = c(n_loc, n_time, n_env))
  mu    <- c(0, 0)
  sigL  <- c(1, 1)
  sigR  <- c(1, 1)
  o_mat <- diag(2)
  mmax  <- 1.0

  r_cpp <- annual_mat_entry_cpp(env_dat, env_inds = 1:2, mu = mu,
                                sigL = sigL, sigR = sigR, o_mat = o_mat,
                                mmax = mmax, log = TRUE, num_threads = 1L)
  testthat::expect_true(is.matrix(r_cpp))
  testthat::expect_equal(dim(r_cpp), c(n_loc, n_time))
  testthat::expect_true(all(is.finite(r_cpp)))
})
