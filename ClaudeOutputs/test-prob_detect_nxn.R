library(testthat)
library(xsdmMle)   # provides log1mexp, log1pexp, checkmate
source("annual_mat_entry_r.R")
source("annual_mat_entry_cpp.R")   # also compiles annual_mat_entry.cpp via Rcpp::sourceCpp
source("ltsgrivnxn_oneloc.R")
source("ltsgrivnxn.R")
source("ltsgrnxn.R")
source("detection_link.R")
source("detection_link_iv.R")
source("loglik_bio_nxn.R")
source("prob_detect_nxn.R")

# ---------------------------------------------------------------------------
# Helpers (same as test-loglik_bio_nxn.R)
# ---------------------------------------------------------------------------

# Build a minimal valid 1x1 model (n=1, detection_link).
make_1x1_inputs <- function(n_loc = 5L, n_time = 30L) {
  set.seed(11)
  env_dat <- array(rnorm(n_loc * n_time * 2L), dim = c(n_loc, n_time, 2L))
  occ     <- c(rep(1L, ceiling(n_loc / 2)), rep(0L, floor(n_loc / 2)))

  model_structure <- list(
    env_inds = c(1L, 2L),
    max_lag  = 0L,
    det_type = 0L
  )
  model_params <- list(
    list(mu    = c(0.2, -0.3),
         sigL  = c(1.5, 1.2),
         sigR  = c(1.0, 2.0),
         o_mat = matrix(c(cos(0.4), sin(0.4), -sin(0.4), cos(0.4)), 2, 2),
         mmax  = 0.9),
    list(pd = 0.8, b = 2.0, c = -0.1)
  )
  list(env_dat = env_dat, occ = occ,
       model_structure = model_structure, model_params = model_params)
}

# Build a minimal valid 2x2 model (n=2, detection_link_iv).
make_2x2_inputs <- function(n_loc = 6L, n_time = 40L) {
  set.seed(22)
  env_dat <- array(rnorm(n_loc * n_time * 3L), dim = c(n_loc, n_time, 3L))
  occ     <- c(rep(1L, 3L), rep(0L, 3L))

  make_entry_params <- function(env_inds, mu, sigL, sigR, mmax) {
    p      <- length(env_inds)
    params <- list(mu = mu, sigL = sigL, sigR = sigR, mmax = mmax)
    if (p > 1L) params$o_mat <- diag(p)
    list(env_inds = env_inds, params = params)
  }
  e1 <- make_entry_params(1L,       mu = 0.1,        sigL = 1.2, sigR = 0.9, mmax = 0.7)
  e2 <- make_entry_params(2L,       mu = -0.2,       sigL = 1.5, sigR = 1.5, mmax = 0.5)
  e3 <- make_entry_params(3L,       mu = 0.3,        sigL = 0.8, sigR = 1.1, mmax = 0.6)
  e4 <- make_entry_params(c(1L,2L), mu = c(0, 0.1),  sigL = c(1,1), sigR = c(1,1), mmax = 0.8)

  model_structure <- list(e1$env_inds, e2$env_inds, e3$env_inds, e4$env_inds, 5L, 1L)
  model_params    <- list(e1$params, e2$params, e3$params, e4$params,
                          list(pd = 0.9, alpha = 1.5, beta = 2.0, gamma = 0.5))
  list(env_dat = env_dat, occ = occ,
       model_structure = model_structure, model_params = model_params)
}

# Build a 2x2 model with one zero entry (entry [2,1]), detection_link.
make_2x2_with_zero_entry <- function(n_loc = 6L, n_time = 40L) {
  set.seed(33)
  env_dat <- array(rnorm(n_loc * n_time * 2L), dim = c(n_loc, n_time, 2L))
  occ     <- c(rep(1L, 3L), rep(0L, 3L))

  entry_params <- function(env_inds, mu, sigL, sigR, mmax) {
    p      <- length(env_inds)
    params <- list(mu = mu, sigL = sigL, sigR = sigR, mmax = mmax)
    if (p > 1L) params$o_mat <- diag(p)
    params
  }
  model_structure <- list(
    c(1L), integer(0), c(2L), c(1L, 2L), 5L, 0L
  )
  model_params <- list(
    entry_params(c(1L),    mu = 0.1,       sigL = 1.2, sigR = 0.9, mmax = 0.7),
    list(),
    entry_params(c(2L),    mu = -0.2,      sigL = 1.5, sigR = 1.5, mmax = 0.5),
    entry_params(c(1L,2L), mu = c(0, 0.1), sigL = c(1,1), sigR = c(1,1), mmax = 0.8),
    list(pd = 0.85, b = 1.8, c = 0.0)
  )
  list(env_dat = env_dat, occ = occ,
       model_structure = model_structure, model_params = model_params)
}

# ---------------------------------------------------------------------------
# Test 1: pipeline consistency for n=1, detection_link
# ---------------------------------------------------------------------------

test_that("prob_detect_nxn matches manual pipeline: n=1, detection_link", {
  inp <- make_1x1_inputs()

  result <- prob_detect_nxn(inp$env_dat,
                             inp$model_structure, inp$model_params,
                             return_prob = FALSE)

  # Manual pipeline
  ep    <- inp$model_params[[1L]]
  entry <- annual_mat_entry_cpp(inp$env_dat,
                                env_inds = inp$model_structure[[1L]],
                                mu = ep$mu, sigL = ep$sigL, sigR = ep$sigR,
                                o_mat = ep$o_mat, mmax = ep$mmax, log = FALSE)
  mats       <- array(entry, dim = c(dim(inp$env_dat)[1L], dim(inp$env_dat)[2L], 1L, 1L))
  ltsgr_vals <- ltsgrnxn(mats, inp$model_structure$max_lag)
  dp         <- inp$model_params[[2L]]
  log_p      <- detection_link(ltsgr_vals, pd = dp$pd, b = dp$b, c = dp$c,
                                return_prob = FALSE)

  expect_equal(result, log_p, tolerance = 1e-10)
})

# ---------------------------------------------------------------------------
# Test 2: pipeline consistency for n=2, detection_link_iv
# ---------------------------------------------------------------------------

test_that("prob_detect_nxn matches manual pipeline: n=2, detection_link_iv", {
  inp    <- make_2x2_inputs()
  n_loc  <- dim(inp$env_dat)[1L]
  n_time <- dim(inp$env_dat)[2L]

  result <- prob_detect_nxn(inp$env_dat,
                             inp$model_structure, inp$model_params,
                             return_prob = FALSE)

  # Manual pipeline
  mats <- array(NA_real_, dim = c(n_loc, n_time, 2L, 2L))
  for (k in seq_len(4L)) {
    mat_row <- ((k - 1L) %% 2L) + 1L
    mat_col <- ((k - 1L) %/% 2L) + 1L
    ep      <- inp$model_params[[k]]
    p_k     <- length(inp$model_structure[[k]])
    o_mat_k <- if (p_k == 1L) matrix(1, 1, 1) else ep$o_mat
    mats[, , mat_row, mat_col] <- annual_mat_entry_cpp(
      inp$env_dat, env_inds = inp$model_structure[[k]],
      mu = ep$mu, sigL = ep$sigL, sigR = ep$sigR,
      o_mat = o_mat_k, mmax = ep$mmax, log = FALSE)
  }
  lts        <- ltsgrivnxn(mats)
  ltsgr_vals <- lts[, "ltsgr"]
  iv_vals    <- lts[, "iv"]
  dp         <- inp$model_params[[5L]]
  log_p      <- detection_link_iv(ltsgr_vals, iv_vals,
                                   pd = dp$pd, alpha = dp$alpha,
                                   beta = dp$beta, gamma = dp$gamma,
                                   return_prob = FALSE)

  expect_equal(result, log_p, tolerance = 1e-7)
})

# ---------------------------------------------------------------------------
# Test 3: return_prob=TRUE gives exp of log-scale result
# ---------------------------------------------------------------------------

test_that("prob_detect_nxn return_prob=TRUE equals exp of log-scale result", {
  inp <- make_1x1_inputs()

  log_result  <- prob_detect_nxn(inp$env_dat,
                                  inp$model_structure, inp$model_params,
                                  return_prob = FALSE)
  prob_result <- prob_detect_nxn(inp$env_dat,
                                  inp$model_structure, inp$model_params,
                                  return_prob = TRUE)

  expect_equal(prob_result, exp(log_result), tolerance = 1e-12)
})

# ---------------------------------------------------------------------------
# Test 4: return_prob=TRUE gives values in (0, 1]
# ---------------------------------------------------------------------------

test_that("prob_detect_nxn return_prob=TRUE gives values in (0, 1]", {
  for (fn in list(make_1x1_inputs, make_2x2_inputs)) {
    inp    <- fn()
    result <- prob_detect_nxn(inp$env_dat,
                               inp$model_structure, inp$model_params,
                               return_prob = TRUE)
    expect_true(all(result > 0 & result <= 1))
  }
})

# ---------------------------------------------------------------------------
# Test 5: result is always a numeric vector of length n_loc
# ---------------------------------------------------------------------------

test_that("prob_detect_nxn always returns numeric vector of length n_loc", {
  for (fn in list(make_1x1_inputs, make_2x2_inputs)) {
    inp   <- fn()
    n_loc <- dim(inp$env_dat)[1L]
    res_log  <- prob_detect_nxn(inp$env_dat,
                                 inp$model_structure, inp$model_params,
                                 return_prob = FALSE)
    res_prob <- prob_detect_nxn(inp$env_dat,
                                 inp$model_structure, inp$model_params,
                                 return_prob = TRUE)
    expect_true(is.numeric(res_log))
    expect_length(res_log, n_loc)
    expect_true(is.numeric(res_prob))
    expect_length(res_prob, n_loc)
  }
})

# ---------------------------------------------------------------------------
# Test 6: log-scale result is <= 0 for every location
# ---------------------------------------------------------------------------

test_that("prob_detect_nxn log-scale result is non-positive for all locations", {
  for (fn in list(make_1x1_inputs, make_2x2_inputs)) {
    inp    <- fn()
    result <- prob_detect_nxn(inp$env_dat,
                               inp$model_structure, inp$model_params,
                               return_prob = FALSE)
    expect_true(all(result <= 0))
  }
})

# ---------------------------------------------------------------------------
# Test 7: consistency with loglik_bio_nxn
# When all occ = 1, loglik_bio_nxn per-location equals occ*log_p = log_p,
# so it should match prob_detect_nxn(return_prob=FALSE).
# ---------------------------------------------------------------------------

test_that("log-scale output matches loglik_bio_nxn per-location with all occ=1", {
  inp   <- make_1x1_inputs()
  n_loc <- dim(inp$env_dat)[1L]
  occ1  <- rep(1L, n_loc)

  log_p  <- prob_detect_nxn(inp$env_dat,
                              inp$model_structure, inp$model_params,
                              return_prob = FALSE)
  ll_vec <- loglik_bio_nxn(inp$env_dat, occ1,
                            inp$model_structure, inp$model_params,
                            sum_log_p = FALSE)

  expect_equal(log_p, ll_vec, tolerance = 1e-12)
})

test_that("log-scale output matches loglik_bio_nxn per-location with all occ=1: 2x2", {
  inp   <- make_2x2_inputs()
  n_loc <- dim(inp$env_dat)[1L]
  occ1  <- rep(1L, n_loc)

  log_p  <- prob_detect_nxn(inp$env_dat,
                              inp$model_structure, inp$model_params,
                              return_prob = FALSE)
  ll_vec <- loglik_bio_nxn(inp$env_dat, occ1,
                            inp$model_structure, inp$model_params,
                            sum_log_p = FALSE)

  expect_equal(log_p, ll_vec, tolerance = 1e-7)
})

# ---------------------------------------------------------------------------
# Test 8: edge case — Inf sigL for one matrix entry
# ---------------------------------------------------------------------------

test_that("prob_detect_nxn runs correctly when sigL = Inf for a matrix entry", {
  inp <- make_1x1_inputs()
  inp$model_params[[1L]]$sigL[1L] <- Inf

  result <- prob_detect_nxn(inp$env_dat,
                             inp$model_structure, inp$model_params)

  expect_true(is.numeric(result))
  expect_length(result, dim(inp$env_dat)[1L])
  expect_true(all(is.finite(result)))
})

# ---------------------------------------------------------------------------
# Test 9: edge case — Inf sigR for one matrix entry
# ---------------------------------------------------------------------------

test_that("prob_detect_nxn runs correctly when sigR = Inf for a matrix entry", {
  inp <- make_2x2_inputs()
  inp$model_params[[3L]]$sigR <- Inf

  result <- prob_detect_nxn(inp$env_dat,
                             inp$model_structure, inp$model_params)

  expect_true(is.numeric(result))
  expect_length(result, dim(inp$env_dat)[1L])
  expect_true(all(is.finite(result)))
})

# ---------------------------------------------------------------------------
# Test 10: edge case — pd = 1 (upper boundary)
# ---------------------------------------------------------------------------

test_that("prob_detect_nxn runs correctly when pd = 1", {
  inp <- make_1x1_inputs()
  inp$model_params[[2L]]$pd <- 1.0

  result <- prob_detect_nxn(inp$env_dat,
                             inp$model_structure, inp$model_params)

  expect_true(is.numeric(result))
  expect_true(all(is.finite(result)))
})

# ---------------------------------------------------------------------------
# Test 11: zero matrix entry works correctly
# ---------------------------------------------------------------------------

test_that("prob_detect_nxn runs correctly with a zero matrix entry", {
  inp    <- make_2x2_with_zero_entry()
  result <- prob_detect_nxn(inp$env_dat,
                             inp$model_structure, inp$model_params)
  expect_true(is.numeric(result))
  expect_length(result, dim(inp$env_dat)[1L])
  expect_true(all(is.finite(result)))
})

test_that("prob_detect_nxn zero-entry result matches manual pipeline", {
  inp    <- make_2x2_with_zero_entry()
  n_loc  <- dim(inp$env_dat)[1L]
  n_time <- dim(inp$env_dat)[2L]

  result <- prob_detect_nxn(inp$env_dat,
                             inp$model_structure, inp$model_params)

  mats <- array(0.0, dim = c(n_loc, n_time, 2L, 2L))
  active <- list(
    list(k = 1L, row = 1L, col = 1L),
    list(k = 3L, row = 1L, col = 2L),
    list(k = 4L, row = 2L, col = 2L)
  )
  for (item in active) {
    ep      <- inp$model_params[[item$k]]
    p_k     <- length(inp$model_structure[[item$k]])
    o_mat_k <- if (p_k == 1L) matrix(1, 1, 1) else ep$o_mat
    mats[, , item$row, item$col] <- annual_mat_entry_cpp(
      inp$env_dat, env_inds = inp$model_structure[[item$k]],
      mu = ep$mu, sigL = ep$sigL, sigR = ep$sigR,
      o_mat = o_mat_k, mmax = ep$mmax, log = FALSE)
  }
  ltsgr_vals <- ltsgrnxn(mats)
  dp         <- inp$model_params[[5L]]
  log_p      <- detection_link(ltsgr_vals, pd = dp$pd, b = dp$b, c = dp$c,
                                return_prob = FALSE)

  expect_equal(result, log_p, tolerance = 1e-10)
})

# ---------------------------------------------------------------------------
# Input validation tests
# ---------------------------------------------------------------------------

test_that("prob_detect_nxn errors when env_dat is not a 3D array", {
  inp <- make_1x1_inputs()
  expect_error(
    prob_detect_nxn(matrix(1, 5, 10),
                    inp$model_structure, inp$model_params)
  )
})

test_that("prob_detect_nxn errors when env_dat contains NAs", {
  inp       <- make_1x1_inputs()
  bad       <- inp$env_dat
  bad[1L, 1L, 1L] <- NA_real_
  expect_error(
    prob_detect_nxn(bad, inp$model_structure, inp$model_params)
  )
})

test_that("prob_detect_nxn errors when model_structure length is not n^2 + 2", {
  inp    <- make_1x1_inputs()
  bad_ms <- c(inp$model_structure, list(1L))
  expect_error(
    prob_detect_nxn(inp$env_dat, bad_ms, inp$model_params),
    "perfect square"
  )
})

test_that("prob_detect_nxn errors when model_structure env_inds are not in order", {
  inp    <- make_1x1_inputs()
  bad_ms <- inp$model_structure
  bad_ms[[1L]] <- c(2L, 1L)
  bad_mp <- inp$model_params
  bad_mp[[1L]]$mu    <- c(0.1, 0.2)
  bad_mp[[1L]]$sigL  <- c(1.0, 1.0)
  bad_mp[[1L]]$sigR  <- c(1.0, 1.0)
  bad_mp[[1L]]$o_mat <- diag(2)
  expect_error(
    prob_detect_nxn(inp$env_dat, bad_ms, bad_mp),
    "strictly increasing"
  )
})

test_that("prob_detect_nxn errors when model_structure last element is not 0 or 1", {
  inp          <- make_1x1_inputs()
  bad_ms       <- inp$model_structure
  bad_ms[[3L]] <- 2L
  expect_error(
    prob_detect_nxn(inp$env_dat, bad_ms, inp$model_params)
  )
})

test_that("prob_detect_nxn errors when model_params has wrong length", {
  inp    <- make_1x1_inputs()
  bad_mp <- c(inp$model_params, list(list()))
  expect_error(
    prob_detect_nxn(inp$env_dat, inp$model_structure, bad_mp)
  )
})

test_that("prob_detect_nxn errors when model_params entry has wrong mu length", {
  inp           <- make_1x1_inputs()
  bad_mp        <- inp$model_params
  bad_mp[[1L]]$mu <- c(0, 0, 0)
  expect_error(
    prob_detect_nxn(inp$env_dat, inp$model_structure, bad_mp),
    "mu"
  )
})

test_that("prob_detect_nxn errors when model_params entry o_mat has wrong dimensions", {
  inp             <- make_1x1_inputs()
  bad_mp          <- inp$model_params
  bad_mp[[1L]]$o_mat <- diag(3)
  expect_error(
    prob_detect_nxn(inp$env_dat, inp$model_structure, bad_mp),
    "o_mat"
  )
})

test_that("prob_detect_nxn errors when detection params are missing (detection_link)", {
  inp           <- make_1x1_inputs()
  bad_mp        <- inp$model_params
  bad_mp[[2L]]  <- list(pd = 0.8, b = 2.0)   # missing 'c'
  expect_error(
    prob_detect_nxn(inp$env_dat, inp$model_structure, bad_mp),
    "Missing"
  )
})

test_that("prob_detect_nxn errors when detection params are missing (detection_link_iv)", {
  inp          <- make_2x2_inputs()
  bad_mp       <- inp$model_params
  bad_mp[[5L]] <- list(pd = 0.8, alpha = 1.0)   # missing beta and gamma
  expect_error(
    prob_detect_nxn(inp$env_dat, inp$model_structure, bad_mp),
    "Missing"
  )
})

test_that("prob_detect_nxn errors when o_mat is supplied for a p=1 matrix entry", {
  inp             <- make_2x2_inputs()
  bad_mp          <- inp$model_params
  bad_mp[[1L]]$o_mat <- matrix(1, 1, 1)
  expect_error(
    prob_detect_nxn(inp$env_dat, inp$model_structure, bad_mp),
    "must not contain 'o_mat'"
  )
})

test_that("prob_detect_nxn errors when zero entry paired with non-empty model_params", {
  inp          <- make_2x2_with_zero_entry()
  bad_mp       <- inp$model_params
  bad_mp[[2L]] <- list(mu = 0, sigL = 1, sigR = 1, mmax = 0.5)
  expect_error(
    prob_detect_nxn(inp$env_dat, inp$model_structure, bad_mp),
    "empty list"
  )
})
