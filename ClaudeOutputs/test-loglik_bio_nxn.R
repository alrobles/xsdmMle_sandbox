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

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

# Build a minimal valid 1x1 model (n=1, detection_link).
make_1x1_inputs <- function(n_loc = 5L, n_time = 30L) {
  set.seed(11)
  env_dat <- array(rnorm(n_loc * n_time * 2L), dim = c(n_loc, n_time, 2L))
  occ     <- c(rep(1L, ceiling(n_loc / 2)), rep(0L, floor(n_loc / 2)))

  model_structure <- list(
    env_inds = c(1L, 2L),   # matrix entry [1,1] depends on env vars 1 and 2
    max_lag  = 0L,           # max_lag for Tuljapurkar approximation
    det_type = 0L            # use detection_link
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

  # Column-major: entry 1=[1,1], 2=[2,1], 3=[1,2], 4=[2,2]
  make_entry_params <- function(env_inds, mu, sigL, sigR, mmax) {
    p      <- length(env_inds)
    params <- list(mu = mu, sigL = sigL, sigR = sigR, mmax = mmax)
    if (p > 1L) params$o_mat <- diag(p)   # o_mat omitted for p==1
    list(env_inds = env_inds, params = params)
  }
  e1 <- make_entry_params(1L,      mu = 0.1,        sigL = 1.2, sigR = 0.9, mmax = 0.7)
  e2 <- make_entry_params(2L,      mu = -0.2,       sigL = 1.5, sigR = 1.5, mmax = 0.5)
  e3 <- make_entry_params(3L,      mu = 0.3,        sigL = 0.8, sigR = 1.1, mmax = 0.6)
  e4 <- make_entry_params(c(1L,2L),mu = c(0, 0.1), sigL = c(1,1), sigR = c(1,1), mmax = 0.8)

  model_structure <- list(e1$env_inds, e2$env_inds, e3$env_inds, e4$env_inds, 5L, 1L)
  model_params    <- list(e1$params,   e2$params,   e3$params,   e4$params,
                          list(pd = 0.9, alpha = 1.5, beta = 2.0, gamma = 0.5))
  list(env_dat = env_dat, occ = occ,
       model_structure = model_structure, model_params = model_params)
}

# ---------------------------------------------------------------------------
# Test 1: pipeline consistency for n=1, detection_link
# Manually replicate the pipeline and check the result matches.
# ---------------------------------------------------------------------------

test_that("loglik_bio_nxn matches manual pipeline: n=1, detection_link", {
  inp <- make_1x1_inputs()

  result_nosum <- loglik_bio_nxn(inp$env_dat, inp$occ,
                            inp$model_structure, inp$model_params,
                            sum_log_p = FALSE)
  result <- sum(result_nosum)
  
  # Manual pipeline ----------------------------------------------------------
  # Step 2: matrix entries (only one entry for 1x1)
  k        <- 1L
  ep       <- inp$model_params[[k]]
  entry_nl <- annual_mat_entry_cpp(inp$env_dat,
                                   env_inds = inp$model_structure[[k]],
                                   mu = ep$mu, sigL = ep$sigL, sigR = ep$sigR,
                                   o_mat = ep$o_mat, mmax = ep$mmax,
                                   log = FALSE)
  mats <- array(entry_nl, dim = c(dim(inp$env_dat)[1L], dim(inp$env_dat)[2L], 1L, 1L))

  # Step 3: ltsgr
  ltsgr_vals <- ltsgrnxn(mats,inp$model_structure$max_lag)

  # Step 4: log detection probability
  dp     <- inp$model_params[[2L]]
  log_p  <- detection_link(ltsgr_vals, pd = dp$pd, b = dp$b, c = dp$c)

  # Step 5: log-likelihood
  occ    <- as.numeric(inp$occ)
  expected_nosum <- occ * log_p + (1 - occ) * log1mexp(-log_p)
  expected <- sum(expected_nosum)
  
  testthat::expect_equal(result_nosum, expected_nosum, tolerance = 1e-10)
  testthat::expect_equal(result, expected, tolerance = 1e-10)
})

# ---------------------------------------------------------------------------
# Test 2: pipeline consistency for n=2, detection_link_iv
# ---------------------------------------------------------------------------

test_that("loglik_bio_nxn matches manual pipeline: n=2, detection_link_iv", {
  inp <- make_2x2_inputs()
  n_loc  <- dim(inp$env_dat)[1L]
  n_time <- dim(inp$env_dat)[2L]

  result_nosum <- loglik_bio_nxn(inp$env_dat, inp$occ,
                            inp$model_structure, inp$model_params,
                            sum_log_p = FALSE)
  result <- sum(result_nosum)
  
  # Manual pipeline ----------------------------------------------------------
  # Step 2: four matrix entries in column-major order.
  # For p==1 entries, o_mat is not in model_params; supply matrix(1,1,1).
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

  # Step 3: ltsgr and iv
  lts        <- ltsgrivnxn(mats)
  ltsgr_vals <- lts[, "ltsgr"]
  iv_vals    <- lts[, "iv"]

  # Step 4: log detection probability
  dp    <- inp$model_params[[5L]]
  log_p <- detection_link_iv(ltsgr_vals, iv_vals,
                              pd = dp$pd, alpha = dp$alpha,
                              beta = dp$beta, gamma = dp$gamma)

  # Step 5: log-likelihood
  occ      <- as.numeric(inp$occ)
  expected_nosum <- occ * log_p + (1 - occ) * log1mexp(-log_p)
  expected <- sum(expected_nosum)

  testthat::expect_equal(result_nosum, expected_nosum, tolerance = 1e-7)
  testthat::expect_equal(result, expected, tolerance = 1e-7)
})

# ---------------------------------------------------------------------------
# Test 3: sum_log_p = FALSE returns a numeric vector of length n_loc
# ---------------------------------------------------------------------------

test_that("loglik_bio_nxn with sum_log_p=FALSE returns vector of length n_loc", {
  inp    <- make_1x1_inputs()
  n_loc  <- dim(inp$env_dat)[1L]

  result_sum <- loglik_bio_nxn(inp$env_dat, inp$occ,
                                inp$model_structure, inp$model_params,
                                sum_log_p = TRUE)
  result_vec <- loglik_bio_nxn(inp$env_dat, inp$occ,
                                inp$model_structure, inp$model_params,
                                sum_log_p = FALSE)

  testthat::expect_true(is.numeric(result_sum))
  testthat::expect_length(result_sum, 1L)
  testthat::expect_true(is.numeric(result_vec))
  testthat::expect_length(result_vec, n_loc)
  testthat::expect_equal(sum(result_vec), result_sum, tolerance = 1e-12)
})

# ---------------------------------------------------------------------------
# Test 4: return_prob = TRUE gives exp of log-scale result
# ---------------------------------------------------------------------------

test_that("loglik_bio_nxn return_prob=TRUE equals exp of log-scale result", {
  inp <- make_1x1_inputs()

  log_res  <- loglik_bio_nxn(inp$env_dat, inp$occ,
                              inp$model_structure, inp$model_params,
                              return_prob = FALSE)
  prob_res <- loglik_bio_nxn(inp$env_dat, inp$occ,
                              inp$model_structure, inp$model_params,
                              return_prob = TRUE)

  testthat::expect_equal(prob_res, exp(log_res), tolerance = 1e-12)
})

# ---------------------------------------------------------------------------
# Test 5: return_prob=TRUE, sum_log_p=FALSE gives vector of probabilities in (0,1]
# ---------------------------------------------------------------------------

test_that("loglik_bio_nxn return_prob=TRUE, sum_log_p=FALSE gives values in (0,1]", {
  inp    <- make_1x1_inputs()
  result <- loglik_bio_nxn(inp$env_dat, inp$occ,
                            inp$model_structure, inp$model_params,
                            return_prob = TRUE, sum_log_p = FALSE)
  testthat::expect_true(all(result > 0 & result <= 1))
})

# ---------------------------------------------------------------------------
# Test 6: occ all 1 — log-likelihood equals sum(log_p)
# ---------------------------------------------------------------------------

test_that("loglik_bio_nxn with all occ=1 equals sum of log detection probs", {
  inp     <- make_1x1_inputs()
  n_loc   <- dim(inp$env_dat)[1L]
  occ_all <- rep(1L, n_loc)

  result  <- loglik_bio_nxn(inp$env_dat, occ_all,
                             inp$model_structure, inp$model_params,
                             sum_log_p = FALSE)

  # When all occ=1, each term is occ*log_p + 0 = log_p.
  # Compute log_p manually.
  ep    <- inp$model_params[[1L]]
  entry <- annual_mat_entry_cpp(inp$env_dat,
                                env_inds = inp$model_structure[[1L]],
                                mu = ep$mu, sigL = ep$sigL, sigR = ep$sigR,
                                o_mat = ep$o_mat, mmax = ep$mmax, log = FALSE)
  mats  <- array(entry, dim = c(n_loc, dim(inp$env_dat)[2L], 1L, 1L))
  dp    <- inp$model_params[[2L]]
  log_p <- detection_link(ltsgrnxn(mats), pd = dp$pd, b = dp$b, c = dp$c)

  testthat::expect_equal(result, log_p, tolerance = 1e-10)
})

# ---------------------------------------------------------------------------
# Test 7: occ all 0 — log-likelihood equals sum(log(1-p)) = sum(log1mexp(-log_p))
# ---------------------------------------------------------------------------

test_that("loglik_bio_nxn with all occ=0 equals sum of log(1-p)", {
  inp     <- make_1x1_inputs()
  n_loc   <- dim(inp$env_dat)[1L]
  occ_none <- rep(0L, n_loc)

  result <- loglik_bio_nxn(inp$env_dat, occ_none,
                            inp$model_structure, inp$model_params,
                            sum_log_p = FALSE)

  ep    <- inp$model_params[[1L]]
  entry <- annual_mat_entry_cpp(inp$env_dat,
                                env_inds = inp$model_structure[[1L]],
                                mu = ep$mu, sigL = ep$sigL, sigR = ep$sigR,
                                o_mat = ep$o_mat, mmax = ep$mmax, log = FALSE)
  n_time <- dim(inp$env_dat)[2L]
  mats   <- array(entry, dim = c(n_loc, n_time, 1L, 1L))
  dp     <- inp$model_params[[2L]]
  log_p  <- detection_link(ltsgrnxn(mats), pd = dp$pd, b = dp$b, c = dp$c)

  testthat::expect_equal(result, log1mexp(-log_p), tolerance = 1e-10)
})

# ---------------------------------------------------------------------------
# Test 8: edge case — Inf sigL for one matrix entry
# ---------------------------------------------------------------------------

test_that("loglik_bio_nxn runs correctly when sigL = Inf for a matrix entry", {
  inp <- make_1x1_inputs()
  # Set sigL[1] = Inf for the single matrix entry (saturating left side).
  inp$model_params[[1L]]$sigL[1L] <- Inf

  result <- loglik_bio_nxn(inp$env_dat, inp$occ,
                            inp$model_structure, inp$model_params)

  testthat::expect_true(is.numeric(result))
  testthat::expect_length(result, 1L)
  testthat::expect_true(is.finite(result))
})

# ---------------------------------------------------------------------------
# Test 9: edge case — Inf sigR for one matrix entry
# ---------------------------------------------------------------------------

test_that("loglik_bio_nxn runs correctly when sigR = Inf for a matrix entry", {
  inp <- make_2x2_inputs()
  # Set sigR = Inf for entry 3 (matrix position [1,2]).
  inp$model_params[[3L]]$sigR <- Inf

  result <- loglik_bio_nxn(inp$env_dat, inp$occ,
                            inp$model_structure, inp$model_params)

  testthat::expect_true(is.numeric(result))
  testthat::expect_length(result, 1L)
  testthat::expect_true(is.finite(result))
})

# ---------------------------------------------------------------------------
# Test 10: edge case — pd = 1 (upper boundary)
# ---------------------------------------------------------------------------

test_that("loglik_bio_nxn runs correctly when pd = 1", {
  inp <- make_1x1_inputs()
  inp$model_params[[2L]]$pd <- 1.0

  result <- loglik_bio_nxn(inp$env_dat, inp$occ,
                            inp$model_structure, inp$model_params)

  testthat::expect_true(is.numeric(result))
  testthat::expect_true(is.finite(result))
})

# ---------------------------------------------------------------------------
# Input validation tests
# ---------------------------------------------------------------------------

test_that("loglik_bio_nxn errors when env_dat is not a 3D array", {
  inp <- make_1x1_inputs()
  testthat::expect_error(
    loglik_bio_nxn(matrix(1, 5, 10), inp$occ,
                   inp$model_structure, inp$model_params)
  )
})

test_that("loglik_bio_nxn errors when env_dat contains NAs", {
  inp <- make_1x1_inputs()
  bad <- inp$env_dat
  bad[1L, 1L, 1L] <- NA_real_
  testthat::expect_error(
    loglik_bio_nxn(bad, inp$occ, inp$model_structure, inp$model_params)
  )
})

test_that("loglik_bio_nxn errors when occ has wrong length", {
  inp <- make_1x1_inputs()
  testthat::expect_error(
    loglik_bio_nxn(inp$env_dat, inp$occ[-1L],
                   inp$model_structure, inp$model_params)
  )
})

test_that("loglik_bio_nxn errors when occ contains values other than 0 and 1", {
  inp    <- make_1x1_inputs()
  bad_occ <- inp$occ
  bad_occ[1L] <- 2L
  testthat::expect_error(
    loglik_bio_nxn(inp$env_dat, bad_occ,
                   inp$model_structure, inp$model_params)
  )
})

test_that("loglik_bio_nxn errors when model_structure length is not n^2 + 2", {
  inp <- make_1x1_inputs()
  # Length 4 would imply n_sq = 2, which is not a perfect square.
  bad_ms <- c(inp$model_structure, list(1L))
  testthat::expect_error(
    loglik_bio_nxn(inp$env_dat, inp$occ, bad_ms, inp$model_params),
    "perfect square"
  )
})

test_that("loglik_bio_nxn errors when model_structure env_inds are not in order", {
  inp <- make_1x1_inputs()
  bad_ms <- inp$model_structure
  bad_ms[[1L]] <- c(2L, 1L)   # reversed order
  # Also update model_params to be consistent so the error is about order
  bad_mp <- inp$model_params
  bad_mp[[1L]]$mu   <- c(0.1, 0.2)
  bad_mp[[1L]]$sigL <- c(1.0, 1.0)
  bad_mp[[1L]]$sigR <- c(1.0, 1.0)
  bad_mp[[1L]]$o_mat <- diag(2)
  testthat::expect_error(
    loglik_bio_nxn(inp$env_dat, inp$occ, bad_ms, bad_mp),
    "strictly increasing"
  )
})

test_that("loglik_bio_nxn errors when model_structure last element is not 0 or 1", {
  inp <- make_1x1_inputs()
  bad_ms <- inp$model_structure
  bad_ms[[3L]] <- 2L
  testthat::expect_error(
    loglik_bio_nxn(inp$env_dat, inp$occ, bad_ms, inp$model_params)
  )
})

test_that("loglik_bio_nxn errors when model_params has wrong length", {
  inp <- make_1x1_inputs()
  bad_mp <- c(inp$model_params, list(list()))
  testthat::expect_error(
    loglik_bio_nxn(inp$env_dat, inp$occ, inp$model_structure, bad_mp)
  )
})

test_that("loglik_bio_nxn errors when model_params entry has wrong mu length", {
  inp <- make_1x1_inputs()
  bad_mp <- inp$model_params
  bad_mp[[1L]]$mu <- c(0, 0, 0)   # length 3 but env_inds has length 2
  testthat::expect_error(
    loglik_bio_nxn(inp$env_dat, inp$occ, inp$model_structure, bad_mp),
    "mu"
  )
})

test_that("loglik_bio_nxn errors when model_params entry o_mat has wrong dimensions", {
  inp <- make_1x1_inputs()
  bad_mp <- inp$model_params
  bad_mp[[1L]]$o_mat <- diag(3)   # 3x3 but p=2
  testthat::expect_error(
    loglik_bio_nxn(inp$env_dat, inp$occ, inp$model_structure, bad_mp),
    "o_mat"
  )
})

test_that("loglik_bio_nxn errors when detection params are missing (detection_link)", {
  inp <- make_1x1_inputs()
  bad_mp <- inp$model_params
  bad_mp[[2L]] <- list(pd = 0.8, b = 2.0)   # missing 'c'
  testthat::expect_error(
    loglik_bio_nxn(inp$env_dat, inp$occ, inp$model_structure, bad_mp),
    "Missing"
  )
})

test_that("loglik_bio_nxn errors when detection params are missing (detection_link_iv)", {
  inp <- make_2x2_inputs()
  bad_mp <- inp$model_params
  bad_mp[[5L]] <- list(pd = 0.8, alpha = 1.0)   # missing beta and gamma
  testthat::expect_error(
    loglik_bio_nxn(inp$env_dat, inp$occ, inp$model_structure, bad_mp),
    "Missing"
  )
})

test_that("loglik_bio_nxn errors when detection_link params given for detection_link_iv model", {
  inp <- make_2x2_inputs()   # uses detection_link_iv (last element = 1)
  bad_mp <- inp$model_params
  bad_mp[[5L]] <- list(pd = 0.8, b = 2.0, c = 0.0)   # detection_link params instead
  testthat::expect_error(
    loglik_bio_nxn(inp$env_dat, inp$occ, inp$model_structure, bad_mp),
    "Missing"
  )
})

test_that("loglik_bio_nxn errors when o_mat is supplied for a p=1 matrix entry", {
  inp    <- make_2x2_inputs()
  bad_mp <- inp$model_params
  # Entry k=1 depends on one env var (p=1); o_mat must not be present.
  bad_mp[[1L]]$o_mat <- matrix(1, 1, 1)
  testthat::expect_error(
    loglik_bio_nxn(inp$env_dat, inp$occ, inp$model_structure, bad_mp),
    "must not contain 'o_mat'"
  )
})

# ---------------------------------------------------------------------------
# Zero-entry tests
# ---------------------------------------------------------------------------

# Helper: build a 2x2 model where entry [2,1] (column-major index 2) is
# always zero (e.g., juveniles do not breed).  All other entries are driven
# by environmental variables as usual.
make_2x2_with_zero_entry <- function(n_loc = 6L, n_time = 40L) {
  set.seed(33)
  env_dat <- array(rnorm(n_loc * n_time * 2L), dim = c(n_loc, n_time, 2L))
  occ     <- c(rep(1L, 3L), rep(0L, 3L))

  # Column-major: k=1 -> [1,1], k=2 -> [2,1] (zero), k=3 -> [1,2], k=4 -> [2,2]
  entry_params <- function(env_inds, mu, sigL, sigR, mmax) {
    p      <- length(env_inds)
    params <- list(mu = mu, sigL = sigL, sigR = sigR, mmax = mmax)
    if (p > 1L) params$o_mat <- diag(p)   # o_mat omitted for p==1
    params
  }

  model_structure <- list(
    c(1L),          # [1,1]: driven by env var 1
    integer(0),     # [2,1]: always zero
    c(2L),          # [1,2]: driven by env var 2
    c(1L, 2L),      # [2,2]: driven by env vars 1 and 2
    5L,             # max_lag for Tuljapurkar approximation
    0L              # use detection_link
  )
  model_params <- list(
    entry_params(c(1L),    mu = 0.1,       sigL = 1.2, sigR = 0.9, mmax = 0.7),
    list(),                                # empty list for zero entry
    entry_params(c(2L),    mu = -0.2,      sigL = 1.5, sigR = 1.5, mmax = 0.5),
    entry_params(c(1L,2L), mu = c(0, 0.1), sigL = c(1,1), sigR = c(1,1), mmax = 0.8),
    list(pd = 0.85, b = 1.8, c = 0.0)
  )
  list(env_dat = env_dat, occ = occ,
       model_structure = model_structure, model_params = model_params)
}

test_that("loglik_bio_nxn runs correctly with a zero matrix entry", {
  inp    <- make_2x2_with_zero_entry()
  result <- loglik_bio_nxn(inp$env_dat, inp$occ,
                            inp$model_structure, inp$model_params)
  testthat::expect_true(is.numeric(result))
  testthat::expect_length(result, 1L)
  testthat::expect_true(is.finite(result))
})

test_that("loglik_bio_nxn zero-entry result matches manual pipeline", {
  inp    <- make_2x2_with_zero_entry()
  n_loc  <- dim(inp$env_dat)[1L]
  n_time <- dim(inp$env_dat)[2L]

  result <- loglik_bio_nxn(inp$env_dat, inp$occ,
                            inp$model_structure, inp$model_params)

  # Manual pipeline: build mats with entry [2,1] set to zero.
  # For p==1 entries, o_mat is not in model_params; supply matrix(1,1,1).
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
  # entry [2,1] stays 0 as initialized

  ltsgr_vals <- ltsgrnxn(mats)
  dp         <- inp$model_params[[5L]]
  log_p      <- detection_link(ltsgr_vals, pd = dp$pd, b = dp$b, c = dp$c)
  occ        <- as.numeric(inp$occ)
  expected   <- sum(occ * log_p + (1 - occ) * log1mexp(-log_p))

  testthat::expect_equal(result, expected, tolerance = 1e-10)
})

test_that("loglik_bio_nxn with zero entry gives different result than non-zero entry", {
  # Verifies the zero entry actually affects the output (i.e., is not silently
  # replaced by a non-zero value).
  inp_zero   <- make_2x2_with_zero_entry()
  inp_nonzero <- inp_zero

  # Replace the zero entry with a non-zero one (p=1, so no o_mat).
  inp_nonzero$model_structure[[2L]] <- c(1L)
  inp_nonzero$model_params[[2L]]    <- list(mu = 0, sigL = 1, sigR = 1, mmax = 0.5)

  res_zero    <- loglik_bio_nxn(inp_zero$env_dat,    inp_zero$occ,
                                 inp_zero$model_structure,    inp_zero$model_params)
  res_nonzero <- loglik_bio_nxn(inp_nonzero$env_dat, inp_nonzero$occ,
                                 inp_nonzero$model_structure, inp_nonzero$model_params)

  testthat::expect_false(isTRUE(all.equal(res_zero, res_nonzero)))
})

test_that("loglik_bio_nxn errors when zero entry paired with non-empty model_params", {
  inp <- make_2x2_with_zero_entry()
  bad_mp       <- inp$model_params
  bad_mp[[2L]] <- list(mu = 0, sigL = 1, sigR = 1,   # should be empty list
                       o_mat = matrix(1, 1, 1), mmax = 0.5)
  testthat::expect_error(
    loglik_bio_nxn(inp$env_dat, inp$occ, inp$model_structure, bad_mp),
    "empty list"
  )
})
