library(testthat)
library(xsdmMle)   # provides expit, log1mexp, checkmate

source("create_vectormath_names_nxn.R")
source("math_to_bio_nxn.R")
source("annual_mat_entry_cpp.R")   # also compiles annual_mat_entry.cpp via Rcpp::sourceCpp
source("ltsgrivnxn_oneloc.R")
source("ltsgrivnxn.R")
source("ltsgrnxn.R")
source("detection_link.R")
source("detection_link_iv.R")
source("loglik_bio_nxn.R")
source("loglik_math_nxn.R")

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

# 1x1 model (n=1): single matrix entry (p=1) anchored at [1,1], detection_link.
# Full math-scale vector: mu_1_1 | sigL_1_1 | sigR_1_1 | pd | b | c  (6 values, no mmax).
make_math_1x1 <- function(n_loc = 5L, n_time = 30L) {
  set.seed(101)
  ms              <- list(c(1L), 0L, 0L)
  ae              <- c(1L, 1L)
  env_dat         <- array(rnorm(n_loc * n_time), dim = c(n_loc, n_time, 1L))
  occ             <- c(1L, 1L, 0L, 0L, 1L)
  nms             <- create_vectormath_names_nxn(ms, ae)
  math_params     <- setNames(c(0.3, log(1.2), log(0.9), -0.5, log(2.0), 0.1), nms)
  list(env_dat = env_dat, occ = occ, ms = ms, ae = ae, mp = math_params)
}

# 1x1 model with p=2 entry (two env vars), anchored at [1,1], detection_link.
# Full math-scale vector:
#   mu_1_1, mu_1_2 | sigL_1_1, sigL_1_2 | sigR_1_1, sigR_1_2 | o_mat_1_2_1 | pd | b | c
#   (10 values)
make_math_1x1_p2 <- function(n_loc = 6L, n_time = 35L) {
  set.seed(202)
  ms              <- list(c(1L, 2L), 0L, 0L)
  ae              <- c(1L, 1L)
  env_dat         <- array(rnorm(n_loc * n_time * 2L), dim = c(n_loc, n_time, 2L))
  occ             <- c(1L, 1L, 1L, 0L, 0L, 0L)
  nms             <- create_vectormath_names_nxn(ms, ae)
  math_params     <- setNames(c(
    0.1, -0.2,            # mu_1_1, mu_1_2
    log(1.3), log(0.9),   # sigL_1_1, sigL_1_2
    log(1.0), log(1.5),   # sigR_1_1, sigR_1_2
    0.4,                  # o_mat_1_2_1
    -0.2, log(1.8), 0.05  # pd, b, c
  ), nms)
  list(env_dat = env_dat, occ = occ, ms = ms, ae = ae, mp = math_params)
}

# 2x2 model with one zero entry, anchored at [1,1], detection_link_iv.
# Column-major: k=1 [1,1] p=1 ANCHORED; k=2 [2,1] p=1; k=3 [1,2] p=1; k=4 [2,2] ZERO.
# Full math-scale vector:
#   k=1 (anchored, p=1): mu_1_1 | sigL_1_1 | sigR_1_1              (3 values)
#   k=2 (p=1):           mu_2_1 | sigL_2_1 | sigR_2_1 | mmax_2     (4 values)
#   k=3 (p=1):           mu_3_1 | sigL_3_1 | sigR_3_1 | mmax_3     (4 values)
#   k=4 (zero):          (nothing)
#   detection_link_iv:   pd | alpha | beta | gamma                  (4 values)
#   Total: 15
make_math_2x2 <- function(n_loc = 6L, n_time = 40L) {
  set.seed(303)
  ms              <- list(c(1L), c(2L), c(1L), integer(0), 0L, 1L)
  ae              <- c(1L, 1L)
  env_dat         <- array(rnorm(n_loc * n_time * 2L), dim = c(n_loc, n_time, 2L))
  occ             <- c(1L, 1L, 1L, 0L, 0L, 0L)
  nms             <- create_vectormath_names_nxn(ms, ae)
  math_params     <- setNames(c(
    0.2, log(1.5), log(1.0),             # k=1 anchored (no mmax)
    -0.1, log(1.2), log(1.3), log(0.7),  # k=2
    0.1,  log(0.9), log(1.1), log(0.8),  # k=3
    -0.3, log(1.4), log(0.5), log(1.8)   # detection_link_iv: pd, alpha, beta, gamma
  ), nms)
  list(env_dat = env_dat, occ = occ, ms = ms, ae = ae, mp = math_params)
}

# ---------------------------------------------------------------------------
# Test 1: loglik_math_nxn (negative=FALSE) matches loglik_bio_nxn directly
#         — 1x1 model, p=1 entry
# ---------------------------------------------------------------------------

test_that("loglik_math_nxn negative=FALSE matches loglik_bio_nxn: 1x1 p=1", {
  inp      <- make_math_1x1()
  bio      <- math_to_bio_nxn(inp$mp, inp$ms, inp$ae)
  expected <- loglik_bio_nxn(inp$env_dat, inp$occ, inp$ms, bio)

  result <- loglik_math_nxn(inp$mp, inp$env_dat, inp$occ,
                              inp$ms, inp$ae, negative = FALSE)

  expect_equal(result, expected, tolerance = 1e-12)
})

# ---------------------------------------------------------------------------
# Test 2: loglik_math_nxn (negative=TRUE) equals -loglik_bio_nxn
#         — 1x1 model, p=1 entry
# ---------------------------------------------------------------------------

test_that("loglik_math_nxn negative=TRUE equals -loglik_bio_nxn: 1x1 p=1", {
  inp      <- make_math_1x1()
  bio      <- math_to_bio_nxn(inp$mp, inp$ms, inp$ae)
  expected <- -loglik_bio_nxn(inp$env_dat, inp$occ, inp$ms, bio)

  result <- loglik_math_nxn(inp$mp, inp$env_dat, inp$occ, inp$ms, inp$ae)

  expect_equal(result, expected, tolerance = 1e-12)
})

# ---------------------------------------------------------------------------
# Test 3: loglik_math_nxn matches loglik_bio_nxn: 1x1 model, p=2 entry
# ---------------------------------------------------------------------------

test_that("loglik_math_nxn matches loglik_bio_nxn: 1x1 p=2", {
  inp      <- make_math_1x1_p2()
  bio      <- math_to_bio_nxn(inp$mp, inp$ms, inp$ae)
  expected <- loglik_bio_nxn(inp$env_dat, inp$occ, inp$ms, bio)

  result <- loglik_math_nxn(inp$mp, inp$env_dat, inp$occ,
                              inp$ms, inp$ae, negative = FALSE)

  expect_equal(result, expected, tolerance = 1e-12)
})

# ---------------------------------------------------------------------------
# Test 4: loglik_math_nxn matches loglik_bio_nxn: 2x2 model with zero entry
# ---------------------------------------------------------------------------

test_that("loglik_math_nxn matches loglik_bio_nxn: 2x2 with zero entry", {
  inp      <- make_math_2x2()
  bio      <- math_to_bio_nxn(inp$mp, inp$ms, inp$ae)
  expected <- loglik_bio_nxn(inp$env_dat, inp$occ, inp$ms, bio)

  result <- loglik_math_nxn(inp$mp, inp$env_dat, inp$occ,
                              inp$ms, inp$ae, negative = FALSE)

  expect_equal(result, expected, tolerance = 1e-12)
})

# ---------------------------------------------------------------------------
# Test 5: mask correctly fixes pd (a sigL/sigR/pd parameter) — result matches
# ---------------------------------------------------------------------------

test_that("mask fixes pd: result matches unmasked call", {
  inp     <- make_math_1x1()
  msk     <- inp$mp["pd"]
  free_mp <- inp$mp[names(inp$mp) != "pd"]

  result_masked  <- loglik_math_nxn(free_mp, inp$env_dat, inp$occ,
                                     inp$ms, inp$ae, mask = msk, negative = FALSE)
  result_full    <- loglik_math_nxn(inp$mp,  inp$env_dat, inp$occ,
                                     inp$ms, inp$ae, negative = FALSE)

  expect_equal(result_masked, result_full, tolerance = 1e-12)
})

# ---------------------------------------------------------------------------
# Test 6: mask fixes two arbitrary parameters (mu and c) — result matches
# ---------------------------------------------------------------------------

test_that("mask fixes mu and c: result matches unmasked call", {
  inp      <- make_math_1x1()
  mask_nms <- c("mu_1_1", "c")
  msk      <- inp$mp[mask_nms]
  free_mp  <- inp$mp[!names(inp$mp) %in% mask_nms]

  result_masked <- loglik_math_nxn(free_mp, inp$env_dat, inp$occ,
                                    inp$ms, inp$ae, mask = msk, negative = FALSE)
  result_full   <- loglik_math_nxn(inp$mp, inp$env_dat, inp$occ,
                                    inp$ms, inp$ae, negative = FALSE)

  expect_equal(result_masked, result_full, tolerance = 1e-12)
})

# ---------------------------------------------------------------------------
# Test 7: mask for 2x2 model — fix sigL_1_1, mmax_2, and pd — result matches
# ---------------------------------------------------------------------------

test_that("mask in 2x2 model (sigL + mmax + pd) matches unmasked call", {
  inp      <- make_math_2x2()
  mask_nms <- c("sigL_1_1", "mmax_2", "pd")
  msk      <- inp$mp[mask_nms]
  free_mp  <- inp$mp[!names(inp$mp) %in% mask_nms]

  result_masked <- loglik_math_nxn(free_mp, inp$env_dat, inp$occ,
                                    inp$ms, inp$ae, mask = msk, negative = FALSE)
  result_full   <- loglik_math_nxn(inp$mp, inp$env_dat, inp$occ,
                                    inp$ms, inp$ae, negative = FALSE)

  expect_equal(result_masked, result_full, tolerance = 1e-12)
})

# ---------------------------------------------------------------------------
# Test 8: mask = NULL is equivalent to no mask (full model_params)
# ---------------------------------------------------------------------------

test_that("mask = NULL is equivalent to no-mask default", {
  inp <- make_math_1x1()

  result_null    <- loglik_math_nxn(inp$mp, inp$env_dat, inp$occ,
                                     inp$ms, inp$ae, mask = NULL, negative = FALSE)
  result_default <- loglik_math_nxn(inp$mp, inp$env_dat, inp$occ,
                                     inp$ms, inp$ae, negative = FALSE)

  expect_equal(result_null, result_default, tolerance = 1e-12)
})

# ---------------------------------------------------------------------------
# Test 9: model_params in non-canonical order gives same result
# ---------------------------------------------------------------------------

test_that("model_params in non-canonical order gives same result", {
  inp      <- make_math_1x1()
  shuffled <- inp$mp[c(3L, 1L, 5L, 2L, 6L, 4L)]

  result_shuffled <- loglik_math_nxn(shuffled, inp$env_dat, inp$occ,
                                      inp$ms, inp$ae, negative = FALSE)
  result_canon    <- loglik_math_nxn(inp$mp, inp$env_dat, inp$occ,
                                      inp$ms, inp$ae, negative = FALSE)

  expect_equal(result_shuffled, result_canon, tolerance = 1e-12)
})

# ---------------------------------------------------------------------------
# Test 10: negative=TRUE gives negative of negative=FALSE result
# ---------------------------------------------------------------------------

test_that("negative=TRUE returns negative of negative=FALSE result", {
  inp <- make_math_1x1()

  res_pos <- loglik_math_nxn(inp$mp, inp$env_dat, inp$occ,
                               inp$ms, inp$ae, negative = FALSE)
  res_neg <- loglik_math_nxn(inp$mp, inp$env_dat, inp$occ,
                               inp$ms, inp$ae, negative = TRUE)

  expect_equal(res_neg, -res_pos, tolerance = 1e-12)
})

# ---------------------------------------------------------------------------
# Test 11: result is a single finite number
# ---------------------------------------------------------------------------

test_that("loglik_math_nxn returns a single finite number", {
  for (fn in list(make_math_1x1, make_math_1x1_p2, make_math_2x2)) {
    inp    <- fn()
    result <- loglik_math_nxn(inp$mp, inp$env_dat, inp$occ,
                               inp$ms, inp$ae, negative = FALSE)
    expect_true(is.numeric(result))
    expect_length(result, 1L)
    expect_true(is.finite(result))
  }
})

# ---------------------------------------------------------------------------
# Test 12: mask with Inf sigL (boundary model) does not error and returns
#          a finite log-likelihood
# ---------------------------------------------------------------------------

test_that("mask with Inf sigL (boundary) returns a finite result", {
  inp     <- make_math_1x1()
  msk     <- setNames(Inf, "sigL_1_1")
  free_mp <- inp$mp[names(inp$mp) != "sigL_1_1"]

  result <- loglik_math_nxn(free_mp, inp$env_dat, inp$occ,
                              inp$ms, inp$ae, mask = msk, negative = FALSE)

  expect_true(is.numeric(result))
  expect_length(result, 1L)
  expect_true(is.finite(result))
})

# ---------------------------------------------------------------------------
# Test 13: changing a masked parameter (mu) changes the result
# ---------------------------------------------------------------------------

test_that("changing a masked mu value changes the log-likelihood", {
  inp     <- make_math_1x1()
  free_mp <- inp$mp[names(inp$mp) != "mu_1_1"]

  msk1 <- setNames( 0.3, "mu_1_1")
  msk2 <- setNames(-1.0, "mu_1_1")

  res1 <- loglik_math_nxn(free_mp, inp$env_dat, inp$occ,
                            inp$ms, inp$ae, mask = msk1, negative = FALSE)
  res2 <- loglik_math_nxn(free_mp, inp$env_dat, inp$occ,
                            inp$ms, inp$ae, mask = msk2, negative = FALSE)

  expect_false(isTRUE(all.equal(res1, res2)))
})

# ---------------------------------------------------------------------------
# Input validation error tests
# ---------------------------------------------------------------------------

test_that("error when model_params is not numeric", {
  inp    <- make_math_1x1()
  bad_mp <- setNames(as.character(inp$mp), names(inp$mp))
  expect_error(
    loglik_math_nxn(bad_mp, inp$env_dat, inp$occ, inp$ms, inp$ae),
    "numeric vector"
  )
})

test_that("error when model_params has no names", {
  inp <- make_math_1x1()
  expect_error(
    loglik_math_nxn(unname(inp$mp), inp$env_dat, inp$occ, inp$ms, inp$ae),
    "must have names"
  )
})

test_that("error when model_params has duplicate names", {
  inp               <- make_math_1x1()
  bad_mp            <- inp$mp
  names(bad_mp)[2L] <- names(bad_mp)[1L]
  expect_error(
    loglik_math_nxn(bad_mp, inp$env_dat, inp$occ, inp$ms, inp$ae),
    "duplicate"
  )
})

test_that("error when model_params contains NA", {
  inp              <- make_math_1x1()
  bad_mp           <- inp$mp
  bad_mp["mu_1_1"] <- NA_real_
  expect_error(
    loglik_math_nxn(bad_mp, inp$env_dat, inp$occ, inp$ms, inp$ae),
    "finite"
  )
})

test_that("error when model_params contains Inf", {
  inp                <- make_math_1x1()
  bad_mp             <- inp$mp
  bad_mp["sigL_1_1"] <- Inf
  expect_error(
    loglik_math_nxn(bad_mp, inp$env_dat, inp$occ, inp$ms, inp$ae),
    "finite"
  )
})

test_that("error when model_params has a name not in create_vectormath_names_nxn", {
  inp    <- make_math_1x1()
  bad_mp <- c(inp$mp, setNames(0.0, "not_a_real_param"))
  expect_error(
    loglik_math_nxn(bad_mp, inp$env_dat, inp$occ, inp$ms, inp$ae),
    "not in create_vectormath_names_nxn"
  )
})

test_that("error when model_params is missing required names (no mask)", {
  inp    <- make_math_1x1()
  bad_mp <- inp$mp[names(inp$mp) != "pd"]
  expect_error(
    loglik_math_nxn(bad_mp, inp$env_dat, inp$occ, inp$ms, inp$ae),
    "absent from both"
  )
})

test_that("error when mask is not numeric", {
  inp <- make_math_1x1()
  expect_error(
    loglik_math_nxn(inp$mp, inp$env_dat, inp$occ, inp$ms, inp$ae,
                    mask = "mu_1_1"),
    "numeric vector"
  )
})

test_that("error when mask has no names (length > 0)", {
  inp <- make_math_1x1()
  expect_error(
    loglik_math_nxn(inp$mp[names(inp$mp) != "mu_1_1"],
                    inp$env_dat, inp$occ, inp$ms, inp$ae,
                    mask = 0.3),
    "must have names"
  )
})

test_that("error when mask has duplicate names", {
  inp <- make_math_1x1()
  msk <- setNames(c(0.3, 0.5), c("mu_1_1", "mu_1_1"))
  expect_error(
    loglik_math_nxn(inp$mp[names(inp$mp) != "mu_1_1"],
                    inp$env_dat, inp$occ, inp$ms, inp$ae, mask = msk),
    "duplicate"
  )
})

test_that("error when mask has a name not in create_vectormath_names_nxn", {
  inp <- make_math_1x1()
  msk <- setNames(0.5, "not_a_real_param")
  expect_error(
    loglik_math_nxn(inp$mp, inp$env_dat, inp$occ, inp$ms, inp$ae, mask = msk),
    "not in create_vectormath_names_nxn"
  )
})

test_that("error when names in model_params and mask overlap", {
  inp <- make_math_1x1()
  msk <- setNames(0.3, "mu_1_1")
  # inp$mp still contains mu_1_1 → overlap
  expect_error(
    loglik_math_nxn(inp$mp, inp$env_dat, inp$occ, inp$ms, inp$ae, mask = msk),
    "[Oo]verlap"
  )
})

test_that("error when parameters are absent from both model_params and mask", {
  inp     <- make_math_1x1()
  msk     <- inp$mp["mu_1_1"]
  # Remove both mu_1_1 AND pd from model_params
  free_mp <- inp$mp[!names(inp$mp) %in% c("mu_1_1", "pd")]
  expect_error(
    loglik_math_nxn(free_mp, inp$env_dat, inp$occ, inp$ms, inp$ae, mask = msk),
    "absent from both"
  )
})

test_that("error when negative is not a logical flag", {
  inp <- make_math_1x1()
  expect_error(
    loglik_math_nxn(inp$mp, inp$env_dat, inp$occ, inp$ms, inp$ae,
                    negative = 1L)
  )
})

test_that("error when model_structure is not a list", {
  inp <- make_math_1x1()
  expect_error(
    loglik_math_nxn(inp$mp, inp$env_dat, inp$occ,
                    unlist(inp$ms), inp$ae),
    "'model_structure' must be a list"
  )
})

test_that("error when model_structure has non-perfect-square n_sq", {
  inp    <- make_math_1x1()
  bad_ms <- c(inp$ms, list(0L))  # length 4 -> n_sq=2, not a perfect square
  expect_error(
    loglik_math_nxn(inp$mp, inp$env_dat, inp$occ, bad_ms, inp$ae),
    "perfect square"
  )
})

test_that("error when model_structure last element is not 0 or 1", {
  inp          <- make_math_1x1()
  bad_ms       <- inp$ms
  bad_ms[[3L]] <- 2L
  expect_error(
    loglik_math_nxn(inp$mp, inp$env_dat, inp$occ, bad_ms, inp$ae),
    "0 or 1"
  )
})

test_that("error when anchored_entry is out of bounds", {
  inp <- make_math_1x1()
  expect_error(
    loglik_math_nxn(inp$mp, inp$env_dat, inp$occ, inp$ms, c(2L, 1L)),
    "out of bounds"
  )
})

test_that("error when anchored_entry points to a zero matrix entry", {
  inp <- make_math_2x2()
  # k=4 [2,2] is a zero entry in the 2x2 model
  expect_error(
    loglik_math_nxn(inp$mp, inp$env_dat, inp$occ, inp$ms, c(2L, 2L)),
    "zero matrix entry"
  )
})

# ---------------------------------------------------------------------------
# Inf-in-mask tests
# ---------------------------------------------------------------------------

# --- Allowed-Inf: sigL, sigR, pd ---

test_that("mask with Inf sigR is allowed and returns a finite result", {
  inp     <- make_math_1x1()
  msk     <- setNames(Inf, "sigR_1_1")
  free_mp <- inp$mp[names(inp$mp) != "sigR_1_1"]
  result  <- loglik_math_nxn(free_mp, inp$env_dat, inp$occ,
                               inp$ms, inp$ae, mask = msk, negative = FALSE)
  expect_true(is.numeric(result))
  expect_length(result, 1L)
  expect_true(is.finite(result))
})

test_that("mask with Inf pd is allowed and returns a finite result", {
  inp     <- make_math_1x1()
  msk     <- setNames(Inf, "pd")
  free_mp <- inp$mp[names(inp$mp) != "pd"]
  result  <- loglik_math_nxn(free_mp, inp$env_dat, inp$occ,
                               inp$ms, inp$ae, mask = msk, negative = FALSE)
  expect_true(is.numeric(result))
  expect_length(result, 1L)
  expect_true(is.finite(result))
})

# --- Disallowed-Inf: mu, b, c, mmax, alpha, o_mat ---

test_that("error when mask sets mu to Inf", {
  inp     <- make_math_1x1()
  msk     <- setNames(Inf, "mu_1_1")
  free_mp <- inp$mp[names(inp$mp) != "mu_1_1"]
  expect_error(
    loglik_math_nxn(free_mp, inp$env_dat, inp$occ, inp$ms, inp$ae, mask = msk),
    "only allowed"
  )
})

test_that("error when mask sets b to Inf", {
  inp     <- make_math_1x1()
  msk     <- setNames(Inf, "b")
  free_mp <- inp$mp[names(inp$mp) != "b"]
  expect_error(
    loglik_math_nxn(free_mp, inp$env_dat, inp$occ, inp$ms, inp$ae, mask = msk),
    "only allowed"
  )
})

test_that("error when mask sets c to Inf", {
  inp     <- make_math_1x1()
  msk     <- setNames(Inf, "c")
  free_mp <- inp$mp[names(inp$mp) != "c"]
  expect_error(
    loglik_math_nxn(free_mp, inp$env_dat, inp$occ, inp$ms, inp$ae, mask = msk),
    "only allowed"
  )
})

test_that("error when mask sets mmax to Inf", {
  inp     <- make_math_2x2()
  msk     <- setNames(Inf, "mmax_2")
  free_mp <- inp$mp[names(inp$mp) != "mmax_2"]
  expect_error(
    loglik_math_nxn(free_mp, inp$env_dat, inp$occ, inp$ms, inp$ae, mask = msk),
    "only allowed"
  )
})

test_that("error when mask sets alpha to Inf", {
  inp     <- make_math_2x2()
  msk     <- setNames(Inf, "alpha")
  free_mp <- inp$mp[names(inp$mp) != "alpha"]
  expect_error(
    loglik_math_nxn(free_mp, inp$env_dat, inp$occ, inp$ms, inp$ae, mask = msk),
    "only allowed"
  )
})

test_that("error when mask sets o_mat to Inf", {
  inp     <- make_math_1x1_p2()
  msk     <- setNames(Inf, "o_mat_1_2_1")
  free_mp <- inp$mp[names(inp$mp) != "o_mat_1_2_1"]
  expect_error(
    loglik_math_nxn(free_mp, inp$env_dat, inp$occ, inp$ms, inp$ae, mask = msk),
    "only allowed"
  )
})

# --- mu and b in mask with finite values is allowed ---

test_that("mask with finite mu is allowed and matches unmasked call", {
  inp     <- make_math_1x1()
  msk     <- inp$mp["mu_1_1"]
  free_mp <- inp$mp[names(inp$mp) != "mu_1_1"]
  result_masked <- loglik_math_nxn(free_mp, inp$env_dat, inp$occ,
                                    inp$ms, inp$ae, mask = msk, negative = FALSE)
  result_full   <- loglik_math_nxn(inp$mp, inp$env_dat, inp$occ,
                                    inp$ms, inp$ae, negative = FALSE)
  expect_equal(result_masked, result_full, tolerance = 1e-12)
})

# --- At-most-one-Inf per (k, j) for sigL/sigR ---

test_that("error when both sigL_k_j and sigR_k_j are Inf in mask (p=1)", {
  inp     <- make_math_1x1()
  msk     <- setNames(c(Inf, Inf), c("sigL_1_1", "sigR_1_1"))
  free_mp <- inp$mp[!names(inp$mp) %in% c("sigL_1_1", "sigR_1_1")]
  expect_error(
    loglik_math_nxn(free_mp, inp$env_dat, inp$occ, inp$ms, inp$ae, mask = msk),
    "[Aa]t most one"
  )
})

test_that("error when both sigL_k_j and sigR_k_j are Inf in mask (p=2, j=1)", {
  inp     <- make_math_1x1_p2()
  msk     <- setNames(c(Inf, Inf), c("sigL_1_1", "sigR_1_1"))
  free_mp <- inp$mp[!names(inp$mp) %in% c("sigL_1_1", "sigR_1_1")]
  expect_error(
    loglik_math_nxn(free_mp, inp$env_dat, inp$occ, inp$ms, inp$ae, mask = msk),
    "[Aa]t most one"
  )
})

test_that("sigL[j=1]=Inf and sigR[j=2]=Inf in mask (different j) is allowed (p=2)", {
  inp     <- make_math_1x1_p2()
  msk     <- setNames(c(Inf, Inf), c("sigL_1_1", "sigR_1_2"))
  free_mp <- inp$mp[!names(inp$mp) %in% c("sigL_1_1", "sigR_1_2")]
  result  <- loglik_math_nxn(free_mp, inp$env_dat, inp$occ,
                               inp$ms, inp$ae, mask = msk, negative = FALSE)
  expect_true(is.numeric(result))
  expect_length(result, 1L)
  expect_true(is.finite(result))
})

test_that("both sigL and sigR in mask with finite values is allowed (p=1)", {
  inp     <- make_math_1x1()
  msk     <- inp$mp[c("sigL_1_1", "sigR_1_1")]
  free_mp <- inp$mp[!names(inp$mp) %in% c("sigL_1_1", "sigR_1_1")]
  result_masked <- loglik_math_nxn(free_mp, inp$env_dat, inp$occ,
                                    inp$ms, inp$ae, mask = msk, negative = FALSE)
  result_full   <- loglik_math_nxn(inp$mp, inp$env_dat, inp$occ,
                                    inp$ms, inp$ae, negative = FALSE)
  expect_equal(result_masked, result_full, tolerance = 1e-12)
})
