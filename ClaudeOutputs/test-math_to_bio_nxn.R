library(testthat)
library(xsdmMle)   # provides expit, checkmate

source("create_vectormath_names_nxn.R")
source("math_to_bio_nxn.R")

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

logit <- function(p) log(p / (1 - p))

# 1x1 model, p=1, detection_link, anchored at [1,1].
# Canonical names: mu_1_1 | sigL_1_1 | sigR_1_1 | pd | b | c
make_1x1 <- function() {
  ms  <- list(c(1L), 0L, 0L)
  ae  <- c(1L, 1L)
  nms <- create_vectormath_names_nxn(ms, ae)
  mp  <- setNames(c(0.5, log(1.2), log(0.8), logit(0.7), log(2.5), -0.3), nms)
  list(mp = mp, ms = ms, ae = ae)
}

# 1x1 model, p=2, detection_link, anchored at [1,1].
# Canonical names: mu_1_1, mu_1_2 | sigL_1_1, sigL_1_2 | sigR_1_1, sigR_1_2 |
#                  o_mat_1_2_1 | pd | b | c
make_1x1_p2 <- function() {
  ms  <- list(c(1L, 2L), 0L, 0L)
  ae  <- c(1L, 1L)
  nms <- create_vectormath_names_nxn(ms, ae)
  a   <- 0.3   # o_tri entry; expm gives rotation by angle a
  mp  <- setNames(
    c(0.1, -0.2, log(1.0), log(1.5), log(0.9), log(2.0), a,
      logit(0.8), log(1.8), 0.05),
    nms
  )
  list(mp = mp, ms = ms, ae = ae, angle = a)
}

# 2x2 model with one zero entry, detection_link_iv, anchored at [1,1].
# k=1 [1,1] p=1 ANCHORED; k=2 [2,1] p=1; k=3 [1,2] p=1; k=4 [2,2] ZERO
make_2x2 <- function() {
  ms  <- list(c(1L), c(2L), c(1L), integer(0), 0L, 1L)
  ae  <- c(1L, 1L)
  nms <- create_vectormath_names_nxn(ms, ae)
  mp  <- setNames(
    c(
      0.2, log(1.5), log(1.0),                             # k=1 anchored
      -0.1, log(1.2), log(1.3), log(0.7),                  # k=2
      0.1,  log(0.9), log(1.1), log(0.8),                  # k=3
      logit(0.6), log(1.5), log(0.4), log(2.0)             # detection_link_iv
    ),
    nms
  )
  list(mp = mp, ms = ms, ae = ae)
}

# ---------------------------------------------------------------------------
# Test 1: output length is n^2 + 1
# ---------------------------------------------------------------------------

test_that("output has length n^2 + 1 for 1x1 model", {
  inp <- make_1x1()
  expect_length(math_to_bio_nxn(inp$mp, inp$ms, inp$ae), 2L)
})

test_that("output has length n^2 + 1 for 2x2 model", {
  inp <- make_2x2()
  expect_length(math_to_bio_nxn(inp$mp, inp$ms, inp$ae), 5L)
})

# ---------------------------------------------------------------------------
# Test 2: mu is passed through unchanged (identity transformation)
# ---------------------------------------------------------------------------

test_that("mu is unchanged: 1x1 p=1", {
  inp <- make_1x1()
  out <- math_to_bio_nxn(inp$mp, inp$ms, inp$ae)
  expect_equal(out[[1]]$mu, inp$mp[["mu_1_1"]])
})

test_that("mu is unchanged: 1x1 p=2", {
  inp <- make_1x1_p2()
  out <- math_to_bio_nxn(inp$mp, inp$ms, inp$ae)
  expect_equal(out[[1]]$mu, c(inp$mp[["mu_1_1"]], inp$mp[["mu_1_2"]]))
})

# ---------------------------------------------------------------------------
# Test 3: sigL and sigR are exponentiated
# ---------------------------------------------------------------------------

test_that("sigL is exponentiated: 1x1 p=1", {
  inp <- make_1x1()
  out <- math_to_bio_nxn(inp$mp, inp$ms, inp$ae)
  expect_equal(out[[1]]$sigL, exp(inp$mp[["sigL_1_1"]]), tolerance = 1e-12)
})

test_that("sigR is exponentiated: 1x1 p=1", {
  inp <- make_1x1()
  out <- math_to_bio_nxn(inp$mp, inp$ms, inp$ae)
  expect_equal(out[[1]]$sigR, exp(inp$mp[["sigR_1_1"]]), tolerance = 1e-12)
})

test_that("sigL and sigR are exponentiated: 1x1 p=2", {
  inp <- make_1x1_p2()
  out <- math_to_bio_nxn(inp$mp, inp$ms, inp$ae)
  expect_equal(out[[1]]$sigL,
               exp(c(inp$mp[["sigL_1_1"]], inp$mp[["sigL_1_2"]])),
               tolerance = 1e-12)
  expect_equal(out[[1]]$sigR,
               exp(c(inp$mp[["sigR_1_1"]], inp$mp[["sigR_1_2"]])),
               tolerance = 1e-12)
})

# ---------------------------------------------------------------------------
# Test 4: anchored entry has mmax = 1 (bio scale); non-anchored entries have
#         mmax = exp(math scale)
# ---------------------------------------------------------------------------

test_that("anchored entry has mmax = 1 on bio scale", {
  inp <- make_1x1()
  out <- math_to_bio_nxn(inp$mp, inp$ms, inp$ae)
  expect_equal(out[[1]]$mmax, 1.0, tolerance = 1e-12)
})

test_that("non-anchored entries have mmax = exp(math scale)", {
  inp <- make_2x2()
  out <- math_to_bio_nxn(inp$mp, inp$ms, inp$ae)
  expect_equal(out[[2]]$mmax, exp(inp$mp[["mmax_2"]]), tolerance = 1e-12)
  expect_equal(out[[3]]$mmax, exp(inp$mp[["mmax_3"]]), tolerance = 1e-12)
})

test_that("shifting anchored_entry moves which mmax is fixed at 1", {
  # 2x2 all-non-zero p=1 model; swap anchor from [1,1] to [2,2] (k=4)
  ms <- list(c(1L), c(1L), c(1L), c(1L), 0L, 0L)
  ae_11 <- c(1L, 1L)
  ae_22 <- c(2L, 2L)

  nms_11 <- create_vectormath_names_nxn(ms, ae_11)
  nms_22 <- create_vectormath_names_nxn(ms, ae_22)

  # Both vectors encode the same underlying math values; just supply them named.
  vals_11 <- c(0.1, log(1.1), log(0.9),          # k=1 anchored (no mmax)
               0.2, log(1.2), log(0.8), log(0.5), # k=2
               0.3, log(0.9), log(1.1), log(0.6), # k=3
               0.4, log(1.3), log(0.7), log(0.8), # k=4
               logit(0.7), log(2), 0.0)
  mp_11 <- setNames(vals_11, nms_11)

  vals_22 <- c(0.1, log(1.1), log(0.9), log(0.5), # k=1 (now has mmax)
               0.2, log(1.2), log(0.8), log(0.5),
               0.3, log(0.9), log(1.1), log(0.6),
               0.4, log(1.3), log(0.7),             # k=4 anchored (no mmax)
               logit(0.7), log(2), 0.0)
  mp_22 <- setNames(vals_22, nms_22)

  out_11 <- math_to_bio_nxn(mp_11, ms, ae_11)
  out_22 <- math_to_bio_nxn(mp_22, ms, ae_22)

  expect_equal(out_11[[1]]$mmax, 1.0, tolerance = 1e-12)   # k=1 anchored
  expect_false(isTRUE(all.equal(out_11[[4]]$mmax, 1.0)))

  expect_equal(out_22[[4]]$mmax, 1.0, tolerance = 1e-12)   # k=4 anchored
  expect_false(isTRUE(all.equal(out_22[[1]]$mmax, 1.0)))
})

# ---------------------------------------------------------------------------
# Test 5: o_mat is absent for p=1 entries; present and orthogonal for p >= 2
# ---------------------------------------------------------------------------

test_that("o_mat is absent from output for p=1 entry", {
  inp <- make_1x1()
  out <- math_to_bio_nxn(inp$mp, inp$ms, inp$ae)
  expect_false("o_mat" %in% names(out[[1]]))
})

test_that("o_mat is present in output for p=2 entry", {
  inp <- make_1x1_p2()
  out <- math_to_bio_nxn(inp$mp, inp$ms, inp$ae)
  expect_true("o_mat" %in% names(out[[1]]))
})

test_that("o_mat is orthogonal (O^T O = I) for p=2 entry", {
  inp <- make_1x1_p2()
  out <- math_to_bio_nxn(inp$mp, inp$ms, inp$ae)
  O   <- out[[1]]$o_mat
  expect_equal(t(O) %*% O, diag(2), tolerance = 1e-10)
})

test_that("o_mat matches expm of skew-symmetric matrix for p=2 entry", {
  inp <- make_1x1_p2()
  out <- math_to_bio_nxn(inp$mp, inp$ms, inp$ae)
  a   <- inp$angle
  # S = [0, -a; a, 0]; expm(S) is a rotation by a
  expected <- matrix(c(cos(a), sin(a), -sin(a), cos(a)), 2, 2)
  expect_equal(out[[1]]$o_mat, expected, tolerance = 1e-10)
})

# ---------------------------------------------------------------------------
# Test 6: detection-link parameters are correctly transformed
# ---------------------------------------------------------------------------

test_that("detection_link: pd via expit, b via exp, c unchanged", {
  inp <- make_1x1()
  out <- math_to_bio_nxn(inp$mp, inp$ms, inp$ae)
  det <- out[[2]]
  expect_equal(det$pd, expit(inp$mp[["pd"]]),  tolerance = 1e-12)
  expect_equal(det$b,  exp(inp$mp[["b"]]),     tolerance = 1e-12)
  expect_equal(det$c,  inp$mp[["c"]])
})

test_that("detection_link_iv: pd via expit, alpha/beta/gamma via exp", {
  inp <- make_2x2()
  out <- math_to_bio_nxn(inp$mp, inp$ms, inp$ae)
  det <- out[[5]]
  expect_equal(det$pd,    expit(inp$mp[["pd"]]),    tolerance = 1e-12)
  expect_equal(det$alpha, exp(inp$mp[["alpha"]]),   tolerance = 1e-12)
  expect_equal(det$beta,  exp(inp$mp[["beta"]]),    tolerance = 1e-12)
  expect_equal(det$gamma, exp(inp$mp[["gamma"]]),   tolerance = 1e-12)
})

# ---------------------------------------------------------------------------
# Test 7: zero entries become empty lists
# ---------------------------------------------------------------------------

test_that("zero matrix entry becomes an empty list in output", {
  inp <- make_2x2()
  out <- math_to_bio_nxn(inp$mp, inp$ms, inp$ae)
  expect_equal(length(out[[4]]), 0L)   # k=4 [2,2] is the zero entry
})

# ---------------------------------------------------------------------------
# Test 8: bio-scale values have correct sign/range
# ---------------------------------------------------------------------------

test_that("bio-scale sigL and sigR are strictly positive", {
  inp <- make_1x1()
  out <- math_to_bio_nxn(inp$mp, inp$ms, inp$ae)
  expect_gt(out[[1]]$sigL, 0)
  expect_gt(out[[1]]$sigR, 0)
})

test_that("bio-scale mmax is strictly positive for non-anchored entries", {
  inp <- make_2x2()
  out <- math_to_bio_nxn(inp$mp, inp$ms, inp$ae)
  expect_gt(out[[2]]$mmax, 0)
  expect_gt(out[[3]]$mmax, 0)
})

test_that("bio-scale pd is in (0, 1)", {
  inp <- make_1x1()
  out <- math_to_bio_nxn(inp$mp, inp$ms, inp$ae)
  pd  <- out[[2]]$pd
  expect_gt(pd, 0)
  expect_lt(pd, 1)
})

# ---------------------------------------------------------------------------
# Test 9: supplying model_params in non-canonical order gives the same result
# ---------------------------------------------------------------------------

test_that("non-canonical param order gives the same result as canonical order", {
  inp        <- make_1x1_p2()
  out_canon  <- math_to_bio_nxn(inp$mp, inp$ms, inp$ae)

  # Shuffle the names
  set.seed(7)
  mp_shuffled <- inp$mp[sample(length(inp$mp))]
  out_shuffle <- math_to_bio_nxn(mp_shuffled, inp$ms, inp$ae)

  expect_equal(out_canon, out_shuffle, tolerance = 1e-12)
})

test_that("non-canonical param order gives same result: 2x2 model", {
  inp        <- make_2x2()
  out_canon  <- math_to_bio_nxn(inp$mp, inp$ms, inp$ae)

  set.seed(99)
  mp_shuffled <- inp$mp[sample(length(inp$mp))]
  out_shuffle <- math_to_bio_nxn(mp_shuffled, inp$ms, inp$ae)

  expect_equal(out_canon, out_shuffle, tolerance = 1e-12)
})

# ---------------------------------------------------------------------------
# Test 10: output list structure matches loglik_bio_nxn expectations
#   — first n^2 elements are either empty lists or named lists with the
#     required fields; last element is the detection-link list
# ---------------------------------------------------------------------------

test_that("non-zero entries have required fields: 1x1 p=1", {
  inp <- make_1x1()
  out <- math_to_bio_nxn(inp$mp, inp$ms, inp$ae)
  expect_named(out[[1]], c("mu", "sigL", "sigR", "mmax"), ignore.order = TRUE)
})

test_that("non-zero p=2 entry has required fields including o_mat", {
  inp <- make_1x1_p2()
  out <- math_to_bio_nxn(inp$mp, inp$ms, inp$ae)
  expect_named(out[[1]], c("mu", "sigL", "sigR", "o_mat", "mmax"),
               ignore.order = TRUE)
})

test_that("detection_link output has names pd, b, c", {
  inp <- make_1x1()
  out <- math_to_bio_nxn(inp$mp, inp$ms, inp$ae)
  expect_named(out[[2]], c("pd", "b", "c"), ignore.order = TRUE)
})

test_that("detection_link_iv output has names pd, alpha, beta, gamma", {
  inp <- make_2x2()
  out <- math_to_bio_nxn(inp$mp, inp$ms, inp$ae)
  expect_named(out[[5]], c("pd", "alpha", "beta", "gamma"), ignore.order = TRUE)
})

# ---------------------------------------------------------------------------
# Input validation error tests
# ---------------------------------------------------------------------------

test_that("error when model_params is not numeric", {
  inp <- make_1x1()
  bad_mp <- as.character(inp$mp)
  names(bad_mp) <- names(inp$mp)
  expect_error(math_to_bio_nxn(bad_mp, inp$ms, inp$ae), "numeric vector")
})

test_that("error when model_params has no names", {
  inp <- make_1x1()
  expect_error(
    math_to_bio_nxn(unname(inp$mp), inp$ms, inp$ae),
    "must have names"
  )
})

test_that("error when model_params has duplicate names", {
  inp        <- make_1x1()
  bad_mp     <- inp$mp
  names(bad_mp)[2L] <- names(bad_mp)[1L]   # duplicate first name
  expect_error(
    math_to_bio_nxn(bad_mp, inp$ms, inp$ae),
    "duplicate"
  )
})

test_that("error when model_params has wrong length (too short)", {
  inp    <- make_1x1()
  bad_mp <- inp$mp[-1L]   # drop one element
  expect_error(
    math_to_bio_nxn(bad_mp, inp$ms, inp$ae),
    "parameters are required"
  )
})

test_that("error when model_params has a missing name (right length, wrong name)", {
  inp        <- make_1x1()
  bad_mp     <- inp$mp
  names(bad_mp)[1L] <- "wrong_name_for_first"   # replace mu_1_1 with nonsense
  expect_error(
    math_to_bio_nxn(bad_mp, inp$ms, inp$ae),
    "Missing"
  )
})

test_that("error when model_params has an unexpected name", {
  inp        <- make_1x1()
  bad_mp     <- inp$mp
  names(bad_mp)[1L] <- "wrong_name"
  expect_error(
    math_to_bio_nxn(bad_mp, inp$ms, inp$ae),
    "Unexpected"
  )
})

test_that("error when model_params has wrong length (too many, all wrong names)", {
  inp    <- make_1x1()
  bad_mp <- c(inp$mp, extra = 0.0)   # extra element with wrong name
  expect_error(math_to_bio_nxn(bad_mp, inp$ms, inp$ae))
})

test_that("error when model_structure is not a list", {
  inp <- make_1x1()
  expect_error(
    math_to_bio_nxn(inp$mp, unlist(inp$ms), inp$ae),
    "'model_structure' must be a list"
  )
})

test_that("error when model_structure has non-perfect-square n_sq", {
  inp    <- make_1x1()
  bad_ms <- c(inp$ms, list(0L))   # length 4 -> n_sq=2, not a perfect square
  expect_error(math_to_bio_nxn(inp$mp, bad_ms, inp$ae), "perfect square")
})

test_that("error when model_structure last element is not 0 or 1", {
  inp          <- make_1x1()
  bad_ms       <- inp$ms
  bad_ms[[3L]] <- 2L
  expect_error(math_to_bio_nxn(inp$mp, bad_ms, inp$ae), "0 or 1")
})

test_that("error when anchored_entry is out of bounds", {
  inp <- make_1x1()
  expect_error(
    math_to_bio_nxn(inp$mp, inp$ms, c(2L, 1L)),
    "out of bounds"
  )
})

test_that("error when anchored_entry points to a zero matrix entry", {
  inp <- make_2x2()
  # k=4 [2,2] is a zero entry
  expect_error(
    math_to_bio_nxn(inp$mp, inp$ms, c(2L, 2L)),
    "zero matrix entry"
  )
})
