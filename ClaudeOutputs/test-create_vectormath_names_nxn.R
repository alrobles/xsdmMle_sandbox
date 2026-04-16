library(testthat)
library(xsdmMle)   # provides checkmate

source("create_vectormath_names_nxn.R")

# ---------------------------------------------------------------------------
# Expected-length helper: replicates the length calculation from
# vectormath_to_bio_nxn so tests can check output length without sourcing it.
# ---------------------------------------------------------------------------
expected_nparams <- function(model_structure, anchored_entry) {
  ms_len     <- length(model_structure)
  n_sq       <- ms_len - 2L
  n          <- as.integer(round(sqrt(n_sq)))
  det_type   <- model_structure[[ms_len]]
  anchored_k <- (as.integer(anchored_entry[2L]) - 1L) * n + as.integer(anchored_entry[1L])
  len <- 0L
  for (k in seq_len(n_sq)) {
    p_k <- length(model_structure[[k]])
    if (p_k == 0L) next
    len <- len + 3L * p_k
    if (p_k >= 2L) len <- len + (p_k * (p_k - 1L)) %/% 2L
    if (k != anchored_k) len <- len + 1L
  }
  len + if (det_type == 0L) 3L else 4L
}

# ---------------------------------------------------------------------------
# Test 1: 1x1 model, p=1, detection_link, anchored at [1,1]
# Expected names: mu_1_1 | sigL_1_1 | sigR_1_1 | pd | b | c
# ---------------------------------------------------------------------------

test_that("1x1 p=1 detection_link: correct names in correct order", {
  ms  <- list(c(1L), 0L, 0L)
  ae  <- c(1L, 1L)
  out <- create_vectormath_names_nxn(ms, ae)

  expected <- c("mu_1_1", "sigL_1_1", "sigR_1_1", "pd", "b", "c")
  expect_identical(out, expected)
})

test_that("1x1 p=1: output length matches expected parameter count", {
  ms <- list(c(1L), 0L, 0L)
  ae <- c(1L, 1L)
  expect_length(create_vectormath_names_nxn(ms, ae), expected_nparams(ms, ae))
})

# ---------------------------------------------------------------------------
# Test 2: 1x1 model, p=2, detection_link, anchored at [1,1]
# Expected names: mu_1_1, mu_1_2 | sigL_1_1, sigL_1_2 | sigR_1_1, sigR_1_2 |
#                 o_mat_1_2_1 | pd | b | c
# ---------------------------------------------------------------------------

test_that("1x1 p=2 detection_link: correct names in correct order", {
  ms  <- list(c(1L, 2L), 0L, 0L)
  ae  <- c(1L, 1L)
  out <- create_vectormath_names_nxn(ms, ae)

  expected <- c("mu_1_1", "mu_1_2",
                "sigL_1_1", "sigL_1_2",
                "sigR_1_1", "sigR_1_2",
                "o_mat_1_2_1",
                "pd", "b", "c")
  expect_identical(out, expected)
})

test_that("1x1 p=2: output length matches expected parameter count", {
  ms <- list(c(1L, 2L), 0L, 0L)
  ae <- c(1L, 1L)
  expect_length(create_vectormath_names_nxn(ms, ae), expected_nparams(ms, ae))
})

# ---------------------------------------------------------------------------
# Test 3: 1x1 model, p=3, detection_link, anchored at [1,1]
# o_mat lower-tri for 3x3: column-major order → (2,1), (3,1), (3,2)
# Expected: mu x3 | sigL x3 | sigR x3 | o_mat_1_2_1, o_mat_1_3_1, o_mat_1_3_2 |
#           pd | b | c
# ---------------------------------------------------------------------------

test_that("1x1 p=3 detection_link: correct names including all o_mat lower-tri", {
  ms  <- list(c(1L, 2L, 3L), 0L, 0L)
  ae  <- c(1L, 1L)
  out <- create_vectormath_names_nxn(ms, ae)

  expected <- c("mu_1_1", "mu_1_2", "mu_1_3",
                "sigL_1_1", "sigL_1_2", "sigL_1_3",
                "sigR_1_1", "sigR_1_2", "sigR_1_3",
                "o_mat_1_2_1", "o_mat_1_3_1", "o_mat_1_3_2",
                "pd", "b", "c")
  expect_identical(out, expected)
})

test_that("1x1 p=3: output length matches expected parameter count", {
  ms <- list(c(1L, 2L, 3L), 0L, 0L)
  ae <- c(1L, 1L)
  expect_length(create_vectormath_names_nxn(ms, ae), expected_nparams(ms, ae))
})

# ---------------------------------------------------------------------------
# Test 4: 2x2 model with zero entry, detection_link_iv, anchored at [1,1]
# k=1 [1,1] p=1 ANCHORED; k=2 [2,1] p=1; k=3 [1,2] p=1; k=4 [2,2] ZERO
# Expected:
#   k=1: mu_1_1, sigL_1_1, sigR_1_1              (no mmax — anchored)
#   k=2: mu_2_1, sigL_2_1, sigR_2_1, mmax_2
#   k=3: mu_3_1, sigL_3_1, sigR_3_1, mmax_3
#   k=4: (nothing — zero entry)
#   det_iv: pd, alpha, beta, gamma
# ---------------------------------------------------------------------------

test_that("2x2 with zero entry detection_link_iv: correct names in order", {
  ms  <- list(c(1L), c(2L), c(1L), integer(0), 0L, 1L)
  ae  <- c(1L, 1L)
  out <- create_vectormath_names_nxn(ms, ae)

  expected <- c("mu_1_1", "sigL_1_1", "sigR_1_1",
                "mu_2_1", "sigL_2_1", "sigR_2_1", "mmax_2",
                "mu_3_1", "sigL_3_1", "sigR_3_1", "mmax_3",
                "pd", "alpha", "beta", "gamma")
  expect_identical(out, expected)
})

test_that("2x2 with zero entry: output length matches expected parameter count", {
  ms <- list(c(1L), c(2L), c(1L), integer(0), 0L, 1L)
  ae <- c(1L, 1L)
  expect_length(create_vectormath_names_nxn(ms, ae), expected_nparams(ms, ae))
})

# ---------------------------------------------------------------------------
# Test 5: anchored entry has no mmax, non-anchored has mmax
# ---------------------------------------------------------------------------

test_that("anchored entry has no mmax name; non-anchored entries do", {
  # 2x2 model, all non-zero p=1 entries, anchored at [2,2] (k=4)
  ms <- list(c(1L), c(1L), c(1L), c(1L), 0L, 0L)
  ae <- c(2L, 2L)   # k = (2-1)*2 + 2 = 4
  out <- create_vectormath_names_nxn(ms, ae)

  # mmax_1, mmax_2, mmax_3 must be present; mmax_4 must be absent
  expect_true("mmax_1" %in% out)
  expect_true("mmax_2" %in% out)
  expect_true("mmax_3" %in% out)
  expect_false("mmax_4" %in% out)
})

# ---------------------------------------------------------------------------
# Test 6: changing anchored_entry shifts which mmax is absent
# ---------------------------------------------------------------------------

test_that("shifting anchored_entry from [1,1] to [2,1] moves the absent mmax", {
  ms   <- list(c(1L), c(1L), c(1L), c(1L), 0L, 0L)
  ae11 <- c(1L, 1L)   # k=1 anchored
  ae21 <- c(2L, 1L)   # k=2 anchored

  out11 <- create_vectormath_names_nxn(ms, ae11)
  out21 <- create_vectormath_names_nxn(ms, ae21)

  expect_false("mmax_1" %in% out11)
  expect_true("mmax_2"  %in% out11)

  expect_true("mmax_1"  %in% out21)
  expect_false("mmax_2" %in% out21)
})

# ---------------------------------------------------------------------------
# Test 7: detection_link (det_type=0) gives pd/b/c; detection_link_iv gives
#         pd/alpha/beta/gamma
# ---------------------------------------------------------------------------

test_that("det_type=0 appends pd, b, c; det_type=1 appends pd, alpha, beta, gamma", {
  ms0 <- list(c(1L), 0L, 0L)
  ms1 <- list(c(1L), 0L, 1L)
  ae  <- c(1L, 1L)

  out0 <- create_vectormath_names_nxn(ms0, ae)
  out1 <- create_vectormath_names_nxn(ms1, ae)

  expect_true(all(c("pd", "b", "c") %in% out0))
  expect_false(any(c("alpha", "beta", "gamma") %in% out0))

  expect_true(all(c("pd", "alpha", "beta", "gamma") %in% out1))
  expect_false(any(c("b", "c") %in% out1))
})

# ---------------------------------------------------------------------------
# Test 8: all output names are unique (no duplicates)
# ---------------------------------------------------------------------------

test_that("all output names are unique: 1x1 p=1", {
  ms  <- list(c(1L), 0L, 0L)
  out <- create_vectormath_names_nxn(ms, c(1L, 1L))
  expect_equal(anyDuplicated(out), 0L)
})

test_that("all output names are unique: 2x2 mixed model", {
  ms  <- list(c(1L, 2L), c(3L), integer(0), c(1L, 2L, 3L), 5L, 1L)
  out <- create_vectormath_names_nxn(ms, c(1L, 1L))
  expect_equal(anyDuplicated(out), 0L)
})

# ---------------------------------------------------------------------------
# Test 9: output is a plain character vector
# ---------------------------------------------------------------------------

test_that("output is a character vector", {
  ms  <- list(c(1L), 0L, 0L)
  out <- create_vectormath_names_nxn(ms, c(1L, 1L))
  expect_true(is.character(out))
  expect_null(names(out))   # not itself named
})

# ---------------------------------------------------------------------------
# Test 10: o_mat names for p=2 entry — exactly one entry, named correctly
# ---------------------------------------------------------------------------

test_that("p=2 entry produces exactly one o_mat name o_mat_k_2_1", {
  ms  <- list(c(1L, 2L), 0L, 0L)
  ae  <- c(1L, 1L)
  out <- create_vectormath_names_nxn(ms, ae)
  o_names <- out[startsWith(out, "o_mat_")]
  expect_length(o_names, 1L)
  expect_equal(o_names, "o_mat_1_2_1")
})

# ---------------------------------------------------------------------------
# Test 11: o_mat names for p=3 entry — three entries in column-major order
# ---------------------------------------------------------------------------

test_that("p=3 entry produces three o_mat names in column-major order", {
  ms  <- list(c(1L, 2L, 3L), 0L, 0L)
  ae  <- c(1L, 1L)
  out <- create_vectormath_names_nxn(ms, ae)
  o_names <- out[startsWith(out, "o_mat_")]
  expect_length(o_names, 3L)
  # Column-major lower-tri: (2,1), (3,1), (3,2)
  expect_equal(o_names, c("o_mat_1_2_1", "o_mat_1_3_1", "o_mat_1_3_2"))
})

# ---------------------------------------------------------------------------
# Test 12: o_mat names for p=4 entry — six entries in column-major order
# ---------------------------------------------------------------------------

test_that("p=4 entry produces six o_mat names in column-major order", {
  ms  <- list(c(1L, 2L, 3L, 4L), 0L, 0L)
  ae  <- c(1L, 1L)
  out <- create_vectormath_names_nxn(ms, ae)
  o_names <- out[startsWith(out, "o_mat_")]
  expect_length(o_names, 6L)
  # Column-major lower-tri for 4x4: (2,1),(3,1),(4,1),(3,2),(4,2),(4,3)
  expect_equal(o_names, c("o_mat_1_2_1", "o_mat_1_3_1", "o_mat_1_4_1",
                           "o_mat_1_3_2", "o_mat_1_4_2", "o_mat_1_4_3"))
})

# ---------------------------------------------------------------------------
# Test 13: zero entries contribute no names
# ---------------------------------------------------------------------------

test_that("zero entries contribute no names to output", {
  # 2x2 model where k=2 is zero
  ms_zero    <- list(c(1L), integer(0), c(1L), c(1L), 0L, 0L)
  ms_nonzero <- list(c(1L), c(1L),      c(1L), c(1L), 0L, 0L)
  ae  <- c(1L, 1L)

  out_zero    <- create_vectormath_names_nxn(ms_zero, ae)
  out_nonzero <- create_vectormath_names_nxn(ms_nonzero, ae)

  # Zero model has no names for k=2
  expect_false(any(grepl("_2_", out_zero)))
  # Non-zero model does
  expect_true(any(grepl("_2_", out_nonzero)))
  # Zero model is shorter by 4 (mu, sigL, sigR, mmax for a p=1 entry)
  expect_equal(length(out_nonzero) - length(out_zero), 4L)
})

# ---------------------------------------------------------------------------
# Test 14: names within each entry appear in the required block order
#          mu < sigL < sigR < o_mat < mmax (within a single entry k)
# ---------------------------------------------------------------------------

test_that("within-entry block order is mu, sigL, sigR, o_mat, mmax", {
  # 2x2 model: k=1 [1,1] p=2 anchored, k=2 [2,1] p=1, k=3 [1,2] and k=4 [2,2] zero
  ms  <- list(c(1L, 2L), c(3L), integer(0), integer(0), 0L, 1L)
  ae  <- c(1L, 1L)
  out <- create_vectormath_names_nxn(ms, ae)

  # k=1 positions (anchored, p=2, no mmax)
  pos_mu1   <- which(out == "mu_1_1")
  pos_mu2   <- which(out == "mu_1_2")
  pos_sigL1 <- which(out == "sigL_1_1")
  pos_sigR1 <- which(out == "sigR_1_1")
  pos_omat  <- which(out == "o_mat_1_2_1")

  expect_true(pos_mu1   < pos_sigL1)
  expect_true(pos_mu2   < pos_sigL1)
  expect_true(pos_sigL1 < pos_sigR1)
  expect_true(pos_sigR1 < pos_omat)

  # k=2 (not anchored, p=1): sigR_2_1 < mmax_2
  pos_sigR2 <- which(out == "sigR_2_1")
  pos_mmax2 <- which(out == "mmax_2")
  expect_true(pos_sigR2 < pos_mmax2)
})

# ---------------------------------------------------------------------------
# Test 15: names across entries appear in column-major order (k=1 before k=2, etc.)
# ---------------------------------------------------------------------------

test_that("names for earlier (smaller k) entries precede later entries", {
  ms  <- list(c(1L), c(1L), c(1L), c(1L), 0L, 0L)
  ae  <- c(1L, 1L)
  out <- create_vectormath_names_nxn(ms, ae)

  first_k1 <- which(startsWith(out, "mu_1_"))[1L]
  first_k2 <- which(startsWith(out, "mu_2_"))[1L]
  first_k3 <- which(startsWith(out, "mu_3_"))[1L]
  first_k4 <- which(startsWith(out, "mu_4_"))[1L]

  expect_true(first_k1 < first_k2)
  expect_true(first_k2 < first_k3)
  expect_true(first_k3 < first_k4)
})

# ---------------------------------------------------------------------------
# Test 16: detection-link names appear after all matrix-entry names
# ---------------------------------------------------------------------------

test_that("detection-link names come after all matrix-entry names", {
  # 2x2 model: k=1 and k=2 non-zero, k=3 and k=4 zero
  ms  <- list(c(1L), c(1L), integer(0), integer(0), 0L, 0L)
  ae  <- c(1L, 1L)
  out <- create_vectormath_names_nxn(ms, ae)

  det_pos <- which(out %in% c("pd", "b", "c"))
  mat_pos <- which(!out %in% c("pd", "b", "c"))

  expect_true(all(det_pos > max(mat_pos)))
})

# ---------------------------------------------------------------------------
# Input validation error tests
# ---------------------------------------------------------------------------

test_that("error when model_structure is not a list", {
  expect_error(
    create_vectormath_names_nxn(c(1L, 0L, 0L), c(1L, 1L)),
    "'model_structure' must be a list"
  )
})

test_that("error when model_structure length is too short", {
  expect_error(
    create_vectormath_names_nxn(list(0L, 0L), c(1L, 1L)),
    "minimum 3"
  )
})

test_that("error when model_structure length gives non-perfect-square n_sq", {
  bad_ms <- list(c(1L), c(1L), 0L, 0L)   # length 4 -> n_sq=2, not a perfect square
  expect_error(
    create_vectormath_names_nxn(bad_ms, c(1L, 1L)),
    "perfect square"
  )
})

test_that("error when model_structure max_lag element is not a non-negative integer", {
  bad_ms <- list(c(1L), -1L, 0L)
  expect_error(
    create_vectormath_names_nxn(bad_ms, c(1L, 1L)),
    "max_lag"
  )
})

test_that("error when model_structure last element is not 0 or 1", {
  bad_ms <- list(c(1L), 0L, 2L)
  expect_error(
    create_vectormath_names_nxn(bad_ms, c(1L, 1L)),
    "0 or 1"
  )
})

test_that("error when anchored_entry is not length 2", {
  ms <- list(c(1L), 0L, 0L)
  expect_error(
    create_vectormath_names_nxn(ms, c(1L, 1L, 1L)),
    "length-2 integer vector"
  )
})

test_that("error when anchored_entry row is out of bounds", {
  ms <- list(c(1L), 0L, 0L)
  expect_error(
    create_vectormath_names_nxn(ms, c(2L, 1L)),
    "out of bounds"
  )
})

test_that("error when anchored_entry col is out of bounds", {
  ms <- list(c(1L), 0L, 0L)
  expect_error(
    create_vectormath_names_nxn(ms, c(1L, 2L)),
    "out of bounds"
  )
})

test_that("error when anchored_entry points to a zero matrix entry", {
  # 2x2 model where k=2 [2,1] is empty
  ms <- list(c(1L), integer(0), c(1L), c(1L), 0L, 0L)
  expect_error(
    create_vectormath_names_nxn(ms, c(2L, 1L)),
    "zero matrix entry"
  )
})
