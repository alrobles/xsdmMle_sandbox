library(testthat)

test_that("like_neg_ltsgr_cpp covers p == 1 branch with real like_ltsg", {
  # Prepare inputs for p = 1
  env_dat <- array(runif(3 * 4 * 1), dim = c(3, 4, 1)) # n=1, ts_length=4, p=1
  mu <- 0.7
  sigl <- 1.1
  sigr <- 1.3
  o_mat <- matrix(1, nrow = 1, ncol = 1)

  # Call the actual function
  result <- like_neg_ltsgr_cpp(env_dat, mu, sigl, sigr, o_mat, num_threads = 1)

  # Assertions
  expect_type(result, "double")
  # matches n
  expect_equal(length(result), dim(env_dat)[1])
  # no NA or Inf
  expect_true(all(is.finite(result)))
  # Likelihood should be non-negative
  expect_true(all(result >= 0))
})
