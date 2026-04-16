library(testthat)
test_that("numparms returns correct counts", {
  expect_equal(numparms(1), 5)
  expect_equal(numparms(2), 9)
  expect_equal(numparms(3), 14)
  expect_equal(numparms(4), 20)
})
