# Test to ensure the C++ implementation (like_neg_ltsgr_cpp) and 
# the  internal R implementation (xsdmMle:::like_neg_ltsgr_r) returnd
# identical results when fed parameters from `param_table_example`,
# using an orthogonal matrix built via `build_orthogonal_matrix`.

library(testthat)

test_that("R and C++ likelihood workers are numerically identical on param_table_example", {
  # Load packaged parameter table
  data("param_table_example", package = "xsdmMle")
  expect_true(exists("param_table_example"))
  
  set.seed(123)
  
  # Dimensions for the synthetic, deterministic environmental data
  n_locations <- 3
  ts_length   <- 4
  p           <- 2
  
  # Choose several rows from the parameter table (only those that exist)
  rows_to_test <- c(1, 2, 3, 10, 20, 30, 40, 50)
  rows_to_test <- rows_to_test[rows_to_test <= nrow(param_table_example)]
  
  for (rr in rows_to_test) {
    row <- param_table_example[rr, ]
    
    # Parameters from the table
    mu      <- c(row$mu1,      row$mu2)
    sigltil <- c(row$sigltil1, row$sigltil2)
    sigrtil <- c(row$sigrtil1, row$sigrtil2)
    
    # Build 2x2 orthogonal matrix from the single entry (skew-symmetric exp)
    # Use the package's function directly
    o_mat <- xsdmMle::build_orthogonal_matrix(entries = row$o_par1)
    
    
    # Compute outputs
    r_out   <- xsdmMle:::like_neg_ltsgr_r(envdat_new_ex, mu, sigltil, sigrtil, o_mat)
    cpp_out <- like_neg_ltsgr_cpp(envdat_new_ex,      mu, sigltil, sigrtil, o_mat)
    
    # Output should be a numeric vector of length equal to number of locations
    expect_type(r_out,   "double")
    expect_type(cpp_out, "double")
    expect_equal(length(r_out),   dim(envdat_new_ex)[1])
    expect_equal(length(cpp_out), dim(envdat_new_ex)[1])
    
    # Parity check with tight tolerance
    expect_equal(cpp_out, r_out, tolerance = 1e-14,
                 info = paste("Mismatch at param_table_example row", rr))
    
  }
})
