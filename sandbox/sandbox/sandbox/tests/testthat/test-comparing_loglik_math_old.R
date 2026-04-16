library(testthat)

# Helper: skip paired checks if loglik_math_old is no longer available/exported
has_loglik_math_old <- function() {
  # If loglik_math_old is in the search path (exported) or in the package namespace:
  exists("loglik_math_old", mode = "function", inherits = TRUE)
}

test_that("loglik_math equals loglik_math_old with full param_vector; and equals when mask supplies removed entries", {
  # Skip gracefully if old function isn't available (e.g., after removal)
  skip_if(!has_loglik_math_old(), "loglik_math_old is not available (removed or not exported).")
  
  # --- Fixtures from your examples ---
  # Assumes these objects are available in your package namespace or test environment:
  # envdat_new_ex: 3D array (locations x time x P)
  # occExample: logical or 0/1 vector of length M
  # param_table_example: data frame or tibble with parameter rows in canonical names
  env_dat <- envdat_new_ex
  occ     <- occExample
  
  # Take one row and unlist to a named numeric vector in canonical order
  param_vector <- param_table_example[5, ]
  param_vector <- unlist(param_vector, use.names = TRUE)
  
  # --- Baseline: old vs new must match with the same full param_vector ---
  ll_1 <- loglik_math_old(param_vector, env_dat, occ)
  ll_2 <- loglik_math(param_vector, env_dat, occ)
  expect_equal(ll_1, ll_2, tolerance = 1e-12)
  
  # --- Mask test: remove mu2 and sigltil1 from param_vector; provide via mask_vector ---
  # store values (keep them with their names for clarity)
  mu2       <- param_vector[["mu2"]]
  sigltil1  <- param_vector[["sigltil1"]]
  
  # build a param_vector without mu2 and sigltil1 (disjoint from mask_vector)
  diff_names   <- setdiff(names(param_vector), c("mu2", "sigltil1"))
  param_vector2 <- param_vector[diff_names]
  
  # mask_vector must be named (to match canonical names) and disjoint from param_vector2
  mask_parameters_a <- c(mu2 = mu2, sigltil1 = sigltil1)
  
  # New function with mask should equal old function with full vector
  ll_2_mask <- loglik_math(param_vector2, env_dat, occ, mask_vector = mask_parameters_a)
  expect_equal(ll_1, ll_2_mask, tolerance = 1e-12)
  
  # Sanity: ensure disjointness actually holds in the test
  expect_length(intersect(names(param_vector2), names(mask_parameters_a)), 0)
})

