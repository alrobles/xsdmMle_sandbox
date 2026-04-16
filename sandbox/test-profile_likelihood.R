
# Small helpers for constructing minimal inputs
make_env <- function(n = 3L, TT = 2L, p = 1L) {
  # simple zero array, shape: locations x time x variables
  array(0, dim = c(n, TT, p))
}
make_occ <- function(n) rep(TRUE, n)

test_that("profile_likelihood: input validation errors are thrown early", {
  env <- make_env(n = 3, TT = 2, p = 1)
  occ <- make_occ(3)
  par <- c(mu1 = 1, mu2 = 2)
  
  # 1) mask contains profile_parameter
  expect_error(
    profile_likelihood(
      profile_parameter  = "mu1",
      increment_left     = 0.1,
      increment_right    = 0.1,
      optim_param_vector = par,
      env_dat            = env,
      occ                = occ,
      mask               = c(mu1 = 1)
    ),
    "`mask` must not contain"
  )
  
  # 2) non-positive increments
  expect_error(
    profile_likelihood(
      profile_parameter  = "mu1",
      increment_left     = 0,      # invalid (must be > 0)
      increment_right    = 0.1,
      optim_param_vector = par,
      env_dat            = env,
      occ                = occ
    )
  )
  expect_error(
    profile_likelihood(
      profile_parameter  = "mu1",
      increment_left     = 0.1,
      increment_right    = -1,     # invalid (must be > 0)
      optim_param_vector = par,
      env_dat            = env,
      occ                = occ
    )
  )
  
  # 3) alpha out of (0,1)
  expect_error(
    profile_likelihood(
      profile_parameter  = "mu1",
      increment_left     = 0.1,
      increment_right    = 0.1,
      alpha              = 1,      # invalid (must be < 1)
      optim_param_vector = par,
      env_dat            = env,
      occ                = occ
    )
  )
  expect_error(
    profile_likelihood(
      profile_parameter  = "mu1",
      increment_left     = 0.1,
      increment_right    = 0.1,
      alpha              = 0,      # invalid (must be > 0)
      optim_param_vector = par,
      env_dat            = env,
      occ                = occ
    )
  )
  
  # 4) occ length mismatch with locations
  occ_bad <- make_occ(2)
  expect_error(
    profile_likelihood(
      profile_parameter  = "mu1",
      increment_left     = 0.1,
      increment_right    = 0.1,
      optim_param_vector = par,
      env_dat            = env,
      occ                = occ_bad
    ),
    "occ"
  )
  
  # 5) no free parameters left after mask + profiled param
  # Here profiled = mu1, mask fixes mu2, so nothing left to optimize.
  expect_error(
    profile_likelihood(
      profile_parameter  = "mu1",
      increment_left     = 0.1,
      increment_right    = 0.1,
      optim_param_vector = par,
      env_dat            = env,
      occ                = occ,
      mask               = c(mu2 = 2)
    ),
    "No free parameters left to optimize"
  )
})

test_that("profile_likelihood: returns expected structure and threshold; found_better = FALSE", {
  env <- make_env(n = 3, TT = 2, p = 1)
  occ <- make_occ(3)
  par <- c(mu1 = 1, mu2 = 2)
  
  # Deterministic mocks
  fake_loglik <- function(param_vector, env_dat, occ, negative, mask, num_threads) {
    # Return constant MLE ll to simplify checks
    10
  }
  fake_side <- function(direction, increment, max_steps, profile_parameter,
                        optim_param_vector, env_dat, occ, mask, num_threads,
                        optim_ll, thresh, base_control, start_full, invh_lt, verbose) {
    # Return two steps per side, strictly below optim_ll (10)
    if (direction == -1) {
      list(
        ll    = list(9.0, 8.0),
        vals  = list(0.9, 0.8),
        fulls = list(optim_param_vector, optim_param_vector),
        conv  = list(0L, 0L)
      )
    } else {
      list(
        ll    = list(9.5, 9.2),
        vals  = list(1.1, 1.2),
        fulls = list(optim_param_vector, optim_param_vector),
        conv  = list(1L, 0L)
      )
    }
  }
  
  alpha <- 0.95
  
  with_mocked_bindings(
    {
      res <- profile_likelihood(
        profile_parameter   = "mu1",
        increment_left      = 0.1,
        increment_right     = 0.1,
        num_stepts_left     = 2L,
        num_stepts_right    = 2L,
        alpha               = alpha,
        optim_param_vector  = par,
        env_dat             = env,
        occ                 = occ,
        mask                = NULL,
        num_threads         = 1L,
        control             = list(),
        verbose             = FALSE
      )
      
      # Basic structure
      expect_type(res, "list")
      expect_named(res, c("profile", "found_better", "threshold"), ignore.order = TRUE)
      
      # Profile DF structure
      prof <- res$profile
      expect_s3_class(prof, "data.frame")
      expect_true(all(c("param", "value_math", "loglik", "convergence", "full_par") %in% names(prof)))
      
      # Row count: 1 (MLE) + 2 (left) + 2 (right) = 5
      expect_equal(nrow(prof), 5L)
      
      # Param column and first value_math
      expect_true(all(prof$param == "mu1"))
      expect_equal(prof$value_math[1], par[["mu1"]])
      
      # First row corresponds to the MLE point
      expect_equal(prof$loglik[1], 10)
      expect_true(is.na(prof$convergence[1]))
      expect_equal(prof$full_par[[1]], par)
      
      # Threshold value
      expect_equal(res$threshold, 10 - stats::qchisq(alpha, df = 1L) / 2, tolerance = 1e-12)
      
      # No profiled point exceeds MLE
      expect_false(res$found_better)
    },
    loglik_math = fake_loglik,
    .profile_one_side = fake_side
  )
})

test_that("profile_likelihood: found_better = TRUE when any profiled point exceeds MLE", {
  env <- make_env(n = 3, TT = 2, p = 1)
  occ <- make_occ(3)
  par <- c(mu1 = 1, mu2 = 2)
  
  fake_loglik <- function(param_vector, env_dat, occ, negative, mask, num_threads) 10
  # Make right side produce a point above 10
  fake_side <- function(direction, ...) {
    if (direction == -1) {
      list(ll = list(9.5), vals = list(0.9), fulls = list(par), conv = list(0L))
    } else {
      list(ll = list(10.1), vals = list(1.1), fulls = list(par), conv = list(0L))
    }
  }
  
  with_mocked_bindings(
    {
      res <- profile_likelihood(
        profile_parameter   = "mu1",
        increment_left      = 0.1,
        increment_right     = 0.1,
        num_stepts_left     = 1L,
        num_stepts_right    = 1L,
        alpha               = 0.95,
        optim_param_vector  = par,
        env_dat             = env,
        occ                 = occ
      )
      expect_true(res$found_better)
      # The maximum loglik should be 10.1
      expect_equal(max(res$profile$loglik), 10.1, tolerance = 1e-12)
    },
    loglik_math = fake_loglik,
    .profile_one_side = fake_side
  )
})
