
#' Profile the likelihood by fixing one math-scale parameter and re-optimizing the rest
#'
#' @param profile_parameter Character. Name of the parameter to profile (math scale).
#' @param increment_left Numeric. Step size (math scale) for the left side.
#' @param increment_right Numeric. Step size (math scale) for the right side.
#' @param num_stepts_left Integer. Max steps on the left side.
#' @param num_stepts_right Integer. Max steps on the right side.
#' @param alpha Numeric in (0,1). Confidence level used to compute the LR threshold:
#'   threshold = MLE_loglik - qchisq(alpha, 1)/2.
#' @param optim_param_vector Named numeric. MLE parameters on math scale.
#' @param env_dat 3D array (locations x time x variables).
#' @param occ Logical or {0,1} vector of length n_locations.
#' @param mask Named numeric or NULL. Parameters kept fixed (math scale).
#' @param num_threads Integer. Threads for internal parallel computation.
#'
#' @returns list with:
#'   - profile: data.frame with columns `param`, `value_math`, `loglik`, `convergence`
#'              and a list-column `full_par` (complete parameter vectors per eval).
#'   - found_better: logical; TRUE if any profiled point exceeds the MLE log-likelihood.
#'   - threshold: numeric; likelihood threshold used.
#' @export
profile_likelihood_test <- function(
    profile_parameter = "mu1",
    increment_left  = 0.1,
    increment_right = increment_left,
    num_stepts_left = 20L,
    num_stepts_right = num_stepts_left,
    alpha = 0.95,
    optim_param_vector,
    env_dat,
    occ,
    mask = NULL,
    num_threads = RcppParallel::defaultNumThreads()
) {
  
  # MLE log-likelihood at the provided optimum
  optim_ll <- loglik_math(
    param_vector = optim_param_vector,
    env_dat = env_dat,
    occ = occ,
    negative = FALSE,
    mask = mask,
    num_threads = num_threads
  )
  
  # Likelihood-ratio threshold (df = 1)
  incr_down <- stats::qchisq(alpha, df = 1L) / 2
  thresh <- optim_ll - incr_down
  
  # Storage (seed with MLE row)
  storage_ll  <- list(optim_ll)
  storage_val <- list(unname(optim_param_vector[profile_parameter]))
  storage_full <- list(optim_param_vector)
  storage_conv <- list(NA_integer_)
  
  # Helper to run one side (direction = -1 for left, +1 for right)
  .profile_one_side <- function(increment, max_steps, direction, label_for_messages) {
    nsteps <- 0L
    cur_ll <- optim_ll
    start_full <- optim_param_vector
    invh_lt <- NULL
    
    while (cur_ll > thresh && nsteps < max_steps) {
      # progress (optional; keep your existing console messages)
      cat("\npercentage \n")
      pct <- (cur_ll - optim_ll) / (thresh - optim_ll)
      cat(round(pct * 100), " %\n")
      
      nsteps <- nsteps + 1L
      # math-scale value for the profiled parameter at this step
      new_val <- optim_param_vector[profile_parameter] + direction * nsteps * increment
      
      # build mask = profiled parameter + user mask (named)
      new_mask <- c(stats::setNames(new_val, profile_parameter), mask)
      
      # free parameters = all minus masked
      free_names <- setdiff(names(optim_param_vector), names(new_mask))
      par_init <- start_full[free_names]
      
      # control: stable FD gradient, reasonable tolerances, allow larger step, reuse invH
      ctrl <- list(
        grad     = "central",
        gradstep = c(1e-6, 1e-8),
        grtol    = 1e-5,
        xtol     = 1e-12,
        stepmax  = 5,
        maxeval  = 2000
      )
      if (!is.null(invh_lt)) ctrl$invhessian.lt <- invh_lt
      
      res <- ucminf::ucminf(
        par = par_init,
        fn  = loglik_math,
        env_dat = env_dat,
        mask = new_mask,
        occ = occ,
        negative = TRUE,
        num_threads = num_threads,
        control = ctrl,
        hessian = FALSE
      )
      
      cur_ll <- -res$value
      
      # reconstruct a complete, ordered vector for storage and next warm-start
      full_next <- optim_param_vector
      full_next[names(new_mask)] <- unname(new_mask)
      full_next[free_names]      <- res$par
      
      # append
      storage_ll  <<- c(storage_ll,  cur_ll)
      storage_val <<- c(storage_val, unname(new_val))
      storage_full <<- c(storage_full, list(full_next))
      storage_conv <<- c(storage_conv, if (!is.null(res$convergence)) res$convergence else NA_integer_)
      
      if (cur_ll < thresh) cat("\n100 %\n")
      
      # advance warm-start (parameters & inverse Hessian)
      start_full <- full_next
      if (!is.null(res$invhessian.lt)) invh_lt <- res$invhessian.lt
    }
    
    if (nsteps >= max_steps && cur_ll > thresh) {
      cat(label_for_messages, ": reached maximum number of steps without crossing threshold\n")
    }
    invisible(NULL)
  }
  
  # Left and right passes
  cat("start left side \n")
  .profile_one_side(increment_left,  num_stepts_left,  direction = -1, label_for_messages = "Left side")
  
  cat("start right side \n")
  .profile_one_side(increment_right, num_stepts_right, direction = +1, label_for_messages = "Right side")
  
  # Assemble output (no side/step columns as requested)
  profile_df <- data.frame(
    param      = profile_parameter,
    value_math = unlist(storage_val, use.names = FALSE),
    loglik     = unlist(storage_ll,  use.names = FALSE),
    convergence = unlist(storage_conv, use.names = FALSE),
    stringsAsFactors = FALSE
  )
  profile_df$full_par <- storage_full
  
  found_better <- any(profile_df$loglik > optim_ll + .Machine$double.eps)
  
  list(
    profile      = profile_df,
    found_better = found_better,
    threshold    = thresh
  )
}
