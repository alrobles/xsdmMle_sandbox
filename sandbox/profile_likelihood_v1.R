#' Title
#' @param profile_parameter Character. The name of the aimed parameter to profile
#' @param increment_left A numeric value. Increment of likelihood in the left
#' side of the target parameter.
#' @param increment_right A numeric value. Increment of likelihood in the right
#' side of the target parameter.
#' @param num_stepts_left Number of iteration steps evaluating the loglik_math
#' function on left side of the optimum.
#' @param num_stepts_right Number of iteration steps evaluating the loglik_math
#' function on right side of the optimum.
#' @param alpha Threshold to stop the likelihood evaluation in the profile. 
#' Use the qchisq distribution to get this threshold in likelihood units.  
#' @param optim_param_vector  Vector of optimal parameters of the xsdmMle model.
#' @param env_dat The environmental data array, dimensions
#' (number of locations) x (time series length) x (number of environmental
#' variables). Must not contain missing values.
#' @param occ Presence/pseudo-absence binary vector. Same length as dimension 1 of
#' \code{env_dat}.
#' @param mask Vector to mute the evaluation of parameters. 
#' @param num_threads Number of threads for parallel computation. Defaults to
#' \code{RcppParallel::defaultNumThreads()}.
#'
#' @returns A list with: 
#' - A data frame with the value of the target parameter, the
#' likelihood value, the convergence code of the optimizer and  
#' the value of the rest of the parameters.
#' - A binary flag if the profiling procedure founds a new optima
#' - The likelihood threshold from the alpha parameter
#' @export
#'
#' @examples
#' optim_param_vector <- c(mu1 = 14.11050599,
#'   mu2 = 6.56185441,
#'   sigltil1 = -0.77059527,
#'   sigltil2 = 0.07873624,
#'   sigrtil1 = -2.25240694,
#'   sigrtil2 = 0.29619875,
#'   pd = 2.13303914,
#'   ctil = -18.14258537)
#' env_dat <- envdat_new_ex
#' occ <- occExample
#' profile_likelihood(
#' optim_param_vector = optim_param_vector,
#' env_dat = env_dat,
#' occ = occ )
profile_likelihood <- function(
    profile_parameter = "mu1",
    increment_left  = 0.1,
    increment_right = increment_left,
    num_stepts_left = 20,
    num_stepts_right = num_stepts_left,
    alpha = 0.95,
    optim_param_vector,
    env_dat,
    occ,
    mask = NULL,
    num_threads  = RcppParallel::defaultNumThreads()
){
  
  # get environmental parameter size 
  p <- dim(env_dat)[3]
  new_optim_vec <- optim_param_vector
  
  optim_ll <- loglik_math(param_vector = optim_param_vector,
                          env_dat = env_dat,
                          occ = occ,
                          negative = FALSE,
                          mask = mask,
                          num_threads = num_threads)
  
  # this goint to change through each iteration
  new_optim_ll <- optim_ll
  
  #number of fixed parameters
  degree_freedom <- 1
  incr_down <- stats::qchisq(alpha, degree_freedom)/2
  thresh <- optim_ll - incr_down
  
  storage_fitted_parameters_list <- list()
  storage_ll <- list(optim_ll)
  storage_profile_list <- list(optim_param_vector[profile_parameter])
  
  
  # -- Left side
  nsteps <- 0
  cat("start left size \n")
  
  
  # start_full holds the full vector for warm-starting
  start_full <- optim_param_vector
  
  
  # bound with max-steps in the while condition
  while (new_optim_ll > thresh && nsteps < num_stepts_left) {
    
    
    cat("\npercentage \n")
    percentage_advance <- (new_optim_ll - optim_ll) / (thresh - optim_ll)
    percentage_advance <- round(percentage_advance * 100)
    cat(percentage_advance); cat(" %\n")
    
    nsteps <- nsteps + 1
    delta_pos_left <- nsteps * increment_left
    
    # Fix profiled parameter on math scale
    new_profile_parameter <- optim_param_vector[profile_parameter] - delta_pos_left
    
    # Named mask: profiled param + user mask
    new_mask <- c(stats::setNames(new_profile_parameter, profile_parameter), mask)
    
    # Free set = all names minus masked names
    free_names <- setdiff(names(optim_param_vector), names(new_mask))
    
    # Warm-start initialization for ucminf: take free values from start_full
    par_init <- start_full[free_names]
    
    res <- ucminf::ucminf(
      par = par_init,
      fn = loglik_math,
      env_dat = env_dat,
      mask = new_mask,
      occ = occ,
      negative = TRUE,
      num_threads = num_threads,
      control = list(
        grtol = 1e-4,
        xtol  = 1e-12,
        maxeval = 1000
        # 'grad = "central"' is not used by ucminf; safe to remove later
      ),
      hessian = FALSE
    )
    
    
    # Update likelihood
    new_optim_ll <- -res$value
    
    # Reconstruct full vector (fixed + free) for next warm-start and storage
    
    # Reconstruct a complete, ordered vector:
    full_next <- optim_param_vector                  # template with all names/order
    full_next[names(new_mask)] <- unname(new_mask)   # fill fixed (profile + user mask)
    full_next[free_names]        <- res$par          # fill optimized free params
    
    
    
    
    # Store
    storage_ll <- c(storage_ll, new_optim_ll)
    storage_profile_list <- c(storage_profile_list, new_profile_parameter)
    storage_fitted_parameters_list <- c(storage_fitted_parameters_list, list(full_next))
    
    
    if (new_optim_ll < thresh) cat("\n100 %\n")
    
    # Advance warm-start
    start_full <- full_next
    
  }
  
  # notify if capped without crossing threshold
  if (nsteps >= num_stepts_left && new_optim_ll > thresh) {
    cat("Reached maximum number of steps without crossing threshold\n")
  }
  
  # -- Right side
  nsteps <- 0
  new_optim_ll <- optim_ll
  # start_full holds the full vector for warm-starting
  start_full <- optim_param_vector
  
  cat("start right size \n")
  
  while(new_optim_ll > thresh && nsteps < num_stepts_right){
    
    cat("\npercentage \n")
    percentage_advance <- (new_optim_ll - optim_ll) / (thresh - optim_ll)
    percentage_advance <- round(percentage_advance * 100)
    cat(percentage_advance); cat(" %\n")
    
    nsteps <- nsteps + 1
    delta_pos_right <- nsteps * increment_right
    
    # Fix profiled parameter on math scale
    new_profile_parameter <- optim_param_vector[profile_parameter] + delta_pos_right
    
    # Named mask: profiled param + user mask
    new_mask <- c(stats::setNames(new_profile_parameter, profile_parameter), mask)
    
    # Free set = all names minus masked names
    free_names <- setdiff(names(optim_param_vector), names(new_mask))
    
    # Warm-start initialization for ucminf
    par_init <- start_full[free_names]
    
    res <- ucminf::ucminf(
      par = par_init,
      fn = loglik_math,
      env_dat = env_dat,
      mask = new_mask,
      occ = occ,
      negative = TRUE,
      num_threads = num_threads,
      control = list(
        grtol = 1e-4,
        xtol  = 1e-12,
        maxeval = 1000
      ),
      hessian = FALSE
    )
    
    
    # Update likelihood
    new_optim_ll <- -res$value
    
    
    # Reconstruct a complete, ordered vector:
    full_next <- optim_param_vector                  # template with all names/order
    full_next[names(new_mask)] <- unname(new_mask)   # fill fixed (profile + user mask)
    full_next[free_names]        <- res$par          # fill optimized free params
    
    
    # Store
    storage_ll <- c(storage_ll, new_optim_ll)
    storage_profile_list <- c(storage_profile_list, new_profile_parameter)
    storage_fitted_parameters_list <- c(storage_fitted_parameters_list, list(full_next))
    
    if (new_optim_ll < thresh) cat("\n100 %\n")
    
    # Advance warm-start
    start_full <- full_next
    
  }
  
  if (nsteps >= num_stepts_right && new_optim_ll > thresh) {
    cat("Reached maximum number of steps without crossing threshold\n")
  }
  
  
  return(list(storage_ll,
              storage_profile_list,
              storage_fitted_parameters_list) )
}