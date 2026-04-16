#' Log-likelihood function for the xsdm model, parameters on the math scale.
#' 
#' Computes the log-likelihood for the xsdm model given environmental data, a 
#' vector of occurrences and pseudo-absences, and model parameters on the 
#' math scale. This is the function that one optimizes to fit xsdm with data.
#' 
#' @param param_vector A vector of math-scale parameters. This is an unconstrained 
#' numeric vector of a required length which depends on the arguments \code{env_dat}
#' and \code{mask} (see below). Combines with the values stored in \code{mask} 
#' and then maps to biological-scale parameters via the transformation implemented 
#' in \code{math_to_bio}. Entries correspond to math-scale parameters in a specific
#' order, see Details. Must not contain missing values.
#' @param env_dat The environmental data array, dimensions
#' (number of locations) x (time series length) x (number of environmental
#' variables). Must not contain missing values.
#' @param occ Presence/pseudo-absence binary vector. Same length as dimension 1 of
#' \code{env_dat}.
#' @param mask_vector For optionally keeping some parameters at fixed values 
#' during optimization. Either NULL or a named numeric vector. The NULL case 
#' means all parameters are in param_vector, corresponding to the case where all 
#' parameters will be adjustable by the optimizer when this function is passed
#' to it as the objective function. In the non-NULL case, names of entries of
#' \code{mask_vector} must correspond precisely to parameter names (see Details),
#' and then those values are used. In that case, \code{param_vector} is construed
#' to contain the values of the other parameters, in order (see Details). So, in 
#' particular, the length of \code{param_vector} plus the length of 
#' \code{mask_vector} must equal the total number of parameters for the model.
#' The most common case for most applications will be \code{mask_vector=NULL}. 
#' Entries of \code{mask_vector} are interpreted on the math scale.
#' @param negative Logical. If TRUE returns the negative of the log-likelihood
#' instead of the log-likelihood itself. Facilitates optimization with some 
#' optimizers.
#' @param num_threads Number of threads for parallel computation. Defaults to 
#' \code{RcppParallel::defaultNumThreads()}.
#' 
#' @returns A single value, the log-likelihood (or the negative log-likelihood, 
#' if \code{negative} is TRUE).
#' @export
#'
#' @details
#' Optimizing the likelihood and profiling requires conventions for transforming 
#' parameters from unconstrained spaces to the constrained space of possible 
#' parameters which can be accepted by \code{loglik_bio}. This function and 
#' \code{math_to_bio} implement those conventions, and also allow for optimizations 
#' while keeping one or more parameters fixed, including potentially at boundary 
#' values. Typically \code{loglik_math} is the function one optimizes numerically 
#' in order to fit xsdm or a boundary model with data, or to profile a fitted 
#' model. For what follows, denote \code{dim(env_dat)[3]} by \code{p}.
#' 
#' We start by explaining the case \code{mask_vector=NULL}, for which all model 
#' parameters are in \code{param_vector}. The parameters of \code{param_vector}
#' are assumed to appear in the following order:
#' \enumerate{
#' \item Parameters for \code{mu}, of which there are \code{p};
#' \item Parameters which are \code{exp}-transformed to get the entries of 
#' \code{sigltil}, of which there are \code{p};
#' \item Parameters which are \code{exp}-transformed to get the entries of 
#' \code{sigrtil}, of which there are \code{p};
#' \item The parameter \code{ctil};
#' \item A parameter which is \code{expit} transformed to get \code{pd};
#' \item Parameters which are inserted via column-major order into the lower-
#' triangle of a skew-symmetric matrix which is then transformed by the matrix
#' exponential to get \code{o_mat}, of which there are (p^2-p)/2.
#' } 
#' Thus, when \code{mask_vector} is \code{NULL}, \code{param_vector} must be an 
#' unconstrained numeric vector of length \code{3*p+(p^2-p)/2+2} with no missing
#' values.
#' 
#' The argument \code{mask_vector} is used in the event one wants to fix certain 
#' parameters and optimize over the remaining parameters. This argument must be
#' a named numeric vector with unique names being some but not all of the 
#' \code{3*p+(p^2-p)/2+2} following: \code{mu1}, \code{mu2}, \ldots, \code{mup}, 
#' \code{sigltil1}, \code{sigltil2}, \ldots, \code{sigltilp}, \code{sigrtil1}, 
#' \code{sigrtil2}, \ldots, \code{sigrtilp}, \code{o_mati} for \code{i} ranging 
#' from 1 to \code{(p^2-p)/2}, \code{ctil}, and \code{pd}. These names must be 
#' used exactly. See the function \code{make_mask_names}, which facilitates the 
#' construction of a correctly formatted \code{mask_vector} argument. Entries
#' of \code{mask_vector} are on the math scale; \code{bio_to_math} can convert
#' biological-scale constraints to math scale.   
#' 
#' The missing entries of \code{mask_vector} are filled in using the entries of
#' \code{param_vector}, in the order specified above, and then the 
#' transformations described above (implemented by \code{math_to_bio}) are applied 
#' to get biological-scale parameters which are passed to \code{loglik_bio} to 
#' get the log likelihood.
#' 
#' Entries of \code{mask_vector} corresponding to \code{sigltil} or \code{sigrtil} 
#' can be \code{Inf}.  Likewise, the entry of \code{mask_vector} corresponding 
#' to \code{pd} can be \code{Inf} (on the math scale, corresponding to a 
#' biological-scale value of 1). This functionality is used to fit boundary 
#' models. Entries of \code{param_vector} must be finite. 
#' 
#' @examples
#' env_dat <- envdat_new_ex
#' occ <- occExample
#' param_vector <- param_table_example[5, ]
#' diff_names <- setdiff(names(param_vector), "mu2")
#' param_vector <- param_vector[diff_names]
#' mask_parameters_a <- c(mu2 = 0)
#' loglik_math(param_vector,
#'  env_dat,
#'   occ, 
#'   mask_parameters_a)
loglik_math <- function(param_vector,
                        env_dat,
                        occ,
                        mask_vector = NULL,
                        num_threads = RcppParallel::defaultNumThreads(),
                        negative = TRUE) {
  # Set the desired number of threads for RcppParallel operations
  RcppParallel::setThreadOptions(numThreads = num_threads)
  
  # Validate inputs for modeling function --------------------------------------
  # occ: must be either a logical vector (TRUE/FALSE) with no NAs or a numeric
  # or integer  vector containing only 0 and 1 with no NA
  
  # Using a disjunctive assert so either condition is acceptable
  checkmate::assert(
    checkmate::check_logical(occ, any.missing = FALSE),
    checkmate::check_integerish(occ, lower = 0, upper = 1, any.missing = FALSE),
    .var.name = "occ"
  )
  
  # env_dat: must be an array with at least 2 dimensions. We consider:
  # locations x time for one environmental variable and
  # location x time x environmental variable 2d and upper dimensions
  # This prevents passing a vector or 1D array by mistake.
  checkmate::assert_array(env_dat, min.d = 2)
  
  # param_vector: numeric vector (length >= 1) with no missing values.
  param_vector <- unlist(param_vector)
  checkmate::assert_vector(param_vector, any.missing = FALSE, min.len = 5)
  
  # # Check fix values in param_vector
  # if (is.null(opt)) {
  #   opt <- rep(NA, length(param_vector))
  # }
  # 
  # # Check if any of opt is not NA-----------------------------------------------
  # if (any(!vapply(opt, is.na, logical(1)))) {
  #   i <- !vapply(opt, is.na, logical(1))
  #   param_vector[i] <- opt[i]
  # }
  # 
  #param_vector <- tibble::as_tibble_row(as.list(param_vector))
  
  p <- dim(env_dat)[3]
  param_vector <-  create_param_vector_masked(param_vector, mask_vector, p)  
  # Prepare parameters from math scale to biological scale----------------------
  param_list <- math_to_bio(param_vector)
  
  # Now validate biological parameters (mu, sigltil, sigrtil, ctil, pd)---------------
  checkmate::assert_numeric(param_list$mu, any.missing = FALSE, min.len = 1)
  checkmate::assert_numeric(param_list$sigltil, any.missing = FALSE, min.len = 1)
  checkmate::assert_numeric(param_list$sigrtil, any.missing = FALSE, min.len = 1)
  checkmate::assert_numeric(param_list$ctil, any.missing = FALSE, len = 1)
  checkmate::assert_numeric(param_list$pd, any.missing = FALSE, len = 1)
  
  # Function that create loglik ad-hoc function to evaluate passing
  # arguments using do.call
  f <- function(env, occ) {
    function(mu, sigltil, sigrtil, ctil, pd, o_mat) {
      loglik_bio(env, occ, mu, sigltil, sigrtil, ctil, pd, o_mat)
    }
  }
  # Create function to pass param_list arguments by-passing env, occ outside
  # the list
  f_par <- f(env_dat, occ)
  res <- suppressWarnings(do.call(f_par, args = param_list))
  
  RcppParallel::setThreadOptions(numThreads = RcppParallel::defaultNumThreads())
  
  # Flag to return negative or positive values. We invert the function
  # (i. e. returns negative) when want to maximize. Maximize is the standard
  # behavior of ucminf optimizer. We use in this package
  ifelse(!negative, res, -res)
}
