# Source dependencies from ClaudeOutputs/ if not already loaded. -----------

if (!exists("prob_detect_nxn", mode = "function")) {
  source("prob_detect_nxn.R")
}
if (!exists("annual_mat_entry_cpp", mode = "function")) {
  source("annual_mat_entry_cpp.R")
}
if (!exists("ltsgrivnxn_oneloc", mode = "function")) {
  source("ltsgrivnxn_oneloc.R")
}
if (!exists("ltsgrivnxn", mode = "function")) {
  source("ltsgrivnxn.R")
}
if (!exists("ltsgrnxn", mode = "function")) {
  source("ltsgrnxn.R")
}
if (!exists("detection_link", mode = "function")) {
  source("detection_link.R")
}
if (!exists("detection_link_iv", mode = "function")) {
  source("detection_link_iv.R")
}

#' Log-likelihood for the generalized xsdm model with an n x n stochastic
#' matrix model and Tuljapurkar approximation for the ltsgr.
#'
#' Computes the log-likelihood for the generalized xsdm model given
#' environmental data, a vector of occurrences and pseudo-absences, and model
#' structure and parameters on the biological scale. The population dynamics
#' component uses an n x n stochastic matrix model; the long-term stochastic
#' growth rate (ltsgr) is approximated via Tuljapurkar's approximation
#' (see \code{\link{ltsgrivnxn}}).
#'
#' @param env_dat The environmental data array, dimensions
#'   (number of locations) x (time series length) x (number of environmental
#'   variables). Must not contain missing values.
#' @param occ Presence/pseudo-absence binary vector. Same length as dimension
#'   1 of \code{env_dat}.
#' @param model_structure A list of length \eqn{n^2 + 2}. The first \eqn{n^2}
#'   elements are integer vectors (in strictly increasing order, no duplicates)
#'   of indices in \code{1:dim(env_dat)[3]}, specifying which environmental
#'   variables influence each matrix entry. An empty vector (\code{integer(0)}
#'   or \code{c()}) indicates that the corresponding matrix entry is
#'   identically zero in every year (e.g., a fecundity entry that juveniles
#'   never contribute to). Matrix entries are indexed in column-major order
#'   (entry 1 = row 1, column 1; entry 2 = row 2, column 1; etc.). The
#'   second-to-last element must be a non-negative integer named \code{max_lag},
#'   passed directly to \code{\link{ltsgrivnxn}} or \code{\link{ltsgrnxn}};
#'   it must satisfy \code{max_lag <= n_time - 3} (see those functions for
#'   details). The last element must be \code{0} (use
#'   \code{\link{detection_link}}) or \code{1} (use
#'   \code{\link{detection_link_iv}}).
#' @param model_params A list of length \eqn{n^2 + 1}. The first \eqn{n^2}
#'   elements are named lists similar to those passed to 
#'   \code{\link{annual_mat_entry_cpp}}, dimensionally consistent with the 
#'   corresponding element of \code{model_structure}. When 
#'   \code{model_structure[[k]]} has length 1 (the matrix entry depends on a 
#'   single environmental variable), the named list must contain \code{mu}, 
#'   \code{sigL}, \code{sigR}, and \code{mmax} only; \code{o_mat} must 
#'   \emph{not} be supplied because the only valid 1 x 1 orthogonal matrix is 1, 
#'   and the function inserts it automatically before passing to 
#'   \code{\link{annual_mat_entry_cpp}}. When \code{model_structure[[k]]} has 
#'   length \eqn{p \ge 2}, the named list must additionally contain \code{o_mat}, 
#'   a \eqn{p \times p} orthogonal matrix. \code{mu}, \code{sigL}, and 
#'   \code{sigR} must each have length equal to 
#'   \code{length(model_structure[[k]])}. When \code{model_structure[[k]]} is 
#'   empty (zero matrix entry), \code{model_params[[k]]} must be the empty list 
#'   \code{list()}. The last element is a named list of detection link 
#'   parameters: names \code{pd}, \code{b}, and \code{c} when the last element 
#'   of \code{model_structure} is \code{0}; names \code{pd}, \code{alpha}, 
#'   \code{beta}, and \code{gamma} when it is \code{1}.
#' @param return_prob Logical (default \code{FALSE}). If \code{TRUE}, returns
#'   the likelihood instead of the log-likelihood.
#' @param sum_log_p Logical (default \code{TRUE}). If \code{FALSE}, returns
#'   the individual location-specific log-likelihoods (or likelihoods if
#'   \code{return_prob = TRUE}) instead of their sum (or product).
#' @param num_threads Number of threads for parallel computation. Defaults to
#'   \code{RcppParallel::defaultNumThreads()}. Passed to
#'   \code{\link{annual_mat_entry_cpp}}.
#'
#' @returns A single value, the log-likelihood (or likelihood if
#'   \code{return_prob = TRUE}); or a vector of location-specific values if
#'   \code{sum_log_p = FALSE}.
#'
#' @seealso \code{\link{loglik_bio}} for the analogous scalar-growth-model
#'   version; \code{\link{annual_mat_entry_cpp}} for the matrix entry function;
#'   \code{\link{ltsgrivnxn}} and \code{\link{ltsgrnxn}} for the ltsgr
#'   computation.
#'
#' @export
loglik_bio_nxn <- function(env_dat,
                            occ,
                            model_structure,
                            model_params,
                            return_prob = FALSE,
                            sum_log_p   = TRUE,
                            num_threads = RcppParallel::defaultNumThreads()) {

  # Mostly you just call prob_detect_nxn to do all the work...------------------
  
  log_p <- prob_detect_nxn(env_dat,
                              model_structure,
                              model_params,
                              return_prob = FALSE,
                              num_threads = num_threads)

  # ... then validate occ ------------------------------------------------------
  
  n_loc <- dim(env_dat)[1]
  checkmate::assert(
    checkmate::check_logical(occ, any.missing = FALSE, len = n_loc),
    checkmate::check_integerish(occ, lower = 0L, upper = 1L,
                                any.missing = FALSE, len = n_loc),
    .var.name = "occ"
  )
  occ <- as.numeric(occ)
  
  # ... and then you compute the log-likelihood --------------------------------
  # If P_i = detection probability for location i, the likelihood is
  #   prod_i P_i^occ_i * (1 - P_i)^(1-occ_i),
  # so the log-likelihood per location is
  #   occ_i * log(P_i) + (1-occ_i) * log(1-P_i)
  #   = occ_i * log_p_i + (1-occ_i) * log1mexp(-log_p_i)
  # (-log_p_i >= 0 always holds since log_p_i <= 0).

  res <- occ * log_p + (1 - occ) * log1mexp(-log_p)

  if (sum_log_p) {
    res <- sum(res)
  }
  if (return_prob) {
    res <- exp(res)
  }
  res
}
