# Source dependencies from ClaudeOutputs/ if not already loaded. -----------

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

#' Modelled detection probabilities for each location (xsdm n x n model)
#'
#' Computes the per-location modelled probability of detecting the species,
#' according to the generalized xsdm model with an n x n stochastic matrix
#' model and Tuljapurkar approximation for the ltsgr.  Runs the same pipeline
#' as \code{\link{loglik_bio_nxn}} (environmental data → matrix entries →
#' ltsgr → detection link) but returns the detection probability (or its
#' logarithm) for each location rather than the log-likelihood.
#'
#' @param env_dat The environmental data array, dimensions
#'   (number of locations) x (time series length) x (number of environmental
#'   variables). Must not contain missing values.
#' @param model_structure A list of length \eqn{n^2 + 2}. The first \eqn{n^2}
#'   elements are integer vectors (in strictly increasing order, no duplicates)
#'   of indices in \code{1:dim(env_dat)[3]}, specifying which environmental
#'   variables influence each matrix entry. An empty vector (\code{integer(0)}
#'   or \code{c()}) indicates that the corresponding matrix entry is
#'   identically zero in every year. Matrix entries are indexed in column-major
#'   order (entry 1 = row 1, column 1; entry 2 = row 2, column 1; etc.). The
#'   second-to-last element must be a non-negative integer named \code{max_lag},
#'   passed directly to \code{\link{ltsgrivnxn}} or \code{\link{ltsgrnxn}};
#'   it must satisfy \code{max_lag <= n_time - 3}. The last element must be
#'   \code{0} (use \code{\link{detection_link}}) or \code{1} (use
#'   \code{\link{detection_link_iv}}).
#' @param model_params A list of length \eqn{n^2 + 1}. The first \eqn{n^2}
#'   elements are named lists similar to those passed to
#'   \code{\link{annual_mat_entry_cpp}}, dimensionally consistent with the
#'   corresponding element of \code{model_structure}. When
#'   \code{model_structure[[k]]} has length 1 (the matrix entry depends on a
#'   single environmental variable), the named list must contain \code{mu},
#'   \code{sigL}, \code{sigR}, and \code{mmax} only; \code{o_mat} must
#'   \emph{not} be supplied because the only valid 1 x 1 orthogonal matrix is
#'   1, and the function inserts it automatically. When
#'   \code{model_structure[[k]]} has length \eqn{p \ge 2}, the named list must
#'   additionally contain \code{o_mat}, a \eqn{p \times p} orthogonal matrix.
#'   \code{mu}, \code{sigL}, and \code{sigR} must each have length equal to
#'   \code{length(model_structure[[k]])}. When \code{model_structure[[k]]} is
#'   empty (zero matrix entry), \code{model_params[[k]]} must be the empty list
#'   \code{list()}. The last element is a named list of detection link
#'   parameters: names \code{pd}, \code{b}, and \code{c} when the last element
#'   of \code{model_structure} is \code{0}; names \code{pd}, \code{alpha},
#'   \code{beta}, and \code{gamma} when it is \code{1}.
#' @param return_prob Logical (default \code{FALSE}). If \code{FALSE} (the
#'   default), returns the log-scale detection probability for each location
#'   (a non-positive numeric vector of length equal to the number of
#'   locations). If \code{TRUE}, returns the detection probability on the
#'   linear scale (values in \eqn{[0, 1]}).
#' @param num_threads Number of threads for parallel computation. Defaults to
#'   \code{RcppParallel::defaultNumThreads()}. Passed to
#'   \code{\link{annual_mat_entry_cpp}}.
#'
#' @returns A numeric vector of length equal to the number of locations, giving
#'   the log detection probability (if \code{return_prob = FALSE}) or the
#'   linear-scale detection probability (if \code{return_prob = TRUE}) for
#'   each location.
#'
#' @seealso \code{\link{loglik_bio_nxn}} for the log-likelihood function that
#'   builds on these detection probabilities; \code{\link{annual_mat_entry_cpp}}
#'   for the matrix entry function; \code{\link{ltsgrivnxn}} and
#'   \code{\link{ltsgrnxn}} for the ltsgr computation;
#'   \code{\link{detection_link}} and \code{\link{detection_link_iv}} for the
#'   detection link functions.
#'
#' @export
prob_detect_nxn <- function(env_dat,
                             model_structure,
                             model_params,
                             return_prob = FALSE,
                             num_threads = RcppParallel::defaultNumThreads()) {

  # Validate env_dat ----------------------------------------------------------

  checkmate::assert_array(env_dat, mode = "numeric", any.missing = FALSE,
                          min.d = 3L)
  d <- dim(env_dat)
  if (length(d) != 3L) {
    stop("'env_dat' must be a 3-dimensional array (n_loc x n_time x n_env).")
  }
  n_loc  <- d[1L]
  n_time <- d[2L]
  n_env  <- d[3L]

  # Validate model_structure --------------------------------------------------

  if (!is.list(model_structure)) {
    stop("'model_structure' must be a list.")
  }
  ms_len <- length(model_structure)
  if (ms_len < 3L) {
    stop("'model_structure' must have length n^2 + 2 for some positive ",
         "integer n (minimum length 3), but has length ", ms_len, ".")
  }
  n_sq <- ms_len - 2L
  n    <- sqrt(n_sq)
  if (abs(n - round(n)) > 1e-9 || n < 1) {
    stop("The first ", n_sq, " elements of 'model_structure' must correspond ",
         "to n^2 matrix entries for some positive integer n, but ", n_sq,
         " is not a perfect square.")
  }
  n <- as.integer(round(n))

  # Second-to-last element: max_lag (non-negative integer, <= n_time - 3).
  max_lag_val <- model_structure[[ms_len - 1L]]
  if (!checkmate::test_integerish(max_lag_val, lower = 0L, len = 1L,
                                  any.missing = FALSE)) {
    stop("'model_structure[[", ms_len - 1L, "]]' (max_lag) must be a single ",
         "non-negative integer, but got: ", deparse(max_lag_val), ".")
  }
  max_lag_val <- as.integer(max_lag_val)
  if (max_lag_val > n_time - 3L) {
    stop("'model_structure[[", ms_len - 1L, "]]' (max_lag = ", max_lag_val,
         ") must be no greater than n_time - 3 (= ", n_time - 3L, ").")
  }

  # Last element: must be 0 or 1
  det_type <- model_structure[[ms_len]]
  if (!isTRUE(det_type == 0L) && !isTRUE(det_type == 1L)) {
    stop("The last element of 'model_structure' must be 0 ",
         "(use detection_link) or 1 (use detection_link_iv), but got: ",
         deparse(det_type), ".")
  }
  use_iv <- as.logical(det_type)

  # First n_sq elements: integer vectors (possibly empty) in strictly
  # increasing order, within [1, n_env], with no duplicates. An empty vector
  # signals a zero matrix entry.
  for (k in seq_len(n_sq)) {
    env_inds_k <- model_structure[[k]]
    if (length(env_inds_k) == 0L) next   # zero entry; model_params validated below
    if (!checkmate::test_integerish(env_inds_k, lower = 1L, upper = n_env,
                                    min.len = 1L, any.missing = FALSE,
                                    unique = TRUE)) {
      stop("'model_structure[[", k, "]]' must be an integer vector of unique ",
           "indices between 1 and ", n_env, " (n_env = dim(env_dat)[3]), ",
           "or the empty vector to indicate a zero matrix entry.")
    }
    if (length(env_inds_k) > 1L && any(diff(env_inds_k) <= 0)) {
      stop("'model_structure[[", k, "]]' must be in strictly increasing order, ",
           "but is not.")
    }
  }

  # Validate model_params -----------------------------------------------------

  if (!is.list(model_params)) {
    stop("'model_params' must be a list.")
  }
  if (length(model_params) != n_sq + 1L) {
    stop("'model_params' must have length n^2 + 1 (= ", n_sq + 1L, "), ",
         "but has length ", length(model_params), ".")
  }

  # First n_sq elements: when model_structure[[k]] is empty, model_params[[k]]
  # must be the empty list. When model_structure[[k]] has length 1 (single env
  # var), model_params[[k]] must have mu, sigL, sigR, mmax but NOT o_mat (the
  # only valid 1x1 orthogonal matrix is 1; the function injects it). When
  # model_structure[[k]] has length >= 2, o_mat is also required.
  for (k in seq_len(n_sq)) {
    p_k      <- length(model_structure[[k]])
    params_k <- model_params[[k]]
    if (!is.list(params_k)) {
      stop("'model_params[[", k, "]]' must be a list.")
    }
    if (p_k == 0L) {
      # Zero matrix entry: corresponding params must be the empty list.
      if (length(params_k) > 0L) {
        stop("'model_structure[[", k, "]]' is empty (zero matrix entry), so ",
             "'model_params[[", k, "]]' must be an empty list, but it has ",
             length(params_k), " element(s).")
      }
      next
    }
    if (p_k == 1L) {
      # Single-variable entry: o_mat is fixed at matrix(1, 1, 1) and must not
      # be supplied by the caller.
      if ("o_mat" %in% names(params_k)) {
        stop("'model_params[[", k, "]]' must not contain 'o_mat' when the ",
             "corresponding matrix entry depends on only one environmental ",
             "variable (the 1 x 1 orthogonal matrix is fixed at 1).")
      }
      missing_nm <- setdiff(c("mu", "sigL", "sigR", "mmax"), names(params_k))
      if (length(missing_nm) > 0L) {
        stop("'model_params[[", k, "]]' must be a named list with names ",
             "mu, sigL, sigR, mmax. Missing: ",
             paste(missing_nm, collapse = ", "), ".")
      }
      if (length(params_k$mu) != 1L) {
        stop("'model_params[[", k, "]]$mu' must have length 1 ",
             "to match 'model_structure[[", k, "]]', but has length ",
             length(params_k$mu), ".")
      }
      if (length(params_k$sigL) != 1L) {
        stop("'model_params[[", k, "]]$sigL' must have length 1 ",
             "to match 'model_structure[[", k, "]]', but has length ",
             length(params_k$sigL), ".")
      }
      if (length(params_k$sigR) != 1L) {
        stop("'model_params[[", k, "]]$sigR' must have length 1 ",
             "to match 'model_structure[[", k, "]]', but has length ",
             length(params_k$sigR), ".")
      }
      if (!checkmate::test_number(params_k$mmax, lower = .Machine$double.eps)) {
        stop("'model_params[[", k, "]]$mmax' must be a single strictly positive number.")
      }
      # Inject o_mat = matrix(1,1,1) so downstream code works.
      model_params[[k]]$o_mat <- matrix(1, 1, 1)
    } else {
      # p_k >= 2: o_mat is required and must be a p_k x p_k matrix.
      missing_nm <- setdiff(c("mu", "sigL", "sigR", "o_mat", "mmax"), names(params_k))
      if (length(missing_nm) > 0L) {
        stop("'model_params[[", k, "]]' must be a named list with names ",
             "mu, sigL, sigR, o_mat, mmax. Missing: ",
             paste(missing_nm, collapse = ", "), ".")
      }
      if (length(params_k$mu) != p_k) {
        stop("'model_params[[", k, "]]$mu' must have length ", p_k,
             " to match 'model_structure[[", k, "]]', but has length ",
             length(params_k$mu), ".")
      }
      if (length(params_k$sigL) != p_k) {
        stop("'model_params[[", k, "]]$sigL' must have length ", p_k,
             " to match 'model_structure[[", k, "]]', but has length ",
             length(params_k$sigL), ".")
      }
      if (length(params_k$sigR) != p_k) {
        stop("'model_params[[", k, "]]$sigR' must have length ", p_k,
             " to match 'model_structure[[", k, "]]', but has length ",
             length(params_k$sigR), ".")
      }
      if (!is.matrix(params_k$o_mat) ||
          nrow(params_k$o_mat) != p_k || ncol(params_k$o_mat) != p_k) {
        stop("'model_params[[", k, "]]$o_mat' must be a ", p_k, " x ", p_k,
             " matrix to match 'model_structure[[", k, "]]'.")
      }
      if (!checkmate::test_number(params_k$mmax, lower = .Machine$double.eps)) {
        stop("'model_params[[", k, "]]$mmax' must be a single strictly positive number.")
      }
    }
  }

  # Last element of model_params: named list of detection link parameters.
  det_params      <- model_params[[n_sq + 1L]]
  required_det_nm <- if (!use_iv) c("pd", "b", "c") else c("pd", "alpha", "beta", "gamma")
  link_name       <- if (!use_iv) "detection_link" else "detection_link_iv"
  if (!is.list(det_params)) {
    stop("The last element of 'model_params' must be a named list of ",
         "parameters for ", link_name, ".")
  }
  missing_det <- setdiff(required_det_nm, names(det_params))
  if (length(missing_det) > 0L) {
    stop("The last element of 'model_params' must contain parameters for ",
         link_name, " (required names: ",
         paste(required_det_nm, collapse = ", "),
         "). Missing: ", paste(missing_det, collapse = ", "), ".")
  }

  # Scalar flags and num_threads
  checkmate::assert_flag(return_prob)
  checkmate::assert_number(num_threads, lower = 1)

  # Step 2: Build mats array (n_loc x n_time x n x n) ------------------------
  # Flat index k (1:n_sq) maps to matrix row ((k-1) %% n) + 1 and column
  # ((k-1) %/% n) + 1 via column-major order. Entries initialized to 0;
  # empty model_structure elements are left as zero. Non-empty elements are
  # filled via annual_mat_entry_cpp, which returns a n_loc x n_time matrix.

  mats <- array(0.0, dim = c(n_loc, n_time, n, n))
  for (k in seq_len(n_sq)) {
    if (length(model_structure[[k]]) == 0L) next   # zero entry: stays 0
    mat_row <- ((k - 1L) %% n) + 1L
    mat_col <- ((k - 1L) %/% n) + 1L
    mats[, , mat_row, mat_col] <- annual_mat_entry_cpp(
      env_dat     = env_dat,
      env_inds    = model_structure[[k]],
      mu          = model_params[[k]]$mu,
      sigL        = model_params[[k]]$sigL,
      sigR        = model_params[[k]]$sigR,
      o_mat       = model_params[[k]]$o_mat,
      mmax        = model_params[[k]]$mmax,
      log         = FALSE,
      num_threads = num_threads
    )
  }

  # Step 3: Compute ltsgr (and iv) via Tuljapurkar approximation -------------

  if (use_iv) {
    lts        <- ltsgrivnxn(mats, max_lag = max_lag_val)
    ltsgr_vals <- lts[, "ltsgr"]
    iv_vals    <- lts[, "iv"]
  } else {
    ltsgr_vals <- ltsgrnxn(mats, max_lag = max_lag_val)
  }

  # Step 4: Compute log detection probability for each location ---------------

  if (use_iv) {
    log_p <- detection_link_iv(
      ltsgr       = ltsgr_vals,
      iv          = iv_vals,
      pd          = det_params$pd,
      alpha       = det_params$alpha,
      beta        = det_params$beta,
      gamma       = det_params$gamma,
      return_prob = FALSE
    )
  } else {
    log_p <- detection_link(
      ltsgr       = ltsgr_vals,
      pd          = det_params$pd,
      b           = det_params$b,
      c           = det_params$c,
      return_prob = FALSE
    )
  }

  # Return log or linear detection probability --------------------------------

  if (return_prob) exp(log_p) else log_p
}
