#' Matrix entry as a function of environment, for a stochastic matrix model
#' (C++ implementation)
#'
#' Computes the value of one matrix entry \eqn{m_t} (or its logarithm) at
#' each combination of location and time step. Identical in interface and
#' output to \code{\link{annual_mat_entry_r}}, but implemented in C++ with
#' parallel computation via \pkg{RcppParallel} for speed. See
#' \code{\link{annual_mat_entry_r}} for full mathematical details.
#'
#' @param env_dat A numeric array of dimensions
#'   \code{n_loc x n_time x n_env}. Entry \code{env_dat[k, t, j]} is the
#'   value of environmental variable \code{j} at location \code{k} and time
#'   \code{t}. Must not contain missing values.
#' @param env_inds An integer vector of unique indices in
#'   \code{1:dim(env_dat)[3]} selecting which environmental variables to use.
#'   Length \eqn{p}.
#' @param mu Numeric vector of length \eqn{p}. Optimal environmental values;
#'   unconstrained real numbers.
#' @param sigL Numeric vector of length \eqn{p}. Left-side widths of the
#'   growth-environment function. Entries must be strictly positive or
#'   \code{Inf}. Entry \code{sigL[i]} and \code{sigR[i]} cannot both be
#'   \code{Inf}.
#' @param sigR Numeric vector of length \eqn{p}. Right-side widths of the
#'   growth-environment function. Same constraints as \code{sigL}.
#' @param o_mat A numeric orthogonal matrix of dimensions \eqn{p \times p}
#'   (i.e., \code{o_mat \%*\% t(o_mat)} is the identity).
#' @param mmax A single strictly positive number. The maximum value of the
#'   matrix entry, attained when all \eqn{u_{t,i} = 0}.
#' @param log Logical scalar. If \code{TRUE} (default), returns
#'   \eqn{\log(m_t)}; otherwise returns \eqn{m_t} on the linear scale.
#' @param num_threads Number of threads for parallel computation. Defaults to
#'   \code{RcppParallel::defaultNumThreads()}.
#'
#' @returns A numeric matrix of dimensions \code{n_loc x n_time}. Entry
#'   \code{[k, t]} is \eqn{\log(m_t)} at location \code{k} and time \code{t}
#'   when \code{log = TRUE}, or \eqn{m_t} when \code{log = FALSE}.
#'
#' @seealso \code{\link{annual_mat_entry_r}} for the pure-R reference
#'   implementation; \code{\link{annual_mat_entry_core}} for the underlying
#'   C++ function.
#'
# Compile the C++ core if it is not already loaded (e.g., when this file is
# sourced directly from ClaudeOutputs/ rather than through the installed package).
if (!exists("annual_mat_entry_core", mode = "function")) {
  Rcpp::sourceCpp("annual_mat_entry.cpp")
}

#' @export
annual_mat_entry_cpp <- function(env_dat, env_inds, mu, sigL, sigR, o_mat, mmax,
                                 log = TRUE,
                                 num_threads = RcppParallel::defaultNumThreads()) {

  # Validate inputs (identical to annual_mat_entry_r) ---------------------------

  checkmate::assert_array(env_dat, mode = "numeric", any.missing = FALSE,
                          min.d = 3L)
  d <- dim(env_dat)
  if (length(d) != 3L) {
    stop("'env_dat' must be a 3-dimensional array (n_loc x n_time x n_env).")
  }

  checkmate::assert_integerish(env_inds, lower = 1L, upper = d[3L],
                               min.len = 1L, any.missing = FALSE,
                               unique = TRUE)
  env_inds <- as.integer(env_inds)
  p <- length(env_inds)

  checkmate::assert_numeric(mu, len = p, any.missing = FALSE)
  checkmate::assert_numeric(sigL, len = p, any.missing = FALSE)
  checkmate::assert_numeric(sigR, len = p, any.missing = FALSE)

  if (any(sigL <= 0)) stop("All entries of 'sigL' must be strictly positive or Inf.")
  if (any(sigR <= 0)) stop("All entries of 'sigR' must be strictly positive or Inf.")
  if (any(is.infinite(sigL) & is.infinite(sigR))) {
    stop("'sigL' and 'sigR' cannot both be Inf for the same index.")
  }

  checkmate::assert_matrix(o_mat, mode = "numeric", nrows = p, ncols = p,
                           any.missing = FALSE)
  if (p == 1L) {
    if (abs(o_mat[1L, 1L]^2 - 1) > 1e-6) {
      stop("'o_mat' must be an orthogonal matrix (o_mat %*% t(o_mat) = I), ",
           "but the check failed with max deviation ", abs(o_mat[1L, 1L]^2 - 1), ".")
    }
  } else {
    orth_dev <- max(abs(o_mat %*% t(o_mat) - diag(p)))
    if (orth_dev > 1e-6) {
      stop("'o_mat' must be an orthogonal matrix (o_mat %*% t(o_mat) = I), ",
           "but the check failed with max deviation ", orth_dev, ".")
    }
  }
  checkmate::assert_number(mmax, lower = .Machine$double.eps)
  checkmate::assert_flag(log)
  checkmate::assert_number(num_threads, lower = 1)

  # Dimensions ------------------------------------------------------------------

  n_loc  <- d[1L]
  n_time <- d[2L]

  # Reshape env_dat to p x (n_time * n_loc) ------------------------------------
  # Matches the layout produced by annual_mat_entry_r: after aperm to
  # (p, n_time, n_loc), flattening gives column j -> time (j % n_time),
  # location (j / n_time), i.e. time varies fastest.

  env_sub <- env_dat[, , env_inds, drop = FALSE]
  env_mat <- matrix(aperm(env_sub, c(3L, 2L, 1L)),
                    nrow = p, ncol = n_time * n_loc)

  # Asymmetric inverse-sigma matrices -------------------------------------------
  # Uses 1/Inf = 0 to handle saturating (Inf-sigma) sides without special-casing.

  if (p == 1L) {
    DLinv  <- matrix(1 / sigL, 1L, 1L)
    DRLinv <- matrix(1 / sigR - 1 / sigL, 1L, 1L)
  } else {
    DLinv  <- diag(1 / sigL)
    DRLinv <- diag(1 / sigR - 1 / sigL)
  }

  # Call C++ core function ------------------------------------------------------

  RcppParallel::setThreadOptions(numThreads = num_threads)

  result <- annual_mat_entry_core(
    mu         = mu,
    env_m      = env_mat,
    dl_mat     = DLinv,
    drl_mat    = DRLinv,
    ortho_m    = t(o_mat),
    q          = n_time,
    r          = n_loc,
    log_mmax   = log(mmax),
    return_log = log
  )

  RcppParallel::setThreadOptions(numThreads = RcppParallel::defaultNumThreads())

  result
}
