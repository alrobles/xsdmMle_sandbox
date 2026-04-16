#' Matrix entry as a function of environment, for a stochastic matrix model
#'
#' Computes the value of one matrix entry \eqn{m_t} (or its logarithm) at
#' each combination of location and time step, using the same
#' growth-environment functional form as eq. (2) of xsdmModel.pdf, with
#' \eqn{\lambda_{\max}} replaced by \code{mmax}. Specifically,
#' \deqn{m_t = m_{\max} \prod_{i=1}^{p} \exp\!\left(-\frac{1}{2}
#'   \left(\frac{u_{t,i}}{\sigma_i(u_{t,i})}\right)^{\!2}\right),}
#' where \eqn{\vec{u}_t = O^{-1}(\vec{e}_t - \vec{\mu})} and
#' \eqn{\sigma_i(u_{t,i}) = \sigma_{L,i}} if \eqn{u_{t,i} \le 0} and
#' \eqn{\sigma_{R,i}} if \eqn{u_{t,i} > 0}.  \eqn{O} is orthogonal so
#' \eqn{O^{-1} = O^\top}.  Only the environmental variables indexed by
#' \code{env_inds} are used; the remainder are ignored.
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
#'
#' @returns A numeric matrix of dimensions \code{n_loc x n_time}. Entry
#'   \code{[k, t]} is \eqn{\log(m_t)} at location \code{k} and time \code{t}
#'   when \code{log = TRUE}, or \eqn{m_t} when \code{log = FALSE}.
#'
#' @details
#' On the log scale the formula is
#' \deqn{\log(m_t) = \log(m_{\max}) - \frac{1}{2}
#'   \sum_{i=1}^{p}\left(\frac{u_{t,i}}{\sigma_i(u_{t,i})}\right)^{\!2}.}
#' The log is always computed first for numerical stability; the linear-scale
#' result is obtained by exponentiating only when \code{log = FALSE}.
#'
#' Asymmetric scaling is implemented without branching via the identity
#' \deqn{\frac{u}{\sigma(u)} = \frac{u}{\sigma_L} +
#'   \left(\frac{1}{\sigma_R} - \frac{1}{\sigma_L}\right)\max(u, 0),}
#' which equals \eqn{u/\sigma_L} for \eqn{u \le 0} and \eqn{u/\sigma_R} for
#' \eqn{u > 0}.  When \eqn{\sigma_L = \infty} (or \eqn{\sigma_R = \infty}),
#' \eqn{1/\sigma_L = 0} (resp. \eqn{1/\sigma_R = 0}), so the function
#' saturates at \eqn{m_{\max}} on that side.
#'
#' All \code{n_loc x n_time} combinations are processed simultaneously via
#' matrix operations, avoiding explicit loops over locations or times.
#'
#' @seealso \code{\link{like_neg_ltsgr_r}} for the analogous function in the
#'   scalar (Lewontin-Cohen) model.
annual_mat_entry_r <- function(env_dat, env_inds, mu, sigL, sigR, o_mat, mmax,
                               log = TRUE) {

  # Validate inputs -------------------------------------------------------------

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

  # Dimensions ------------------------------------------------------------------

  n_loc  <- d[1L]
  n_time <- d[2L]

  # Reshape env_dat to p x (n_time * n_loc) ------------------------------------
  # aperm to (p, n_time, n_loc) then flatten; time varies fastest within each
  # location block, matching the layout expected by the final reshape below.

  env_sub <- env_dat[, , env_inds, drop = FALSE]
  env_mat <- matrix(aperm(env_sub, c(3L, 2L, 1L)),
                    nrow = p, ncol = n_time * n_loc)

  # Rotate and center: u = O^T (e_t - mu), dimensions p x (n_time * n_loc) ----

  u <- t(o_mat) %*% (env_mat - matrix(mu, p, n_time * n_loc))

  # Asymmetric inverse-sigma matrices -------------------------------------------
  # Uses 1/Inf = 0 to handle saturating (Inf-sigma) sides without special-casing.

  if (p == 1L) {
    DLinv  <- matrix(1 / sigL, 1L, 1L)
    DRLinv <- matrix(1 / sigR - 1 / sigL, 1L, 1L)
  } else {
    DLinv  <- diag(1 / sigL)
    DRLinv <- diag(1 / sigR - 1 / sigL)
  }

  # Scaled deviations: u_sc[i] = u[i]/sigL[i] for u<=0, u[i]/sigR[i] for u>0
  u_sc <- DLinv %*% u + DRLinv %*% matrix(pmax(0, u), p, n_time * n_loc)

  # Sum of squared scaled deviations over env vars, one value per (loc, time) --

  ssq <- colSums(u_sc^2)  # length n_time * n_loc

  # log(m_t): reshape to n_time x n_loc, transpose to n_loc x n_time -----------

  log_m <- log(mmax) - 0.5 * t(matrix(ssq, nrow = n_time, ncol = n_loc))

  if (log) log_m else exp(log_m)
}
