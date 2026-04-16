#' Names for a vector-format, math-scale parameter vector (xsdm nxn model)
#'
#' Returns a character vector of parameter names, one per element of the
#' unconstrained math-scale parameter vector accepted by
#' \code{\link{vectormath_to_bio_nxn}}, in the same order.  The names mirror
#' the biological-scale parameter names and can be used to label or index the
#' parameter vector during optimization, profiling, or diagnostics.
#'
#' @param model_structure A list of length \eqn{n^2 + 2} following the same
#'   format and constraints as the \code{model_structure} argument of
#'   \code{\link{loglik_bio_nxn}}.
#' @param anchored_entry A length-2 integer vector \code{c(row, col)}
#'   following the same format and constraints as the \code{anchored_entry}
#'   argument of \code{\link{vectormath_to_bio_nxn}}.
#'
#' @returns A character vector whose length equals the number of free
#'   (unconstrained) parameters in the model — i.e., the required length of the
#'   \code{model_params} argument of \code{\link{vectormath_to_bio_nxn}}.
#'   Names follow these conventions (k = column-major matrix-entry index,
#'   j = within-entry environmental-variable index):
#'   \describe{
#'     \item{\code{mu_k_j}}{center of the growth-environment function for entry
#'       \eqn{k}, environmental variable \eqn{j}}
#'     \item{\code{sigL_k_j}}{left-width parameter (math scale: log of bio
#'       scale) for entry \eqn{k}, variable \eqn{j}}
#'     \item{\code{sigR_k_j}}{right-width parameter (math scale: log of bio
#'       scale) for entry \eqn{k}, variable \eqn{j}}
#'     \item{\code{o_mat_k_i_j}}{lower-triangular element \eqn{(i,j)} of the
#'       skew-symmetric generator matrix for entry \eqn{k}'s rotation
#'       (\eqn{i > j}), traversed in column-major order}
#'     \item{\code{mmax_k}}{log of the maximum matrix-entry value for entry
#'       \eqn{k}; absent for the anchored entry (its \code{mmax} is fixed at
#'       1 on the biological scale)}
#'     \item{\code{pd}}{logit of maximum detection probability}
#'     \item{\code{b}, \code{c}}{detection_link slope and intercept
#'       (if \code{model_structure} last element \code{0})}
#'     \item{\code{alpha}, \code{beta}, \code{gamma}}{detection_link_iv
#'       parameters (if \code{model_structure} last element \code{1})}
#'   }
#'
#' @seealso \code{\link{vectormath_to_bio_nxn}}, \code{\link{loglik_math_nxn}}
#'
#' @export
create_vectormath_names_nxn <- function(model_structure, anchored_entry) {

  # Validate model_structure --------------------------------------------------

  if (!is.list(model_structure)) {
    stop("'model_structure' must be a list.")
  }
  ms_len <- length(model_structure)
  if (ms_len < 3L) {
    stop("'model_structure' must have length n^2 + 2 for some positive integer n ",
         "(minimum 3), but has length ", ms_len, ".")
  }
  n_sq   <- ms_len - 2L
  n_real <- sqrt(n_sq)
  n      <- as.integer(round(n_real))
  if (abs(n_real - n) > 1e-9 || n < 1L) {
    stop("'model_structure' must have length n^2 + 2 for some positive integer n, ",
         "but ", n_sq, " (= length - 2) is not a positive perfect square.")
  }
  max_lag_val <- model_structure[[ms_len - 1L]]
  if (!checkmate::test_integerish(max_lag_val, lower = 0L, len = 1L,
                                   any.missing = FALSE)) {
    stop("'model_structure[[", ms_len - 1L, "]]' (max_lag) must be a single ",
         "non-negative integer, but got: ", deparse(max_lag_val), ".")
  }
  det_type <- model_structure[[ms_len]]
  if (!isTRUE(det_type == 0L) && !isTRUE(det_type == 1L)) {
    stop("The last element of 'model_structure' must be 0 or 1, but got: ",
         deparse(det_type), ".")
  }

  # Validate anchored_entry ---------------------------------------------------

  if (!checkmate::test_integerish(anchored_entry, len = 2L, any.missing = FALSE)) {
    stop("'anchored_entry' must be a length-2 integer vector c(row, col).")
  }
  anch_row   <- as.integer(anchored_entry[1L])
  anch_col   <- as.integer(anchored_entry[2L])
  if (anch_row < 1L || anch_row > n || anch_col < 1L || anch_col > n) {
    stop("'anchored_entry' (", anch_row, ", ", anch_col, ") is out of bounds ",
         "for a ", n, " x ", n, " matrix.")
  }
  anchored_k <- (anch_col - 1L) * n + anch_row
  if (length(model_structure[[anchored_k]]) == 0L) {
    stop("'anchored_entry' (", anch_row, ", ", anch_col, ") corresponds to a ",
         "zero matrix entry (column-major index ", anchored_k, "). The anchored ",
         "entry must be a non-zero matrix entry.")
  }

  # Build names vector --------------------------------------------------------

  nms <- character(0)

  for (k in seq_len(n_sq)) {
    p_k <- length(model_structure[[k]])
    if (p_k == 0L) next
    is_anchored <- (k == anchored_k)

    # mu_k_1, ..., mu_k_p
    nms <- c(nms, paste0("mu_", k, "_", seq_len(p_k)))

    # sigL_k_1, ..., sigL_k_p
    nms <- c(nms, paste0("sigL_", k, "_", seq_len(p_k)))

    # sigR_k_1, ..., sigR_k_p
    nms <- c(nms, paste0("sigR_", k, "_", seq_len(p_k)))

    # o_mat lower-triangular entries, traversed in column-major order:
    # column j from 1 to p-1, then row i from j+1 to p.
    # This matches the order in which lower.tri() selects elements from a matrix,
    # and therefore matches how vectormath_to_bio_nxn fills the skew-symmetric S.
    if (p_k >= 2L) {
      for (jj in seq_len(p_k - 1L)) {
        for (ii in (jj + 1L):p_k) {
          nms <- c(nms, paste0("o_mat_", k, "_", ii, "_", jj))
        }
      }
    }

    # mmax_k (absent for the anchored entry: fixed at log(1) = 0 on math scale)
    if (!is_anchored) {
      nms <- c(nms, paste0("mmax_", k))
    }
  }

  # Detection-link parameters
  if (det_type == 0L) {
    nms <- c(nms, "pd", "b", "c")
  } else {
    nms <- c(nms, "pd", "alpha", "beta", "gamma")
  }

  nms
}
