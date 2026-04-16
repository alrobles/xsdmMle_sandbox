# Source dependencies from ClaudeOutputs/ if not already loaded. -----------

if (!exists("create_vectormath_names_nxn", mode = "function")) {
  source("create_vectormath_names_nxn.R")
}

#' Convert named vector-format math-scale parameters to list-format bio-scale
#' parameters (xsdm nxn model)
#'
#' Accepts a named unconstrained numeric vector of model parameters
#' (math scale), converts it to list-format biological-scale parameters in the
#' format expected by \code{\link{loglik_bio_nxn}}. 
#'
#' @param model_params A named numeric vector of unconstrained (math-scale)
#'   parameters.  The names must be identical to those returned by
#'   \code{create_vectormath_names_nxn(model_structure, anchored_entry)},
#'   though the elements may appear in any order.  No duplicate names are
#'   permitted.  The required names (and therefore the required length) are
#'   determined by \code{model_structure} and \code{anchored_entry}.
#' @param model_structure A list of length \eqn{n^2 + 2} following the same
#'   format and constraints as the \code{model_structure} argument of
#'   \code{\link{loglik_bio_nxn}}.
#' @param anchored_entry A length-2 integer vector \code{c(row, col)}
#'   identifying a matrix entry whose \code{mmax} is fixed at 1 on the
#'   biological scale (\code{log(1) = 0} on the math scale) and is therefore
#'   absent from \code{model_params}.  The entry must correspond to a
#'   non-zero element of \code{model_structure}.
#'
#' @returns A list of length \eqn{n^2 + 1} formatted identically to the
#'   \code{model_params} argument of \code{\link{loglik_bio_nxn}}, with all
#'   parameters on the biological scale.  Transformations applied:
#'   \itemize{
#'     \item \code{mu}: identity
#'     \item \code{sigL}, \code{sigR}, \code{mmax}: \code{exp}
#'     \item \code{o_mat}: the lower-triangular entries of the math-scale
#'       skew-symmetric generator are assembled into a matrix \eqn{S}, and
#'       \code{expm::expm(S)} gives the biological-scale orthogonal matrix
#'       (present only when \eqn{p \ge 2})
#'     \item \code{pd}: \code{expit}
#'     \item \code{b}, \code{alpha}, \code{beta}, \code{gamma}: \code{exp}
#'     \item \code{c}: identity
#'   }
#'
#' @seealso \code{\link{create_vectormath_names_nxn}},
#'   \code{\link{loglik_bio_nxn}}, \code{\link{loglik_math_nxn}}
#'
#' @examples
#' # 1x1 model: single matrix entry (p=1) anchored at [1,1], detection_link.
#' ms_1x1 <- list(c(1L), 0L, 0L)
#' ae_1x1 <- c(1L, 1L)
#' nms    <- create_vectormath_names_nxn(ms_1x1, ae_1x1)
#' mp_1x1 <- setNames(c(0.5, log(1.2), log(0.8), -1.5, log(2), 0.1), nms)
#' bio    <- math_to_bio_nxn(mp_1x1, ms_1x1, ae_1x1)
#' bio[[1]]$mmax   # 1  (anchored: mmax fixed at exp(0) = 1)
#' bio[[1]]$sigL   # exp(log(1.2)) = 1.2
#'
#' @export
math_to_bio_nxn <- function(model_params, model_structure, anchored_entry) {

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

  # Validate model_params -----------------------------------------------------

  expected_nms <- create_vectormath_names_nxn(model_structure, anchored_entry)

  if (!is.numeric(model_params)) {
    stop("'model_params' must be a numeric vector.")
  }
  if (is.null(names(model_params))) {
    stop("'model_params' must have names matching those returned by ",
         "create_vectormath_names_nxn(model_structure, anchored_entry).")
  }
  if (length(model_params) != length(expected_nms)) {
    stop("'model_params' has length ", length(model_params), " but ",
         length(expected_nms), " parameters are required by 'model_structure' ",
         "and 'anchored_entry'.")
  }
  if (anyDuplicated(names(model_params)) != 0L) {
    stop("'model_params' must not have duplicate names.")
  }
  missing_nms <- setdiff(expected_nms, names(model_params))
  extra_nms   <- setdiff(names(model_params), expected_nms)
  if (length(missing_nms) > 0L || length(extra_nms) > 0L) {
    msg <- paste0("'model_params' names must exactly match those returned by ",
                  "create_vectormath_names_nxn(model_structure, anchored_entry).")
    if (length(missing_nms) > 0L)
      msg <- paste0(msg, " Missing: ", paste(missing_nms, collapse = ", "), ".")
    if (length(extra_nms) > 0L)
      msg <- paste0(msg, " Unexpected: ", paste(extra_nms, collapse = ", "), ".")
    stop(msg)
  }

  # Reorder to canonical order (matching create_vectormath_names_nxn output) --

  mp_ord <- model_params[expected_nms]

  # Build bio-scale output list in one pass -----------------------------------
  # Walk mp_ord in canonical order, slot each block into the output list, and
  # apply the math-to-bio transformation immediately.

  out     <- vector("list", n_sq + 1L)
  vec_pos <- 1L

  for (k in seq_len(n_sq)) {
    p_k <- length(model_structure[[k]])
    if (p_k == 0L) {
      out[[k]] <- list()
      next
    }
    is_anchored <- (k == anchored_k)

    # mu (identity)
    mu_k    <- as.numeric(mp_ord[vec_pos:(vec_pos + p_k - 1L)])
    vec_pos <- vec_pos + p_k

    # sigL (exp)
    sigL_k  <- exp(as.numeric(mp_ord[vec_pos:(vec_pos + p_k - 1L)]))
    vec_pos <- vec_pos + p_k

    # sigR (exp)
    sigR_k  <- exp(as.numeric(mp_ord[vec_pos:(vec_pos + p_k - 1L)]))
    vec_pos <- vec_pos + p_k

    # o_mat: lower-tri of skew-symmetric S → expm(S) (only when p >= 2)
    if (p_k >= 2L) {
      n_otri  <- (p_k * (p_k - 1L)) %/% 2L
      o_tri   <- as.numeric(mp_ord[vec_pos:(vec_pos + n_otri - 1L)])
      vec_pos <- vec_pos + n_otri
      S               <- matrix(0, p_k, p_k)
      S[lower.tri(S)] <- o_tri
      S               <- S - t(S)   # enforce skew-symmetry
      o_mat_k         <- expm::expm(S)
    }

    # mmax: anchored entry fixed at exp(0) = 1; others: exp(math scale)
    if (is_anchored) {
      mmax_k <- 1.0
    } else {
      mmax_k  <- exp(as.numeric(mp_ord[vec_pos]))
      vec_pos <- vec_pos + 1L
    }

    if (p_k == 1L) {
      out[[k]] <- list(mu = mu_k, sigL = sigL_k, sigR = sigR_k, mmax = mmax_k)
    } else {
      out[[k]] <- list(mu = mu_k, sigL = sigL_k, sigR = sigR_k,
                       o_mat = o_mat_k, mmax = mmax_k)
    }
  }

  # Detection-link parameters
  if (det_type == 0L) {
    out[[n_sq + 1L]] <- list(
      pd = expit(as.numeric(mp_ord[vec_pos])),
      b  = exp(as.numeric(mp_ord[vec_pos + 1L])),
      c  = as.numeric(mp_ord[vec_pos + 2L])
    )
  } else {
    out[[n_sq + 1L]] <- list(
      pd    = expit(as.numeric(mp_ord[vec_pos])),
      alpha = exp(as.numeric(mp_ord[vec_pos + 1L])),
      beta  = exp(as.numeric(mp_ord[vec_pos + 2L])),
      gamma = exp(as.numeric(mp_ord[vec_pos + 3L]))
    )
  }

  out
}
