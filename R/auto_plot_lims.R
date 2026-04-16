#' Automatically derive relative plot limits for `interpret_parameters()`
#'
#' Computes variable‑specific plotting limits for use with
#' \code{interpret_parameters()}, based on observed environmental values at
#' presence locations. Limits are expressed relative to the species’ optimal
#' environmental values \code{mu}, i.e., each limit is reported as
#' \code{(abs_limit - mu_i)}.
#'
#' @param env_dat A 3D numeric array of environmental data with dimensions
#'   \code{(locations) x (time) x (variables)}. Must not contain missing values.
#' @param occ Logical or integerish 0/1 vector of presence/absence. Length must
#'   equal the number of locations \code{dim(env_dat)[1]}.
#' @param param_list Named list of parameters such as returned by
#'   \code{math_to_bio()}. Must contain entry \code{mu}.
#' @param indices Integer vector specifying which environmental variables
#'   (columns of \code{mu}) for which limits should be computed. Must be a
#'   subset of \code{1:p}, where \code{p = length(mu)}.
#' @param buffer Numeric scalar. Fraction of the range by which to expand the
#'   computed limits symmetrically. Default \code{0.1}.
#' @param use_quantile Logical. If \code{TRUE}, uses the 1% and 99% quantiles
#'   instead of the minimum and maximum observed values. More robust to
#'   outliers. Default \code{FALSE}.
#'
#' @returns
#' A list of length \code{length(indices)}. Each element is a numeric vector of
#' length 2 containing the lower and upper limits (relative to the corresponding
#' \code{mu[i]}), suitable for use as \code{plot_lims} in
#' \code{interpret_parameters()}.
#'
#' @examples
#' # Example usage:
#' # env_dat <- example_1_env_array
#' # occ     <- example_1_occurrence_df$presence
#' # param_list <- example_1_param_list_example
#' # lims <- auto_plot_lims(env_dat, occ, param_list, indices = c(1, 2))
#' # interpret_parameters(param_list, plot_indices = c(1, 2), plot_lims = lims)
#'
#' @export
auto_plot_lims <- function(env_dat,
                           occ,
                           param_list,
                           indices,
                           buffer = 0.1,
                           use_quantile = FALSE) {
  # ---- Validation (package style: checkmate) ----
  check_env_array(env_dat)
  checkmate::assert(
    checkmate::check_logical(occ, any.missing = FALSE, len = dim(env_dat)[1]),
    checkmate::check_integerish(occ,
      lower = 0, upper = 1,
      any.missing = FALSE, len = dim(env_dat)[1]
    )
  )
  checkmate::assert_list(param_list, any.missing = FALSE)
  checkmate::assert_true("mu" %in% names(param_list))
  mu <- param_list$mu
  checkmate::assert_numeric(mu, any.missing = FALSE)
  p <- length(mu)

  checkmate::assert_integerish(indices,
    lower = 1,
    upper = p,
    any.missing = FALSE
  )

  checkmate::assert_number(buffer, lower = 0)
  checkmate::assert_flag(use_quantile)

  # ---- Subset to presence-only locations ----
  pres_idx <- which(occ == 1)
  if (length(pres_idx) == 0) {
    stop("No presence locations found.")
  }

  env_pres <- env_dat[pres_idx, , indices, drop = FALSE]

  # ---- Compute absolute limits ----
  if (use_quantile) {
    abs_lo <- apply(
      env_pres, 3,
      function(x) stats::quantile(x, probs = 0.01, na.rm = TRUE)
    )
    abs_hi <- apply(
      env_pres, 3,
      function(x) stats::quantile(x, probs = 0.99, na.rm = TRUE)
    )
  } else {
    abs_lo <- apply(env_pres, 3, min, na.rm = TRUE)
    abs_hi <- apply(env_pres, 3, max, na.rm = TRUE)
  }

  # ---- Convert to relative limits around mu ----
  rel_lo <- abs_lo - mu[indices]
  rel_hi <- abs_hi - mu[indices]

  # Add symmetric buffer
  width <- rel_hi - rel_lo
  rel_lo <- rel_lo - buffer * width
  rel_hi <- rel_hi + buffer * width

  # ---- Return as list of two-element vectors ----
  Map(c, rel_lo, rel_hi)
}
