#' Long-term stochastic growth rate and infinitesimal variance for 2x2 matrix
#' models via Tuljapurkar's approximation.
#'
#' Computes the long-term stochastic growth rate (ltsgr) and the infinitesimal
#' variance (iv) for a collection of locations, each described by a time series
#' of 2x2 population projection matrices, using Tuljapurkar's approximation
#' (Caswell 2001, p. 397, eqs. 14.65-14.67). Calls
#' \code{\link{ltsgriv2x2_oneloc}} for each location. See that function for
#' full details.
#'
#' @param mats A numeric array of dimensions
#'   \code{n_loc x n_time x 2 x 2}, where \code{n_loc} is the number of
#'   locations and \code{n_time} is the number of time steps. Entry
#'   \code{mats[k, t, i, j]} is the \eqn{(i,j)} entry of the matrix
#'   \eqn{M_t} at location \code{k} and time \code{t}. Must not contain
#'   missing values. All entries must be non-negative.
#' @param max_lag Non-negative integer. Maximum lag \eqn{H} used to
#'   approximate the infinite sum in \eqn{\theta} (Caswell eq. 14.67).
#'   Set to \code{0} for the iid approximation (\eqn{\theta = 0}).
#'   Defaults to \code{min(20, n_time - 3)}. Should be large enough that
#'   \eqn{|\lambda_2/\lambda_1|^H} is negligible. Must be no greater than
#'   \code{n_time - 3}, so that each lagged covariance is estimated from at
#'   least 3 pairs of time steps.
#'
#' @returns A numeric matrix with \code{n_loc} rows and two columns:
#'   \describe{
#'     \item{\code{ltsgr}}{The Tuljapurkar approximation to the long-term
#'       stochastic growth rate for each location.}
#'     \item{\code{iv}}{The infinitesimal variance for each location.}
#'   }
#'
#' @references
#' Caswell, H. (2001). \emph{Matrix Population Models: Construction, Analysis,
#' and Interpretation}, 2nd ed. Sinauer Associates, Sunderland, MA.
#'
#' @seealso \code{\link{ltsgriv2x2_oneloc}} for the single-location version
#'   with full computational details; \code{\link{ltsgr2x2}} for a wrapper
#'   returning only the ltsgr values.
#'
#' @export
#'
#' @examples
#' # Simulate a simple case: 10 locations, 100 time steps
#' set.seed(42)
#' n_loc  <- 10
#' n_time <- 100
#' mats <- array(NA_real_, dim = c(n_loc, n_time, 2, 2))
#' mats[, , 1, 1] <- runif(n_loc * n_time, 0.5, 1.5)  # juvenile fecundity
#' mats[, , 1, 2] <- runif(n_loc * n_time, 1.0, 2.0)  # adult fecundity
#' mats[, , 2, 1] <- runif(n_loc * n_time, 0.2, 0.6)  # juvenile survival
#' mats[, , 2, 2] <- runif(n_loc * n_time, 0.5, 0.9)  # adult survival
#' ltsgriv2x2(mats, max_lag = 5)
ltsgriv2x2 <- function(mats, max_lag = NULL) {

  # Validate inputs -------------------------------------------------------------

  checkmate::assert_array(mats, mode = "numeric", any.missing = FALSE)

  d <- dim(mats)
  if (length(d) != 4L || d[3L] != 2L || d[4L] != 2L) {
    stop("'mats' must be a 4-dimensional array with dimensions ",
         "n_loc x n_time x 2 x 2.")
  }
  if (any(mats < 0)) {
    stop("All entries of 'mats' must be non-negative.")
  }
  if (all(mats == 0)) {
    stop("'mats' must not be identically zero.")
  }

  n_time <- d[2L]
  if (is.null(max_lag)) max_lag <- min(20L, n_time - 3L)
  checkmate::assert_integerish(max_lag, lower = 0L, len = 1L,
                               any.missing = FALSE)
  max_lag <- as.integer(max_lag)

  if (max_lag > n_time - 3L) {
    stop("'max_lag' (", max_lag, ") must be no greater than n_time - 3 (",
         n_time - 3L, "), so that each lagged covariance is estimated from ",
         "at least 3 pairs of time steps.")
  }

  # Compute ltsgr and iv per location -------------------------------------------

  n_loc       <- d[1L]
  result_list <- vector("list", n_loc)
  for (k in seq_len(n_loc)) {
    # Extract time series for this location and reorder to 2 x 2 x n_time for
    # consistency with Caswell notation.
    At             <- aperm(mats[k, , , ], c(2L, 3L, 1L))
    result_list[[k]] <- ltsgriv2x2_oneloc(At, max_lag = max_lag)
  }
  do.call(rbind, result_list)
}
