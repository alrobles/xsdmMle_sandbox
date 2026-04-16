#' Long-term stochastic growth rate for 2x2 matrix models via Tuljapurkar's
#' approximation.
#'
#' Wrapper around \code{\link{ltsgriv2x2}} that returns only the long-term
#' stochastic growth rates. See \code{\link{ltsgriv2x2}} for full details,
#' including parameter descriptions and references.
#'
#' @inheritParams ltsgriv2x2
#'
#' @returns A numeric vector of length \code{n_loc} giving the Tuljapurkar
#'   approximation to the ltsgr for each location.
#'
#' @seealso \code{\link{ltsgriv2x2}} for the version that also returns the
#'   infinitesimal variance; \code{\link{ltsgr2x2_oneloc}} for the
#'   single-location version.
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
#' ltsgr2x2(mats, max_lag = 5)
ltsgr2x2 <- function(mats, max_lag = NULL) {
  ltsgriv2x2(mats, max_lag = max_lag)[, "ltsgr"]
}
