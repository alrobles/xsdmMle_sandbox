#' Long-term stochastic growth rate for n x n matrix models via Tuljapurkar's
#' approximation.
#'
#' Wrapper around \code{\link{ltsgrivnxn}} that returns only the long-term
#' stochastic growth rates. See \code{\link{ltsgrivnxn}} for full details,
#' including parameter descriptions and references.
#'
#' @inheritParams ltsgrivnxn
#'
#' @returns A numeric vector of length \code{n_loc} giving the Tuljapurkar
#'   approximation to the ltsgr for each location.
#'
#' @seealso \code{\link{ltsgrivnxn}} for the version that also returns the
#'   infinitesimal variance; \code{\link{ltsgrnxn_oneloc}} for the
#'   single-location version.
#'
#' @export
#'
#' @examples
#' # Simulate a simple case: 10 locations, 100 time steps, 3x3 matrices
#' set.seed(42)
#' n      <- 3L
#' n_loc  <- 10L
#' n_time <- 100L
#' mats <- array(NA_real_, dim = c(n_loc, n_time, n, n))
#' mats[, , 1L, 1L] <- runif(n_loc * n_time, 0.0, 0.5)  # seedling fecundity
#' mats[, , 1L, 2L] <- runif(n_loc * n_time, 0.5, 1.5)  # juvenile fecundity
#' mats[, , 1L, 3L] <- runif(n_loc * n_time, 1.0, 2.0)  # adult fecundity
#' mats[, , 2L, 1L] <- runif(n_loc * n_time, 0.3, 0.7)  # seedling survival
#' mats[, , 2L, 2L] <- runif(n_loc * n_time, 0.0, 0.3)  # juvenile stasis
#' mats[, , 2L, 3L] <- 0                                  # no regression
#' mats[, , 3L, 1L] <- 0                                  # no skipping
#' mats[, , 3L, 2L] <- runif(n_loc * n_time, 0.2, 0.6)  # juvenile growth
#' mats[, , 3L, 3L] <- runif(n_loc * n_time, 0.5, 0.9)  # adult survival
#' ltsgrnxn(mats, max_lag = 5L)
ltsgrnxn <- function(mats, max_lag = NULL) {
  ltsgrivnxn(mats, max_lag = max_lag)[, "ltsgr"]
}
