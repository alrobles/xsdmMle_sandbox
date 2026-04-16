#' Long-term stochastic growth rate for a single location, n x n matrix model,
#' via Tuljapurkar's approximation.
#'
#' Wrapper around \code{\link{ltsgrivnxn_oneloc}} that returns only the
#' long-term stochastic growth rate. See \code{\link{ltsgrivnxn_oneloc}} for
#' full details, including parameter descriptions and references.
#'
#' @inheritParams ltsgrivnxn_oneloc
#'
#' @returns A single numeric value giving the Tuljapurkar approximation to the
#'   ltsgr for the location.
#'
#' @seealso \code{\link{ltsgrivnxn_oneloc}} for the version that also returns
#'   the infinitesimal variance; \code{\link{ltsgrnxn}} for the multi-location
#'   version.
#'
#' @export
#'
#' @examples
#' # Simulate a single location with 100 time steps, 3x3 matrices
#' set.seed(42)
#' n <- 3L
#' n_time <- 100L
#' At <- array(NA_real_, dim = c(n, n, n_time))
#' At[1L, 1L, ] <- runif(n_time, 0.0, 0.5)  # seedling fecundity
#' At[1L, 2L, ] <- runif(n_time, 0.5, 1.5)  # juvenile fecundity
#' At[1L, 3L, ] <- runif(n_time, 1.0, 2.0)  # adult fecundity
#' At[2L, 1L, ] <- runif(n_time, 0.3, 0.7)  # seedling survival
#' At[2L, 2L, ] <- runif(n_time, 0.0, 0.3)  # juvenile stasis
#' At[2L, 3L, ] <- 0                          # no regression
#' At[3L, 1L, ] <- 0                          # no skipping
#' At[3L, 2L, ] <- runif(n_time, 0.2, 0.6)  # juvenile growth
#' At[3L, 3L, ] <- runif(n_time, 0.5, 0.9)  # adult survival
#' ltsgrnxn_oneloc(At, max_lag = 5L)
ltsgrnxn_oneloc <- function(At, max_lag = NULL) {
  as.numeric(ltsgrivnxn_oneloc(At, max_lag = max_lag)["ltsgr"])
}
