#' Long-term stochastic growth rate for a single location, 2x2 matrix model,
#' via Tuljapurkar's approximation.
#'
#' Wrapper around \code{\link{ltsgriv2x2_oneloc}} that returns only the
#' long-term stochastic growth rate. See \code{\link{ltsgriv2x2_oneloc}} for
#' full details, including parameter descriptions and references.
#'
#' @inheritParams ltsgriv2x2_oneloc
#'
#' @returns A single numeric value giving the Tuljapurkar approximation to the
#'   ltsgr for the location.
#'
#' @seealso \code{\link{ltsgriv2x2_oneloc}} for the version that also returns
#'   the infinitesimal variance; \code{\link{ltsgr2x2}} for the multi-location
#'   version.
#'
#' @export
#'
#' @examples
#' # Simulate a single location with 100 time steps
#' set.seed(42)
#' n_time <- 100
#' At <- array(NA_real_, dim = c(2, 2, n_time))
#' At[1, 1, ] <- runif(n_time, 0.5, 1.5)  # juvenile fecundity
#' At[1, 2, ] <- runif(n_time, 1.0, 2.0)  # adult fecundity
#' At[2, 1, ] <- runif(n_time, 0.2, 0.6)  # juvenile survival
#' At[2, 2, ] <- runif(n_time, 0.5, 0.9)  # adult survival
#' ltsgr2x2_oneloc(At, max_lag = 5)
ltsgr2x2_oneloc <- function(At, max_lag = NULL) {
  as.numeric(ltsgriv2x2_oneloc(At, max_lag = max_lag)["ltsgr"])
}
