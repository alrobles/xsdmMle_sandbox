#' Long-term stochastic growth rate and infinitesimal variance for a single
#' location, n x n matrix model, via Tuljapurkar's approximation.
#'
#' Computes the long-term stochastic growth rate (ltsgr) and the infinitesimal
#' variance (iv) for a single location described by a time series of n x n
#' population projection matrices, using Tuljapurkar's approximation (Caswell
#' 2001, p. 397, eqs. 14.65-14.67). Notation follows Caswell (2001), p. 397.
#'
#' @param At A numeric array of dimensions \code{n x n x n_time}. Entry
#'   \code{At[i, j, t]} is the \eqn{(i,j)} entry of the matrix \eqn{M_t} at
#'   time \code{t}. Must not contain missing values. All entries must be
#'   non-negative. The matrix dimension \code{n} must be at least 1.
#' @param max_lag Non-negative integer. Maximum lag \eqn{H} used to
#'   approximate the infinite sum in \eqn{\theta} (Caswell eq. 14.67).
#'   Set to \code{0} for the iid approximation (\eqn{\theta = 0}).
#'   Defaults to \code{min(20, n_time - 3)}. Should be large enough that
#'   \eqn{|\lambda_2/\lambda_1|^H} is negligible. Must be no greater than
#'   \code{n_time - 3}, so that each lagged covariance is estimated from at
#'   least 3 pairs of time steps. Ignored when \code{n = 1}, because
#'   \eqn{\theta = 0} exactly in that case (there is no second eigenvector).
#'
#' @returns A named numeric vector of length 2 with elements:
#'   \describe{
#'     \item{\code{ltsgr}}{The Tuljapurkar approximation to the long-term
#'       stochastic growth rate, \eqn{\log\lambda_s}.}
#'     \item{\code{iv}}{The infinitesimal variance,
#'       \eqn{\mathrm{iv} = \tau^2/\lambda_1^2 - 2\theta/\lambda_1^2}.}
#'   }
#'
#' @details
#' The approximation is
#' \deqn{\log\lambda_s \approx \log\lambda_1 - \frac{\tau^2}{2\lambda_1^2}
#'   + \frac{\theta}{\lambda_1^2},}
#' equivalently written as
#' \deqn{\log\lambda_s \approx \log\lambda_1 - \frac{\mathrm{iv}}{2},}
#' where \eqn{\mathrm{iv} = \tau^2/\lambda_1^2 - 2\theta/\lambda_1^2} is the
#' infinitesimal variance. Here \eqn{\lambda_1} is the dominant eigenvalue of
#' the mean matrix \eqn{\bar{A}}, and \eqn{\tau^2} and \eqn{\theta} are
#' computed from the Kronecker products of the dominant eigenvectors and the
#' lag autocovariance matrices \eqn{C_h = E(D_t \otimes D_{t+h})} with
#' \eqn{D_t = M_t - \bar{A}}.
#'
#' All expectations and autocovariances are estimated empirically from the
#' supplied time series. No distributional assumptions are made. The infinite
#' sum in \eqn{\theta} is truncated at lag \code{max_lag}; the geometric
#' weights \eqn{(\lambda_2/\lambda_1)^{h-1}} decay to zero, so the
#' approximation improves as \code{max_lag} increases.
#'
#' @references
#' Caswell, H. (2001). \emph{Matrix Population Models: Construction, Analysis,
#' and Interpretation}, 2nd ed. Sinauer Associates, Sunderland, MA.
#'
#' @seealso \code{\link{ltsgriv2x2_oneloc}} for the 2x2 specialization;
#'   \code{\link{ltsgriv2x2}} for the multi-location 2x2 version.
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
#' ltsgrivnxn_oneloc(At, max_lag = 5L)
ltsgrivnxn_oneloc <- function(At, max_lag = NULL) {

  # Validate inputs -------------------------------------------------------------

  checkmate::assert_array(At, mode = "numeric", any.missing = FALSE)

  d <- dim(At)
  if (length(d) != 3L || d[1L] != d[2L]) {
    stop("'At' must be a 3-dimensional array with dimensions n x n x n_time ",
         "(square matrices).")
  }
  n <- d[1L]
  if (any(At < 0)) {
    stop("All entries of 'At' must be non-negative.")
  }
  if (all(At == 0)) {
    stop("'At' must not be identically zero.")
  }

  n_time <- d[3L]

  # For n = 1, theta = 0 regardless of lag structure (no second eigenvector
  # exists), so max_lag is irrelevant. Force it to 0 to avoid computing Ch
  # for h > 0, and skip all max_lag validation.
  if (n == 1L) {
    max_lag <- 0L
  } else {
    if (is.null(max_lag)) max_lag <- min(20L, n_time - 3L)
    checkmate::assert_integerish(max_lag, lower = 0L, len = 1L,
                                 any.missing = FALSE)
    max_lag <- as.integer(max_lag)
    if (max_lag > n_time - 3L) {
      stop("'max_lag' (", max_lag, ") must be no greater than n_time - 3 (",
           n_time - 3L, "), so that each lagged covariance is estimated from ",
           "at least 3 pairs of time steps.")
    }
  }

  # Computation (Caswell 2001, p. 397) ------------------------------------------

  nsq <- n^2L

  # Mean matrix and eigen-decomposition
  Abar      <- apply(At, MARGIN = c(1L, 2L), FUN = mean)
  eigeninfo <- eigen(Abar, symmetric = FALSE)
  lambdai   <- eigeninfo$values          # sorted decreasing by magnitude
  wi        <- eigeninfo$vectors         # right eigenvectors (columns)
  vi        <- eigen(t(Abar), symmetric = FALSE)$vectors  # left eigenvectors

  # Rescale so that <wi, vi> = 1 for each i (Caswell, p. 397).
  # Use explicit nrow = n to avoid R's diag() treating a length-1 vector as a
  # size argument rather than a diagonal value (which would happen for n = 1).
  vi <- vi %*% diag(x = 1 / colSums(vi * wi), nrow = n)

  lambda1 <- Re(lambdai[1L])

  if (abs(Im(lambdai[1L])) > 1e-3 || lambda1 <= 1e-3) {
    stop("The dominant eigenvalue of the mean matrix is expected to be real ",
         "and positive, but the computed value is ", lambdai[1L], ". This may ",
         "indicate a degenerate or near-zero mean matrix.")
  }

  # Deviations D_t = M_t - Abar: array n x n x n_time
  Dt <- At - array(Abar, dim = c(n, n, n_time))

  # Lagged autocovariance matrices Ch (n^2 x n^2), for h = 0, ..., max_lag.
  # Ch[,,h+1] = E(D_t %x% D_{t+h}), estimated as mean over t.
  Ch <- array(NA_real_, dim = c(nsq, nsq, max_lag + 1L))
  for (h in 0:max_lag) {
    n_pairs   <- n_time - h
    Dt0       <- Dt[, , 1L:n_pairs, drop = FALSE]
    Dth       <- Dt[, , (h + 1L):n_time, drop = FALSE]
    kronstack <- array(NA_real_, dim = c(nsq, nsq, n_pairs))
    for (counter in seq_len(n_pairs)) {
      kronstack[, , counter] <- kronecker(Dt0[, , counter], Dth[, , counter])
    }
    Ch[, , h + 1L] <- apply(kronstack, MARGIN = c(1L, 2L), FUN = mean)
  }

  # tau^2 (Caswell eq. 14.66)
  tausq <- kronecker(vi[, 1L], vi[, 1L]) %*%
             Ch[, , 1L] %*%
             kronecker(wi[, 1L], wi[, 1L])

  # theta (Caswell eq. 14.67), zero if max_lag == 0 or n == 1.
  # For n = 1 there is no second eigenvalue or eigenvector, so the sum in
  # eq. 14.67 is empty and theta = 0 regardless of max_lag.
  theta <- 0
  if (max_lag >= 1L && n >= 2L) {
    Chsum <- matrix(0, nrow = nsq, ncol = nsq)
    for (h in seq_len(max_lag)) {
      Chsum <- Chsum + (lambdai[2L] / lambda1)^(h - 1L) * Ch[, , h + 1L]
    }
    theta <- kronecker(vi[, 1L], vi[, 2L]) %*%
               Chsum %*%
               kronecker(wi[, 2L], wi[, 1L])
  }

  # Make sure you are getting real quantities to within tolerances
  if ((abs(Im(tausq)) > 1e-3) || (abs(Im(theta)) > 1e-3)) {
    stop("The quantities tau^2 and theta in the ltsgr are expected to be real, ",
         "but the computed values were ", tausq, " and ", theta, ".")
  }

  # Infinitesimal variance and ltsgr (Caswell eq. 14.65)
  iv    <- as.numeric(Re(tausq) / lambda1^2 - 2 * Re(theta) / lambda1^2)
  ltsgr <- as.numeric(log(lambda1) - iv / 2)

  c(ltsgr = ltsgr, iv = iv)
}
