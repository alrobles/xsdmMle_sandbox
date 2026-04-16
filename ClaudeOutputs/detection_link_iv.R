#' Detection link function with infinitesimal variance for the xsdm model.
#'
#' Implements the detection link:
#' \deqn{\frac{p_d}{1 + \exp\!\left(-\alpha\frac{\text{ltsgr}}{\text{iv}}
#'   + \beta - \gamma\frac{1}{\text{iv}}\right)}.}
#' Maps vectors of long-term stochastic growth rates and infinitesimal
#' variances to detection probabilities. The parameter \eqn{p_d} sets the
#' upper asymptote, \eqn{\alpha} controls sensitivity to \code{ltsgr/iv},
#' \eqn{\beta} shifts the logistic curve, and \eqn{\gamma} controls
#' sensitivity to \code{1/iv}.
#'
#' @param ltsgr A numeric vector of long-term stochastic growth rate values.
#'   Must not contain missing or non-finite values.
#' @param iv A numeric vector of infinitesimal variance values, the same
#'   length as \code{ltsgr}. All entries must be strictly positive. Must not
#'   contain missing or non-finite values.
#' @param pd A single numeric value. Upper asymptote of the detection
#'   probability. Must satisfy \eqn{0 < p_d \leq 1}.
#' @param alpha A single numeric value. Controls sensitivity to
#'   \code{ltsgr/iv}. Must be strictly positive.
#' @param beta A single numeric value. Shifts the logistic curve. Must be
#'   strictly positive.
#' @param gamma A single numeric value. Controls sensitivity to \code{1/iv}.
#'   Must be strictly positive.
#' @param return_prob Logical scalar (default \code{FALSE}). If \code{FALSE},
#'   the log of the detection probability is returned, computed directly on the
#'   log scale for numerical stability. If \code{TRUE}, the detection
#'   probability itself is returned.
#'
#' @returns A numeric vector of the same length as \code{ltsgr}. If
#'   \code{return_prob = FALSE} (default), the log detection probability at
#'   each (ltsgr, iv) pair. If \code{return_prob = TRUE}, the detection
#'   probability.
#'
#' @export
#'
#' @examples
#' ltsgr <- seq(-2, 2, by = 0.5)
#' iv    <- rep(0.5, length(ltsgr))
#' detection_link_iv(ltsgr, iv, pd = 0.8, alpha = 1, beta = 1, gamma = 0.5)
#' detection_link_iv(ltsgr, iv, pd = 0.8, alpha = 1, beta = 1, gamma = 0.5,
#'                   return_prob = TRUE)
detection_link_iv <- function(ltsgr, iv, pd, alpha, beta, gamma,
                              return_prob = FALSE) {

  # Validate inputs -------------------------------------------------------------

  checkmate::assert_numeric(ltsgr, any.missing = FALSE, finite = TRUE)
  checkmate::assert_numeric(iv, any.missing = FALSE, finite = TRUE,
                            len = length(ltsgr))
  if (any(iv <= 0)) {
    stop("All entries of 'iv' must be strictly positive.")
  }
  checkmate::assert_number(pd, finite = TRUE)
  if (pd <= 0 || pd > 1) {
    stop("'pd' must satisfy 0 < pd <= 1.")
  }
  checkmate::assert_number(alpha, finite = TRUE)
  if (alpha <= 0) {
    stop("'alpha' must be strictly positive.")
  }
  checkmate::assert_number(beta, finite = TRUE)
  if (beta <= 0) {
    stop("'beta' must be strictly positive.")
  }
  checkmate::assert_number(gamma, finite = TRUE)
  if (gamma <= 0) {
    stop("'gamma' must be strictly positive.")
  }
  checkmate::assert_flag(return_prob)

  # Compute log detection probability for numerical stability -------------------
  # log(pd / (1 + exp(x))) = log(pd) - log1pexp(x)
  # where x = -alpha*(ltsgr/iv) + beta - gamma*(1/iv)

  x    <- -alpha * (ltsgr / iv) + beta - gamma * (1 / iv)
  logp <- log(pd) - log1pexp(x)
  if (return_prob) exp(logp) else logp
}