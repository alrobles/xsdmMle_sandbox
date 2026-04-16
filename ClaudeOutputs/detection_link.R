#' Detection link function for the xsdm model.
#'
#' Implements the detection link (eq. 10 of xsdmModel.pdf):
#' \deqn{\frac{p_d}{1 + \exp(-b(\text{ltsgr} - c))}.}
#' Maps a vector of long-term stochastic growth rates to detection
#' probabilities via a scaled logistic curve. The parameter \eqn{p_d} sets the
#' upper asymptote, \eqn{b} controls the steepness, and \eqn{c} is the
#' inflection point on the ltsgr axis.
#'
#' @param ltsgr A numeric vector of long-term stochastic growth rate values.
#'   Must not contain missing values.
#' @param pd A single numeric value. Upper asymptote of the detection
#'   probability. Must satisfy \eqn{0 < p_d \leq 1}.
#' @param b A single numeric value. Steepness of the logistic curve. Must be
#'   strictly positive.
#' @param c A single numeric value. Inflection point on the ltsgr axis.
#'   Unconstrained.
#' @param return_prob Logical scalar (default \code{FALSE}). If \code{FALSE},
#'   the log of the detection probability is returned, computed directly on the
#'   log scale for numerical stability. If \code{TRUE}, the detection
#'   probability itself is returned.
#'
#' @returns A numeric vector of the same length as \code{ltsgr}. If
#'   \code{return_prob = FALSE} (default), the log detection probability at
#'   each ltsgr value. If \code{return_prob = TRUE}, the detection probability.
#'
#' @export
#'
#' @examples
#' ltsgr <- seq(-2, 2, by = 0.5)
#' detection_link(ltsgr, pd = 0.8, b = 2, c = 0)                  # log scale
#' detection_link(ltsgr, pd = 0.8, b = 2, c = 0, return_prob = TRUE)  # probability
detection_link <- function(ltsgr, pd, b, c, return_prob = FALSE) {

  # Validate inputs -------------------------------------------------------------

  checkmate::assert_numeric(ltsgr, any.missing = FALSE)
  checkmate::assert_number(pd, finite = TRUE)
  if (pd <= 0 || pd > 1) {
    stop("'pd' must satisfy 0 < pd <= 1.")
  }
  checkmate::assert_number(b, finite = TRUE)
  if (b <= 0) {
    stop("'b' must be strictly positive.")
  }
  checkmate::assert_number(c, finite = TRUE)
  checkmate::assert_flag(return_prob)

  # Compute log detection probability for numerical stability -------------------
  # log(pd / (1 + exp(-b*(ltsgr - c)))) = log(pd) - log1pexp(-b*(ltsgr - c))

  logp <- log(pd) - log1pexp(-b * (ltsgr - c))
  if (return_prob) exp(logp) else logp
}