#' Reasonable ranges for initial conditions for optimizations seeking to maximize
#' the likelihood of the xsdm model
#'
#' Given environmental data, constructs reasonable ranges for each xsdm model
#' parameter within which to select initial conditions for optimization
#'
#' @param env_dat A 3D numeric array of environmental time series data with
#' dimensions \code{(locations) x (time) x (environmental variables)}.
#' Missing values are not allowed. Assumed to pertain only to locations where
#' the species was observed.
#' @param quant_vec A vector of three numbers in increasing order which are
#' between 0 and 1. These help control how wide the bounds of some of the
#' parameters are taken to be, and what the ceter of the reasonable range is
#' taken to be for some parameters. Default c(0.1,0.5,0.9), use a wider range
#' to search from more brioadly distributed initial conditions. See details
#' below.
#'
#' @returns A data.frame with three columns, lower bound, center and upper
#' bound of the range of each parameter within which to select initial
#' conditions for optimization.
#'
#' @details The bounds and center of the search range for a mu parameter are
#' based on the quantiles in quant_vec applied to all observations of that
#' environmental variable, over space and time. The relationship between
#' quanti_vec and the width of the ranges selected for the other parameters
#' varies, but generally wider ranges in quant_vec produce wider ranges for
#' start parameters.
get_range_df <- function(env_dat,
                         quant_vec = c(0.1, 0.5, 0.9)) {
  # Check validity of inputs
  check_env_array(env_dat)
  checkmate::assert_numeric(
    quant_vec,
    any.missing = FALSE,
    finite = TRUE,
    len = 3
  )

  # Strictly between 0 and 1

  checkmate::assert(
    all(quant_vec > 0 & quant_vec < 1),
    msg = "All values in quant_vec must be strictly between 0 and 1 (0 < x < 1)."
  )

  # Strictly increasing (also implies no duplicates)
  checkmate::assert(
    if (all(diff(quant_vec) > 0)) TRUE else "not strictly increasing",
    msg = "quant_vec must be strictly increasing (no ties)."
  )

  # Number of environmental variables
  p <- dim(env_dat)[3]

  # Receptacle for results
  ranges <- data.frame(
    lower =  NA * numeric(num_par(p)),
    center = NA * numeric(num_par(p)),
    upper =  NA * numeric(num_par(p))
  )

  # Number of parameters needed for the orthogonal matrix
  q <- (p^2 - p) / 2

  # Name parameters in the receptacle for results
  if (q != 0) {
    o_inds <- seq_len(q)
    rownames(ranges)[o_inds] <- paste0("o_par", 1:q)
  }
  mu_inds <- (1 + q):(q + p)
  rownames(ranges)[mu_inds] <- paste0("mu", 1:p)
  sigl_inds <- (1 + q + p):(q + 2 * p)
  rownames(ranges)[sigl_inds] <- paste0("sigltil", 1:p)
  sigr_inds <- (1 + q + 2 * p):(q + 3 * p)
  rownames(ranges)[sigr_inds] <- paste0("sigrtil", 1:p)
  pd_inds <- (1 + q + 3 * p):(num_par(p) - 1)
  rownames(ranges)[pd_inds] <- "pd"
  ctil_inds <- num_par(p)
  rownames(ranges)[ctil_inds] <- "ctil"

  # Infer a reasonable range for start guesses for mu, sigltil and sigrtil
  for (counter in 1:p) {
    h <- as.numeric(env_dat[, , counter])

    # get mu range
    ranges[mu_inds[counter], ] <- unname(stats::quantile(h, probs = quant_vec))

    # get sigL range
    mu_center <- ranges[mu_inds[counter], 2]
    h2 <- sqrt(mean((h[h < mu_center] - mu_center)^2))
    fact <- (quant_vec[3] - quant_vec[1]) / .4
    ranges[sigl_inds[counter], ] <- log(c(h2 / fact, h2, fact * h2)) # the log is because we want ranges on the math scale

    # get sig_r range
    h2 <- sqrt(mean((h[h > mu_center] - mu_center)^2))
    ranges[sigr_inds[counter], ] <- log(c(h2 / fact, h2, fact * h2))
  }

  # Start range for orthogonal matrix parameters intended to blanket the space of
  # (special) orthogonal matrices
  if (q != 0) {
    ranges[o_inds, 1] <- -3 * pi
    ranges[o_inds, 2] <- 0
    ranges[o_inds, 3] <- 3 * pi
    o_star <- build_orthogonal_matrix(ranges[o_inds, 2])
  } else if (q == 0) {
    o_star <- build_orthogonal_matrix(entries = NULL)
  }

  # pd parameter
  ranges[pd_inds, ] <- logit(quant_vec)

  # ctil range
  #
  # 1. Evaluate loglik in  central values of all the other parameters
  # 2. Pick the central ctil to be the opposite of the median of those values
  # 2.1 For those central parameters half the probabilities of detection
  # will be < 0.5 and the other half will be > 0.5,
  # 3. Pick the lower and upper ctil based on quantiles of the distribution
  mu_star <- ranges[mu_inds, 2]
  sigl_star <- exp(ranges[sigl_inds, 2])
  sigr_star <- exp(ranges[sigr_inds, 2])
  h_star <- like_neg_ltsgr_cpp(
    env_dat = env_dat,
    mu = mu_star,
    sigltil = sigl_star,
    sigrtil = sigr_star,
    o_mat = o_star
  )
  ranges[ctil_inds, ] <- -stats::quantile(h_star, rev(quant_vec))
  if (q != 0) {
    ranges <- ranges[c(
      mu_inds, sigl_inds, sigr_inds,
      ctil_inds, pd_inds, o_inds
    ), ]
  }

  return(ranges)
}
