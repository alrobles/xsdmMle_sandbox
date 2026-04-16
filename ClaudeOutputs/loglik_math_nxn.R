# Source dependencies from ClaudeOutputs/ if not already loaded. -----------

if (!exists("create_vectormath_names_nxn", mode = "function")) {
  source("create_vectormath_names_nxn.R")
}
if (!exists("math_to_bio_nxn", mode = "function")) {
  source("math_to_bio_nxn.R")
}

#' Log-likelihood for the generalized xsdm n x n model, parameters on the math scale.
#'
#' Wraps \code{\link{loglik_bio_nxn}} by accepting parameters as unconstrained
#' named numeric vectors (the math scale) rather than a list of biological-scale
#' parameters.  A \code{mask} argument allows certain parameters to be fixed at
#' specified math-scale values, enabling boundary models.  This is the function
#' one typically passes to an optimizer to fit the model.
#'
#' @param model_params A named numeric vector of unconstrained (math-scale)
#'   parameters.  The names must be a subset of those returned by
#'   \code{create_vectormath_names_nxn(model_structure, anchored_entry)}.
#'   Together with \code{mask} they must cover every parameter name exactly.
#'   No names may appear in both \code{model_params} and \code{mask}.
#'   All entries of \code{model_params} must be finite.  No duplicate names are 
#'   permitted.
#' @param env_dat Passed to \code{\link{loglik_bio_nxn}} as \code{env_dat}.
#' @param occ Passed to \code{\link{loglik_bio_nxn}} as \code{occ}.
#' @param model_structure Passed to \code{\link{math_to_bio_nxn}} and
#'   \code{\link{loglik_bio_nxn}} as \code{model_structure}.
#' @param anchored_entry Passed to \code{\link{math_to_bio_nxn}} as
#'   \code{anchored_entry}.
#' @param mask Either \code{NULL} (no parameters fixed) or a named numeric
#'   vector whose names are a subset of those returned by
#'   \code{create_vectormath_names_nxn(model_structure, anchored_entry)}.
#'   Any parameter may be fixed via \code{mask}, enabling both boundary models
#'   and profile likelihood computations.  Values may be finite for any
#'   parameter, but infinite (\code{Inf}) values are permitted only for
#'   \code{sigL}, \code{sigR}, and \code{pd} parameters (to support boundary
#'   models in which a niche width is unbounded or detection probability is 1).
#'   Additionally, for any given matrix entry \eqn{k} and within-entry
#'   environmental-variable index \eqn{j}, at most one of \code{sigL_k_j} and
#'   \code{sigR_k_j} may be infinite (having both infinite would make the
#'   annual growth function flat along one axis).  No duplicate names are
#'   permitted.
#' @param negative Logical. If \code{TRUE} (the default) returns the negative of
#'   the log-likelihood instead of the log-likelihood itself, to facilitate
#'   minimization-based optimizers.
#' @param num_threads Number of threads for parallel computation. Defaults to
#'   \code{RcppParallel::defaultNumThreads()}. Passed to
#'   \code{\link{loglik_bio_nxn}}.
#'
#' @returns A single numeric value: the log-likelihood (if \code{negative = FALSE})
#'   or the negative log-likelihood (if \code{negative = TRUE}).
#'
#' @seealso \code{\link{math_to_bio_nxn}}, \code{\link{create_vectormath_names_nxn}},
#'   \code{\link{loglik_bio_nxn}}
#'
#' @export
loglik_math_nxn <- function(model_params,
                             env_dat,
                             occ,
                             model_structure,
                             anchored_entry,
                             mask     = NULL,
                             negative = TRUE,
                             num_threads = RcppParallel::defaultNumThreads()) {

  # 1) Get canonical parameter names (validates model_structure, anchored_entry) ----

  all_nms <- create_vectormath_names_nxn(model_structure, anchored_entry)

  # 2) Handle NULL mask -----------------------------------------------------------

  if (is.null(mask)) {
    mask <- setNames(numeric(0), character(0))
  }

  # 3) Validate model_params ------------------------------------------------------

  if (!is.numeric(model_params)) {
    stop("'model_params' must be a named numeric vector.")
  }
  if (is.null(names(model_params))) {
    stop("'model_params' must have names matching a subset of those returned by ",
         "create_vectormath_names_nxn(model_structure, anchored_entry).")
  }
  if (anyDuplicated(names(model_params)) != 0L) {
    stop("'model_params' must not have duplicate names.")
  }
  if (any(!is.finite(model_params))) {
    stop("All entries of 'model_params' must be finite.")
  }
  extra_mp <- setdiff(names(model_params), all_nms)
  if (length(extra_mp) > 0L) {
    stop("'model_params' contains names not in ",
         "create_vectormath_names_nxn(model_structure, anchored_entry): ",
         paste(extra_mp, collapse = ", "), ".")
  }

  # 4) Validate mask --------------------------------------------------------------

  if (!is.numeric(mask)) {
    stop("'mask' must be a named numeric vector or NULL.")
  }
  if (length(mask) > 0L && is.null(names(mask))) {
    stop("'mask' must have names matching parameter names.")
  }
  if (anyDuplicated(names(mask)) != 0L) {
    stop("'mask' must not have duplicate names.")
  }
  extra_mask_all <- setdiff(names(mask), all_nms)
  if (length(extra_mask_all) > 0L) {
    stop("'mask' contains names not in ",
         "create_vectormath_names_nxn(model_structure, anchored_entry): ",
         paste(extra_mask_all, collapse = ", "), ".")
  }

  # 5) No overlap between model_params and mask -----------------------------------

  overlap <- intersect(names(model_params), names(mask))
  if (length(overlap) > 0L) {
    stop("Names in 'model_params' and 'mask' must not overlap. ",
         "Overlapping names: ", paste(overlap, collapse = ", "), ".")
  }

  # 6) Together must cover all_nms ------------------------------------------------

  missing_nms <- setdiff(all_nms, union(names(model_params), names(mask)))
  if (length(missing_nms) > 0L) {
    stop("The following parameters are absent from both 'model_params' and 'mask': ",
         paste(missing_nms, collapse = ", "), ".")
  }

  # 7) Inf values in mask: only sigL, sigR, pd may be Inf -------------------------
  #    and for any (k, j), at most one of sigL_k_j and sigR_k_j may be Inf.

  inf_mask_nms <- names(mask)[is.infinite(mask)]
  if (length(inf_mask_nms) > 0L) {
    allowed_inf_set <- all_nms[grepl("^sigL_|^sigR_", all_nms) | all_nms == "pd"]
    bad_inf_nms     <- setdiff(inf_mask_nms, allowed_inf_set)
    if (length(bad_inf_nms) > 0L) {
      stop("Infinite values in 'mask' are only allowed for sigL, sigR, and pd ",
           "parameters. Got Inf for: ", paste(bad_inf_nms, collapse = ", "), ".")
    }
    sigL_inf <- inf_mask_nms[grepl("^sigL_", inf_mask_nms)]
    for (nm in sigL_inf) {
      counterpart <- sub("^sigL_", "sigR_", nm)
      if (counterpart %in% inf_mask_nms) {
        stop("'", nm, "' and '", counterpart, "' are both Inf in 'mask'. ",
             "At most one of sigL_k_j and sigR_k_j may be infinite ",
             "for any given (k, j).")
      }
    }
  }

  # 8) Validate negative flag -----------------------------------------------------

  checkmate::assert_flag(negative)

  # 9) Merge model_params and mask into full named vector -------------------------

  combined <- c(model_params, mask)

  # 10) Convert to bio-scale list -------------------------------------------------

  bio_params <- math_to_bio_nxn(combined, model_structure, anchored_entry)

  # 11) Compute log-likelihood ----------------------------------------------------

  ll <- loglik_bio_nxn(env_dat         = env_dat,
                        occ             = occ,
                        model_structure = model_structure,
                        model_params    = bio_params,
                        num_threads     = num_threads)

  # 12) Return (negative) log-likelihood ------------------------------------------

  if (negative) -ll else ll
}
