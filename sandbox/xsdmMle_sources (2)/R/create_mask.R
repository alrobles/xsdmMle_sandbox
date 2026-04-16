
#' Create a parameter mask aligned with `make_mask_names()`
#'
#' Constructs a named numeric vector (the *mask*) whose names and length
#' match the canonical schema returned by [make_mask_names()]. Optionally
#' fills selected entries from a user-supplied named vector `mask`.
#'
#' The mask is intended for downstream functions (e.g., `loglik_math`) that
#' expect parameters in a fixed order and with standard names:
#' `mu1..mup`, `sigltil1..sigltilp`, `sigrtil1..sigrtilp`,
#' `o_par1..o_par_q` (where `q = (p^2 - p)/2`), followed by `ctil` and `pd`.
#'
#' @param mask Named numeric vector (default `NULL`).
#'   Names must be a subset of those produced by `make_mask_names(p)`.
#'   Values are inserted into the corresponding positions; all other entries
#'   remain `NA_real_`.
#' @param p Positive integer scalar giving the number of environmental
#'   variables (i.e., `dim(env_dat)[3]`). Must be `>= 1`.
#'
#' @returns A named numeric vector of length `numparms(p)` with names in
#'   canonical order (`mu*`, `sigltil*`, `sigrtil*`, optional `o_par*`,
#'   `ctil`, `pd`). Entries are initialized to `NA_real_` except for those
#'   provided in `mask`.
#'
#' @examples
#' # Empty mask for p = 2 (all NA values)
#' create_mask(p = 2)
#'
#' # Partially filled mask; unspecified entries remain NA
#' create_mask(mask = c(mu1 = 11, sigltil1 = Inf, pd = 1, ctil = -2), p = 2)
#'
#' # p = 1 has no o_par entries
#' create_mask(mask = c(mu1 = 7, pd = 0.5), p = 1)
#'
#' @seealso [make_mask_names()], [numparms()]
#' @export

create_mask <- function(mask = NULL, p = 1) {
  checkmate::assert_count(p, positive = TRUE)
  out <- make_mask_names(p)  # canonical names + NA_real_
  
  if (is.null(mask)) return(out)
  
  checkmate::assert_numeric(mask, any.missing = FALSE, names = "named")
  bad <- setdiff(names(mask), names(out))
  if (length(bad) > 0) {
    stop("Unexpected parameter name(s): ", paste(bad, collapse = ", "),
         ". Allowed names are: ", paste(names(out), collapse = ", "), ".")
  }
  
  out[names(mask)] <- mask
  out
}
