#' Create a complete parameter vector with canonical names (no NAs allowed)
#'
#' Builds the full parameter vector for `loglik_math` using canonical names from
#' `make_mask_names(p)` via `create_mask(mask = mask_vector, p)`. The output
#' **always contains all canonical names** (length = `numparms(p)`). `mask_vector`
#' is applied first (optional), then `param_vector` overrides (required).
#' The final vector must have **no NA values**; if any entry remains `NA`, the
#' function throws an error listing which names are missing.
#'
#' @param param_vector Namcreate_param_vector_maskeded numeric vector (**required**). Names must be a subset
#'   of the canonical names returned by `create_mask(mask = NULL, p)`. Values in
#'   `param_vector` override those set by `mask_vector`.
#' @param mask_vector Named numeric vector (optional). Names must be canonical and
#'   are applied before `param_vector`.
#' @param p Positive count: number of environmental variables. Determines canonical
#'   names and total length via `make_mask_names(p)` / `numparms(p)`.
#'
#' @return A named numeric vector of length `numparms(p)` with **no NA** entries and
#'   canonical names in the documented order.
#'
#' @details
#' Canonical names follow `loglik_math` conventions:
#' - `mu1 .. mup`
#' - `sigltil1 .. sigltilp`
#' - `sigrtil1 .. sigrtilp`
#' - `ctil`, `pd`
#' - `o_par1 .. o_parq` where `q = (p^2 - p) / 2`
#'
#' `create_mask(mask = mask_vector, p)` returns the full skeleton (all `NA_real_`
#' initially), optionally overlaying `mask_vector`. This function overlays
#' `param_vector` and ensures **all entries are filled** (no `NA`s remain).
#'
#' @seealso [make_mask_names()], [create_mask()], and `loglik_math` (Details).
#'
#' @examples
#' ## --- p = 1 ---
#' p1 <- 1
#' # Canonical names typically: mu1, sigltil1, sigrtil1, ctil, pd
#' pv1   <- c(sigltil1 = 1.0, sigrtil1 = 2.0, ctil = 0.2)  # fills remaining slots
#' mask1 <- c(mu1 = -1, pd = 0.5)
#' out1  <- create_param_vector_masked(param_vector = pv1, mask_vector = mask1, p = p1)
#'
#' ## --- p = 2 (includes o_par1) ---
#' p2 <- 2
#' pv2   <- c(sigltil1 = 1.0, sigltil2 = 1.1, sigrtil1 = 2.0, sigrtil2 = 2.2,
#'            ctil = 0.3, o_par1 = 0.0)
#' mask2 <- c(mu1 = 0.1, mu2 = 0.2, pd = 0.05)
#' out2  <- create_param_vector_masked(param_vector = pv2, mask_vector = mask2, p = p2)
#'
#' ## --- p = 3 (includes o_par1..3) ---
#' p3 <- 3
#' pv3   <- c(sigltil1 = 1.0, sigltil2 = 1.1, sigltil3 = 1.2,
#'            sigrtil1 = 2.0, sigrtil2 = 2.1, sigrtil3 = 2.2,
#'            ctil = 0.4, o_par1 = -0.2, o_par2 = 0.0, o_par3 = 0.15)
#' mask3 <- c(mu1 = 0.1, mu2 = 0.2, mu3 = 0.3, pd = 0.01)
#' out3  <- create_param_vector_masked(param_vector = pv3, mask_vector = mask3, p = p3)
#' @export

create_param_vector_masked <- function(param_vector, mask_vector = NULL, p) {
  checkmate::assert_count(p, positive = TRUE)
  
  # Build full canonical skeleton (with mask applied first)
  out <- create_mask(mask = mask_vector, p = p)
  allowed_names <- names(out)
  if (is.null(allowed_names)) {
    stop("`create_mask(mask = NULL, p)` must return a named vector; names are canonical.")
  }
  
  # Validate param_vector (required)
  if (is.null(param_vector)) {
    stop("`param_vector` must not be NULL.")
  }
  checkmate::assert_numeric(param_vector, any.missing = FALSE, names = "named")
  bad_pv <- setdiff(names(param_vector), allowed_names)
  if (length(bad_pv) > 0) {
    stop("Unexpected name(s) in `param_vector`: ", paste(bad_pv, collapse = ", "),
         ". Allowed: ", paste(allowed_names, collapse = ", "), ".")
  }
  
  # Validate mask_vector when present and enforce disjointness
  if (!is.null(mask_vector)) {
    checkmate::assert_numeric(mask_vector, any.missing = FALSE, names = "named")
    bad_mask <- setdiff(names(mask_vector), allowed_names)
    if (length(bad_mask) > 0) {
      stop("Unexpected name(s) in `mask_vector`: ", paste(bad_mask, collapse = ", "),
           ". Allowed: ", paste(allowed_names, collapse = ", "), ".")
    }
    overlap <- intersect(names(param_vector), names(mask_vector))
    if (length(overlap) > 0) {
      stop(
        "`param_vector` and `mask_vector` must be complementary (disjoint). ",
        "Overlapping names: ", paste(overlap, collapse = ", "), "."
      )
    }
  }
  
  # Overlay param_vector (no overlaps with mask_vector at this point)
  out[names(param_vector)] <- param_vector
  
  # Final check: ensure no NA remains
  if (anyNA(out)) {
    missing_names <- names(out)[is.na(out)]
    stop(
      "The final parameter vector contains NA values for: ",
      paste(missing_names, collapse = ", "),
      ". Provide values via `mask_vector` and/or `param_vector` so all positions are filled."
    )
  }
  
  out
}
