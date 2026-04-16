
#' Converts parameters from the biological scale to the math (unconstrained) scale
#'
#' Given a list with biological-scale parameters (`mu`, `sigltil`, `sigrtil`, `ctil`,
#' `pd`, `o_mat`), returns a named numeric vector on the math scale, in the
#' canonical order produced by `make_mask_names(p)`:
#' `mu1..mup`, `sigltil1..p`, `sigrtil1..p`, `o_par1..q`, `ctil`, `pd`,
#' where `q = p*(p-1)/2` and `p = length(mu) = nrow(o_mat)`.
#'
#' Transformations:
#' - `mu`      : identity
#' - `sigltil` : `log()`
#' - `sigrtil` : `log()`
#' - `ctil`    : identity
#' - `pd`      : `logit()`
#' - `o_mat`   : lower-triangular parameters recovered via
#'               `extract_orthogonal_matrix_parameters()` (see Details)
#'
#' @param parms_bio A named list with entries: `mu`, `sigltil`, `sigrtil`,
#'   `ctil`, `pd`, `o_mat`.
#'
#' @returns A named numeric vector on the math scale, ordered per
#'   `make_mask_names(p)`.
#'
#' @details
#' The `o_mat` entries are mapped to a vector via the principal matrix
#' logarithm: if `o_mat = expm(S)` with real skew-symmetric `S`, then the math
#' parameters for `o_par` are the strictly lower-triangular elements of `S`.
#' For `p = 1`, there are no `o_par` entries.
#'
#' @seealso [math_to_bio()], [make_mask_names()], [build_orthogonal_matrix()]
#' @export
#' @examples
#' ## --- p = 1 (no o_par entries) ---
#' mu1 <- 10
#' sigltil1 <- 1.2
#' sigrtil1 <- 0.8
#' bio1 <- list(
#'   mu      = c(mu1),
#'   sigltil = c(sigltil1),
#'   sigrtil = c(sigrtil1),
#'   ctil    = 0.3,
#'   pd      = 0.85,
#'   o_mat   = matrix(1, 1, 1)  # 1x1 orthogonal
#' )
#' math1 <- bio_to_math(bio1)
#' # Canonical names
#' names(math1)
#' # Back to biological scale
#' bio1_rt <- math_to_bio(math1)
#' all.equal(bio1_rt$mu,      bio1$mu)
#' all.equal(bio1_rt$sigltil, bio1$sigltil)
#' all.equal(bio1_rt$sigrtil, bio1$sigrtil)
#' all.equal(bio1_rt$ctil,    bio1$ctil)
#' all.equal(bio1_rt$pd,      bio1$pd)
#'
#' ## --- p = 2 (includes one o_par) ---
#' mu2 <- c(11, 5)
#' sigltil2 <- c(1.1, 1.5)
#' sigrtil2 <- c(1.4, 1.3)
#' ctil2 <- -0.2
#' pd2 <- 0.9
#' o_par2 <- 0.25
#' O2 <- build_orthogonal_matrix(o_par2)
#' bio2 <- list(
#'   mu      = mu2,
#'   sigltil = sigltil2,
#'   sigrtil = sigrtil2,
#'   ctil    = ctil2,
#'   pd      = pd2,
#'   o_mat   = O2
#' )
#' math2 <- bio_to_math(bio2)
#' # check canonical name order produced by make_mask_names(2)
#' identical(names(math2), names(make_mask_names(2)))
bio_to_math <- function(parms_bio) {
  # --- check name assertions   ---
  checkmate::assert_list(parms_bio, names = "unique", any.missing = FALSE)
  req <- c("mu", "sigltil", "sigrtil", "ctil", "pd", "o_mat")
  if (!all(req %in% names(parms_bio))) {
    stop("parms_bio must contain: ", paste(req, collapse = ", "), ".")
  }
  
  mu      <- parms_bio$mu
  sigltil <- parms_bio$sigltil
  sigrtil <- parms_bio$sigrtil
  ctil    <- parms_bio$ctil
  pd      <- parms_bio$pd
  o_mat   <- parms_bio$o_mat
  
  checkmate::assert_numeric(mu,      any.missing = FALSE, min.len = 1)
  checkmate::assert_numeric(sigltil, any.missing = FALSE, len = length(mu), lower = 0)
  checkmate::assert_numeric(sigrtil, any.missing = FALSE, len = length(mu), lower = 0)
  checkmate::assert_numeric(ctil,    any.missing = FALSE, len = 1)
  checkmate::assert_numeric(pd,      any.missing = FALSE, len = 1)
  checkmate::assert_matrix(o_mat,    mode = "numeric", any.missing = FALSE,
                           nrows = length(mu), ncols = length(mu))
  
  p <- length(mu)
  q <- p * (p - 1L) / 2L
  
  # --- Transformaciones a escala math ---
  mu_math      <- as.numeric(mu)
  sigltil_math <- log(as.numeric(sigltil))
  sigrtil_math <- log(as.numeric(sigrtil))
  ctil_math    <- as.numeric(ctil)
  pd_math      <- logit(as.numeric(pd))  # tu logit ya valida (NaN fuera de (0,1))
  
  # o_par desde la matriz ortogonal (robusto incluso en ángulos ~pi)
  o_par_math <- if (p == 1L) {
    numeric(0)
  } else {
    extract_orthogonal_matrix_parameters(o_mat)
  }
  
  # --- Construir vector en orden canónico ---
  out <- make_mask_names(p)  # vector de NA con nombres en orden
  # Rellenar mu
  out[grep("^mu\\d+$",       names(out))] <- mu_math
  # Rellenar sigltil
  out[grep("^sigltil\\d+$",  names(out))] <- sigltil_math
  # Rellenar sigrtil
  out[grep("^sigrtil\\d+$",  names(out))] <- sigrtil_math
  # ctil y pd
  out["ctil"] <- ctil_math
  out["pd"]   <- pd_math
  # o_par (si hay)
  if (q > 0L) {
    o_inds <- grep("^o_par\\d+$", names(out))
    if (length(o_par_math) != length(o_inds)) {
      stop("Length mismatch: extracted o_par has length ", length(o_par_math),
           " but expected ", length(o_inds), ".")
    }
    out[o_inds] <- o_par_math
  }
  
  
  if (anyNA(out)) {
    miss <- names(out)[is.na(out)]
    stop(sprintf("bio_to_math produced NA values for: %s.", paste(miss, collapse = ", ")))
  }
  
  out
}