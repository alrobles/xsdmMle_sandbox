#' Extract the real-parameter vector from an orthogonal matrix (general k)
#'
#' Computes a skew-symmetric generator S for an orthogonal matrix o_mat, then extracts
#' its strictly lower-triangular entries. This is the inverse of `build_orthogonal_matrix`
#' up to the periodicity of the exponential map.
#'
#' @details
#' The matrix exponential exp: so(k) → SO(k) is surjective but not injective:
#' different skew-symmetric matrices can exponentiate to the same orthogonal matrix.
#' This function returns the unique skew-symmetric matrix S with eigenvalues
#' having imaginary parts in (-pi, pi] (principal logarithm).
#'
#' For matrices with eigenvalues -1 (which happens when o_mat has determinant -1
#' or when a rotation by π occurs in an even-dimensional subspace), the principal
#' logarithm has eigenvalues ±i(pi). For SO(k) matrices, this is fine.
#'
#' @param o_mat A k x k orthogonal matrix. Must satisfy o_mat^T o_mat = I.
#' @returns A numeric vector of length k*(k-1)/2 containing the strictly
#'   lower-triangular entries of the skew-symmetric generator.
#'   Returns NULL for the 1x1 identity matrix.
#'
#' @export
extract_orthogonal_matrix_parameters <- function(o_mat) {
  checkmate::assert_matrix(o_mat, mode = "numeric", any.missing = FALSE)
  
  k   <- nrow(o_mat)
  tol <- 1e-10
  
  # --- k = 1 special case ---
  if (k == 1L) {
    val <- as.numeric(o_mat[1, 1])
    if (abs(val - 1) < tol) return(NULL)
    if (abs(val + 1) < tol) {
      warning("1x1 reflection: returning NULL (no skew-symmetric generator in so(1)).")
      return(NULL)
    }
    stop("1x1 matrix is not orthogonal (must be +1 or -1).")
  }
  
  # Must be square
  if (ncol(o_mat) != k) stop("o_mat must be a square matrix.")
  
  # Orthogonality checks
  I <- diag(k)
  if (!isTRUE(all.equal(t(o_mat) %*% o_mat, I, tolerance = tol)) ||
      !isTRUE(all.equal(o_mat %*% t(o_mat), I, tolerance = tol))) {
    stop("o_mat is not orthogonal within tolerance ", tol)
  }
  
  # Determinant checks
  det_o_mat <- as.numeric(det(o_mat))
  if (abs(det_o_mat + 1) < tol) {
    stop("o_mat has determinant -1 (reflection): no real skew-symmetric S with exp(S) = o_mat.")
  }
  if (abs(det_o_mat - 1) > 1e-6) {
    warning("det(o_mat) deviates from +1 by ", format(abs(det_o_mat - 1)),
            "; results may be sensitive to numerical conditioning.")
  }
  
  
  
  # SPECIAL HANDLING FOR -I (negative identity matrix)
  # For even k: -I has det = 1, so it's in SO(k)
  # The matrix logarithm of -I is complex, but we can return a canonical real representation
  if (isTRUE(all.equal(o_mat, -I, tolerance = tol))) {
    # For even k, return a canonical representation:
    # Block diagonal with 2x2 rotations by pi
    # For k=2: parameter = pi
    # For k=4: parameters = (pi, 0, 0, 0, 0, pi) [block diagonal in (1,2) and
    # (3,4) planes]
    # For general even k: parameters = pi at positions (2,1), (4,3), (6,5), ...
    
    n_params <- k * (k - 1) / 2
    params <- rep(0, n_params)
    
    # Create a matrix to help find indices for lower triangular positions
    idx_mat <- matrix(0, k, k)
    idx_mat[lower.tri(idx_mat)] <- 1:n_params
    
    # Set π for each block diagonal pair (2,1), (4,3), (6,5), ...
    for (i in seq(2, k, by = 2)) {
      params[idx_mat[i, i-1]] <- pi
    }
    
    return(params)
  }
  
  # ---- Principal matrix logarithm path (general k) ----
  S <- expm::logm(o_mat)
  
  # Drop tiny imaginary part if present; guard against NA
  if (is.complex(S)) {
    im_max <- max(abs(Im(S)))
    if (is.finite(im_max) && im_max <= tol) {
      S <- Re(S)
    } else {
      stop("expm::logm returned complex/non-finite values (max Im = ", format(im_max), ").")
    }
  }
  if (!all(is.finite(S))) {
    stop("expm::logm returned non-finite values.")
  }
  
  # Enforce skew-symmetry (NA-safe)
  S_skew <- 0.5 * (S - t(S))
  if (any(abs(S - S_skew) > tol, na.rm = TRUE)) {
    warning("Matrix logarithm not perfectly skew-symmetric; using (S - S^T)/2.")
    S <- S_skew
  } else {
    S <- S_skew
  }
  
  # Extract lower-triangular entries (column-major)
  S[lower.tri(S)]
}
