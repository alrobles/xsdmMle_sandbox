# Source dependencies from ClaudeOutputs/ if not already loaded. -----------

if (!exists("prob_detect_nxn", mode = "function")) {
  source("prob_detect_nxn.R")
}

#' Generate a virtual species probability map (n x n xsdm model)
#'
#' Creates a per-location probability-of-detection map for a virtual species
#' whose population dynamics follow the generalized xsdm model with an n x n
#' stochastic matrix and Tuljapurkar's approximation for the long-term
#' stochastic growth rate.
#'
#' @param env_layers A named list of multi-layer time-series \code{SpatRaster}
#'   objects (e.g., bioclimatic variables). Each element must be a
#'   \code{SpatRaster} with one layer per time step. All elements must share
#'   the same grid (number of rows and columns), spatial extent, coordinate
#'   reference system, and number of layers (time steps). The number of list
#'   elements determines the number of environmental variables (\code{n_env});
#'   list element \code{k} is environmental variable \code{k}, used by any
#'   matrix entry whose \code{model_structure} index vector contains \code{k}.
#' @param model_structure Same format as expected by \code{loglik_bio_nxn} and
#'   \code{prob_detect_nxn}: a list of length \eqn{n^2 + 2}. The first
#'   \eqn{n^2} elements are integer vectors of environmental variable indices
#'   (into \code{1:length(env_layers)}). The second-to-last element is
#'   \code{max_lag} and the last element is the detection type (0 or 1).
#' @param model_params Same format as expected by \code{loglik_bio_nxn} and
#'   \code{prob_detect_nxn}: a list of length \eqn{n^2 + 1}.
#' @param return_raster Logical. If \code{TRUE}, returns a single-layer
#'   \code{SpatRaster} with detection probabilities on the same grid and with
#'   the same CRS as \code{env_layers[[1]]}. If \code{FALSE}, returns a tibble
#'   with columns \code{x}, \code{y}, and \code{probs}.
#' @param max_mem_gb Optional numeric scalar. If supplied, overrides the
#'   automatic memory limit (in gigabytes) used to guard against loading rasters
#'   that are too large. Defaults to \code{NULL} (auto-detect: minimum of 5 GB
#'   and half the available system RAM). Currently no support for rasters which
#'   are too large to all be loaded into memory simultaneously.
#'
#' @return A \code{SpatRaster} (if \code{return_raster = TRUE}) or a tibble
#'   with columns \code{x}, \code{y}, and \code{probs} (if
#'   \code{return_raster = FALSE}).
#'
#' @seealso \code{\link{prob_detect_nxn}}, \code{\link{loglik_bio_nxn}},
#'   \code{\link{env_data_array}}
#'
#' @export
vsp_nxn <- function(env_layers,
                    model_structure,
                    model_params,
                    return_raster,
                    max_mem_gb = NULL) {

  # Check required packages -------------------------------------------------

  if (!requireNamespace("terra", quietly = TRUE)) {
    stop("Package 'terra' is required. Install with install.packages('terra').")
  }
  if (!requireNamespace("tibble", quietly = TRUE)) {
    stop("Package 'tibble' is required. Install with install.packages('tibble').")
  }

  # Validate env_layers -----------------------------------------------------

  if (!is.list(env_layers)) {
    stop("'env_layers' must be a named list of SpatRaster objects.")
  }
  if (length(env_layers) < 1L) {
    stop("'env_layers' must contain at least one element.")
  }
  nm <- names(env_layers)
  if (is.null(nm) || any(is.na(nm)) || any(nchar(nm) == 0L)) {
    stop("'env_layers' must be a named list: every element must have a ",
         "non-empty name of the environmental variable stored there.")
  }
  for (i in seq_along(env_layers)) {
    if (!inherits(env_layers[[i]], "SpatRaster")) {
      stop("'env_layers[[", i, "]]' (\"", nm[i], "\") must be a SpatRaster ",
           "object, but got an object of class ",
           paste(class(env_layers[[i]]), collapse = ", "), ".")
    }
  }

  # All rasters must share the same grid, extent, CRS, and time length.
  ref       <- env_layers[[1L]]
  ref_nrow  <- terra::nrow(ref)
  ref_ncol  <- terra::ncol(ref)
  ref_ext   <- as.vector(terra::ext(ref))
  ref_nlyr  <- terra::nlyr(ref)

  for (i in seq_along(env_layers)[-1L]) {
    r <- env_layers[[i]]
    if (terra::nrow(r) != ref_nrow || terra::ncol(r) != ref_ncol) {
      stop("'env_layers[[", i, "]]' (\"", nm[i], "\") has a different grid ",
           "(nrow=", terra::nrow(r), ", ncol=", terra::ncol(r), ") from ",
           "'env_layers[[1]]' (nrow=", ref_nrow, ", ncol=", ref_ncol, "). ",
           "All rasters must be on the same grid.")
    }
    if (!isTRUE(all.equal(as.vector(terra::ext(r)), ref_ext,
                          tolerance = .Machine$double.eps^0.5))) {
      stop("'env_layers[[", i, "]]' (\"", nm[i], "\") has a different spatial ",
           "extent from 'env_layers[[1]]'. All rasters must share the same ",
           "spatial extent.")
    }
    if (!terra::same.crs(r, ref)) {
      stop("'env_layers[[", i, "]]' (\"", nm[i], "\") has a different CRS from ",
           "'env_layers[[1]]'. All rasters must share the same coordinate ",
           "reference system.")
    }
    if (terra::nlyr(r) != ref_nlyr) {
      stop("'env_layers[[", i, "]]' (\"", nm[i], "\") has ", terra::nlyr(r),
           " layer(s), but 'env_layers[[1]]' has ", ref_nlyr, ". All rasters ",
           "must cover the same range of times (same number of layers).")
    }
  }

  checkmate::assert_flag(return_raster)

  # Memory check ------------------------------------------------------------

  n_loc  <- terra::ncell(ref)
  n_time <- ref_nlyr
  n_env  <- length(env_layers)
  needed_bytes <- n_loc * n_time * n_env * 8.0  # 8 bytes per double

  if (!is.null(max_mem_gb)) {
    checkmate::assert_number(max_mem_gb, lower = 0, finite = TRUE)
    threshold_bytes <- max_mem_gb * 1e9
  } else {
    avail_bytes <- tryCatch({
      mem_lines  <- readLines("/proc/meminfo", warn = FALSE)
      avail_line <- grep("^MemAvailable:", mem_lines, value = TRUE)
      if (length(avail_line) == 0L) stop("MemAvailable not found")
      avail_kb   <- as.numeric(gsub("[^0-9]", "", avail_line[1L]))
      avail_kb * 1024.0
    }, error = function(e) NA_real_)

    if (is.na(avail_bytes)) {
      threshold_bytes <- 5e9  # fall back to 5 GB if RAM cannot be detected
    } else {
      threshold_bytes <- min(5e9, 0.5 * avail_bytes)
    }
  }

  if (needed_bytes > threshold_bytes) {
    stop(sprintf(
      paste0(
        "Reading all SpatRasters into memory would require approximately %.2f GB ",
        "(n_loc=%d, n_time=%d, n_env=%d, 8 bytes/double), which exceeds the ",
        "allowed limit of %.2f GB. ",
        "Reduce the spatial extent, number of time steps, or number of ",
        "environmental variables, or increase the memory limit via max_mem_gb."
      ),
      needed_bytes / 1e9, n_loc, n_time, n_env,
      threshold_bytes / 1e9
    ))
  }

  # Extract environmental data array ----------------------------------------
  # env_data_array(env_layers) with occ = NULL returns an array of dimensions
  # n_loc x n_time x n_env, as required by prob_detect_nxn.

  env_dat <- env_data_array(env_layers)

  # Compute detection probabilities -----------------------------------------

  probs <- prob_detect_nxn(env_dat, model_structure, model_params,
                            return_prob = TRUE)

  # Assemble result ---------------------------------------------------------

  coords  <- terra::crds(ref)
  crs_val <- terra::crs(ref)

  if (!return_raster) {
    tibble::tibble(x = coords[, "x"], y = coords[, "y"], probs = probs)
  } else {
    data.frame(x = coords[, "x"], y = coords[, "y"], probs = probs) |>
      terra::rast(crs = crs_val)
  }
}
