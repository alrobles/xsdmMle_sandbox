
#' envDataArray
#' Get an array of environmental data from presence-absence points or full rasters.
#'
#' @param occ Data frame of occurrences. If provided, must contain columns
#'   `name`, `longitude`, `latitude`, `presence`. The `presence` column is
#'   currently ignored by this function.
#' @param env_data List of time-series environmental rasters (`terra::SpatRaster`).
#'   Each element represents one environmental variable as a stack (N layers),
#'   and all elements must share CRS, extent, resolution, and number of layers.
#'
#' @return A 3D numeric array of dimension M x N x P, where:
#'   M = number of points (rows of `occ`), or number of raster cells if `occ = NULL`;
#'   N = number of time steps (layers);
#'   P = number of environmental variables (`length(env_data)`).
#'   The array is always 3D, even when P = 1. The first dimension (rows) is
#'   returned **without dimnames**; `time` and `var` dimnames are provided.
#' @export
#'
#' @examples
#' \dontrun{
#' occ <- mus_virtualis[1:5, ]
#' bio1_ts <- terra::unwrap(cmcc_cm_bio1)
#' bio12_ts <- terra::unwrap(cmcc_cm_bio12)
#' env_data <- list(bio1 = bio1_ts, bio12 = bio12_ts)
#' arr <- env_data_array_new_v1(env_data, occ)
#' dim(arr) # M x N x P
#' }
env_data_array_new_v1 <- function(env_data, occ = NULL) {
  # ---- validate env_data ----
  checkmate::assert_list(env_data, any.missing = FALSE, null.ok = FALSE, min.len = 1)
  var_names <- names(env_data)
  if (is.null(var_names) || any(var_names == "")) {
    stop("`env_data` must be a named list; each element name is the variable name (e.g., 'bio1').")
  }
  if (!all(vapply(env_data, inherits, logical(1), what = "SpatRaster"))) {
    stop("All elements of `env_data` must be terra::SpatRaster objects.")
  }
  
  # Common properties from the first raster
  r0 <- env_data[[1]]
  n_layers <- terra::nlyr(r0)
  crs0 <- terra::crs(r0)
  ext0 <- terra::ext(r0)
  res0 <- terra::res(r0)
  
  # Check consistency across env_data
  for (i in seq_along(env_data)) {
    ri <- env_data[[i]]
    if (terra::nlyr(ri) != n_layers) stop("All rasters must have the same number of layers (time steps).")
    if (terra::crs(ri) != crs0)      stop("All rasters must have the same CRS.")
    if (!all(terra::ext(ri) == ext0)) stop("All rasters must have the same extent.")
    if (!all(terra::res(ri) == res0)) stop("All rasters must have the same resolution.")
  }
  
  # Prepare time names from layers (use names if present; otherwise t1..tN)
  time_names <- terra::names(r0)
  if (is.null(time_names) || any(time_names == "")) {
    time_names <- paste0("t", seq_len(n_layers))
  }
  
  # ---- build the array by extraction ----
  if (!is.null(occ)) {
    checkmate::assert_data_frame(occ, any.missing = FALSE, null.ok = FALSE)
    checkmate::assert_names(names(occ),
                            must.include = c("name", "longitude", "latitude", "presence")
    )
    
    # Points assumed lon/lat (EPSG:4326); reproject to raster CRS if needed
    pts <- terra::vect(occ, geom = c("longitude", "latitude"), crs = "EPSG:4326")
    if (!is.null(crs0) && crs0 != "") {
      pts <- terra::project(pts, crs0)
    }
    
    M <- nrow(occ); P <- length(env_data); N <- n_layers
    
    mats <- lapply(seq_along(env_data), function(j) {
      x <- env_data[[j]]
      m <- terra::extract(x, pts, cell = FALSE, ID = FALSE)
      m <- as.matrix(m)
      if (ncol(m) != N) {
        stop("Extraction produced an unexpected number of columns for variable '", var_names[j], "'.")
      }
      m
    })
    
    # Assemble into M x N x P; do not label the first dimension
    arr <- array(NA_real_, dim = c(M, N, P),
                 dimnames = list(
                   NULL,                 # <- no row names (sites)
                   time = time_names,
                   var  = var_names
                 ))
    for (j in seq_along(mats)) {
      arr[, , j] <- mats[[j]]
    }
    
  } else {
    mats <- lapply(seq_along(env_data), function(j) {
      x <- env_data[[j]]
      df <- terra::as.data.frame(x)  # C x N
      as.matrix(df)
    })
    C <- nrow(mats[[1]]); P <- length(env_data); N <- n_layers
    
    # Assemble into C x N x P; do not label the first dimension
    arr <- array(NA_real_, dim = c(C, N, P),
                 dimnames = list(
                   NULL,                 # <- no row names (cells)
                   time = time_names,
                   var  = var_names
                 ))
    for (j in seq_along(mats)) {
      arr[, , j] <- mats[[j]]
    }
  }
  
  arr
}
