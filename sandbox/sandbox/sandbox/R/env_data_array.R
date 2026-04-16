
#' envDataArray
#' Get an array of environmental data from presence-absence points.
#' @param occ Occurrence data frame. Should contain longitude and latitude
#' columns, and names: "name", "longitude", "latitude", "presence".
#' @param env_data List of environmental variables time series stack.
#'
#' @return A 3D array of M points x N time steps x P environmental variables.
#'         Always returns a 3D array (P = length(env_data)).
#'         The first dimension (rows) is returned without dimnames.
#' @export
#'
#' @examples
#' occ <- mus_virtualis[1:5, ]
#' bio1_ts <- terra::unwrap(cmcc_cm_bio1)
#' bio12_ts <- terra::unwrap(cmcc_cm_bio12)
#' env_data <- list(bio1 = bio1_ts)
#' env_data_array(env_data, occ)
env_data_array <- function(env_data, occ = NULL) {
  checkmate::assert_list(env_data, any.missing = FALSE, null.ok = FALSE, min.len = 1)
  checkmate::assert_data_frame(occ, any.missing = FALSE, null.ok = TRUE)
  
  if (!is.null(occ)) {
    # Check occ names
    checkmate::assert_names(
      names(occ),
      must.include = c("name", "longitude", "latitude", "presence")
    )
    pts <- terra::vect(occ, geom = c("longitude", "latitude"))
    
    if (length(env_data) == 1) {
      # Extract M x N matrix, then expand to M x N x 1
      env_data_array <- terra::extract(x = env_data[[1]], y = pts, cell = FALSE, ID = FALSE)
      env_data_array <- as.matrix(env_data_array)
      env_data_array <- array(env_data_array,
                              dim = c(nrow(env_data_array), ncol(env_data_array), 1))
      # Do NOT label first dimension
      dimnames(env_data_array) <- list(
        NULL,
        time = colnames(terra::as.data.frame(env_data[[1]])),
        var  = names(env_data)
      )
    } else {
      # List of M x N matrices per variable
      env_data_array <- Map(f = \(x) {
        terra::extract(x, pts, cell = FALSE, ID = FALSE)
      }, env_data)
      # Name columns as var_k (keeps your style)
      env_data_array <- Map(f = \(x) {
        stats::setNames(x, paste0(names(x)[[1]], "_", seq_len(ncol(x))))
      }, env_data_array)
      # Convert each to matrix
      env_data_array <- Map(f = as.matrix, env_data_array)
      # Combine: simplify2array typically yields N x M x P, so transpose each first
      env_data_array <- Map(f = t, env_data_array)  # now N x M matrices
      env_data_array <- simplify2array(env_data_array)  # N x M x P
      # Permute to M x N x P
      env_data_array <- aperm(env_data_array, c(2, 1, 3))
      # Dimnames (no labels on first dimension)
      first_df <- terra::as.data.frame(env_data[[1]])
      dimnames(env_data_array) <- list(
        NULL,
        time = colnames(first_df),
        var  = names(env_data)
      )
    }
  } else {
    if (length(env_data) == 1) {
      # Full raster to data.frame (cells x layers), then to 3D with P=1
      env_data_array <- terra::as.data.frame(env_data[[1]])
      env_data_array <- as.matrix(env_data_array)            # C x N
      env_data_array <- array(env_data_array,
                              dim = c(nrow(env_data_array), ncol(env_data_array), 1))
      # Do NOT label first dimension
      dimnames(env_data_array) <- list(
        NULL,
        time = colnames(terra::as.data.frame(env_data[[1]])),
        var  = names(env_data)
      )
    } else {
      # Map over variables: each becomes matrix C x N
      env_data_array <- Map(f = \(x) {
        as.matrix(terra::as.data.frame(x))
      }, env_data)
      env_data_array <- Map(f = \(x) {
        stats::setNames(x, paste0(names(x)[[1]], "_", seq_len(ncol(x))))
      }, env_data_array)
      # Transpose each to N x C so simplify2array gives N x C x P
      env_data_array <- Map(f = t, env_data_array)
      env_data_array <- simplify2array(env_data_array)  # N x C x P
      # Permute to C x N x P
      env_data_array <- aperm(env_data_array, c(2, 1, 3))
      # Dimnames (no labels on first dimension)
      first_df <- terra::as.data.frame(env_data[[1]])
      dimnames(env_data_array) <- list(
        NULL,
        time = colnames(first_df),
        var  = names(env_data)
      )
    }
  }
  
  env_data_array
}
