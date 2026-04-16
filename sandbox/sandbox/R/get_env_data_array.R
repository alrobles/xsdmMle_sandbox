
#' envDataArray
#' Get an array of environmental data from presence-absence points.
#' @param occ Occurrence data frame. Should contain longitude and latitude
#' columns, and names: "name", "longitude", "latitude", "presence".
#' @param env_data_list List of environmental variables time series stack.
#'
#' @return A 3D array of M points x N time steps x P environmental variables.
#'         Always returns a 3D array (P = length(env_data_list)).
#'         The first dimension (rows) is returned without dimnames.
#' @export
#'
#' @examples
#' occ <- mus_virtualis[1:5, ]
#' bio1_ts <- terra::unwrap(cmcc_cm_bio1)
#' bio12_ts <- terra::unwrap(cmcc_cm_bio12)
#' env_data_list <- list(bio1 = bio1_ts)
#' get_env_data_array(env_data_list, occ)
get_env_data_array <- function(env_data_list, occ = NULL) {
  checkmate::assert_list(env_data_list, any.missing = FALSE, null.ok = FALSE, min.len = 1)
  checkmate::assert_data_frame(occ, any.missing = FALSE, null.ok = TRUE)
  
  if (!is.null(occ)) {
    # Check occ names
    checkmate::assert_names(
      names(occ),
      must.include = c("name", "longitude", "latitude", "presence")
    )
    pts <- terra::vect(occ, geom = c("longitude", "latitude"))
    
    if (length(env_data_list) == 1) {
      # Extract M x N matrix, then expand to M x N x 1
      get_env_data_array <- terra::extract(x = env_data_list[[1]], y = pts, cell = FALSE, ID = FALSE)
      get_env_data_array <- as.matrix(get_env_data_array)
      get_env_data_array <- array(get_env_data_array,
                              dim = c(nrow(get_env_data_array), ncol(get_env_data_array), 1))
      # Do NOT label first dimension
      dimnames(get_env_data_array) <- list(
        NULL,
        time = colnames(terra::as.data.frame(env_data_list[[1]])),
        var  = names(env_data_list)
      )
    } else {
      # List of M x N matrices per variable
      get_env_data_array <- Map(f = \(x) {
        terra::extract(x, pts, cell = FALSE, ID = FALSE)
      }, env_data_list)
      # Name columns as var_k (keeps your style)
      get_env_data_array <- Map(f = \(x) {
        stats::setNames(x, paste0(names(x)[[1]], "_", seq_len(ncol(x))))
      }, get_env_data_array)
      # Convert each to matrix
      get_env_data_array <- Map(f = as.matrix, get_env_data_array)
      # Combine: simplify2array typically yields N x M x P, so transpose each first
      get_env_data_array <- Map(f = t, get_env_data_array)  # now N x M matrices
      get_env_data_array <- simplify2array(get_env_data_array)  # N x M x P
      # Permute to M x N x P
      get_env_data_array <- aperm(get_env_data_array, c(2, 1, 3))
      # Dimnames (no labels on first dimension)
      first_df <- terra::as.data.frame(env_data_list[[1]])
      dimnames(get_env_data_array) <- list(
        NULL,
        time = colnames(first_df),
        var  = names(env_data_list)
      )
    }
  } else {
    if (length(env_data_list) == 1) {
      # Full raster to data.frame (cells x layers), then to 3D with P=1
      get_env_data_array <- terra::as.data.frame(env_data_list[[1]])
      get_env_data_array <- as.matrix(get_env_data_array)            # C x N
      get_env_data_array <- array(get_env_data_array,
                              dim = c(nrow(get_env_data_array), ncol(get_env_data_array), 1))
      # Do NOT label first dimension
      dimnames(get_env_data_array) <- list(
        NULL,
        time = colnames(terra::as.data.frame(env_data_list[[1]])),
        var  = names(env_data_list)
      )
    } else {
      # Map over variables: each becomes matrix C x N
      get_env_data_array <- Map(f = \(x) {
        as.matrix(terra::as.data.frame(x))
      }, env_data_list)
      get_env_data_array <- Map(f = \(x) {
        stats::setNames(x, paste0(names(x)[[1]], "_", seq_len(ncol(x))))
      }, get_env_data_array)
      # Transpose each to N x C so simplify2array gives N x C x P
      get_env_data_array <- Map(f = t, get_env_data_array)
      get_env_data_array <- simplify2array(get_env_data_array)  # N x C x P
      # Permute to C x N x P
      get_env_data_array <- aperm(get_env_data_array, c(2, 1, 3))
      # Dimnames (no labels on first dimension)
      first_df <- terra::as.data.frame(env_data_list[[1]])
      dimnames(get_env_data_array) <- list(
        NULL,
        time = colnames(first_df),
        var  = names(env_data_list)
      )
    }
  }
  
  get_env_data_array
}
