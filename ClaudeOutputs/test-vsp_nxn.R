library(testthat)
library(terra)
library(tibble)
library(xsdmMle)   # provides env_data_array, checkmate, etc.
source("prob_detect_nxn.R")
source("vsp_nxn.R")

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

# A minimal 1x1 model (single matrix entry depending on 1 environmental
# variable, detection_link). Works with any env_layers that has >= 1 element.
make_model_1env <- function() {
  model_structure <- list(
    c(1L),   # entry [1,1] depends on env var 1 only
    0L,      # max_lag
    0L       # det_type: detection_link
  )
  model_params <- list(
    list(mu = 0.0, sigL = 1.0, sigR = 1.0, mmax = 0.8),
    list(pd = 0.9, b = 1.0, c = -1.0)
  )
  list(model_structure = model_structure, model_params = model_params)
}

# A minimal 1x1 model with a single matrix entry depending on 2 environmental
# variables (uses o_mat). Works with env_layers that has >= 2 elements.
make_model_2env <- function() {
  model_structure <- list(
    c(1L, 2L),   # entry [1,1] depends on env vars 1 and 2
    0L,          # max_lag
    0L           # det_type: detection_link
  )
  model_params <- list(
    list(mu    = c(0.0, 0.0),
         sigL  = c(1.0, 1.0),
         sigR  = c(1.0, 1.0),
         o_mat = diag(2),
         mmax  = 0.8),
    list(pd = 0.9, b = 1.0, c = -1.0)
  )
  list(model_structure = model_structure, model_params = model_params)
}

# Create a small named list of SpatRasters: n_vars variables, each a
# (n_side x n_side) grid with n_time layers. All share the same default
# extent, CRS, and grid.
make_env_layers <- function(n_vars = 1L, n_side = 3L, n_time = 20L,
                             seed = 42L) {
  set.seed(seed)
  n_cells <- n_side^2L
  nms     <- paste0("var", seq_len(n_vars))
  layers  <- lapply(seq_len(n_vars), function(i) {
    terra::rast(nrows  = n_side,
                ncols  = n_side,
                nlyr   = n_time,
                vals   = rnorm(n_cells * n_time))
  })
  names(layers) <- nms
  layers
}

# ---------------------------------------------------------------------------
# Test 1: returns tibble with correct structure when return_raster = FALSE
# ---------------------------------------------------------------------------

test_that("vsp_nxn returns tibble with x, y, probs when return_raster = FALSE", {
  env_l <- make_env_layers(n_vars = 1L, n_side = 3L, n_time = 20L)
  mod   <- make_model_1env()

  result <- vsp_nxn(env_l, mod$model_structure, mod$model_params,
                    return_raster = FALSE)

  expect_s3_class(result, "tbl_df")
  expect_true(all(c("x", "y", "probs") %in% colnames(result)))
  expect_equal(nrow(result), terra::ncell(env_l[[1L]]))
})

# ---------------------------------------------------------------------------
# Test 2: returns SpatRaster with correct ncell when return_raster = TRUE
# ---------------------------------------------------------------------------

test_that("vsp_nxn returns SpatRaster with correct ncell when return_raster = TRUE", {
  env_l <- make_env_layers(n_vars = 1L, n_side = 3L, n_time = 20L)
  mod   <- make_model_1env()

  result <- vsp_nxn(env_l, mod$model_structure, mod$model_params,
                    return_raster = TRUE)

  expect_s4_class(result, "SpatRaster")
  expect_equal(terra::ncell(result), terra::ncell(env_l[[1L]]))
  expect_equal(terra::nlyr(result), 1L)
})

# ---------------------------------------------------------------------------
# Test 3: probabilities are in (0, 1]
# ---------------------------------------------------------------------------

test_that("vsp_nxn probabilities are in (0, 1]", {
  env_l <- make_env_layers(n_vars = 1L, n_side = 4L, n_time = 20L)
  mod   <- make_model_1env()

  result <- vsp_nxn(env_l, mod$model_structure, mod$model_params,
                    return_raster = FALSE)

  expect_true(all(result$probs > 0))
  expect_true(all(result$probs <= 1))
})

# ---------------------------------------------------------------------------
# Test 4: result is consistent with manually calling env_data_array +
#         prob_detect_nxn
# ---------------------------------------------------------------------------

test_that("vsp_nxn probs match manual env_data_array + prob_detect_nxn pipeline", {
  env_l <- make_env_layers(n_vars = 2L, n_side = 3L, n_time = 20L)
  mod   <- make_model_2env()

  # vsp_nxn result
  result <- vsp_nxn(env_l, mod$model_structure, mod$model_params,
                    return_raster = FALSE)

  # Manual pipeline
  env_dat     <- env_data_array(env_l)
  probs_manual <- prob_detect_nxn(env_dat, mod$model_structure, mod$model_params,
                                   return_prob = TRUE)

  expect_equal(result$probs, probs_manual, tolerance = 1e-12)
})

# ---------------------------------------------------------------------------
# Test 5: return_raster = TRUE preserves spatial extent and CRS
# ---------------------------------------------------------------------------

test_that("vsp_nxn SpatRaster preserves extent and CRS of env_layers", {
  env_l <- make_env_layers(n_vars = 1L, n_side = 3L, n_time = 20L)
  mod   <- make_model_1env()

  result <- vsp_nxn(env_l, mod$model_structure, mod$model_params,
                    return_raster = TRUE)

  expect_equal(as.vector(terra::ext(result)),
               as.vector(terra::ext(env_l[[1L]])),
               tolerance = 1e-8)
  expect_true(terra::same.crs(result, env_l[[1L]]))
})

# ---------------------------------------------------------------------------
# Test 6: works with 2 environmental variables (2-element env_layers)
# ---------------------------------------------------------------------------

test_that("vsp_nxn works with 2 environmental variables", {
  env_l <- make_env_layers(n_vars = 2L, n_side = 4L, n_time = 20L)
  mod   <- make_model_2env()

  result <- vsp_nxn(env_l, mod$model_structure, mod$model_params,
                    return_raster = FALSE)

  expect_s3_class(result, "tbl_df")
  expect_equal(nrow(result), terra::ncell(env_l[[1L]]))
  expect_true(all(result$probs > 0 & result$probs <= 1))
})

# ---------------------------------------------------------------------------
# Test 7: memory limit exceeded error
# ---------------------------------------------------------------------------

test_that("vsp_nxn errors when memory needed exceeds max_mem_gb", {
  env_l <- make_env_layers(n_vars = 1L, n_side = 3L, n_time = 20L)
  mod   <- make_model_1env()

  # Force a tiny memory limit so even a 3x3x20 raster exceeds it
  expect_error(
    vsp_nxn(env_l, mod$model_structure, mod$model_params,
            return_raster = FALSE, max_mem_gb = 1e-10),
    "exceeds the allowed limit"
  )
})

# ---------------------------------------------------------------------------
# Test 8: max_mem_gb = 0 always errors
# ---------------------------------------------------------------------------

test_that("vsp_nxn errors when max_mem_gb = 0", {
  env_l <- make_env_layers(n_vars = 1L, n_side = 3L, n_time = 20L)
  mod   <- make_model_1env()

  expect_error(
    vsp_nxn(env_l, mod$model_structure, mod$model_params,
            return_raster = FALSE, max_mem_gb = 0),
    "exceeds the allowed limit"
  )
})

# ---------------------------------------------------------------------------
# Input validation tests
# ---------------------------------------------------------------------------

test_that("vsp_nxn errors when env_layers is not a list", {
  mod <- make_model_1env()
  expect_error(
    vsp_nxn("not_a_list", mod$model_structure, mod$model_params,
            return_raster = FALSE),
    "named list"
  )
})

test_that("vsp_nxn errors when env_layers is an unnamed list", {
  env_l <- make_env_layers(n_vars = 1L)
  names(env_l) <- NULL
  mod <- make_model_1env()
  expect_error(
    vsp_nxn(env_l, mod$model_structure, mod$model_params,
            return_raster = FALSE),
    "named list"
  )
})

test_that("vsp_nxn errors when env_layers contains a non-SpatRaster element", {
  env_l <- make_env_layers(n_vars = 1L)
  env_l[["bad"]] <- matrix(1:9, 3, 3)  # not a SpatRaster
  mod <- make_model_1env()
  expect_error(
    vsp_nxn(env_l, mod$model_structure, mod$model_params,
            return_raster = FALSE),
    "SpatRaster"
  )
})

test_that("vsp_nxn errors when env_layers elements have different nrow/ncol", {
  env_l <- make_env_layers(n_vars = 2L, n_side = 3L, n_time = 20L)
  # Replace second element with a raster of different dimensions
  env_l[["var2"]] <- terra::rast(nrows = 4L, ncols = 3L, nlyr = 20L,
                                  vals = rnorm(4L * 3L * 20L))
  mod <- make_model_2env()
  expect_error(
    vsp_nxn(env_l, mod$model_structure, mod$model_params,
            return_raster = FALSE),
    "different grid"
  )
})

test_that("vsp_nxn errors when env_layers elements have different extents", {
  env_l <- make_env_layers(n_vars = 2L, n_side = 3L, n_time = 20L)
  r2    <- terra::rast(nrows = 3L, ncols = 3L, nlyr = 20L,
                       vals  = rnorm(9L * 20L))
  terra::ext(r2) <- c(0, 60, -30, 30)   # different extent
  env_l[["var2"]] <- r2
  mod <- make_model_2env()
  expect_error(
    vsp_nxn(env_l, mod$model_structure, mod$model_params,
            return_raster = FALSE),
    "different spatial extent"
  )
})

test_that("vsp_nxn errors when env_layers elements have different CRS", {
  env_l <- make_env_layers(n_vars = 2L, n_side = 3L, n_time = 20L)
  r2    <- env_l[["var1"]]   # same grid and extent
  terra::crs(r2) <- "EPSG:32632"   # UTM Zone 32N
  env_l[["var2"]] <- r2
  mod <- make_model_2env()
  expect_error(
    vsp_nxn(env_l, mod$model_structure, mod$model_params,
            return_raster = FALSE),
    "different CRS"
  )
})

test_that("vsp_nxn errors when env_layers elements have different nlyr", {
  env_l <- make_env_layers(n_vars = 2L, n_side = 3L, n_time = 20L)
  env_l[["var2"]] <- terra::rast(nrows = 3L, ncols = 3L, nlyr = 25L,
                                  vals  = rnorm(9L * 25L))
  mod <- make_model_2env()
  expect_error(
    vsp_nxn(env_l, mod$model_structure, mod$model_params,
            return_raster = FALSE),
    "same range of times"
  )
})

test_that("vsp_nxn errors when return_raster is not a logical flag", {
  env_l <- make_env_layers(n_vars = 1L)
  mod   <- make_model_1env()
  expect_error(
    vsp_nxn(env_l, mod$model_structure, mod$model_params,
            return_raster = "yes"),
    regexp = "logical"
  )
})

test_that("vsp_nxn errors when return_raster is NA", {
  env_l <- make_env_layers(n_vars = 1L)
  mod   <- make_model_1env()
  expect_error(
    vsp_nxn(env_l, mod$model_structure, mod$model_params,
            return_raster = NA)
  )
})
