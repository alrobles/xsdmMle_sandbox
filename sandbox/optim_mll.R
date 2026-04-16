#' Optimize Multivariate Log-Likelihood for Species Distribution Model
#'
#' Performs repeated numerical optimizations of the xsdm log-likelihood using
#' \pkg{ucminf}. Multiple starting points are generated to reduce sensitivity to
#' local optima. Optionally, optimizations can be run in parallel across starting
#' points using \pkg{future} and \pkg{furrr}.
#'
#' Starting points are constructed from the environmental conditions at observed
#' presences (where \code{occ == 1}) using \code{start_parms()}, then each start
#' is optimized by minimizing the negative log-likelihood returned by
#' \code{loglik_math(..., negative = TRUE)}.
#'
#' @param env_dat A 3D numeric array of environmental time series data with
#'   dimensions \code{(locations) x (time) x (environmental variables)}.
#'   Missing values are not allowed.
#' @param occ A logical or numeric vector indicating presence or absence (1/0).
#'   Must have length equal to \code{dim(env_dat)[1]}.
#' @param mask Optional named numeric vector of fixed parameters on the
#'   math scale. Names must follow \code{make_mask_names(p)} where
#'   \code{p = dim(env_dat)[3]}. Use \code{pd = Inf} (math scale) to fix
#'   \code{pd = 1} on the biological scale (boundary model). Default is \code{NULL}
#'   (all parameters free).
#' @param parallel Logical; if \code{TRUE}, optimizations are distributed across
#'   background R sessions using \pkg{future} + \pkg{furrr}. Defaults to \code{FALSE}.
#' @param numstarts Integer; number of starting points (optimizations) to run.
#'   Defaults to \code{100}.
#'
#' @details
#' The function constructs a table of starting parameters on the math scale via
#' \code{start_parms()}, then runs \code{ucminf::ucminf()} for each start with:
#' \itemize{
#'   \item central-difference gradients (via \code{grad = "central"}),
#'   \item relaxed tolerances for robustness (via \code{grtol = 1e-4} and \code{xtol = 1e-12}),
#'   \item objective \code{loglik_math(..., negative = TRUE)}.
#' }
#'
#' When \code{parallel = TRUE}, each start is optimized in a separate R process.
#' For best portability across machines, it is recommended to avoid nested
#' parallelism (many workers \emph{and} many C++ threads per worker). In practice,
#' this means using \code{num_threads = 1} inside each parallel worker (or an
#' equivalent strategy) while scaling parallelism via the number of workers.
#'
#' @return A tibble with one row per starting point, sorted by decreasing
#'   log-likelihood. Columns include:
#' \itemize{
#'   \item Estimated parameters (math scale; names follow \code{make_mask_names(p)}
#'     restricted to free parameters if \code{mask} is used),
#'   \item \code{value}: the maximized log-likelihood,
#'   \item \code{convergence}: convergence code from \pkg{ucminf},
#'   \item \code{index}: rank of the solution (1 = best).
#' }
#'
#' @note
#' Presence filtering is applied internally to \code{env_dat} (using \code{occ == 1})
#' for building starting-point ranges. Therefore, if there are very few presences,
#' the automatically generated ranges may be unstable.
#'
#' @examples
#' # Example with subset of environmental data and occurrence vector
#' optim_df <- optim_mll(envdat_new_ex[1:5, , ], occExample[1:5], numstarts = 5)
#' optim_df_mask <- optim_mll(envdat_new_ex[1:5, , ],
#'   occExample[1:5],
#'   mask = c(pd = Inf),
#'   numstarts = 5
#' )
#'
#' @seealso \code{\link[ucminf]{ucminf}}, \code{\link[furrr]{future_map}},
#'   \code{\link[future]{plan}}, \code{\link{loglik_math}}, \code{\link{start_parms}}
#' @export
optim_mll <- function(env_dat,
                      occ,
                      mask = NULL,
                      parallel = FALSE, numstarts = 100) {
  # env_dat: must be an array with at least 2 dimensions. We consider:
  # (locations) x (time) for one environmental variable and
  # (locations) x (time) x (environmental variables) for 2 and more dimensions.
  # This prevents passing a vector or 1D array by mistake.

  checkmate::assert_array(env_dat, min.d = 3)
  checkmate::assert(
    checkmate::check_logical(occ, any.missing = FALSE, min.len = 1),
    checkmate::check_integerish(occ,
      lower = 0,
      upper = 1,
      any.missing = FALSE,
      min.len = 1
    ),
    .var.name = "occ"
  )

  # Filter to retain only presences
  env_dat_ex_occ <- env_dat[occ == 1, , ]

  # Get starting parameters to input in optimizer, given environment of occurrence data
  params_table <- start_parms(
    env_dat = env_dat_ex_occ,
    mask = mask,
    num_starts = numstarts
  )
  list_of_pars <- split(
    params_table,
    seq_len(nrow(params_table))
  )
  list_of_pars <- Map(unlist, list_of_pars)

  # Function to generate functions to be used interal to parallelization
  f_gen <- function(env_dat_, occ_) {
    function(params) {
      # minimization with ucminf algorithm.
      # we switch sign with negative = TRUE flag
      suppressWarnings({
        res <- ucminf::ucminf(
          par = params,
          fn = loglik_math,
          env_dat = env_dat_,
          mask = mask,
          occ = occ_,
          negative = TRUE,
          num_threads = RcppParallel::defaultNumThreads(),
          control = list(
            grtol = 1e-4, # Looser gradient tolerance
            xtol = 1e-12, # Looser parameter tolerance
            maxeval = 1000, # More function evaluations
            grad = "central" # Use central differences if analytical grad fails
          ),
          hessian = FALSE
        )
        output <- c(res$par, value = -res$value, convergence = res$convergence)
      })
      output
    }
  }

  # Optimize using ucminf()
  f <- f_gen(env_dat_ = env_dat, occ_ = occ)
  if (parallel) {
    with(future::plan(future.callr::callr), local = TRUE)
    res <- furrr::future_map(list_of_pars, \(x) f(x),
      .options = furrr::furrr_options(seed = NULL),
      .progress = TRUE
    )
  } else {
    res <- purrr::map(list_of_pars, \(x) f(x), .progress = TRUE)
  }

  # Combine results
  res <- purrr::reduce(res, rbind) |>
    as.data.frame() |>
    tibble::as_tibble()

  # Order by negative log-lik
  res <- res[order(res$value, decreasing = TRUE), ]
  res$index <- seq_len(nrow(res))

  return(res)
}
