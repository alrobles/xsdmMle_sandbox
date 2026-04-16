#' Converts parameters from the math scale to the biological scale
#'
#' @param param_vector A vector of unconstrained numeric values. In a case
#' where \code{p} environmental variables are used, i.e., \code{dim(env_dat)[3]} 
#' is \code{p} for the \code{env_dat} argument of the \code{loglik_math} or 
#' \code{loglik_bio} functions, this argument must have length 
#' \code{3*p+(p^2-p)/2+2}.
#' 
#' @returns A named list of parameters to pass to the loglik_bio function.
#' Names are mu, sigltil, sigrtil, o_mat, ctil, pd.
#' @export
#'
#' @examples
#' math_to_bio(param_table_example[1, ])
math_to_bio <- function(param_vector) {
  o_par <- param_vector[grep("o_par", names(param_vector))] |> as.numeric()
  param_list <- list(
    mu = param_vector[grep("mu", names(param_vector))] |>
      as.numeric(),
    sigltil = param_vector[grep("sigltil", names(param_vector))] |>
      exp() |>
      as.numeric(),
    sigrtil = param_vector[grep("sigrtil", names(param_vector))] |>
      exp() |>
      as.numeric(),
    ctil = param_vector[grep("ctil", names(param_vector))] |>
      as.numeric(),
    pd = param_vector[grep("pd", names(param_vector))] |>
      as.numeric() |>
      expit(),
    o_mat = build_orthogonal_matrix(o_par)
  )
  param_list
}
