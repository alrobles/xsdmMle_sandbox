#' startparms Starting parameters for the optimization.
#' Given a set of ranges of values of environmental variables where the
#' presence of a species occurs,generates a Latin hypercube design
#' for the parameters based on the Sobol' low-discrepancy sequence.
#'
#' @param env_dat The environmental array given the observed occurrences
#' @param mask_vector Either NULL or a named numeric vector Names must be as specified in Details, in the precise order 
#' specified there. The NULL case means all parameters are in param_vector. 
#' Non-null means non-NA parameters in \code{mask_vector} are used and NA parameters 
#' in \code{mask} are filled in with the entries of \code{param_vector}, in order. 
#' So, in particular, the length of \code{param_vector} must equal the number of 
#' NA entries of \code{mask_vector}. The most common case for most applications will be 
#' \code{mask_vector=NULL}. Entries of \code{mask_vector} are interpreted on the math scale.
#' @param quant_vec A vector of quantiles. Are the bounds of the range to create
#' the hypercube
#' @param num_starts The number of samples of the hypercube
#'
#' @returns A data frame with samples for each parameter to optimize
#' @export
#'
#' @examples
#' env_dat <- envdat_new_ex[occExample == 1 , , ]
#' start_parms(env_dat)
#' start_parms(env_dat, mask_vector = c(pd = 1))
start_parms <- function(env_dat,
                        mask_vector = NULL,
                        quant_vec = c(0.1, 0.5, 0.9),
                        num_starts = 100) {
  checkmate::assert_array(env_dat, min.d = 1, null.ok = FALSE)
  checkmate::assert_vector(quant_vec, len = 3, strict = TRUE, null.ok = FALSE)
  checkmate::assert_number(num_starts)

  range_df <- get_range_df(env_dat, quant_vec)
  get_start_parms(range_df, num_starts)
  
  if(is.null(mask_vector)){
    get_start_parms(range_df, num_starts)
  } else {
    diff_names <- setdiff(rownames(range_df), names(mask_vector))
    get_start_parms(range_df[diff_names, ], num_starts)
  }
}
