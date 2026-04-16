#' Function to facilitate the creation of the argument \code{mask} to the function
#' \code{loglik_math}
#' 
#' The argument \code{mask} to the function \code{loglik_math} is required to 
#' follow some very specific conventions in order to reduce the risk of errors
#' coming from mismatched arguments. This function facilitates the creation of
#' such vectors.
#' 
#' @param p The number of environmental variables being used, i.e., 
#' \code{dim(env_dat)[3]} for the \code{env_dat} argument of the \code{loglik_math}
#' function
#' 
#' @returns A named numeric vector full of NAs, with the names generated according 
#' to the conventions in Details of the function \code{loglik_math}. See also Details
#' below.
#' @export 
#' 
#' @details
#' The output has length \code{3*p+(p^2-p)/2+2}. The names of the entries are
#' \code{mu1}, \code{mu2}, \ldots, \code{mup}, \code{sigltil1}, \code{sigltil2}, 
#' \ldots, \code{sigltilp}, \code{sigrtil1}, \code{sigrtil2}, \ldots, 
#' \code{sigrtilp}, \code{o_mati} for \code{i} ranging from 1 to \code{(p^2-p)/2}, 
#' \code{ctil}, and \code{pd}. All entries are NA.
#' 
#' @examples
#' #Angel, I am leaving these for you to fill in, please
#' make_mask_names()   
make_mask_names = function(p){
  #Angel to please fill in this function and write tests for it, too
}

  #' #' Function to facilitate the creation of the argument \code{mask} to the function
  #' #' \code{loglik_math}
  #' #' 
  #' #' The argument \code{mask} to the function \code{loglik_math} is required to 
  #' #' follow some very specific conventions in order to reduce the risk of errors
  #' #' coming from mismatched arguments. This function facilitates the creation of
  #' #' such vectors.
  #' #' 
  #' #' @param p The number of environmental variables being used, i.e., 
  #' #' \code{dim(env_dat)[3]} for the \code{env_dat} argument of the \code{loglik_math}
  #' #' function
  #' #' 
  #' #' @returns A named numeric vector full of NAs, with the names generated according 
  #' #' to the conventions in Details of the function \code{loglik_math}. See also Details
  #' #' below.
  #' #' @export 
  #' #' 
  #' #' @details
  #' #' The output has length \code{3*p+(p^2-p)/2+2}. The names of the entries are
  #' #' \code{mu1}, \code{mu2}, \ldots, \code{mup}, \code{sigltil1}, \code{sigltil2}, 
  #' #' \ldots, \code{sigltilp}, \code{sigrtil1}, \code{sigrtil2}, \ldots, 
  #' #' \code{sigrtilp}, \code{o_mati} for \code{i} ranging from 1 to \code{(p^2-p)/2}, 
  #' #' \code{ctil}, and \code{pd}. All entries are NA.
  #' #' 
  #' make_mask_names <- function(p) {
  #'   
  #'   q <- (p^2 - p) / 2
  #'   
  #'   # Build names in desired order directly
  #'   names_order <- c(
  #'     paste0("mu", 1:p),
  #'     paste0("sigltil", 1:p),
  #'     paste0("sigrtil", 1:p),
  #'     "ctil",
  #'     "pd",
  #'     paste0("o_par", 1:q)
  #'   )
  #'   
  #'   # Create empty tibble with columns in correct order
  #'   ranges <- tibble::as_tibble_row(setNames(rep(NA_real_, length(names_order)), names_order))
  #'   
  #'   ranges
  #' }
