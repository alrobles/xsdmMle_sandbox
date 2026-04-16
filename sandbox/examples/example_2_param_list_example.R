#' Example parameter list for the New Mexico virtual species (p = 2)
#'
#' A small list of biological-scale parameters used in examples and tests.
#' Includes the optimal environmental values (`mu`), asymmetric width parameters
#' (`sigltil`, `sigrtil`), detection-link parameters (`ctil`, `pd`), and a
#' 2x2 orthogonal matrix (`o_mat`) defining the rotation in environmental space.
#'
#' @format A named list with the following elements:
#' \describe{
#'   \item{\code{mu}}{Numeric vector of length 2: \code{c(12.5, 7.5)}}
#'   \item{\code{sigltil}}{Numeric vector of length 2: \code{c(0.46, 0.20)}}
#'   \item{\code{sigrtil}}{Numeric vector of length 2: \code{c(0.12, 0.90)}}
#'   \item{\code{ctil}}{Numeric scalar: \code{-21.1}}
#'   \item{\code{pd}}{Numeric scalar in (0,1): \code{0.85}}
#'   \item{\code{o_mat}}{2x2 orthogonal matrix:
#'     \deqn{
#'       \\begin{pmatrix}
#'       -0.07912089 & -0.99686503 \\\\
#'       0.99686503 &  -0.07912089
#'       \\end{pmatrix}
#'     }
#'   }
#' }
#'
#' @details
#' The matrix \code{o_mat} corresponds to a rotation by approximately 1.65 radians
#' (i.e., \code{cos(1.65)} and \code{sin(1.65)} appear in the entries).
#'
#' @examples
#' example_2_param_list_example
#' str(example_2_param_list_example)
"example_2_param_list_example"
