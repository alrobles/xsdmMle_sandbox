#' Tool to help interpret xsdm model parameters
#' 
#' Due to the parameter reduction step which was carried out to eliminate 
#' structural non-identifiability in the xsdm model, parameter interpretation
#' is more difficult. This function helps with that difficulty, displaying 
#' contours for the inferred log growth-environment function. The shapes of these
#' contours are determined by inference, even though their levels are not;
#' and the shapes are generally more informative anyway. See the manual 
#' documents ``The xsdm model" and ``How to fit xsdm models with species 
#' occurrence data using xsdmMle" for additional details.
#' 
#' @param param_list A named list of xsdm model parameters such as returned 
#' by \code{math_to_bio}.
#' @param plot_indices A length-1 or length-2 vector of indices of environmental 
#' variables against which the growth-environment function is to be plotted. If a 
#' length-2 vector is passed, then the first index is for the horizontal axis of 
#' plots and the second is for the vertical. The growth-environment function is 
#' plotted against these one or two environmental variables, where other environmental
#' variables are set equal to the values in \code{param_list$mu}.
#' @param plot_lims A list of the same length as plot_indices, each element a 
#' 2-vector specifying extent for plotting relative to a zero of mu. So an entry
#' of c(-2,2) would plot from 2 units less than mu to 2 units more. 
#' @param ... Passed to \code{plot} (univariate case) or \code{image} (bivariate 
#' case)
#'
#' @returns Nothing, but a plot is generated and sent to the default plotting
#' device. The plot is a contour plot of the growth-environment function if 
#' \code{plot_indices} has length 2, and is a univariate plot, defined up to 
#' multiplication by a scalar, if \code{plot_indices} has length 1.
#' @export
#' 
#' @details The log growth-environment function is determined by inference up to
#' parameter uncertainty and up to an affine transformation of its value, i.e.,
#' g = a*f(e)+b for a>0 could just as well be the growth-environment function as 
#' f(e). Here, e is the environment vector. However, the contours of f and g are 
#' the same (though the levels/labels of the contours of f and g differ). These
#' contours are what are displayed, without labels, by the 
#' \code{interpret_parameters} function. The function displays evenly space (on
#' the log scale) contours. The shapes of these contours contain much of the 
#' interpretive value of the growth-environment function, anyway, since they 
#' display the inferred optimal environment for population growth for the species,
#' as well as showing inferred relative sensitivities of growth to various changes
#' in the environment. See ``The xsdm model" and ``How to fit xsdm models with 
#' species occurrence data using xsdmMle'' for additional details.
#' 
#' @examples
#' interpret_parameters(param_list_example,c(1,2))
#' interpret_parameters(param_list_example,1)
#' 
interpret_parameters <- function(param_list, plot_indices, plot_lims, ...)
{
  # --- error handling for the inputs ---
  
  #check the correct format for param_list
  checkmate::assert_true(is.list(param_list))
  checkmate::assert_true(setequal(names(param_list),
                                  c("mu","sigltil","sigrtil","ctil","pd","o_mat")))
  checkmate::assert_numeric(param_list$mu, finite = TRUE, any.missing = FALSE)
  checkmate::assert_numeric(param_list$sigltil, any.missing = FALSE)
  checkmate::assert_numeric(param_list$sigrtil, any.missing = FALSE)
  checkmate::assert_numeric(param_list$o_mat, finite = TRUE, any.missing = FALSE)
  p <- length(param_list$mu)
  checkmate::assert_true(length(param_list$sigltil)==p)
  checkmate::assert_true(length(param_list$sigrtil)==p)
  checkmate::assert_true(all(dim(param_list$o_mat)==c(p,p)))
  
  #check the right format for plot_indices
  checkmate::assert_numeric(plot_indices, finite = TRUE, any.missing = FALSE)
  checkmate::assert_true(all(plot_indices %in% 1:p))
  checkmate::assert_true(length(plot_indices) %in% c(1,2))
  
  #check the right format for plot_lims
  checkmate::assert_true(is.list(plot_lims))
  checkmate::assert_true(length(plot_lims)==length(plot_indices))
  for(i in 1:length(plot_indices))
  {
    checkmate::assert_numeric(plot_lims[[i]], finite = TRUE, any.missing = FALSE)
    checkmate::assert_true(length(plot_lims[[i]])==2)
    checkmate::assert_true(plot_lims[[i]][1]<plot_lims[[i]][2])
  }
  
  # --- case where you make a univariate plot
  if(length(plot_indices)==1)
  {
    xstart <- param_list$mu[plot_indices[1]]+plot_lims[[1]][1]
    xend <- param_list$mu[plot_indices[1]]+plot_lims[[1]][2]
    x <- seq(from = xstart, to = xend, length.out = 100)
    e_m_mu <- matrix(0,nrow=p,ncol=100) 
    e_m_mu[plot_indices,] <- x-param_list$mu[plot_indices]
    u <- t(param_list$o_mat) %*% e_m_mu
    y <- -apply(FUN=sum,MARGIN=2,
               X=(pmax(u,0)*matrix(1/param_list$sigrtil,nrow=p,ncol=100) + 
                    pmin(u,0)*matrix(1/param_list$sigltil,nrow=p,ncol=100))^2)
    plot(x,y,type="l",xlab=paste("Environmental variable",plot_indices),
         ylab="",yaxt="n",...)
    mtext("Log growth-environment function",side=2,line=1.1)
    abline(v=param_list$mu[plot_indices],lty="dashed")
    #abline(h=0)
  }
  
  # --- case where you make contours ---
  if(length(plot_indices)==2)
  {
    len <- 500
    xstart_1 <- param_list$mu[plot_indices[1]]+plot_lims[[1]][1]
    xend_1 <- param_list$mu[plot_indices[1]]+plot_lims[[1]][2]
    x_1 <- seq(from = xstart_1, to = xend_1, length.out = len)
    xstart_2 <- param_list$mu[plot_indices[2]]+plot_lims[[2]][1]
    xend_2 <- param_list$mu[plot_indices[2]]+plot_lims[[2]][2]
    x_2 <- seq(from = xstart_2, to = xend_2, length.out = len)
    x <- t(expand.grid(x_1,x_2))
    e_m_mu <- matrix(0,nrow=p,ncol=len^2) 
    e_m_mu[plot_indices,] <- x-matrix(param_list$mu[plot_indices],nrow=2,ncol=len^2)
    u <- t(param_list$o_mat) %*% e_m_mu
    y <- -apply(FUN=sum,MARGIN=2,
               X=(pmax(u,0)*matrix(1/param_list$sigrtil,nrow=p,ncol=len^2) + 
                    pmin(u,0)*matrix(1/param_list$sigltil,nrow=p,ncol=len^2))^2)
    image(x_1, x_2, matrix(y,nrow=len,ncol=len), 
          axes = TRUE,
          xlab=paste("Environmental variable",plot_indices[1]),
          ylab=paste("Environmental variable",plot_indices[2]),...)
    points(param_list$mu[plot_indices[1]],param_list$mu[plot_indices[2]],pch=16,col="green",cex=1)
  } 
}