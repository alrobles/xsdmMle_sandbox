library(xsdmMle)
# This is tests of interpret_parameters.R. These are not unit tests, because
# that function is graphical, so hard to know how one would automate these checks,
# but the point here is to generate some plots and check visually they show what
# they should show for the given parameters.

# the parameters
param_list <- list(
  mu = c(1, 2),
  sigltil = c(1, 3),
  sigrtil = c(2, 1),
  ctil = 1,
  pd = .5,
  o_mat = diag(2)
)

# two univariate plots in each direction
plot_indices <- c(1)
plot_lims <- list(c(-2, 4))
interpret_parameters(param_list, plot_indices, plot_lims)

plot_indices <- c(2)
plot_lims <- list(c(-6, 2))
interpret_parameters(param_list, plot_indices, plot_lims)

# a bivariate plot
plot_indices <- c(1, 2)
plot_lims <- list(c(-8, 16), c(-16, 8))
interpret_parameters(param_list, plot_indices, plot_lims)

#Doubling all the plot limits should produce the same-looking plot (different axis ticks)
plot_indices <- c(1, 2)
plot_lims <- list(c(-16, 32), c(-32, 16))
interpret_parameters(param_list, plot_indices, plot_lims)

# now alter the parameters by rotating
theta <- 30 * pi / 180
param_list$o_mat <- matrix(c(cos(theta), sin(theta), -sin(theta), cos(theta)), nrow = 2, ncol = 2)

# two univariate plots
plot_indices <- c(1)
plot_lims <- list(c(-2, 4))
interpret_parameters(param_list, plot_indices, plot_lims)

plot_indices <- c(2)
plot_lims <- list(c(-6, 2))
interpret_parameters(param_list, plot_indices, plot_lims)

# bivariate plot
plot_indices <- c(1, 2)
plot_lims <- list(c(-8, 16), c(-16, 8))
interpret_parameters(param_list, plot_indices, plot_lims)

# #another example
# params_list=list(
#   mu=c(35.14542,114.70399),
#   sigltil=c(0.3270745,1),#Inf),
#   sigrtil=c(0.6183136,11.9817883),
#   ctil=-35.22591,
#   pd=0.5391985,
#   o_mat=matrix(c(-0.99640059,0.08476945,-0.08476945,-0.99640059),nrow=2,ncol=2)
# )
# plot_indices <- c(1,2)
# plot_lims <- list(c(-100,100),c(-100,100))
# interpret_parameters(params_list,plot_indices,plot_lims)
