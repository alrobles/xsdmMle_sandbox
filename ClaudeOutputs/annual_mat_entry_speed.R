# Speed comparison: annual_mat_entry_r vs annual_mat_entry_cpp
#
# Run this script after building the package (so annual_mat_entry_core is
# available) to compare the time taken by the pure-R and C++ implementations
# on a range of input sizes.

#library(xsdmMle)   # provides annual_mat_entry_core (compiled C++)
source("annual_mat_entry_r.R")
source("annual_mat_entry_cpp.R")

# Helper: generate a valid random orthogonal matrix of size p x p
rand_ortho <- function(p) qr.Q(qr(matrix(rnorm(p * p), p, p)))

# Helper: time one call (n_rep replicates) and return mean elapsed seconds
time_call <- function(expr, n_rep = 5L) {
  times <- numeric(n_rep)
  for (i in seq_len(n_rep)) {
    times[i] <- system.time(eval(expr))["elapsed"]
  }
  mean(times)
}

# ---------------------------------------------------------------------------
# Scenarios
# ---------------------------------------------------------------------------

scenarios <- list(
  small  = list(n_loc =   50L, n_time =  30L, p = 2L),
  medium = list(n_loc =  500L, n_time =  50L, p = 3L),
  large  = list(n_loc = 2000L, n_time = 100L, p = 4L)
)

cat(sprintf("%-10s  %6s  %6s  %4s  %12s  %12s  %8s\n",
            "Scenario", "n_loc", "n_time", "p",
            "R time (s)", "C++ time (s)", "Speedup"))
cat(strrep("-", 72), "\n")

for (nm in names(scenarios)) {
  sc     <- scenarios[[nm]]
  n_loc  <- sc$n_loc
  n_time <- sc$n_time
  p      <- sc$p
  n_env  <- p

  set.seed(42)
  env_dat <- array(rnorm(n_loc * n_time * n_env), dim = c(n_loc, n_time, n_env))
  mu      <- rnorm(p)
  sigL    <- runif(p, 0.5, 2.0)
  sigR    <- runif(p, 0.5, 2.0)
  o_mat   <- rand_ortho(p)
  mmax    <- 0.9

  args <- list(env_dat  = env_dat,
               env_inds = seq_len(p),
               mu       = mu,
               sigL     = sigL,
               sigR     = sigR,
               o_mat    = o_mat,
               mmax     = mmax,
               log      = TRUE)

  t_r   <- time_call(do.call(annual_mat_entry_r,   args))
  t_cpp <- time_call(do.call(annual_mat_entry_cpp, args))

  cat(sprintf("%-10s  %6d  %6d  %4d  %12.4f  %12.4f  %8.1fx\n",
              nm, n_loc, n_time, p, t_r, t_cpp, t_r / t_cpp))
}

cat("\nAll timings are means over 5 replications.\n")
cat("C++ version uses", RcppParallel::defaultNumThreads(), "thread(s) by default.\n")
