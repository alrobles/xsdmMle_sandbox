param_list <- list(mu =   c(12.5, 500),
                   sigltil = c(10, 100),
                   sigrtil = c(5,  200),
                   ctil =  -1, 
                   pd = 1,
                   o_mat = xsdmMle::build_orthogonal_matrix(0) )
convert_equivalence_class(p = param_list, flip =  c(1, 1), perm = 2)



rotate_diag_fit <- function(parms, angle) {
  stopifnot(length(parms$mu) == 2L)
  R <- xsdmMle::build_orthogonal_matrix(angle)   # 2x2 rotation by 'angle'
  invL <- 1 / (parms$sigltil^2)
  invR <- 1 / (parms$sigrtil^2)
  DLp  <- t(R) %*% diag(invL, 2) %*% R
  DRp  <- t(R) %*% diag(invR, 2) %*% R
  parms$sigltil <- 1 / sqrt(diag(DLp))
  parms$sigrtil <- 1 / sqrt(diag(DRp))
  parms$o_mat   <- parms$o_mat %*% R
  parms
}

param_rot_approx <- rotate_diag_fit(
  list(mu=c(12.5,500), sigltil=c(10,100), sigrtil=c(5,200),
       ctil=-1, pd=1, o_mat=xsdmMle::build_orthogonal_matrix(0)),
  pi/4
)
