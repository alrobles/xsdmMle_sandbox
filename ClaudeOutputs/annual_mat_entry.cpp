#include <Rcpp.h>
#include <RcppParallel.h>
#include <cmath>
using namespace Rcpp;
using namespace RcppParallel;

// ---------------------------------------------------------------------------
// Parallel worker
// ---------------------------------------------------------------------------
// For each column j of env_m (one column = one (location, time) pair), this
// worker computes the sum of squared asymmetrically-scaled deviations:
//
//   ssq[j] = sum_i ( u_sc[i] )^2
//
// where u_sc[i] = dl_mat[i,i] * u[i] + drl_mat[i,i] * max(0, u[i])
// and   u[i]    = sum_k ortho_m[i,k] * (env_m[k,j] - mu[k]).
//
// Column layout: env_m has n_time * n_loc columns, ordered so that time
// varies fastest: column j -> time t = j % n_time, location l = j / n_time.

struct AnnualMatEntryWorker : public Worker {
  const RMatrix<double> ortho_m;  // t(o_mat), p x p
  const RMatrix<double> env_m;    // p x (n_time * n_loc)
  const RMatrix<double> dl_mat;   // p x p diagonal: entries 1/sigL[i]
  const RMatrix<double> drl_mat;  // p x p diagonal: entries 1/sigR[i] - 1/sigL[i]
  const RVector<double> mu;       // length p
  RVector<double>       ssq;      // output: length n_time * n_loc

  AnnualMatEntryWorker(const NumericMatrix& ortho_m,
                       const NumericMatrix& env_m,
                       const NumericMatrix& dl_mat,
                       const NumericMatrix& drl_mat,
                       NumericVector&       mu,
                       NumericVector&       ssq)
    : ortho_m(ortho_m), env_m(env_m), dl_mat(dl_mat), drl_mat(drl_mat),
      mu(mu), ssq(ssq) {}

  void operator()(std::size_t begin, std::size_t end) {
    int p = ortho_m.nrow();   // number of orthogonal directions (= env vars used)
    int nenv = ortho_m.ncol(); // number of env variables (= p; square matrix)

    for (std::size_t j = begin; j < end; j++) {
      double col_sum = 0.0;

      for (int i = 0; i < p; i++) {
        // u[i] = (O^T (e_t - mu))_i
        double u_i = 0.0;
        for (int k = 0; k < nenv; k++) {
          u_i += ortho_m(i, k) * (env_m(k, j) - mu[k]);
        }

        // asymmetric scaled deviation: u[i]/sigL[i] for u<=0, u[i]/sigR[i] for u>0
        double u_sc = dl_mat(i, i) * u_i + drl_mat(i, i) * std::max(0.0, u_i);
        col_sum += u_sc * u_sc;
      }

      ssq[j] = col_sum;
    }
  }
};

// ---------------------------------------------------------------------------
// Exported C++ function
// ---------------------------------------------------------------------------

//' Core C++ function for \code{annual_mat_entry_cpp}
//'
//' Computes the log annual matrix entry (or its exponential) for every
//' (location, time) pair in parallel. Intended to be called by the R front
//' end \code{annual_mat_entry_cpp}, not directly by the user.
//'
//' @param mu Numeric vector of length \eqn{p}: optimal values for each
//'   (rotated) environmental axis.
//' @param env_m Numeric matrix of dimensions \eqn{p \times (q \cdot r)}.
//'   Columns are ordered so that time varies fastest: column
//'   \eqn{j = \mathrm{loc} \cdot q + t}.
//' @param dl_mat \eqn{p \times p} diagonal matrix with diagonal entries
//'   \eqn{1/\sigma_{L,i}}.
//' @param drl_mat \eqn{p \times p} diagonal matrix with diagonal entries
//'   \eqn{1/\sigma_{R,i} - 1/\sigma_{L,i}}.
//' @param ortho_m \eqn{p \times p} matrix equal to \eqn{O^\top}.
//' @param q Integer: number of time steps (\eqn{n\_time}).
//' @param r Integer: number of locations (\eqn{n\_loc}).
//' @param log_mmax Double: \eqn{\log(m_{\max})}.
//' @param return_log Logical: if \code{TRUE} return \eqn{\log(m_t)};
//'   otherwise return \eqn{m_t}.
//' @return A numeric matrix of dimensions \eqn{r \times q}
//'   (\eqn{n\_loc \times n\_time}).
// [[Rcpp::export]]
NumericMatrix annual_mat_entry_core(NumericVector mu,
                                    NumericMatrix env_m,
                                    NumericMatrix dl_mat,
                                    NumericMatrix drl_mat,
                                    NumericMatrix ortho_m,
                                    int    q,
                                    int    r,
                                    double log_mmax,
                                    bool   return_log) {
  if (ortho_m.ncol() != env_m.nrow())
    stop("Dimension mismatch: ortho_m.ncol() != env_m.nrow().");
  if (q * r != env_m.ncol())
    stop("q * r must equal env_m.ncol().");

  // Compute ssq in parallel over all (loc, time) pairs.
  NumericVector ssq(q * r);
  AnnualMatEntryWorker worker(ortho_m, env_m, dl_mat, drl_mat, mu, ssq);
  parallelFor(0, q * r, worker);

  // Assemble output matrix: r x q = n_loc x n_time.
  // ssq[loc * q + t] holds the squared-deviation sum for location loc at time t.
  NumericMatrix result(r, q);
  for (int loc = 0; loc < r; loc++) {
    for (int t = 0; t < q; t++) {
      double val = log_mmax - 0.5 * ssq[loc * q + t];
      result(loc, t) = return_log ? val : std::exp(val);
    }
  }
  return result;
}
