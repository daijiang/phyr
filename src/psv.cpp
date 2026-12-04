// we only include RcppArmadillo.h which pulls Rcpp.h in for us
#include "RcppArmadillo.h"
#include <algorithm>
#include <cmath>
#include <vector>

using namespace Rcpp;
using namespace arma;

// [[Rcpp::export]]
void cov2cor_cpp(arma::mat& vcv){
  arma::vec Is = sqrt(1 / vcv.diag());
  vcv.each_col() %= Is;
  vcv.each_row() %= trans(Is);
  vcv.diag().ones();
  return ;
}

// Per-site sums over the species present in each site (row) of W, for the
// symmetric matrix C (Helmus et al. 2007 metrics):
//   column 0: sum_{k, l present} C_kl            (presence/absence)
//   column 1: sum_{k, l present} w_k w_l C_kl    (abundances w, only if weighted)
//   column 2: sum_{k present} max(-1, max_{l present, l != k} C_kl)
//                                                (only if maxrel)
// The work is sum_i n_i^2 / 2 for n_i species in site i. The columns of C are
// visited in chunks, and all sites go through one chunk before the next, so a
// chunk stays in cache: C is read from memory about once, whatever the number
// of sites. This needs no BLAS (with R's reference BLAS, W %*% C is much slower).
// [[Rcpp::export]]
NumericMatrix comm_cov_stats_cpp(const NumericMatrix& W, const NumericMatrix& C,
                                 const bool weighted, const bool maxrel,
                                 const int chunk = 64) {
  const int m = W.nrow(), n = W.ncol();
  if (C.nrow() != n || C.ncol() != n)
    stop("the covariance matrix must have one row and column per species");
  std::vector< std::vector<int> > idx(m);
  std::vector< std::vector<double> > val(m);
  for (int k = 0; k < n; k++) {
    for (int i = 0; i < m; i++) {
      double w = W(i, k);
      if (w != 0) {
        idx[i].push_back(k);
        val[i].push_back(w);
      }
    }
  }
  std::vector< std::vector<double> > mx(maxrel ? m : 0);
  if (maxrel) for (int i = 0; i < m; i++) mx[i].assign(idx[i].size(), -1.0);
  std::vector<size_t> pos(m, 0);
  NumericMatrix out(m, 3);
  const double* Cp = C.begin();
  for (int b0 = 0; b0 < n; b0 += chunk) {
    Rcpp::checkUserInterrupt();
    const int b1 = std::min(n, b0 + chunk);
    for (int i = 0; i < m; i++) {
      const int* id = idx[i].data();
      const double* x = val[i].data();
      const size_t ni = idx[i].size();
      size_t p = pos[i];
      double q = 0, qw = 0;
      while (p < ni && id[p] < b1) {
        const double* col = Cp + (size_t) id[p] * n;
        // the sums over the species before p in this site (C is symmetric)
        double s0 = 0, s1 = 0, s2 = 0, s3 = 0;
        size_t a = 0;
        for (; a + 4 <= p; a += 4) {
          s0 += col[id[a]]; s1 += col[id[a + 1]];
          s2 += col[id[a + 2]]; s3 += col[id[a + 3]];
        }
        for (; a < p; a++) s0 += col[id[a]];
        const double cpp = col[id[p]];
        q += 2 * ((s0 + s1) + (s2 + s3)) + cpp;
        if (weighted) {
          double t0 = 0, t1 = 0, t2 = 0, t3 = 0;
          a = 0;
          for (; a + 4 <= p; a += 4) {
            t0 += x[a] * col[id[a]]; t1 += x[a + 1] * col[id[a + 1]];
            t2 += x[a + 2] * col[id[a + 2]]; t3 += x[a + 3] * col[id[a + 3]];
          }
          for (; a < p; a++) t0 += x[a] * col[id[a]];
          qw += x[p] * (2 * ((t0 + t1) + (t2 + t3)) + x[p] * cpp);
        }
        if (maxrel) {
          double* mxi = mx[i].data();
          double mp = mxi[p];
          for (a = 0; a < p; a++) {
            const double v = col[id[a]];
            if (v > mxi[a]) mxi[a] = v;
            if (v > mp) mp = v;
          }
          mxi[p] = mp;
        }
        p++;
      }
      out(i, 0) += q;
      out(i, 1) += qw;
      pos[i] = p;
    }
  }
  for (int i = 0; i < m; i++) {
    if (!weighted) out(i, 1) = NA_REAL;
    if (maxrel) {
      double s = 0;
      for (size_t a = 0; a < mx[i].size(); a++) s += mx[i][a];
      out(i, 2) = s;
    } else {
      out(i, 2) = NA_REAL;
    }
  }
  return out;
}

// The null distribution of PSV when the n species of a site are drawn at
// random (without replacement) from the N species of the pool, the species of
// the symmetric matrix C. PSV is the mean, over the n (n - 1) / 2 pairs of
// species of the site, of a_ij = (C_ii + C_jj) / 2 - C_ij (1 - C_ij for a
// correlation matrix; half the phylogenetic distance for a var-cov matrix).
// With x_ij = a_ij - mean(a) over all pairs of the pool and r_i = sum_j x_ij,
//   A1 = sum_{i<j} x_ij^2                                (a pair with itself)
//   A2 = sum_i sum_{j != k} x_ij x_ik = sum_i r_i^2 - 2 A1  (pairs sharing a species)
//   A3 = -A1 - A2                     (disjoint pairs: sum of all x_ij is 0)
// and, for P = n (n - 1) / 2 and the probabilities that 2, 3 and 4 given
// species are all in the site,
//   Var(PSV_n) = (A1 p2 + A2 p3 + A3 p4) / P^2
//     = 4 / (n (n - 1)) [T1 + (n - 2) T2 + (n - 2) (n - 3) T3],
// with T1 = A1 / (N (N - 1)), T2 = A2 / (N (N - 1) (N - 2)) and
// T3 = A3 / (N (N - 1) (N - 2) (N - 3)). Returns c(mean(a), T1, T2, T3).
// Helmus et al. (2007, eq. B4) counted only the pairs sharing their first
// species (j > i in A2), which made the variance depend on the order of the
// species. O(N^2) time, O(N) memory.
// [[Rcpp::export]]
NumericVector psv_null_moments_cpp(const NumericMatrix& C) {
  const int n = C.ncol();
  const double nd = n;
  if (n < 2) return NumericVector::create(NA_REAL, NA_REAL, NA_REAL, NA_REAL);
  std::vector<double> d(n), rs(n, 0.0);  // diagonal, row sums of C
  double sumd = 0, total = 0;
  for (int j = 0; j < n; j++) {
    const double* col = &C(0, j);
    d[j] = col[j];
    sumd += col[j];
    for (int i = 0; i < n; i++) rs[i] += col[i];
  }
  for (int i = 0; i < n; i++) total += rs[i];
  // sum over pairs of a_ij = (N - 1) / 2 sum(d) - (sum(C) - sum(d)) / 2
  const double npairs = nd * (nd - 1) / 2;
  const double abar = ((nd - 1) * sumd / 2 - (total - sumd) / 2) / npairs;
  // r_i = sum_{j != i} a_ij - (N - 1) abar
  std::vector<double> r(n);
  double sumr2 = 0;
  for (int i = 0; i < n; i++) {
    const double ai = (nd - 1) * d[i] / 2 + (sumd - d[i]) / 2 - (rs[i] - d[i]);
    r[i] = ai - (nd - 1) * abar;
    sumr2 += r[i] * r[i];
  }
  double A1 = 0;
  for (int j = 1; j < n; j++) {
    const double* col = &C(0, j);
    for (int i = 0; i < j; i++) {
      const double x = (d[i] + d[j]) / 2 - col[i] - abar;
      A1 += x * x;
    }
  }
  const double A2 = sumr2 - 2 * A1;
  const double A3 = -A1 - A2;
  const double T1 = A1 / (nd * (nd - 1));
  const double T2 = n > 2 ? A2 / (nd * (nd - 1) * (nd - 2)) : 0.0;
  const double T3 = n > 3 ? A3 / (nd * (nd - 1) * (nd - 2) * (nd - 3)) : 0.0;
  return NumericVector::create(abar, T1, T2, T3);
}

// Whether the square matrix V is symmetric: |V_ij - V_ji| <= tol * max|V|.
// Cheaper than isSymmetric(), which builds t(V) and calls all.equal().
// [[Rcpp::export]]
bool is_symmetric_cpp(const NumericMatrix& V, const double tol) {
  const int n = V.nrow();
  if (V.ncol() != n) return false;
  double scale = 0;
  for (R_xlen_t k = 0; k < V.size(); k++) {
    const double a = std::fabs(V[k]);
    if (a > scale) scale = a;
  }
  const double eps = tol * scale;
  const int bs = 64;  // blocks, so that the transposed reads stay in cache
  for (int j0 = 0; j0 < n; j0 += bs) {
    for (int i0 = 0; i0 <= j0; i0 += bs) {
      const int j1 = std::min(n, j0 + bs), i1 = std::min(n, i0 + bs);
      for (int j = j0; j < j1; j++) {
        for (int i = i0; i < std::min(i1, j); i++) {
          if (std::fabs(V(i, j) - V(j, i)) > eps) return false;
        }
      }
    }
  }
  return true;
}
