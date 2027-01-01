// pglmm_utils.h — shared helpers for block-diagonal Cholesky used by both
// pglmm_binary.cpp (GLMM inner loop) and pglmm_gaussian.cpp (LMM LL function).
//
// All functions are inline to avoid ODR violations when included in multiple TUs.
//
// [[Rcpp::depends(RcppArmadillo)]]
#pragma once
#include "RcppArmadillo.h"

// Exact block size shared by ALL nested terms: the smallest k (2 <= k <= n/2,
// k divides n) such that every non-zero (r, c) of every nested matrix has
// r / k == c / k, i.e. each matrix is block-diagonal with blocks of size k.
// Every non-zero is checked (O(nnz) per candidate k), so a structure that is
// not block-diagonal (e.g. kron(Vsite, I_sp), unbalanced data, or rows not
// sorted by block) can never be accepted. Returns 0 if there is no such k
// (fall back to the full dense path).
template <class NestedList>
inline int find_block_size_all(const NestedList& nested, int q_Nested, int n) {
  if (q_Nested <= 0 || n < 4) return 0;
  std::vector<arma::sp_mat> mats((size_t)q_Nested);
  arma::uword maxband = 0;
  for (int j = 0; j < q_Nested; ++j) {
    arma::sp_mat nj = nested[j];
    if ((int)nj.n_rows != n || (int)nj.n_cols != n) return 0;
    for (arma::sp_mat::const_iterator it = nj.begin(); it != nj.end(); ++it) {
      arma::uword r = it.row(), c = it.col();
      arma::uword band = (r > c) ? (r - c) : (c - r);
      if (band > maxband) maxband = band;
    }
    mats[(size_t)j] = nj;
  }
  int start = std::max((int)maxband + 1, 2);
  for (int k = start; k <= n / 2; ++k) {
    if (n % k != 0) continue;
    bool ok = true;
    arma::uword ku = (arma::uword)k;
    for (int j = 0; j < q_Nested && ok; ++j) {
      const arma::sp_mat& nj = mats[(size_t)j];
      for (arma::sp_mat::const_iterator it = nj.begin(); it != nj.end(); ++it) {
        if (it.row() / ku != it.col() / ku) { ok = false; break; }
      }
    }
    if (ok) return k;
  }
  return 0;
}

// Compute A^{-1} from upper Cholesky factor R where A = R'R.
// Polyfill for arma::chol2inv (not available in all Armadillo versions).
// Uses back-substitution: iR = R^{-1}, then A^{-1} = iR * iR'.
inline arma::mat phyr_chol2inv(const arma::mat& R) {
  int n = (int)R.n_rows;
  arma::mat iR = arma::solve(arma::trimatu(R), arma::eye<arma::mat>(n, n));
  return arma::symmatu(iR * iR.t());
}

// Compute block Cholesky factors for A_k = diag(pq_k) + nj_fixed[k];
// returns logdetA = sum_k 2*sum(log(diag(R_k))).
// On entry:  chols is a pre-allocated vector<arma::mat> of length n_site.
// On return: chols[k] holds the upper Cholesky factor R_k for block k.
inline double block_chol(std::vector<arma::mat>& chols,
                         const arma::vec& pq,
                         const std::vector<arma::mat>& nj_fixed,
                         int n_sp, int n_site) {
  double logdetA = 0.0;
  for (int k = 0; k < n_site; ++k) {
    int s = k * n_sp;
    arma::mat Ak = arma::diagmat(pq.subvec(s, s + n_sp - 1)) + nj_fixed[k];
    if (!arma::chol(chols[k], Ak)) {
      arma::mat Ak_j = Ak + 1e-10 * arma::eye(n_sp, n_sp);
      if (!arma::chol(chols[k], Ak_j) &&
          !arma::chol(chols[k], Ak_j + 1e-6 * arma::eye(n_sp, n_sp))) {
        // (an empty factor would silently drop the log-determinant of the block)
        Rcpp::stop("The covariance matrix of site %d is not positive definite (missing or infinite "
                   "values in the fitted values?).", k + 1);
      }
    }
    logdetA += 2.0 * arma::accu(arma::log(chols[k].diag()));
  }
  return logdetA;
}
