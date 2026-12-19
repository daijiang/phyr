// we only include RcppArmadillo.h which pulls Rcpp.h in for us
#include "RcppArmadillo.h"
#include <algorithm>
#include <vector>

// [[Rcpp::depends(RcppArmadillo)]]

using namespace Rcpp;
using namespace arma;

// A matrix W with W' W = C^+ (the inverse of C, or its pseudo-inverse when C is
// singular), for C a covariance matrix. Then B' C^+ B = (W B)' (W B), so the
// conditional covariances below need no explicit inverse. Uses the Cholesky
// factor C = L L' (W = L^-1) when C is clearly positive definite; else, as for
// species with identical rows in C (e.g. tips joined by branches of length 0),
// the eigenvectors of C with eigenvalues above tol * max eigenvalue
// (W = D^-1/2 U'), which treats such species as one species.
static mat whiten(const mat& C, const double tol = 1e-12) {
  const double cmax = C.diag().max();
  mat L;
  if (chol(L, C, "lower") && L.diag().min() > 0 &&
      std::pow(L.diag().min(), 2) > tol * cmax) {
    return inv(trimatl(L));
  }
  vec lambda;
  mat U;
  if (!eig_sym(lambda, U, C)) stop("eigen decomposition of a covariance matrix failed");
  uvec keep = find(lambda > tol * std::max(lambda.max(), 0.0));
  mat W = U.cols(keep).t();
  W.each_col() %= 1 / sqrt(lambda.elem(keep));
  return W;
}

// X with X' X = B' C^+ B, as W B for whiten(C) but without forming W (a
// triangular solve with the Cholesky factor, when C is positive definite):
// cheaper when B has few columns.
static mat whiten_solve(const mat& C, const mat& B, const double tol = 1e-12) {
  const double cmax = C.diag().max();
  mat L;
  if (chol(L, C, "lower") && L.diag().min() > 0 &&
      std::pow(L.diag().min(), 2) > tol * cmax) {
    return solve(trimatl(L), B, solve_opts::fast);
  }
  return whiten(C, tol) * B;
}

// [[Rcpp::export]]
NumericVector predict_cpp(int n, const arma::vec& nsr, int reps, const arma::mat& V){
  int n_unique = nsr.size();
  NumericVector SSii(n_unique); // to save results
  int n1 = 2; // the number of n1 does not matter
  IntegerVector n1_idx = seq_len(n1) - 1;

  for(int n2 = 0; n2 < n_unique; n2++){
    Rcpp::checkUserInterrupt();
    double total = 0;
    IntegerVector n2_idx = seq_len(nsr[n2]) - 1;
    for(int t = 0; t < reps; t++){
      // random permutations from Rcpp's sample(), which does not use R's
      // rejection sampling (R >= 3.6): the draws differ from those of
      // cpp = FALSE in R, even with the same seed
      IntegerVector rp = sample(n, n);
      IntegerVector pick1 = rp[n1_idx];
      IntegerVector pick1_1 = pick1 - 1;
      arma::uvec pick1_arma = as<arma::uvec>(pick1_1);

      IntegerVector rp2 = sample(n, n);
      IntegerVector pick2 = rp2[n2_idx];
      IntegerVector pick2_1 = pick2 - 1;
      arma::uvec pick2_arma = as<arma::uvec>(pick2_1);

      arma::mat C11 = V.submat(pick1_arma, pick1_arma);
      arma::mat C22 = V.submat(pick2_arma, pick2_arma);
      arma::mat C21 = V.submat(pick2_arma, pick1_arma);

      // S11 = C11 - C12 C22^-1 C21
      arma::mat X = whiten_solve(C22, C21);
      arma::mat S11 = C11 - X.t() * X;
      total += (n1 * trace(S11) - accu(S11)) / (n1 * (n1 - 1));
    }
    SSii[n2] = total / reps;
  }
  return SSii;
}

// PCD for all pairs of sites (Ives & Helmus 2010). For sites i and j with
// species s1 and s2 (n1 and n2 species), C11 = V[s1, s1], C22 = V[s2, s2] and
// C12 = V[s1, s2]; S11 = C11 - C12 C22^-1 C21 and S22 = C22 - C21 C11^-1 C12.
// Only the sums and traces of S11 and S22 are needed: with W2' W2 = C22^-1 and
// X2 = W2 C21, trace(C12 C22^-1 C21) = sum(X2^2) and sum(C12 C22^-1 C21) =
// sum(rowSums(X2)^2). W is computed once per site, not once per pair, and
// there are no inverses.
// [[Rcpp::export]]
List pcd2_loop(arma::vec SSii, arma::vec nsr, double SCii, const arma::mat& comm,
               const arma::mat& V, int nsp_pool, bool verbose){
  const int m = comm.n_rows;
  NumericMatrix PCD(m, m);
  NumericMatrix PCDc(m, m);
  NumericMatrix PCDp(m, m);
  NumericMatrix D_pairwise(m, m);
  NumericMatrix dsor_pairwise(m, m);

  // expected PSV by species richness
  int max_nsr = 0;
  for (uword k = 0; k < nsr.n_elem; k++) max_nsr = std::max(max_nsr, (int) nsr[k]);
  std::vector<double> ssii_of(max_nsr + 1, NA_REAL);
  for (uword k = 0; k < nsr.n_elem; k++) ssii_of[(int) nsr[k]] = SSii[k];

  std::vector<uvec> idx(m);
  std::vector<mat> W(m);
  std::vector<double> tr(m), tot(m), SC(m);
  for (int i = 0; i < m; i++) {
    Rcpp::checkUserInterrupt();
    idx[i] = find(comm.row(i) == 1);
    const int ni = idx[i].n_elem;
    if (ni == 0) stop("site %d has no species", i + 1);
    if (ni > max_nsr || R_IsNA(ssii_of[ni]))
      stop("no expected PSV (psv_bar) for sites with %d species", ni);
    mat Ci = V.submat(idx[i], idx[i]);
    W[i] = whiten(Ci);
    tr[i] = trace(Ci);
    tot[i] = accu(Ci);
    SC[i] = (ni * tr[i] - tot[i]) / (ni > 1 ? double(ni) * (ni - 1) : double(ni) * ni);
  }

  for(int i = 0; i < (m - 1); i++){
    if (verbose) {Rcout << i + 1 << " " ;}
    Rcpp::checkUserInterrupt();
    const int n1 = idx[i].n_elem;
    for(int j = i + 1; j < m; j++){
      const int n2 = idx[j].n_elem;
      mat C12 = V.submat(idx[i], idx[j]);
      mat X1 = W[i] * C12;        // for S22
      mat X2 = W[j] * C12.t();    // for S11
      const double trS11 = tr[i] - accu(square(X2));
      const double sumS11 = tot[i] - accu(square(sum(X2, 1)));
      const double trS22 = tr[j] - accu(square(X1));
      const double sumS22 = tot[j] - accu(square(sum(X1, 1)));
      const double SS11 = (n1 * trS11 - sumS11) / (n1 > 1 ? double(n1) * (n1 - 1) : double(n1) * n1);
      const double SS22 = (n2 * trS22 - sumS22) / (n2 > 1 ? double(n2) * (n2 - 1) : double(n2) * n2);

      // (two sites of one species each: 0 / 0, NA)
      const double den = n1 * SC[i] + n2 * SC[j];
      double D = den > 0 ? (n1 * SS11 + n2 * SS22) / den : NA_REAL;
      // number of species in both sites (idx are sorted)
      int shared = 0;
      for (uword a = 0, b = 0; a < idx[i].n_elem && b < idx[j].n_elem; ) {
        if (idx[i][a] == idx[j][b]) { shared++; a++; b++; }
        else if (idx[i][a] < idx[j][b]) a++;
        else b++;
      }
      double dsor = 1 - 2 * shared / double(n1 + n2);
      double pred_D = (n1 * ssii_of[n2] + n2 * ssii_of[n1]) / (n1 * SCii + n2 * SCii);
      double pred_dsor = 1 - 2 * n1 * n2 / double((n1 + n2) * double(nsp_pool));

      double PCDij = D/pred_D;
      double PCDcij = dsor/pred_dsor;
      PCD(i, j) = PCDij;
      PCDc(i, j) = PCDcij;
      PCDp(i, j) = PCDij/PCDcij;
      D_pairwise(i, j) = D;
      dsor_pairwise(i, j) = dsor;
    }
  }

  return List::create(
    _["PCD"] = PCD,
    _["PCDc"] = PCDc,
    _["PCDp"] = PCDp,
    _["D_pairwise"] = D_pairwise,
    _["dsor_pairwise"] = dsor_pairwise
  );
}
