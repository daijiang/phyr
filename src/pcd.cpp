// we only include RcppArmadillo.h which pulls Rcpp.h in for us
#include "RcppArmadillo.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>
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

// The expected PSV of pcd_pred(): the mean, over random sets p of n2 species of
// the pool, of the mean of (S_ii + S_jj) / 2 - S_ij over the pairs i != j of
// species of the pool, with S the covariance matrix of the species (V, a
// correlation matrix) given the values of the species of p. (Ives & Helmus
// 2010 draw one random pair for each random set, S11 of its two species. The
// mean over all the pairs has the same expected value, and a variance usually
// 5 to 1000 times smaller.) Two ways to compute it for a set, below: from V,
// or along the phylogeny, without V, in a time proportional to its tips.
// value(set, mean, pairs) gives the mean over the pairs, and the values of the
// pairs (i, j) of `pairs`, in x.
struct PairMean {
  int n; // the species of the pool
  virtual double value(const std::vector<int>& set, const std::vector<std::pair<int, int> >& pairs,
                       std::vector<double>& x) = 0;
  virtual ~PairMean() {}
};

// k random species of the pool: the first k values of perm after a partial shuffle
static void draw_set(std::vector<int>& perm, int k) {
  const int n = perm.size();
  for (int i = 0; i < k; i++) {
    int j = i + (int) std::floor(R::unif_rand() * (n - i));
    if (j >= n) j = n - 1;
    std::swap(perm[i], perm[j]);
  }
}

// From V: S = V - V[, p] V[p, p]^+ V[p, ]. For pools of more than max_all
// species, over the pairs of a random block of species, as solving for all of
// them would take most of the time.
struct PairMeanDense : PairMean {
  const mat& V;
  int max_all;
  std::vector<int> perm;
  PairMeanDense(const mat& V, int max_all) : V(V), max_all(max_all), perm(V.n_rows) {
    n = V.n_rows;
    for (int i = 0; i < n; i++) perm[i] = i;
  }
  double value(const std::vector<int>& set, const std::vector<std::pair<int, int> >& pairs,
               std::vector<double>& x) {
    uvec p(set.size());
    for (uword i = 0; i < p.n_elem; i++) p[i] = set[i];
    const int k = n <= max_all ? n : std::min(n, std::max(100, (int) set.size() / 2));
    uvec b(k);
    if (k < n) draw_set(perm, k);
    for (int i = 0; i < k; i++) b[i] = perm[i];
    // the block, then the species of the pairs
    const uword np = pairs.size();
    uvec cols(k + 2 * np);
    cols.head(k) = b;
    for (uword i = 0; i < np; i++) {
      cols[k + 2 * i] = pairs[i].first;
      cols[k + 2 * i + 1] = pairs[i].second;
    }
    const mat X = whiten_solve(V.submat(p, p), V.submat(p, cols));
    for (uword i = 0; i < np; i++) {
      const uword a = k + 2 * i;
      x[i] = (V(cols[a], cols[a]) + V(cols[a + 1], cols[a + 1])) / 2 - V(cols[a], cols[a + 1]) -
        accu(square(X.col(a) - X.col(a + 1))) / 2;
    }
    const mat Xb = X.head_cols(k);
    double tr = -accu(square(Xb)), total = -accu(square(sum(Xb, 1)));
    for (int i = 0; i < k; i++) tr += V(b[i], b[i]);
    total += accu(V.submat(b, b));
    return tr / k - (total - tr) / (k * (k - 1.0));
  }
};

// Along the phylogeny: the values of the nodes are a Brownian motion from the
// root (zero), of variance len on a branch, and those of the species are
// divided by the square roots of their heights. Given the values of the tips
// of p, the value of a child is g times that of its parent, plus an independent
// one of variance r (and a mean, not needed): with tau the precision of the
// value of the child from the tips of p below it, r = 1 / (1 / len + tau) and
// g = r / len. The variances of all nodes follow from the root down, and that
// of the sum of the species from the tips up.
struct PairMeanTree : PairMean {
  const std::vector<int> &parent, &child; // edges in postorder (0-based nodes)
  const std::vector<double>& len;
  std::vector<int> tip;       // node of each species of the pool
  std::vector<double> scale;  // 1 / sqrt(height) of each species
  std::vector<double> tau, r, g, P, w;
  std::vector<int> up, rank;  // the parent of each node, and its order (parents after children)
  int root;
  PairMeanTree(const std::vector<int>& parent, const std::vector<int>& child, const std::vector<double>& len,
               int n_nodes, const std::vector<int>& tip, const std::vector<double>& scale)
    : parent(parent), child(child), len(len), tip(tip), scale(scale), tau(n_nodes), r(n_nodes), g(n_nodes),
      P(n_nodes), w(n_nodes), up(n_nodes, -1), rank(n_nodes) {
    n = tip.size();
    const int m = child.size();
    for (int e = 0; e < m; e++) {
      up[child[e]] = parent[e];
      rank[child[e]] = e;
    }
    root = parent[m - 1];
    rank[root] = m;
  }
  double value(const std::vector<int>& set, const std::vector<std::pair<int, int> >& pairs,
               std::vector<double>& x) {
    const int m = child.size();
    const double inf = std::numeric_limits<double>::infinity();
    std::fill(tau.begin(), tau.end(), 0.0);
    std::fill(w.begin(), w.end(), 0.0);
    for (size_t i = 0; i < set.size(); i++) tau[tip[set[i]]] = inf;
    for (int i = 0; i < n; i++) w[tip[i]] = scale[i];
    double total = 0;
    for (int e = 0; e < m; e++) {
      const int c = child[e];
      double message; // the precision of the value of the parent from this child
      if (tau[c] == inf) { // known
        r[c] = g[c] = 0;
        message = len[e] > 0 ? 1 / len[e] : inf;
      } else if (len[e] <= 0) { // the value of the parent
        r[c] = 0;
        g[c] = 1;
        message = tau[c];
      } else {
        r[c] = 1 / (1 / len[e] + tau[c]);
        g[c] = r[c] / len[e];
        message = tau[c] > 0 ? 1 / (len[e] + 1 / tau[c]) : 0;
      }
      tau[parent[e]] += message;
      total += r[c] * w[c] * w[c];
      w[parent[e]] += g[c] * w[c];
    }
    P[root] = 0;
    for (int e = m - 1; e >= 0; e--) P[child[e]] = r[child[e]] + g[child[e]] * g[child[e]] * P[parent[e]];
    double tr = 0;
    for (int i = 0; i < n; i++) tr += P[tip[i]] * scale[i] * scale[i];
    for (size_t k = 0; k < pairs.size(); k++) {
      // the covariance of two tips: the variance of their common ancestor
      // times the products of g on the two paths
      const int i = pairs[k].first, j = pairs[k].second;
      int a = tip[i], b = tip[j];
      double f = scale[i] * scale[j];
      while (a != b) {
        int& low = rank[a] < rank[b] ? a : b;
        f *= g[low];
        low = up[low];
      }
      x[k] = (P[tip[i]] * scale[i] * scale[i] + P[tip[j]] * scale[j] * scale[j]) / 2 - f * P[a];
    }
    return tr / n - (total - tr) / (n * (n - 1.0));
  }
};

// The expected PSV for each number of species of nsr. reps: the number of
// draws of a random set and a random pair whose precision is wanted. The number
// of sets is that with 2/3 of their variance of the mean (30 to reps), from the
// variances of the values of the pairs and of their means over the pairs in 30
// pilot sets. These are not part of the estimate: the values are skewed, and
// with them it would be biased (sets with small values have small variances,
// which stop the sampling).
static NumericVector expected_psv(PairMean& method, const arma::vec& nsr, int reps) {
  const int n = method.n, n_pairs = 10;
  std::vector<int> perm(n);
  for (int i = 0; i < n; i++) perm[i] = i;
  NumericVector out(nsr.n_elem);
  std::vector<std::pair<int, int> > pairs(n_pairs), none;
  std::vector<double> x(n_pairs);
  for (uword k = 0; k < nsr.n_elem; k++) {
    const int n2 = nsr[k];
    auto random_set = [&]() {
      draw_set(perm, n2);
      return std::vector<int>(perm.begin(), perm.begin() + n2);
    };
    int n_sets = reps;
    if (reps > 30) {
      const int n_pilot = 30;
      vec means(n_pilot), values(n_pilot * n_pairs);
      for (int t = 0; t < n_pilot; t++) {
        if (t % 10 == 0) Rcpp::checkUserInterrupt();
        const std::vector<int> set = random_set();
        for (int i = 0; i < n_pairs; i++) {
          const int a = std::min(n - 1, (int) std::floor(R::unif_rand() * n));
          int b = std::min(n - 2, (int) std::floor(R::unif_rand() * (n - 1)));
          if (b >= a) b++;
          pairs[i] = std::make_pair(a, b);
        }
        means[t] = method.value(set, pairs, x);
        for (int i = 0; i < n_pairs; i++) values[t * n_pairs + i] = x[i];
      }
      const double ratio = var(means) / var(values);
      // (not finite: no variation among the pairs drawn)
      if (std::isfinite(ratio)) n_sets = (int) std::min((double) reps, std::max(30.0, std::ceil(1.5 * reps * ratio)));
    }
    double mean = 0;
    for (int t = 0; t < n_sets; t++) {
      if (t % 10 == 0) Rcpp::checkUserInterrupt();
      mean += (method.value(random_set(), none, x) - mean) / (t + 1);
    }
    out[k] = mean;
  }
  return out;
}

// pcd_pred() with a correlation matrix V of the species of the pool
// [[Rcpp::export]]
NumericVector predict_cpp(const arma::vec& nsr, int reps, const arma::mat& V, int max_all = 500) {
  PairMeanDense method(V, max_all);
  return expected_psv(method, nsr, reps);
}

// pcd_pred() with a phylogeny: its edges in postorder (nodes from 1), the tips
// of the species of the pool and their heights
// [[Rcpp::export]]
NumericVector predict_tree_cpp(const arma::vec& nsr, int reps, IntegerVector parent, IntegerVector child,
                               NumericVector len, int n_nodes, IntegerVector tip, NumericVector height) {
  std::vector<int> pa(parent.begin(), parent.end()), ch(child.begin(), child.end()), ti(tip.begin(), tip.end());
  for (size_t i = 0; i < pa.size(); i++) { pa[i]--; ch[i]--; }
  std::vector<double> le(len.begin(), len.end()), sc(ti.size());
  for (size_t i = 0; i < ti.size(); i++) {
    ti[i]--;
    sc[i] = 1 / std::sqrt(height[i]);
  }
  PairMeanTree method(pa, ch, le, n_nodes, ti, sc);
  return expected_psv(method, nsr, reps);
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
      // (sites with the same species: exactly zero, not rounding errors)
      if (shared == n1 && shared == n2 && !R_IsNA(D)) D = 0;
      double dsor = 1 - 2 * shared / double(n1 + n2);
      double pred_D = (n1 * ssii_of[n2] + n2 * ssii_of[n1]) / (n1 * SCii + n2 * SCii);
      double pred_dsor = 1 - 2 * n1 * n2 / double((n1 + n2) * double(nsp_pool));

      // (NA where they are not defined)
      auto ratio = [](double a, double b) {
        return (ISNAN(a) || ISNAN(b) || std::abs(b) < 1e-12) ? NA_REAL : a / b;
      };
      double PCDij = ratio(D, pred_D);
      double PCDcij = ratio(dsor, pred_dsor);
      PCD(i, j) = PCDij;
      PCDc(i, j) = PCDcij;
      PCDp(i, j) = ratio(PCDij, PCDcij);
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
