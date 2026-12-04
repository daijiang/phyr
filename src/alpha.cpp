#include <Rcpp.h>
#include <algorithm>
#include <limits>
#include <vector>

using namespace Rcpp;

// Statistics of the distances between the species of each site (row) of W,
// with weights W (abundances, or 1 for presence/absence), for phylo_alpha().
// The distance between species a and b is C[a, a] + C[b, b] - 2 C[a, b], with
// C a var-cov matrix (the patristic distance for the var-cov matrix of a
// phylogeny; C = -D / 2 gives back a distance matrix D). Returns an m x 4
// matrix, over the pairs of different species a < b of a site:
//   0: sum of w_a w_b (the weight of the pairs);
//   1: weighted mean distance (MPD);
//   2: weighted sum of squared deviations from it, sum w_a w_b (d - MPD)^2
//      (two passes, for accuracy);
//   3: weighted mean, over species, of the distance to the nearest other
//      species, with weights w_a (MNTD).
// NA for sites with fewer than two species.
// [[Rcpp::export]]
NumericMatrix pair_dist_stats_cpp(const NumericMatrix& W, const NumericMatrix& C) {
  const int m = W.nrow(), N = W.ncol();
  NumericMatrix out(m, 4);
  std::vector<int> idx;
  std::vector<double> w, nearest;
  idx.reserve(N);
  for (int i = 0; i < m; i++) {
    Rcpp::checkUserInterrupt();
    idx.clear();
    w.clear();
    for (int k = 0; k < N; k++) {
      if (W(i, k) > 0) { idx.push_back(k); w.push_back(W(i, k)); }
    }
    const int n = idx.size();
    if (n < 2) {
      for (int c = 0; c < 4; c++) out(i, c) = NA_REAL;
      continue;
    }
    nearest.assign(n, std::numeric_limits<double>::infinity());
    double sw = 0, s1 = 0;
    for (int b = 1; b < n; b++) {
      const double* Cb = &C(0, idx[b]);
      const double cbb = Cb[idx[b]];
      for (int a = 0; a < b; a++) {
        const double d = C(idx[a], idx[a]) + cbb - 2 * Cb[idx[a]];
        const double ww = w[a] * w[b];
        sw += ww;
        s1 += ww * d;
        if (d < nearest[a]) nearest[a] = d;
        if (d < nearest[b]) nearest[b] = d;
      }
    }
    const double mpd = s1 / sw;
    double s2 = 0;
    for (int b = 1; b < n; b++) {
      const double* Cb = &C(0, idx[b]);
      const double cbb = Cb[idx[b]];
      for (int a = 0; a < b; a++) {
        const double dev = C(idx[a], idx[a]) + cbb - 2 * Cb[idx[a]] - mpd;
        s2 += w[a] * w[b] * dev * dev;
      }
    }
    double snn = 0, ws = 0;
    for (int a = 0; a < n; a++) { snn += w[a] * nearest[a]; ws += w[a]; }
    out(i, 0) = sw;
    out(i, 1) = mpd;
    out(i, 2) = s2;
    out(i, 3) = snn / ws;
  }
  return out;
}
