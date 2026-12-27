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
// NA for sites with fewer than two species. With pairs = false, only the last
// column is computed (the others are NA), in one pass without storing the distances.
// [[Rcpp::export]]
NumericMatrix pair_dist_stats_cpp(const NumericMatrix& W, const NumericMatrix& C, const bool pairs = true) {
  const int m = W.nrow(), N = W.ncol();
  NumericMatrix out(m, 4);
  // the species of each site and their weights, from one pass over the columns
  // (reading W by rows would jump across memory)
  std::vector<std::vector<int>> idx(m);
  std::vector<std::vector<double>> wt(m);
  for (int k = 0; k < N; k++) {
    const double* Wk = &W(0, k);
    for (int i = 0; i < m; i++) {
      if (Wk[i] > 0) { idx[i].push_back(k); wt[i].push_back(Wk[i]); }
    }
  }
  std::vector<double> nearest, d;
  for (int i = 0; i < m; i++) {
    Rcpp::checkUserInterrupt();
    const std::vector<int>& id = idx[i];
    const std::vector<double>& w = wt[i];
    const int n = id.size();
    if (n < 2) {
      for (int c = 0; c < 4; c++) out(i, c) = NA_REAL;
      continue;
    }
    nearest.assign(n, std::numeric_limits<double>::infinity());
    if (!pairs) {
      for (int b = 1; b < n; b++) {
        const double* Cb = &C(0, id[b]);
        const double cbb = Cb[id[b]];
        double best = nearest[b];
        for (int a = 0; a < b; a++) {
          const double dab = C(id[a], id[a]) + cbb - 2 * Cb[id[a]];
          if (dab < nearest[a]) nearest[a] = dab;
          if (dab < best) best = dab;
        }
        nearest[b] = best;
      }
      double snn = 0, ws = 0;
      for (int a = 0; a < n; a++) { snn += w[a] * nearest[a]; ws += w[a]; }
      for (int c = 0; c < 3; c++) out(i, c) = NA_REAL;
      out(i, 3) = snn / ws;
      continue;
    }
    // the distances of the pairs a < b, gathered once
    d.resize((size_t)n * (n - 1) / 2);
    double sw = 0, s1 = 0;
    size_t p = 0;
    for (int b = 1; b < n; b++) {
      const double* Cb = &C(0, id[b]);
      const double cbb = Cb[id[b]];
      for (int a = 0; a < b; a++, p++) {
        const double dab = C(id[a], id[a]) + cbb - 2 * Cb[id[a]];
        d[p] = dab;
        const double ww = w[a] * w[b];
        sw += ww;
        s1 += ww * dab;
        if (dab < nearest[a]) nearest[a] = dab;
        if (dab < nearest[b]) nearest[b] = dab;
      }
    }
    const double mpd = s1 / sw;
    double s2 = 0;
    p = 0;
    for (int b = 1; b < n; b++) {
      for (int a = 0; a < b; a++, p++) {
        const double dev = d[p] - mpd;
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
