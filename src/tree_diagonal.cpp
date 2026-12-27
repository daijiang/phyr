#include <Rcpp.h>

using namespace Rcpp;

// Diagonal of V^-1, for the covariance matrix V of the tips of a phylogeny under
// Brownian motion (the root is fixed), in time linear in the number of nodes.
// The element of tip i is the precision of its value given those of the other
// tips. The nodes are the rows of phylo_precision(): the tips first, `parent`
// the row of the parent of each node (0: the root), and `len` the length of the
// branch above it (positive).
//
// up[i]: the precision of the value of the parent of i given the tips below i.
// down[i]: that of the value of i given the root and the tips not below i. A
// branch adds its length to the variance, and independent sources of information
// add their precisions.
// [[Rcpp::export]]
NumericVector tree_inverse_diagonal(const IntegerVector& parent, const NumericVector& len, const int n_tips) {
  const int n = parent.size();
  if (len.size() != n || n_tips < 1 || n_tips > n) stop("parent and len must have one value per node.");
  std::vector<std::vector<int> > children(n + 1); // (0: the root)
  for (int i = 1; i <= n; i++) {
    const int p = parent[i - 1];
    if (p < 0 || p > n || (p > 0 && p <= n_tips) || !(len[i - 1] > 0)) stop("invalid branches.");
    children[p].push_back(i);
  }
  // parents before their children
  std::vector<int> order(1, 0);
  for (size_t j = 0; j < order.size(); j++) {
    const std::vector<int>& below = children[order[j]];
    order.insert(order.end(), below.begin(), below.end());
  }
  if ((int) order.size() != n + 1) stop("the nodes are not connected to the root.");

  std::vector<double> up(n + 1, 0.0), down(n + 1, 0.0);
  for (int j = n; j > 0; j--) {
    const int i = order[j];
    double below = 0;
    for (int k : children[i]) below += up[k];
    if (i > n_tips && !(below > 0)) stop("an internal node has no tip.");
    up[i] = 1 / (len[i - 1] + (i <= n_tips ? 0 : 1 / below));
  }
  for (int i : order) {
    const std::vector<int>& below = children[i];
    // the precision of node i from all but the tips below each child k: sums of
    // the siblings before and after k (subtracting up[k] from the sum of all
    // would cancel for short branches)
    double before = down[i], after = 0;
    for (int k : below) {
      down[k] = before;
      before += up[k];
    }
    for (auto it = below.rbegin(); it != below.rend(); ++it) {
      const int k = *it;
      // (the value of the root is known)
      const double variance = i == 0 ? 0 : 1 / (down[k] + after);
      down[k] = 1 / (len[k - 1] + variance);
      after += up[k];
    }
  }
  return NumericVector(down.begin() + 1, down.begin() + 1 + n_tips);
}
