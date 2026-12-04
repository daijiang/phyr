#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <map>
#include <vector>

using namespace Rcpp;

// Faith's phylogenetic diversity (PD) of each site and its exact mean and
// variance when the n species of a site are drawn at random, without
// replacement, from the N species of the pool.
//
// An edge e with s_e species of the pool below it counts in
//   rooted PD (with the root):  if a species of the site is below it;
//   unrooted PD:                if the site has species below it and species
//                               not below it (the edge is in the subtree that
//                               spans the species of the site).
// With J_e = "no species of the site below e" and K_e = "all species of the
// site below e", P(J_e) = q(s_e) = C(N - s_e, n) / C(N, n) and
// P(K_e) = k(s_e) = C(s_e, n) / C(N, n); the indicator of e is 1 - J_e
// (rooted) or 1 - J_e - K_e (unrooted). For two edges, the sets of species
// below them are either disjoint or nested, so their covariance depends only
// on (s_e, s_f) and on which case applies:
//   disjoint (a = s_e, b = s_f): E[J_e J_f] = q(a + b), E[J_e K_f] = k(b),
//                                E[K_e K_f] = 0;
//   nested, f below e (a >= b):  E[J_e J_f] = q(a), E[J_e K_f] = 0,
//                                E[K_e J_f] = k(a - b), E[K_e K_f] = k(b).
// Var(PD) = sum_e sum_f l_e l_f cov(e, f) is computed as the sum over all
// ordered pairs as if they were disjoint, grouped by clade sizes
// (O(D^2) for D distinct clade sizes), corrected for the pairs of an edge with
// itself and for nested pairs, found by walking up from each edge (O(sum of
// the depths of the edges)).

static inline double lchoose_safe(double m, double n) {
  return R::lchoose(m, n);
}

// [[Rcpp::export]]
List pd_cpp(const IntegerVector& parent, const IntegerVector& child,
            const NumericVector& len, const int ntip, const int nnode,
            const IntegerVector& tip_col, const NumericMatrix& comm,
            const IntegerVector& ns, const bool rooted) {
  // edges in postorder (ape's numbering: tips 1..ntip, nodes after)
  const int ne = parent.size();
  const int nn = ntip + nnode;
  std::vector<int> edge_of_node(nn + 1, -1);
  for (int e = 0; e < ne; e++) edge_of_node[child[e]] = e;

  // species of the pool below each edge
  std::vector<int> cnt(nn + 1, 0);
  for (int t = 1; t <= ntip; t++) cnt[t] = tip_col[t - 1] >= 0;
  std::vector<int> s(ne);
  for (int e = 0; e < ne; e++) {
    s[e] = cnt[child[e]];
    cnt[parent[e]] += cnt[child[e]];
  }
  const int N = cnt[parent[ne - 1]];  // the root is the parent of the last edge

  // the edges with species of the pool below (the others never count),
  // in postorder, with the index of the edge above each one (-1 at the root)
  std::vector<int> rel;
  for (int e = 0; e < ne; e++) if (s[e] > 0) rel.push_back(e);
  const int nr = rel.size();
  std::vector<int> pos(ne, -1);
  for (int k = 0; k < nr; k++) pos[rel[k]] = k;
  std::vector<int> up(nr, -1);
  std::vector<double> l(nr);
  std::vector<int> sr(nr);
  for (int k = 0; k < nr; k++) {
    const int e = rel[k];
    const int pe = edge_of_node[parent[e]];
    up[k] = pe >= 0 ? pos[pe] : -1;
    l[k] = len[e];
    sr[k] = s[e];
  }

  // observed PD
  const int m = comm.nrow();
  NumericVector PD(m);
  IntegerVector SR(m);
  std::vector<int> c(nn + 1, 0);
  for (int i = 0; i < m; i++) {
    Rcpp::checkUserInterrupt();
    std::fill(c.begin(), c.end(), 0);
    int n = 0;
    for (int t = 1; t <= ntip; t++) {
      const int col = tip_col[t - 1];
      if (col >= 0 && comm(i, col) > 0) { c[t] = 1; n++; }
    }
    double pd = 0;
    for (int k = 0; k < nr; k++) {
      const int e = rel[k];
      const int ce = c[child[e]];
      c[parent[e]] += ce;
      if (ce > 0 && (rooted || ce < n)) pd += l[k];
    }
    PD[i] = pd;
    SR[i] = n;
  }

  // edge lengths summed by clade size
  std::map<int, double> by_size;
  for (int k = 0; k < nr; k++) by_size[sr[k]] += l[k];
  std::vector<int> sizes;
  std::vector<double> L;
  for (auto& kv : by_size) { sizes.push_back(kv.first); L.push_back(kv.second); }
  const int D = sizes.size();

  const int nq = ns.size();
  NumericVector mean(nq), var(nq);
  std::vector<double> q(2 * N + 2), kk(N + 1);
  for (int j = 0; j < nq; j++) {
    Rcpp::checkUserInterrupt();
    const int n = ns[j];
    if (n < 1 || n > N) { mean[j] = NA_REAL; var[j] = NA_REAL; continue; }
    const double lcN = lchoose_safe(N, n);
    for (int a = 0; a <= 2 * N + 1; a++)
      q[a] = (N - a >= n) ? std::exp(lchoose_safe(N - a, n) - lcN) : 0.0;
    for (int a = 0; a <= N; a++)
      kk[a] = (a >= n) ? std::exp(lchoose_safe(a, n) - lcN) : 0.0;
    // probability that an edge with a species below counts
    auto p = [&](int a) { return rooted ? 1 - q[a] : 1 - q[a] - kk[a]; };
    auto cov_disjoint = [&](int a, int b) {
      if (rooted) return q[a + b] - q[a] * q[b];
      return (1 - q[a] - q[b] + q[a + b]) - p(a) * p(b);
    };
    auto cov_self = [&](int a) { const double pa = p(a); return pa * (1 - pa); };

    double mu = 0;
    for (int k = 0; k < nr; k++) mu += l[k] * p(sr[k]);
    double v = 0;
    for (int x = 0; x < D; x++) {
      double vx = 0;
      for (int y = 0; y < D; y++) vx += L[y] * cov_disjoint(sizes[x], sizes[y]);
      v += L[x] * vx;
    }
    for (int k = 0; k < nr; k++) {
      const int b = sr[k];
      v += l[k] * l[k] * (cov_self(b) - cov_disjoint(b, b));
      // cov_nested(a, b) - cov_disjoint(a, b) = q(a) - q(a + b) (rooted),
      // plus k(a - b) - k(a) (unrooted). Going up, a grows: once a > N - n,
      // q(a) = q(a + b) = 0, and for rooted PD the remaining terms are zero.
      double vk = 0;
      for (int a_k = up[k]; a_k >= 0; a_k = up[a_k]) {
        const int a = sr[a_k];
        if (rooted) {
          if (a > N - n) break;
          vk += l[a_k] * (q[a] - q[a + b]);
        } else {
          vk += l[a_k] * (q[a] - q[a + b] + kk[a - b] - kk[a]);
        }
      }
      v += 2 * l[k] * vk;
    }
    mean[j] = mu;
    var[j] = v;
  }
  return List::create(_["PD"] = PD, _["SR"] = SR, _["mean"] = mean,
                      _["var"] = var, _["N"] = N);
}

// Branch length shared by each pair of sites, with rooted PD (the branches
// between the species of a site and the root): an m x m matrix S with
// S[i, j] the length of the edges with species of both site i and site j below
// them, and S[i, i] the PD of site i. Edges in postorder.
// [[Rcpp::export]]
NumericMatrix shared_pd_cpp(const IntegerVector& parent, const IntegerVector& child,
                            const NumericVector& len, const int ntip, const int nnode,
                            const IntegerVector& tip_col, const NumericMatrix& comm) {
  const int ne = parent.size();
  const int nn = ntip + nnode;
  const int m = comm.nrow();
  std::vector<int> edge_of_node(nn + 1, -1);
  for (int e = 0; e < ne; e++) edge_of_node[child[e]] = e;

  // the sites with species below each edge (in increasing order)
  std::vector<std::vector<int>> sites(ne);
  std::vector<char> c(nn + 1);
  for (int i = 0; i < m; i++) {
    Rcpp::checkUserInterrupt();
    std::fill(c.begin(), c.end(), 0);
    for (int t = 1; t <= ntip; t++) {
      const int col = tip_col[t - 1];
      if (col >= 0 && comm(i, col) > 0) c[t] = 1;
    }
    for (int e = 0; e < ne; e++) {
      if (c[child[e]]) { c[parent[e]] = 1; sites[e].push_back(i); }
    }
  }

  // an edge with the same sites as the edge above it adds its length to that
  // edge (the sites below an edge are a subset of those of the edge above, so
  // they are the same if there are as many); postorder carries the lengths up
  // chains of such edges
  std::vector<double> l(len.begin(), len.end());
  for (int e = 0; e < ne; e++) {
    const int pe = edge_of_node[parent[e]];
    if (pe >= 0 && !sites[e].empty() && sites[pe].size() == sites[e].size()) {
      l[pe] += l[e];
      l[e] = 0;
      std::vector<int>().swap(sites[e]);  // edges above e are later in postorder
    }
  }

  NumericMatrix S(m, m);
  double* s = S.begin();
  for (int e = 0; e < ne; e++) {
    const std::vector<int>& L = sites[e];
    const int K = L.size();
    if (K == 0 || l[e] == 0) continue;
    if (e % 64 == 0) Rcpp::checkUserInterrupt();
    const double le = l[e];
    for (int a = 0; a < K; a++) {
      double* col = s + (std::size_t)L[a] * m;  // column L[a], rows L[b] >= L[a]
      for (int b = a; b < K; b++) col[L[b]] += le;
    }
  }
  for (int j = 0; j < m; j++)
    for (int i = j + 1; i < m; i++) S(j, i) = S(i, j);
  return S;
}
