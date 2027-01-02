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
// the depths of the edges)). Edges that count for all sets of n species, or for none, have no
// variance and are left out: with long ones, e.g. a stem that unrooted PD never includes, the rounding
// errors of their terms would be larger than the variance of the others. The covariances are those of
// J_e + K_e, whose terms keep their accuracy when they are small. err is the sum of the
// absolute values of all terms, for the rounding error of the variance.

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
  NumericVector mean(nq), var(nq), err(nq);
  std::vector<double> q(2 * N + 2), kk(N + 1);
  for (int j = 0; j < nq; j++) {
    Rcpp::checkUserInterrupt();
    const int n = ns[j];
    if (n < 1 || n > N) { mean[j] = NA_REAL; var[j] = NA_REAL; err[j] = NA_REAL; continue; }
    const double lcN = lchoose_safe(N, n);
    for (int a = 0; a <= 2 * N + 1; a++)
      q[a] = (N - a >= n) ? std::exp(lchoose_safe(N - a, n) - lcN) : 0.0;
    for (int a = 0; a <= N; a++)
      kk[a] = (a >= n) ? std::exp(lchoose_safe(a, n) - lcN) : 0.0;
    // probability that an edge with a species below does not count: r = q + k
    auto r = [&](int a) { return rooted ? q[a] : q[a] + kk[a]; };
    // whether this depends on the species drawn
    auto varies = [&](int a) {
      if (rooted) return a <= N - n;
      return n > 1 && a < N && (a <= N - n || a >= n);
    };
    double e = 0;  // the sum of the absolute values
    // E[(J_e + K_e) (J_f + K_f)] of disjoint edges
    auto joint = [&](int a, int b) { return rooted ? q[a + b] : q[a + b] + kk[a] + kk[b]; };

    double mu = 0;
    for (int k = 0; k < nr; k++) mu += l[k] * (1 - r(sr[k]));
    double v = 0;
    for (int x = 0; x < D; x++) {
      if (!varies(sizes[x])) continue;
      const double rx = r(sizes[x]);
      double vx = 0, ex = 0;
      for (int y = 0; y < D; y++) {
        if (!varies(sizes[y])) continue;
        const double E2 = joint(sizes[x], sizes[y]), rr = rx * r(sizes[y]);
        vx += L[y] * (E2 - rr);
        ex += L[y] * (E2 + rr);
      }
      v += L[x] * vx;
      e += L[x] * ex;
    }
    for (int k = 0; k < nr; k++) {
      const int b = sr[k];
      if (!varies(b)) continue;
      const double rb = r(b), jb = joint(b, b);
      v += l[k] * l[k] * (rb - jb);  // (of an edge with itself: E[(J + K)^2] = r)
      e += l[k] * l[k] * (rb + jb);
      // nested minus disjoint: q(a) - q(a + b) (rooted), plus k(a - b) - k(a) (unrooted).
      // Going up, a grows: once a > N - n, the remaining edges of rooted PD do not vary.
      double vk = 0, ek = 0;
      for (int a_k = up[k]; a_k >= 0; a_k = up[a_k]) {
        const int a = sr[a_k];
        if (!varies(a)) {
          if (rooted) break;
          continue;
        }
        const double plus = rooted ? q[a] : q[a] + kk[a - b];
        const double minus = rooted ? q[a + b] : q[a + b] + kk[a];
        vk += l[a_k] * (plus - minus);
        ek += l[a_k] * (plus + minus);
      }
      v += 2 * l[k] * vk;
      e += 2 * l[k] * ek;
    }
    err[j] = e;
    mean[j] = mu;
    var[j] = v;
  }
  return List::create(_["PD"] = PD, _["SR"] = SR, _["mean"] = mean,
                      _["var"] = var, _["N"] = N, _["err"] = err);
}

// Branch lengths shared by pairs of sites, for phylo_beta(). Each edge e has,
// for site i, a value x_ie: with presence = true, 1 if site i has species
// below e, else 0; otherwise the sum of the values (abundances) of the species
// of site i below e. Returns
//   A: an m x m matrix with A[i, j] = sum_e l_e min(x_ie, x_je), so that
//      A[i, i] = sum_e l_e x_ie (the PD of site i with presence = true);
//   multi: sum_e l_e (sum_i x_ie - max_i x_ie), the branch length shared
//      among all sites of the multiple-site indices (Baselga 2010, 2013).
// The edges are those of the rooted tree (with the branches to the root), in
// postorder. Only pairs of sites with x > 0 on an edge are visited.
// [[Rcpp::export]]
List beta_pd_cpp(const IntegerVector& parent, const IntegerVector& child,
                 const NumericVector& len, const int ntip, const int nnode,
                 const IntegerVector& tip_col, const NumericMatrix& comm,
                 const bool presence) {
  const int ne = parent.size();
  const int nn = ntip + nnode;
  const int m = comm.nrow();
  std::vector<int> edge_of_node(nn + 1, -1);
  for (int e = 0; e < ne; e++) edge_of_node[child[e]] = e;

  // the sites with x > 0 on each edge (in increasing order), their x, and the
  // sum of x over sites
  std::vector<std::vector<int>> sites(ne);
  std::vector<std::vector<double>> xs(ne);
  std::vector<double> tot(ne, 0.0);
  std::vector<double> x(nn + 1);
  for (int i = 0; i < m; i++) {
    Rcpp::checkUserInterrupt();
    std::fill(x.begin(), x.end(), 0.0);
    for (int t = 1; t <= ntip; t++) {
      const int col = tip_col[t - 1];
      if (col >= 0 && comm(i, col) > 0) x[t] = presence ? 1.0 : comm(i, col);
    }
    for (int e = 0; e < ne; e++) {
      const double xe = x[child[e]];
      if (xe > 0) {
        x[parent[e]] = presence ? 1.0 : x[parent[e]] + xe;
        sites[e].push_back(i);
        xs[e].push_back(xe);
        tot[e] += xe;
      }
    }
  }

  // an edge with the same values as the edge above it adds its length to that
  // edge. The values of an edge are at most those of the edge above, so they
  // are the same if the sites and the sums are. Postorder carries the lengths
  // up chains of such edges.
  std::vector<double> l(len.begin(), len.end());
  for (int e = 0; e < ne; e++) {
    const int pe = edge_of_node[parent[e]];
    if (pe >= 0 && !sites[e].empty() && sites[pe].size() == sites[e].size() &&
        tot[pe] == tot[e]) {
      l[pe] += l[e];
      l[e] = 0;
      std::vector<int>().swap(sites[e]);  // edges above e are later in postorder
      std::vector<double>().swap(xs[e]);
    }
  }

  NumericMatrix A(m, m);
  double* s = A.begin();
  double multi = 0;
  for (int e = 0; e < ne; e++) {
    const std::vector<int>& L = sites[e];
    const std::vector<double>& X = xs[e];
    const int K = L.size();
    if (K == 0 || l[e] == 0) continue;
    if (e % 64 == 0) Rcpp::checkUserInterrupt();
    const double le = l[e];
    multi += le * (tot[e] - *std::max_element(X.begin(), X.end()));
    for (int a = 0; a < K; a++) {
      double* col = s + (std::size_t)L[a] * m;  // column L[a], rows L[b] >= L[a]
      const double xa = X[a];
      if (presence) {
        for (int b = a; b < K; b++) col[L[b]] += le;
      } else {
        for (int b = a; b < K; b++) col[L[b]] += le * std::min(xa, X[b]);
      }
    }
  }
  for (int j = 0; j < m; j++)
    for (int i = j + 1; i < m; i++) A(j, i) = A(i, j);
  return List::create(_["A"] = A, _["multi"] = multi);
}

// Phylogenetic endemism (Rosauer et al. 2009) of each site (row of comm): the
// sum over the edges with a species of the site below them (to the root) of
// the edge length divided by the range of the edge, the number of sites with a
// species below it. Two passes over the sites: ranges, then sums. (The edges
// need not be in postorder.)
// [[Rcpp::export]]
NumericVector pe_cpp(const IntegerVector& parent, const IntegerVector& child,
                     const NumericVector& len, const int ntip, const int nnode,
                     const IntegerVector& tip_col, const NumericMatrix& comm) {
  const int ne = parent.size();
  const int nn = ntip + nnode;
  const int m = comm.nrow(), N = comm.ncol();
  // the tips of the species of each site, from one pass over the columns
  std::vector<int> tip_of_col(N, 0);
  for (int t = 1; t <= ntip; t++) if (tip_col[t - 1] >= 0) tip_of_col[tip_col[t - 1]] = t;
  std::vector<std::vector<int>> tips(m);
  for (int k = 0; k < N; k++) {
    if (!tip_of_col[k]) continue;
    const double* x = &comm(0, k);
    for (int i = 0; i < m; i++) if (x[i] > 0) tips[i].push_back(tip_of_col[k]);
  }
  // walk up from the tips of each site, stopping at the edges already seen
  // for it: each edge of the site once, the others not at all
  std::vector<int> edge_of_node(nn + 1, -1);
  for (int e = 0; e < ne; e++) edge_of_node[child[e]] = e;
  std::vector<int> range(ne, 0), seen(nn + 1, -1);
  NumericVector PE(m);
  for (int pass = 0; pass < 2; pass++) {
    std::fill(seen.begin(), seen.end(), -1);
    for (int i = 0; i < m; i++) {
      Rcpp::checkUserInterrupt();
      double pe = 0;
      for (int t : tips[i]) {
        for (int v = t; seen[v] != i; ) {
          seen[v] = i;
          const int e = edge_of_node[v];
          if (e < 0) break;  // the root
          if (pass == 0) range[e]++; else pe += len[e] / range[e];
          v = parent[e];
        }
      }
      if (pass == 1) PE[i] = pe;
    }
  }
  return PE;
}
