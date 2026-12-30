// Small kernels of the sparse code (R/pglmm-sparse.R), fused loops over the
// entries of the pattern of M that would otherwise be several vector
// operations (each allocating a vector as long as the pattern) per
// evaluation of the likelihood.
#include <Rcpp.h>
using namespace Rcpp;

// Sums of x by group g (integers 1 to k)
// [[Rcpp::export]]
NumericVector group_sum_cpp(const NumericVector& x, const IntegerVector& g, int k) {
  const R_xlen_t n = x.size();
  if (g.size() != n) stop("group_sum: x and g have different lengths");
  NumericVector out(k);
  double* po = REAL(out);
  const double* px = REAL(x);
  const int* pg = INTEGER(g);
  for (R_xlen_t i = 0; i < n; i++) {
    const int gi = pg[i];
    if (gi == NA_INTEGER || gi < 1 || gi > k) stop("group_sum: group out of range");
    po[gi - 1] += px[i];
  }
  return out;
}

// Values of M = Q + Theta A Theta on its pattern: qx + theta[ti] theta[tj] ax
// (ti, tj: the terms, 1-based, of the row and column of each entry)
// [[Rcpp::export]]
NumericVector sparse_mvals_cpp(const NumericVector& qx, const NumericVector& ax,
                               const IntegerVector& ti, const IntegerVector& tj,
                               const NumericVector& theta) {
  const R_xlen_t n = qx.size();
  const int nt = theta.size();
  if (ax.size() != n || ti.size() != n || tj.size() != n) stop("sparse_mvals: lengths differ");
  NumericVector out(n);
  double* po = REAL(out);
  const double *pq = REAL(qx), *pa = REAL(ax), *th = REAL(theta);
  const int *pi = INTEGER(ti), *pj = INTEGER(tj);
  for (R_xlen_t k = 0; k < n; k++) {
    const int a = pi[k], b = pj[k];
    if (a < 1 || a > nt || b < 1 || b > nt) stop("sparse_mvals: term out of range");
    po[k] = pq[k] + th[a - 1] * th[b - 1] * pa[k];
  }
  return out;
}

// Derivatives of tr(M^-1 Theta A Theta)-type sums in the standard deviations
// theta of the terms: for each entry e (of the pattern of A, upper triangle)
// with value c_e = z_e w_e, out[ti_e] += c_e theta[tj_e] and
// out[tj_e] += c_e theta[ti_e] (z: entries of M^-1, w: multiplicity times
// the values of A, or of Z' W Z)
// [[Rcpp::export]]
NumericVector sparse_trace_terms_cpp(const NumericVector& z, const NumericVector& w,
                                     const IntegerVector& ti, const IntegerVector& tj,
                                     const NumericVector& theta) {
  const R_xlen_t n = z.size();
  const int nt = theta.size();
  if (w.size() != n || ti.size() != n || tj.size() != n) stop("sparse_trace_terms: lengths differ");
  NumericVector out(nt);
  double* po = REAL(out);
  const double *pz = REAL(z), *pw = REAL(w), *th = REAL(theta);
  const int *pi = INTEGER(ti), *pj = INTEGER(tj);
  for (R_xlen_t k = 0; k < n; k++) {
    const int a = pi[k], b = pj[k];
    if (a < 1 || a > nt || b < 1 || b > nt) stop("sparse_trace_terms: term out of range");
    const double c = pz[k] * pw[k];
    po[a - 1] += c * th[b - 1];
    po[b - 1] += c * th[a - 1];
  }
  return out;
}

// Products of a sparse matrix A (dgCMatrix slots p, i, x; nrow rows) with a
// vector: A v (mv) and A' v (tmv), without the dispatch and the conversions of
// the Matrix package (they are in the inner loops of the mode search)
// [[Rcpp::export]]
NumericVector csc_mv_cpp(const IntegerVector& p, const IntegerVector& i, const NumericVector& x,
                         int nrow, const NumericVector& v) {
  const int ncol = p.size() - 1;
  if (v.size() != ncol) stop("csc_mv: non-conformable arguments");
  NumericVector out(nrow);
  double* po = REAL(out);
  const int *pp = INTEGER(p), *pi = INTEGER(i);
  const double *px = REAL(x), *pv = REAL(v);
  for (int j = 0; j < ncol; j++) {
    const double vj = pv[j];
    if (vj == 0) continue;
    for (int t = pp[j]; t < pp[j + 1]; t++) po[pi[t]] += px[t] * vj;
  }
  return out;
}

// [[Rcpp::export]]
NumericVector csc_tmv_cpp(const IntegerVector& p, const IntegerVector& i, const NumericVector& x,
                          int nrow, const NumericVector& v) {
  const int ncol = p.size() - 1;
  if (v.size() != nrow) stop("csc_tmv: non-conformable arguments");
  NumericVector out(ncol);
  double* po = REAL(out);
  const int *pp = INTEGER(p), *pi = INTEGER(i);
  const double *px = REAL(x), *pv = REAL(v);
  for (int j = 0; j < ncol; j++) {
    double s = 0;
    for (int t = pp[j]; t < pp[j + 1]; t++) s += px[t] * pv[pi[t]];
    po[j] = s;
  }
  return out;
}

// A' B for a sparse matrix A (dgCMatrix slots) and a dense matrix B
// [[Rcpp::export]]
NumericMatrix csc_tmm_cpp(const IntegerVector& p, const IntegerVector& i, const NumericVector& x,
                          int nrow, const NumericMatrix& B) {
  const int ncol = p.size() - 1, k = B.ncol();
  if (B.nrow() != nrow) stop("csc_tmm: non-conformable arguments");
  NumericMatrix out(ncol, k);
  const int *pp = INTEGER(p), *pi = INTEGER(i);
  const double* px = REAL(x);
  for (int c = 0; c < k; c++) {
    const double* pb = REAL(B) + (R_xlen_t) c * nrow;
    double* po = REAL(out) + (R_xlen_t) c * ncol;
    for (int j = 0; j < ncol; j++) {
      double s = 0;
      for (int t = pp[j]; t < pp[j + 1]; t++) s += px[t] * pb[pi[t]];
      po[j] = s;
    }
  }
  return out;
}

// The values v2[e2] * v1[e1] of a Kronecker product (e2, e1: the 1-based
// positions of the two factors of each entry)
// [[Rcpp::export]]
NumericVector kron_values_cpp(const NumericVector& v2, const NumericVector& v1,
                              const IntegerVector& e2, const IntegerVector& e1) {
  const R_xlen_t n = e2.size();
  const int n1 = v1.size(), n2 = v2.size();
  if (e1.size() != n) stop("kron_values: lengths differ");
  NumericVector out(no_init(n));
  double* po = REAL(out);
  const double *p1 = REAL(v1), *p2 = REAL(v2);
  const int *i1 = INTEGER(e1), *i2 = INTEGER(e2);
  for (R_xlen_t k = 0; k < n; k++) {
    if (i1[k] < 1 || i1[k] > n1 || i2[k] < 1 || i2[k] > n2) stop("kron_values: position out of range");
    po[k] = p2[i2[k] - 1] * p1[i1[k] - 1];
  }
  return out;
}

// Trees pruned to the tips observed at each level (site) of another variable:
// see R/pglmm-prune.R. parent (1-based, 0: the root, which is not a node) and
// len: of the branch that ends at each node; order: the nodes, parents before
// their children.

// For one site: the state of each node (0: no observed descendant, 1: between
// two kept nodes, 2: kept), and for the nodes with state 1 or 2, the first
// kept node below (itself if kept) and the distance to it from the parent
static void prune_site(const IntegerVector& parent, const NumericVector& len,
                       const IntegerVector& order, const std::vector<char>& observed,
                       std::vector<int>& state, std::vector<int>& below,
                       std::vector<double>& dist) {
  const int n = parent.size();
  std::vector<int> count(n, 0), child(n, -1);
  for (int o = n - 1; o >= 0; o--) {
    const int k = order[o] - 1;
    if (observed[k] || count[k] >= 2) {
      state[k] = 2; below[k] = k; dist[k] = len[k];
    } else if (count[k] == 1) {
      state[k] = 1; below[k] = below[child[k]]; dist[k] = len[k] + dist[child[k]];
    } else {
      state[k] = 0; below[k] = -1; dist[k] = 0;
    }
    if (state[k] > 0 && parent[k] > 0) {
      count[parent[k] - 1]++;
      child[parent[k] - 1] = k;
    }
  }
}

static void check_tree(const IntegerVector& parent, const NumericVector& len, const IntegerVector& order) {
  const int n = parent.size();
  if (len.size() != n || order.size() != n) stop("prune_tree: lengths differ");
  for (int k = 0; k < n; k++) {
    if (parent[k] < 0 || parent[k] > n || order[k] < 1 || order[k] > n) stop("prune_tree: node out of range");
  }
}

// node, site: the nodes with observations. Returns the kept nodes (node, site;
// by site), the position of the closest kept ancestor of each (0: the root),
// and its distance
// [[Rcpp::export]]
List prune_tree_cpp(const IntegerVector& parent, const NumericVector& len, const IntegerVector& order,
                    const IntegerVector& node, const IntegerVector& site, const int n_site) {
  check_tree(parent, len, order);
  const int n = parent.size();
  if (node.size() != site.size()) stop("prune_tree: lengths differ");
  std::vector<std::vector<int> > by_site(n_site);
  for (R_xlen_t i = 0; i < node.size(); i++) {
    if (node[i] < 1 || node[i] > n || site[i] < 1 || site[i] > n_site) stop("prune_tree: observation out of range");
    by_site[site[i] - 1].push_back(node[i] - 1);
  }
  std::vector<int> out_node, out_site, out_anc, state(n), below(n), pos(n);
  std::vector<double> out_len, dist(n);
  for (int s = 0; s < n_site; s++) {
    std::vector<char> observed(n, 0);
    for (size_t i = 0; i < by_site[s].size(); i++) observed[by_site[s][i]] = 1;
    prune_site(parent, len, order, observed, state, below, dist);
    // pos: the position of the closest kept node at or above each node
    for (int o = 0; o < n; o++) {
      const int k = order[o] - 1;
      const int up = parent[k] > 0 ? pos[parent[k] - 1] : 0;
      pos[k] = up;
      if (state[k] == 2) {
        // the distance from the kept ancestor: that of the highest node of the path
        int top = k;
        while (parent[top] > 0 && state[parent[top] - 1] != 2) top = parent[top] - 1;
        out_node.push_back(k + 1); out_site.push_back(s + 1);
        out_anc.push_back(up); out_len.push_back(dist[top]);
        pos[k] = out_node.size();
      }
    }
  }
  return List::create(_["node"] = out_node, _["site"] = out_site, _["ancestor"] = out_anc, _["len"] = out_len);
}

// The values of all nodes (rows) at each site (columns) from those u of the
// kept nodes (node, site of prune_tree_cpp()): their conditional means, i.e.
// linear along the branches between kept nodes, and those of the parents for
// the nodes without observed descendants
// [[Rcpp::export]]
NumericMatrix unprune_tree_cpp(const IntegerVector& parent, const NumericVector& len, const IntegerVector& order,
                               const IntegerVector& node, const IntegerVector& site, const NumericVector& u,
                               const int n_site) {
  check_tree(parent, len, order);
  const int n = parent.size();
  if (node.size() != site.size() || node.size() != u.size()) stop("unprune_tree: lengths differ");
  NumericMatrix out(n, n_site);
  std::vector<int> state(n), below(n);
  std::vector<double> dist(n);
  R_xlen_t i = 0;
  for (int s = 0; s < n_site; s++) {
    std::vector<char> kept(n, 0);
    for (; i < node.size() && site[i] == s + 1; i++) {
      if (node[i] < 1 || node[i] > n) stop("unprune_tree: node out of range");
      kept[node[i] - 1] = 1;
      out(node[i] - 1, s) = u[i];
    }
    prune_site(parent, len, order, kept, state, below, dist);
    for (int o = 0; o < n; o++) {
      const int k = order[o] - 1;
      if (state[k] == 2) continue;
      const double up = parent[k] > 0 ? out(parent[k] - 1, s) : 0.0;
      out(k, s) = state[k] == 0 ? up : up + (out(below[k], s) - up) * len[k] / dist[k];
    }
  }
  if (i != node.size()) stop("unprune_tree: the nodes are not sorted by site");
  return out;
}

// Latent factors (pglmm_latent_update()): the products x[a] * x[b] of pairs of values of Z, at
// their positions (all the indices start at 1)
// [[Rcpp::export]]
NumericVector latent_products_cpp(const NumericVector& x, const IntegerVector& a, const IntegerVector& b,
                                  const IntegerVector& position) {
  const R_xlen_t n = a.size();
  if (b.size() != n || position.size() != n) stop("latent_products: different lengths");
  NumericVector out(n);
  for (R_xlen_t i = 0; i < n; ++i) out[position[i] - 1] = x[a[i] - 1] * x[b[i] - 1];
  return out;
}

// Gradient over the loadings (pglmm_latent_grad()): the sums over the values of Z that are
// loadings of u_i v_c + g_i lambda_c, minus those over the pairs of values of the
// same row of wt_i Minv theta z (all the indices start at 1)
// [[Rcpp::export]]
NumericVector latent_grad_cpp(int n_loadings, const IntegerVector& loading, const IntegerVector& row,
                              const IntegerVector& col, const NumericVector& u, const NumericVector& v,
                              const NumericVector& g, const NumericVector& lambda,
                              const IntegerVector& pair_loading, const IntegerVector& pair_other,
                              const IntegerVector& pair_entry, const IntegerVector& pair_row,
                              const IntegerVector& pair_term, const NumericVector& wt, const NumericVector& Minv,
                              const NumericVector& theta, const NumericVector& x) {
  NumericVector out(n_loadings);
  const R_xlen_t n = loading.size(), n_pairs = pair_loading.size();
  if (row.size() != n || col.size() != n || pair_other.size() != n_pairs || pair_entry.size() != n_pairs ||
      pair_row.size() != n_pairs || pair_term.size() != n_pairs) stop("latent_grad: different lengths");
  for (R_xlen_t i = 0; i < n; ++i) {
    const int r = row[i] - 1, c = col[i] - 1;
    out[loading[i] - 1] += u[r] * v[c] + g[r] * lambda[c];
  }
  for (R_xlen_t i = 0; i < n_pairs; ++i) {
    out[pair_loading[i] - 1] -= wt[pair_row[i] - 1] * Minv[pair_entry[i] - 1] * theta[pair_term[i] - 1] *
      x[pair_other[i] - 1];
  }
  return out;
}

// Simulated loadings and scores of latent factors (R/pglmm-latent-mcmc.R), for the rows i with the
// species or site ia[i] in A and ib[i] in B (indices starting at 1): sum_k A(ia, k) B(ib, k) ...
// [[Rcpp::export]]
NumericVector latent_row_products_cpp(const NumericMatrix& A, const NumericMatrix& B, const IntegerVector& ia,
                                      const IntegerVector& ib) {
  const R_xlen_t n = ia.size();
  if (ib.size() != n || A.ncol() != B.ncol()) stop("latent_row_products: different sizes");
  NumericVector out(n);
  for (int k = 0; k < A.ncol(); ++k) {
    const double *a = &A(0, k), *b = &B(0, k);
    for (R_xlen_t i = 0; i < n; ++i) out[i] += a[ia[i] - 1] * b[ib[i] - 1];
  }
  return out;
}

// ... the sums over the rows of each group of w B(ib, k) B(ib, l) (one k x k matrix per row, by column) ...
// [[Rcpp::export]]
NumericMatrix latent_group_crossprod_cpp(const NumericMatrix& B, const IntegerVector& ib, const NumericVector& w,
                                         const IntegerVector& group, int n_groups) {
  const R_xlen_t n = ib.size();
  if (w.size() != n || group.size() != n) stop("latent_group_crossprod: different lengths");
  const int K = B.ncol();
  NumericMatrix out(n_groups, K * K);
  for (int k = 0; k < K; ++k) {
    for (int l = 0; l <= k; ++l) {
      const double *a = &B(0, k), *b = &B(0, l);
      double *to = &out(0, k * K + l);
      for (R_xlen_t i = 0; i < n; ++i) to[group[i] - 1] += w[i] * a[ib[i] - 1] * b[ib[i] - 1];
      if (l < k) for (int j = 0; j < n_groups; ++j) out(j, l * K + k) = to[j];
    }
  }
  return out;
}

// ... and of g B(ib, k)
// [[Rcpp::export]]
NumericMatrix latent_group_score_cpp(const NumericMatrix& B, const IntegerVector& ib, const NumericVector& g,
                                     const IntegerVector& group, int n_groups) {
  const R_xlen_t n = ib.size();
  if (g.size() != n || group.size() != n) stop("latent_group_score: different lengths");
  NumericMatrix out(n_groups, B.ncol());
  for (int k = 0; k < B.ncol(); ++k) {
    const double *b = &B(0, k);
    double *to = &out(0, k);
    for (R_xlen_t i = 0; i < n; ++i) to[group[i] - 1] += g[i] * b[ib[i] - 1];
  }
  return out;
}

// The updates of the scores or loadings (value: one row per group, e.g. a site) of latent factors
// given the other ones (R/pglmm-latent-mcmc.R), independent among groups:
//   delta = a move + sqrt(2 a - a^2) U^-1 z,  move = H^-1 (sum_i g_i b_i - precision value),
// with H = U' U = sum_i w_i b_i b_i' + precision I over the rows i of the group and b_i the row of
// other of observation i. rows: the positions of these observations in eta. The new values are
// proposed by latent_propose_cpp(), and accepted or not by latent_accept_cpp(), after their
// density l_new and its derivative g_new are computed.
// [[Rcpp::export]]
List latent_propose_cpp(const NumericMatrix& value, const NumericMatrix& other, const IntegerVector& of_other,
                        const IntegerVector& group, const IntegerVector& rows, const NumericVector& w,
                        const NumericVector& g, const NumericVector& eta, double precision, double a,
                        const NumericMatrix& z) {
  const R_xlen_t n = group.size();
  const int K = value.ncol(), m = value.nrow();
  if (other.ncol() != K || z.ncol() != K || z.nrow() != m || of_other.size() != n || rows.size() != n || w.size() != n || g.size() != eta.size()) {
    stop("latent_propose: different sizes");
  }
  // (one column per group, for the memory cache; b: the rows of other, by column)
  const int no = other.nrow();
  std::vector<double> b(static_cast<size_t>(no) * K);
  for (int k = 0; k < K; ++k) for (int j = 0; j < no; ++j) b[static_cast<size_t>(j) * K + k] = other(j, k);
  NumericMatrix U(K * K, m), move(K, m), delta(K, m);
  for (R_xlen_t i = 0; i < n; ++i) {
    const double *bi = &b[static_cast<size_t>(of_other[i] - 1) * K];
    double *H = &U(0, group[i] - 1), *s = &move(0, group[i] - 1);
    const double gi = g[rows[i] - 1];
    for (int k = 0; k < K; ++k) {
      s[k] += gi * bi[k];
      const double wb = w[i] * bi[k];
      for (int l = 0; l <= k; ++l) H[k * K + l] += wb * bi[l];
    }
  }
  const double noise = std::sqrt(2 * a - a * a);
  NumericMatrix proposed(m, K);
  std::vector<double> e(K);
  for (int j = 0; j < m; ++j) {
    double *H = &U(0, j), *s = &move(0, j);
    // the Cholesky factor in the upper triangle
    for (int c = 0; c < K; ++c) {
      H[c * K + c] += precision;
      for (int r = 0; r <= c; ++r) {
        double sum = H[c * K + r];
        for (int l = 0; l < r; ++l) sum -= H[r * K + l] * H[c * K + l];
        H[c * K + r] = r == c ? std::sqrt(sum) : sum / H[r * K + r];
      }
    }
    for (int k = 0; k < K; ++k) s[k] -= precision * value(j, k);
    for (int r = 0; r < K; ++r) {
      for (int l = 0; l < r; ++l) s[r] -= H[r * K + l] * s[l];
      s[r] /= H[r * K + r];
    }
    for (int r = K - 1; r >= 0; --r) {
      double q = z(j, r);
      for (int l = r + 1; l < K; ++l) {
        s[r] -= H[l * K + r] * s[l];
        q -= H[l * K + r] * e[l];
      }
      s[r] /= H[r * K + r];
      e[r] = q / H[r * K + r];
    }
    for (int k = 0; k < K; ++k) {
      delta(k, j) = a * s[k] + noise * e[k];
      proposed(j, k) = value(j, k) + delta(k, j);
    }
  }
  NumericVector eta_new = clone(eta);
  for (R_xlen_t i = 0; i < n; ++i) {
    const double *bi = &b[static_cast<size_t>(of_other[i] - 1) * K], *d = &delta(0, group[i] - 1);
    double sum = 0;
    for (int k = 0; k < K; ++k) sum += bi[k] * d[k];
    eta_new[rows[i] - 1] += sum;
  }
  return List::create(_["value"] = proposed, _["eta"] = eta_new, _["U"] = U, _["move"] = move, _["delta"] = delta);
}

// log_u: the logarithms of uniform random numbers, one per group
// [[Rcpp::export]]
List latent_accept_cpp(const List& proposal, const NumericMatrix& value, const NumericMatrix& other,
                       const IntegerVector& of_other, const IntegerVector& group, const IntegerVector& rows,
                       const NumericVector& eta, const NumericVector& l, const NumericVector& g,
                       const NumericVector& l_new, const NumericVector& g_new, double precision, double a,
                       const NumericVector& log_u) {
  const R_xlen_t n = group.size();
  const int K = value.ncol(), m = value.nrow();
  const NumericMatrix proposed = proposal["value"], U = proposal["U"], move = proposal["move"], delta = proposal["delta"];
  const NumericVector eta_new = proposal["eta"];
  if (l_new.size() != eta.size() || g_new.size() != eta.size() || log_u.size() != m) stop("latent_accept: different sizes");
  NumericMatrix score(m, K);
  std::vector<double> ratio(m);
  for (R_xlen_t i = 0; i < n; ++i) ratio[group[i] - 1] += l_new[rows[i] - 1] - l[rows[i] - 1];
  for (int k = 0; k < K; ++k) {
    const double *b = &other(0, k);
    double *to = &score(0, k);
    for (R_xlen_t i = 0; i < n; ++i) to[group[i] - 1] += g_new[rows[i] - 1] * b[of_other[i] - 1];
  }
  const double noise2 = 2 * (2 * a - a * a);
  std::vector<double> s(K);
  std::vector<char> yes(m);
  double rate = 0;
  for (int j = 0; j < m; ++j) {
    const double *H = &U(0, j);
    double prior = 0, forward = 0, backward = 0;
    for (int k = 0; k < K; ++k) {
      s[k] = score(j, k) - precision * proposed(j, k);
      prior += value(j, k) * value(j, k) - proposed(j, k) * proposed(j, k);
    }
    for (int r = 0; r < K; ++r) {
      for (int c = 0; c < r; ++c) s[r] -= H[r * K + c] * s[c];
      s[r] /= H[r * K + r];
    }
    for (int r = K - 1; r >= 0; --r) {
      for (int c = r + 1; c < K; ++c) s[r] -= H[c * K + r] * s[c];
      s[r] /= H[r * K + r];
    }
    for (int r = 0; r < K; ++r) {
      double f = 0, b = 0;
      for (int c = r; c < K; ++c) {
        f += H[c * K + r] * (delta(c, j) - a * move(c, j));
        b += H[c * K + r] * (delta(c, j) + a * s[c]);
      }
      forward += f * f;
      backward += b * b;
    }
    const double log_ratio = ratio[j] + 0.5 * precision * prior + (forward - backward) / noise2;
    if (!R_FINITE(log_ratio)) continue;
    rate += log_ratio < 0 ? std::exp(log_ratio) : 1;
    yes[j] = log_u[j] < log_ratio;
  }
  NumericMatrix value_out = clone(value);
  for (int k = 0; k < K; ++k) for (int j = 0; j < m; ++j) if (yes[j]) value_out(j, k) = proposed(j, k);
  NumericVector eta_out = clone(eta), l_out = clone(l), g_out = clone(g);
  for (R_xlen_t i = 0; i < n; ++i) {
    if (!yes[group[i] - 1]) continue;
    const int r = rows[i] - 1;
    eta_out[r] = eta_new[r];
    l_out[r] = l_new[r];
    g_out[r] = g_new[r];
  }
  return List::create(_["value"] = value_out, _["eta"] = eta_out, _["l"] = l_out, _["g"] = g_out, _["rate"] = rate / m);
}
