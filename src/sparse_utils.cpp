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
