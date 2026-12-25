// Log densities of the families of R/pglmm-family.R (see the formulas there)
// with their derivatives in the linear predictor eta (g: score, w: minus the
// second derivative, dw = dw / deta) and in the dispersion parameters, in one
// pass over the observations. These functions are called at each iteration of
// the search for the mode, where the gamma functions and the mixtures of
// zero-inflated families took most of the time of the fits.
#include <Rcpp.h>
using namespace Rcpp;

namespace {

// lgamma and its first three derivatives (digamma, trigamma and psigamma(, 2)):
// recurrence to x >= 10, then the asymptotic series. NaN for x <= 0 (e.g. when
// eta overflows at a trial point of the mode search, which is then rejected).
struct Gammas { double l, d1, d2, d3; };

inline Gammas gammas(double x) {
  Gammas out;
  if (!(x > 0)) {
    out.l = out.d1 = out.d2 = out.d3 = R_NaN;
    return out;
  }
  double prod = 1, s1 = 0, s2 = 0, s3 = 0;
  while (x < 10) {
    const double u = 1 / x, u2 = u * u;
    prod *= x;
    s1 += u;
    s2 += u2;
    s3 += u2 * u;
    x += 1;
  }
  const double lx = std::log(x), u = 1 / x, v = u * u;
  out.l = (x - 0.5) * lx - x + M_LN_SQRT_2PI +
    u * (1. / 12 - v * (1. / 360 - v * (1. / 1260 - v * (1. / 1680 - v * (1. / 1188 - v * (691. / 360360 - v / 156)))))) -
    std::log(prod);
  out.d1 = lx - 0.5 * u -
    v * (1. / 12 - v * (1. / 120 - v * (1. / 252 - v * (1. / 240 - v * (1. / 132 - v * (691. / 32760 - v / 12)))))) - s1;
  out.d2 = u + 0.5 * v +
    u * v * (1. / 6 - v * (1. / 30 - v * (1. / 42 - v * (1. / 30 - v * (5. / 66 - v * (691. / 2730 - v * 7. / 6)))))) + s2;
  out.d3 = -v - u * v -
    v * v * (1. / 2 - v * (1. / 6 - v * (1. / 6 - v * (3. / 10 - v * (5. / 6 - v * (691. / 210 - v * 35. / 2)))))) - 2 * s3;
  return out;
}

// The differences of these functions between y + a and a. sums: as sums over
// k < y (integers), without cancellation for large a.
inline Gammas gammas_diff(double a, double y, bool sums) {
  Gammas out;
  if (!(a > 0)) {
    out.l = out.d1 = out.d2 = out.d3 = R_NaN;
    return out;
  }
  if (!sums) {
    const Gammas ga = gammas(a), gy = gammas(y + a);
    out.l = gy.l - ga.l;
    out.d1 = gy.d1 - ga.d1;
    out.d2 = gy.d2 - ga.d2;
    out.d3 = gy.d3 - ga.d3;
    return out;
  }
  out.l = out.d1 = out.d2 = out.d3 = 0;
  const int ny = (int) std::floor(y + 0.5);
  double prod = 1;
  for (int k = 0; k < ny; k++) {
    const double x = a + k, u = 1 / x, u2 = u * u;
    prod *= x;
    if (prod > 1e150 || prod < 1e-150) { // (a single log for most observations)
      out.l += std::log(prod);
      prod = 1;
    }
    out.d1 += u;
    out.d2 -= u2;
    out.d3 += 2 * u2 * u;
  }
  out.l += std::log(prod);
  return out;
}

inline double plogis1(double x) { return 1 / (1 + std::exp(-x)); }

// vectors of length n, or one value for all observations
struct Recycled {
  const double* p;
  bool one;
  Recycled(const NumericVector& x, R_xlen_t n, const char* name) : p(REAL(x)), one(x.size() == 1) {
    if (!one && x.size() != n) stop("%s: wrong length", name);
  }
  double operator[](R_xlen_t i) const { return one ? p[0] : p[i]; }
};

} // namespace

// lgamma, digamma, trigamma and psigamma(, 2) of x (for the tests)
// [[Rcpp::export]]
NumericMatrix gammas_cpp(const NumericVector& x) {
  const R_xlen_t n = x.size();
  NumericMatrix out(n, 4);
  for (R_xlen_t i = 0; i < n; i++) {
    const Gammas g = gammas(x[i]);
    out(i, 0) = g.l;
    out(i, 1) = g.d1;
    out(i, 2) = g.d2;
    out(i, 3) = g.d3;
  }
  return out;
}

// Beta family: ly = log(y), l1y = log(1 - y), P = 1 / phi the precision.
// dphi = TRUE: the derivatives in P of log p (sum), g and w instead.
// [[Rcpp::export]]
List family_beta_cpp(const NumericVector& eta, double P, const NumericVector& ly, const NumericVector& l1y,
                     const NumericVector& wt, bool dphi) {
  const R_xlen_t n = eta.size();
  if (ly.size() != n || l1y.size() != n) stop("family_beta: lengths differ");
  const Recycled wts(wt, n, "wt");
  const Gammas gP = gammas(P);
  NumericVector m(dphi ? 0 : n), g(n), w(n), dw(dphi ? 0 : n);
  double sum = 0;
  for (R_xlen_t i = 0; i < n; i++) {
    const double mu = plogis1(eta[i]), mu1 = plogis1(-eta[i]); // (1 - mu is 0 for eta > 37)
    const double f = mu * mu1, f1 = f * (1 - 2 * mu), a = mu * P, b = mu1 * P, wi = wts[i];
    const Gammas A = gammas(a), B = gammas(b);
    const double T1 = ly[i] - l1y[i] - A.d1 + B.d1, U2 = A.d2 + B.d2;
    if (dphi) {
      const double V2 = -mu * A.d2 + mu1 * B.d2, V3 = mu * A.d3 + mu1 * B.d3; // dT1 / dP, dU2 / dP
      sum += wi * (gP.d1 - mu * A.d1 - mu1 * B.d1 + mu * ly[i] + mu1 * l1y[i]);
      g[i] = wi * f * (T1 + P * V2);
      w[i] = wi * (2 * P * U2 * f * f + P * P * f * f * V3 - f1 * (T1 + P * V2));
    } else {
      const double f2 = f * ((1 - 2 * mu) * (1 - 2 * mu) - 2 * f), U3 = A.d3 - B.d3;
      sum += wi * (gP.l - A.l - B.l + (a - 1) * ly[i] + (b - 1) * l1y[i]);
      m[i] = mu;
      g[i] = wi * P * T1 * f;
      w[i] = -wi * (P * T1 * f1 - P * P * U2 * f * f);
      dw[i] = -wi * (P * T1 * f2 - 3 * P * P * U2 * f * f1 - P * P * P * U3 * f * f * f);
    }
  }
  if (dphi) return List::create(_["lphi"] = sum, _["gphi"] = g, _["wphi"] = w);
  return List::create(_["m"] = m, _["g"] = g, _["w"] = w, _["dw"] = dw, _["logp"] = sum);
}

// Beta-binomial family: y successes and nf failures, P the precision (log p
// and its derivative in P without the terms that depend on P only).
// dphi = TRUE: the derivatives in P instead.
// [[Rcpp::export]]
List family_betabinomial_cpp(const NumericVector& eta, double P, const NumericVector& y, const NumericVector& nf,
                             bool sums, bool dphi) {
  const R_xlen_t n = eta.size();
  if (y.size() != n || nf.size() != n) stop("family_betabinomial: lengths differ");
  NumericVector m(dphi ? 0 : n), g(n), w(n), dw(dphi ? 0 : n);
  double sum = 0;
  for (R_xlen_t i = 0; i < n; i++) {
    const double p = plogis1(eta[i]), p1 = plogis1(-eta[i]), f = p * p1, f1 = f * (1 - 2 * p);
    const Gammas A = gammas_diff(p * P, y[i], sums), B = gammas_diff(p1 * P, nf[i], sums);
    const double D1 = A.d1 - B.d1, S2 = A.d2 + B.d2;
    if (dphi) {
      const double dD1 = p * A.d2 - p1 * B.d2, dS2 = p * A.d3 + p1 * B.d3; // d D1 / dP, d S2 / dP
      sum += p * A.d1 + p1 * B.d1;
      g[i] = f * D1 + P * f * dD1;
      w[i] = -(f1 * D1 + P * f1 * dD1 + 2 * P * f * f * S2 + P * P * f * f * dS2);
    } else {
      const double f2 = f * ((1 - 2 * p) * (1 - 2 * p) - 2 * f), S3 = A.d3 - B.d3;
      sum += A.l + B.l;
      m[i] = (y[i] + nf[i]) * p;
      g[i] = P * f * D1;
      w[i] = -(P * f1 * D1 + P * P * f * f * S2);
      dw[i] = -(P * f2 * D1 + 3 * P * P * f * f1 * S2 + P * P * P * f * f * f * S3);
    }
  }
  if (dphi) return List::create(_["lphi"] = sum, _["gphi"] = g, _["wphi"] = w);
  return List::create(_["m"] = m, _["g"] = g, _["w"] = w, _["dw"] = dw, _["logp"] = sum);
}

// Negative binomial family (phi = 1 / theta), log p and its derivative in phi
// without the sums over k < y (which do not depend on eta).
// dphi = TRUE: the derivatives in phi instead.
// [[Rcpp::export]]
List family_nbinomial_cpp(const NumericVector& eta, double phi, const NumericVector& y, const NumericVector& wt,
                          bool dphi) {
  const R_xlen_t n = eta.size();
  if (y.size() != n) stop("family_nbinomial: lengths differ");
  const Recycled wts(wt, n, "wt");
  NumericVector m(dphi ? 0 : n), g(n), w(n), dw(dphi ? 0 : n);
  double sum = 0;
  for (R_xlen_t i = 0; i < n; i++) {
    const double mu = std::exp(eta[i]), x = phi * mu, d = 1 + x, wi = wts[i], yi = y[i];
    if (dphi) {
      // (log(1 + x) - x / (1 + x)) / phi^2, with its series for small x
      const double f = x < 1e-3 ? mu * mu * (0.5 - 2 * x / 3 + 0.75 * x * x - 0.8 * x * x * x) :
        (std::log1p(x) - x / d) / (phi * phi);
      sum += wi * (f - yi * mu / d);
      g[i] = -wi * (yi - mu) * mu / (d * d);
      w[i] = wi * mu * (yi - 2 * mu - x * yi) / (d * d * d);
    } else {
      if (phi > 0) {
        const double l = std::log1p(x);
        sum += wi * (yi * (eta[i] - l) - l / phi);
      } else {
        sum += wi * (yi * eta[i] - mu);
      }
      m[i] = mu;
      g[i] = wi * (yi - mu) / d;
      w[i] = wi * mu * (1 + phi * yi) / (d * d);
      dw[i] = w[i] * (1 - x) / d;
    }
  }
  if (dphi) return List::create(_["lphi"] = sum, _["gphi"] = g, _["wphi"] = w);
  return List::create(_["m"] = m, _["g"] = g, _["w"] = w, _["dw"] = dw, _["logp"] = sum);
}

namespace {

// A zero of a zero-inflated family: the log probability l0 of a zero of the
// count distribution and its derivatives a1, a2, a3 in eta, those in
// q = 1 / theta (negative binomial), and with the probability zi of zero
// inflation, L0 = log(zi + (1 - zi) p0) and r = (1 - zi) p0 / exp(L0).
// kind: 0 poisson, 1 negative binomial, 2 binomial (size: number of trials)
struct Zero {
  double l0, a1, a2, a3, dl0, da1, da2, L0, r;
  Zero(int kind, double eta, double q, double size, double lzi, double l1zi) : dl0(0), da1(0), da2(0) {
    if (kind == 2) {
      const double p = plogis1(eta), v = p * plogis1(-eta);
      l0 = -size * (std::max(eta, 0.0) + std::log1p(std::exp(-std::fabs(eta))));
      a1 = -size * p;
      a2 = -size * v;
      a3 = -size * v * (1 - 2 * p);
    } else {
      const double m = std::exp(eta);
      if (kind == 1) {
        const double x = q * m, d = 1 + x;
        const double l = std::log1p(x);
        l0 = q > 0 ? -l / q : -m;
        a1 = -m / d;
        a2 = a1 / d;
        a3 = a2 * (1 - x) / d;
        dl0 = x < 1e-3 ? m * m * (0.5 - 2 * x / 3 + 0.75 * x * x - 0.8 * x * x * x) : (l - x / d) / (q * q);
        da1 = m * m / (d * d);
        da2 = 2 * da1 / d;
      } else {
        l0 = a1 = a2 = a3 = -m;
      }
    }
    const double lc = l1zi + l0, a = std::max(lzi, lc);
    L0 = a + std::log(std::exp(lzi - a) + std::exp(lc - a));
    r = std::exp(lc - L0);
  }
};

} // namespace

// Zero-inflated families: the values of the count family (g, w, dw) with those
// of the zeros (rows: 1-based) replaced, and dlogp, the change of the sum of
// the log densities of the zeros. lzi, l1zi: log(zi) and log(1 - zi), one or
// one per observation; size: numbers of trials (binomial)
// [[Rcpp::export]]
List family_zeros_cpp(int kind, const NumericVector& eta, double q, const IntegerVector& rows,
                      const NumericVector& size, const NumericVector& lzi, const NumericVector& l1zi,
                      const NumericVector& wt, const NumericVector& g0, const NumericVector& w0,
                      const NumericVector& dw0) {
  const R_xlen_t n = eta.size();
  if (g0.size() != n || w0.size() != n || dw0.size() != n) stop("family_zeros: lengths differ");
  const Recycled sizes(size, n, "size"), lz(lzi, n, "lzi"), l1z(l1zi, n, "l1zi"), wts(wt, n, "wt");
  NumericVector g = clone(g0), w = clone(w0), dw = clone(dw0);
  double sum = 0;
  for (R_xlen_t j = 0; j < rows.size(); j++) {
    const R_xlen_t i = rows[j] - 1;
    if (i < 0 || i >= n) stop("family_zeros: row out of range");
    const Zero z(kind, eta[i], q, sizes[i], lz[i], l1z[i]);
    const double wi = wts[i], r = z.r, r1 = r * (1 - r);
    g[i] = wi * r * z.a1;
    w[i] = -wi * (r1 * z.a1 * z.a1 + r * z.a2);
    dw[i] = -wi * (r1 * (1 - 2 * r) * z.a1 * z.a1 * z.a1 + 3 * r1 * z.a1 * z.a2 + r * z.a3);
    sum += wi * (z.L0 - z.l0);
  }
  return List::create(_["g"] = g, _["w"] = w, _["dw"] = dw, _["dlogp"] = sum);
}

// The derivatives of the log densities, g and w of the zeros in the parameter
// of zi (lz, gz, wz; ldz: the log of dzi / d parameter) and, for the
// negative binomial, in q = 1 / theta (lq: the change of the sum of those of
// the count family; gq, wq: gq0 and wq0 of the count family with the zeros replaced).
// The vectors are over all observations (0 for y > 0 in lz, gz, wz)
// [[Rcpp::export]]
List family_zeros_dphi_cpp(int kind, const NumericVector& eta, double q, const IntegerVector& rows,
                           const NumericVector& size, const NumericVector& lzi, const NumericVector& l1zi,
                           const NumericVector& ldz, const NumericVector& wt, const NumericVector& gq0,
                           const NumericVector& wq0) {
  const R_xlen_t n = eta.size();
  const bool nb = kind == 1;
  if (nb && (gq0.size() != n || wq0.size() != n)) stop("family_zeros_dphi: lengths differ");
  const Recycled sizes(size, n, "size"), lz(lzi, n, "lzi"), l1z(l1zi, n, "l1zi"), ld(ldz, n, "ldz"), wts(wt, n, "wt");
  NumericVector outl(n), outg(n), outw(n), gq = clone(gq0), wq = clone(wq0);
  double lq = 0;
  for (R_xlen_t j = 0; j < rows.size(); j++) {
    const R_xlen_t i = rows[j] - 1;
    if (i < 0 || i >= n) stop("family_zeros_dphi: row out of range");
    const Zero z(kind, eta[i], q, sizes[i], lz[i], l1z[i]);
    const double wi = wts[i], r = z.r;
    // (in logs: zi or p0 can be tiny)
    const double dr = -std::exp(z.l0 + ld[i] - 2 * z.L0);
    outl[i] = wi * std::exp(std::log(-std::expm1(z.l0)) - z.L0 + ld[i]);
    outg[i] = wi * z.a1 * dr;
    outw[i] = -wi * dr * ((1 - 2 * r) * z.a1 * z.a1 + z.a2);
    if (nb) {
      const double drq = r * (1 - r) * z.dl0;
      lq += wi * (r - 1) * z.dl0;
      gq[i] = wi * (drq * z.a1 + r * z.da1);
      wq[i] = -wi * ((1 - 2 * r) * drq * z.a1 * z.a1 + 2 * r * (1 - r) * z.a1 * z.da1 + drq * z.a2 + r * z.da2);
    }
  }
  return List::create(_["lz"] = outl, _["gz"] = outg, _["wz"] = outw, _["lq"] = lq, _["gq"] = gq, _["wq"] = wq);
}
