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

// p = plogis(x) and q = 1 - p, without cancellation, from one exponential
struct Logistic {
  double p, q, abs_x, e;
  explicit Logistic(double x) : abs_x(std::fabs(x)), e(std::exp(-abs_x)) {
    const double big = 1 / (1 + e), small = e * big;
    p = x >= 0 ? big : small;
    q = x >= 0 ? small : big;
    positive = x >= 0;
  }
  // log(p) (upper) or log(q)
  double log_p(bool upper) const { return (upper == positive ? 0 : -abs_x) - std::log1p(e); }
 private:
  bool positive;
};

// The log density of the beta distribution at one value (l), with its derivatives in eta
// (g, w, dw), or (beta_dphi()) the derivatives of l, g and w in the precision P
struct BetaTerms { double l, g, w, dw; };

inline BetaTerms beta_eta(const Logistic& mu, double P, const Gammas& gP, double ly, double l1y) {
  const double d = mu.q - mu.p, f = mu.p * mu.q, f1 = f * d, f2 = f * (d * d - 2 * f), a = mu.p * P, b = mu.q * P;
  const Gammas A = gammas(a), B = gammas(b);
  const double T1 = ly - l1y - A.d1 + B.d1, U2 = A.d2 + B.d2, U3 = A.d3 - B.d3;
  BetaTerms out;
  out.l = gP.l - A.l - B.l + (a - 1) * ly + (b - 1) * l1y;
  out.g = P * T1 * f;
  out.w = P * P * U2 * f * f - P * T1 * f1;
  out.dw = 3 * P * P * U2 * f * f1 + P * P * P * U3 * f * f * f - P * T1 * f2;
  return out;
}

inline BetaTerms beta_dphi(const Logistic& mu, double P, const Gammas& gP, double ly, double l1y) {
  const double f = mu.p * mu.q, f1 = f * (mu.q - mu.p);
  const Gammas A = gammas(mu.p * P), B = gammas(mu.q * P);
  const double T1 = ly - l1y - A.d1 + B.d1, U2 = A.d2 + B.d2;
  const double V2 = -mu.p * A.d2 + mu.q * B.d2, V3 = mu.p * A.d3 + mu.q * B.d3; // dT1 / dP, dU2 / dP
  BetaTerms out;
  out.l = gP.d1 - mu.p * A.d1 - mu.q * B.d1 + mu.p * ly + mu.q * l1y;
  out.g = f * (T1 + P * V2);
  out.w = 2 * P * U2 * f * f + P * P * f * f * V3 - f1 * (T1 + P * V2);
  out.dw = 0;
  return out;
}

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
    const Logistic mu(eta[i]);
    const BetaTerms b = dphi ? beta_dphi(mu, P, gP, ly[i], l1y[i]) : beta_eta(mu, P, gP, ly[i], l1y[i]);
    const double wi = wts[i];
    sum += wi * b.l;
    g[i] = wi * b.g;
    w[i] = wi * b.w;
    if (!dphi) {
      m[i] = mu.p;
      dw[i] = wi * b.dw;
    }
  }
  if (dphi) return List::create(_["lphi"] = sum, _["gphi"] = g, _["wphi"] = w);
  return List::create(_["m"] = m, _["g"] = g, _["w"] = w, _["dw"] = dw, _["logp"] = sum);
}

// Ordered beta family (see pglmm_family_ordbeta()): y, and ly and l1y as above (not used
// where y is 0 or 1); cut0, cut1: the cutpoints (has0, has1: whether the model has them);
// log_gap: log(1 - exp(-(cut1 - cut0))), the term of the values between 0 and 1 (0 with one
// cutpoint). dphi = TRUE: the derivatives in P, cut0 and cut1 (those the model has, in this
// order) of log p, g and w instead, without that of log_gap.
// [[Rcpp::export]]
List family_ordbeta_cpp(const NumericVector& eta, double P, double cut0, double cut1, bool has0, bool has1,
                        double log_gap, const NumericVector& y, const NumericVector& ly, const NumericVector& l1y,
                        const NumericVector& wt, bool dphi) {
  const R_xlen_t n = eta.size();
  if (y.size() != n || ly.size() != n || l1y.size() != n) stop("family_ordbeta: lengths differ");
  const Recycled wts(wt, n, "wt");
  const Gammas gP = gammas(P);
  if (dphi) {
    const int k = 1 + has0 + has1;
    NumericVector l(k);
    NumericMatrix g(n, k), w(n, k);
    for (R_xlen_t i = 0; i < n; i++) {
      const double wi = wts[i];
      const bool above0 = y[i] > 0, is1 = y[i] >= 1;
      if (above0 && !is1) {
        const BetaTerms b = beta_dphi(Logistic(eta[i]), P, gP, ly[i], l1y[i]);
        l[0] += wi * b.l;
        g(i, 0) = wi * b.g;
        w(i, 0) = wi * b.w;
      }
      // (the derivatives in a cutpoint: those in eta with the opposite sign)
      if (has0 && !is1) {
        const Logistic A(eta[i] - cut0);
        const double v = wi * A.p * A.q;
        l[1] -= wi * (above0 ? A.q : -A.p);
        g(i, 1) = v;
        w(i, 1) = -v * (A.q - A.p);
      }
      if (has1 && above0) {
        const Logistic B(eta[i] - cut1);
        const double v = wi * B.p * B.q;
        l[k - 1] -= wi * (is1 ? B.q : -B.p);
        g(i, k - 1) = v;
        w(i, k - 1) = -v * (B.q - B.p);
      }
    }
    return List::create(_["lphi"] = l, _["gphi"] = g, _["wphi"] = w);
  }
  NumericVector m(n), g(n), w(n), dw(n);
  double sum = 0;
  for (R_xlen_t i = 0; i < n; i++) {
    const Logistic mu(eta[i]);
    const bool above0 = y[i] > 0, is1 = y[i] >= 1;
    double li = 0, gi = 0, hi = 0, di = 0;
    if (above0 && !is1) {
      const BetaTerms b = beta_eta(mu, P, gP, ly[i], l1y[i]);
      li = b.l + log_gap;
      gi = b.g;
      hi = b.w;
      di = b.dw;
    }
    if (has0 && !is1) {
      const Logistic A(eta[i] - cut0);
      const double v = A.p * A.q;
      li += A.log_p(above0);
      gi += above0 ? A.q : -A.p;
      hi += v;
      di += v * (A.q - A.p);
    }
    if (has1 && above0) {
      const Logistic B(eta[i] - cut1);
      const double v = B.p * B.q;
      li += B.log_p(is1);
      gi += is1 ? B.q : -B.p;
      hi += v;
      di += v * (B.q - B.p);
    }
    const double wi = wts[i];
    sum += wi * li;
    m[i] = mu.p;
    g[i] = wi * gi;
    w[i] = wi * hi;
    dw[i] = wi * di;
  }
  return List::create(_["m"] = m, _["g"] = g, _["w"] = w, _["dw"] = dw, _["logp"] = sum);
}

// Ordinal family (see pglmm_family_ordinal()): y the number of the category (1 to K), cuts
// the K - 1 cutpoints, log_gap the logs of 1 - exp(-(cuts[k] - cuts[k - 1])) (K - 2 values).
// dphi = TRUE: the derivatives in each cutpoint of log p, g and w instead, without those of
// log_gap.
// [[Rcpp::export]]
List family_ordinal_cpp(const NumericVector& eta, const NumericVector& cuts, const NumericVector& log_gap,
                        const IntegerVector& y, const NumericVector& wt, bool dphi) {
  const R_xlen_t n = eta.size();
  const int k1 = cuts.size();
  if (y.size() != n || log_gap.size() != k1 - 1) stop("family_ordinal: lengths differ");
  const Recycled wts(wt, n, "wt");
  for (R_xlen_t i = 0; i < n; i++) {
    if (y[i] < 1 || y[i] > k1 + 1) stop("family_ordinal: category out of range");
  }
  if (dphi) {
    NumericVector l(k1);
    NumericMatrix g(n, k1), w(n, k1);
    for (R_xlen_t i = 0; i < n; i++) {
      const double wi = wts[i];
      // (the cutpoint below the category, y > cuts[lo], and that above it; the derivatives in
      // a cutpoint are those in eta with the opposite sign)
      const int lo = y[i] - 2, up = y[i] - 1;
      if (lo >= 0) {
        const Logistic A(eta[i] - cuts[lo]);
        const double v = wi * A.p * A.q;
        l[lo] -= wi * A.q;
        g(i, lo) = v;
        w(i, lo) = -v * (A.q - A.p);
      }
      if (up < k1) {
        const Logistic B(eta[i] - cuts[up]);
        const double v = wi * B.p * B.q;
        l[up] += wi * B.p;
        g(i, up) = v;
        w(i, up) = -v * (B.q - B.p);
      }
    }
    return List::create(_["lphi"] = l, _["gphi"] = g, _["wphi"] = w);
  }
  NumericVector g(n), w(n), dw(n);
  double sum = 0;
  for (R_xlen_t i = 0; i < n; i++) {
    const int lo = y[i] - 2, up = y[i] - 1;
    double li = 0, gi = 0, hi = 0, di = 0;
    if (lo >= 0) {
      const Logistic A(eta[i] - cuts[lo]);
      const double v = A.p * A.q;
      li += A.log_p(true);
      gi += A.q;
      hi += v;
      di += v * (A.q - A.p);
    }
    if (up < k1) {
      const Logistic B(eta[i] - cuts[up]);
      const double v = B.p * B.q;
      li += B.log_p(false);
      gi -= B.p;
      hi += v;
      di += v * (B.q - B.p);
      if (lo >= 0) li += log_gap[lo];
    }
    const double wi = wts[i];
    sum += wi * li;
    g[i] = wi * gi;
    w[i] = wi * hi;
    dw[i] = wi * di;
  }
  return List::create(_["g"] = g, _["w"] = w, _["dw"] = dw, _["logp"] = sum);
}

// The sums over draws of the log densities of the observations of an ordinal model, for its DIC and WAIC
// (see pglmm_bayes_ordinal_ic()). latent: the linear predictors of the draws (columns), in the first rows; cuts: their
// cutpoints. sums has for each observation the largest log density of the first `done` draws, the sum of the densities
// relative to it, and the mean and the sum of squares of the log densities; returned with these draws added.
// [[Rcpp::export]]
NumericMatrix ordinal_density_sums_cpp(const NumericMatrix& sums, double done, const NumericMatrix& latent,
                                       const NumericMatrix& cuts, const IntegerVector& y, const NumericVector& wt) {
  const R_xlen_t n = y.size();
  const int k1 = cuts.nrow();
  if (latent.nrow() < n || cuts.ncol() != latent.ncol() || sums.nrow() != n || sums.ncol() != 4) {
    stop("ordinal_density_sums: lengths differ");
  }
  const Recycled wts(wt, n, "wt");
  for (R_xlen_t i = 0; i < n; i++) {
    if (y[i] < 1 || y[i] > k1 + 1) stop("ordinal_density_sums: category out of range");
  }
  NumericMatrix out = clone(sums);
  std::vector<double> log_gap(k1);
  for (int d = 0; d < latent.ncol(); d++) {
    if (d % 100 == 0) checkUserInterrupt();
    for (int c = 0; c + 1 < k1; c++) log_gap[c] = std::log(-std::expm1(cuts(c, d) - cuts(c + 1, d)));
    done += 1;
    for (R_xlen_t i = 0; i < n; i++) {
      const int lo = y[i] - 2, up = y[i] - 1;
      double l = 0;
      if (lo >= 0) l += Logistic(latent(i, d) - cuts(lo, d)).log_p(true);
      if (up < k1) l += Logistic(latent(i, d) - cuts(up, d)).log_p(false);
      if (lo >= 0 && up < k1) l += log_gap[lo];
      l *= wts[i];
      if (l > out(i, 0)) {
        out(i, 1) = out(i, 1) * std::exp(out(i, 0) - l) + 1;
        out(i, 0) = l;
      } else {
        out(i, 1) += std::exp(l - out(i, 0));
      }
      const double from_mean = l - out(i, 2);
      out(i, 2) += from_mean / done;
      out(i, 3) += from_mean * (l - out(i, 2));
    }
  }
  return out;
}

// The log density of Tweedie distributions at a mean equal to the response, for y > 0, with its
// derivatives in log(phi) and t = logit(p - 1), p the power (columns). With p1 = p - 1 and p2 = 2 - p, the density
// is that of a sum of N ~ poisson(lambda) gamma variables; for a mean of y, it is 1 / y times that for a
// response and a mean of 1, and the dispersion xi = phi y^(-p2), i.e. the sum over j = 1, 2, ... of
//   dpois(j, lambda) dgamma(1, shape = a j, rate = r), lambda = 1 / (xi p2), r = 1 / (xi p1), a = p2 / p1.
// If lambda and r are large, both densities are computed by R from deviances, without differences between large
// numbers (otherwise from log gamma functions, which is faster, with rounding errors below 1e-10): the
// series of Dunn and Smyth (2005) and the terms of the mean are both of the order of 1 / p2 when p is near 2, and
// of 1 / p1 when it is near 1, and the log likelihoods were wrong there (by 1e13 in an example). p1 and p2 are
// both calculated from t, as 2 - p has no correct digits near 2. The terms have their maximum near j = lambda,
// and a width of about sd = sqrt(j / (1 + a)), i.e. many terms for a small xi: the sum is then over each
// step-th term only, times step, with step at most sd / 2 (for such smooth terms, the error of this trapezoidal rule is
// about exp(-2 pi^2 sd^2 / step^2), below the rounding errors).
// [[Rcpp::export]]
NumericMatrix tweedie_saturated_cpp(const NumericVector& y, double lphi, double t) {
  const R_xlen_t n = y.size();
  NumericMatrix out(n, 3);
  const double p1 = 1 / (1 + std::exp(-t)), p2 = 1 / (1 + std::exp(t)), a = std::exp(-t);
  // log gamma(j + 1) + log gamma(a j) and digamma(a j), which are the same for all observations: a table, filled when
  // a term is first needed (most of the time of the sums)
  std::vector<double> log_gammas, digammas;
  auto table = [&](double j) {
    const std::size_t k = static_cast<std::size_t>(j);
    if (k >= log_gammas.size()) {
      const std::size_t size = std::max<std::size_t>(64, 2 * k);
      log_gammas.resize(size, R_NaN);
      digammas.resize(size, R_NaN);
    }
    if (std::isnan(log_gammas[k])) {
      const Gammas G = gammas(a * j);
      log_gammas[k] = gammas(j + 1).l + G.l;
      digammas[k] = G.d1;
    }
    return k;
  };
  for (R_xlen_t i = 0; i < n; i++) {
    const double ly = std::log(y[i]), ixi = std::exp(p2 * ly - lphi), lambda = ixi / p2, rate = ixi / p1;
    if (!(lambda > 0) || !(rate > 0) || !(lambda < 1e27) || !(rate < 1e27)) {
      out(i, 0) = out(i, 1) = out(i, 2) = R_NaN;
      continue;
    }
    const double lrate = std::log(rate), llambda = std::log(lambda);
    const bool large = lambda + rate > 1e4;
    double digamma = 0; // (of a j, from the last call of term())
    auto term = [&](double j) {
      if (large) {
        digamma = gammas(a * j).d1;
        return R::dpois(j, lambda, 1) + R::dgamma(1, a * j, 1 / rate, 1);
      }
      const std::size_t k = table(j);
      digamma = digammas[k];
      return j * llambda - lambda + a * j * lrate - rate - log_gammas[k];
    };
    double j0 = std::max(1.0, std::floor(lambda + 0.5)), l0 = term(j0);
    const double step = std::max(1.0, std::floor(0.5 * std::sqrt(j0 / (1 + a))));
    if (step == 1) {
      // (the largest term: the others are relative to it)
      for (int side = 0; side < 2; side++) {
        for (;;) {
          const double j = j0 + (side ? -1 : 1), l = j >= 1 ? term(j) : R_NegInf;
          if (!(l > l0)) break;
          j0 = j;
          l0 = l;
        }
      }
    }
    double s0 = 0, s1 = 0, s2 = 0;
    for (int side = 0; side < 2; side++) {
      for (double j = side ? j0 - step : j0; j >= 1; j += side ? -step : step) {
        const double d = term(j) - l0;
        if (!(d >= -40)) break;
        const double v = std::exp(d), s = a * j;
        s0 += v;
        s1 += v * ((lambda - j) + (rate - s));
        s2 += v * ((j - lambda) * p1 - s * (lrate - digamma) + (rate - s) * p2);
      }
    }
    const double dxi = s1 / s0; // (the derivative in log(xi) = log(phi) - p2 log(y))
    out(i, 0) = l0 + std::log(s0 * step) - ly;
    out(i, 1) = dxi;
    out(i, 2) = s2 / s0 + dxi * p1 * p2 * ly;
  }
  return out;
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

// Binomial: y successes and nf failures; link: 0 logit, 1 probit, 2 cloglog.
// For probit, with d1, d2 and d3 the derivatives of p in eta, r = d1 / p,
// s = d1 / (1 - p), h1 = d2 / d1 and h2 = d3 / d1: g = y r - nf s and
// w = y r^2 + nf s^2 - h1 g. For cloglog, with e = exp(eta), these would be differences of large
// numbers (dw of a failure was 2.6e10 times too large at eta = 30). There, a failure has
// log(1 - p) = -e, so that g = -e and w = dw = e, and a success, with r = e / expm1(e)
// and h = r + e - 1 (minus the derivative of log r), has g = r, w = r h and
// dw = r (e - h (r + h)).
// [[Rcpp::export]]
List family_binomial_cpp(const NumericVector& eta, const NumericVector& y, const NumericVector& nf, int link) {
  const R_xlen_t n = eta.size();
  if (y.size() != n || nf.size() != n) stop("family_binomial: lengths differ");
  NumericVector m(n), g(n), w(n), dw(n);
  double sum = 0;
  for (R_xlen_t i = 0; i < n; i++) {
    const double x = eta[i], size = y[i] + nf[i];
    if (link == 0) {
      const Logistic L(x);
      m[i] = size * L.p;
      g[i] = y[i] - m[i];
      w[i] = m[i] * L.q;
      dw[i] = w[i] * (L.q - L.p);
      sum += y[i] * x - size * ((x > 0 ? x : 0) + std::log1p(L.e));
      continue;
    }
    if (link == 2) {
      const double e = std::exp(x < 700 ? x : 700), e2 = e * e;
      // (h by its series for small e, where it is the difference of close numbers)
      double r, h;
      if (e < 0.5) {
        h = e / 2 + e2 * (1.0 / 12 - e2 * (1.0 / 720 - e2 * (1.0 / 30240 - e2 * (1.0 / 1209600 - e2 / 47900160))));
        r = 1 - e + h;
      } else {
        r = e < 700 ? e / std::expm1(e) : 0;
        h = r + e - 1;
      }
      const bool success = y[i] > 0 && r > 0;
      m[i] = size * -std::expm1(-e);
      g[i] = (success ? y[i] * r : 0) - nf[i] * e;
      w[i] = (success ? y[i] * r * h : 0) + nf[i] * e;
      dw[i] = (success ? y[i] * r * (e - h * (r + h)) : 0) + nf[i] * e;
      if (y[i] > 0) sum += y[i] * (e < 1e-10 ? x - e / 2 : e < 0.7 ? std::log(-std::expm1(-e)) : std::log1p(-std::exp(-e)));
      if (nf[i] > 0) sum -= nf[i] * e;
      continue;
    }
    double lp, lq;
    R::pnorm_both(x, &lp, &lq, 2, 1);
    const double ld = -0.5 * x * x - M_LN_SQRT_2PI, r = std::exp(ld - lp), s = std::exp(ld - lq), h1 = -x,
      h2 = x * x - 1, p = std::exp(lp);
    const double q2 = y[i] * r * r + nf[i] * s * s;
    m[i] = size * p;
    g[i] = y[i] * r - nf[i] * s;
    w[i] = q2 - h1 * g[i];
    dw[i] = -(2 * y[i] * r * r * r - 2 * nf[i] * s * s * s - 3 * h1 * q2 + h2 * g[i]);
    if (y[i] > 0) sum += y[i] * lp;
    if (nf[i] > 0) sum += nf[i] * lq;
  }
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

// Zero-inflated poisson (kind 0) and binomial (kind 2) families with an
// observation-level effect o ~ N(0, s2) integrated out of the density of each
// observation (see pglmm_zi_laplace_obs()):
//   P(y | eta) = zi 1(y = 0) + (1 - zi) I(eta),  I(eta) = int f(y | eta + o) N(o; 0, s2) do.
// f is log-concave in o, so that I is computed by the trapezoidal rule on equally
// spaced points from the mode of o outwards, until their contributions are
// negligible. Its error decreases exponentially with 1 / step for such smooth
// functions: the step (times `fineness`) is a fraction of the curvature scale at
// the mode, and at most a constant (exp(-exp(o)) and plogis(o) vary on the scale
// of 1, whatever s2). It needs fewer exp() and is more accurate than adaptive
// Gauss-Hermite quadrature (with 51 nodes: errors of up to 0.2 in the derivatives for
// 50 trials; with 25, the likelihood was rough, and a few fits took hundreds of
// iterations). The derivatives a1 to a4 of log I in eta are from M_k = I^(k) / I,
// the means over the points of f^(k) / f (with the score of f minus
// its value c at the mode, i.e. for f exp(-c eta), which only changes a1:
// without cancellation for counts far from their mean). As dP / ds2 = P'' / 2
// (the heat equation), with b_k the derivatives of log P,
//   d log P / ds2 = (b2 + b1^2) / 2, and its derivatives in eta those of b1 and b2.
// For y > 0, b_k = a_k. For a zero, with N_k = P^(k) / P = r M_k and r = (1 - zi) I / P,
// they are N1, N2 - N1^2, N3 - 3 N1 N2 + 2 N1^3, and dN_k / ds2 = (N_(k+2) - N_k N2) / 2.
// lzi, l1zi, ldz: log(zi), log(1 - zi), log(dzi / d parameter).
// Returns g, w, dw, the sum logp (without the constants of f), and the
// derivatives in the parameter of zi (lz, gz, wz) and in s2 (ls: sum; gs, ws).
// [[Rcpp::export]]
List family_zi_obs_cpp(int kind, const NumericVector& eta, const NumericVector& y, const NumericVector& size,
                       const NumericVector& lzi, const NumericVector& l1zi, const NumericVector& ldz,
                       const NumericVector& wt, double s2, double fineness = 1) {
  const R_xlen_t n = eta.size();
  if (y.size() != n) stop("family_zi_obs: lengths differ");
  if (kind != 0 && kind != 2) stop("family_zi_obs: unknown family");
  const Recycled sizes(size, n, "size"), lz(lzi, n, "lzi"), l1z(l1zi, n, "l1zi"), ld(ldz, n, "ldz"), wts(wt, n, "wt");
  NumericVector g(n), w(n), dw(n), outl(n), gz(n), wz(n), gs(n), ws(n);
  double logp = 0, ls = 0;
  // log f and its derivatives in eta
  double l0, l1, l2, l3, l4;
  auto density = [&](double e, double yi, double ni) {
    if (kind == 2) {
      const double p = plogis1(e), v = p * plogis1(-e);
      l0 = yi * e - ni * (std::max(e, 0.0) + std::log1p(std::exp(-std::fabs(e))));
      l1 = yi - ni * p;
      l2 = -ni * v;
      l3 = l2 * (1 - 2 * p);
      l4 = l2 * (1 - 6 * v);
    } else {
      const double m = std::exp(e);
      l0 = yi * e - m;
      l1 = yi - m;
      l2 = l3 = l4 = -m;
    }
  };
  for (R_xlen_t i = 0; i < n; i++) {
    const double yi = y[i], ni = sizes[i], e = eta[i];
    density(e, yi, ni);
    if (!std::isfinite(l0)) { // (a trial point where eta overflows: rejected)
      logp = R_NegInf;
      g[i] = w[i] = dw[i] = R_NaN;
      continue;
    }
    double a1, a2, a3, a4, logI;
    if (s2 > 0) {
      // the mode of o, where o = s2 l1(eta + o): between 0 and s2 l1(eta), by
      // Newton steps kept in the bracket. Where f is flat on one side of the mode
      // (e.g. no success in many trials with a large eta), these steps can go
      // from one end of the bracket to the other forever, and with exp(eta) large
      // they are of about one: after some iterations, the bracket is halved
      // unless the step is less than half of the previous one, which converges
      double lo = std::min(0.0, s2 * l1), hi = std::max(0.0, s2 * l1), o = 0;
      // (for counts larger than their mean, l1 = 0 at log(y): closer than s2 l1)
      if (kind == 0 && l1 > 0) hi = std::min(hi, std::log(yi) - e);
      // (and for counts less than their mean: exp(eta) can be huge)
      if (kind == 0 && l1 < 0) {
        lo = std::max(lo, yi > 0 ? std::log(yi) - e : -std::max(e + std::max(0.0, std::log(s2)), 1.0));
      }
      double previous = R_PosInf;
      bool converged = false;
      for (int it = 0; it < 200; it++) {
        const double d = l1 - o / s2;
        if (d > 0) lo = o; else hi = o;
        double next = o + d / (1 / s2 - l2);
        if (!(next >= lo && next <= hi) || (it >= 10 && std::fabs(next - o) > previous / 2)) next = (lo + hi) / 2;
        const double change = std::fabs(next - o);
        previous = change;
        o = next;
        density(e + o, yi, ni);
        // (the points need not be centred exactly at the mode)
        if (change * change * (1 / s2 - l2) < 1e-4) {
          converged = true;
          break;
        }
      }
      if (!converged) { // (not at a mode: the integral would be wrong)
        logp = R_NegInf;
        g[i] = w[i] = dw[i] = R_NaN;
        continue;
      }
      const double scale = 1 / std::sqrt(1 / s2 - l2), ref = l0 - o * o / (2 * s2), center = l1;
      const double step = fineness * std::min(0.6 * scale, std::max(kind == 0 ? 0.3 : 0.25, std::sqrt(s2) / 25));
      double sum = 1, M1 = 0, M2 = l2, M3 = l3, M4 = l4 + 3 * l2 * l2; // (the mode, where l1 - center = 0)
      const double x0 = e + o, E0 = std::exp(x0), base = kind == 0 ? E0 : std::log1p(E0);
      const bool far = std::fabs(x0) > 300; // (exp() could overflow)
      const double factor = std::exp(step);
      for (int side = 1; side >= -1; side -= 2) {
        const double ratio = side > 0 ? factor : 1 / factor;
        double E = E0;
        for (int k = 1; k < 10000; k++) {
          const double d = side * k * step, prior = d * (2 * o + d) / (2 * s2);
          double lp; // the log of the integrand, relative to that at the mode
          if (far) {
            const double lmode = ref + o * o / (2 * s2);
            density(x0 + d, yi, ni);
            lp = l0 - lmode - prior;
          } else {
            E *= ratio;
            if (kind == 0) {
              lp = yi * d - (E - base) - prior;
              l1 = yi - E;
              l2 = l3 = l4 = -E;
            } else {
              const double q = 1 / (1 + E), p = E * q, v = p * q;
              lp = yi * d - ni * (std::log1p(E) - base) - prior;
              l1 = yi - ni * p;
              l2 = -ni * v;
              l3 = l2 * (1 - 2 * p);
              l4 = l2 * (1 - 6 * v);
            }
          }
          const double p = std::exp(lp);
          l1 -= center;
          const double l1s = l1 * l1, size1 = l1s * scale * scale;
          sum += p;
          M1 += p * l1;
          M2 += p * (l2 + l1s);
          M3 += p * (l3 + 3 * l1 * l2 + l1 * l1s);
          M4 += p * (l4 + 4 * l1 * l3 + 3 * l2 * l2 + 6 * l1s * l2 + l1s * l1s);
          if (!(p * (1 + size1 * size1) > 1e-13 * sum)) break;
        }
      }
      M1 /= sum;
      M2 /= sum;
      M3 /= sum;
      M4 /= sum;
      a1 = M1 + center;
      a2 = M2 - M1 * M1;
      a3 = M3 - 3 * M1 * M2 + 2 * M1 * M1 * M1;
      a4 = M4 - 4 * M1 * M3 - 3 * M2 * M2 + 12 * M1 * M1 * M2 - 6 * M1 * M1 * M1 * M1;
      logI = ref + std::log(sum * step) - 0.5 * std::log(2 * M_PI * s2);
    } else {
      a1 = l1;
      a2 = l2;
      a3 = l3;
      a4 = l4;
      logI = l0;
    }
    const double wi = wts[i], lc = l1z[i] + logI;
    double L = lc;
    if (yi == 0) {
      const double a = std::max(lz[i], lc);
      L = a + std::log(std::exp(lz[i] - a) + std::exp(lc - a));
      const double r = std::exp(lc - L), M1 = a1, M2 = a2 + a1 * a1, M3 = a3 + 3 * a1 * a2 + a1 * a1 * a1,
        M4 = a4 + 4 * a1 * a3 + 3 * a2 * a2 + 6 * a1 * a1 * a2 + a1 * a1 * a1 * a1;
      // in zi: dL = (1 - I) / P, dN_k = - M_k I / P^2
      const double dr = -std::exp(logI + ld[i] - 2 * L);
      outl[i] = wi * (-std::expm1(logI)) * std::exp(ld[i] - L);
      gz[i] = wi * M1 * dr;
      wz[i] = -wi * dr * (M2 - 2 * r * M1 * M1);
      const double N1 = r * M1, N2 = r * M2, N3 = r * M3, N4 = r * M4;
      g[i] = wi * N1;
      w[i] = -wi * (N2 - N1 * N1);
      dw[i] = -wi * (N3 - 3 * N1 * N2 + 2 * N1 * N1 * N1);
      ls += wi * N2 / 2;
      gs[i] = wi * (N3 - N1 * N2) / 2;
      ws[i] = -wi * ((N4 - N2 * N2) / 2 - N1 * (N3 - N1 * N2));
    } else {
      outl[i] = -wi * std::exp(ld[i] - l1z[i]);
      g[i] = wi * a1;
      w[i] = -wi * a2;
      dw[i] = -wi * a3;
      ls += wi * (a2 + a1 * a1) / 2;
      gs[i] = wi * (a3 + 2 * a1 * a2) / 2;
      ws[i] = -wi * (a4 + 2 * a2 * a2 + 2 * a1 * a3) / 2;
    }
    logp += wi * L;
  }
  return List::create(_["g"] = g, _["w"] = w, _["dw"] = dw, _["logp"] = logp, _["lz"] = outl, _["gz"] = gz,
                      _["wz"] = wz, _["ls"] = ls, _["gs"] = gs, _["ws"] = ws);
}
