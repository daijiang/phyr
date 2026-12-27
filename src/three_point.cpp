#include <Rcpp.h>
#include <cmath>

using namespace Rcpp;

// Linear-time quadratic forms and log-determinant for a phylogenetic covariance
// matrix plus a diagonal (Felsenstein 1973; Ho & Ane 2014, "three-point"
// algorithm).
//
// The covariance is  V = C(len) + diag(tip_extra),  where C(len) is the
// Brownian-motion covariance implied by the edge lengths `len` (root edge
// ignored, as in ape::vcv) and tip_extra[i] is added to the variance of tip i.
// For y and the vector of ones, it returns
//   c(log|V|, 1'V^-1 1, 1'V^-1 y, y'V^-1 y).
//
// Edges must be in postorder (every edge below a node comes before the edge
// above it), e.g. from ape::reorder.phylo(phy, "postorder"). parent and child
// use ape's numbering: tips 1..ntip, root ntip + 1, internal nodes after that.
//
// Each subtree carries the four summaries for its tips with V restricted to the
// subtree. Adding the edge of length t above a node adds t * 11' to that block;
// Sherman-Morrison and the matrix determinant lemma update the summaries in O(1)
// per edge. Siblings are independent given their parent, so their summaries add.
//
// A tip of variance zero (a branch of length zero, without tip_extra) has the value
// of its parent node (`known`): the limit of the summaries as its variance goes to
// zero, in which the other tips below the node are independent of it given that
// value v, with residual quadratic form yy - 2 v qy + v^2 qq. The edge above the
// node then acts as that of a tip.
//
// Returns NA for all four if V is singular (two tips of variance zero at the same
// place, or one at the root) or not a covariance matrix (negative variances).

// [[Rcpp::export(.three_point)]]
NumericVector three_point(const IntegerVector& parent, const IntegerVector& child,
                          const NumericVector& len, const NumericVector& tip_extra,
                          const NumericVector& y, const int ntip, const int nnode) {
    const int nedge = parent.size();
    if (child.size() != nedge || len.size() != nedge) {
        stop("parent, child and len must have the same length.");
    }
    if (tip_extra.size() != ntip || y.size() != ntip) {
        stop("tip_extra and y must have one value per tip.");
    }
    const int nall = ntip + nnode;
    std::vector<double> logd(nall, 0.0), qq(nall, 0.0), qy(nall, 0.0), yy(nall, 0.0);
    std::vector<double> value(nall, 0.0);
    std::vector<bool> known(nall, false);
    const NumericVector none = NumericVector::create(NA_REAL, NA_REAL, NA_REAL, NA_REAL);

    for (int e = 0; e < nedge; e++) {
        const int p = parent[e] - 1;
        const int c = child[e] - 1;
        const double t = len[e];
        double ld, a, b, d;
        if (c < ntip) {
            const double v = t + tip_extra[c];
            if (v == 0.0 && !known[p]) {
                known[p] = true;
                value[p] = y[c];
                continue;
            }
            if (!(v > 0.0)) return none;
            ld = std::log(v);
            a = 1.0 / v;
            b = y[c] / v;
            d = y[c] * y[c] / v;
        } else if (known[c] && t != 0.0) {
            if (!(t > 0.0)) return none;
            const double v = value[c];
            ld = logd[c] + std::log(t);
            a = 1.0 / t;
            b = v / t;
            d = yy[c] - 2.0 * v * qy[c] + v * v * qq[c] + v * v / t;
        } else {
            if (known[c]) { // (t = 0: the value of the parent too)
                if (known[p]) return none;
                known[p] = true;
                value[p] = value[c];
            }
            const double den = 1.0 + t * qq[c];
            if (!(den > 0.0)) return none;
            ld = logd[c] + std::log(den);
            a = qq[c] / den;
            b = qy[c] / den;
            d = yy[c] - t * qy[c] * qy[c] / den;
        }
        logd[p] += ld;
        qq[p] += a;
        qy[p] += b;
        yy[p] += d;
    }

    const int root = ntip;  // node ntip + 1 in ape numbering
    if (known[root]) return none;
    return NumericVector::create(logd[root], qq[root], qy[root], yy[root]);
}

// Blomberg's K for permutations of the trait y over the tips (without
// measurement error): `orders` has one permutation per column (from 1). The edges are
// as for three_point(), with positive lengths for the tips. The quantities
// that do not depend on y (1'V^-1 1 of the subtrees, and the factors of the
// edges) are computed once. sum_h: the sum of the heights of the tips.
// [[Rcpp::export(.k_permutations)]]
NumericVector k_permutations(const IntegerVector& parent, const IntegerVector& child, const NumericVector& len,
                             const NumericVector& y, const int nnode, const double sum_h, const IntegerMatrix& orders) {
    const int n = y.size(), nall = n + nnode, nedge = parent.size();
    if (orders.nrow() != n || child.size() != nedge || len.size() != nedge) stop("arguments of different sizes.");
    std::vector<double> den(nedge), qq(nall, 0.0), qy(nall), yy(nall), x(n);
    for (int e = 0; e < nedge; e++) {
        const int p = parent[e] - 1, c = child[e] - 1;
        den[e] = c < n ? len[e] : 1.0 + len[e] * qq[c];
        if (!(den[e] > 0)) stop("a tip has a branch of length zero.");
        qq[p] += (c < n ? 1.0 : qq[c]) / den[e];
    }
    const double qq_root = qq[n];
    const double expected = (sum_h - n / qq_root) / (n - 1);
    NumericVector out(orders.ncol());
    for (int j = 0; j < orders.ncol(); j++) {
        for (int i = 0; i < n; i++) x[i] = y[orders(i, j) - 1];
        std::fill(qy.begin(), qy.end(), 0.0);
        std::fill(yy.begin(), yy.end(), 0.0);
        for (int e = 0; e < nedge; e++) {
            const int p = parent[e] - 1, c = child[e] - 1;
            const double a = c < n ? x[c] : qy[c];
            qy[p] += a / den[e];
            yy[p] += c < n ? a * a / den[e] : yy[c] - len[e] * a * a / den[e];
        }
        const double mean = qy[n] / qq_root;
        double ss = 0;
        for (int i = 0; i < n; i++) ss += (x[i] - mean) * (x[i] - mean);
        out[j] = ss / (yy[n] - qy[n] * mean) / expected;
    }
    return out;
}
