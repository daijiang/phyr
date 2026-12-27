#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <vector>

using namespace Rcpp;

// Linear-time quadratic forms and log-determinant for a phylogenetic covariance
// matrix plus a diagonal (Felsenstein 1973; Ho & Ane 2014, "three-point"
// algorithm).
//
// The covariance is  V = C(len) + diag(tip_extra),  where C(len) is the
// Brownian-motion covariance implied by the edge lengths `len` (root edge
// ignored, as in ape::vcv) and tip_extra[i] is added to the variance of tip i.
// For y and the vector of ones, with m = 1'V^-1 y / 1'V^-1 1 the GLS mean, it returns
//   c(log|V|, 1'V^-1 1, m, (y - m)'V^-1 (y - m)).
//
// Edges must be in postorder (every edge below a node comes before the edge
// above it), e.g. from ape::reorder.phylo(phy, "postorder"). parent and child
// use ape's numbering: tips 1..ntip, root ntip + 1, internal nodes after that.
//
// Each subtree has three summaries, with V restricted to its tips: the GLS mean m, its
// variance v = 1 / (1'V^-1 1), and the residual quadratic form q (Felsenstein's
// contrasts). The edge of length t above a node adds t to v only. Siblings are
// independent given their parent: two of them have the mean weighted by 1 / v, and
// q = q1 + q2 + (m1 - m2)^2 / (v1 + v2). All the terms are positive, so nothing cancels,
// however short an edge is (y'V^-1 y minus the part of the mean lost all its
// digits for a tip of length 1e-16). For the determinant, D = log|V| - log(v)
// does not change along an edge, and is D1 + D2 + log(v1 + v2) for two siblings.
//
// A tip of variance zero (a branch of length zero, without tip_extra) needs no special
// case: the mean of its parent node is then its value, with v = 0.
//
// Returns NA for all four if V is singular (two tips of variance zero at the same
// place, or one at the root) or not a covariance matrix (negative variances).

// The weight of the second of two siblings in their mean, and the variance of the mean
struct Merged {
    double weight, var;
    Merged(const double v1, const double v2)
        : weight(v1 / (v1 + v2)), var(std::min(v1, v2) * (std::max(v1, v2) / (v1 + v2))) {}
};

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
    // (var < 0: a node without children yet)
    std::vector<double> logd(nall, 0.0), var(nall, -1.0), mean(nall, 0.0), quad(nall, 0.0);
    const NumericVector none = NumericVector::create(NA_REAL, NA_REAL, NA_REAL, NA_REAL);
    for (int i = 0; i < ntip; i++) {
        var[i] = tip_extra[i];
        mean[i] = y[i];
    }

    for (int e = 0; e < nedge; e++) {
        const int p = parent[e] - 1;
        const int c = child[e] - 1;
        const double v = var[c] + len[e];
        if (!(v >= 0.0)) return none;
        if (var[p] < 0.0) {
            var[p] = v;
            mean[p] = mean[c];
            quad[p] = quad[c];
            logd[p] = logd[c];
            continue;
        }
        const double sum = var[p] + v;
        if (!(sum > 0.0)) return none;
        const Merged both(var[p], v);
        const double diff = mean[c] - mean[p];
        logd[p] += logd[c] + std::log(sum);
        quad[p] += quad[c] + diff * diff / sum;
        mean[p] += diff * both.weight;
        var[p] = both.var;
    }

    const int root = ntip;  // node ntip + 1 in ape numbering
    if (!(var[root] > 0.0)) return none;
    return NumericVector::create(logd[root] + std::log(var[root]), 1.0 / var[root], mean[root], quad[root]);
}

// Blomberg's K for permutations of the trait y over the tips (without
// measurement error): `orders` has one permutation per column (from 1). The edges are
// as for three_point(), for a covariance matrix that is not singular. The quantities
// that do not depend on y (the variances and the weights of the edges) are
// computed once. sum_h: the sum of the heights of the tips.
// [[Rcpp::export(.k_permutations)]]
NumericVector k_permutations(const IntegerVector& parent, const IntegerVector& child, const NumericVector& len,
                             const NumericVector& y, const int nnode, const double sum_h, const IntegerMatrix& orders) {
    const int n = y.size(), nall = n + nnode, nedge = parent.size();
    if (orders.nrow() != n || child.size() != nedge || len.size() != nedge) stop("arguments of different sizes.");
    // (sum: zero for the first edge of a node)
    std::vector<double> sum(nedge, 0.0), weight(nedge, 0.0), var(nall, -1.0), mean(nall), quad(nall);
    std::fill(var.begin(), var.begin() + n, 0.0);
    for (int e = 0; e < nedge; e++) {
        const int p = parent[e] - 1;
        const double v = var[child[e] - 1] + len[e];
        if (var[p] < 0.0) {
            var[p] = v;
            continue;
        }
        sum[e] = var[p] + v;
        if (!(sum[e] > 0.0)) stop("the covariance matrix is singular.");
        const Merged both(var[p], v);
        weight[e] = both.weight;
        var[p] = both.var;
    }
    const double expected = (sum_h - n * var[n]) / (n - 1);
    NumericVector out(orders.ncol());
    for (int j = 0; j < orders.ncol(); j++) {
        for (int i = 0; i < n; i++) {
            mean[i] = y[orders(i, j) - 1];
            quad[i] = 0.0;
        }
        for (int e = 0; e < nedge; e++) {
            const int p = parent[e] - 1, c = child[e] - 1;
            if (sum[e] == 0.0) {
                mean[p] = mean[c];
                quad[p] = quad[c];
                continue;
            }
            const double diff = mean[c] - mean[p];
            quad[p] += quad[c] + diff * diff / sum[e];
            mean[p] += diff * weight[e];
        }
        double ss = 0;
        for (int i = 0; i < n; i++) ss += (mean[i] - mean[n]) * (mean[i] - mean[n]);
        out[j] = ss / quad[n] / expected;
    }
    return out;
}
