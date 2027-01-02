# Ordinal models (family = "ordinal"): probabilities, means and predictions ----
#
# The distribution is in pglmm_family_ordinal(): categories 1, ..., K with the cutpoints
# c = (0, c_2, ..., c_(K - 1)) and P(y > k) = plogis(eta - c_k).

# The probabilities of the categories (columns) for the linear predictor eta (rows) and the
# cutpoints, as products, without differences of close numbers
pglmm_ordinal_prob <- function(eta, cuts) {
  eta <- as.vector(eta)
  k1 <- length(cuts)
  above <- outer(eta, cuts, function(e, k) stats::plogis(e - k)) # P(y > k)
  below <- outer(eta, cuts, function(e, k) stats::plogis(k - e))
  out <- matrix(0, length(eta), k1 + 1)
  out[, 1] <- below[, 1]
  out[, k1 + 1] <- above[, k1]
  for (k in seq_len(k1 - 1)) out[, k + 1] <- above[, k] * below[, k + 1] * -expm1(cuts[k] - cuts[k + 1])
  out
}

# The mean of the number of the category, 1 + sum_k P(y > k), and its derivatives in eta and in the
# cutpoints
pglmm_ordinal_mean <- function(eta, cuts) {
  eta <- as.vector(eta)
  above <- outer(eta, cuts, function(e, k) stats::plogis(e - k))
  density <- outer(eta, cuts, function(e, k) stats::dlogis(e - k))
  list(mean = 1 + rowSums(above), d.eta = rowSums(density), d.cut = -density)
}

# The logit of (mean - 1) / (K - 1), which is between 0 and 1, and its derivatives: for the
# confidence intervals of the mean
pglmm_ordinal_logit_mean <- function(eta, cuts) {
  eta <- as.vector(eta)
  at <- pglmm_ordinal_mean(eta, cuts)
  above <- rowSums(outer(eta, cuts, function(e, k) stats::plogis(e - k)))
  below <- rowSums(outer(eta, cuts, function(e, k) stats::plogis(k - e)))
  # (d logit(p) = dp / (p (1 - p)), with p = above / (K - 1))
  slope <- length(cuts) / (above * below)
  list(logit = log(above) - log(below), d.eta = at$d.eta * slope, d.cut = at$d.cut * slope)
}

# The probability of category k and its derivatives in eta and in the cutpoints
pglmm_ordinal_prob_at <- function(eta, cuts, k) {
  eta <- as.vector(eta)
  n.cuts <- length(cuts)
  density <- cbind(0, outer(eta, cuts, function(e, j) stats::dlogis(e - j)), 0)
  d.cut <- matrix(0, length(eta), n.cuts)
  if (k > 1) d.cut[, k - 1] <- -density[, k]
  if (k <= n.cuts) d.cut[, k] <- density[, k + 1]
  list(mean = pglmm_ordinal_prob(eta, cuts)[, k], d.eta = density[, k] - density[, k + 1], d.cut = d.cut)
}

# family object of the ordinal model with its cutpoints (for family() and residuals): the
# variance of the number of the category, and the deviance residuals: twice the difference of
# log P(y) at its maximum over eta (the saturated model: P = 1 for the first and last categories;
# between two cutpoints, eta in the middle) and at the fitted eta
pglmm_ordinal_family <- function(cuts = NULL) {
  fam <- stats::quasibinomial()
  fam$family <- "ordinal"
  if (is.null(cuts) || anyNA(cuts)) return(fam)
  fam$variance <- function(mu) {
    P <- pglmm_ordinal_prob(stats::qlogis(mu), cuts)
    k <- seq_len(ncol(P))
    center <- as.vector(P %*% k)
    rowSums(P * outer(-center, k, "+")^2)
  }
  middle <- c(-Inf, (cuts[-1] + cuts[-length(cuts)]) / 2, Inf)
  fam$sat.eta <- function(y) middle[y]
  # (the largest P(y), by category: that of (c_k - c_(k - 1)) / 2 on both sides)
  sat.ll <- c(0, 2 * stats::plogis(diff(cuts) / 2, log.p = TRUE) + log(-expm1(-diff(cuts))), 0)
  fam$dev.resids <- function(y, mu, wt) {
    P <- pglmm_ordinal_prob(stats::qlogis(mu), cuts)
    2 * wt * pmax(sat.ll[y] - log(P[cbind(seq_along(y), y)]), 0)
  }
  fam
}

# The names of the cutpoints, e.g. "low|medium" between the categories low and medium
pglmm_cutpoint_names <- function(categories) {
  n.cat <- length(categories)
  paste0(categories[-n.cat], "|", categories[-1])
}

# The mean of the response of a family with cutpoints, and its derivatives in the linear
# predictor (d.eta) and in the cutpoints (d.cut); logit: of the logit of the mean (between its
# bounds)
pglmm_cut_mean <- function(family, eta, value, logit = FALSE) {
  if (family == "ordinal") {
    return(if (logit) pglmm_ordinal_logit_mean(eta, value) else pglmm_ordinal_mean(eta, value))
  }
  if (logit) pglmm_ordbeta_logit_mean(eta, value) else pglmm_ordbeta_mean(eta, value)
}

# The mean from the logit of pglmm_cut_mean()
pglmm_cut_mean_inverse <- function(family, x, value) {
  if (family == "ordinal") 1 + length(value) * stats::plogis(x) else stats::plogis(x)
}

# The columns of d.cut (pglmm_cut_mean()) of the cutpoints that are estimated: not those of
# ordered beta models that are infinite, nor the first one of ordinal models, zero
pglmm_cut_estimated <- function(family, value) {
  if (family == "ordinal") seq_along(value) > 1 else is.finite(value[2:3])
}

# predict(type = "prob"): the probabilities of the categories (columns) for the linear predictor eta
pglmm_predict_prob <- function(object, eta, row.names) {
  out <- pglmm_ordinal_prob(eta, object$cutpoints)
  dimnames(out) <- list(row.names, object$categories)
  out
}

pglmm_check_prob_type <- function(object) {
  if (!identical(object$family, "ordinal")) {
    phyr_abort("type = \"prob\" (the probabilities of the categories) is for models with family = \"ordinal\".")
  }
}
