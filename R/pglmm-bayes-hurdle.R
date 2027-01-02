# Hurdle Gamma models (family = "hurdle.Gamma") fitted with bayes = TRUE ----
#
# The likelihood is the product of that of the probability of zero and that of the positive values, without
# common parameters, and so is the posterior: INLA fits the Gamma model of the positive values, with the zeros as
# missing values, and a logistic regression of the zeros (INLA has no such likelihood for both).
# The priors of the coefficients of the logistic regression are those of the zero-inflated models
# (pglmm_bayes_zi_setup()). The log marginal likelihood, the DIC and the WAIC are the sums of those of both parts.

# The fit of the zeros. setup: from pglmm_bayes_zi_setup(), or NULL for a constant probability. Returns
# summary and marginals: of the coefficients of the columns given to INLA (logit scale), cor: their posterior
# correlations, and mlik, dic and waic (NULL if not wanted)
pglmm_bayes_hurdle_zeros <- function(Y, setup, prior.weights, dic, waic) {
  n <- length(Y)
  Z <- if (is.null(setup)) matrix(1, n, 1) else setup$Z[, seq_len(setup$k), drop = FALSE]
  k <- ncol(Z)
  params <- if (is.null(setup)) list(c(-1, 0.2)) else lapply(setup$hyper[seq_len(k)], `[[`, "param")
  z.names <- paste0("inla_Z", seq_len(k))
  dat <- stats::setNames(lapply(seq_len(k), function(j) Z[, j]), z.names)
  dat$zero <- as.numeric(Y == 0)
  dat$zi_offset <- if (is.null(setup)) rep(0, n) else setup$design$offset
  args <- list(
    stats::as.formula(paste("zero ~ -1 + offset(zi_offset) +", paste(z.names, collapse = " + "))), data = dat, family = "binomial", Ntrials = rep(1, n),
    control.fixed = list(mean = stats::setNames(lapply(params, `[`, 1), z.names), prec = stats::setNames(lapply(params, `[`, 2), z.names),
                         correlation.matrix = TRUE),
    control.compute = list(dic = dic, waic = waic), control.predictor = list(compute = TRUE, link = 1)
  )
  if (!is.null(prior.weights)) args$weights <- prior.weights
  fit <- do.call(INLA::inla, args)
  R <- if (k > 1) as.matrix(fit$misc$lincomb.derived.correlation.matrix) else diag(1)
  list(summary = fit$summary.fixed, marginals = fit$marginals.fixed, cor = unname(R),
       mlik = unname(fit$mlik[nrow(fit$mlik), 1]), dic = if (dic) fit$dic$dic, waic = if (waic) fit$waic$waic)
}

# The posterior summary and the 95% credible interval of a constant probability of zero
pglmm_bayes_hurdle_zi <- function(zeros, marginal.summ) {
  marg <- zeros$marginals[[1]]
  zi <- switch(marginal.summ,
    mean = INLA::inla.emarginal(stats::plogis, marg),
    mode = pglmm_sample_mode(stats::plogis(INLA::inla.qmarginal((seq_len(5000) - 0.5) / 5000, marg))),
    stats::plogis(INLA::inla.qmarginal(0.5, marg))
  )
  ci <- stats::plogis(INLA::inla.qmarginal(c(0.025, 0.975), marg))
  list(zi = zi, zi.ci = data.frame("0.025quant" = ci[1], "0.975quant" = ci[2], row.names = "zi", check.names = FALSE))
}

# The quantiles p of a constant probability of zero inflation (fit: that of INLA), or NULL without one
pglmm_bayes_zi_quantile <- function(fit, p) {
  if (!is.null(fit$hurdle)) return(stats::plogis(INLA::inla.qmarginal(p, fit$hurdle$marginals[[1]])))
  i <- grep("zero-probability", names(fit$marginals.hyperpar), fixed = TRUE)[1]
  if (is.na(i)) NULL else INLA::inla.qmarginal(p, fit$marginals.hyperpar[[i]])
}

# The summaries and the marginals (logit scale) of the coefficients of the ziformula given to INLA
pglmm_bayes_zi_coef_summary <- function(fit) {
  if (!is.null(fit$hurdle)) return(fit$hurdle$summary)
  fit$summary.hyperpar[pglmm_bayes_zi_rows(rownames(fit$summary.hyperpar)), , drop = FALSE]
}

pglmm_bayes_zi_coef_marginals <- function(fit) {
  if (!is.null(fit$hurdle)) return(fit$hurdle$marginals)
  fit$internal.marginals.hyperpar[pglmm_bayes_zi_rows(rownames(fit$summary.hyperpar))]
}
