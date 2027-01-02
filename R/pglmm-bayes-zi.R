# Zero inflation with covariates (ziformula) of models fitted with bayes = TRUE ----
#
# The likelihoods "0poisson" and "0binomial" of INLA are those of the
# zero-inflated families of phyr, with logit(zi) = Zz gamma, whose coefficients
# (10 at most) are hyperparameters (beta1, beta2, ...). The response given to INLA
# is inla.mdata(cbind(y, E), Zz) for counts, with the exposures E = 1 (without
# them, the first column of Zz is taken as E, without an error), and
# inla.mdata(cbind(y, trials), Zz) for binomial data. An offset of the ziformula is
# a column whose coefficient is fixed at 1. INLA has no such likelihood for the
# negative binomial distribution.
#
# The coefficients given to INLA are those of the covariates centred, scaled and orthogonal
# (pglmm_bayes_x_basis()): gamma = A gamma.scaled. Priors: for the intercept, N(-1, 1 /
# 0.2), that of logit(zi) in the models with a constant zi, and for the others N(0,
# sd = 2.5) per standard deviation of the covariate (those of INLA have an sd of 0.3
# only).

# The zero inflation for pglmm_engine_bayes(), from pglmm_zi_design(): Z, the
# covariates (centred and scaled) and the offset (a last column, if any), and the
# hyperparameters. coef.init: initial values of the coefficients (NULL: the prior
# means). hurdle: for the logistic regression of a hurdle model, without the limit of 10 coefficients
pglmm_bayes_zi_setup <- function(ziformula, data, coef.init = NULL, hurdle = FALSE) {
  design <- pglmm_zi_design(ziformula, data)
  A <- pglmm_bayes_x_basis(design$X)$A
  k <- ncol(design$X)
  has.offset <- any(design$offset != 0)
  if (k + has.offset > 10 && !hurdle) {
    phyr_abort("With bayes = TRUE, ziformula can have 10 coefficients at most (this one has ", k,
               if (has.offset) ", and an offset", "): INLA has no more. Use bayes = FALSE, or fewer covariates.")
  }
  is.intercept <- colnames(design$X) == "(Intercept)"
  init <- if (is.null(coef.init) || length(coef.init) != k || any(!is.finite(coef.init))) {
    ifelse(is.intercept, -1, 0)
  } else {
    # (not from the extreme values of a degenerate fit)
    pmin(pmax(solve(A, coef.init), -5), 5)
  }
  hyper <- lapply(seq_len(k), function(j) {
    list(prior = "normal", param = if (is.intercept[j]) c(-1, 0.2) else c(0, 1 / 2.5^2), initial = init[j])
  })
  if (has.offset) hyper <- c(hyper, list(list(initial = 1, fixed = TRUE)))
  names(hyper) <- paste0("beta", seq_along(hyper))
  list(design = design, A = A, k = k, ziformula = ziformula, hyper = hyper,
       Z = unname(cbind(design$X %*% A, if (has.offset) design$offset)))
}

# The arguments of INLA (argus, from pglmm_bayes_inla_args()) with these
# likelihoods
pglmm_bayes_zi_args <- function(argus, zi.setup, base_family, Y, Ntrials) {
  argus$family <- paste0("0", base_family)
  # (binary data: one trial)
  second <- if (base_family == "poisson") 1 else if (is.null(Ntrials)) 1 else Ntrials
  argus$data$.pglmm_response <- INLA::inla.mdata(cbind(Y, rep_len(second, length(Y))), zi.setup$Z)
  argus$Ntrials <- NULL
  hyper <- zi.setup$hyper
  given <- argus$control.family$hyper
  hyper[names(given)] <- given
  argus$control.family$hyper <- hyper
  argus
}

# k draws of the coefficients of the ziformula (rows) from the joint posterior of
# the hyperparameters. fixed.seed: the same draws each time, without changing the
# random numbers of R (for the summaries)
pglmm_bayes_zi_draws <- function(fit, A, k, fixed.seed = FALSE) {
  if (fixed.seed) return(pglmm_fixed_seed(pglmm_bayes_zi_draws(fit, A, k)))
  if (!is.null(fit$hurdle)) return(A %*% pglmm_bayes_draw_copula(fit$hurdle$marginals, fit$hurdle$cor, k))
  s <- INLA::inla.hyperpar.sample(k, fit, intern = TRUE, improve.marginals = !is.null(fit$internal.marginals.hyperpar))
  if (!is.matrix(s)) s <- matrix(s, nrow = k, dimnames = list(NULL, names(s)))
  A %*% t(s[, pglmm_bayes_zi_rows(colnames(s)), drop = FALSE])
}

# The value of expr with a fixed random seed (the same draws each time), without
# changing the random numbers of R
pglmm_fixed_seed <- function(expr) {
  env <- globalenv()
  old <- if (exists(".Random.seed", env, inherits = FALSE)) get(".Random.seed", env, inherits = FALSE)
  on.exit(if (is.null(old)) rm(".Random.seed", envir = env) else assign(".Random.seed", old, envir = env))
  set.seed(1)
  expr
}

# The positions of the coefficients of the ziformula among the names of the
# hyperparameters of INLA ("beta1 for 0poisson  observations", ...)
pglmm_bayes_zi_rows <- function(x) grep("^beta[0-9]+ for 0(poisson|binomial)", x)

# The equal-tailed credible intervals of the coefficients (probability alpha in
# each tail): from the marginals for those that are one of the coefficients of
# INLA times a constant, and from draws for the others (the intercept)
pglmm_bayes_zi_ci <- function(fit, A, alpha) {
  marg <- pglmm_bayes_zi_coef_marginals(fit)
  draws <- NULL
  out <- t(vapply(seq_len(nrow(A)), function(i) {
    j <- which(A[i, ] != 0)
    if (length(j) == 1 && length(marg)) return(A[i, j] * INLA::inla.qmarginal(c(alpha, 1 - alpha), marg[[j]]))
    if (is.null(draws)) draws <<- pglmm_bayes_zi_draws(fit, A, 20000, fixed.seed = TRUE)
    stats::quantile(draws[i, ], c(alpha, 1 - alpha), names = FALSE)
  }, c(0, 0)))
  out
}

# What the fit has for the zero inflation, with the names of bayes = FALSE: the
# coefficients (posterior summaries), their covariance matrix and standard
# deviations, 95% credible intervals (zi.coef.ci), and the probability of zero
# inflation of each observation at these coefficients (zi)
pglmm_bayes_zi_results <- function(out, zi.setup, marginal.summ, weights = 1, priors.given = FALSE) {
  design <- zi.setup$design
  A <- zi.setup$A
  nm <- colnames(design$X)
  s <- pglmm_bayes_zi_coef_summary(out)
  coefs <- stats::setNames(as.vector(A %*% s[, marginal.summ]), nm)
  draws <- solve(A, pglmm_bayes_zi_draws(out, A, 20000, fixed.seed = TRUE))
  V <- pglmm_x_unscale_cov(A, stats::cor(t(draws)) * tcrossprod(s[, "sd"]))
  dimnames(V) <- list(nm, nm)
  ci <- pglmm_bayes_zi_ci(out, A, 0.025)
  dimnames(ci) <- list(nm, c("0.025quant", "0.975quant"))
  zi <- unname(stats::plogis(as.vector(design$X %*% coefs) + design$offset))
  # (priors given by the user can be as narrow as they like)
  if (!priors.given && is.null(out$hurdle)) pglmm_bayes_zi_warn(design$X %*% A, zi, s[, "sd"], zi.setup$hyper, weights, nm)
  list(zi = zi, zi.coef = coefs, zi.cov = V,
       zi.se = sqrt(diag(V)), zi.coef.ci = as.data.frame(ci), zi.scaling = A, ziformula = zi.setup$ziformula,
       zi.terms = design$terms, zi.xlevels = design$xlevels, zi.contrasts = design$contrasts)
}

# The standard errors of the coefficients of ziformula (se: of those of the columns
# of Z) cannot be much smaller than if the zeros from zero inflation were known, a
# logistic regression (prior.prec: with these precisions of the priors). Returns
# whether each is: TRUE for some fits of 0/1 data, which hardly tell zero inflation
# from a low probability, where the integration of INLA over the hyperparameters
# fails, and of models with repulsion at a degenerate solution. (The ratio was at
# least 1.05 for the other fits, and 0.1 to 0.54 for these.)
pglmm_zi_se_impossible <- function(Z, zi, se, weights = 1, prior.prec = 0) {
  known <- tryCatch(sqrt(diag(solve(crossprod(Z * sqrt(weights * zi * (1 - zi))) + diag(prior.prec, ncol(Z))))),
                    error = function(e) NULL)
  if (is.null(known)) return(rep(FALSE, ncol(Z)))
  is.finite(se) & is.finite(known) & se < 0.6 * known
}

pglmm_bayes_zi_warn <- function(Z, zi, post.sd, hyper, weights, names) {
  prior.prec <- vapply(hyper[seq_len(ncol(Z))], function(h) as.numeric(h$param[2]), 0)
  bad <- pglmm_zi_se_impossible(Z, zi, post.sd, weights, prior.prec)
  if (any(bad)) {
    phyr_warn(check = "zero inflation", terms = names[bad], "The credible intervals of the coefficients of ziformula (", paste(names[bad], collapse = ", "),
              ") are narrower than possible: INLA did not explore their posterior well, because the data hardly ",
              "identify the zero inflation (e.g. with 0/1 data, a low probability gives the same zeros). Do not rely on them: ",
              "compare with bayes = FALSE, or remove the zero inflation.")
  }
  invisible(any(bad))
}
