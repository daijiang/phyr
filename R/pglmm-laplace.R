# Laplace approximation for binomial, poisson, negative binomial and Gamma pglmm ----
#
# With method = "Laplace", the marginal likelihood of a binomial or poisson
# model is approximated with the Laplace approximation, as lme4::glmer() (with
# nAGQ = 1) and glmmTMB do, instead of the penalized quasi-likelihood (PQL).
# Negative binomial and Gamma models are only fitted this way. The functions of
# each family are in pglmm_family_spec().
# It uses the precision matrices of pglmm_sparse_terms() and the weighted setup
# of pglmm_sparse_setup(weights = TRUE). With the random effects u = Theta v of
# all terms, v ~ N(0, Q^-1), and the effects o ~ N(0, s2 I) of the
# observation-level term 1|obs (if any), the linear predictor is
#   eta = X b + Z Theta v + o (+ the offset, if any).
# For given b, Theta and s2, let (v, o) be the mode of the joint density
# p(y | eta) p(v) p(o), and W = diag(w) the observed information
# -d2 log p(y | eta) / d eta2 at the mode. With the canonical links of binomial
# and poisson models, this is the variance of y given eta, and the score
# d log p(y | eta) / d eta is y - m (m: the mean of y given eta). For the
# negative binomial (NB2: Var(y) = m + phi m^2, with the dispersion
# phi = 1 / theta) with a log link, the score is g = (y - m) / (1 + phi m) and
# w = m (1 + phi y) / (1 + phi m)^2 > 0; below, y - m stands for the score g.
# The Laplace approximation of the log-likelihood is
#   log L = log p(y | eta) - v'Q v / 2 - o'o / (2 s2) + log|Q| / 2
#           - n log(s2) / 2 - log|H| / 2,
# with H = [M_W, Theta Z'W; W Z Theta, W + I / s2] the Hessian of minus the log
# joint density, and M_W = Q + Theta Z'W Z Theta (the constants with 2 pi
# cancel). The block of o is diagonal; eliminating it (Schur complement) gives
#   log|H| = sum(log(w + 1 / s2)) + log|M|,  M = Q + Theta Z'Wt Z Theta,
#   w.tilde = w / (1 + s2 w),
# which is the matrix M of the PQL code, with the same pattern for all
# weights. Thus
#   log L = log p(y | eta) - v'Q v / 2 - o'o / (2 s2)
#           - (log|M| - log|Q|) / 2 - sum(log(1 + s2 w)) / 2,
# and log|M| - log|Q| comes from the factorization of M as for gaussian
# models (with the auxiliary variables of repulsion terms, see
# pglmm_sparse_setup()). Without 1|obs, s2 = 0 and o = 0.
#
# The mode is found by Newton iterations (penalized iteratively reweighted
# least squares) with step halving. The same elimination of o gives the
# Newton step of v from M only:
#   M dv = Theta Z' e - Q v,  e = (y - m + w o) / (1 + s2 w)
#   do = (s2 (y - m) - o) / (1 + s2 w) - s2 w.tilde Z Theta dv.
# The mode of the previous evaluation is the starting point of the next one.
#
# REML: the fixed effects b are integrated out too (flat prior), as glmmTMB
# does with REML = TRUE. Then b is part of the mode (its Newton step uses the
# Schur complement G = X'Wt X - X'Wt Z Theta M^-1 Theta Z'Wt X =
# X' V^-1 X), and log L gets the extra terms - log|G| / 2 + p log(2 pi) / 2.
#
# Families with a dispersion parameter (negative binomial: phi = 1 / theta >=
# 0, phi = 0 being the poisson model; Gamma: phi = 1 / shape): phi is
# estimated with the variances of the random terms; it is the last element of
# the parameters of pglmm_laplace_ll().

# Pieces of the Laplace approximation that do not depend on the parameters:
# the products with the precision matrix Q of all terms (with auxiliary
# variables of repulsion terms, Q = M0 + C B^-1 C', with B factorized once),
# and the functions of the family: for the linear predictor eta (and the
# dispersion phi of negative binomial models), the mean m, the score g, the
# observed information w, and the log density logp (without const). offset:
# the offset of the linear predictor (NULL if none).
pglmm_laplace_prep <- function(setup, X, Y, size, family, has.obs, offset = NULL, wt = NULL,
                               Zz = NULL, spec = NULL) {
  Qmult <- pglmm_laplace_qmult(setup)
  # the functions of the family (see pglmm_family_spec()): fam(eta, phi) gives
  # m, g, w, dw (the derivative of w in eta, for the gradient,
  # pglmm_laplace_grad()) and logp
  # (spec: that of the fit for refits to other responses, with the same parameters)
  if (is.null(spec)) {
    spec <- pglmm_family_spec(family)
    if (!is.null(spec$for_response)) spec <- spec$for_response(Y)
  }
  if (is.null(spec)) phyr_abort("internal error: no Laplace code for family ", family)
  # wt: prior weights (not for binomial models); Zz: the model matrix of the
  # ziformula of zero-inflated families (NULL: a constant zi)
  # (obs.integrated: 1|obs is integrated out in the family, whose fam() and
  # dphi() have its variance s2 as the last element of phi)
  obs.integrated <- has.obs && family %in% pglmm_obs_integrated_families
  fam.funs <- if (obs.integrated) {
    spec$laplace(Y, size, wt, Zz, obs = TRUE)
  } else if (is.null(Zz)) {
    spec$laplace(Y, size, wt)
  } else {
    spec$laplace(Y, size, wt, Zz)
  }
  disp.lower <- if (!is.null(spec$disp)) spec$disp$lower
  if (!is.null(Zz)) {
    # 1 / theta (negative binomial), then the coefficients of the ziformula
    disp.lower <- c(disp.lower[-length(disp.lower)], rep(-Inf, ncol(Zz)))
  }
  list(pre = setup, X = X, Y = Y, size = size, family = family, has.obs = has.obs, obs.integrated = obs.integrated,
       n = nrow(X), p = ncol(X), nt = max(setup$term.of.col), Qmult = Qmult, fam = fam.funs$fam,
       const = fam.funs$const, dphi = fam.funs$dphi, spec = spec, has.disp = !is.null(spec$disp),
       # the dispersion parameters (e.g. 1 / theta; for zero-inflated families,
       # also the odds of zero inflation): their number and lower bounds
       ndisp = length(disp.lower), disp.lower = disp.lower,
       nzi = if (is.null(Zz)) 0L else ncol(Zz),
       # (of hurdle models, see pglmm_hurdle_zi())
       Zz = Zz, wt = wt,
       offset = if (is.null(offset)) 0 else offset)
}

# Laplace approximation of the log-likelihood (ML: par = c(beta, sd.terms); REML or
# fit.beta = TRUE: par = sd.terms, with b in the mode; for families with a dispersion
# parameter, e.g. negative binomial and Gamma, the dispersion phi is the last
# element of par). Returns -Inf when the mode
# cannot be found. With an environment keep, the mode and the parameters are
# saved in it, for pglmm_laplace_grad().
pglmm_laplace_ll <- function(par, lap, state, REML = FALSE, fit.beta = REML, keep = NULL) {
  phi <- 0
  if (lap$has.disp) {
    idx.disp <- length(par) - lap$ndisp + seq_len(lap$ndisp)
    phi <- unname(pmax(par[idx.disp], lap$disp.lower))
    par <- par[-idx.disp]
  }
  if (fit.beta) {
    beta.par <- NULL
    sd.terms <- par
  } else {
    beta.par <- par[seq_len(lap$p)]
    sd.terms <- par[-seq_len(lap$p)]
  }
  if (!is.null(keep)) keep$md <- NULL # (frees the previous factorization before the next one)
  mode.fit <- pglmm_laplace_mode_retry(beta.par, sd.terms, lap, state, fit.beta, phi = phi)
  if (!is.null(keep)) {
    keep$md <- if (!is.null(mode.fit) && is.finite(mode.fit$ll)) mode.fit
    keep$ss <- sd.terms
    keep$phi <- phi
  }
  if (is.null(mode.fit) || !is.finite(mode.fit$ll)) return(-Inf)
  ll <- mode.fit$ll
  if (fit.beta && REML) {
    ll <- ll - 0.5 * as.numeric(determinant(mode.fit$G)$modulus) + 0.5 * lap$p * log(2 * pi)
  }
  ll
}

# Warning for random terms whose standard deviation on the link scale (sd.link,
# named) is over 10: estimates that the data do not determine
pglmm_laplace_warn_var <- function(sd.link) {
  bad <- sd.link > 10
  if (!any(bad)) return(invisible(NULL))
  phyr_warn(check = "variances", terms = names(sd.link)[bad], "The estimated standard deviation of ", paste(names(sd.link)[bad], collapse = ", "),
            " is very large on the scale of the link function (",
            paste(signif(sd.link[bad], 2), collapse = ", "), "), and not determined by the data: this happens e.g. when ",
            "the response is all zeros (or all ones) in most levels of the term, as when all the presences are in ",
            "one species. The log-likelihood hardly changes with it, and the fixed effects and their standard errors ",
            "depend on it. Consider removing the term or the levels without variation, or bayes = TRUE, whose ",
            "priors keep the variances finite.")
  invisible(NULL)
}

# Fit a pglmm of a family of pglmm_laplace_families with the Laplace
# approximation. The variances of the random terms (and the dispersion phi of
# families that have one) are first estimated with b in the mode (as
# lme4::glmer() with nAGQ = 0; with REML = TRUE, b is integrated out and this
# is the final fit), then, for ML, b and the variances are estimated jointly
# (as glmer() with nAGQ = 1, and glmmTMB), with nlminb() and analytic gradients
# (also for phi, if the family gives its derivatives in phi; finite
# differences otherwise). The starting values are from glm() (for
# negative binomial models, MASS::glm.nb()); see pglmm_family_spec().
pglmm_engine_laplace <- function(model) {
  dat <- model$data
  B.init <- model$B.init
  reltol <- pglmm_default_reltol("laplace", model)
  model.data <- pglmm_glmm_data(model$formula, dat, model$family, model$add.obs.re, re.list = !is.null(model$re.terms),
                        re.parsed = model$re.parsed)
  formula.nobars <- model.data$formula.nobars
  dat <- model.data$data
  X <- model.data$X
  Y <- model.data$Y
  size <- model.data$size
  has.obs <- model.data$has.obs
  n <- nrow(X)
  p <- ncol(X)

  model.terms <- pglmm_sparse_model_terms(model$formula, dat, model$cov_ranef, model$standardize_cov,
                                          model$repulsion, model$phylo_only,
                                 model$re.terms, model$re.parsed, lazy = TRUE)
  term.list <- pglmm_cor_terms(model.terms$terms, model$cor.basis)
  n.terms <- length(term.list)
  nested <- model.terms$nested
  # (terms estimated with less random effects, see pglmm_reduce())
  model.setup <- pglmm_reduce(term.list, function(z, factor = TRUE) pglmm_sparse_setup(X, NULL, z, weights = TRUE, factor = factor))
  reduced <- model.setup$reduced
  term.list <- model.setup$terms
  # (the setup of the estimation)
  setup <- if (is.null(reduced)) model.setup$setup else reduced$setup
  n.re <- n.terms + has.obs
  offset.values <- model.data$offset # offset() terms of the formula (NULL if none)
  # the model matrix of the zero inflation (ziformula with covariates; NULL for
  # a constant zi)
  zi.design <- if (!is.null(model$ziformula)) pglmm_zi_design(model$ziformula, dat)
  # its coefficients are estimated for the model matrix centred and scaled (as
  # b, see pglmm_laplace_fit()), then transformed back: with covariates that
  # have a large mean (e.g. years), the numerical Hessian is otherwise too
  # inaccurate for their standard errors
  zi.scaling <- if (!is.null(zi.design)) pglmm_x_cond(zi.design$X)
  zi.X <- if (!is.null(zi.design)) zi.design$X %*% zi.scaling$A
  if (!is.null(zi.design) && any(zi.design$offset != 0)) attr(zi.X, "zi.offset") <- zi.design$offset
  lap <- pglmm_laplace_prep(setup, X, Y, size, model$family, has.obs, offset.values, wt = model.data$wt, Zz = zi.X)
  if (!is.null(model$tweedie.given)) lap <- pglmm_tweedie_given_lap(lap, model$tweedie.given)
  spec <- lap$spec
  spec$check(Y, size)
  if (model$family == "ordbeta") pglmm_ordbeta_inform(spec$cuts)
  has.disp <- lap$has.disp # e.g. the dispersion of negative binomial models
  n.disp <- lap$ndisp
  idx.var <- seq_len(n.re)

  if (!is.null(B.init) && length(B.init) != p) {
    phyr_warn("B.init not correct length, so computed B.init using glm()")
    B.init <- NULL
  }
  # starting values of b and of the dispersion phi (if any)
  start.values <- spec$start(formula.nobars, dat, X, Y, size, offset.values)
  phi.init <- start.values$phi
  if (!is.null(zi.design)) {
    # the coefficients of the ziformula instead of the odds of zero inflation:
    # zi = 0.1 for all observations
    zi.init <- stats::lm.fit(zi.X, rep(stats::qlogis(0.1), n))$coefficients
    phi.init <- c(phi.init[-length(phi.init)], ifelse(is.na(zi.init), 0, zi.init))
  }
  if (is.null(B.init)) B.init <- start.values$B
  B.init <- matrix(as.numeric(B.init), ncol = 1)
  # The variances are optimized multiplied by the scale factors of their terms
  # (the mean diagonal of the standardized covariance matrices), i.e. as the
  # variances of an average level: with a covariance matrix standardized to a
  # determinant of one, the variance of a phylogenetic term can be orders of
  # magnitude smaller than the other parameters for large phylogenies, which
  # makes the finite-difference gradients and nlminb() unreliable. The default
  # starting values are 0.25 on this scale; s2.init is on the scale of the
  # standardized matrices.
  scale.factors <- c(pglmm_sparse_sf(term.list), if (has.obs) 1)
  # the scaled variances, then the dispersion phi (if any)
  var.init <- c(if (is.null(model$s2.init)) rep(0.25, n.re) else pglmm_s2_init(model$s2.init, n.re) * scale.factors, phi.init)
  # lower bounds: pglmm_var_lb for the variances (d/dv is computed analytically
  # down to it), and that of the family for the dispersion (zero for negative
  # binomial models: the poisson model)
  lower <- c(rep(pglmm_var_lb, n.re), if (has.disp) lap$disp.lower)
  var.init <- pmax(var.init, lower)
  # spatial terms (fields): their parameters (e.g. the range) are estimated
  # with the variances (pglmm_laplace_fit())
  fields <- pglmm_field_terms(setup, if (is.null(reduced)) term.list else reduced$terms)
  fit <- tryCatch(
    pglmm_laplace_fit(lap, scale.factors, pglmm_sparse_pairs(term.list), var.init, B.init, model$REML, reltol,
                      model$maxit, model$verbose, fields = fields),
    error = function(e) {
      if (!grepl("NA/NaN|singular", conditionMessage(e))) stop(e)
      phyr_abort("The model could not be fitted: the log-likelihood or the fixed effects could not be computed near the ",
                 "estimates (", conditionMessage(e), "). ",
                 if (nzchar(at.bound <- pglmm_extreme_levels_msg(formula.nobars, dat, model$family))) {
                   at.bound
                 } else if (pglmm_trials_family(model$family)) {
                   paste0("With binomial data, this can happen with complete separation: a predictor ",
                          "(or a combination of them) predicts the response perfectly (glm() then ",
                          "warns that fitted probabilities are numerically 0 or 1). ")
                 },
                 "Check the fixed effects, try other starting values (s2.init), or simplify the model.")
    }
  )
  B <- fit$B
  B.cov <- fit$B.cov
  sd.terms <- fit$ss
  if (length(fields)) {
    setup <- fit$setup
    fields <- fit$fields
    pglmm_field_warn_bound(fit$field.par, pglmm_field_par(fields))
  }
  if (!is.null(reduced)) {
    # the parts of the setup of the fit, and the random effects of all its
    # nodes (the linear predictor is the same)
    setup <- pglmm_setup_parts(X, term.list, fields, weights = TRUE)
    fit$md$cur$v <- pglmm_field_expand(fit$md$cur$v, reduced$setup, setup, fields, reduced$terms)
  }
  phi <- fit$phi
  mode.fit <- fit$md
  LL <- fit$LL
  convcode <- fit$convcode
  message.opt <- fit$message.opt
  n.eval <- fit$n.eval
  sd.terms <- abs(sd.terms)
  if (convcode != 0) {
    phyr_warn(check = "convergence", "The optimizer (nlminb) did not converge: ", message.opt,
              ". Estimates may be unreliable. Consider increasing maxit.")
  }
  # beta and ordered beta models: with few values strictly between 0 and 1, the random effects
  # can fit them exactly, and the likelihood increases without limit with phi
  few.inside <- model$family %in% c("beta", "ordbeta") && phi[1] < 1e-6
  if (few.inside) {
    phyr_warn(check = "dispersion", terms = "phi", "The precision phi of the beta distribution is at the limit of its range (", signif(1 / phi[1], 2),
              "): the model fits the ", sum(lap$Y > 0 & lap$Y < 1), " values between 0 and 1 almost exactly, and the ",
              "estimates are not reliable. Use fewer random terms or fixed effects",
              if (model$family == "ordbeta") ", or model the presence only (family = \"binomial\")", ".")
  }
  if (model$family == "tweedie") pglmm_tweedie_warn_power(phi[2])
  if (!mode.fit$conv && !few.inside) {
    phyr_warn(check = "convergence", "The search for the mode of the random effects did not converge.")
  }
  B <- matrix(B, ncol = 1, dimnames = list(colnames(X), NULL))
  dimnames(B.cov) <- list(colnames(X), colnames(X))
  # (negative variances, with a covariance matrix that is not positive
  # definite: NaN, with the warning below)
  B.se <- as.matrix(suppressWarnings(sqrt(diag(B.cov))))
  B.zscore <- B / B.se
  pglmm_laplace_warn_var(stats::setNames(sd.terms * sqrt(scale.factors),
                                         c(names(term.list), if (has.obs) "1|obs")))
  # fixed effects that the data do not determine: standard errors that are
  # not available or huge (e.g. 1e12 with complete separation, which gave no
  # warning)
  bad <- !is.finite(B.se[, 1]) | B.se[, 1] > 1e4 * (1 + abs(B[, 1]))
  # (first the breakdown of the approximation, which can also make them not available)
  if (pglmm_laplace_warn_ratio(fit$var.ratio, model$family)) {
    bad[] <- FALSE
  } else if (any(bad)) {
    phyr_warn(check = "fixed effects", terms = rownames(B)[bad], "The standard errors of the fixed effects ", paste(rownames(B)[bad], collapse = ", "),
              " are huge or not available: the data may not determine them, e.g. with ",
              "complete separation (a predictor, or a combination of them, predicts a ",
              "response at its bound perfectly, as all zeros above a value of a covariate). ",
              pglmm_extreme_levels_msg(formula.nobars, dat, model$family),
              "Check the data and the fixed effects, or simplify the model.")
  } else if (any(abs(B[, 1]) > 10 | B.se[, 1] > 10) &&
             nzchar(at.bound <- pglmm_extreme_levels_msg(formula.nobars, dat, model$family))) {
    # (the optimizer can also stop at a large finite value, e.g. -37 with a standard error
    # of 200, where the likelihood is flat)
    phyr_warn(check = "fixed effects", "Some estimates of the fixed effects have no meaning: they only show where the optimizer stopped. ", at.bound)
  }

  if (!isTRUE(fit$var.ratio > pglmm_var_ratio_max)) pglmm_laplace_warn_degenerate(X, B.se[, 1], mode.fit$cur$w)

  current <- mode.fit$cur
  # working residuals, as for PQL (without the offset, and without 1|obs when it is
  # integrated out in the family)
  # (the zeros of hurdle models have a score and a weight of zero)
  H <- unname(current$eta - as.vector(X %*% B) - lap$offset + ifelse(current$w == 0 & current$g == 0, 0, current$g / current$w))
  if (lap$obs.integrated) current <- pglmm_laplace_obs_mode(current, unname(sd.terms[n.re])^2, model.data$wt)
  theta <- unname(sd.terms[seq_len(n.terms)])
  u <- unname(theta[setup$term.of.col] * current$v)
  u.obs <- if (has.obs) unname(current$o)
  mu <- unname(spec$linkinv(current$eta))
  w <- unname(current$w)

  names(sd.terms) <- c(names(term.list), if (has.obs) "1|obs")
  s2 <- sd.terms^2
  i.nested <- c(which(nested), if (has.obs) n.re)
  s2n <- if (length(i.nested)) s2[i.nested] else NULL
  s2r <- if (any(!nested)) s2[which(!nested)] else NULL
  k <- p + n.re + n.disp + length(fit$field.par)

  # (random.effects lists are stored as given, by pglmm_fit())
  random.effects <- pglmm_sparse_re_store(term.list, dat, model.terms, model$re.terms, has.obs)

  results <- list(
    formula = formula.nobars, data = dat, family = model$family, random.effects = random.effects,
    B = B, B.se = B.se, B.cov = B.cov, B.cov.scaled = fit$B.cov.scaled, B.zscore = B.zscore,
    B.pvalue = 2 * pnorm(abs(B.zscore), lower.tail = FALSE),
    ss = sd.terms, s2n = s2n, s2r = s2r, s2resid = NULL,
    scale_factors = pglmm_sparse_scale_factors(term.list, model.terms, has.obs),
    logLik = LL, df = k, AIC = -2 * LL + 2 * k, BIC = -2 * LL + k * log(n),
    REML = model$REML, bayes = FALSE, method = "Laplace",
    s2.init = unname(var.init[idx.var] / scale.factors), B.init = B.init,
    Y = Y, size = size, X = X, offset = offset.values, prior.weights = model.data$prior.weights,
    categories = model.data$categories,
    H = matrix(H, ncol = 1), mu = matrix(mu, ncol = 1, dimnames = list(seq_len(n), NULL)),
    eta = unname(as.vector(current$eta)),
    nested = list(), Zt = NULL, St = NULL,
    convcode = convcode, niter = n.eval,
    sparse = list(
      pre = pglmm_sparse_keep(setup, term.list, X, fields, weights = TRUE), u = u, u.obs = u.obs, theta = theta, has.obs = has.obs, w = w,
      formula.order = model.terms$formula.order,
      # for refits to new responses (pglmm_refitter())
      sf = scale.factors, pairs = pglmm_sparse_pairs(term.list), phi = if (has.disp) phi,
      control = list(reltol = reltol, maxit = model$maxit),
      terms = pglmm_sparse_keep_terms(term.list),
      fields = if (length(fields)) pglmm_field_keep(fields, !is.null(reduced)),
      reduced = !is.null(reduced) # (pglmm_field_restore_reduced())
    ),
    # spatial terms: their ranges (estimated or fixed), and the parameters
    # estimated (see pglmm_engine_sparse_gaussian())
    spatial = if (length(fields)) pglmm_field_summary(fields, fit$field.par),
    par.cov = fit$par.cov,
    cov_ranef_updated = model.terms$cov_ranef_updated
  )
  # the dispersion parameter, as reported by the family (e.g. theta = 1 / phi
  # of negative binomial models, Inf for phi = 0)
  if (model$family == "ordinal") {
    # (also for two categories, whose only cutpoint is fixed at zero)
    results$cutpoints <- stats::setNames(if (has.disp) spec$disp$value(phi)[[1]] else 0,
                                         pglmm_cutpoint_names(model.data$categories))
  } else if (has.disp && is.null(zi.design)) {
    results <- append(results, setNames(as.list(spec$disp$value(phi)), spec$disp$name),
                      after = match("s2resid", names(results)))
  } else if (has.disp) {
    # with a ziformula: theta (negative binomial), the probability of zero
    # inflation of each observation, the coefficients of the ziformula (logit
    # scale) and their covariance matrix, and what predict() needs for newdata
    idx.zi <- n.disp - lap$nzi + seq_len(lap$nzi)
    zi.coef <- stats::setNames(as.vector(zi.scaling$A %*% phi[idx.zi]), colnames(zi.design$X))
    zi.cov <- if (is.null(fit$zi.cov)) matrix(NA_real_, lap$nzi, lap$nzi) else pglmm_x_unscale_cov(zi.scaling$A, fit$zi.cov)
    dimnames(zi.cov) <- list(names(zi.coef), names(zi.coef))
    zi.prob <- unname(stats::plogis(as.vector(zi.design$X %*% zi.coef) + zi.design$offset))
    if (model$family == "hurdle.Gamma") {
      prior.weights <- if (is.null(model.data$prior.weights)) 1 else model.data$prior.weights
      zi.information <- prior.weights * zi.prob * (1 - zi.prob)
      separated <- pglmm_hurdle_separation(as.vector(Y) == 0, zi.design$X)
      if (!is.null(separated)) {
        # (the estimates only show where the optimizer stopped: no standard errors, but predictions can have
        # them, pglmm_zi_var())
        results$zi.estimable <- pglmm_hurdle_estimable(zi.design$X, separated, zi.information)
        bad <- rowSums(results$zi.estimable$null != 0) > 0
        zi.cov[] <- results$zi.estimable$cov
        zi.cov[bad, ] <- zi.cov[, bad] <- NA_real_
        pglmm_hurdle_warn(names(zi.coef)[bad])
      } else {
        # (nearly separated: finite estimates, with standard errors over 100 for covariates with a standard deviation of 1)
        exact <- pglmm_hurdle_estimable(zi.design$X, rep(FALSE, n), zi.information)
        # (not for the intercept, which depends on the origin of the covariates)
        weak <- sqrt(diag(exact$cov)) * apply(zi.design$X, 2, stats::sd) > 100
        if (any(weak)) {
          zi.cov[] <- exact$cov
          phyr_warn(check = "zero inflation", terms = names(zi.coef)[weak], "The data determine the coefficients ", paste(names(zi.coef)[weak], collapse = ", "),
                    " of ziformula very weakly (nearly complete separation: almost all the zeros of the response are predicted by ziformula). ",
                    "Their estimates and standard errors are huge, and z tests have no meaning. Simplify ziformula, or use ",
                    "bayes = TRUE, whose priors keep them moderate.")
        }
      }
    }
    zi <- list(
      zi = zi.prob, zi.coef = zi.coef,
      zi.cov = zi.cov, zi.se = sqrt(diag(zi.cov)), ziformula = model$ziformula,
      zi.terms = zi.design$terms, zi.xlevels = zi.design$xlevels, zi.contrasts = zi.design$contrasts
    )
    zi.weights <- if (is.null(model.data$prior.weights) || pglmm_trials_family(model$family)) 1 else model.data$prior.weights
    if (any(bad.zi <- pglmm_zi_se_impossible(zi.design$X, zi$zi, zi$zi.se, zi.weights))) {
      phyr_warn(check = "zero inflation", terms = names(zi.coef)[bad.zi], "The standard errors of the coefficients of ziformula (", paste(names(zi.coef)[bad.zi], collapse = ", "),
                ") are smaller than possible: the fit is not reliable, e.g. at a degenerate solution, where the Laplace ",
                "approximation breaks down. Simplify the random terms (e.g. without repulsion) or ziformula.")
    }
    # (for refits and profiles: the model matrix of the estimated coefficients,
    # with phi)
    results$sparse$Zz <- zi.X
    if (length(phi) > lap$nzi) {
      # (theta of the negative binomial, or the shape of hurdle Gamma models)
      zi <- c(stats::setNames(list(1 / phi[1]), spec$disp$name[1]), zi)
    }
    results <- append(results, zi, after = match("s2resid", names(results)))
  }
  # the covariance of the fixed effects and the coefficients of zero
  # inflation (logit scale: those of the ziformula, or for a constant zi,
  # logit(zi) = log(odds)), see pglmm_zi_joint()
  W.zi <- fit$par.cov$W.zi
  if (!is.null(fit$zi.Bcov)) {
    if (lap$nzi) {
      if (!is.null(W.zi)) results$par.cov$W.zi <- W.zi %*% t(zi.scaling$A)
      results$zi.Bcov <- fit$zi.Bcov %*% t(zi.scaling$A)
      if (!is.null(results$B.cov.scaled)) results$B.cov.scaled$zi <- results$B.cov.scaled$zi %*% t(zi.scaling$A)
    } else if (!is.null(spec$cut.jacobian)) {
      # (ordered beta and ordinal models: the cutpoints estimated)
      J <- spec$cut.jacobian(phi)
      results$cut.Bcov <- fit$zi.Bcov %*% t(J)
      if (!is.null(W.zi)) results$par.cov$W.zi <- W.zi %*% t(J)
      if (!is.null(results$B.cov.scaled)) results$B.cov.scaled$zi <- results$B.cov.scaled$zi %*% t(J)
      results$cut.cov <- J %*% fit$zi.var %*% t(J)
      cut.names <- if (model$family == "ordinal") names(results$cutpoints)[-1] else c("cutzero", "cutone")[spec$cuts]
      dimnames(results$cut.cov) <- list(cut.names, cut.names)
      colnames(results$cut.Bcov) <- cut.names
    } else {
      odds <- phi[which(spec$disp$name == "zi")]
      results$zi.Bcov <- fit$zi.Bcov / odds
      if (!is.null(W.zi)) results$par.cov$W.zi <- W.zi / odds
      if (!is.null(results$B.cov.scaled)) results$B.cov.scaled$zi <- results$B.cov.scaled$zi / odds
      results$zi.logit.var <- unname(fit$zi.var[1, 1] / odds^2)
    }
  }
  results <- new_communityPGLMM(results, "laplace")
  results
}

# Maximization of the Laplace approximation of the log-likelihood, from lap
# (pglmm_laplace_prep()), the scale factors scale.factors of the variances (terms, then
# 1|obs if any), the pairs of terms (pglmm_sparse_pairs()), the starting
# values var.init (the scaled variances, then the dispersion phi, if any, within
# their lower bounds) and B.init (the fixed effects). With cov = FALSE, the
# covariance matrix of b (numerical Hessian of ML fits) is not computed
# (B.cov = NULL). Used by pglmm_engine_laplace() and pglmm_refitter().
pglmm_laplace_fit <- function(lap, scale.factors, pairs, var.init, B.init, REML = TRUE, reltol = 1e-10, maxit = 500,
                              verbose = FALSE, cov = TRUE, fields = list()) {
  # spatial terms (fields, pglmm_field_terms()): their parameters (e.g. the
  # log range) are estimated with the variances, after them (and the
  # dispersion) in the parameters of nlminb(); lap is updated for them
  # (pglmm_laplace_fields()). The covariance matrix of b includes their
  # uncertainty (as that of the variances).
  field.par <- pglmm_field_par(fields)
  n.field <- length(field.par$par)
  if (length(fields)) {
    updated <- pglmm_laplace_fields(lap, fields)
    lap <- updated$lap
    fields <- updated$fields
  }
  set.fields <- function(par.field) {
    if (!n.field || identical(par.field, unname(pglmm_field_par(fields)$par))) return(invisible())
    updated <- pglmm_laplace_fields(lap, fields, par.field)
    lap <<- updated$lap
    fields <<- updated$fields
  }
  setup <- lap$pre
  n <- lap$n
  p <- lap$p
  cols.X <- seq_len(p)
  n.terms <- lap$nt
  has.obs <- lap$has.obs
  n.re <- n.terms + has.obs
  idx.var <- seq_len(n.re)
  has.disp <- lap$has.disp
  n.disp <- lap$ndisp
  idx.disp <- seq_len(n.disp)
  # the dispersions with a lower bound above zero (Gamma and beta models):
  # when a random term can take all the residual variation, the likelihood can
  # have an optimum at a dispersion of zero and another one inside, which the
  # optimizer checks as for the variances at zero (up to 0.11 log-likelihood
  # units better in simulated Gamma models with (1|sp@year__))
  disp.check <- if (has.disp) which(lap$disp.lower > 0) else integer(0)
  # positions of the coefficients of the ziformula (if any) in phi, and their
  # covariance matrix (NULL without them)
  nzi.at <- n.disp - lap$nzi + seq_len(lap$nzi)
  zi.cov <- NULL
  # the parameters of zero inflation in phi (the coefficients of the
  # ziformula, or the odds of a constant zi), their covariance matrix with
  # the fixed effects (zi.Bcov: the uncertainty of predictions of the mean of
  # the response, (1 - zi) mu, includes that of zi), and for a constant zi,
  # the variance of its odds (zi.var)
  # (and the same for the cutpoints of ordered beta models, after 1 / phi, and those of
  # ordinal models)
  zi.at <- if (lap$nzi) {
    nzi.at
  } else if (!is.null(lap$spec$cut.jacobian)) {
    n.disp - lap$spec$n.cut + seq_len(lap$spec$n.cut)
  } else if (has.disp) {
    which(lap$spec$disp$name == "zi")
  } else {
    integer(0)
  }
  zi.Bcov <- NULL
  zi.var <- NULL
  par.cov <- NULL
  lower <- c(rep(pglmm_var_lb, n.re), if (has.disp) lap$disp.lower)
  # the fixed effects are estimated for X centred and scaled (pglmm_x_cond()),
  # then transformed back: with covariates that have a large mean, the
  # Hessian in b (and its finite differences) is otherwise badly conditioned
  x.scaling <- pglmm_x_cond(lap$X)
  lap$X <- lap$X %*% x.scaling$A
  B.init <- solve(x.scaling$A, as.vector(B.init))
  state <- pglmm_laplace_state(B.init, lap)
  n.par <- length(var.init)
  nlminb.control <- list(rel.tol = reltol, eval.max = maxit, iter.max = maxit)
  n.eval <- 0
  last.eval <- new.env(parent = emptyenv()) # the mode at the last evaluation, for the gradient
  # minus the log-likelihood, for the scaled variances (and b for ML) in par
  objective <- function(par, REML, fit.beta) {
    n.eval <<- n.eval + 1
    if (n.field) {
      at.field <- length(par) - n.field + seq_len(n.field)
      ok <- tryCatch({
        set.fields(unname(par[at.field]))
        TRUE
      }, error = function(e) FALSE)
      if (!ok) return(Inf)
      par.all <- par
      par <- par[-at.field]
    }
    x <- par
    idx.var.par <- (if (fit.beta) 0 else p) + idx.var
    x[idx.var.par] <- sqrt(pmax(x[idx.var.par], 0) / scale.factors)
    ll <- pglmm_laplace_ll(x, lap, state, REML, fit.beta, keep = last.eval)
    last.eval$par <- if (n.field) par.all else par
    last.eval$fields <- fields
    if (verbose) show(c(ll, x, if (n.field) par.all[at.field]))
    if (is.finite(ll)) -ll else Inf
  }
  # its analytic gradient (pglmm_laplace_grad()); NA (finite differences) for
  # the dispersion phi when the family has no derivatives in phi
  gradient <- function(par, REML, fit.beta) {
    if (!identical(last.eval$par, par)) objective(par, REML, fit.beta)
    out <- rep(NA_real_, length(par))
    if (is.null(last.eval$md)) return(out)
    grad.list <- tryCatch(pglmm_laplace_grad(last.eval$md, last.eval$ss, lap, REML, fit.beta, phi = last.eval$phi,
                                             fields = last.eval$fields),
                   error = function(e) NULL)
    if (is.null(grad.list)) return(out)
    offset.par <- if (fit.beta) 0 else p
    if (!fit.beta) out[cols.X] <- -grad.list$beta
    term.idx <- seq_len(n.terms)
    grad.theta <- -grad.list$theta / (2 * last.eval$ss[term.idx] * scale.factors[term.idx])
    out[offset.par + term.idx] <- grad.theta
    if (has.obs) out[offset.par + n.re] <- -grad.list$s2
    if (has.disp && !is.null(grad.list$phi)) out[offset.par + n.re + idx.disp] <- -grad.list$phi
    if (n.field) out[length(par) - n.field + seq_len(n.field)] <- -grad.list$field
    out[!is.finite(out)] <- NA
    out
  }
  # its approximate Hessian (pglmm_laplace_curvature()), for the scaled
  # variances: d theta / d v = 1 / (2 theta sf)
  information <- function(par, fit.beta) {
    if (!identical(last.eval$par, par)) objective(par, REML && fit.beta, fit.beta)
    if (is.null(last.eval$md)) return(NULL)
    H <- tryCatch(pglmm_laplace_curvature(last.eval$md, last.eval$ss, lap, state, fit.beta, phi = last.eval$phi,
                                          fields = last.eval$fields),
                  error = function(e) NULL)
    if (is.null(H)) return(NULL)
    H <- pglmm_field_info_floor(H, n.field)
    chain <- rep(1, length(par))
    term.idx <- seq_len(n.terms)
    chain[(if (fit.beta) 0 else p) + term.idx] <- 1 / (2 * last.eval$ss[term.idx] * scale.factors[term.idx])
    H * tcrossprod(chain)
  }
  # (hurdle models: the parameters of the zeros, whose estimates do not depend on the others, are not optimized)
  at.fixed <- integer(0)
  if (identical(lap$family, "hurdle.Gamma")) {
    at.fixed <- n.re + seq_len(n.disp)[-1]
    var.init[at.fixed] <- pglmm_hurdle_zi(lap)
  }
  # (the parameters of the fields after the variances and the dispersion)
  var.init <- c(var.init, field.par$par)
  n.par <- length(var.init)
  # (larger when a fit starts from larger variances, those of s2.init)
  upper <- c(pmax(pglmm_laplace_var_upper, 100 * var.init[idx.var]), rep(Inf, length(lower) - n.re), field.par$upper)
  lower <- c(lower, field.par$lower)
  lower[at.fixed] <- upper[at.fixed] <- var.init[at.fixed]
  at.field <- n.par - n.field + seq_len(n.field)
  # (each evaluation of models with fields also factors their Q: the
  # variances at zero are checked with screened starting values, see
  # pglmm_optim_corners())
  zero.screen.of <- function(f, lo, up) if (n.field) function(x) f(pmin(pmax(x, lo), up))

  # variances, with b in the mode (for ML, only the starting point of the
  # joint estimation: a lower tolerance is enough)
  ctrl1 <- nlminb.control
  if (!REML) ctrl1$rel.tol <- max(reltol, 1e-6)
  # with restarts from the corners of phylogenetic terms and their partners
  # (pglmm_optim_corners())
  corner.fit <- pglmm_optim_corners(function(x, iter.max = maxit, stop.near = NULL) {
    # (the short runs that screen the restarts need less accurate modes)
    if (iter.max <= 10) state$tol <- 1e-12
    on.exit(state$tol <- NULL)
    pglmm_laplace_optim(function(par) objective(par, REML, TRUE), pmin(pmax(x, lower), upper), lower,
                        modifyList(ctrl1, list(iter.max = iter.max)),
                        grad = function(par) gradient(par, REML, TRUE), upper = upper,
                        info = function(par) information(par, TRUE), stop.near = stop.near)
  }, var.init, pairs, var.idx = idx.var, disp.idx = n.re + disp.check,
  zero.screen = zero.screen.of(function(par) objective(par, REML, TRUE), lower, upper),
  field.vars = pglmm_field_vars(fields, n.par - n.field))
  cor.vars <- unlist(lapply(Filter(function(v) v$all, pglmm_field_vars(fields, 0L)), `[[`, "vars"))
  if (REML && length(cor.vars)) {
    corner.fit <- pglmm_finish_zeros(corner.fit, function(par) objective(par, TRUE, TRUE), function(par) gradient(par, TRUE, TRUE),
                                     lower, upper, ctrl1, cor.vars)
  }
  set.fields(unname(corner.fit$par[at.field]))
  convcode <- corner.fit$convergence
  message.opt <- corner.fit$message
  # the estimated parameters of the fields and those not at their bounds,
  # for the covariance matrix of b (field.est is updated for ML fits below)
  # (nor those of fields whose variances, var.scaled, are all at zero, on
  # which the likelihood does not depend: they made the Hessian singular, and
  # the covariance matrix of b that given the variances)
  field.at <- function(var.scaled) {
    est <- unname(pglmm_field_par(fields)$par)
    used <- vapply(pglmm_field_vars(fields, 0L), function(f) {
      pglmm_field_defined(f, sqrt(var.scaled) > 1e-4)
    }, TRUE)
    list(est = est, keep = which(est > field.par$lower + 1e-3 & est < field.par$upper - 1e-3 & used))
  }
  field.est <- field.at(corner.fit$par[idx.var])$est
  field.keep <- field.at(corner.fit$par[idx.var])$keep
  # (the scale of each parameter, for the steps of the differences of the
  # covariance matrix of b: the standard deviations of random slopes are small
  # with covariates in large units)
  par.unit <- c(1 / sqrt(scale.factors), rep(1, n.disp + n.field))
  if (REML) {
    sd.terms <- sqrt(pglmm_var_snap(corner.fit$par[idx.var]) / scale.factors)
    phi <- if (has.disp) unname(pmax(corner.fit$par[n.re + idx.disp], lap$disp.lower)) else 0
    mode.fit <- pglmm_laplace_mode_final(NULL, sd.terms, lap, state, fit.beta = TRUE, phi = phi)
    B <- mode.fit$cur$beta
    B.cov <- solve(mode.fit$G)
    LL <- pglmm_laplace_ll(c(sd.terms, if (has.disp) phi), lap, state, REML = TRUE)
    if (cov) {
      # G^-1 is the covariance matrix of b given the standard deviations and
      # the dispersion psi; their uncertainty adds J V J' (as the REML fits of
      # glmmTMB, from the joint precision of TMB), with V the inverse of the
      # Hessian of minus the restricted log-likelihood over psi and J = d b / d
      # psi (b at the mode): for zero-inflated models, whose probability of
      # zero inflation is correlated with the intercept, the standard errors
      # were 3 to 4% too small. The standard deviations at (nearly) zero, and
      # a dispersion at (nearly) its lower bound, are left out, as for ML.
      # (The covariance matrix of the coefficients of the ziformula is the
      # block of V.)
      # (with spatial terms, the parameters of the fields are included,
      # after phi, except those at their bounds: their uncertainty adds to
      # that of b, by 1 to 3% of the standard errors of the intercept and
      # of spatially structured covariates in our simulations, as in sdmTMB)
      par.values <- c(sd.terms, if (has.disp) phi, field.est)
      keep <- c(which(sd.terms * sqrt(scale.factors) > 1e-4), if (has.disp) n.re + which(phi > lap$disp.lower + 1e-3),
                n.re + n.disp + field.keep)
      keep <- setdiff(keep, at.fixed)
      reml.cov <- if (length(keep)) pglmm_laplace_reml_cov(lap, state, par.values, keep, fields = fields, unit = par.unit)
      pos.zi <- match(n.re + zi.at, keep)
      par.cov <- if (!length(keep)) {
        list(psi = unname(par.values), keep = keep, h = numeric(0), W = matrix(0, 0, 0), D = matrix(0, p, 0))
      } else if (!is.null(reml.cov)) {
        list(psi = unname(par.values), keep = keep, h = unname(1e-4 * pmax(abs(par.values), par.unit)[keep]), W = reml.cov$V, D = reml.cov$J)
      }
      cov.given <- B.cov
      if (!is.null(reml.cov)) {
        B.cov <- B.cov + reml.cov$J %*% reml.cov$V %*% t(reml.cov$J)
        if (lap$nzi && !length(at.fixed)) zi.cov <- reml.cov$V[match(n.re + nzi.at, keep), match(n.re + nzi.at, keep), drop = FALSE]
        # (b depends on psi through J: the covariance of b and zi is J V)
        if (length(zi.at) && !anyNA(pos.zi)) {
          zi.Bcov <- reml.cov$J %*% reml.cov$V[, pos.zi, drop = FALSE]
          zi.var <- reml.cov$V[pos.zi, pos.zi, drop = FALSE]
        }
      } else if (lap$nzi && !length(at.fixed)) {
        zi.cov <- pglmm_laplace_hess_cov(lap, state, par.values, keep, list(n.re + nzi.at), REML = TRUE, fields = fields,
                                         unit = par.unit)[[1]]
      }
    }
  } else {
    mode.final <- pglmm_laplace_mode_final(NULL, sqrt(corner.fit$par[idx.var] / scale.factors), lap, state, fit.beta = TRUE,
                              phi = if (has.disp) unname(pmax(corner.fit$par[n.re + idx.disp], lap$disp.lower)) else 0) # b at the mode
    # b is optimized divided by its standard errors at the variances of corner.fit
    # (sqrt(diag(G^-1))), i.e. with curvatures of about one: on badly scaled
    # data (e.g. counts of up to 1e9, with standard errors of 1e-6 for the
    # slopes), nlminb() otherwise stops early, at points where the gradient in
    # b is far from zero
    sd.B <- tryCatch(sqrt(diag(solve(mode.final$G))), error = function(e) NULL)
    if (length(sd.B) != p || !all(is.finite(sd.B) & sd.B > 0)) sd.B <- rep(1, p)
    par.scale <- c(sd.B, rep(1, n.par))
    # with the restarts of pglmm_optim_corners() too (from the corners of the
    # pairs of terms, and inside the variances at zero): from the solution of
    # corner.fit, the joint fit could stay at a boundary optimum (a variance at zero)
    # of the likelihood of zero-inflated negative binomial models, below a
    # better one (by 0.4 to 0.7 in 2 of 20 simulated data sets); with the
    # fixed effects and the dispersion, the restarts are screened with 10
    # iterations (2 did not reach the better optimum). With fields (spatial
    # and temporal terms), whose evaluations are expensive, the corners of the
    # pairs (screened in corner.fit) are tried again only for zero-inflated
    # models (in 24 simulated binomial and poisson models with spatial terms,
    # 8 of them with (1|sp__@site__), the same fits in half the time). For
    # zero-inflated models, trying again only the corners close to the solution
    # of corner.fit, or with fewer iterations, lost up to 7.5 log-likelihood
    # units in 5 to 7 of 1440 simulated data sets with half of zeros added)
    lower.ml <- c(rep(-Inf, p), lower) / par.scale
    zi <- lap$nzi > 0 && !length(at.fixed) || isTRUE(startsWith(as.character(lap$family)[1], "zeroinflated"))
    pairs.ml <- if (zi) pairs else list()
    near <- if (!zi) Filter(function(trial) trial$objective < corner.fit$objective + 2, corner.fit$trials)
    if (n.field) near <- list()
    starts.ml <- lapply(near, function(trial) c(state$beta, trial$par) / par.scale)
    upper.ml <- c(rep(Inf, p), upper) / par.scale
    nlminb.fit <- pglmm_optim_corners(function(x, iter.max = maxit) {
      if (iter.max <= 10) state$tol <- 1e-12
      on.exit(state$tol <- NULL)
      pglmm_laplace_optim(function(par) objective(par * par.scale, FALSE, FALSE), pmin(pmax(x, lower.ml), upper.ml),
                          lower.ml, modifyList(nlminb.control, list(iter.max = iter.max)),
                          grad = function(par) gradient(par * par.scale, FALSE, FALSE) * par.scale, upper = upper.ml,
                          info = function(par) {
                            H <- information(par * par.scale, FALSE)
                            if (!is.null(H)) H * tcrossprod(par.scale)
                          })
    }, c(state$beta, corner.fit$par) / par.scale, lapply(pairs.ml, function(pr) pr + p), var.idx = p + idx.var, disp.idx = p + n.re + disp.check, screen = if (zi) 10 else 4, starts = starts.ml,
    zero.screen = zero.screen.of(function(par) objective(par * par.scale, FALSE, FALSE), lower.ml, upper.ml),
    # (the parameters of the fields: checked in corner.fit)
    field.vars = pglmm_field_vars(fields, p + n.par - n.field, p), field.restart = FALSE)
    if (length(cor.vars)) {
      nlminb.fit <- pglmm_finish_zeros(nlminb.fit, function(par) objective(par * par.scale, FALSE, FALSE),
                                       function(par) gradient(par * par.scale, FALSE, FALSE) * par.scale,
                                       lower.ml, upper.ml, nlminb.control, p + cor.vars)
    }
    nlminb.fit$par <- nlminb.fit$par * par.scale
    if (n.field) {
      set.fields(unname(nlminb.fit$par[p + at.field]))
      nlminb.fit$par <- nlminb.fit$par[-(p + at.field)]
      field.est <- field.at(nlminb.fit$par[p + idx.var])$est
      field.keep <- field.at(nlminb.fit$par[p + idx.var])$keep
    }
    convcode <- nlminb.fit$convergence
    message.opt <- nlminb.fit$message
    B <- nlminb.fit$par[cols.X]
    sd.terms <- sqrt(pglmm_var_snap(nlminb.fit$par[p + idx.var]) / scale.factors)
    phi <- if (has.disp) unname(pmax(nlminb.fit$par[p + n.re + idx.disp], lap$disp.lower)) else 0
    nlminb.fit$par[p + idx.var] <- sd.terms
    B.cov <- NULL
    if (cov) {
      # covariance matrix of b: inverse of the Hessian of -log L over b, the
      # standard deviations and the dispersion (as glmmTMB and glmer); the
      # standard deviations at (nearly) zero are left out (the log-likelihood is
      # even in them, so that its second derivatives with b are zero at zero),
      # as is a dispersion at (nearly) zero (e.g. the poisson model for negative
      # binomial models)
      keep <- c(cols.X, p + which(sd.terms * sqrt(scale.factors) > 1e-4), if (has.disp) p + n.re + which(phi > lap$disp.lower + 1e-3),
                p + n.re + n.disp + field.keep)
      keep <- setdiff(keep, p + at.fixed)
      # (the derivatives of the mode at the estimates, for the starts of the
      # mode searches at the points of the differences)
      if (n.field) lap$field.par <- field.est
      par.est <- replace(nlminb.fit$par, p + idx.var, sd.terms^2 * scale.factors)
      information(c(par.est, if (n.field) field.est), FALSE)
      # from central differences of the analytic gradient (the errors of the
      # mode search in log L, amplified by 1 / h^2 in second differences of
      # log L, change the standard errors by up to about 1e-3), or of log L
      # when the gradient is not available (e.g. no derivatives in phi)
      # (with badly scaled parameters, e.g. counts of up to 1e9, the gradient
      # can be too inaccurate for its differences: then from log L too)
      pos.zi.B <- p + n.re + zi.at
      joint <- length(zi.at) && all(pos.zi.B %in% keep)
      hess.cov <- pglmm_laplace_hess_cov(lap, state, c(nlminb.fit$par, field.est), keep,
                                   c(list(cols.X, if (!length(at.fixed)) p + n.re + nzi.at, keep), if (joint) list(c(cols.X, pos.zi.B))),
                                   REML = FALSE, fields = fields, unit = c(rep(1, p), par.unit))
      B.cov <- hess.cov[[1]]
      if (lap$nzi && !length(at.fixed)) zi.cov <- hess.cov[[2]]
      if (joint && !is.null(hess.cov[[4]])) {
        pos.zi <- p + seq_along(zi.at)
        zi.Bcov <- hess.cov[[4]][cols.X, pos.zi, drop = FALSE]
        zi.var <- hess.cov[[4]][pos.zi, pos.zi, drop = FALSE]
      }
      # (the covariance matrix of b and psi as that of psi, W, and of b given psi, with the
      # regression D of b on psi)
      if (!is.null(V <- hess.cov[[3]])) {
        psi.at <- seq_along(keep)[-cols.X]
        W <- V[psi.at, psi.at, drop = FALSE]
        # (solve.default(): with RTMB loaded, solve() has no argument tol)
        D.mat <- if (length(psi.at)) t(solve.default(W, V[psi.at, cols.X, drop = FALSE], tol = 0)) else matrix(0, p, 0)
        psi <- unname(c(nlminb.fit$par[-cols.X], field.est))
        par.cov <- list(psi = psi, keep = keep[psi.at] - p, h = unname(1e-4 * pmax(abs(psi), par.unit)[keep[psi.at] - p]),
                        W = W, D = D.mat)
        cov.given <- V[cols.X, cols.X, drop = FALSE] - D.mat %*% W %*% t(D.mat)
      }
      if (is.null(B.cov)) B.cov <- matrix(NA_real_, p, p)
    }
    mode.fit <- pglmm_laplace_mode_final(B, sd.terms, lap, state, phi = phi)
    LL <- mode.fit$ll
  }
  if (cov && length(at.fixed)) {
    # (hurdle models: the two parts are independent)
    zi.var <- pglmm_hurdle_zi_cov(lap, phi[-1])
    if (lap$nzi) zi.cov <- zi.var
    zi.Bcov <- matrix(0, p, length(at.fixed))
  }
  # back to the coefficients of X; the REML log-likelihood has
  # -log|X' V^-1 X| / 2 = -log|Xs' V^-1 Xs| / 2 + log|det A|
  B <- as.vector(x.scaling$A %*% B)
  B.cov.scaled <- if (!is.null(B.cov)) pglmm_scaled_bcov(x.scaling$A, B.cov, zi.Bcov)
  if (!is.null(B.cov)) B.cov <- pglmm_x_unscale_cov(x.scaling$A, B.cov)
  if (!is.null(zi.Bcov)) zi.Bcov <- x.scaling$A %*% zi.Bcov
  if (REML) LL <- LL + x.scaling$logdetA
  # (W.zi: the covariances of psi with the parameters of zi or the cutpoints, for the
  # predictions of the mean of the response)
  if (!is.null(par.cov)) {
    at.zi <- match(n.re + zi.at, par.cov$keep)
    W.zi <- if (length(zi.at) && !anyNA(at.zi)) par.cov$W[, at.zi, drop = FALSE]
    par.cov <- c(pglmm_keep_par_cov(par.cov, cov.given, x.scaling$A), list(W.zi = W.zi))
  }
  list(B = B, B.cov = B.cov, B.cov.scaled = B.cov.scaled, par.cov = par.cov, zi.cov = zi.cov, zi.Bcov = zi.Bcov, zi.var = zi.var, ss = sd.terms,
       phi = phi, md = mode.fit, LL = LL,
       convcode = convcode, message.opt = message.opt, n.eval = n.eval, var.ratio = pglmm_laplace_var_ratio(mode.fit, lap),
       # (with fields: the setup and the fields at the estimates)
       setup = lap$pre, fields = fields,
       field.par = if (n.field) stats::setNames(pglmm_field_par(fields)$par, names(field.par$par)) else numeric(0))
}

# A warning for degenerate solutions: the log density of zero-inflated models (and
# of a few others) is not concave, and the Laplace approximation goes to
# infinity where the Hessian of the random effects becomes singular. The
# optimizer can converge there, with a log-likelihood that is too large and
# standard errors near zero (3e-5 instead of 0.06, in 1 of 20 simulated
# zero-inflated poisson models with nested terms). The standard errors
# cannot be much smaller than those with known random effects, from X' W X
# (w: the weights at the mode).
pglmm_laplace_warn_degenerate <- function(X, B.se, w) {
  if (!ncol(X) || !any(is.finite(B.se))) return(invisible(FALSE))
  A <- pglmm_x_cond(X)$A
  known <- tryCatch(sqrt(diag(pglmm_x_unscale_cov(A, solve(crossprod((X %*% A) * sqrt(pmax(w, 0))))))),
                    error = function(e) NULL)
  if (is.null(known)) return(invisible(FALSE))
  bad <- is.finite(B.se) & is.finite(known) & B.se < 0.1 * known
  if (any(bad)) {
    phyr_warn(check = "approximation", terms = colnames(X)[bad], "The standard errors of the fixed effects ", paste(colnames(X)[bad], collapse = ", "),
              " are smaller than possible: the fit is at a degenerate solution, where the Laplace approximation ",
              "breaks down, and its log-likelihood, estimates and tests are not reliable. Simplify the random terms, ",
              "or try other starting values (s2.init, e.g. 0.5) and check that the standard errors are plausible.")
  }
  invisible(any(bad))
}

# Another sign of it: the largest variance of a random effect given the data, relative to
# its variance in the model (from the diagonals of M^-1 and Q^-1). It is at most 1 when the log
# density is concave. In a group with only zeros of a zero-inflated model, the posterior can be
# nearly flat between two explanations (extra zeros, or a small mean): log|M| then goes to -Inf,
# and the approximate log-likelihood to infinity. Against the likelihood by quadrature (170
# simulated data sets with 40 groups, most with 4 rows), it was at most 1.4 units too high for
# ratios up to 6, and 0.9 to 9 units for ratios of 15 to 1e8. NULL when all the weights are positive.
pglmm_laplace_var_ratio <- function(mode, lap) {
  w <- mode$cur$w
  if (all(w >= 0)) return(NULL)
  setup <- lap$pre
  at <- seq_len(setup$q) - 1L
  tryCatch({
    prior <- pglmm_laplace_factor(setup, pglmm_laplace_mvals(setup$M, setup, numeric(lap$nt), numeric(lap$n), 0))
    max(pglmm_sparse_inv_at(mode$L, at, at) / pglmm_sparse_inv_at(prior, at, at))
  }, error = function(e) NULL)
}

pglmm_var_ratio_max <- 10

pglmm_laplace_warn_ratio <- function(ratio, family) {
  if (!isTRUE(ratio > pglmm_var_ratio_max)) return(invisible(FALSE))
  phyr_warn(check = "approximation", "The Laplace approximation breaks down at the estimates of this model: the data say almost nothing about the ",
            "random effects of some levels, ",
            if (startsWith(family, "zeroinflated.")) "e.g. groups with only zeros, which can be extra zeros or have a small mean, ",
            "and the log-likelihood is too high there. The estimates, standard errors and tests are not reliable. ",
            "Simplify the random terms, ", if (startsWith(family, "zeroinflated.")) "compare with the model without zero inflation, ",
            "or try other starting values (s2.init).")
  invisible(TRUE)
}

# prior weights that multiply the log density (NULL for binomial models,
# whose weights are numbers of trials, in size)
pglmm_laplace_wt <- function(object) {
  if (pglmm_trials_family(object$family)) NULL else object$prior.weights
}

# The likelihood of a Laplace fit (lap, pglmm_laplace_prep()) with its fixed
# effects centred and scaled as in the fit (pglmm_x_cond()): with the X of the
# data, X' V^-1 X is singular with e.g. years and their squares. B, B.se: the
# estimates of the fixed effects of the scaled X; logdetA: to be added to the
# REML log-likelihood.
pglmm_laplace_prep_fit <- function(object, setup) {
  scaling <- pglmm_x_cond(object$X)
  lap <- pglmm_laplace_prep(setup, object$X %*% scaling$A, object$Y, object$size, object$family,
                            object$sparse$has.obs, object$offset, wt = pglmm_laplace_wt(object), Zz = object$sparse$Zz)
  back <- if (ncol(object$X)) solve.default(scaling$A, tol = 0) else scaling$A
  list(lap = lap, B = as.vector(back %*% as.vector(object$B)),
       B.se = sqrt(pmax(diag(pglmm_x_unscale_cov(back, object$B.cov)), 0)), logdetA = scaling$logdetA)
}

# Laplace approximation of the log-likelihood of a fitted model at the
# standard deviations sd.terms (and its fixed effects, for ML; for REML, b is
# integrated out; and its dispersion, for families that have one)
pglmm_laplace_logLik_at <- function(object, sd.terms) {
  setup <- pglmm_likelihood_setup(object)
  prep <- pglmm_laplace_prep_fit(object, setup)
  lap <- prep$lap
  if (lap$has.disp) sd.terms <- c(sd.terms, pglmm_phi_of(object, lap))
  state <- pglmm_laplace_state(prep$B, lap)
  if (isTRUE(object$REML)) {
    pglmm_laplace_ll(sd.terms, lap, state, REML = TRUE) + prep$logdetA
  } else {
    pglmm_laplace_ll(c(prep$B, sd.terms), lap, state)
  }
}

# the dispersion parameters phi of a fitted Laplace model, as estimated (e.g.
# 1 / theta, the odds of zero inflation or the coefficients of the ziformula)
pglmm_phi_of <- function(object, lap) {
  if (!is.null(object$sparse$phi)) return(object$sparse$phi)
  lap$spec$disp$phi(pglmm_disp_value(object, lap$spec))
}

# Warns when the power of a Tweedie model (x = logit(power - 1)) is at 1 or 2, the limits of its range
pglmm_tweedie_warn_power <- function(x) {
  if (!is.finite(x) || abs(x) < stats::qlogis(0.99)) return(invisible(NULL))
  if (x > 0) {
    phyr_warn(check = "dispersion", terms = "power", "The power of the Tweedie distribution is at its upper limit, 2, where the distribution is a Gamma ",
              'distribution: without zeros in the response, use family = "Gamma". With zeros, family = "hurdle.Gamma" has a ',
              "separate model for them.")
  } else {
    phyr_warn(check = "dispersion", terms = "power", "The power of the Tweedie distribution is at its lower limit, 1, where the response is phi times a poisson ",
              'variable: for counts, use family = "poisson" or "nbinomial" (a likelihood can be infinite at this limit ',
              "for responses that are multiples of one value).")
  }
}

# The parameters of the zeros of a hurdle model (lap: pglmm_laplace_prep()), by maximum likelihood: the odds of a zero, or the
# coefficients of the ziformula, from the logistic regression of the zeros. (With separation, the estimates
# are infinite: those after 30 iterations have probabilities of zeros of 0 and 1 to about 1e-13.)
pglmm_hurdle_zi <- function(lap) {
  zero <- as.numeric(as.vector(lap$Y) == 0)
  w <- if (is.null(lap$wt)) rep(1, lap$n) else lap$wt
  if (!lap$nzi) return(sum(w[zero == 1]) / sum(w[zero == 0]))
  offset <- attr(lap$Zz, "zi.offset")
  fit <- suppressWarnings(stats::glm.fit(as.matrix(lap$Zz), zero, weights = w, offset = offset, family = stats::binomial(),
                                         control = list(maxit = 30, epsilon = 1e-14)))
  ifelse(is.na(fit$coefficients), 0, fit$coefficients)
}

# Their covariance matrix, the inverse of the information of the logistic regression (NULL if it is singular)
pglmm_hurdle_zi_cov <- function(lap, value) {
  w <- if (is.null(lap$wt)) rep(1, lap$n) else lap$wt
  # (of the odds: odds^2 times that of their logarithm)
  if (!lap$nzi) return(matrix(value^2 * (1 + value)^2 / (value * sum(w)), 1, 1))
  offset <- attr(lap$Zz, "zi.offset")
  eta <- as.vector(lap$Zz %*% value) + if (is.null(offset)) 0 else offset
  tryCatch(solve(crossprod(sqrt(w * stats::plogis(eta) * stats::plogis(-eta)) * as.matrix(lap$Zz))), error = function(e) NULL)
}

# The rows of Z separated by a linear combination of its columns in a hurdle model (complete or quasi-complete
# separation): all zeros where it is positive, and no zeros where it is negative. NULL without separation. zero:
# whether each response is zero, whose logistic regression on Z is a model of its own. Separation depends on
# Z and zero only, not on the offset of the ziformula or the weights. With separation, each step of Newton's
# method moves the linear predictor of the separated rows by about 1 or more, without end, and that of the others
# less and less. The last step gives the candidates; they are separated if a linear combination that is exactly zero for
# the other rows has the right signs for all of them. (Data that overlap by very little have similar steps, but
# finite estimates.)
pglmm_hurdle_separation <- function(zero, Z) {
  X <- pglmm_hurdle_scaled(Z)$X
  beta <- rep(0, ncol(X))
  loglik <- function(eta) sum(stats::plogis(ifelse(zero, eta, -eta), log.p = TRUE))
  eta <- rep(0, nrow(X))
  for (i in seq_len(25)) {
    p <- stats::plogis(eta)
    root <- sqrt(pmax(p * stats::plogis(-eta), 1e-14))
    move <- qr.coef(qr(root * X, tol = 1e-12), ifelse(zero, stats::plogis(-eta), -p) / root)
    move[is.na(move)] <- 0
    # (never to a lower likelihood)
    size <- 1
    while (size > 1e-6 && !isTRUE(loglik(as.vector(X %*% (beta + size * move))) >= loglik(eta) - 1e-8)) size <- size / 2
    beta <- beta + size * move
    eta <- as.vector(X %*% beta)
    step <- size * as.vector(X %*% move)
    if (max(abs(step)) < 1e-6) return(NULL)
  }
  separated <- abs(step) > 0.1
  if (!any(separated)) return(NULL)
  null <- pglmm_hurdle_null(X[!separated, , drop = FALSE], Z)$null
  direction <- as.vector(X %*% (null %*% crossprod(null, move)))
  if (any(ifelse(zero, direction, -direction)[separated] <= 1e-8 * max(abs(direction)))) return(NULL)
  separated
}

# The model matrix of a ziformula centred and scaled: X = Z A
pglmm_hurdle_scaled <- function(Z) {
  A <- pglmm_x_cond(Z, joint = FALSE)$A
  list(X = Z %*% A, A = A)
}

# Orthonormal bases of the linear combinations of the columns of X (some rows of the scaled Z) that are zero for all its
# rows (null) and of the others (known); differences as small as the rounding errors of Z are zero
pglmm_hurdle_null <- function(X, Z) {
  k <- ncol(X)
  if (!nrow(X)) return(list(null = diag(k), known = matrix(0, k, 0)))
  s <- svd(X, nu = 0, nv = k)
  spread <- apply(Z, 2, stats::sd)
  rounding <- max(0, (apply(abs(Z), 2, max) / spread)[spread > 0]) * .Machine$double.eps
  rank <- sum(s$d > max(1e-13, 10 * rounding) * sqrt(nrow(X)))
  list(null = s$v[, seq_len(k) > rank, drop = FALSE], known = s$v[, seq_len(rank), drop = FALSE])
}

# What the data determine about the coefficients of the ziformula of a hurdle model with separated rows: these have the
# probabilities 0 and 1 in the limit, and no information. From the other rows (Z, with the weights w of the logistic regression):
# cov, the covariance matrix of the coefficients, for the linear combinations of the rows of these Z, and null, the directions
# that they do not determine (one per column; a linear combination z is determined if z' null = 0)
pglmm_hurdle_estimable <- function(Z, separated, w) {
  scaled <- pglmm_hurdle_scaled(Z)
  X <- scaled$X[!separated, , drop = FALSE]
  basis <- pglmm_hurdle_null(X, Z)
  known <- basis$known
  cov <- matrix(0, ncol(Z), ncol(Z))
  if (ncol(known)) {
    # (from the singular values of the weighted rows, not their cross product, with half of the digits)
    s <- svd(sqrt(w[!separated]) * (X %*% known), nu = 0)
    cov <- tcrossprod(scaled$A %*% known %*% s$v %*% diag(1 / s$d, length(s$d)))
  }
  null <- scaled$A %*% basis$null
  null[abs(null) < 1e-10 * outer(sqrt(rowSums(scaled$A^2)), rep(1, ncol(null)))] <- 0
  dimnames(null) <- list(colnames(Z), NULL)
  dimnames(cov) <- list(colnames(Z), colnames(Z))
  list(cov = cov, null = null)
}

# The warning about the coefficients (bad) without finite estimates
pglmm_hurdle_warn <- function(bad) {
  phyr_warn(check = "zero inflation", terms = bad, "The zeros of the response are predicted perfectly by ziformula for some observations (complete or quasi-complete ",
            "separation: e.g. a level of a factor, or the values of a covariate above a limit, with only zeros or without zeros). The coefficients ",
            paste(bad, collapse = ", "), " of ziformula have no finite estimates: their values only show where the ",
            "optimizer stopped, and they have no standard errors. The estimates of the positive values are not affected. Simplify ",
            "ziformula, or use bayes = TRUE, whose priors keep them finite.")
}

# The model matrix of a ziformula for the rows of data (those of the fit), with
# what predict() needs to build it for newdata (terms, levels of the factors
# and contrasts); stops when it has missing or infinite values or is not of
# full rank
pglmm_zi_design <- function(ziformula, data) {
  mframe <- stats::model.frame(ziformula, data, na.action = stats::na.pass, drop.unused.levels = TRUE)
  zi.terms <- attr(mframe, "terms")
  X <- stats::model.matrix(zi.terms, mframe)
  if (nrow(X) != nrow(data)) phyr_abort("internal error: the rows of the ziformula")
  if (any(!is.finite(X))) {
    phyr_abort("The model matrix of ziformula has missing or infinite values (e.g. log(0)).")
  }
  offset.values <- stats::model.offset(mframe)
  if (is.null(offset.values)) offset.values <- rep(0, nrow(X))
  if (any(!is.finite(offset.values))) {
    phyr_abort("The offset of ziformula has missing or infinite values.")
  }
  if (qr(X)$rank < ncol(X)) {
    phyr_abort("The model matrix of ziformula is not of full rank: some of its coefficients cannot be ",
               "estimated (e.g. collinear covariates, or an empty level of a factor).")
  }
  attr(zi.terms, ".Environment") <- environment(ziformula)
  list(X = X, offset = as.vector(offset.values), terms = zi.terms, xlevels = stats::.getXlevels(zi.terms, mframe),
       contrasts = attr(X, "contrasts"))
}

# The model matrix of the ziformula of a fit for the rows of newdata (X), and
# its offset (0 if none). The variables of the ziformula must be in newdata
# (as those of the fixed effects, pglmm_predict_X()): model.frame() would
# otherwise take them from the environment of the formula, e.g. a variable of
# the same name in the global environment.
pglmm_zi_newX <- function(object, newdata) {
  terms.zi <- object$zi.terms
  newdata <- as.data.frame(newdata)
  vars <- all.vars(terms.zi)
  missing.vars <- setdiff(vars, names(newdata))
  if (length(missing.vars)) {
    phyr_abort("newdata does not have the variable", if (length(missing.vars) > 1) "s", " of the ziformula: ",
               paste(missing.vars, collapse = ", "), ".")
  }
  mframe <- stats::model.frame(terms.zi, newdata, xlev = object$zi.xlevels, na.action = stats::na.pass)
  X.new <- stats::model.matrix(terms.zi, mframe, contrasts.arg = object$zi.contrasts)
  offset.zi <- stats::model.offset(mframe)
  list(X = X.new, offset = if (is.null(offset.zi)) 0 else as.vector(offset.zi))
}

# The probabilities of zero inflation of a fit with a ziformula for the rows
# of newdata
pglmm_zi_predict <- function(object, newdata) {
  Z <- pglmm_zi_newX(object, newdata)
  unname(stats::plogis(as.vector(Z$X %*% object$zi.coef) + Z$offset))
}
