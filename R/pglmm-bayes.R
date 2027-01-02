# bayes = TRUE: models fitted with INLA ----

# Log determinant of the Cmatrix of a 'generic0' term, which INLA leaves out of
# the marginal likelihood. With replicate, it is used once per replicate. (Also with
# bayes_options$diagonal: INLA adds it to the precision matrix of the term, not to
# Cmatrix, as a small change of the prior.)
inla_logdet_cmatrix <- function(cov.mat, n.rep = 1) {
  cov.mat <- Matrix::forceSymmetric(Matrix::Matrix(cov.mat))
  n.rep * as.numeric(Matrix::determinant(cov.mat, logarithm = TRUE)$modulus)
}

# The covariance matrix V of the observations of a nested term for INLA: with repeated observations
# of a combination of levels, e.g. of a species at a site in several years, V is singular, and the
# observations with the same values are one (group: that of each observation)
pglmm_bayes_merged <- function(V) {
  if (!methods::is(V, "diagonalMatrix")) {
    merged <- pglmm_merge_rows(V)
    if (nrow(merged$V) < nrow(V)) return(merged)
  }
  list(group = seq_len(nrow(V)), V = V)
}

pglmm_engine_bayes <- function(formula, data = list(), family = "gaussian",
                                 sp = NULL, site = NULL, random.effects = list(),
                                 s2.init = NULL, B.init = NULL,
                                 verbose = FALSE,
                                 marginal.summ = "mean", calc.DIC = FALSE, calc.WAIC = FALSE,
                                 prior = "pc.prior.auto",
                                 prior_alpha = 0.1, prior_mu = 1, bayes_options = NULL,
                                 posterior.sample = TRUE,
                                 return.fitted.marginals = TRUE,
                                 sparse_terms = NULL, field.init = NULL, ziformula = NULL, zi.init = NULL,
                                 disp.init = NULL) {
  mframe <- model.frame(formula = formula, data = data, na.action = NULL)
  X <- model.matrix(attr(mframe, "terms"), data = mframe)
  Y <- model.response(mframe)
  p <- ncol(X)
  n <- nrow(X)
  # sparse_terms: random terms of pglmm_bayes_sparse_terms() (sparse = TRUE),
  # used instead of random.effects
  sparse <- !is.null(sparse_terms)
  n.random <- if (sparse) length(sparse_terms) else length(random.effects)

  # (hurdle Gamma models: the Gamma model of the positive values, see pglmm_bayes_hurdle_zeros())
  is.hurdle <- family == "hurdle.Gamma"
  base_family <- gsub("zeroinflated.", "", gsub("hurdle.", "", family, fixed = TRUE), fixed = TRUE)
  categories <- if (base_family == "ordinal") as.character(pglmm_categories(Y))
  resp <- pglmm_bayes_response(model.response(mframe), data, family, base_family)
  Y <- resp$Y
  Ntrials <- resp$Ntrials
  prior.weights <- resp$prior.weights
  fam <- pglmm_bayes_family(family)
  family <- fam$family # (the family of INLA)
  family.given <- fam$family.given
  link <- fam$link
  # gaussian models: INLA gets the response divided by y.scale, and its results
  # are converted back (see pglmm_bayes_y_scale())
  y.scale <- pglmm_bayes_y_scale(family, formula, data, prior.weights, bayes_options)
  # zero inflation with covariates (see pglmm_bayes_zi_setup())
  zi.setup <- if (!is.null(ziformula)) pglmm_bayes_zi_setup(ziformula, data, zi.init, hurdle = is.hurdle)
  hurdle.setup <- if (is.hurdle) zi.setup
  if (is.hurdle) zi.setup <- NULL
  # the cutpoints of ordered beta models (see pglmm_bayes_cut_setup())
  cut.setup <- if (base_family == "ordbeta") pglmm_bayes_cut_setup(Y, disp.init)
  ordinal.setup <- if (base_family == "ordinal") pglmm_bayes_ordinal_setup(Y)
  init <- pglmm_bayes_init(formula, data, family, base_family, link, prior.weights, s2.init, B.init,
                           p, n.random, sparse, sparse_terms, random.effects, y.scale, family.given, X, Y, model.offset(mframe))
  B.init <- init$B.init
  s2.init <- init$s2.init
  resid.init <- init$resid.init
  n.random <- init$q
  pcprior <- pglmm_bayes_pcprior(prior, family, formula, data, prior.weights, prior_mu, prior_alpha, y.scale)

  if (!is.null(bayes_options$diagonal)) {
    diagonal <- bayes_options$diagonal
    bayes_options <- bayes_options[-which(names(bayes_options) == "diagonal")]
    if (length(bayes_options) == 0) {
      bayes_options <- NULL
    }
  } else {
    diagonal <- NULL
  }

  # (the INLA formula refers to inla_effects and phyr_inla in this frame)
  inla.terms <- pglmm_bayes_effects(sparse, sparse_terms, random.effects, data, n, bayes_options)
  inla_effects <- inla.terms$effects
  inla_weights <- inla.terms$weights
  inla_Cmat <- inla.terms$Cmat
  inla_values <- inla.terms$values
  inla_reps <- inla.terms$reps
  inla_groups <- inla.terms$groups
  inla_vb <- inla.terms$vb
  inla_A <- inla.terms$A
  f_form <- inla.terms$f_form

  # the prior of each term: with "pc.prior.auto", the sd of a random slope is
  # that of the slope per unit of its covariate, so that its parameter U
  # (P(sd > U) = alpha) is divided by the root mean square of the covariate:
  # the prior of the sd of the term on the scale of the response (or of the
  # link function) is then that of the intercepts, whatever the units of the
  # covariate (with a covariate in units 1000 times smaller, the variance of
  # the slope collapsed onto zero)
  hyper <- NULL
  # (spatial and temporal terms: see pglmm_bayes_field_term())
  field.type <- if (sparse) vapply(sparse_terms, function(z) z$type, "") else character(0)
  is.spde <- field.type == "spde"
  is.ar1 <- field.type == "ar1"
  # (correlated intercepts and slopes: the first term of each pair has the
  # latent model of both, see pglmm_bayes_cor_terms())
  is.cor <- field.type %in% c("cor", "cor.copy")
  is.field <- is.spde | is.ar1 | is.cor
  term.rms <- NULL
  if (prior != "inla.default" || any(is.field)) {
    term.rms <- if (sparse) {
      vapply(sparse_terms, function(z) if (is.null(z$cov.rms)) 1 else z$cov.rms, 1)
    } else {
      vapply(seq_along(f_form), function(i) {
        if (grepl("phyr_inla$weights", f_form[i], fixed = TRUE)) pglmm_rms(inla_weights[[i]]) else 1
      }, 1)
    }
  }
  if (prior != "inla.default") {
    hyper <- lapply(term.rms, function(r) {
      pc.hyper <- pcprior
      if (prior == "pc.prior.auto") pc.hyper$prec$param[1] <- pc.hyper$prec$param[1] / r
      pc.hyper
    })
    f_form <- vapply(seq_along(f_form), function(i) {
      if (isTRUE(is.field[i])) return(f_form[i])
      sub("[)]$", paste0(", hyper = phyr_inla$hyper[[", i, "]])"), f_form[i])
    }, "")
  }
  # spatial terms: the models of INLA (see pglmm_bayes_field_term()), with the
  # prior of the standard deviation of the other terms (with prior =
  # "inla.default", whose log-gamma prior of the precision is not one of
  # these models, that of "pc.prior.auto"); temporal terms: the
  # hyperparameters of 'ar1', with the prior of the precision of the other
  # terms, starting from the maximum likelihood fit (field.init)
  inla_spde <- NULL
  init.of <- function(what, i) {
    v <- field.init[[what]]
    if (!is.null(v) && names(sparse_terms)[i] %in% names(v)) v[[names(sparse_terms)[i]]]
  }
  if (any(is.spde)) {
    sigma.prior <- if (prior == "inla.default") {
      pglmm_bayes_pcprior("pc.prior.auto", family, formula, data, prior.weights, prior_mu, prior_alpha, y.scale)
    } else {
      pcprior
    }
    inla_spde <- lapply(seq_along(sparse_terms), function(i) {
      if (!is.spde[i]) return(NULL)
      sigma.par <- sigma.prior$prec$param
      if (prior %in% c("pc.prior.auto", "inla.default")) sigma.par[1] <- sigma.par[1] / term.rms[i]
      pglmm_bayes_spde(sparse_terms[[i]], sigma.par, sd.init = exp(-s2.init[i] / 2), range.init = init.of("range", i))
    })
  }
  # (space-time terms: rho is that of the groups of the spatial field)
  has.rho <- is.ar1 | (is.spde & vapply(sparse_terms, function(z) !is.null(z$groups), TRUE))
  if (any(has.rho)) {
    if (is.null(hyper)) hyper <- vector("list", length(sparse_terms))
    for (i in which(has.rho)) {
      hyper[[i]] <- pglmm_bayes_ar1_hyper(sparse_terms[[i]], hyper[[i]], log.prec.init = s2.init[i],
                                          rho.init = init.of("rho", i))
    }
  }

  # (each model and its effects in variables of their own: INLA names files
  # after them)
  for (i in which(field.type == "cor")) {
    cor.model <- pglmm_bayes_cor_model(sparse_terms[[i]], if (!is.null(hyper)) hyper[c(i, i + 1)] else list(NULL, NULL), s2.init[c(i, i + 1)],
                                       cor.init = if (!is.null(field.init$cor)) {
                                         field.init$cor[pglmm_cor_name(sparse_terms[[i]]$pair)]
                                       })
    assign(paste0("phyr_inla_cor", i), cor.model)
    for (k in c(i, i + 1)) assign(paste0("inla_effects_cor", k), inla_effects[[k]])
  }

  f_form <- paste(f_form, collapse = " + ")

  # the objects of the f() terms, in one object with a reserved name: INLA
  # evaluates the arguments of f() in its data first, so that columns of the
  # data with the names of these objects (e.g. diagonal) replaced them; its
  # data are only the columns of X, the response and the offset (see below)
  phyr_inla <- list(weights = inla_weights, Cmat = inla_Cmat,
                    values = if (sparse) inla_values, reps = inla_reps, groups = inla_groups, spde = inla_spde,
                    vb = inla_vb,
                    s2 = s2.init, diagonal = diagonal,
                    hyper = hyper)
  # (X centred and scaled, and the response of gaussian models centred: see
  # pglmm_bayes_x_scaling())
  offset.values <- if (is.null(model.offset(mframe))) rep(0, n) else as.numeric(model.offset(mframe))
  x.scaling <- pglmm_bayes_x_scaling(X, Y, base_family, offset.values, bayes_options)
  Y.inla <- Y
  if (!is.null(x.scaling) && x.scaling$center != 0) Y.inla <- Y.inla - x.scaling$center
  if (y.scale != 1) Y.inla <- Y.inla / y.scale
  if (is.hurdle) Y.inla[Y.inla == 0] <- NA
  argus <- pglmm_bayes_inla_args(environment(), family, base_family, X, Y.inla,
                                 mframe, n, p, f_form, sparse, inla_A, resid.init, Ntrials, link, prior.weights, verbose,
                                 bayes_options, calc.DIC, calc.WAIC, posterior.sample,
                                 return.fitted.marginals, y.scale)
  # (the precisions of the priors of the fixed effects, in the units of X)
  fixed.prec <- as.numeric(unlist(argus$control.fixed$prec))
  if (!is.null(x.scaling)) argus <- pglmm_bayes_x_args(argus, X, x.scaling)
  if (!is.null(zi.setup)) argus <- pglmm_bayes_zi_args(argus, zi.setup, base_family, Y, Ntrials)
  if (!is.null(cut.setup)) argus <- pglmm_bayes_cut_args(argus, cut.setup)
  if (family == "tweedie") {
    tweedie.setup <- pglmm_bayes_tweedie_setup(disp.init, argus$control.family$hyper)
    argus$control.family$hyper <- tweedie.setup$hyper
  }
  ordinal.ic <- NULL
  if (!is.null(ordinal.setup)) {
    argus <- pglmm_bayes_ordinal_args(argus, ordinal.setup, Y, prior.weights, environment())
    if ((calc.DIC || calc.WAIC) && length(categories) > 2) argus$control.compute$config <- TRUE
  }
  # (the quantiles of the results)
  if (!is.null(argus$quantiles)) argus$quantiles <- sort(unique(c(argus$quantiles, 0.025, 0.5, 0.975)))
  out <- if (any(is.cor)) pglmm_bayes_cor_inla(argus) else do.call(INLA::inla, argus)
  if (any(is.cor)) out <- pglmm_bayes_cor_results(out, sparse_terms)
  # (also with the priors of the fixed effects in control.fixed, which are in the units of the response: not
  # with control.family, which has the prior of the residual precision)
  if (family == "gaussian" && is.null(bayes_options$control.family)) {
    out$mlik <- out$mlik + pglmm_bayes_mlik_shift(out, Y, y.scale)
  }
  if (y.scale != 1) {
    out <- pglmm_bayes_unscale(out, y.scale, n = sum(!is.na(Y)),
                               n.flat = sum(fixed.prec == 0))
    s2.init <- s2.init - 2 * log(y.scale) # (log precisions)
  }
  if (!is.null(x.scaling)) out <- pglmm_bayes_unscale_x(out, X, x.scaling, fixed.prec)
  # the hyperparameters of the likelihood (residual precision, dispersion,
  # zero inflation) are the first rows of summary.hyperpar, read by position
  # below: one fixed in bayes_options$control.family is not in it, and the
  # others were taken for it (e.g. zi = 156, a precision of a random term)
  n.lik <- (family == "gaussian") + (base_family %in% c("nbinomial", "Gamma", "beta", "betabinomial", "ordbeta")) + sum(cut.setup$cuts) +
    (if (!is.null(zi.setup)) zi.setup$k else grepl("zeroinflated", family))
  n.re <- sum(grepl("inla_effects", rownames(out$summary.hyperpar), fixed = TRUE))
  if (nrow(out$summary.hyperpar) - n.re != n.lik) {
    phyr_abort("pglmm(bayes = TRUE) needs the hyperparameters of the likelihood (the residual precision, ",
               "dispersion or zero inflation) to be estimated: do not fix them in ",
               "bayes_options$control.family.")
  }
  # names of the fixed effects, as with the formula (out$names.fixed keeps
  # those of INLA, for inla.posterior.sample())
  rownames(out$summary.fixed) <- colnames(X)
  names(out$marginals.fixed) <- colnames(X)

  if (!is.null(ordinal.setup)) ordinal.setup <- pglmm_bayes_ordinal_gaps(ordinal.setup, out, Y)
  if (!is.null(ordinal.setup) && (calc.DIC || calc.WAIC) && length(categories) > 2) {
    # (the DIC of INLA is the same, unless it is missing)
    if (calc.WAIC || !is.finite(out$dic$dic)) ordinal.ic <- pglmm_bayes_ordinal_ic(out, ordinal.setup, Y, prior.weights)
    if (!posterior.sample) out$misc$configs <- NULL
  }
  # (the observations are the first n rows of APredictor, see pglmm_bayes_has_A(); also
  # for ordinal models, in all the engines: pglmm_bayes_ordinal_args())
  out$has.A <- !is.null(argus$control.predictor$A)
  if (family == "tweedie") {
    out$tweedie <- tweedie.setup
    tweedie.ic <- pglmm_bayes_tweedie_ic(out, Y, prior.weights)
  } else {
    tweedie.ic <- list(DIC = 0, WAIC = 0)
  }
  if (is.hurdle) out$hurdle <- pglmm_bayes_hurdle_zeros(Y, hurdle.setup, prior.weights, calc.DIC, calc.WAIC)
  if (calc.DIC) {
    # (ordinal models: that of INLA is the same, without the error of simulations, unless it is missing)
    DIC <- if (is.null(ordinal.ic) || is.finite(out$dic$dic)) out$dic$dic + (if (is.hurdle) out$hurdle$dic else 0) + tweedie.ic$DIC else ordinal.ic$DIC
  } else {
    DIC <- NULL
  }

  if (calc.WAIC) {
    WAIC <- if (is.null(ordinal.ic)) out$waic$waic + (if (is.hurdle) out$hurdle$waic else 0) + tweedie.ic$WAIC else ordinal.ic$WAIC
  } else {
    WAIC <- NULL
  }

  if (marginal.summ == "median") marginal.summ <- "0.5quant"

  if (sparse) {
    nested <- vapply(sparse_terms, function(z) z$nested, TRUE)
    random.effects <- stats::setNames(vector("list", length(sparse_terms)), names(sparse_terms)) # names only
  } else {
    nested <- sapply(random.effects, length) %in% c(1, 2, 4)
  }

  hyper.summ <- pglmm_bayes_hyperpar(out, family, base_family, marginal.summ, prior, random.effects,
                                     if (sparse) sparse_terms, y.scale, n.zi = zi.setup$k, n.cut = sum(cut.setup$cuts))
  variances <- hyper.summ$variances
  variances.ci <- hyper.summ$variances.ci
  resid_var <- hyper.summ$resid_var
  resid_var.ci <- hyper.summ$resid_var.ci
  disp.name <- hyper.summ$disp.name
  disp <- hyper.summ$disp
  disp.ci <- hyper.summ$disp.ci
  zi.results <- if (!is.null(zi.setup)) pglmm_bayes_zi_results(out, zi.setup, marginal.summ,
                                                                  if (base_family == "poisson" && !is.null(prior.weights)) prior.weights else 1,
                                                                  priors.given = !is.null(bayes_options$control.family$hyper))
  cut.results <- if (!is.null(cut.setup)) pglmm_bayes_cut_results(out, cut.setup, marginal.summ)
  if (!is.null(ordinal.setup)) cut.results <- pglmm_bayes_ordinal_results(out, ordinal.setup, marginal.summ, categories)
  # (the power of Tweedie models)
  cut.results <- c(cut.results, hyper.summ$power)
  if (!is.null(hurdle.setup)) {
    zi.results <- pglmm_bayes_zi_results(out, hurdle.setup, marginal.summ)
  } else if (is.hurdle) {
    hyper.summ[c("zi", "zi.ci")] <- pglmm_bayes_hurdle_zi(out$hurdle, marginal.summ)
  }
  zeroinflated_param <- if (is.null(zi.results)) hyper.summ$zi else zi.results$zi
  zeroinflated_param.ci <- hyper.summ$zi.ci
  hyper.terms <- hyper.summ$hyper.terms

  std.vars <- variances^0.5
  sd.terms <- c(std.vars[!nested], std.vars[nested], if (!is.null(resid_var)) sqrt(resid_var))

  if (marginal.summ == "median") marginal.summ <- "0.5quant"

  # (named, as with bayes = FALSE)
  B <- stats::setNames(out$summary.fixed[, marginal.summ], colnames(X))
  # the posterior standard deviations of the fixed effects, and their
  # covariance matrix (the posterior correlations of INLA's Gaussian
  # approximation, scaled by these standard deviations), by name
  B.se <- stats::setNames(out$summary.fixed[, "sd"], colnames(X))
  B.cor <- out$misc$lincomb.derived.correlation.matrix
  B.cov <- if (!is.null(B.cor) && all(dim(B.cor) == p)) {
    V <- as.matrix(B.cor) * outer(B.se, B.se)
    dimnames(V) <- list(colnames(X), colnames(X))
    V
  }
  # with the matrix A (sparse_method = "flow"), the first n fitted values are
  # those of the observations
  # (binomial data with numbers of trials: as proportions, as the fitted values)
  # (zero-inflated families: the fitted values of INLA are the means of the
  # count or binomial part, and the mean of the response is (1 - zi) times
  # them, as fitted())
  mu <- out$summary.fitted.values[seq_len(n), marginal.summ, drop = FALSE]
  fit.disp <- list(family = family.given, zi = zeroinflated_param)
  if (!is.null(disp.name)) fit.disp[[disp.name]] <- disp
  fit.disp <- c(fit.disp, cut.results)
  mean.y <- pglmm_response_mean(fit.disp, mu[, 1])
  H <- (if (!is.null(Ntrials)) Y / Ntrials else Y) - mean.y

  # the second estimate of INLA ("Gaussian"): the first one ("integration") is too low by
  # about one unit for each variance (e.g. 2.4 with three random terms, for 0.2 to
  # 0.4 of the second one, compared with exact values), so that the
  # comparisons of models favoured those with fewer random terms
  mlik <- unname(out$mlik[nrow(out$mlik), 1]) + (if (is.hurdle) out$hurdle$mlik else 0) + pglmm_bayes_tweedie_mlik(out)
  if (sparse) {
    scale_factors <- vapply(sparse_terms, function(z) z$mean.diag, 1)
    # INLA leaves out log|Cmatrix| / 2 of 'generic0' models from the marginal
    # likelihood (see pglmm_bayes_sparse_terms())
    log.lik <- mlik + sum(vapply(sparse_terms, function(z) z$logdetC / 2, 1))
  } else {
    scale_factors <- compute_scale_factors(random.effects)
    log.lik <- mlik + sum(vapply(seq_along(inla_Cmat), function(i) {
      n.rep <- if (is.null(inla_reps[[i]])) 1 else length(unique(inla_reps[[i]]))
      inla_logdet_cmatrix(inla_Cmat[[i]], n.rep) / 2
    }, 1))
  }

  results <- list(
    formula = formula, data = data, family = family.given, random.effects = random.effects,
    B = B, B.se = B.se,
    B.ci = out$summary.fixed[, c("0.025quant", "0.975quant")],
    B.cov = B.cov, B.zscore = NULL,
    B.pvalue = NULL, ss = sd.terms, s2n = variances[nested], s2r = variances[!nested],
    s2resid = resid_var, scale_factors = scale_factors,
    zi = zeroinflated_param, s2n.ci = variances.ci[nested, ],
    s2r.ci = variances.ci[!nested, ], s2resid.ci = resid_var.ci,
    zi.ci = zeroinflated_param.ci,
    hyper.terms = hyper.terms,
    logLik = log.lik, AIC = NULL, BIC = NULL, DIC = DIC, WAIC = WAIC,
    REML = NULL, bayes = TRUE, marginal.summ = marginal.summ,
    s2.init = s2.init, B.init = B.init, Y = Y, size = Ntrials, X = X, H = H,
    prior.weights = prior.weights,
    mu = mu, nested = nested, Zt = NULL, St = NULL,
    convcode = NULL, niter = NULL, inla.model = out
  )
  if (!is.null(disp.name)) {
    results[[disp.name]] <- disp
    results[[paste0(disp.name, ".ci")]] <- disp.ci
  }
  results[names(cut.results)] <- cut.results
  results[setdiff(names(zi.results), "zi")] <- zi.results[setdiff(names(zi.results), "zi")]
  if (any(is.field)) results$spatial <- hyper.summ$spatial
  if (sparse) {
    results$bayes_sparse <- list(
      method = if (any(vapply(sparse_terms, function(z) z$type == "flow", TRUE))) "flow" else "precision",
      # spatial terms: what predictions at new sites need (see
      # pglmm_bayes_field_term())
      fields = lapply(Filter(function(z) z$type %in% c("spde", "ar1"), sparse_terms), function(z) {
        z[c("name", "group", "nested", "to.latent", "n.cols", "col.labels")]
      }),
      latent = pglmm_bayes_sparse_latent(out, sparse_terms, n),
      # the levels reported by ranef() (see pglmm_ranef_bayes_sparse())
      report = lapply(sparse_terms, function(z) z$report)
    )
  }
  results <- new_communityPGLMM(results, "bayes")
  results
}

# The steps of pglmm_engine_bayes() ----

# The response given to INLA (Y), the numbers of trials of binomial data
# (Ntrials, NULL if none) and the prior weights (NULL if none)
pglmm_bayes_response <- function(Y, data, family, base_family) {
  # the response given to INLA is the column .pglmm_response of its data (the
  # response of the formula, evaluated): for binomial data given as
  # cbind(successes, failures), the numbers of successes (also when they are
  # expressions, e.g. cbind(n - failures, failures)), with the numbers of
  # trials in Ntrials (also for beta-binomial models); a factor response of
  # binomial models is 0 for its first level and 1 for the others, and a
  # logical one 1 for TRUE (as glm() and bayes = FALSE)
  Y <- pglmm_response_numeric(Y, family)
  if (is.matrix(Y) && ncol(Y) == 2) { # successes, failures
    Ntrials <- rowSums(Y) # total trials
    Y <- Y[, 1] # successes
  } else {
    Ntrials <- NULL
  }
  Y <- as.vector(Y)
  spec <- pglmm_family_spec(family)
  if (base_family %in% c("ordinal", "tweedie") || family == "hurdle.Gamma") spec$check(Y, 1)
  # (INLA crashed on non-integer counts, after a retry)
  if (base_family %in% c("poisson", "nbinomial", "binomial", "betabinomial") &&
      any(Y < 0 | abs(Y - round(Y)) > 1e-7, na.rm = TRUE) &&
      !(base_family %in% c("binomial", "betabinomial") && !is.null(pglmm_prior_weights(data)))) {
    phyr_abort('family = "', family, '" needs counts (integers, zero or larger) as response',
               if (base_family %in% c("binomial", "betabinomial")) " (or proportions with the numbers of trials as weights)",
               ".")
  }

  # prior weights (weights of pglmm()), as with bayes = FALSE: for gaussian
  # models, the precision of each observation multiplied by its weight (scale
  # of INLA); for binomial models, the numbers of trials of a proportion as
  # response (Ntrials, with the numbers of successes as response), also for
  # beta-binomial and zero-inflated binomial models; for poisson, negative
  # binomial, Gamma, beta and ordered beta models (and their zero-inflated forms), the
  # weights multiply the log-likelihood of each observation (weights of INLA)
  prior.weights <- pglmm_prior_weights(data)
  if (!is.null(prior.weights)) {
    # (also for the zero-inflated families: the numbers of trials of
    # zero-inflated binomial proportions, and the weights of the log-likelihood
    # of the zero-inflated poisson and negative binomial observations)
    if (family %in% c("binomial", "betabinomial", "zeroinflated.binomial")) {
      if (!is.null(Ntrials)) {
        phyr_abort("give binomial data either as cbind(successes, failures) or as proportions with ",
                   "weights (the numbers of trials), not both.")
      }
      if (any(Y < 0 | Y > 1)) {
        phyr_abort("with weights, the response of binomial models should be proportions ",
                   "(successes / trials, the weights).")
      }
      Y <- as.numeric(Y) * prior.weights
      if (any(abs(Y - round(Y)) > 1e-7)) phyr_warn("non-integer #successes in a binomial pglmm!")
      Ntrials <- prior.weights
    }
  }

  if (!is.null(Ntrials)) Ntrials <- pglmm_round_trials(Ntrials)
  list(Y = Y, Ntrials = Ntrials, prior.weights = prior.weights)
}

# The scale of the response of gaussian models: INLA gets the response divided
# by it, and pglmm_bayes_unscale() converts its results back. Two things in
# INLA are not on the scale of the data: its prior of the residual precision,
# log-gamma(1, 5e-5), which set the residual variance of responses with small
# units (a residual sd of 1e-3 or less: a variance 2 times too large, and 90
# times with 1e-4); and its numerics, which gave wrong variances (or crashed)
# for responses with large units (a residual sd of 1000 or more), whatever the
# priors, tolerances and starting values. The scale is the power of ten
# closest to the residual standard deviation without random terms, so that the
# responses with common units are given as they are. 1 (no scaling) if
# bayes_options has priors or values in the units of the response.
pglmm_bayes_y_scale <- function(family, formula, data, prior.weights, bayes_options) {
  if (family != "gaussian") return(1)
  lmod <- pglmm_bayes_init_fit(lm, formula, data, prior.weights)
  y <- stats::model.response(stats::model.frame(lmod))
  # (a floor for responses fitted almost exactly by the fixed effects)
  s <- max(stats::sigma(lmod), 1e-6 * stats::sd(y), na.rm = TRUE)
  if (!is.finite(s) || s <= 0) return(1)
  s <- 10^round(log10(s))
  given <- pglmm_bayes_in_units(bayes_options)
  if (s != 1 && length(given)) {
    phyr_inform("The response is given to INLA in its units, as bayes_options has ", paste(given, collapse = " and "),
                ". INLA can be inaccurate when the residual standard deviation is far from 1 (here about ",
                signif(s, 1), "): consider dividing the response by ", signif(s, 1), ".")
    return(1)
  }
  s
}

# The elements of bayes_options with priors or values in the units of the response
pglmm_bayes_in_units <- function(bayes_options) {
  c(intersect(c("control.family", "control.mode", "control.lincomb", "lincomb"), names(bayes_options)),
    if (any(grepl("^(prec|mean)", names(bayes_options$control.fixed)))) "control.fixed")
}

# What to add to the marginal log-likelihood of a gaussian model whose response Y was divided by s:
# the log-gamma priors of precisions (INLA's default for the residual one) are almost
# flat, and their densities in the units of the response are s^2 times (per unit
# of shape) those given to INLA. As s depends on the fixed effects, the marginal likelihoods of
# two models could differ by log(100) from this alone: they are those with the
# priors for the response divided by the power of ten closest to its standard deviation, the
# same for all the models of a response, and for all its units.
# Only the density is converted, not the exponential part of the log-gamma prior, exp(-5e-5 tau), for tau the precision given
# to INLA (about 1: a factor of one). The marginal likelihood is then that with a flat prior of the residual precision, with
# the same density for all the models. With the exponential part of the response divided by reference, the prior
# expects a residual variance of about 1e-4 reference^2, which is informative, and wrong, when the
# covariates explain nearly everything (the Bayes factor of a covariate with t = 7 was then against it)
pglmm_bayes_mlik_shift <- function(out, Y, s) {
  reference <- 10^round(log10(stats::sd(Y, na.rm = TRUE)))
  if (!is.finite(reference) || reference <= 0) return(0)
  hyper <- c(lapply(out$all.hyper$family, `[[`, "hyper"), lapply(out$all.hyper$random, `[[`, "hyper"))
  shape <- vapply(unlist(hyper, recursive = FALSE), function(h) {
    if (identical(as.character(h$short.name), "prec") && identical(as.character(h$prior), "loggamma") && !isTRUE(as.logical(h$fixed))) h$param[1] else 0
  }, 1)
  2 * sum(shape) * log(reference / s)
}

# The results of INLA (out) for the response divided by s, in the units of the
# response: summaries, marginals, the configurations of
# inla.posterior.sample(), the marginal likelihood, DIC, WAIC and CPO. n: the
# number of observations; n.flat: the number of fixed effects with a flat
# prior (whose density, 1 per unit of the effect, depends on the units).
# out$.args (the call of INLA, with its data and priors) is not converted.
pglmm_bayes_unscale <- function(out, s, n, n.flat) {
  values <- function(d, f = s) {
    cols <- intersect(names(d), c("mean", "sd", "mode", grep("quant$", names(d), value = TRUE)))
    d[cols] <- d[cols] * f
    d
  }
  # (marginals: the values x, and the densities y)
  marginal <- function(m, f = s) {
    if (is.null(m) || !is.matrix(m)) return(m)
    m[, 1] <- m[, 1] * f
    m[, 2] <- m[, 2] / f
    m
  }
  marginals <- function(z) {
    if (is.null(z)) return(NULL)
    a <- attributes(z)
    z <- lapply(z, function(m) if (is.list(m)) lapply(m, marginal) else marginal(m))
    attributes(z) <- a
    z
  }
  for (k in c("summary.fixed", "summary.linear.predictor", "summary.fitted.values", "summary.lincomb.derived")) {
    if (is.data.frame(out[[k]]) && nrow(out[[k]])) out[[k]] <- values(out[[k]])
  }
  out$summary.random <- lapply(out$summary.random, values)
  for (k in c("marginals.fixed", "marginals.linear.predictor", "marginals.fitted.values", "marginals.random",
              "marginals.lincomb.derived")) {
    if (length(out[[k]])) out[[k]] <- marginals(out[[k]])
  }

  # the hyperparameters: precisions are divided by s^2 and standard deviations
  # multiplied by s (on INLA's internal scale, their logs are shifted); the
  # ranges and correlations have no units of the response
  hyper.names <- rownames(out$summary.hyperpar)
  is.prec <- startsWith(hyper.names, "Precision for ")
  is.sd <- startsWith(hyper.names, "Stdev for ")
  factor.k <- ifelse(is.prec, 1 / s^2, ifelse(is.sd, s, 1))
  for (i in seq_along(hyper.names)) {
    cols <- setdiff(names(out$summary.hyperpar), "kld")
    out$summary.hyperpar[i, cols] <- out$summary.hyperpar[i, cols] * factor.k[i]
    if (length(out$marginals.hyperpar)) {
      out$marginals.hyperpar[[i]] <- marginal(out$marginals.hyperpar[[i]], factor.k[i])
    }
  }
  shift.of <- function(internal) {
    ifelse(startsWith(internal, "Log precision for "), -2 * log(s), ifelse(startsWith(internal, "log(Stdev) for "), log(s), 0))
  }
  internal <- rownames(out$internal.summary.hyperpar)
  if (!is.null(internal)) {
    cols <- setdiff(names(out$internal.summary.hyperpar), c("sd", "kld"))
    out$internal.summary.hyperpar[cols] <- out$internal.summary.hyperpar[cols] + shift.of(internal)
  }
  internal <- names(out$internal.marginals.hyperpar)
  for (i in seq_along(internal)) {
    if (is.matrix(out$internal.marginals.hyperpar[[i]])) {
      out$internal.marginals.hyperpar[[i]][, 1] <- out$internal.marginals.hyperpar[[i]][, 1] + shift.of(internal[i])
    }
  }
  shift <- shift.of(out$misc$theta.tags)
  out$mode$theta <- out$mode$theta + shift
  out$misc$theta.mode <- out$misc$theta.mode + shift
  out$mode$x <- out$mode$x * s
  for (k in intersect(names(out$joint.hyper), out$misc$theta.tags)) {
    out$joint.hyper[[k]] <- out$joint.hyper[[k]] + shift.of(k)
  }
  if (!is.null(out$misc$lincomb.derived.covariance.matrix)) {
    out$misc$lincomb.derived.covariance.matrix <- out$misc$lincomb.derived.covariance.matrix * s^2
  }

  # the configurations, which inla.posterior.sample() draws from
  if (!is.null(out$misc$configs)) {
    out$misc$configs$offsets <- out$misc$configs$offsets * s
    out$misc$configs$config <- lapply(out$misc$configs$config, function(cf) {
      cf$theta <- cf$theta + shift
      for (k in c("mean", "improved.mean")) cf[[k]] <- cf[[k]] * s
      for (k in c("Q", "Qprior")) if (!is.null(cf[[k]])) cf[[k]] <- cf[[k]] / s^2
      if (!is.null(cf$Qinv)) cf$Qinv <- cf$Qinv * s^2
      # (means and variances)
      for (k in c("APredictor", "Predictor")) {
        if (length(cf[[k]])) cf[[k]] <- cf[[k]] %*% diag(c(s, s^2)) |> structure(dimnames = dimnames(cf[[k]]))
      }
      cf
    })
  }

  # the densities of the observations
  out$mlik <- out$mlik - (n - n.flat) * log(s)
  for (k in c("dic", "mean.deviance", "deviance.mean", "family.dic")) {
    if (!is.null(out$dic[[k]])) out$dic[[k]] <- out$dic[[k]] + 2 * n * log(s)
  }
  if (!is.null(out$dic$local.dic)) out$dic$local.dic <- out$dic$local.dic + 2 * log(s)
  if (!is.null(out$waic$waic)) out$waic$waic <- out$waic$waic + 2 * n * log(s)
  if (!is.null(out$waic$local.waic)) out$waic$local.waic <- out$waic$local.waic + 2 * log(s)
  if (length(out$cpo$cpo)) out$cpo$cpo <- out$cpo$cpo / s
  if (length(out$po$po)) out$po$po <- out$po$po / s
  if (length(out$gcpo$gcpo)) out$gcpo$gcpo <- out$gcpo$gcpo / s
  out$offset.linear.predictor <- out$offset.linear.predictor * s
  out
}

# The family of INLA (family), the family given (family.given) and the link
# of binomial models (NULL: logit)
pglmm_bayes_family <- function(family) {
  # (the fit stores the name of the family given, e.g. zeroinflated.poisson,
  # as with bayes = FALSE; INLA gets its own, e.g. zeroinflatedpoisson1)
  family.given <- family
  # the link of binomial models (probit or cloglog; NULL: the default, logit),
  # given to INLA in control.family
  link <- attr(family, "link")
  family <- as.vector(family)
  if (family == "zeroinflated.binomial") {
    family <- "zeroinflatedbinomial1"
  }
  if (family == "zeroinflated.poisson") {
    family <- "zeroinflatedpoisson1"
  }
  if (family == "zeroinflated.nbinomial") {
    family <- "zeroinflatednbinomial1"
  }
  # (Gamma: the log link, whose precision parameter is the shape; beta: the
  # precision phi; beta-binomial: the overdispersion rho = 1 / (1 + phi), with
  # the parameters of bayes = FALSE)
  if (family %in% c("Gamma", "hurdle.Gamma")) family <- "gamma"

  list(family = family, family.given = family.given, link = link)
}

# The fit of lm() or glm() (fun) without random terms that gives initial
# values and the scale of the default prior, with the prior weights (the
# column .pglmm_weights of data, as lm() and glm() look for weights in data):
# the numbers of trials of proportions, which would otherwise be fitted as
# unweighted proportions
pglmm_bayes_init_fit <- function(fun, formula, data, prior.weights, ...) {
  if (is.null(prior.weights)) {
    fun(formula = formula, data = data, na.action = na.omit, ...)
  } else {
    suppressWarnings(fun(formula = formula, data = data, na.action = na.omit,
                         weights = .pglmm_weights, ...))
  }
}

# Initial values: B.init, and s2.init and resid.init (gaussian models) as log
# precisions; q: the number of random terms (with the residual variance of
# gaussian models)
pglmm_bayes_init <- function(formula, data, family, base_family, link, prior.weights, s2.init, B.init,
                             p, n.re, sparse, sparse_terms, random.effects, y.scale = 1, family.given = family,
                             X = NULL, Y = NULL, offset = NULL) {
  if (family == "gaussian") n.re <- n.re + 1
  # s2.init: one value, or one per random term (and the residual variance)
  if (!is.null(s2.init)) {
    if (length(s2.init) == 1) {
      s2.init <- rep(s2.init, n.re)
    } else if (length(s2.init) != n.re) {
      term.names <- if (sparse) names(sparse_terms) else re_term_names(list(random.effects = random.effects))
      if (family == "gaussian") term.names <- c(term.names, "residual")
      phyr_abort("s2.init should have one value, or one per random term (", n.re, ": ",
                 paste(term.names, collapse = ", "), "); it has ", length(s2.init), ".")
    }
  }

  if (family.given %in% c("ordinal", "tweedie", "hurdle.Gamma")) {
    # (the starting values of bayes = FALSE: not all of them have a family of glm())
    spec <- pglmm_family_spec(family.given)
    start <- suppressWarnings(spec$start(formula, data, X, Y, 1, if (!is.null(offset)) as.numeric(offset)))
    if (length(B.init) != p) B.init <- start$B
    B.init <- matrix(as.numeric(B.init), ncol = 1)
    if (is.null(s2.init)) s2.init <- rep(0.5 / n.re, n.re)
  } else if (family == "gaussian") {
    if (!is.null(B.init) & length(B.init) != p) {
      phyr_warn("B.init not correct length, so computed B.init using glm()")
    }
    if ((is.null(B.init) | (!is.null(B.init) & length(B.init) != p)) & !is.null(s2.init)) {
      B.init <- pglmm_bayes_init_fit(lm, formula, data, prior.weights)$coefficients
    }
    if (!is.null(B.init) & is.null(s2.init)) {
      s2.init <- rep(var(pglmm_bayes_init_fit(lm, formula, data, prior.weights)$residuals) / n.re, n.re)
    }
    if ((is.null(B.init) | (!is.null(B.init) & length(B.init) != p)) & is.null(s2.init)) {
      B.init <- pglmm_bayes_init_fit(lm, formula, data, prior.weights)$coefficients
      s2.init <- rep(var(pglmm_bayes_init_fit(lm, formula, data, prior.weights)$residuals) / n.re, n.re)
    }
  } else {
    if (!is.null(B.init) & length(B.init) != p) {
      phyr_warn("B.init not correct length, so computed B.init using glm()")
    }
    # (the families of glm() closest to those of the model; binomial() deparses
    # its argument link, so it gets a variable, not an expression, which covr
    # instruments into several lines)
    glm_link <- if (is.null(link)) "logit" else link
    glm_family <- switch(base_family,
      nbinomial = stats::poisson(),
      Gamma = stats::Gamma(link = "log"),
      beta = ,
      ordbeta = stats::quasibinomial(),
      betabinomial = stats::binomial(),
      binomial = stats::binomial(link = glm_link),
      base_family
    )
    glm_bayes <- pglmm_bayes_init_fit(glm, formula, data, prior.weights, family = glm_family)
    if ((is.null(B.init) | (!is.null(B.init) & length(B.init) != p))) {
      B.init <- t(matrix(glm_bayes$coefficients, ncol = p))
    } else {
      B.init <- matrix(B.init, ncol = 1)
    }
    if (is.null(s2.init)) {
      s2.init <- rep(var(glm_bayes$residuals) / n.re, n.re)
    }
  }
  # (as precisions; variances of 0, e.g. from ML.init, would give infinite ones)
  # (of the response given to INLA, divided by y.scale)
  s2.init <- log(1 / pmax(s2.init / y.scale^2, 1e-4))

  if (family == "gaussian") {
    resid.init <- s2.init[n.re]
    s2.init <- s2.init[-n.re]
  }

  list(B.init = B.init, s2.init = s2.init, resid.init = if (family == "gaussian") resid.init, q = n.re)
}

# The penalized complexity prior of the standard deviations of the random
# terms (NULL with prior = "inla.default"), for the response divided by y.scale
pglmm_bayes_pcprior <- function(prior, family, formula, data, prior.weights, prior_mu, prior_alpha,
                                y.scale = 1) {
  pcprior <- NULL
  if (prior == "pc.prior.auto") {
    if (family == "gaussian") {
      # (with prior weights, the residual standard deviation of an
      # observation of weight 1)
      lmod <- pglmm_bayes_init_fit(lm, formula, data, prior.weights)
      sdres <- if (is.null(prior.weights)) sd(residuals(lmod)) else stats::sigma(lmod)
      pcprior <- list(prec = list(prior = "pc.prec", param = c(3 * sdres, 0.01)))
    } else {
      # other families: P(sd > 1) = 0.1 on the scale of the link function
      pcprior <- list(prec = list(prior = "pc.prec", param = c(1, 0.1)))
    }
  }

  if (prior == "pc.prior") {
    pcprior <- list(prec = list(prior = "pc.prec", param = c(prior_mu, prior_alpha)))
  }

  if (prior == "uninformative") {
    pcprior <- list(prec = list(prior = "pc.prec", param = c(100, 0.99)))
    ## very flat prior, generally not recommended!
  }

  # (the bounds above are in the units of the response, given or from the data)
  if (!is.null(pcprior)) pcprior$prec$param[1] <- pcprior$prec$param[1] / y.scale

  pcprior
}

# The random terms of the INLA formula: their values (effects), weights,
# precision matrices (Cmat), values of the levels (sparse: values) or
# replicates (dense: reps), variational Bayes corrections (vb), the f() terms
# (f_form, without their priors) and for the flow, the matrix A
pglmm_bayes_effects <- function(sparse, sparse_terms, random.effects, data, n, bayes_options) {
  inla_values <- inla_reps <- inla_groups <- inla_A <- NULL
  # the random terms of the INLA formula
  if (sparse) {
    inla_effects <- lapply(sparse_terms, function(z) z$idx)
    inla_weights <- lapply(sparse_terms, function(z) z$w)
    inla_Cmat <- lapply(sparse_terms, function(z) z$C)
    inla_values <- lapply(sparse_terms, function(z) z$values)
    inla_reps <- inla_groups <- lapply(sparse_terms, function(z) NULL)
    # phylogenetic flow and spatial terms: the rates of the branches (the
    # nodes of the mesh) are linked to the observations by the matrix A of
    # control.predictor, A = [I, D_1, D_2, ...] (see pglmm_bayes_sparse_terms()
    # and pglmm_bayes_field_term()); the other terms and the fixed effects are
    # on the first n rows of the latent predictor
    is.A <- vapply(sparse_terms, function(z) z$type %in% c("flow", "spde", "ar1"), TRUE)
    inla_A <- NULL
    if (any(is.A)) {
      n.A.cols <- vapply(sparse_terms[is.A], function(z) ncol(z$D), 1)
      n.A <- n + sum(n.A.cols)
      start.at <- n + cumsum(c(0, n.A.cols))[seq_along(n.A.cols)]
      for (i in seq_along(sparse_terms)) {
        if (is.A[i]) {
          k <- which(which(is.A) == i)
          rows <- start.at[k] + seq_len(n.A.cols[k])
          inla_effects[[i]] <- rep(NA, n.A)
          inla_effects[[i]][rows] <- if (sparse_terms[[i]]$type == "flow") seq_len(n.A.cols[k]) else sparse_terms[[i]]$idx
          if (!is.null(sparse_terms[[i]]$reps)) {
            inla_reps[[i]] <- rep(NA, n.A)
            inla_reps[[i]][rows] <- sparse_terms[[i]]$reps
          }
          if (!is.null(sparse_terms[[i]]$groups)) {
            inla_groups[[i]] <- rep(NA, n.A)
            inla_groups[[i]][rows] <- sparse_terms[[i]]$groups
          }
        } else {
          inla_effects[[i]] <- c(inla_effects[[i]], rep(NA, n.A - n))
          if (!is.null(inla_weights[[i]])) inla_weights[[i]] <- c(inla_weights[[i]], rep(0, n.A - n))
        }
      }
      inla_A <- do.call(cbind, c(list(Matrix::Diagonal(n)), lapply(sparse_terms[is.A], function(z) z$D)))
    }
    f_form <- vapply(seq_along(sparse_terms), function(i) {
      if (sparse_terms[[i]]$type == "ar1") {
        effect <- paste0("f(inla_effects[['", names(sparse_terms)[i], "']]")
        if (!is.null(sparse_terms[[i]]$groups)) {
          # (a phylogeny and the steps of time)
          return(paste0(effect, ", model = 'generic0', constr = FALSE, Cmatrix = phyr_inla$Cmat[[", i,
                        "]], values = phyr_inla$values[[", i, "]], hyper = Filter(length, phyr_inla$hyper[[", i,
                        "]]['prec']), group = phyr_inla$groups[[", i, "]], ngroup = ", max(sparse_terms[[i]]$groups),
                        ", control.group = list(model = 'ar1', hyper = phyr_inla$hyper[[", i,
                        "]]['rho']), vb.correct = phyr_inla$vb[[", i, "]], diagonal = phyr_inla$diagonal)"))
        }
        return(paste0(effect, ", model = 'ar1', hyper = phyr_inla$hyper[[", i, "]]",
                      if (!is.null(sparse_terms[[i]]$reps)) paste0(", replicate = phyr_inla$reps[[", i, "]]"),
                      ", vb.correct = phyr_inla$vb[[", i, "]])"))
      }
      if (sparse_terms[[i]]$type == "spde") {
        # (the model of INLA, with its priors, is made by pglmm_engine_bayes())
        return(paste0("f(inla_effects[['", names(sparse_terms)[i], "']], model = phyr_inla$spde[[", i, "]]",
                      if (!is.null(sparse_terms[[i]]$reps)) paste0(", replicate = phyr_inla$reps[[", i, "]]"),
                      if (!is.null(sparse_terms[[i]]$groups)) { # (a mesh and the steps of time)
                        paste0(", group = phyr_inla$groups[[", i, "]], ngroup = ", max(sparse_terms[[i]]$groups),
                               ", control.group = list(model = 'ar1', hyper = phyr_inla$hyper[[", i, "]]['rho'])")
                      },
                      ", vb.correct = phyr_inla$vb[[", i, "]])"))
      }
      if (sparse_terms[[i]]$type %in% c("cor", "cor.copy")) {
        # (correlated terms: the model of both, and a copy of its values for the
        # slope, see pglmm_bayes_cor_terms())
        effect <- paste0("f(inla_effects_cor", i,
                         if (!is.null(sparse_terms[[i]]$w)) paste0(", phyr_inla$weights[[", i, "]]"))
        return(if (sparse_terms[[i]]$type == "cor") {
          paste0(effect, ", model = phyr_inla_cor", i, ", values = phyr_inla$values[[", i, "]], vb.correct = phyr_inla$vb[[", i, "]])")
        } else {
          paste0(effect, ", copy = 'inla_effects_cor", i - 1, "')")
        })
      }
      # all levels of the term (for phylogenies: all nodes but the root, or all
      # branches for the flow)
      paste0("f(inla_effects[['", names(sparse_terms)[i], "']]",
             if (!is.null(sparse_terms[[i]]$w)) paste0(", phyr_inla$weights[[", i, "]]"),
             ", model = 'generic0', constr = FALSE, Cmatrix = phyr_inla$Cmat[[", i,
             "]], values = phyr_inla$values[[", i, "]], initial = phyr_inla$s2[", i,
             "], vb.correct = phyr_inla$vb[[", i, "]]",
             # (the precisions of the rates of the flow are the lengths of the branches, of very
             # different sizes: a value added to all of them changed the model)
             if (sparse_terms[[i]]$type != "flow") ", diagonal = phyr_inla$diagonal", ")")
    }, "")
    # the variational Bayes correction of the means of INLA (control.vb), of
    # the same random variables as with the dense model: INLA corrects the f()
    # terms with at most f.enable.limit[1] (30) values, i.e. the terms with at
    # most 30 levels in the dense model, but the sparse terms have more values
    # (the internal nodes of the phylogenies), so that the means and the
    # fitted values of non-gaussian models differed (by up to 7% of a
    # posterior sd): the levels in the data of the terms with at most that
    # many, and no other values. The levels of the flow are sums of the rates
    # of the branches, which cannot be corrected as such: all the branches of
    # these terms are corrected (which gave random effects and fitted values
    # closer to those of the dense model than correcting none).
    vb.limit <- pglmm_inla_vb_limit(bayes_options)
    inla_vb <- lapply(sparse_terms, function(z) {
      if (length(z$report$rows) > vb.limit) return(FALSE)
      # (spatial and temporal terms: the latent values in the support of
      # their levels, not all the nodes of the mesh: as accurate (posterior
      # sd within 3e-5) and about twice as fast)
      switch(z$type, flow = seq_len(nrow(z$C)), spde = , ar1 = z$vb.rows, z$report$rows)
    })
  } else {
    inla_effects <- vector("list", length = length(random.effects))
    if (is.null(names(random.effects))) {
      names(inla_effects) <- as.character(1:length(inla_effects))
    } else { # assign names so that the inla.model has names in random terms
      names(inla_effects) <- names(random.effects)
    }
    inla_Cmat <- inla_weights <- inla_reps <- inla_effects

    for (i in seq_along(random.effects)) {
      if (length(random.effects[[i]]) == 1) {
        # nested term: 1|sp@site, 1|sp__@site, 1|sp@site__, 1|sp__@site__
        merged <- pglmm_bayes_merged(random.effects[[i]][[1]])
        inla_effects[[i]] <- merged$group
        inla_Cmat[[i]] <- solve(merged$V)
      } else if (length(random.effects[[i]]) == 2) {
        # nested term: x|sp@site, x|sp__@site, x|sp@site__, x|sp__@site__
        merged <- pglmm_bayes_merged(random.effects[[i]][[2]])
        inla_effects[[i]] <- merged$group
        inla_weights[[i]] <- random.effects[[i]][[1]]
        inla_Cmat[[i]] <- solve(merged$V)
      } else if (length(random.effects[[i]]) == 3) {
        # non-nested term: e.g. 1|sp__, x|sp__
        inla_effects[[i]] <- as.numeric(random.effects[[i]][[2]])
        inla_Cmat[[i]] <- solve(random.effects[[i]][[3]])
        inla_weights[[i]] <- random.effects[[i]][[1]]
      } else { # nested term: 1|sp@site, 1|sp__@site, 1|sp@site__, 1|sp__@site__
        inla_effects[[i]] <- as.numeric(random.effects[[i]][[2]])
        inla_Cmat[[i]] <- solve(random.effects[[i]][[3]])
        inla_weights[[i]] <- random.effects[[i]][[1]]
        inla_reps[[i]] <- as.numeric(random.effects[[i]][[4]])
      }
    }

    f_form <- vector(mode = "character", length = length(random.effects))
    for (i in seq_along(random.effects)) {
      if (length(random.effects[[i]]) == 3) { # non-nested term
        if (length(random.effects[[i]][[1]]) == 1) { # 1 | sp, 1 | sp__, 1 | site, 1 | site__
          f_form[i] <- paste0("f(inla_effects[['", names(inla_effects)[i], "']], model = 'generic0', constr = FALSE, Cmatrix = phyr_inla$Cmat[[", i, "]], initial = phyr_inla$s2[", i, "], diagonal = phyr_inla$diagonal)")
        } else { # x | sp, x | sp__, x | site, x | site__
          f_form[i] <- paste0("f(inla_effects[['", names(inla_effects)[i], "']], phyr_inla$weights[[", i, "]], model = 'generic0', constr = FALSE, Cmatrix = phyr_inla$Cmat[[", i, "]], initial = phyr_inla$s2[", i, "], diagonal = phyr_inla$diagonal)")
        }
      } else { # nested term 1 | sp__@site, etc.
        if (length(random.effects[[i]]) == 4) {
          if (length(random.effects[[i]][[1]]) == 1) {
            f_form[i] <- paste0("f(inla_effects[['", names(inla_effects)[i], "']], model = 'generic0', constr = FALSE, Cmatrix = phyr_inla$Cmat[[", i, "]], replicate = phyr_inla$reps[[", i, "]], initial = phyr_inla$s2[", i, "], diagonal = phyr_inla$diagonal)")
          } else { # slope of a list of 4 (x, g1, covar, g2): the covariate as weights
            f_form[i] <- paste0("f(inla_effects[['", names(inla_effects)[i], "']], phyr_inla$weights[[", i, "]], model = 'generic0', constr = FALSE, Cmatrix = phyr_inla$Cmat[[", i, "]], replicate = phyr_inla$reps[[", i, "]], initial = phyr_inla$s2[", i, "], diagonal = phyr_inla$diagonal)")
          }
        } else { # length of 1 or 2: specified as a matrix (1|sp__@site) or list of 2 (x|sp__@site)
          if (length(random.effects[[i]]) == 1) { # (1|sp__@site) etc.
            f_form[i] <- paste0("f(inla_effects[['", names(inla_effects)[i], "']], model = 'generic0', constr = FALSE, Cmatrix = phyr_inla$Cmat[[", i, "]], initial = phyr_inla$s2[", i, "], diagonal = phyr_inla$diagonal)")
          } else {
            if (length(random.effects[[i]]) == 2) { # (x|sp__@site) etc.
              f_form[i] <- paste0("f(inla_effects[['", names(inla_effects)[i], "']], phyr_inla$weights[[", i, "]], model = 'generic0', constr = FALSE, Cmatrix = phyr_inla$Cmat[[", i, "]], initial = phyr_inla$s2[", i, "], diagonal = phyr_inla$diagonal)")
            } else { # other lengths? just in case ...
              f_form[i] <- paste0("f(inla_effects[['", names(inla_effects)[i], "']], model = 'generic0', constr = FALSE, Cmatrix = phyr_inla$Cmat[[", i, "]], initial = phyr_inla$s2[", i, "], diagonal = phyr_inla$diagonal)")
            }
          }
        }
      }
    }
  }

  if (!sparse) {
    # the variational Bayes correction of the means (see above) of the terms
    # with at most f.enable.limit[1] values, and not of the others (which INLA
    # partly corrects by default)
    vb.limit <- pglmm_inla_vb_limit(bayes_options)
    inla_vb <- lapply(seq_along(inla_Cmat), function(i) {
      n.rep <- if (is.null(inla_reps[[i]])) 1 else length(unique(inla_reps[[i]]))
      nrow(inla_Cmat[[i]]) * n.rep <= vb.limit
    })
    f_form <- vapply(seq_along(f_form), function(i) {
      sub("[)]$", paste0(", vb.correct = phyr_inla$vb[[", i, "]])"), f_form[i])
    }, "")
  }

  list(effects = inla_effects, weights = inla_weights, Cmat = inla_Cmat, values = inla_values,
       reps = inla_reps, groups = inla_groups, vb = inla_vb, A = inla_A, f_form = f_form)
}

# The arguments of INLA::inla(): the defaults of phyr for the control
# arguments not given in bayes_options, the data (the columns of X, the
# response and the offset) and the formula, whose f() terms (f_form) refer to
# the objects inla_effects and phyr_inla of env
pglmm_bayes_inla_args <- function(env, family, base_family, X, Y, mframe, n, p, f_form, sparse, inla_A,
                                  resid.init, Ntrials, link, prior.weights, verbose, bayes_options,
                                  calc.DIC, calc.WAIC, posterior.sample, return.fitted.marginals,
                                  y.scale = 1) {
  argus <- c(
    list(
      verbose = verbose,
      family = family
    ),
    bayes_options
  )
  # priors of the fixed effects (unless given in bayes_options$control.fixed):
  # see pglmm_bayes_fixed_prec(); by the names of the columns of X given to
  # INLA (inla_X1, ...; the intercept is one of them)
  offset.values <- model.offset(mframe)
  if (!is.null(offset.values) && y.scale != 1) offset.values <- offset.values / y.scale
  fixed.prec <- pglmm_bayes_fixed_prec(X, Y, base_family, if (is.null(offset.values)) 0 else as.numeric(offset.values))
  names(fixed.prec) <- paste0("inla_X", seq_len(p))
  ctrl.fixed <- pglmm_bayes_control_fixed(argus$control.fixed, X, fixed.prec)
  # (needed for the standard errors of combinations of fixed effects, e.g. predictions)
  ctrl.fixed$correlation.matrix <- TRUE
  argus$control.fixed <- ctrl.fixed

  if (is.null(argus$control.compute$dic)) {
    argus$control.compute$dic <- calc.DIC
  }
  if (is.null(argus$control.compute$waic)) {
    argus$control.compute$waic <- calc.WAIC
  }
  if (is.null(argus$control.compute$config)) {
    argus$control.compute$config <- posterior.sample
  }
  if (compareVersion(as.character(packageVersion("INLA")), "21.07.10-1") == 1) {
    if (is.null(argus$control.compute$return.marginals.predictor)) {
      argus$control.compute$return.marginals.predictor <- return.fitted.marginals
    }
  }

  if (is.null(argus$control.predictor)) {
    argus$control.predictor <- list(compute = TRUE, link = 1)
  } else {
    if (is.null(argus$control.predictor$compute)) {
      argus$control.predictor$compute <- TRUE
    }
    if (is.null(argus$control.predictor$link)) {
      argus$control.predictor$link <- 1
    }
  }

  # the fixed effects are the columns of X (intercept included), given to INLA
  # as inla_X1, inla_X2, ... (and the offset as inla_offset): INLA names the
  # columns of terms such as poly(x, 2) "1", "2", so that their priors (by
  # name) were not used (INLA's default, sd 31.6, shrank them), and it could
  # not evaluate non-syntactic names (`my x`) or pkg::fun() terms
  X.names <- paste0("inla_X", seq_len(p))
  if (sparse && !is.null(inla_A)) {
    # the fixed effects (and the offset) only on the first n rows of the
    # latent predictor, zero for the rates of the branches (the nodes of the
    # meshes); the response stays of length n
    pad <- rep(0, ncol(inla_A) - n)
    data_A <- stats::setNames(lapply(seq_len(p), function(j) c(X[, j], pad)), X.names)
    data_A$.pglmm_response <- Y
    if (!is.null(offset.values)) data_A$inla_offset <- c(as.numeric(offset.values), pad)
    argus$control.predictor$A <- inla_A
  } else {
    data_A <- stats::setNames(lapply(seq_len(p), function(j) X[, j]), X.names)
    data_A$.pglmm_response <- Y
    if (!is.null(offset.values)) data_A$inla_offset <- as.numeric(offset.values)
  }
  argus$formula <- as.formula(env = env, paste(".pglmm_response ~ -1 +", paste(X.names, collapse = " + "),
                                    if (!is.null(offset.values)) "+ offset(inla_offset)",
                                    "+", f_form))
  argus$data <- data_A

  if (family == "gaussian") {
    if (is.null(argus$control.family)) {
      argus$control.family <- list(hyper = list(prec = list(initial = resid.init)))
    } else {
      if (is.null(argus$control.family$hyper)) {
        argus$control.family$hyper <- list(prec = list(initial = resid.init))
      }
    }
  } else {
    argus$Ntrials <- Ntrials
  }
  if (!is.null(link)) {
    if (is.null(argus$control.family)) argus$control.family <- list()
    if (is.null(argus$control.family$control.link)) argus$control.family$control.link <- list(model = link)
  }
  if (!is.null(prior.weights)) {
    if (family == "gaussian") argus$scale <- prior.weights
    if (family %in% c("poisson", "nbinomial", "gamma", "beta", "ordbeta", "tweedie", "zeroinflatedpoisson1",
                      "zeroinflatednbinomial1")) {
      argus$weights <- prior.weights
    }
  }

  argus
}

# The summaries of the hyperparameters: the variances of the random terms,
# the residual variance, the dispersion parameter and the zero inflation, with
# their credible intervals and the name of each hyperparameter (hyper.terms)
pglmm_bayes_hyperpar <- function(out, family, base_family, marginal.summ, prior, random.effects,
                                 sparse_terms = NULL, y.scale = 1, n.zi = NULL, n.cut = 0) {
  # spatial and temporal terms (see pglmm_bayes_field_term()): their ranges
  # ("Range for ...") and AR1 correlations ("Rho for ...", and "GroupRho for ..." for nested
  # terms of a phylogeny or a mesh), in the order of the terms (the range
  # before rho for space-time terms), are summarized
  # apart (spatial), and their standard deviations ("Stdev for ...", spatial
  # terms) and precisions (temporal terms) are those of the other terms
  # (their variances)
  # (and the correlations of intercepts and slopes, "Cor for ...", by pair)
  field.terms <- pglmm_bayes_par_terms(sparse_terms)
  spatial <- NULL
  is.range <- rep(FALSE, nrow(out$summary.hyperpar))
  if (length(field.terms)) {
    hyper.names <- rownames(out$summary.hyperpar)
    is.range <- startsWith(hyper.names, "Range for ") | startsWith(hyper.names, "Rho for ") |
      startsWith(hyper.names, "GroupRho for ") | startsWith(hyper.names, "Cor for ")
    estimated <- lapply(field.terms, function(z) z$what[vapply(z$what, function(w) is.null(z$fixed.value[[w]]), TRUE)])
    spatial <- pglmm_bayes_field_par(out, which(is.range), rep(names(estimated), lengths(estimated)),
                                     as.character(unlist(estimated)), marginal.summ, sparse_terms)
    out <- list(tweedie = out$tweedie, summary.hyperpar = out$summary.hyperpar[!is.range, , drop = FALSE],
                marginals.hyperpar = if (!is.null(out$marginals.hyperpar)) out$marginals.hyperpar[!is.range],
                internal.marginals.hyperpar = if (!is.null(out$internal.marginals.hyperpar)) {
                  out$internal.marginals.hyperpar[!is.range]
                })
  }
  is.sd <- startsWith(rownames(out$summary.hyperpar), "Stdev for ")
  # the variances are summaries of the posteriors of 1 / precision: their
  # quantiles are those of the precisions inverted, but not their means and
  # modes (1 / E[precision] is not E[1 / precision])
  variances <- pglmm_bayes_inv_summary(out, marginal.summ)
  # (columns: the 2.5% and 97.5% quantiles of the variances, i.e. 1 / the
  # 97.5% and 2.5% quantiles of the precisions, or the squares of those of
  # the standard deviations; hyper.ci: the hyperparameters, whose rows are
  # dropped with those of variances.ci, for theta and zi)
  hyper.ci <- out$summary.hyperpar[, c("0.025quant", "0.975quant")]
  variances.ci <- data.frame(ifelse(is.sd, hyper.ci[, 1]^2, 1 / hyper.ci[, 2]),
                             ifelse(is.sd, hyper.ci[, 2]^2, 1 / hyper.ci[, 1]), row.names = rownames(hyper.ci))
  names(variances.ci) <- c("0.025quant", "0.975quant")
  if (prior == "inla.default") pglmm_bayes_prior_check(out, variances, family, base_family, random.effects, y.scale)

  if (family == "gaussian") {
    resid_var <- variances[1]
    names(resid_var) <- "residual"
    variances <- variances[-1]
    resid_var.ci <- variances.ci[1, ]
    rownames(resid_var.ci) <- "residual"
    variances.ci <- variances.ci[-1, ]
    hyper.ci <- hyper.ci[-1, ]
  } else {
    resid_var <- NULL
    resid_var.ci <- NULL
  }

  # the dispersion parameter, the first hyperparameter (not a precision of a
  # random term), with the name used with bayes = FALSE: theta, the size of
  # negative binomial models; shape of Gamma models and phi of beta models,
  # the precision parameters of INLA; phi of beta-binomial models, from the
  # overdispersion rho of INLA, phi = (1 - rho) / rho
  disp.name <- switch(base_family, nbinomial = "theta", Gamma = "shape", beta = "phi", ordbeta = "phi",
                      betabinomial = "phi", NULL)
  disp <- disp.ci <- power <- NULL
  if (family == "tweedie") {
    # (not hyperparameters of INLA, see pglmm_bayes_tweedie_setup())
    tweedie <- pglmm_bayes_tweedie_results(out, marginal.summ)
    power <- tweedie[c("power", "power.ci")]
    disp.name <- "phi"
    disp <- tweedie$phi
    disp.ci <- tweedie$phi.ci
  } else if (!is.null(disp.name)) {
    if (base_family == "betabinomial") {
      to.phi <- function(r) (1 - r) / r
      disp <- pglmm_bayes_hyper_summary(out, 1, to.phi, marginal.summ)
      disp.ci <- data.frame(to.phi(hyper.ci[1, 2]), to.phi(hyper.ci[1, 1]), row.names = disp.name)
      names(disp.ci) <- names(hyper.ci)
    } else {
      disp <- unname(out$summary.hyperpar[1, marginal.summ])
      disp.ci <- hyper.ci[1, ]
      rownames(disp.ci) <- disp.name
    }
    variances <- variances[-1]
    variances.ci <- variances.ci[-1, ]
    hyper.ci <- hyper.ci[-1, ]
  }

  if (n.cut) {
    # (the cutpoints of ordered beta models: see pglmm_bayes_cut_results())
    variances <- variances[-seq_len(n.cut)]
    variances.ci <- variances.ci[-seq_len(n.cut), ]
    hyper.ci <- hyper.ci[-seq_len(n.cut), ]
  }

  if (!is.null(n.zi)) {
    # (the coefficients of a ziformula: see pglmm_bayes_zi_results())
    variances <- variances[-seq_len(n.zi)]
    variances.ci <- variances.ci[-seq_len(n.zi), ]
    zeroinflated_param <- zeroinflated_param.ci <- NULL
  } else if (grepl("zeroinflated", family)) {
    zeroinflated_param <- out$summary.hyperpar[if (base_family == "nbinomial") 2 else 1, marginal.summ]
    variances <- variances[-1]
    zeroinflated_param.ci <- hyper.ci[1, ]
    # (named as with bayes = FALSE; it was the name of INLA, e.g. "zero-probability
    # parameter for zero-inflated poisson_1")
    rownames(zeroinflated_param.ci) <- "zi"
    variances.ci <- variances.ci[-1, ]
    hyper.ci <- hyper.ci[-1, ]
  } else {
    zeroinflated_param <- NULL
    zeroinflated_param.ci <- NULL
  }

  # the name of each hyperparameter of INLA, in their order (for confint())
  hyper.terms <- c(if (family == "gaussian") "residual", if (family != "tweedie") disp.name,
                   if (n.cut) utils::tail(c("cut.loc", "cut.width"), n.cut),
                   if (grepl("zeroinflated", family)) rep("zi", if (is.null(n.zi)) 1 else n.zi),
                   re_term_names(list(random.effects = random.effects)))
  if (length(hyper.terms) != nrow(out$summary.hyperpar)) {
    hyper.terms <- NULL
  } else if (any(is.range)) {
    # (for all the hyperparameters of INLA, the ranges included)
    all.terms <- character(length(is.range))
    all.terms[!is.range] <- hyper.terms
    all.terms[is.range] <- rownames(spatial$ci)
    hyper.terms <- all.terms
  }

  # the variances and their credible intervals, named by term
  # (unnamed random.effects lists: "non-nested 1", "nested 1", ..., as VarCorr())
  if (length(variances) == length(random.effects)) {
    names(variances) <- re_term_names(list(random.effects = random.effects))
  }
  if (nrow(variances.ci) == length(random.effects)) {
    row.names(variances.ci) <- re_term_names(list(random.effects = random.effects))
  }

  list(variances = variances, variances.ci = variances.ci, resid_var = resid_var,
       resid_var.ci = resid_var.ci, disp.name = disp.name, disp = disp, disp.ci = disp.ci, power = power,
       zi = zeroinflated_param, zi.ci = zeroinflated_param.ci, hyper.terms = hyper.terms, spatial = spatial)
}


# The precisions of the normal priors of the fixed effects given to INLA (a
# named vector, by column of X): 0 (a flat prior, as INLA's default for the
# intercept) for the constant columns (the intercept), and for the others
# 1 / sd_j^2, with sd_j = 100 s / sd(X_j), s the standard deviation of the
# response (minus the offset) of gaussian models (its root mean square for models
# without an intercept: with it, the priors depended on the origin of the
# response, e.g. degrees C or K) and 1 for the other families (the scale of the
# link function): flat compared with any plausible effect, whatever the units
# of the covariates (INLA's default precision of 0.001, a sd of 31.6, shrank
# the effects of covariates with small units, e.g. 500000 to 0.4), but
# proper, so that the marginal likelihoods of models with different fixed
# effects can be compared. Without priors given by the user, they are those of the columns made
# orthogonal, see pglmm_bayes_x_basis()
pglmm_bayes_fixed_prec <- function(X, Y, family, offset.values = 0) {
  sd.x <- apply(X, 2, stats::sd, na.rm = TRUE)
  stats::setNames(ifelse(sd.x > 0, sd.x^2 * pglmm_bayes_unit_prec(X, Y, family, offset.values), 0), colnames(X))
}

# That of a column with a standard deviation of one, 1 / (100 s)^2
pglmm_bayes_unit_prec <- function(X, Y, family, offset.values = 0) {
  s <- 1
  if (family == "gaussian") {
    y <- as.numeric(Y) - offset.values
    constant <- !anyNA(X) && !is.null(pglmm_x_ones(X))
    s <- sqrt(mean((y - if (constant) mean(y, na.rm = TRUE) else 0)^2, na.rm = TRUE))
  }
  if (!is.finite(s) || s <= 0) s <- 1
  1 / (100 * s)^2
}

# control.fixed of INLA from that of bayes_options (given), for the columns of X, which are the
# variables inla_X1, inla_X2, ... of the model given to INLA, without an intercept of its own: as
# in INLA, mean and prec are one value for all the fixed effects but the intercept, or a
# list with the names of the columns of X (and default), and mean.intercept and
# prec.intercept those of the intercept. fixed.prec: the default precisions
# (pglmm_bayes_fixed_prec())
pglmm_bayes_control_fixed <- function(given, X, fixed.prec) {
  out <- if (is.null(given)) list() else as.list(given)
  p <- ncol(X)
  inla.names <- paste0("inla_X", seq_len(p))
  X.names <- if (is.null(colnames(X))) inla.names else colnames(X)
  is.intercept <- X.names == "(Intercept)"
  for (k in c("mean", "prec")) {
    k.intercept <- paste0(k, ".intercept")
    value <- if (k == "mean") rep(0, p) else unname(fixed.prec)
    # (exact names: $prec would match prec.intercept)
    v <- out[[k, exact = TRUE]]
    if (is.list(v) || length(names(v))) {
      v <- as.list(v)
      # (the default applies to the effects that are not named)
      if (!is.null(v$default)) value[!is.intercept] <- v$default
      v$default <- NULL
      at <- match(names(v), X.names)
      at[is.na(at)] <- match(names(v), inla.names)[is.na(at)]
      if (length(v) && (is.null(names(v)) || anyNA(at))) {
        phyr_abort("bayes_options$control.fixed$", k, " should have the names of fixed effects (",
                   paste(X.names, collapse = ", "), ") or default", if (!is.null(names(v))) {
                     paste0(", not ", paste(names(v)[is.na(at)], collapse = ", "))
                   }, ".")
      }
      value[at] <- as.numeric(unlist(v))
    } else if (!is.null(v)) {
      if (!is.numeric(v) || length(v) != 1) {
        phyr_abort("bayes_options$control.fixed$", k, " should be one number, or a list with the names of fixed effects.")
      }
      value[!is.intercept] <- v
    }
    v.intercept <- out[[k.intercept, exact = TRUE]]
    if (!is.null(v.intercept)) value[is.intercept] <- v.intercept
    out[[k]] <- if (k == "mean" && all(value == 0)) 0 else stats::setNames(as.list(value), inla.names)
    # (no intercept of INLA: not used)
    out[[k.intercept]] <- 0
  }
  out
}

# The root mean square of the covariate of a random term (its weights, or the
# value of each row of its design matrix Z): 1 for intercepts, and if it is
# not positive
pglmm_rms <- function(w) {
  if (inherits(w, "Matrix") || is.matrix(w)) w <- Matrix::rowSums(w)
  r <- if (length(w)) sqrt(mean(as.numeric(w)^2, na.rm = TRUE)) else 1
  if (is.finite(r) && r > 0) r else 1
}

# k draws of the fixed effects of a model fitted with bayes = TRUE (a p x k
# matrix), from their posterior marginals, with their posterior correlations
# (B.cov) through a Gaussian copula: z ~ N(0, R), beta_j = the quantile
# pnorm(z_j) of the marginal of beta_j. Drawn independently, the variance of
# X beta was wrong when the fixed effects are correlated (e.g. twice too large
# for an uncentred covariate); without B.cov (fits of phyr 1.9.7 or earlier),
# independently.
pglmm_bayes_draw_fixed <- function(object, k) {
  # (the coefficients given to INLA, which are less correlated, see pglmm_bayes_unscale_x())
  x.scaling <- object$inla.model$x.scaling
  if (!is.null(x.scaling$cor) && length(x.scaling$marginals)) {
    g <- pglmm_bayes_draw_copula(x.scaling$marginals, x.scaling$cor, k)
    return(pglmm_bayes_fixed_from_scaled(g, x.scaling))
  }
  marg <- object$inla.model$marginals.fixed
  p <- length(marg)
  if (is.null(object$B.cov) || p < 2) {
    return(do.call(rbind, lapply(marg, INLA::inla.rmarginal, n = k)))
  }
  pglmm_bayes_draw_copula(marg, stats::cov2cor(as.matrix(object$B.cov)), k)
}

# k draws (columns) from the marginals marg, with the correlation matrix R of the copula
pglmm_bayes_draw_copula <- function(marg, R, k) {
  p <- length(marg)
  z <- MASS::mvrnorm(k, rep(0, p), R)
  if (k == 1) z <- matrix(z, 1)
  u <- stats::pnorm(z)
  do.call(rbind, lapply(seq_len(p), function(j) INLA::inla.qmarginal(u[, j], marg[[j]])))
}

# The mode of samples (the maximum of their kernel density estimate), as the
# mode of a posterior marginal
pglmm_sample_mode <- function(x) {
  dens <- stats::density(x)
  dens$x[which.max(dens$y)]
}

# Whether the linear predictor of the observations of a model fitted with
# bayes = TRUE is APredictor of INLA (its first n rows): with the matrix A of
# control.predictor, for sparse_method = "flow", spatial terms and ordinal models
pglmm_bayes_has_A <- function(object) {
  isTRUE(object$inla.model$has.A)
}

# A seed for INLA::inla.posterior.sample(), drawn from the random number
# generator of R, so that set.seed() (and simulate(seed = )) makes its samples
# reproducible: with its default seed (0), they differ at each call
pglmm_inla_seed <- function() sample.int(.Machine$integer.max, 1L)

# x, checked to be one of choices (exactly); name: the name of the argument
pglmm_check_choice <- function(x, choices, name) {
  if (!is.character(x) || length(x) != 1 || is.na(x) || !x %in% choices) {
    phyr_abort(name, " should be one of ", paste0("\"", choices, "\"", collapse = ", "), ".")
  }
  x
}

# The largest number of values of the f() terms whose means INLA corrects by
# variational Bayes (control.vb(f.enable.limit)[1]: 30), as given in
# bayes_options or INLA's default
pglmm_inla_vb_limit <- function(bayes_options) {
  lim <- bayes_options$control.inla$control.vb$f.enable.limit
  if (is.null(lim)) lim <- tryCatch(INLA::control.vb()$f.enable.limit, error = function(e) 30)
  lim[1]
}

# Initial values of the variances of the random terms (named terms, in this
# order; and the residual variance of gaussian models) and of the fixed
# effects for bayes = TRUE with ML.init = TRUE (the families of bayes = FALSE):
# the fit by (restricted) maximum likelihood with the sparse code.
# NULL, with a warning, if this fit fails.
pglmm_bayes_ml_init <- function(formula, data, family, cov_ranef, random.effects, REML,
                                add.obs.re, maxit, standardize_cov, phylo_only, terms,
                                repulsion = FALSE, B.init = NULL, ziformula = NULL,
                                quiet = FALSE) {
  # (the families of bayes = FALSE)
  if (family %nin% c("gaussian", pglmm_laplace_families)) {
    phyr_warn("ML.init is not available for family = \"", family, "\" (it has no maximum likelihood ",
              "fit); give initial values with s2.init if the default ones are problematic.")
    return(NULL)
  }
  # (the warnings of this fit, e.g. at a variance of zero, are not those of
  # the model fitted: it only gives starting values)
  degenerate <- FALSE
  ml <- try(withCallingHandlers(suppressMessages(pglmm_fit(
    formula = formula, data = data, family = family, cov_ranef = cov_ranef,
    random.effects = random.effects, REML = REML, add.obs.re = add.obs.re, maxit = maxit,
    bayes = FALSE, sparse = TRUE, method = "Laplace", standardize_cov = standardize_cov,
    phylo_only = phylo_only, repulsion = repulsion, B.init = B.init, ziformula = ziformula
  )), warning = function(w) {
    if (grepl("degenerate solution|approximation breaks down|huge or not available|smaller than possible|limit of its range", conditionMessage(w))) degenerate <<- TRUE
    tryInvokeRestart("muffleWarning")
  }), silent = TRUE)
  # (such a fit is a bad start: the posterior of the zero inflation of models with
  # repulsion was then wrong)
  if (degenerate) {
    if (family == "tweedie" && !inherits(ml, "try-error")) return(list(disp = pglmm_tweedie_disp_cov(ml)))
    if (!quiet) phyr_inform("The maximum likelihood fit of ML.init = TRUE is not reliable for these data: INLA starts from its default ",
                "values.")
    return(NULL)
  }
  if (inherits(ml, "try-error")) {
    if (family == "tweedie") {
      phyr_abort("Tweedie models with bayes = TRUE need the fit by maximum likelihood, for the dispersion phi and the power, and it ",
                 "failed: ", conditionMessage(attr(ml, "condition")))
    }
    if (!quiet) warning("Initial model fitting with maximum likelihood approach failed.", immediate. = TRUE,
            call. = FALSE)
    return(NULL)
  }
  v <- VarCorr(ml)
  s2 <- v[terms, "Variance"]
  if (family == "gaussian") s2 <- c(s2, v["residual", "Variance"])
  # INLA starts from the log precisions: no zero variances
  s2[is.na(s2)] <- 0.25
  if (!length(s2)) s2 <- NULL
  # (ordered beta models: not from small ones either: the posterior is flat there, and with
  # few data, INLA could then give standard deviations far too large)
  if (family == "ordbeta") s2 <- pmax(s2, 0.1)
  # (see pglmm_bayes_init())
  # (spatial terms: the ranges, by term)
  list(s2 = s2, B = ml$B[, 1, drop = TRUE], field = ml$spatial, zi.coef = ml$zi.coef,
       disp = switch(family, ordbeta = c(ml$phi, ml$cutzero, ml$cutone), tweedie = pglmm_tweedie_disp_cov(ml)))
}
