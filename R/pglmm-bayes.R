# bayes = TRUE: models fitted with INLA ----

# Log determinant of the Cmatrix of a 'generic0' term, which INLA leaves out of
# the marginal likelihood. With bayes_options$diagonal, the matrix used is
# Cmatrix + diagonal * I; with replicate, it is used once per replicate.
inla_logdet_cmatrix <- function(C, diagonal = NULL, n.rep = 1) {
  if (!is.null(diagonal)) C <- C + Matrix::Diagonal(nrow(C), diagonal)
  C <- Matrix::forceSymmetric(Matrix::Matrix(C))
  n.rep * as.numeric(Matrix::determinant(C, logarithm = TRUE)$modulus)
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
                                 sparse_terms = NULL, field.init = NULL) {
  mframe <- model.frame(formula = formula, data = data, na.action = NULL)
  X <- model.matrix(attr(mframe, "terms"), data = mframe)
  Y <- model.response(mframe)
  p <- ncol(X)
  n <- nrow(X)
  # sparse_terms: random terms of pglmm_bayes_sparse_terms() (sparse = TRUE),
  # used instead of random.effects
  sparse <- !is.null(sparse_terms)
  q <- if (sparse) length(sparse_terms) else length(random.effects)

  base_family <- gsub("zeroinflated.", "", family, fixed = TRUE)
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
  init <- pglmm_bayes_init(formula, data, family, base_family, link, prior.weights, s2.init, B.init,
                           p, q, sparse, sparse_terms, random.effects, y.scale)
  B.init <- init$B.init
  s2.init <- init$s2.init
  resid.init <- init$resid.init
  q <- init$q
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
  is.field <- is.spde | is.ar1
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
      sigma <- sigma.prior$prec$param
      if (prior %in% c("pc.prior.auto", "inla.default")) sigma[1] <- sigma[1] / term.rms[i]
      pglmm_bayes_spde(sparse_terms[[i]], sigma, sd.init = exp(-s2.init[i] / 2), range.init = init.of("range", i))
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
  argus <- pglmm_bayes_inla_args(environment(), family, base_family, X, if (y.scale == 1) Y else Y / y.scale,
                                 mframe, n, p, f_form, sparse, inla_A, resid.init, Ntrials, link, prior.weights, verbose,
                                 bayes_options, calc.DIC, calc.WAIC, posterior.sample,
                                 return.fitted.marginals, y.scale)
  out <- do.call(INLA::inla, argus)
  if (y.scale != 1) {
    out <- pglmm_bayes_unscale(out, y.scale, n = sum(!is.na(Y)),
                               n.flat = sum(pglmm_bayes_fixed_prec(X, Y, base_family) == 0))
    s2.init <- s2.init - 2 * log(y.scale) # (log precisions)
  }
  # the hyperparameters of the likelihood (residual precision, dispersion,
  # zero inflation) are the first rows of summary.hyperpar, read by position
  # below: one fixed in bayes_options$control.family is not in it, and the
  # others were taken for it (e.g. zi = 156, a precision of a random term)
  n.lik <- (family == "gaussian") + (base_family %in% c("nbinomial", "Gamma", "beta", "betabinomial")) +
    grepl("zeroinflated", family)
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

  if (calc.DIC) {
    DIC <- out$dic$dic
  } else {
    DIC <- NULL
  }

  if (calc.WAIC) {
    WAIC <- out$waic$waic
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
                                     if (sparse) sparse_terms, y.scale)
  variances <- hyper.summ$variances
  variances.ci <- hyper.summ$variances.ci
  resid_var <- hyper.summ$resid_var
  resid_var.ci <- hyper.summ$resid_var.ci
  disp.name <- hyper.summ$disp.name
  disp <- hyper.summ$disp
  disp.ci <- hyper.summ$disp.ci
  zeroinlated_param <- hyper.summ$zi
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
  fit.disp <- list(family = family.given, zi = zeroinlated_param)
  if (!is.null(disp.name)) fit.disp[[disp.name]] <- disp
  mean.y <- pglmm_response_mean(fit.disp, mu[, 1])
  H <- (if (!is.null(Ntrials)) Y / Ntrials else Y) - mean.y

  if (sparse) {
    scale_factors <- vapply(sparse_terms, function(z) z$mean.diag, 1)
    # INLA leaves out log|Cmatrix| / 2 of 'generic0' models from the marginal
    # likelihood (see pglmm_bayes_sparse_terms())
    logLik <- out$mlik[1, 1] + sum(vapply(sparse_terms, function(z) {
      if (!is.null(diagonal) && !is.null(z$groups)) return(inla_logdet_cmatrix(z$C, diagonal, max(z$groups)) / 2)
      if (is.null(diagonal) || z$type %in% c("spde", "ar1")) z$logdetC / 2 else inla_logdet_cmatrix(z$C, diagonal) / 2
    }, 1))
  } else {
    scale_factors <- compute_scale_factors(random.effects)
    logLik <- out$mlik[1, 1] + sum(vapply(seq_along(inla_Cmat), function(i) {
      n.rep <- if (is.null(inla_reps[[i]])) 1 else length(unique(inla_reps[[i]]))
      inla_logdet_cmatrix(inla_Cmat[[i]], diagonal, n.rep) / 2
    }, 1))
  }

  results <- list(
    formula = formula, data = data, family = family.given, random.effects = random.effects,
    B = B, B.se = B.se,
    B.ci = out$summary.fixed[, c("0.025quant", "0.975quant")],
    B.cov = B.cov, B.zscore = NULL,
    B.pvalue = NULL, ss = sd.terms, s2n = variances[nested], s2r = variances[!nested],
    s2resid = resid_var, scale_factors = scale_factors,
    zi = zeroinlated_param, s2n.ci = variances.ci[nested, ],
    s2r.ci = variances.ci[!nested, ], s2resid.ci = resid_var.ci,
    zi.ci = zeroinflated_param.ci,
    hyper.terms = hyper.terms,
    logLik = logLik, AIC = NULL, BIC = NULL, DIC = DIC, WAIC = WAIC,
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
  if (any(is.field)) results$spatial <- hyper.summ$spatial
  if (sparse) {
    results$bayes_sparse <- list(
      method = if (any(vapply(sparse_terms, function(z) z$type == "flow", TRUE))) "flow" else "precision",
      # (the observations are the first n rows of APredictor, see
      # pglmm_bayes_has_A())
      has.A = !is.null(inla_A),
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
  if (base_family == "binomial" && is.factor(Y)) Y <- as.numeric(Y != levels(Y)[1])
  if (is.logical(Y)) Y <- as.numeric(Y)
  if (is.matrix(Y) && ncol(Y) == 2) { # successes, failures
    Ntrials <- rowSums(Y) # total trials
    Y <- Y[, 1] # successes
  } else {
    Ntrials <- NULL
  }
  Y <- as.vector(Y)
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
  # binomial, Gamma and beta models (and their zero-inflated forms), the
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
  fixed <- bayes_options$control.fixed
  in.units <- c("control.family", "control.mode", "control.lincomb", "lincomb")
  given <- c(intersect(in.units, names(bayes_options)),
             if (any(grepl("^(prec|mean)", names(fixed)))) "control.fixed")
  if (s != 1 && length(given)) {
    phyr_inform("The response is given to INLA in its units, as bayes_options has ", paste(given, collapse = " and "),
                ". INLA can be inaccurate when the residual standard deviation is far from 1 (here about ",
                signif(s, 1), "): consider dividing the response by ", signif(s, 1), ".")
    return(1)
  }
  s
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
  if (family == "Gamma") family <- "gamma"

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
                             p, q, sparse, sparse_terms, random.effects, y.scale = 1) {
  if (family == "gaussian") q <- q + 1
  # s2.init: one value, or one per random term (and the residual variance)
  if (!is.null(s2.init)) {
    if (length(s2.init) == 1) {
      s2.init <- rep(s2.init, q)
    } else if (length(s2.init) != q) {
      term.names <- if (sparse) names(sparse_terms) else re_term_names(list(random.effects = random.effects))
      if (family == "gaussian") term.names <- c(term.names, "residual")
      phyr_abort("s2.init should have one value, or one per random term (", q, ": ",
                 paste(term.names, collapse = ", "), "); it has ", length(s2.init), ".")
    }
  }

  if (family == "gaussian") {
    if (!is.null(B.init) & length(B.init) != p) {
      phyr_warn("B.init not correct length, so computed B.init using glm()")
    }
    if ((is.null(B.init) | (!is.null(B.init) & length(B.init) != p)) & !is.null(s2.init)) {
      B.init <- pglmm_bayes_init_fit(lm, formula, data, prior.weights)$coefficients
    }
    if (!is.null(B.init) & is.null(s2.init)) {
      s2.init <- rep(var(pglmm_bayes_init_fit(lm, formula, data, prior.weights)$residuals) / q, q)
    }
    if ((is.null(B.init) | (!is.null(B.init) & length(B.init) != p)) & is.null(s2.init)) {
      B.init <- pglmm_bayes_init_fit(lm, formula, data, prior.weights)$coefficients
      s2.init <- rep(var(pglmm_bayes_init_fit(lm, formula, data, prior.weights)$residuals) / q, q)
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
      beta = stats::quasibinomial(),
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
      s2.init <- rep(var(glm_bayes$residuals) / q, q)
    }
  }
  # (as precisions; variances of 0, e.g. from ML.init, would give infinite ones)
  # (of the response given to INLA, divided by y.scale)
  s2.init <- log(1 / pmax(s2.init / y.scale^2, 1e-4))

  if (family == "gaussian") {
    resid.init <- s2.init[q]
    s2.init <- s2.init[-q]
  }

  list(B.init = B.init, s2.init = s2.init, resid.init = if (family == "gaussian") resid.init, q = q)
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
      start <- n + cumsum(c(0, n.A.cols))[seq_along(n.A.cols)]
      for (i in seq_along(sparse_terms)) {
        if (is.A[i]) {
          k <- which(which(is.A) == i)
          rows <- start[k] + seq_len(n.A.cols[k])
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
      # all levels of the term (for phylogenies: all nodes but the root, or all
      # branches for the flow)
      paste0("f(inla_effects[['", names(sparse_terms)[i], "']]",
             if (!is.null(sparse_terms[[i]]$w)) paste0(", phyr_inla$weights[[", i, "]]"),
             ", model = 'generic0', constr = FALSE, Cmatrix = phyr_inla$Cmat[[", i,
             "]], values = phyr_inla$values[[", i, "]], initial = phyr_inla$s2[", i,
             "], vb.correct = phyr_inla$vb[[", i, "]], diagonal = phyr_inla$diagonal)")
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
        inla_effects[[i]] <- 1:nrow(data)
        inla_Cmat[[i]] <- solve(random.effects[[i]][[1]])
      } else if (length(random.effects[[i]]) == 2) {
        # nested term: x|sp@site, x|sp__@site, x|sp@site__, x|sp__@site__
        inla_effects[[i]] <- 1:nrow(data)
        inla_weights[[i]] <- random.effects[[i]][[1]]
        inla_Cmat[[i]] <- solve(random.effects[[i]][[2]])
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
  fixed.prec <- pglmm_bayes_fixed_prec(X, Y, base_family)
  names(fixed.prec) <- paste0("inla_X", seq_len(p))
  # (exact names: $prec would match prec.intercept)
  ctrl.fixed <- argus$control.fixed
  if (is.null(ctrl.fixed)) ctrl.fixed <- list()
  if (is.null(ctrl.fixed[["prec.intercept", exact = TRUE]])) ctrl.fixed$prec.intercept <- 0
  if (is.null(ctrl.fixed[["prec", exact = TRUE]])) ctrl.fixed[["prec"]] <- as.list(fixed.prec)
  if (is.null(ctrl.fixed[["correlation.matrix", exact = TRUE]])) ctrl.fixed$correlation.matrix <- TRUE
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
  offset <- model.offset(mframe)
  if (!is.null(offset) && y.scale != 1) offset <- offset / y.scale
  if (sparse && !is.null(inla_A)) {
    # the fixed effects (and the offset) only on the first n rows of the
    # latent predictor, zero for the rates of the branches (the nodes of the
    # meshes); the response stays of length n
    pad <- rep(0, ncol(inla_A) - n)
    data_A <- stats::setNames(lapply(seq_len(p), function(j) c(X[, j], pad)), X.names)
    data_A$.pglmm_response <- Y
    if (!is.null(offset)) data_A$inla_offset <- c(as.numeric(offset), pad)
    argus$control.predictor$A <- inla_A
  } else {
    data_A <- stats::setNames(lapply(seq_len(p), function(j) X[, j]), X.names)
    data_A$.pglmm_response <- Y
    if (!is.null(offset)) data_A$inla_offset <- as.numeric(offset)
  }
  argus$formula <- as.formula(env = env, paste(".pglmm_response ~ -1 +", paste(X.names, collapse = " + "),
                                    if (!is.null(offset)) "+ offset(inla_offset)",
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
    if (family %in% c("poisson", "nbinomial", "gamma", "beta", "zeroinflatedpoisson1",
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
                                 sparse_terms = NULL, y.scale = 1) {
  # spatial and temporal terms (see pglmm_bayes_field_term()): their ranges
  # ("Range for ...") and AR1 correlations ("Rho for ...", and "GroupRho for ..." for nested
  # terms of a phylogeny or a mesh), in the order of the terms (the range
  # before rho for space-time terms), are summarized
  # apart (spatial), and their standard deviations ("Stdev for ...", spatial
  # terms) and precisions (temporal terms) are those of the other terms
  # (their variances)
  field.terms <- Filter(function(z) z$type %in% c("spde", "ar1"), sparse_terms)
  spatial <- NULL
  is.range <- rep(FALSE, nrow(out$summary.hyperpar))
  if (length(field.terms)) {
    hyper.names <- rownames(out$summary.hyperpar)
    is.range <- startsWith(hyper.names, "Range for ") | startsWith(hyper.names, "Rho for ") |
      startsWith(hyper.names, "GroupRho for ")
    estimated <- lapply(field.terms, function(z) z$what[vapply(z$what, function(w) is.null(z$fixed.value[[w]]), TRUE)])
    spatial <- pglmm_bayes_field_par(out, which(is.range), rep(names(estimated), lengths(estimated)),
                                     as.character(unlist(estimated)), marginal.summ, sparse_terms)
    out <- list(summary.hyperpar = out$summary.hyperpar[!is.range, , drop = FALSE],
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
  disp.name <- switch(base_family, nbinomial = "theta", Gamma = "shape", beta = "phi",
                      betabinomial = "phi", NULL)
  disp <- disp.ci <- NULL
  if (!is.null(disp.name)) {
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

  if (grepl("zeroinflated", family)) {
    zeroinlated_param <- out$summary.hyperpar[if (base_family == "nbinomial") 2 else 1, marginal.summ]
    variances <- variances[-1]
    zeroinflated_param.ci <- hyper.ci[1, ]
    # (named as with bayes = FALSE; it was the name of INLA, e.g. "zero-probability
    # parameter for zero-inflated poisson_1")
    rownames(zeroinflated_param.ci) <- "zi"
    variances.ci <- variances.ci[-1, ]
    hyper.ci <- hyper.ci[-1, ]
  } else {
    zeroinlated_param <- NULL
    zeroinflated_param.ci <- NULL
  }

  # the name of each hyperparameter of INLA, in their order (for confint())
  hyper.terms <- c(if (family == "gaussian") "residual", disp.name,
                   if (grepl("zeroinflated", family)) "zi",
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
       resid_var.ci = resid_var.ci, disp.name = disp.name, disp = disp, disp.ci = disp.ci,
       zi = zeroinlated_param, zi.ci = zeroinflated_param.ci, hyper.terms = hyper.terms, spatial = spatial)
}


# The precisions of the normal priors of the fixed effects given to INLA (a
# named vector, by column of X): 0 (a flat prior, as INLA's default for the
# intercept) for the constant columns (the intercept), and for the others
# 1 / sd_j^2, with sd_j = 100 s / sd(X_j), s the root mean square of the
# response of gaussian models and 1 for the other families (the scale of the
# link function): flat compared with any plausible effect, whatever the units
# of the covariates (INLA's default precision of 0.001, a sd of 31.6, shrank
# the effects of covariates with small units, e.g. 500000 to 0.4), but
# proper, so that the marginal likelihoods of models with different fixed
# effects can be compared
pglmm_bayes_fixed_prec <- function(X, Y, family) {
  s <- if (family == "gaussian") sqrt(mean(as.numeric(Y)^2, na.rm = TRUE)) else 1
  if (!is.finite(s) || s <= 0) s <- 1
  sd.x <- apply(X, 2, stats::sd, na.rm = TRUE)
  stats::setNames(ifelse(sd.x > 0, (sd.x / (100 * s))^2, 0), colnames(X))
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
  marg <- object$inla.model$marginals.fixed
  p <- length(marg)
  if (is.null(object$B.cov) || p < 2) {
    return(do.call(rbind, lapply(marg, INLA::inla.rmarginal, n = k)))
  }
  R <- stats::cov2cor(as.matrix(object$B.cov))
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
# control.predictor, for sparse_method = "flow" and spatial terms
pglmm_bayes_has_A <- function(object) {
  isTRUE(object$bayes_sparse$has.A) || identical(object$bayes_sparse$method, "flow")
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
                                repulsion = FALSE, B.init = NULL) {
  # (the families of bayes = FALSE)
  if (family %nin% c("gaussian", pglmm_laplace_families)) {
    phyr_warn("ML.init is not available for family = \"", family, "\" (it has no maximum likelihood ",
              "fit); give initial values with s2.init if the default ones are problematic.")
    return(NULL)
  }
  # (the warnings of this fit, e.g. at a variance of zero, are not those of
  # the model fitted: it only gives starting values)
  ml <- try(suppressWarnings(suppressMessages(pglmm_fit(
    formula = formula, data = data, family = family, cov_ranef = cov_ranef,
    random.effects = random.effects, REML = REML, add.obs.re = add.obs.re, maxit = maxit,
    bayes = FALSE, sparse = TRUE, method = "Laplace", standardize_cov = standardize_cov,
    phylo_only = phylo_only, repulsion = repulsion, B.init = B.init
  ))), silent = TRUE)
  if (inherits(ml, "try-error")) {
    warning("Initial model fitting with maximum likelihood approach failed.", immediate. = TRUE,
            call. = FALSE)
    return(NULL)
  }
  v <- VarCorr(ml)
  s2 <- v[terms, "Variance"]
  if (family == "gaussian") s2 <- c(s2, v["residual", "Variance"])
  # INLA starts from the log precisions: no zero variances
  s2[is.na(s2)] <- 0.25
  # (see pglmm_bayes_init())
  # (spatial terms: the ranges, by term)
  list(s2 = s2, B = ml$B[, 1, drop = TRUE], field = ml$spatial)
}


# Sparse representations for bayes = TRUE ----
#
# With bayes = TRUE and sparse = TRUE, the random terms of pglmm_sparse_terms()
# are given to INLA in one of two ways (sparse_method):
#
# "precision": each term is a 'generic0' model on all levels of the term, with
#   the precision matrix Q of pglmm_sparse_terms() (for a phylogeny: all nodes
#   but the root), and each observation linked to one level (its tip). This is
#   the representation of sparse = TRUE with bayes = FALSE, and gives the
#   values of the internal nodes (ancestral states) directly.
# "flow": each phylogenetic term is u = D r, with r the rates of evolution on
#   the branches (pairs of branches for nested terms with two phylogenies), D
#   the phylogenetic flow matrix of the observations (see phylo_flow()), and
#   r ~ N(0, s2 diag(1 / C)), C the branch lengths: a 'generic0' model on the
#   rates with Cmatrix diag(C), linked to the observations by the matrix A of
#   control.predictor (A = [I, D_1, D_2, ...]: the identity for the other
#   terms and the fixed effects), as in the fibre package. This gives the same
#   covariance matrix of u as "precision", and the rates on the scale of the
#   trait per unit of branch length. Terms without phylogeny are as for
#   "precision". (INLA's 'z' model, u = D r + a small noise, gives the same
#   model, but often failed to find the mode for more than a few hundred
#   species.)
#
# Nested terms with repulsion (covariance matrix V^-1 for a phylogeny) are
# 'generic0' models with both methods, with the precision matrix of
# phylo_repulsion_kirchhoff() (a field over the branches; V^-1 has no sparse
# flow representation).
#
# INLA leaves out the log determinant of Cmatrix from the marginal likelihood
# of 'generic0' models, so it is added back (logdetC).

# One element per random term (in the order of the formula, as random.effects
# of the default code), with the observation-level term 1|obs last if has.obs
pglmm_bayes_sparse_terms <- function(tm, n, sparse_method = c("precision", "flow"),
                                     has.obs = FALSE) {
  sparse_method <- match.arg(sparse_method)
  # the levels reported by ranef(): their rows in the latent field of the term
  # (rows), with their labels; for the flow, the matrix Dlev that gives their
  # values from the rates of the branches (see pglmm_ranef_bayes_sparse())
  report <- function(z, flow) {
    if (isTRUE(z$nested)) {
      out <- list(rows = z$pick, labels = z$labels)
    } else {
      rows <- if (isTRUE(z$phy)) z$level.order else seq_len(ncol(z$Z))
      labels <- data.frame(z$labels[rows], stringsAsFactors = FALSE)
      names(labels) <- z$group
      out <- list(rows = rows, labels = labels)
    }
    if (flow) out$Dlev <- z$flow$Dlev
    out
  }
  generic0 <- function(z) {
    # (repulsion: terms of pglmm_sparse_terms(kirchhoff = TRUE), whose
    # precision matrix Q is complete; the auxiliary variables of the code with
    # bayes = FALSE cannot be given to INLA)
    if (length(z$aux)) phyr_abort("Internal error: a random term with auxiliary variables cannot be given to INLA.")
    Zt <- as(z$Z, "TsparseMatrix")
    if (anyDuplicated(Zt@i)) phyr_abort("Each observation must have one level in each random term.")
    idx <- rep(1L, n)
    w <- rep(0, n)
    idx[Zt@i + 1L] <- Zt@j + 1L
    w[Zt@i + 1L] <- Zt@x
    list(name = z$name, nested = z$nested, type = "generic0", idx = idx,
         w = if (all(w == 1)) NULL else w, C = z$Q, values = seq_len(nrow(z$Q)),
         logdetC = z$logdetQ, phy = any(z$phy), labels = z$labels, mean.diag = z$mean.diag,
         # (the root mean square of the covariate of slopes, for the prior)
         cov.rms = pglmm_rms(z$Z))
  }
  # (INLA does not share the range of several terms, see pglmm_mesh(share_range
  # = ): each has its own; the terms are fitted separately anyway)
  share <- unlist(lapply(tm$terms, function(z) if (!is.null(z$field)) {
    pars <- pglmm_field_pars(z$field)
    unique(pars$share[!pars$fixed & !is.na(pars$share)])
  }))
  if (anyDuplicated(share)) {
    phyr_inform("With bayes = TRUE, each spatial or temporal term of ",
                paste(unique(share[duplicated(share)]), collapse = ", "),
                " has its own range or rho (INLA cannot share one between terms; pglmm_mesh(share_range = FALSE) or ",
                "pglmm_ar1(share_rho = FALSE) gives the same model without this message).")
  }
  out <- lapply(tm$terms[tm$formula.order], function(z) {
    if (!is.null(z$field)) return(pglmm_bayes_field_term(z)) # (a spatial or temporal term)
    if (sparse_method == "flow" && !is.null(z$flow)) {
      n.flow.cols <- length(z$flow$C)
      list(name = z$name, nested = z$nested, type = "flow", idx = seq_len(n.flow.cols),
           D = as(z$flow$D, "CsparseMatrix"), C = Matrix::Diagonal(x = z$flow$C),
           values = seq_len(n.flow.cols), logdetC = sum(log(z$flow$C)), phy = TRUE,
           labels = z$flow$labels, len.scale = z$flow$len.scale, mean.diag = z$mean.diag,
           cov.rms = pglmm_rms(z$Z), report = report(z, TRUE))
    } else {
      c(generic0(z), list(report = report(z, FALSE)))
    }
  })
  if (has.obs) {
    out[[length(out) + 1]] <- list(name = "1|obs", nested = TRUE, type = "generic0", idx = seq_len(n),
                                   w = NULL, C = Matrix::Diagonal(n), values = seq_len(n),
                                   logdetC = 0, phy = FALSE, labels = seq_len(n), mean.diag = 1,
                                   report = list(rows = seq_len(n), labels = NULL))
  }
  names(out) <- vapply(out, function(z) z$name, "")
  out
}

# Estimates of the latent variables of the phylogenetic terms of a model fitted
# with bayes = TRUE and sparse = TRUE: for "flow", the rates of the branches,
# on the scale of the trait per unit of branch length of the phylogenies in
# cov_ranef; for "precision", the values of all nodes of non-nested terms
pglmm_bayes_sparse_latent <- function(out, sparse_terms, n) {
  cols <- c("mean", "sd", "0.025quant", "0.5quant", "0.975quant", "mode")
  res <- list()
  for (i in seq_along(sparse_terms)) {
    term.k <- sparse_terms[[i]]
    if (!term.k$phy) next
    summ.random <- out$summary.random[[i]]
    if (term.k$type == "flow") {
      s <- summ.random[, intersect(cols, names(summ.random)), drop = FALSE] * term.k$len.scale
      labels.k <- if (is.data.frame(term.k$labels)) term.k$labels else data.frame(branch = term.k$labels)
      res[[term.k$name]] <- cbind(labels.k, s, row.names = NULL)
    } else if (!term.k$nested) {
      s <- summ.random[, intersect(cols, names(summ.random)), drop = FALSE]
      res[[term.k$name]] <- cbind(data.frame(node = term.k$labels), s, row.names = NULL)
    }
  }
  res
}


# Posterior summaries of the random effects of the levels of a model fitted
# with bayes = TRUE and sparse = TRUE, in the format of pglmm_ranef_bayes():
# the rows of the latent field of each term that are levels in the data (for
# phylogenies, the tips, not the internal nodes; for nested terms, the
# combinations in the data). With sparse_method = "flow", the latent field is
# the rates of the branches, and the value of a level is a sum of rates
# (Dlev r): its posterior mean is Dlev times the posterior means of the rates,
# and its other summaries come from nsamp samples of the joint posterior (of
# all flow terms at once). estimates.only = TRUE (predictions): only the
# estimates, without samples when they are posterior means (sd, lower and
# upper are then NA).
pglmm_ranef_bayes_sparse <- function(object, nsamp = 1000, estimates.only = FALSE) {
  sparse.report <- object$bayes_sparse$report
  summ.random <- object$inla.model$summary.random
  marg.summ <- object$marginal.summ
  if (is.null(marg.summ)) marg.summ <- "mean"
  if (marg.summ == "median") marg.summ <- "0.5quant"
  obs <- rownames(object$X)
  if (is.null(obs)) obs <- seq_len(nrow(object$X))
  flow <- which(vapply(sparse.report, function(r) !is.null(r$Dlev), TRUE))
  sample.flow <- length(flow) && !(estimates.only && marg.summ == "mean")
  if (sample.flow) {
    if (is.null(object$inla.model$misc$configs)) {
      phyr_abort("ranef() of terms fitted with sparse_method = \"flow\" and of spatial terms needs ",
                 "posterior samples: refit the model with posterior.sample = TRUE.")
    }
    sel <- stats::setNames(as.list(rep(0, length(flow))), names(summ.random)[flow])
    draws <- INLA::inla.posterior.sample(nsamp, object$inla.model, selection = sel,
                                         num.threads = "1:1", seed = pglmm_inla_seed())
    latent <- do.call(cbind, lapply(draws, function(x) x$latent))
  }
  out <- lapply(seq_along(sparse.report), function(i) {
    r <- sparse.report[[i]]
    d <- if (is.null(r$labels)) data.frame(obs = obs, stringsAsFactors = FALSE) else r$labels
    if (is.null(r$Dlev)) {
      s <- summ.random[[i]][r$rows, , drop = FALSE]
      d$estimate <- s[[marg.summ]]
      d$sd <- s[["sd"]]
      d$lower <- s[["0.025quant"]]
      d$upper <- s[["0.975quant"]]
    } else if (!sample.flow) {
      d$estimate <- as.vector(r$Dlev %*% summ.random[[i]][["mean"]])
      d$sd <- d$lower <- d$upper <- NA_real_
    } else {
      # the rows of the term in the samples (named "<term>:<index>")
      R <- latent[startsWith(rownames(latent), paste0(names(summ.random)[i], ":")), , drop = FALSE]
      U <- as.matrix(r$Dlev %*% R)
      d$estimate <- switch(marg.summ,
        mean = as.vector(r$Dlev %*% summ.random[[i]][["mean"]]),
        "0.5quant" = apply(U, 1, stats::median),
        mode = apply(U, 1, pglmm_sample_mode)
      )
      d$sd <- apply(U, 1, stats::sd)
      d$lower <- apply(U, 1, stats::quantile, 0.025)
      d$upper <- apply(U, 1, stats::quantile, 0.975)
    }
    rownames(d) <- NULL
    d
  })
  names(out) <- names(sparse.report)
  out
}

# Posterior summaries of the latent random effects of a model fitted by INLA.
# rows = TRUE (models fitted with sparse = FALSE): for each term, the rows of
# its latent field (summary.random) that are the rows of ranef()
pglmm_ranef_bayes <- function(object, rows = FALSE) {
  if (!is.null(object$bayes_sparse)) {
    if (is.null(object$bayes_sparse$report)) {
      phyr_abort("ranef() needs models fitted with bayes = TRUE and sparse = TRUE by phyr 1.9.0 or ",
                 "later (see object$bayes_sparse$latent); refit the model.")
    }
    return(pglmm_ranef_bayes_sparse(object))
  }
  re <- object$random.effects
  summ.random <- object$inla.model$summary.random
  if (is.null(summ.random) || length(summ.random) != length(re)) {
    phyr_abort("The fitted model does not have the posterior summaries of random effects.")
  }
  marg.summ <- object$marginal.summ
  if (is.null(marg.summ)) marg.summ <- "mean"
  if (marg.summ == "median") marg.summ <- "0.5quant"
  term.names <- re_term_names(object)

  out <- vector("list", length(re))
  names(out) <- term.names

  # the terms were given to INLA in the order of random.effects
  for (i in seq_along(re)) {
    re.i <- re[[i]]
    s <- summ.random[[i]]
    n.i <- nrow(s)
    observed <- rep(TRUE, n.i)
    if (length(re.i) == 3) { # one value per level
      lev <- levels(re.i[[2]])
      group.var <- gsub("__$", "", names(re.i)[2])
      if (!length(group.var) || is.na(group.var) || group.var == "") group.var <- "level"
      d <- data.frame(if (n.i == length(lev)) lev else lev[s$ID], stringsAsFactors = FALSE)
      names(d) <- group.var
    } else if (length(re.i) == 4) { # one value per level of [[2]], replicated over levels of [[4]]
      lev <- levels(re.i[[2]])
      lev.rep <- levels(re.i[[4]])
      group.var <- names(re.i)[c(2, 4)]
      if (is.null(group.var) || anyNA(group.var) || any(group.var == "")) group.var <- re_group_vars(term.names[i])
      if (length(group.var) != 2 || group.var[1] == group.var[2]) group.var <- c("group1", "group2")
      if (n.i == length(lev) * length(lev.rep)) {
        d <- data.frame(rep(lev, times = length(lev.rep)), rep(lev.rep, each = length(lev)),
          stringsAsFactors = FALSE
        )
        names(d) <- gsub("__$", "", group.var)
        observed <- paste(d[[1]], d[[2]], sep = "\r") %in%
          paste(re.i[[2]], re.i[[4]], sep = "\r")
        # (the columns in the order of the term, e.g. sp, site for 1|sp@site__)
        group.vars <- gsub("__$", "", re_group_vars(term.names[i]))
        if (length(group.vars) == 2 && setequal(group.vars, names(d))) d <- d[group.vars]
      } else {
        d <- data.frame(level = s$ID, stringsAsFactors = FALSE)
      }
    } else { # one value per observation
      mat <- re.i[[length(re.i)]]
      obs <- rownames(object$data)
      if (is.null(obs) || length(obs) != n.i) obs <- seq_len(n.i)
      d <- pglmm_obs_labels(object, term.names[i], rownames(mat), obs)
    }
    if (rows) {
      out[[i]] <- which(observed)
      next
    }
    d$estimate <- s[[marg.summ]]
    d$sd <- s[["sd"]]
    d$lower <- s[["0.025quant"]]
    d$upper <- s[["0.975quant"]]
    d <- d[observed, , drop = FALSE]
    rownames(d) <- NULL
    out[[i]] <- d
  }

  out
}

# Posterior draws for predict(se.fit, interval) of models fitted with bayes =
# TRUE (k samples): with the random effects, from the joint posterior
# (inla.posterior.sample(), which needs posterior.sample = TRUE), of the
# linear predictor of the observations (predictor = TRUE: Predictor, or
# APredictor for sparse_method = "flow", with the offset), or of the fixed
# effects (beta, a p x k matrix, in the order of the columns of X) and the
# random effects of the levels reported by ranef() (ranef = TRUE: u, one
# matrix per term, its rows those of ranef() for the term), with the
# variances of the terms (s2, 1 / their precisions, one row per term) and the
# zero-inflation probability zi (NULL for the other families) of each sample.
# Without the random effects, the fixed effects are drawn from their posterior
# marginals with their posterior correlations (see pglmm_bayes_draw_fixed():
# the posterior standard deviations of X beta are those of B.cov, while those
# of inla.posterior.sample() differ by a few percent, and need a call of the
# inla binary for each configuration of the hyperparameters), and zi from its
# marginal; zi.joint = TRUE (the mean of zero-inflated models): from the joint
# posterior, with the correlation of zi and the fixed effects, if the fit has
# the posterior samples.
pglmm_bayes_predict_draws <- function(object, k, predictor = FALSE, ranef = FALSE, zi.joint = FALSE) {
  fit <- object$inla.model
  fixed.names <- if (!is.null(fit$names.fixed)) fit$names.fixed else rownames(fit$summary.fixed)
  zi.row <- function(nm) grep("zero-probability", nm, fixed = TRUE)[1]
  configs <- !is.null(fit$misc$configs)
  if ((predictor || ranef) && !configs) {
    phyr_abort("se.fit and interval with the random effects (re.form = NULL) of models fitted with ",
               "bayes = TRUE need the posterior samples: refit the model with posterior.sample = ",
               "TRUE, or use re.form = NA.")
  }
  if (!predictor && !ranef && !(zi.joint && configs)) {
    zi <- NULL
    i <- zi.row(rownames(fit$summary.hyperpar))
    if (!is.na(i) && !is.null(fit$marginals.hyperpar)) {
      zi <- INLA::inla.rmarginal(k, fit$marginals.hyperpar[[i]])
    }
    return(list(beta = pglmm_bayes_draw_fixed(object, k), zi = zi))
  }
  sr.names <- names(fit$summary.random)
  sel <- if (predictor) {
    if (pglmm_bayes_has_A(object)) "APredictor" else "Predictor"
  } else {
    c(fixed.names, if (ranef) sr.names)
  }
  s <- INLA::inla.posterior.sample(k, fit, selection = stats::setNames(as.list(rep(0, length(sel))), sel),
                                   num.threads = "1:1", seed = pglmm_inla_seed())
  latent <- do.call(cbind, lapply(s, function(x) x$latent[, 1]))
  if (k == 1) latent <- matrix(latent, ncol = 1, dimnames = list(rownames(s[[1]]$latent), NULL))
  hyper <- do.call(cbind, lapply(s, function(x) x$hyperpar))
  if (k == 1) hyper <- matrix(hyper, ncol = 1, dimnames = list(names(s[[1]]$hyperpar), NULL))
  i <- zi.row(rownames(hyper))
  out <- list(zi = if (!is.na(i)) hyper[i, ])
  if (predictor) {
    out$eta <- latent[seq_len(nrow(object$X)), , drop = FALSE]
    return(out)
  }
  out$beta <- latent[match(paste0(fixed.names, ":1"), rownames(latent)), , drop = FALSE]
  if (ranef) {
    rows <- if (is.null(object$bayes_sparse)) pglmm_ranef_bayes(object, rows = TRUE)
    sparse.report <- object$bayes_sparse$report
    if (!is.null(object$bayes_sparse) && is.null(sparse.report)) pglmm_ranef_bayes(object) # (its error)
    # (spatial terms: the draws of the nodes of the mesh too, by term, for
    # the field at new locations, see pglmm_predict_ranef())
    out$latent <- list()
    for (nm in names(object$bayes_sparse$fields)) {
      i <- match(nm, names(sparse.report))
      out$latent[[nm]] <- latent[startsWith(rownames(latent), paste0(sr.names[i], ":")), , drop = FALSE]
    }
    out$u <- lapply(seq_along(sr.names), function(i) {
      # the rows of the term in the samples (named "<term>:<index>")
      R <- latent[startsWith(rownames(latent), paste0(sr.names[i], ":")), , drop = FALSE]
      if (is.null(sparse.report)) {
        R[rows[[i]], , drop = FALSE]
      } else if (!is.null(sparse.report[[i]]$Dlev)) {
        as.matrix(sparse.report[[i]]$Dlev %*% R)
      } else {
        R[sparse.report[[i]]$rows, , drop = FALSE]
      }
    })
    prec <- hyper[match(paste0("Precision for ", sr.names), rownames(hyper)), , drop = FALSE]
    out$s2 <- 1 / prec
    # (spatial terms: the squares of their standard deviations)
    sd.rows <- match(paste0("Stdev for ", sr.names), rownames(hyper))
    if (any(!is.na(sd.rows))) out$s2[!is.na(sd.rows), ] <- hyper[sd.rows[!is.na(sd.rows)], , drop = FALSE]^2
  }
  out
}

# Simulations from a model fitted with bayes = TRUE: draws of the mean of the
# response (re.form = NULL: from the posterior of the fitted values; re.form =
# NA: from the posterior of the fixed effects, plus the offset and new values
# of the random effects drawn with their posterior mean variances), then
# responses drawn from the family with these means (gaussian: plus the
# residual errors). full = TRUE draws from the joint posterior
# (inla.posterior.sample()), full = FALSE from the marginal posteriors of each
# fitted value or fixed effect (fits without the marginals of the linear
# predictor, return.fitted.marginals = FALSE: from the joint posterior). Columns
# with missing values (e.g. from the tails of the marginals) are drawn again,
# up to ntry times. With sparse_method = "flow", the linear predictor of the
# observations is APredictor, and the fixed effects are inla_X1, inla_X2, ...
bayes_simulate <- function(object, nsim = 250, re.form, ntry = 5, full = FALSE) {
  cond <- is.null(re.form)
  if (!cond && !(identical(re.form, NA) ||
                 (inherits(re.form, "formula") && identical(deparse(re.form), "~0")))) {
    phyr_abort("For models fitted with bayes = TRUE, re.form must be NULL or NA.")
  }
  fit <- object$inla.model
  flow <- pglmm_bayes_has_A(object)
  has.configs <- !is.null(fit$misc$configs)
  if (cond && !full && is.null(fit$marginals.linear.predictor) && is.null(fit$marginals.fitted.values)) {
    if (!has.configs) {
      phyr_abort("simulate() needs the marginals of the fitted values (return.fitted.marginals = TRUE) ",
                 "or the posterior samples (posterior.sample = TRUE); refit the model with one of them.")
    }
    full <- TRUE
  }
  if (full && !has.configs) {
    phyr_abort("simulate(full = TRUE) needs the posterior samples: refit the model with ",
               "posterior.sample = TRUE.")
  }
  n <- nrow(object$X)
  spec <- pglmm_family_spec(object$family) # NULL for gaussian
  linkinv <- if (is.null(spec)) identity else spec$linkinv
  trials <- pglmm_trials_family(object$family)
  size <- if (trials) rep_len(pglmm_binomial_size(object), n) else 1
  value <- if (!is.null(spec)) pglmm_disp_value(object, spec)
  pw <- if (is.null(object$prior.weights)) 1 else object$prior.weights
  if (!is.null(object$prior.weights) && !is.null(spec) && !trials) {
    # (weights of the log-likelihood of poisson and negative binomial models,
    # as with bayes = FALSE)
    phyr_warn("ignoring prior weights")
  }

  # k draws of the mean (of the count distribution, for zero-inflated
  # families), as an n x k matrix
  draw_mu <- function(k) {
    if (cond) {
      if (full) {
        sel <- if (flow) list(APredictor = 0) else list(Predictor = 0)
        s <- INLA::inla.posterior.sample(k, fit, selection = sel, num.threads = "1:1", seed = pglmm_inla_seed())
        linkinv(do.call(cbind, lapply(s, function(x) x$latent[seq_len(n)])))
      } else if (!is.null(fit$marginals.linear.predictor)) {
        # draws of the linear predictor (those of the interpolated marginals of
        # the fitted values can be slightly negative near zero)
        linkinv(do.call(rbind, lapply(fit$marginals.linear.predictor[seq_len(n)],
                                      INLA::inla.rmarginal, n = k)))
      } else {
        mu <- do.call(rbind, lapply(fit$marginals.fitted.values[seq_len(n)], INLA::inla.rmarginal, n = k))
        # (means of the other families are positive; those of gaussian models are not)
        if (is.null(spec)) mu else pmax(mu, 0)
      }
    } else {
      beta <- if (full) {
        # (the names of INLA: inla_X1, ...; fits of phyr 1.9.7 or earlier
        # without sparse_method = "flow": those of the formula)
        fixed.names <- if (!is.null(fit$names.fixed)) fit$names.fixed else rownames(fit$summary.fixed)
        s <- INLA::inla.posterior.sample(k, fit, selection = stats::setNames(as.list(rep(0, length(fixed.names))), fixed.names),
                                         num.threads = "1:1", seed = pglmm_inla_seed())
        do.call(cbind, lapply(s, function(x) as.numeric(x$latent)))
      } else {
        pglmm_bayes_draw_fixed(object, k)
      }
      linkinv(as.matrix(object$X %*% beta) + pglmm_offset(object) + pglmm_sim_ranef_bayes(object, k))
    }
  }
  # responses for the means mu (an n x k matrix)
  respond <- function(mu) {
    if (is.null(spec)) {
      # with prior weights w, the residual variance is s2resid / w
      return(mu + sqrt(as.numeric(object$s2resid) / pw) * matrix(stats::rnorm(length(mu)), nrow(mu)))
    }
    y <- matrix(spec$simulate(as.vector(mu), value, rep_len(size, length(mu))), nrow(mu))
    # binomial proportions with the numbers of trials as weights: proportions
    if (trials && !is.null(object$prior.weights)) y <- y / size
    y
  }

  sim <- respond(draw_mu(nsim))
  for (i in seq_len(ntry)) {
    bad <- which(colSums(is.na(sim)) > 0)
    if (!length(bad)) break
    sim[, bad] <- respond(draw_mu(length(bad)))
  }
  if (anyNA(sim)) {
    phyr_warn("Simulation resulted in some NA values after ", ntry, " tries. Consider increasing ntry or using full = TRUE")
  }
  sim
}

# New values of the random effects of a model fitted with bayes = TRUE, drawn
# with the posterior mean standard deviations of its terms (sd.terms), summed for
# each observation (an n x nsim matrix). The terms are those of the sparse
# code: from the covariance matrices in random.effects (dense fits, and
# random.effects lists), or from the formula and cov_ranef (sparse fits, which
# keep no covariance matrices).
pglmm_sim_ranef_bayes <- function(object, nsim) {
  n <- nrow(object$X)
  obs <- rownames(object$data)
  if (is.null(obs)) obs <- as.character(seq_len(n))
  re <- object$random.effects
  has.cov <- length(re) && all(vapply(re, function(z) length(z) > 0, TRUE))
  tm <- if (has.cov) {
    # (without the message for pglmm() that a covariance matrix is that of a
    # phylogeny, which should be given instead)
    suppressMessages(pglmm_sparse_terms_re(re, obs))
  } else {
    cov.ranef <- object$cov_ranef
    if (!is.list(cov.ranef)) cov.ranef <- NULL
    # the repulsion of the fit (one value for each phylogenetic variable of
    # nested terms, see pglmm_re_repulsion()), with the positive definite
    # precision matrices of phylo_repulsion_kirchhoff()
    rt <- Filter(function(t) isTRUE(t$nested), object$re_terms)
    repul <- unlist(lapply(rt, function(t) t$repulsion[t$phy]))
    pglmm_sparse_terms(object$formula_original, object$data, cov.ranef,
                       standardize_cov = if (is.null(object$standardize_cov)) "det" else object$standardize_cov,
                       repulsion = if (length(repul)) repul else FALSE, kirchhoff = TRUE)
  }
  if (!is.null(tm$singular)) {
    phyr_abort("simulate() with re.form = NA cannot draw the random effects of a term with a singular ",
               "covariance matrix.")
  }
  terms <- tm$terms
  sd.terms <- object$ss[names(object$ss) != "residual"]
  if (is.null(names(sd.terms)) || any(names(sd.terms) == "")) {
    # random.effects without names: the terms are named by their position, as
    # by re_term_names() (sd.terms: the terms with one value per level first)
    sd.terms <- object$ss[seq_len(length(object$s2r) + length(object$s2n))]
    labels.k <- function(k, prefix) if (k) paste(prefix, seq_len(k)) else character(0)
    names(sd.terms) <- c(labels.k(length(object$s2r), "non-nested"), labels.k(length(object$s2n), "nested"))
  }
  out <- matrix(0, n, nsim)
  for (nm in names(sd.terms)) {
    if (nm == "1|obs" && !nm %in% names(terms)) {
      out <- out + matrix(stats::rnorm(n * nsim, 0, sd.terms[[nm]]), n)
      next
    }
    z <- terms[[nm]]
    if (is.null(z)) {
      phyr_abort("simulate() with re.form = NA cannot find the random term ", nm, ".")
    }
    if (length(z$aux)) {
      phyr_abort("simulate() with re.form = NA is not available yet for models with repulsion.")
    }
    # (spatial and temporal terms: their precision matrix at the estimated
    # range or rho)
    Q <- if (!is.null(z$field) && length(z$field$par)) {
      pglmm_field_Q(z$field, z$field$unnatural(vapply(z$field$what, function(w) object$spatial[[w]][[nm]], 1, USE.NAMES = FALSE)))
    } else {
      Matrix::forceSymmetric(z$Q)
    }
    L <- Matrix::Cholesky(Q, perm = TRUE, LDL = FALSE, super = FALSE)
    v <- as.matrix(Matrix::solve(L, Matrix::solve(L, matrix(stats::rnorm(nrow(Q) * nsim), ncol = nsim),
                                                  system = "Lt"), system = "Pt"))
    out <- out + as.matrix(z$Z %*% (sd.terms[[nm]] * v))
  }
  out
}

# The summaries (marginal.summ: "mean", "0.5quant" or "mode") of the
# posteriors of 1 / hyperparameter (the square of the standard deviations of
# spatial terms), from their marginals (1 / the summaries of the
# hyperparameters when the marginals are not available)
# The summary (marginal.summ) of a monotone function fun of the hyperparameter
# i of INLA: its mean, median or mode
pglmm_bayes_hyper_summary <- function(out, i, fun, marginal.summ) {
  marg <- out$marginals.hyperpar[[i]]
  med <- fun(out$summary.hyperpar[i, "0.5quant"])
  if (marginal.summ == "0.5quant" || is.null(marg)) return(med)
  v <- tryCatch({
    if (marginal.summ == "mean") {
      INLA::inla.emarginal(fun, marg)
    } else {
      INLA::inla.mmarginal(INLA::inla.tmarginal(fun, marg))
    }
  }, error = function(e) NA_real_)
  if (is.finite(v)) v else med
}

pglmm_bayes_inv_summary <- function(out, marginal.summ) {
  hyper.ci <- out$summary.hyperpar[, marginal.summ]
  # (standard deviations of spatial terms: the summaries of their squares)
  is.sd <- startsWith(rownames(out$summary.hyperpar), "Stdev for ")
  to.var <- function(i) if (is.sd[i]) function(x) x^2 else function(x) 1 / x
  marg <- out$marginals.hyperpar
  if (marginal.summ == "0.5quant" || is.null(marg) || length(marg) != length(hyper.ci)) {
    return(ifelse(is.sd, hyper.ci^2, 1 / hyper.ci))
  }
  # (the means of the variances from the marginals on INLA's internal scale,
  # the log precision (or the log standard deviation), over which the
  # densities are smooth: the marginals of the precisions have long grids
  # whose tails near zero, inaccurate, made E[1 / precision] too large for
  # poorly identified variances, by a factor of 3 for an independent term
  # partnered with a spatial one, and up to 1e6 in rare fits)
  marg.int <- out$internal.marginals.hyperpar
  internal.of <- function(i) {
    nm <- names(marg.int)[i]
    if (is.null(marg.int) || length(marg.int) != length(hyper.ci) || is.null(nm)) return(NULL)
    if (startsWith(nm, "Log precision for ") && !is.sd[i]) return(function(t) exp(-t))
    if (startsWith(nm, "log(Stdev) for ") && is.sd[i]) return(function(t) exp(2 * t))
    NULL
  }
  vapply(seq_along(hyper.ci), function(i) {
    v <- tryCatch({
      if (marginal.summ == "mean") {
        f.int <- internal.of(i)
        if (!is.null(f.int)) INLA::inla.emarginal(f.int, marg.int[[i]]) else INLA::inla.emarginal(to.var(i), marg[[i]])
      } else {
        INLA::inla.mmarginal(INLA::inla.tmarginal(to.var(i), marg[[i]]))
      }
    }, error = function(e) NA_real_)
    if (is.finite(v)) v else to.var(i)(hyper.ci[i])
  }, 1)
}

# With the default prior of INLA on the precisions (log-gamma(1, 5e-5), whose
# median is log(2) / 5e-5, about 13900, i.e. a variance of 7e-5), a posterior
# that is about the prior shows that the data say little about the variance,
# and that the prior, which gives most of its weight to variances near 0,
# decides the estimate: warned, with the terms
pglmm_bayes_prior_check <- function(out, variances, family, base_family, random.effects, y.scale = 1) {
  summ.hyper <- out$summary.hyperpar
  # (not the precision parameters of Gamma and beta models)
  prec <- grepl("^Precision for ", rownames(summ.hyper))
  med <- summ.hyper[, "0.5quant"] * y.scale^2 # (on the scale of the prior)
  hit <- prec & med > 0.5 * log(2) / 5e-5
  if (!any(hit)) return(invisible(NULL))
  # the names of the terms, in the order of the hyperparameters
  labels.k <- rownames(summ.hyper)
  re.names <- re_term_names(list(random.effects = random.effects))
  idx.re <- which(prec & !grepl("observations", rownames(summ.hyper)))
  if (!is.null(re.names) && length(idx.re) == length(re.names)) labels.k[idx.re] <- re.names
  labels.k[grepl("observations", rownames(summ.hyper)) & prec] <- "residual"
  phyr_warn("The posterior of the variance of ", paste(labels.k[hit], collapse = ", "),
            " is about its prior (the default prior of INLA, log-gamma(1, 5e-5) on the precision, ",
            "which puts most of its weight on variances near 0, about ", signif(1e-4 * y.scale^2, 1), "): the data do not tell ",
            if (sum(hit) > 1) "these variances" else "this variance",
            " from 0, and the estimate is set by the prior. prior = \"pc.prior.auto\" is a weakly ",
            "informative alternative.")
  invisible(NULL)
}

# Initial values of bayes = TRUE with the dense code (sparse = FALSE) and
# ML.init = TRUE: from the fit by maximum likelihood of the dense code
# (gaussian, binomial and poisson models), or of the sparse code (Laplace)
# for the other families, whose terms have the names of random.effects. m:
# the list of pglmm_fit(); formula, data and random.effects: those of the
# dense code (prep_dat_pglmm()). Returns list(s2.init, B.init).
pglmm_bayes_dense_ml_init <- function(m, formula, data, random.effects) {
  family <- m$family
  s2.init <- m$s2.init
  B.init <- m$B.init
  if (!m$ML.init) return(list(s2.init = s2.init, B.init = B.init))
  # INLA takes the variances in the order of random.effects; the fit gives
  # those of the terms with one value per level (s2r) and of the nested terms
  # (s2n); NULL (the default initial values) if they do not match the terms
  ml_init_s2 <- function(z) {
    nested <- vapply(random.effects, length, 1L) %in% c(1, 2, 4)
    if (length(z$s2r) != sum(!nested) || length(z$s2n) != sum(nested)) return(NULL)
    s2 <- numeric(length(random.effects))
    s2[!nested] <- z$s2r
    s2[nested] <- z$s2n
    s2
  }
  if (family == "gaussian") {
    ML.init.z <- try(pglmm_engine_dense_gaussian(
      formula = formula, data = data, random.effects = random.effects, REML = m$REML,
      s2.init = s2.init, B.init = B.init, reltol = m$reltol, maxit = m$maxit,
      verbose = m$verbose, cpp = m$cpp, optimizer = m$optimizer
    ))
    if (!inherits(ML.init.z, "try-error")) {
      s2 <- ml_init_s2(ML.init.z)
      s2.init <- if (!is.null(s2)) c(s2, ML.init.z$s2resid)
      B.init <- ML.init.z$B[, 1, drop = TRUE]
    } else {
      warning("Initial model fitting with maximum likelihood approach failed.", immediate. = TRUE,
              call. = FALSE)
    }
  } else if (family %in% c("binomial", "poisson")) { # this may take too long if dataset is large...
    if (is.null(s2.init)) s2.init <- 0.25
    ML.init.z <- try(pglmm_engine_dense_pql(
      formula = formula, data = data, family = family, random.effects = random.effects,
      REML = m$REML, s2.init = s2.init, B.init = B.init, reltol = m$reltol, maxit = m$maxit,
      tol.pql = m$tol.pql, maxit.pql = m$maxit.pql, verbose = m$verbose, cpp = m$cpp,
      optimizer = m$optimizer
    ))
    if (!inherits(ML.init.z, "try-error")) {
      s2.init <- ml_init_s2(ML.init.z)
      B.init <- ML.init.z$B[, 1, drop = TRUE]
    } else {
      warning("Initial model fitting with maximum likelihood approach failed.", immediate. = TRUE,
              call. = FALSE)
    }
  } else if (m$prep_re) {
    init <- pglmm_bayes_ml_init(
      formula = m$fm_original, data = data, family = family, cov_ranef = m$cov_ranef,
      random.effects = NULL, REML = m$REML, add.obs.re = m$add.obs.re, maxit = m$maxit,
      standardize_cov = m$standardize_cov, phylo_only = m$phylo_only, terms = names(random.effects),
      repulsion = m$repulsion, B.init = B.init
    )
    if (!is.null(init)) {
      s2.init <- init$s2
      B.init <- init$B
    }
  } else {
    phyr_warn("ML.init is only available with random terms in the formula for family = \"", family,
              "\" and sparse = FALSE.")
  }
  list(s2.init = s2.init, B.init = B.init)
}
