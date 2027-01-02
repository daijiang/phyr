# Standard methods for models fitted by pglmm() and pglmm_compare(): vcov(),
# coef(), df.residual(), formula(), anova(), and tidy() and glance() (for
# broom.mixed and mice::pool()).

pglmm_coef_names <- function(object) {
  nm <- rownames(object$B)
  if (is.null(nm)) nm <- colnames(object$X)
  nm
}

#' Covariance matrix of the fixed effects
#'
#' The covariance matrix of the estimates of the fixed effects (`B.cov` of the
#' fitted model). For models fitted with `bayes = TRUE`, it is their posterior
#' covariance matrix: the posterior correlations of INLA (of its Gaussian
#' approximation), with the posterior standard deviations (`B.se`).
#'
#' @param object A model fitted by [pglmm()] or [pglmm_compare()].
#' @param full For zero-inflated models fitted with `bayes = FALSE`: `TRUE`
#'   gives the covariance matrix of the fixed effects and the coefficients of
#'   zero inflation (logit scale, named `"zi~(Intercept)"`, ...), as
#'   `vcov(full = TRUE)` of `glmmTMB` (without the variances). Other models have
#'   only that of the fixed effects (with a warning).
#' @param ... Ignored.
#' @return A matrix, with the names of the fixed effects.
#' @example inst/examples/pglmm-fit.R
#' @examples
#' vcov(fit)
#' @method vcov communityPGLMM
#' @export
vcov.communityPGLMM <- function(object, full = FALSE, ...) {
  if (isTRUE(full)) {
    zi.coefs <- pglmm_zi_coefs(object)
    if (!is.null(zi.coefs) && !is.null(object$zi.Bcov)) {
      V <- vcov.communityPGLMM(object)
      zi.names <- paste0("zi~", names(zi.coefs$coef))
      zi.B.cov <- object$zi.Bcov
      out <- rbind(cbind(V, zi.B.cov), cbind(t(zi.B.cov), zi.coefs$cov))
      dimnames(out) <- list(c(rownames(V), zi.names), c(rownames(V), zi.names))
      return(out)
    }
    phyr_warn("vcov(full = TRUE): only the covariance matrix of the fixed effects is available ",
              "for this model.")
  }
  if (pglmm_is_bayes(object) && (is.null(object$B.cov) || is.null(object$B.se))) {
    phyr_abort("vcov() needs the posterior covariance matrix of the fixed effects, which this fit ",
               "does not have (fitted by phyr 1.9.7 or earlier, or with control.fixed = list(",
               "correlation.matrix = FALSE) in bayes_options); refit the model.")
  }
  V <- as.matrix(object$B.cov)
  nm <- pglmm_coef_names(object)
  dimnames(V) <- list(nm, nm)
  V
}

#' Fixed effects of a fitted pglmm
#'
#' `coef()` returns the estimates of the fixed effects as a named vector (as
#' for [stats::lm()] and [stats::glm()]), so that functions that use `coef()`
#' and `vcov()` work with these models; [fixef()] returns them with their
#' standard errors and p-values, and [ranef()] the estimates of the random
#' effects. `df.residual()` is the number of observations minus the number of
#' parameters (fixed effects, variances, and the dispersion of some families),
#' as for lme4.
#'
#' @param object A model fitted by [pglmm()] or [pglmm_compare()].
#' @param ... Ignored.
#' @return `coef()`: a named numeric vector; `df.residual()`: a number.
#' @example inst/examples/pglmm-fit.R
#' @examples
#' coef(fit)
#' df.residual(fit)
#' @method coef communityPGLMM
#' @export
coef.communityPGLMM <- function(object, ...) {
  setNames(as.vector(object$B), pglmm_coef_names(object))
}

#' @rdname coef.communityPGLMM
#' @method df.residual communityPGLMM
#' @export
df.residual.communityPGLMM <- function(object, ...) {
  n <- nrow(object$X)
  npar <- if (!pglmm_is_bayes(object) && !is.null(object$AIC)) {
    attr(pglmm_logLik(object), "df")
  } else {
    # (with the dispersion of the families that have one: theta of negative
    # binomial models, zi of zero-inflated models), and the estimated correlations of intercepts
    # and slopes, ranges and rho
    n.field <- if (is.null(object$spatial)) 0 else length(pglmm_field_range_names(object))
    ncol(object$X) + nrow(VarCorr(object)) + pglmm_n_disp(object) + n.field
  }
  n - npar
}

#' Formula of a fitted pglmm
#'
#' @param x A model fitted by [pglmm()] or [pglmm_compare()].
#' @param fixed.only Only the fixed effects (`TRUE`), or with the random terms
#'   (`FALSE`, the default).
#' @param ... Ignored.
#' @return The formula of the model, as given to [pglmm()] (or
#'   [pglmm_compare()]).
#' @example inst/examples/pglmm-fit.R
#' @examples
#' formula(fit)
#' @method formula communityPGLMM
#' @export
formula.communityPGLMM <- function(x, fixed.only = FALSE, ...) {
  if (fixed.only) return(pglmm_nobars(x$formula))
  if (inherits(x, "pglmm_compare") || is.null(x$formula_original)) x$formula else x$formula_original
}

#' Likelihood ratio tests of nested models
#'
#' Compares models fitted by [pglmm()] (or [pglmm_compare()]) to the same
#' data, with likelihood ratio tests of each model against the previous one
#' (in the order of their number of parameters), as `anova()` of lme4.
#'
#' The models must have been fitted with `bayes = FALSE`, and binomial and
#' poisson models with `method = "Laplace"` (the log-likelihood of PQL is not
#' that of the model). Restricted log-likelihoods (`REML = TRUE`) can only be
#' compared between models with the same fixed effects: when the fixed effects
#' differ, the REML fits are refitted by maximum likelihood (`refit = TRUE`,
#' with [update()]), with a message.
#'
#' When the models differ by the variance of a random term, the null value (a
#' variance of zero) is at the boundary of its range, and the p-value of the
#' chi-square test is conservative: for one variance, it is about twice the
#' correct one (see also [pglmm_profile_LRT()], which halves it).
#'
#' The models must be fitted to the same data (observations, response, numbers of
#' trials, weights and sampling variances), or it is an error. The chi-square test is only valid
#' for nested models (the smaller one is the larger one with some parameters fixed),
#' which is not checked; for others, compare their `AIC`.
#'
#' @param object A model fitted by [pglmm()] or [pglmm_compare()].
#' @param ... Other models fitted to the same data.
#' @param refit Refit the REML fits by maximum likelihood when the fixed
#'   effects of the models differ, or when some of the models are fitted by
#'   REML and others by maximum likelihood.
#' @return A data frame of class `anova`, with the number of parameters,
#'   `AIC`, `BIC` (with `log(nobs)`), the log-likelihood, the deviance (minus
#'   twice the log-likelihood), and the likelihood ratio statistic `Chisq`, its
#'   degrees of freedom and p-value.
#' @example inst/examples/pglmm-fit.R
#' @examples
#' fit0 <- pglmm(freq ~ shade + (1 | sp) + (1 | site), data = dat)
#' anova(fit0, fit)
#' @method anova communityPGLMM
#' @export
anova.communityPGLMM <- function(object, ..., refit = TRUE) {
  mods <- c(list(object), list(...))
  call.args <- as.list(match.call(expand.dots = TRUE))[-1]
  call.args$refit <- NULL
  # the names of the models as given; models given as objects (do.call()) or
  # as long expressions are named MODEL1, MODEL2, ... (as lme4)
  nms <- vapply(seq_along(call.args), function(i) {
    z <- call.args[[i]]
    nm <- if (is.name(z) || is.call(z)) deparse1(z) else ""
    if (nm == "" || nchar(nm) > 60) paste0("MODEL", i) else nm
  }, "")
  nms <- make.unique(nms)
  if (length(mods) < 2 || !all(vapply(mods, inherits, TRUE, "communityPGLMM"))) {
    phyr_abort("anova() compares two or more models fitted by pglmm().")
  }
  for (m in mods) {
    if (pglmm_is_bayes(m)) {
      phyr_abort("anova() needs models fitted with bayes = FALSE (compare models fitted with ",
                 "bayes = TRUE with their DIC or WAIC).")
    }
    if (pglmm_is_pql(m)) {
      phyr_abort("anova() needs models fitted with method = \"Laplace\": the log-likelihood of PQL ",
                 "is that of the working gaussian model, not of the model.")
    }
  }
  pglmm_check_same_data(mods)
  n <- vapply(mods, function(m) nrow(m$X), 1)
  if (length(unique(vapply(mods, function(m) m$family, ""))) > 1) {
    phyr_abort("The models must have the same family.")
  }
  if (length(unique(vapply(mods, function(m) family.communityPGLMM(m)$link, ""))) > 1) {
    phyr_abort("The models must have the same link function (compare the AIC of models with different links).")
  }
  mods <- pglmm_ml_models(mods, refit)
  ll <- lapply(mods, logLik)
  npar <- vapply(ll, function(z) attr(z, "df"), 1)
  ll.values <- vapply(ll, as.numeric, 1)
  ord.npar <- order(npar)
  npar <- npar[ord.npar]
  ll.values <- ll.values[ord.npar]
  n.obs <- n[1]
  chisq <- c(NA, 2 * diff(ll.values))
  chi.df <- c(NA, diff(npar))
  # (a model with more terms cannot have a lower maximum of the likelihood)
  for (i in which(chisq < -0.02 & chi.df > 0)) {
    small <- mods[[ord.npar[i - 1]]]
    large <- mods[[ord.npar[i]]]
    if (all(names(small$ss) %in% names(large$ss)) && all(colnames(small$X) %in% colnames(large$X))) {
      phyr_warn("The log-likelihood of ", nms[ord.npar[i]], " is lower than that of ", nms[ord.npar[i - 1]],
                ", a model with less terms: the fit of ", nms[ord.npar[i]], " is at a local optimum. Fit it again with ",
                "other starting values (e.g. s2.init = 0.1), and keep the fit with the highest log-likelihood.")
    }
  }
  tab <- data.frame(
    npar = npar, AIC = -2 * ll.values + 2 * npar, BIC = -2 * ll.values + log(n.obs) * npar,
    logLik = ll.values, deviance = -2 * ll.values, Chisq = chisq, Df = chi.df,
    "Pr(>Chisq)" = ifelse(!is.na(chi.df) & chi.df > 0, pchisq(pmax(chisq, 0), chi.df, lower.tail = FALSE), NA),
    row.names = nms[ord.npar], check.names = FALSE
  )
  forms <- vapply(mods[ord.npar], function(m) {
    paste0(deparse1(formula(m)), if (!is.null(m$ziformula)) paste0(", zi ", deparse1(m$ziformula)))
  }, "")
  structure(tab, heading = c(paste0(nms[ord.npar], ": ", forms, collapse = "\n"), ""),
            class = c("anova", "data.frame"))
}

# Models whose log-likelihoods can be compared (for anova() and
# pglmm_boot_LRT()): the REML fits are refitted by ML when the fixed effects
# differ, or when some models are fitted by REML and others by ML (a
# restricted log-likelihood cannot be compared with a full one). With refit =
# FALSE, a warning instead.
pglmm_ml_models <- function(mods, refit = TRUE) {
  problem <- pglmm_reml_problem(mods)
  if (!is.null(problem)) {
    if (!refit) {
      phyr_warn(problem, " are not comparable; use refit = TRUE.")
    } else {
      phyr_inform("refitting model(s) with ML (instead of REML)")
      reml <- vapply(mods, function(m) isTRUE(m$REML), TRUE)
      mods[reml] <- lapply(mods[reml], pglmm_refit, REML = FALSE)
    }
  }
  mods
}

# Why the log-likelihoods of models cannot be compared because of REML (the
# start of a message), or NULL if they can
pglmm_reml_problem <- function(mods) {
  reml <- vapply(mods, function(m) isTRUE(m$REML), TRUE)
  if (!any(reml)) return(NULL)
  if (!all(reml)) return("Restricted log-likelihoods (REML = TRUE) and log-likelihoods (REML = FALSE)")
  X.first <- mods[[1]]$X
  same.fixed <- all(vapply(mods[-1], function(m) {
    ncol(m$X) == ncol(X.first) && isTRUE(all.equal(unname(m$X), unname(X.first)))
  }, TRUE))
  if (same.fixed) NULL else "Restricted log-likelihoods (REML = TRUE) of models with different fixed effects"
}

# The model refitted with changed arguments (e.g. REML = FALSE): from its
# call, with the data of the fit (object$data: the rows used, after subset and
# missing values, with the variables of the formula found outside the data,
# and the weights and sampling variances in their columns), as refitML() of
# lme4 refits with the model frame, so that anova() and pglmm_boot_LRT() do
# not refit with data changed since the fit. data: other data with the rows
# of the fit (and their variables), e.g. with a simulated response. Fits with
# random.effects lists (vectors for all the rows of the data given) are
# refitted from the data of the call, which must give the same response.
pglmm_refit <- function(object, ..., data = NULL) {
  fit.call <- object$call
  if (is.null(fit.call)) {
    phyr_abort("The model has no call (fitted with an earlier version of phyr): refit it.")
  }
  env <- environment(formula(object))
  if (is.null(env)) env <- parent.frame(2)
  dot.args <- list(...)
  if ("formula" %nin% names(dot.args)) fit.call$formula <- formula(object)
  stored <- pglmm_refit_stored(object)
  if (stored) {
    if (is.null(data)) data <- object$data
    fit.call$subset <- NULL
    if (".pglmm_weights" %in% names(data)) fit.call$weights <- quote(.pglmm_weights)
    if (".pglmm_samp_var" %in% names(data)) fit.call$samp_var <- quote(.pglmm_samp_var)
    if (".pglmm_offset" %in% names(data)) fit.call$offset <- quote(.pglmm_offset)
    env <- new.env(parent = env)
    env$.pglmm_refit_data <- data
    fit.call$data <- quote(.pglmm_refit_data)
  } else if (!is.null(data)) {
    dot.args$data <- data
  }
  for (a in names(dot.args)) fit.call[[a]] <- dot.args[[a]]
  r <- suppressMessages(eval(fit.call, env))
  if (!stored && is.null(data) && !isTRUE(all.equal(as.vector(r$Y), as.vector(object$Y)))) {
    phyr_abort("The data of the model have changed since it was fitted (its refit, from the data of its ",
               "call, has another response): fit it again.")
  }
  r
}

# Whether pglmm_refit() refits the model with the data of the fit (not with
# random.effects lists)
pglmm_refit_stored <- function(object) is.null(object$call$random.effects)

#' Update and refit a pglmm model
#'
#' Refits a model fitted by [pglmm()] or [pglmm_compare()] with changed
#' arguments, e.g. another formula (`. ~ . + z`), `REML = FALSE`, other data or
#' another `ziformula`, as [stats::update()]. The call of the model is
#' evaluated in the first of these environments where its variables (e.g. the
#' data) are found: the environment of its formula (so that models fitted
#' inside functions can be updated), the global environment, and where
#' `update()` is called.
#'
#' @param object A model fitted by [pglmm()] or [pglmm_compare()].
#' @param formula. Changes to the formula (see [stats::update.formula()]).
#' @param ... Other arguments of [pglmm()] to change (also those of [pglmm_control()], as
#'   `s2.init = 0.1`; a new `control` replaces all these settings of the model).
#' @param evaluate If `FALSE`, the updated call is returned instead.
#' @return The refitted model (or its call).
#' @example inst/examples/pglmm-fit.R
#' @examples
#' # without the phylogenetic term
#' update(fit, . ~ . - (1 | sp__) + (1 | sp))
#' @method update communityPGLMM
#' @export
update.communityPGLMM <- function(object, formula., ..., evaluate = TRUE) {
  fit.call <- object$call
  if (is.null(fit.call)) {
    phyr_abort("The model has no call (fitted with an earlier version of phyr): refit it.")
  }
  extras <- match.call(expand.dots = FALSE)$...
  # (the formula of the model, not its expression in the call, which may be a
  # variable of a function that is gone; without the offset() term of the argument
  # offset, which the fit adds again)
  model.formula <- if (is.null(object$formula.given)) formula(object) else object$formula.given
  fit.call$formula <- if (!missing(formula.)) {
    stats::update.formula(model.formula, formula.)
  } else {
    model.formula
  }
  # (a new control replaces the settings of the call given directly, which
  # would replace those of control)
  if ("control" %in% names(extras)) fit.call[names(formals(pglmm_control))] <- NULL
  for (a in names(extras)) {
    # (NULL removes an argument; it can be absent)
    if (is.null(extras[[a]])) fit.call[names(fit.call) %in% a] <- NULL else fit.call[[a]] <- extras[[a]]
  }
  if (!evaluate) return(fit.call)
  formula.env <- environment(formula(object))
  caller.env <- parent.frame()
  if (is.null(formula.env)) formula.env <- caller.env
  eval(fit.call, pglmm_update_env(fit.call, list(formula.env, sys.frames()[[1]], caller.env)))
}

# The environment where update() evaluates the call of a model: the first of
# envs (that of the formula, the global environment, where update() is
# called) where the variables of its arguments (data, cov_ranef, ...; not
# those evaluated in the data, such as weights) are found, the first one if
# none has them all. The call is evaluated once, so that the errors of the fit
# are those of this environment.
pglmm_update_env <- function(fit.call, envs) {
  in.data <- c("formula", "ziformula", "weights", "samp_var", "offset", "subset")
  call.args <- as.list(fit.call)[-1]
  call.args <- call.args[setdiff(names(call.args), c("", in.data))]
  v <- unique(unlist(lapply(call.args, all.vars)))
  for (e in envs) {
    if (all(vapply(v, exists, TRUE, envir = e))) return(e)
  }
  envs[[1]]
}

#' Tidy and glance methods for pglmm fits
#'
#' Methods of the generics `tidy()` and `glance()` (package generics, used by
#' broom and broom.mixed), for models fitted by [pglmm()] and
#' [pglmm_compare()]. Among others, they make [mice::pool()] work, to combine
#' the fits of a model with several candidate phylogenies with Rubin's rules
#' (treating the trees as imputations).
#'
#' `tidy()` gives one row per fixed effect (`effect = "fixed"`), with its
#' estimate, standard error, z statistic and p-value, and one row per random
#' term (`effect = "ran_pars"`, `group` the name of the term as in
#' [VarCorr()], `term = "var"`), with its variance (on the scale of the
#' standardized covariance matrices for phylogenetic terms, see
#' `standardize_cov` of [pglmm()]). With `conf.int = TRUE`, the confidence intervals of
#' [confint.communityPGLMM()] (profile likelihood intervals for the variances,
#' which need several fits of the model).
#'
#' With `labels = "broom.mixed"`, the rows of the random terms are labeled as
#' `broom.mixed::tidy()` labels those of `lme4` fits (with its default `scales =
#' "sdcor"`): standard deviations, with `group` the grouping variable(s) of the
#' term (e.g. `"sp__"` for `(1 | sp__)`, `"sp__@site"` for `(1 | sp__@site)`, and
#' `"Residual"`), and `term` `"sd__(Intercept)"`, `"sd__x"` for a slope of `x`, or
#' `"sd__Observation"` for the residual standard deviation; their confidence
#' intervals are the square roots of those of the variances.
#'
#' For models fitted with `bayes = TRUE`, `tidy()` gives the posterior means
#' (or other summaries, see `marginal.summ` of [pglmm()]) with the posterior
#' standard deviations of the fixed effects as `std.error`, no statistic and
#' p-value, and the credible intervals with `conf.int = TRUE`. `glance()`
#' gives `logLik`, `AIC` and `BIC` for `bayes = FALSE` (see
#' [logLik.communityPGLMM()]), and for `bayes = TRUE` the marginal
#' log-likelihood of INLA as `logLik`, with `DIC` and `WAIC`.
#'
#' @param x A model fitted by [pglmm()] or [pglmm_compare()].
#' @param effects The rows to return: `"fixed"`, `"ran_pars"` (variances and
#'   correlations of the random terms), or both (default), and `"ran_vals"` (the values
#'   of [ranef()] for each level, with their conditional, or posterior, standard deviations as
#'   `std.error`, and a column `level`). For
#'   zero-inflated models, the fixed effects include the coefficients of zero
#'   inflation (logit scale; those of `ziformula`, or with `bayes = FALSE` the
#'   intercept of a constant zi), and a column `component` tells them
#'   (`"zi"`) from the others (`"cond"`), as `broom.mixed` for `glmmTMB`.
#' @param labels The labels of the random terms: `"phyr"` (variances, labeled by the
#'   names of the terms) or `"broom.mixed"` (standard deviations, labeled as
#'   `broom.mixed`, see Details).
#' @param conf.int Add confidence intervals (`conf.low`, `conf.high`)?
#' @param conf.level Their confidence level.
#' @param exponentiate Exponentiate the fixed effects and their confidence
#'   intervals (odds ratios of binomial models with the logit link, ratios of means with the
#'   log link; for zero-inflated models, also the odds ratios of the coefficients of
#'   zero inflation)? The standard errors are those of the exponentiated values (delta
#'   method), the statistics and p-values those of the coefficients, as
#'   `broom.mixed`. With `bayes = TRUE`, the exponential of the posterior mean.
#' @param ... Ignored.
#' @return A data frame.
#' @examples
#' dat <- data.frame(
#'   site = rep(rownames(comm_a), times = ncol(comm_a)),
#'   sp = rep(colnames(comm_a), each = nrow(comm_a)),
#'   freq = unlist(comm_a, use.names = FALSE)
#' )
#' dat$shade <- envi$shade[match(dat$site, envi$site)]
#' phy <- ape::keep.tip(phylotree, unique(dat$sp))
#' fit <- pglmm(freq ~ shade + (1 | sp__) + (1 | site),
#'   data = dat, cov_ranef = list(sp = phy)
#' )
#' tidy(fit)
#' glance(fit)
#' \donttest{
#' # the same model with 10 candidate trees, combined with Rubin's rules
#' if (requireNamespace("mice", quietly = TRUE)) {
#' trees <- replicate(10, ape::rcoal(length(phy$tip.label), tip.label = phy$tip.label),
#'                    simplify = FALSE)
#' fits <- lapply(trees, function(tr) {
#'   pglmm(freq ~ shade + (1 | sp__) + (1 | site), data = dat, cov_ranef = list(sp = tr))
#' })
#' summary(mice::pool(mice::as.mira(fits)))
#' }
#' }
#' @importFrom generics tidy glance
#' @method tidy communityPGLMM
#' @export
tidy.communityPGLMM <- function(x, effects = c("fixed", "ran_pars"), conf.int = FALSE,
                                conf.level = 0.95, labels = c("phyr", "broom.mixed"),
                                exponentiate = FALSE, ...) {
  effects <- match.arg(effects, c("fixed", "ran_pars", "ran_vals"), several.ok = TRUE)
  labels <- match.arg(labels)
  out <- list()
  ci <- if (conf.int) {
    confint(x, parm = c(if ("fixed" %in% effects) "fixed", if ("ran_pars" %in% effects) "random"),
            level = conf.level)
  }
  if ("fixed" %in% effects) {
    nm <- pglmm_coef_names(x)
    val <- function(z) if (is.null(z)) rep(NA_real_, length(nm)) else as.vector(z)
    f <- data.frame(effect = "fixed", group = NA_character_, term = nm,
                    estimate = as.vector(x$B), std.error = val(x$B.se),
                    statistic = val(x$B.zscore), p.value = val(x$B.pvalue),
                    stringsAsFactors = FALSE)
    if (conf.int) {
      f$conf.low <- ci[nm, 1]
      f$conf.high <- ci[nm, 2]
    }
    out$fixed <- f
    # the coefficients of zero inflation (logit scale), as broom.mixed for
    # glmmTMB: rows of the component "zi"
    zi.coefs <- pglmm_zi_coefs(x)
    if (!is.null(zi.coefs)) {
      zi.se <- sqrt(diag(zi.coefs$cov))
      # (bayes = TRUE: no tests, as for the fixed effects)
      zi.z <- if (pglmm_is_bayes(x)) rep(NA_real_, length(zi.se)) else zi.coefs$coef / zi.se
      z <- data.frame(effect = "fixed", group = NA_character_, term = names(zi.coefs$coef),
                      estimate = unname(zi.coefs$coef), std.error = unname(zi.se),
                      statistic = unname(zi.z),
                      p.value = unname(2 * stats::pnorm(-abs(zi.z))),
                      stringsAsFactors = FALSE)
      if (conf.int) {
        zi.ci <- confint(x, parm = "zi", level = conf.level)
        z$conf.low <- unname(zi.ci[, 1])
        z$conf.high <- unname(zi.ci[, 2])
      }
      out$zi <- z
    }
    if (isTRUE(exponentiate)) {
      # (as broom.mixed: the standard errors by the delta method, and the
      # statistics and p-values of the coefficients)
      out <- lapply(out, function(d) {
        d$estimate <- exp(d$estimate)
        d$std.error <- d$std.error * d$estimate
        for (v in intersect(c("conf.low", "conf.high"), names(d))) d[[v]] <- exp(d[[v]])
        d
      })
    }
  }
  if ("ran_pars" %in% effects) {
    vc <- VarCorr(x)
    r <- data.frame(effect = "ran_pars", group = rownames(vc), term = "var",
                    estimate = vc$Variance, std.error = NA_real_, statistic = NA_real_,
                    p.value = NA_real_, stringsAsFactors = FALSE)
    if (conf.int) {
      r$conf.low <- ci[rownames(vc), 1]
      r$conf.high <- ci[rownames(vc), 2]
    }
    if (labels == "broom.mixed") {
      res <- rownames(vc) == "residual"
      lhs <- vapply(rownames(vc), function(k) {
        if (k == "residual") return("Observation")
        info <- pglmm_term_info(x, k)
        lhs.k <- if (is.null(info)) sub("\\|.*$", "", k) else info$lhs
        if (lhs.k == "1") "(Intercept)" else lhs.k
      }, "")
      r$group <- ifelse(res, "Residual", sub("^[^|]*\\|", "", rownames(vc)))
      r$term <- paste0("sd__", lhs)
      r$estimate <- sqrt(r$estimate)
      if (conf.int) {
        r$conf.low <- sqrt(pmax(r$conf.low, 0))
        r$conf.high <- sqrt(pmax(r$conf.high, 0))
      }
    }
    # (the correlations of random intercepts and slopes)
    cor.values <- pglmm_cor_values(x)
    if (length(cor.values)) {
      r.cor <- r[rep(1, length(cor.values)), ]
      r.cor$group <- names(cor.values)
      r.cor$term <- "cor"
      r.cor$estimate <- unname(cor.values)
      if (conf.int) r.cor[c("conf.low", "conf.high")] <- ci[paste0(names(cor.values), ":cor"), , drop = FALSE]
      if (labels == "broom.mixed") {
        r.cor$group <- sub("^[^|]*[|]", "", names(cor.values))
        r.cor$term <- paste0("cor__(Intercept).", sub("^1[+]", "", sub("[|].*$", "", names(cor.values))))
      }
      r <- rbind(r, r.cor)
    }
    out$ran_pars <- r
  }
  if ("ran_vals" %in% effects) {
    out$ran_vals <- pglmm_tidy_ran_vals(x, conf.int, conf.level, labels)
    # (the column level, as broom.mixed: missing for the other rows)
    out <- lapply(out, function(d) {
      if (is.null(d$level)) d$level <- rep(NA_character_, nrow(d))
      d[c("effect", "group", "level", setdiff(names(d), c("effect", "group", "level")))]
    })
  }
  comp <- if (!is.null(out$zi)) rep(ifelse(names(out) == "zi", "zi", "cond"), vapply(out, nrow, 1L))
  out <- do.call(rbind, unname(out))
  if (!is.null(comp)) out <- cbind(out[1], component = comp, out[-1], stringsAsFactors = FALSE)
  rownames(out) <- NULL
  out
}

# The rows of tidy(effects = "ran_vals"): the values of ranef(), with their
# conditional (or posterior) standard deviations. Confidence intervals are estimate
# +/- z sd; credible intervals, posterior quantiles
pglmm_tidy_ran_vals <- function(x, conf.int, conf.level, labels) {
  re <- if (pglmm_is_bayes(x)) {
    structure(pglmm_ranef_bayes(x, level = conf.level), class = c("ranef.pglmm", "list"))
  } else {
    ranef(x, condVar = TRUE)
  }
  r <- as.data.frame(re)
  out <- data.frame(effect = rep("ran_vals", nrow(r)), group = if (labels == "phyr") r$component else r$grpvar,
                    level = r$grp, term = r$term, estimate = r$condval,
                    std.error = if (is.null(r$condsd)) rep(NA_real_, nrow(r)) else r$condsd,
                    statistic = rep(NA_real_, nrow(r)), p.value = rep(NA_real_, nrow(r)),
                    stringsAsFactors = FALSE)
  if (conf.int) {
    if (!is.null(r$lower)) {
      out$conf.low <- r$lower
      out$conf.high <- r$upper
    } else {
      z <- stats::qnorm((1 + conf.level) / 2)
      out$conf.low <- out$estimate - z * out$std.error
      out$conf.high <- out$estimate + z * out$std.error
    }
  }
  out
}

#' Data with the fitted values and residuals of a pglmm
#'
#' `augment()` adds the fitted values and residuals to the data of a model fitted by
#' [pglmm()] or [pglmm_compare()], or the predictions to new data, as
#' `broom.mixed::augment()` for `lme4` and `glmmTMB` models.
#'
#' @param x A model fitted by [pglmm()] or [pglmm_compare()].
#' @param data The data of the fit (one row for each observation used, e.g. to
#'   keep columns that are not in the model). By default, the variables of the model.
#' @param newdata New data to predict, instead of `data`.
#' @param type.predict Scale of `.fitted` and `.fixed`, see `type` of
#'   [predict()][predict.communityPGLMM()]: `"link"` (default, as `broom.mixed`) or
#'   `"response"`.
#' @param type.residuals Type of `.resid`, see
#'   [residuals()][residuals.communityPGLMM()] (by default, its default).
#' @param se_fit Add the standard errors of `.fitted` (`.se.fit`)?
#' @param ... Other arguments of [predict()][predict.communityPGLMM()] for
#'   `newdata`, e.g. `re.form` and `allow.new.levels`.
#' @return A data frame: the data with the columns `.fitted` (with the random
#'   effects), `.se.fit` (with `se_fit = TRUE`), and for the data of the fit, `.resid` and
#'   `.fixed` (the fitted values without the random effects).
#' @example inst/examples/pglmm-fit.R
#' @examples
#' head(augment(fit))
#' @importFrom generics augment
#' @method augment communityPGLMM
#' @export
augment.communityPGLMM <- function(x, data = NULL, newdata = NULL, type.predict = c("link", "response"),
                                   type.residuals = NULL, se_fit = FALSE, ...) {
  type.predict <- match.arg(type.predict)
  values <- function(p) as.numeric(if (is.list(p)) p$fit[, 1] else p[, 1])
  if (!is.null(newdata)) {
    p <- predict(x, newdata = newdata, type = type.predict, se.fit = se_fit, ...)
    out <- as.data.frame(newdata)
    # (the rows predicted, without those that na.action = na.omit leaves out)
    fit <- if (is.list(p) && !is.data.frame(p)) p$fit else p
    if (nrow(fit) != nrow(out)) out <- out[match(rownames(fit), rownames(out)), , drop = FALSE]
    out$.fitted <- values(p)
    if (se_fit) out$.se.fit <- as.numeric(p$se.fit)
    return(out)
  }
  x <- pglmm_na_strip(x)
  n <- nrow(x$X)
  if (is.null(data)) {
    data <- get_data.communityPGLMM(x)
    keep <- pglmm_kept_rows(x)
    if (!is.null(keep) && nrow(data) != n) data <- data[keep, , drop = FALSE]
  }
  out <- as.data.frame(data)
  if (nrow(out) != n) {
    phyr_abort("data has ", nrow(out), " rows, but the model was fitted to ", n, " observations. To predict ",
               "other data, use newdata.")
  }
  p <- predict(x, type = type.predict, se.fit = se_fit)
  out$.fitted <- values(p)
  if (se_fit) out$.se.fit <- as.numeric(p$se.fit)
  out$.resid <- as.numeric(if (is.null(type.residuals)) residuals(x) else residuals(x, type = type.residuals))
  out$.fixed <- values(predict(x, type = type.predict, re.form = NA))
  out
}

#' @importFrom generics augment
#' @export
generics::augment

#' @rdname tidy.communityPGLMM
#' @method glance communityPGLMM
#' @export
glance.communityPGLMM <- function(x, ...) {
  bayes <- pglmm_is_bayes(x)
  # (with the warning of logLik() for PQL fits)
  ll <- if (!bayes && !is.null(x$AIC)) logLik(x)
  n <- nrow(x$X)
  data.frame(
    nobs = n,
    sigma = sigma(x),
    logLik = if (!is.null(ll)) as.numeric(ll) else if (!is.null(x$logLik)) as.numeric(x$logLik) else NA_real_,
    AIC = if (is.null(ll)) NA_real_ else stats::AIC(ll),
    BIC = if (is.null(ll)) NA_real_ else stats::BIC(ll),
    DIC = if (bayes && !is.null(x$DIC)) as.numeric(x$DIC) else NA_real_,
    WAIC = if (bayes && !is.null(x$WAIC)) as.numeric(x$WAIC) else NA_real_,
    df.residual = df.residual(x),
    row.names = NULL
  )
}

#' @importFrom generics tidy
#' @export
generics::tidy

#' @importFrom generics glance
#' @export
generics::glance

#' Family of a fitted pglmm
#'
#' @inheritParams stats::family
#' @return An object of class `family` (see [stats::family()]), with the
#'   estimated dispersion parameter of the families that have one (e.g. the
#'   `theta` of negative binomial models).
#' @example inst/examples/pglmm-fit.R
#' @examples
#' family(fit)
#' @method family communityPGLMM
#'
#' @export
family.communityPGLMM <- function(object, ...) {
  spec <- pglmm_family_spec(object$family)
  if (!is.null(spec)) return(spec$glm.family(pglmm_disp_value(object, spec)))
  if (grepl("nbinomial", object$family)) return(pglmm_nb_family(object[["theta"]]))
  fam <- match.fun(object$family)
  fam()
}

#' Residual standard deviation and deviance of a communityPGLMM model
#'
#' `sigma()` gives the residual standard deviation of gaussian models, as
#' [lme4::sigma()]: the square root of `s2resid` (the posterior summary for
#' `bayes = TRUE`). For Gamma and hurdle Gamma models it is the square root of the dispersion
#' (`1 / shape`, as `sigma()` of [lme4::glmer()] and `glmmTMB`). As `sigma()` of
#' `glmmTMB`, it is the dispersion parameter `theta` of negative binomial models
#' (also zero-inflated ones), the precision parameter `phi` of beta, ordered beta
#' and beta-binomial models, and the dispersion `phi` of Tweedie models (whose
#' variance is `phi * mu^power`); 1 for binomial, ordinal and poisson models and the
#' zero-inflated versions (no dispersion parameter).
#' The probability of zero inflation `zi` is not part of `sigma()`.
#'
#' `deviance()` gives minus twice the log-likelihood (the restricted
#' log-likelihood for `REML = TRUE`) of models fitted with `bayes = FALSE`, as
#' `deviance()` of `lme4` for maximum likelihood fits; `NA` for `bayes = TRUE`.
#' For PQL fits it is that of the gaussian model of the working response, with
#' the warning of [logLik.communityPGLMM()].
#' The deviance residuals are given by [residuals.communityPGLMM()].
#'
#' @param object A model fitted by [pglmm()] or [pglmm_compare()].
#' @param ... Not used.
#' @return A number.
#' @method sigma communityPGLMM
#' @rdname sigma.communityPGLMM
#' @export
#' @examples
#' set.seed(1)
#' d <- data.frame(sp = rep(paste0("sp", 1:10), 5), site = rep(paste0("s", 1:5), each = 10))
#' d$y <- rnorm(50) + rnorm(10)[as.integer(factor(d$sp))]
#' m <- pglmm(y ~ 1 + (1 | sp) + (1 | site), data = d)
#' sigma(m)
#' deviance(m)
sigma.communityPGLMM <- function(object, ...) {
  if (identical(object$family, "gaussian")) {
    return(if (is.null(object$s2resid)) NA_real_ else sqrt(as.numeric(object$s2resid[[1]])))
  }
  if (isTRUE(object$family %in% c("Gamma", "hurdle.Gamma")) && !is.null(object$shape)) {
    return(sqrt(1 / as.numeric(object$shape)))
  }
  if (isTRUE(object$family %in% c("nbinomial", "zeroinflated.nbinomial", "zeroinflatednbinomial1")) &&
      !is.null(object$theta)) {
    return(as.numeric(object$theta[[1]]))
  }
  if (isTRUE(object$family %in% c("beta", "betabinomial", "ordbeta", "tweedie")) && !is.null(object$phi)) {
    return(as.numeric(object$phi[[1]]))
  }
  if (isTRUE(object$family %in% c("binomial", "ordinal", "poisson", "zeroinflated.poisson",
                                  "zeroinflatedpoisson1", "zeroinflated.binomial",
                                  "zeroinflatedbinomial1"))) {
    return(1)
  }
  NA_real_
}

#' @method deviance communityPGLMM
#' @rdname sigma.communityPGLMM
#' @export
deviance.communityPGLMM <- function(object, ...) {
  if (pglmm_is_bayes(object) || is.null(object$logLik)) return(NA_real_)
  if (pglmm_is_pql(object)) {
    phyr_warn("The deviance of PQL fits is that of the gaussian model of the working response: ",
              "it cannot be used to compare models. Fit the models with method = \"Laplace\" for that.")
  }
  -2 * as.numeric(object$logLik)
}

#' Number of observations of a fitted pglmm
#'
#' @inheritParams stats::nobs
#' @return The number of observations used to fit the model (an integer).
#' @example inst/examples/pglmm-fit.R
#' @examples
#' nobs(fit)
#' @method nobs communityPGLMM
#' @export
nobs.communityPGLMM <- function(object, use.fallback = FALSE, ...) {
  if (!is.null(object$X)) nrow(object$X) else nrow(object$data)
}

#' Log-likelihood of a communityPGLMM Model
#'
#' The log-likelihood of a model fitted with `bayes = FALSE` (the restricted
#' log-likelihood if `REML = TRUE`), with the number of parameters as attribute
#' `df`, so that [stats::AIC()] gives `x$AIC`. For the families other than
#' gaussian, it is the approximate log-likelihood calculated by [pglmm()]: with
#' `method = "Laplace"` (the default), the Laplace approximation of the marginal
#' log-likelihood (the same as `lme4::glmer()` and `glmmTMB()` with
#' `REML = FALSE`), and `df` is the number of fixed effects, variances and
#' dispersion parameters (`theta`, `shape`, `phi`, `zi`); with
#' `method = "PQL"` (binomial and poisson models), the log-likelihood of the gaussian model of the working
#' response, which is not comparable with that of other software nor between
#' models (a warning is given; [anova()] refuses PQL fits). The number of
#' observations is attribute `nobs`, so that [stats::BIC()] gives `x$BIC`.
#' For models fitted with `bayes = TRUE` it is an error: the marginal
#' log-likelihood of INLA is `x$logLik`, and the DIC and WAIC are `x$DIC` and
#' `x$WAIC`.
#'
#' @param object A fitted model with class communityPGLMM.
#' @param ... Additional arguments, currently ignored.
#' @return An object of class `logLik`.
#' @example inst/examples/pglmm-fit.R
#' @examples
#' logLik(fit)
#' @method logLik communityPGLMM
#' @export
logLik.communityPGLMM <- function(object, ...) {
  ll <- pglmm_logLik(object)
  if (pglmm_is_pql(object)) {
    phyr_warn("The log-likelihood of PQL fits is that of the gaussian model of the working ",
              "response: it cannot be used to compare models (AIC(), BIC(), likelihood ratio ",
              "tests). Fit the models with method = \"Laplace\" for that.")
  }
  ll
}

# logLik() without the warning for PQL fits (for the number of parameters)
pglmm_logLik <- function(object) {
  if (pglmm_is_bayes(object)) {
    phyr_abort("logLik() is not available for models fitted with bayes = TRUE; ",
               "the marginal log-likelihood of INLA is in $logLik, and DIC and WAIC in $DIC and $WAIC.")
  }
  if (is.null(object$logLik) || is.null(object$AIC)) {
    phyr_abort("The fitted model does not have a log-likelihood.")
  }
  ll <- as.numeric(object$logLik)
  # the number of parameters (from AIC for fits of older versions of phyr)
  n.par <- if (!is.null(object$df)) object$df else round((as.numeric(object$AIC) + 2 * ll) / 2)
  structure(ll, df = as.numeric(n.par), nobs = nobs(object), class = "logLik")
}

#' AIC and BIC of communityPGLMM models
#'
#' The AIC and BIC of one model, or a table of those of several models, as
#' [stats::AIC()] and [stats::BIC()]. Those of models fitted by REML
#' (`REML = TRUE`) can only be compared between models with the same fixed
#' effects, all fitted by REML: with several models, a warning is given when
#' their fixed effects differ, or when others are fitted by maximum likelihood
#' (`REML = FALSE`, the default). Fit the models by maximum likelihood then,
#' e.g. `update(fit, REML = FALSE)`; [anova()] does it itself. There is no
#' warning when the AIC of each model is computed with its own call, e.g.
#' `AIC(fit1) - AIC(fit2)`, or by other packages.
#'
#' @param object A model fitted by [pglmm()] or [pglmm_compare()] with
#'   `bayes = FALSE`.
#' @param ... Other models fitted to the same data.
#' @param k The weight of the number of parameters (2 for AIC).
#' @return With one model, its AIC or BIC; with several, a data frame with the
#'   number of parameters (`df`) and the AIC or BIC of each.
#' @example inst/examples/pglmm-fit.R
#' @examples
#' fit0 <- pglmm(freq ~ shade + (1 | sp) + (1 | site), data = dat)
#' AIC(fit0, fit)
#' BIC(fit0, fit)
#' @method AIC communityPGLMM
#' @export
AIC.communityPGLMM <- function(object, ..., k = 2) {
  pglmm_warn_reml("AIC", list(object, ...))
  NextMethod()
}

#' @rdname AIC.communityPGLMM
#' @method BIC communityPGLMM
#' @export
BIC.communityPGLMM <- function(object, ...) {
  pglmm_warn_reml("BIC", list(object, ...))
  NextMethod()
}

# Warns when the AIC or BIC (criterion) of several models cannot be compared
# because of REML; models of other packages are not checked
pglmm_warn_reml <- function(criterion, mods) {
  mods <- mods[vapply(mods, inherits, TRUE, "communityPGLMM")]
  # (models with bayes = TRUE have no AIC: an error of logLik())
  if (length(mods) < 2 || any(vapply(mods, pglmm_is_bayes, TRUE))) return(invisible())
  problem <- pglmm_reml_problem(mods)
  if (!is.null(problem)) {
    phyr_warn(problem, " are not comparable, nor are their ", criterion, ". Fit the models by maximum likelihood ",
              "to compare them, e.g. update(fit, REML = FALSE).")
  }
  invisible()
}

#' AIC of a communityPGLMM model for drop1() and step()
#'
#' `extractAIC()` gives the number of parameters and the AIC of a model fitted
#' by maximum likelihood (`REML = FALSE`) with `method = "Laplace"` (the
#' defaults), so that [stats::drop1()] and [stats::step()] can compare models
#' with different fixed effects. Restricted likelihoods (`REML = TRUE`)
#' of models with different fixed effects cannot be
#' compared, nor can the log-likelihoods of PQL fits: these fits, and those
#' with `bayes = TRUE`, are an error. Refit REML fits by maximum likelihood to
#' use these functions, e.g. `fit <- update(fit, REML = FALSE)`.
#'
#' @param fit A model fitted by [pglmm()] or [pglmm_compare()].
#' @param scale Not used.
#' @param k The weight of the number of parameters (2 for AIC, `log(nobs)` for
#'   BIC).
#' @param ... Not used.
#' @return The number of parameters and the AIC (or the criterion of `k`).
#' @example inst/examples/pglmm-fit.R
#' @examples
#' extractAIC(fit)
#' AIC(fit)
#' drop1(fit)
#' @method extractAIC communityPGLMM
#' @export
extractAIC.communityPGLMM <- function(fit, scale = 0, k = 2, ...) {
  if (pglmm_is_bayes(fit)) {
    phyr_abort("extractAIC() (drop1(), step()) is for models fitted by maximum likelihood ",
               "(bayes = FALSE); models fitted with bayes = TRUE have the DIC and WAIC (calc.DIC, ",
               "calc.WAIC).")
  }
  if (isTRUE(fit$REML)) {
    phyr_abort("The model was fitted by REML (REML = TRUE), whose ",
               "log-likelihoods cannot be compared between models with different fixed effects. To use ",
               "extractAIC(), drop1() or step(), refit it by maximum likelihood, e.g. ",
               "fit <- update(fit, REML = FALSE).")
  }
  if (pglmm_is_pql(fit)) {
    phyr_abort("extractAIC() (drop1(), step()) needs models fitted with method = \"Laplace\": the ",
               "log-likelihood of PQL is that of the working gaussian model.")
  }
  ll <- pglmm_logLik(fit)
  n.par <- attr(ll, "df")
  c(n.par, -2 * as.numeric(ll) + k * n.par)
}

#' Prior weights of a communityPGLMM model
#'
#' The prior weights of the fit (`weights` of [pglmm()]; for binomial
#' models, the numbers of trials, also of `cbind(successes, failures)`, as
#' [glm()] and `lme4`), one per observation used, and 1 for all observations
#' of a fit without weights. With `na.action = na.exclude`, `NA` for the rows
#' with missing values (as [fitted()]).
#'
#' @param object A model fitted by [pglmm()] or [pglmm_compare()].
#' @param ... Not used.
#' @return A numeric vector.
#' @example inst/examples/pglmm-fit.R
#' @examples
#' head(weights(fit))
#' @method weights communityPGLMM
#' @export
weights.communityPGLMM <- function(object, ...) {
  w <- if (pglmm_trials_family(object$family)) {
    rep_len(as.numeric(pglmm_binomial_size(object)), nobs(object))
  } else if (is.null(object$prior.weights)) {
    rep(1, nobs(object))
  } else {
    as.vector(object$prior.weights)
  }
  if (pglmm_na_pad(object)) w <- pglmm_napad(object, w)
  w
}

#' Extracting the Model Frame from a communityPGLMM Model
#' object
#'
#' @inheritParams stats::model.frame
#' @return A data frame with the variables of the fixed-effects formula.
#' @example inst/examples/pglmm-fit.R
#' @examples
#' head(model.frame(fit))
#' @method model.frame communityPGLMM
#'
#' @export
model.frame.communityPGLMM <- function(formula, ...) {
  model.frame(formula$formula, formula$data)
}

# Models compared by anova() and pglmm_boot_LRT() must be fitted to the same
# data: the same observations, with the same response, numbers of trials, prior
# weights and sampling variances (whose likelihoods are otherwise not those of the
# same data). Binomial responses are compared as numbers of successes and of
# trials, so that cbind(successes, failures) and proportions with weights are the same.
pglmm_check_same_data <- function(mods) {
  one <- mods[[1]]
  n <- nrow(one$X)
  # (equal up to the rounding errors of e.g. proportion * trials: counts are
  # then the same)
  same <- function(a, b) {
    a <- as.numeric(a)
    b <- as.numeric(b)
    length(a) == length(b) && !anyNA(a) && !anyNA(b) && all(abs(a - b) <= 1e-12 * pmax(abs(a), abs(b)))
  }
  value <- function(x, none) if (is.null(x)) rep(none, n) else rep_len(as.numeric(x), n)
  # positions, in the data given, of the rows that were not used
  omitted <- function(m) sort(as.integer(m$na.action))
  n.given <- function(m) nrow(m$X) + length(m$na.action)
  for (m in mods[-1]) {
    different <- if (nrow(m$X) != n) {
      "observations"
    } else if (n.given(m) == n.given(one) && !identical(omitted(m), omitted(one))) {
      "observations (other rows have missing values)"
    } else if (!same(m$Y, one$Y)) {
      "response"
    } else if (pglmm_trials_family(m$family) != pglmm_trials_family(one$family)) {
      NULL # (other families: an error of anova())
    } else if (pglmm_trials_family(m$family)) {
      if (!same(value(pglmm_binomial_size(m), 1), value(pglmm_binomial_size(one), 1))) "numbers of trials"
    } else if (!same(value(m$prior.weights, 1), value(one$prior.weights, 1))) {
      "weights"
    } else if (!same(value(m$samp_var, 0), value(one$samp_var, 0))) {
      "sampling variances (samp_var)"
    }
    if (!is.null(different)) {
      phyr_abort("The models must be fitted to the same data (the same response and observations): they have different ",
                 different, ".")
    }
  }
  invisible(NULL)
}

# Fixed and random effects of fitted models: fixef(), ranef(), VarCorr() ----

#' Extract the fixed-effects estimates
#'
#' Extract the estimates of the fixed-effects parameters from a fitted model:
#' with their standard errors, Z scores and p-values (`bayes = FALSE`), or
#' with their posterior standard deviations and 95% credible intervals
#' (`bayes = TRUE`).
#'
#' @name fixef
#' @title Extract fixed-effects estimates
#' @aliases fixef fixed.effects fixef.communityPGLMM
#' @docType methods
#' @param object A fitted model with class communityPGLMM.
#' @param ... Ignored.
#' @return A data frame with one row per fixed effect. For `bayes = FALSE`,
#'   the columns `Value` (estimate), `Std.Error`, `Zscore` and `Pvalue` (Wald
#'   test); for `bayes = TRUE`, `Value` (posterior summary, see `marginal.summ`
#'   of [pglmm()]), `Std.Error` (posterior standard deviation), and `lower.CI`
#'   and `upper.CI` (95% credible interval).
#' @importFrom nlme fixef
#' @example inst/examples/pglmm-fit.R
#' @examples
#' fixef(fit)
#' @export fixef
#' @method fixef communityPGLMM
#' @export
fixef.communityPGLMM <- function(object, ...) {
  if (pglmm_is_bayes(object)) {
    # (B.se: the posterior standard deviations, NULL for fits of phyr 1.9.7
    # or earlier)
    se <- if (is.null(object$B.se)) NA_real_ else as.vector(object$B.se)
    coef.table <- data.frame(
      Value = as.vector(object$B), Std.Error = se, lower.CI = object$B.ci[, 1],
      upper.CI = object$B.ci[, 2], row.names = pglmm_coef_names(object)
    )
  } else {
    coef.table <- data.frame(
      Value = object$B, Std.Error = object$B.se,
      Zscore = object$B.zscore, Pvalue = object$B.pvalue
    )
  }

  coef.table
}


#' Extract group-level estimates of random effects
#'
#' Extract the estimates of each level of each random term (e.g. one value per
#' species for `(1 | sp)`) from a fitted model, similar to `lme4::ranef()`.
#' To get the variances of the random terms, use [VarCorr()].
#'
#' For models fitted by maximum likelihood (`bayes = FALSE`), the estimates are
#' the conditional modes (BLUPs) of the random effects given the data and the
#' estimated parameters, \eqn{\hat{u}_k = \sigma_k^2 C_k Z_k' V^{-1} (y - X\beta)}.
#' For binomial and poisson models fitted with `method = "PQL"`,
#' they are the conditional modes of the penalized quasi-likelihood (PQL) fit,
#' calculated with the working response; they will be close to, but not the
#' same as, the estimates from models fitted with a Laplace approximation (e.g.
#' `lme4::glmer()`, `glmmTMB::glmmTMB()`). With `method = "Laplace"`, they are
#' the conditional modes of the Laplace approximation (the same as those of
#' `glmer()` and `glmmTMB()`), and their conditional standard deviations are from
#' its Hessian.
#' For Bayesian models (`bayes = TRUE`), the estimates are summaries of the
#' posterior marginal distributions of the latent random effects.
#'
#' All estimates are on the scale of the linear predictor. They do not depend on
#' the standardization of the covariance matrices (`standardize_cov` of
#' [pglmm()]), because the estimated variance of the random term absorbs it.
#'
#' A phylogenetic term such as `(1 | sp__)` is fitted as two random terms (see
#' [pglmm()]): a non-phylogenetic one (`1|sp`) and a phylogenetic one (`1|sp__`).
#' They are reported separately; their sum is the total effect of a species.
#'
#' Nested terms such as `(1 | sp__@site)` have one value for every combination
#' of the two grouping variables that was observed in the data. Only the levels
#' that appear in the data have an estimate (e.g. not the species that are in
#' the phylogeny but not in the data). Note that the levels are in the order of
#' their first appearance in the data, not sorted alphabetically as in `lme4`.
#'
#' @name ranef
#' @title Extract group-level estimates of random effects
#' @aliases ranef random.effects ranef.communityPGLMM
#' @docType methods
#' @param object A fitted model with class communityPGLMM.
#' @param condVar Whether to also return the standard errors of the estimates
#'   (column `se`). With `TRUE`, they include the uncertainty of the estimated fixed effects
#'   and variances of the random terms, as those of `glmmTMB::ranef(condVar = TRUE)`; with
#'   `"given"`, they are the conditional standard deviations given these estimates, as in
#'   `lme4`, which are smaller. Only used when `bayes = FALSE`. This
#'   needs more computation than the estimates themselves for large data sets.
#'   Default is `FALSE`.
#' @param ... Ignored.
#' @return A named list (of class `ranef.pglmm`) with one data frame for each
#'   random term, in the same order as the random terms of the model. Each data frame has one row per
#'   level, with one or two columns to identify the level (named after the
#'   grouping variables), and a column `estimate`. For `bayes = FALSE` and
#'   `condVar = TRUE`, there is also a column `se`. For `bayes = TRUE`, there
#'   are also columns `sd`, `lower` and `upper` (posterior standard deviation
#'   and 95% credible interval). `as.data.frame()` gives them in one data frame
#'   (see Details).
#' @seealso [VarCorr()] for the variances of random terms.
#' @examples
#' # community data: abundance of each species at each site
#' dat <- data.frame(
#'   site = rep(rownames(comm_a), times = ncol(comm_a)),
#'   sp = rep(colnames(comm_a), each = nrow(comm_a)),
#'   freq = unlist(comm_a, use.names = FALSE)
#' )
#' dat$shade <- envi$shade[match(dat$site, envi$site)]
#' phy <- ape::keep.tip(phylotree, unique(dat$sp))
#' fit <- pglmm(freq ~ shade + (1 | sp__) + (1 | site),
#'   data = dat, cov_ranef = list(sp = phy)
#' )
#'
#' # one data frame for each random term; (1 | sp__) is fitted as two terms
#' re <- ranef(fit)
#' names(re)
#' re
#' head(re[["1|sp__"]])
#'
#' # total effect of each species: non-phylogenetic plus phylogenetic
#' data.frame(
#'   sp = re[["1|sp"]]$sp,
#'   estimate = re[["1|sp"]]$estimate + re[["1|sp__"]]$estimate
#' )
#'
#' # with conditional standard deviations of the estimates
#' head(ranef(fit, condVar = TRUE)[["1|sp__"]])
#'
#' # variances of the random terms
#' VarCorr(fit)
#' @importFrom nlme ranef
#' @export ranef
#' @method ranef communityPGLMM
#' @export
ranef.communityPGLMM <- function(object, condVar = FALSE, ...) {
  if (pglmm_is_bayes(object)) {
    out <- pglmm_ranef_bayes(object)
  } else {
    if (!isTRUE(condVar) && !isFALSE(condVar) && !identical(condVar, "given")) {
      phyr_abort("condVar should be TRUE, FALSE or \"given\" (given the fixed effects and variances).")
    }
    out <- pglmm_cond_modes(object, condVar = !isFALSE(condVar))
    if (isTRUE(condVar)) out <- pglmm_ranef_add_par(object, out)
  }
  class(out) <- c("ranef.pglmm", "list")
  out
}

#' @rdname ranef
#' @param x Output of `ranef()`.
#' @param n Number of rows to print for each random term.
#' @method print ranef.pglmm
#' @export
print.ranef.pglmm <- function(x, n = 10L, ...) {
  for (i in seq_along(x)) {
    cat("$`", names(x)[i], "`\n", sep = "")
    print(x[[i]][seq_len(min(n, nrow(x[[i]]))), , drop = FALSE], ...)
    if (nrow(x[[i]]) > n) cat("# ...", nrow(x[[i]]) - n, "more rows\n")
    cat("\n")
  }
  invisible(x)
}

#' @rdname ranef
#' @param row.names,optional Ignored (for compatibility with the generic).
#' @details `as.data.frame()` of the output of `ranef()` gives one long data
#'   frame for all the random terms, as `as.data.frame()` of `lme4::ranef()`,
#'   with the columns `component` (the name of the random term, as in
#'   `names(ranef(fit))`, e.g. `"1|sp__"`), `grpvar` (its grouping variables,
#'   e.g. `"sp__"`, `"sp"` or `"sp__@site"`, so that the phylogenetic and
#'   non-phylogenetic terms of a species can be told apart), `term` (the
#'   covariate of the term: `"(Intercept)"`, or e.g. `"x"` for `(0 + x | sp)`;
#'   `NA` for `random.effects` lists), `grp` (the level, with the levels of
#'   the two grouping variables of nested terms joined by `":"`, e.g.
#'   `"t1:s1"`, as in `lme4`), `condval` (the estimate) and, when available,
#'   `condsd` (the conditional standard deviation of `condVar = TRUE`, or the
#'   posterior standard deviation of `bayes = TRUE`); for `bayes = TRUE`, also
#'   `lower` and `upper` (95% credible interval).
#' @examples
#'
#' # all the random terms in one data frame, as lme4
#' head(as.data.frame(ranef(fit, condVar = TRUE)))
#' @method as.data.frame ranef.pglmm
#' @export
as.data.frame.ranef.pglmm <- function(x, row.names = NULL, optional = FALSE, ...) {
  out <- lapply(seq_along(x), function(i) {
    d <- x[[i]]
    nm <- names(x)[i]
    n.lab <- match("estimate", names(d)) - 1L
    if (is.na(n.lab)) phyr_abort("ranef() output without estimates.")
    label.cols <- d[, seq_len(n.lab), drop = FALSE]
    grp <- if (n.lab == 1) as.character(label.cols[[1]]) else do.call(paste, c(lapply(label.cols, as.character), sep = ":"))
    # (the names of the terms of the formula are "lhs|group"; those of
    # random.effects lists have no covariate)
    bar <- grepl("|", nm, fixed = TRUE)
    grpvar <- if (bar) trimws(sub("^[^|]*[|]", "", nm)) else nm
    lhs <- if (bar) trimws(sub("[|].*$", "", nm)) else NA_character_
    term <- if (identical(lhs, "1")) "(Intercept)" else lhs
    res <- data.frame(component = rep(nm, nrow(d)), grpvar = rep(grpvar, nrow(d)),
                      term = rep(term, nrow(d)), grp = grp, condval = d$estimate,
                      stringsAsFactors = FALSE)
    sdcol <- intersect(c("se", "sd"), names(d))
    if (length(sdcol)) res$condsd <- d[[sdcol[1]]]
    if (all(c("lower", "upper") %in% names(d))) {
      res$lower <- d$lower
      res$upper <- d$upper
    }
    res
  })
  # (condsd of some terms only: NA for the others)
  cols <- unique(unlist(lapply(out, names)))
  out <- lapply(out, function(d) {
    for (v in setdiff(cols, names(d))) d[[v]] <- NA_real_
    d[cols]
  })
  out <- if (length(out)) do.call(rbind, out) else
    data.frame(component = character(0), grpvar = character(0), term = character(0),
               grp = character(0), condval = numeric(0), stringsAsFactors = FALSE)
  rownames(out) <- NULL
  out
}

# names of the random terms of a fitted model, by position in random.effects
re_term_names <- function(object) {
  re <- object$random.effects
  if (!is.null(names(re))) {
    return(names(re))
  }
  re.len <- vapply(re, length, 1L)
  out <- character(length(re))
  is.nonnested <- re.len == 3
  out[is.nonnested] <- paste("non-nested", seq_len(sum(is.nonnested)))
  out[!is.nonnested] <- paste("nested", seq_len(sum(!is.nonnested)))
  out
}

# A random term of a fitted model: its grouping variables (group, without
# "__"), covariate (lhs, "1" for intercepts) and whether each grouping variable
# has a phylogeny (phy), from the terms of pglmm_parse_re() stored in the model
# (re_terms), with the repulsion of each grouping variable (repulsion, nested
# terms; FALSE otherwise); from the name of the term for models without them
# (fitted before phyr 1.5.0). NULL if unknown (e.g. random.effects given by the
# user).
pglmm_term_info <- function(object, term_name) {
  term.info <- object$re_terms[[term_name]]
  if (!is.null(term.info)) {
    out <- term.info[c("group", "lhs", "phy", "nested")]
    out$repulsion <- if (is.null(term.info$repulsion)) rep(FALSE, length(term.info$group)) else term.info$repulsion
    return(out)
  }
  groups <- re_group_vars(term_name)
  if (is.null(groups)) return(NULL)
  group.parts <- strsplit(sub("^[^|]*[|]", "", term_name), "@", fixed = TRUE)[[1]]
  list(group = groups, lhs = trimws(sub("[|].*$", "", term_name)),
       phy = grepl("__$", trimws(group.parts)), nested = length(groups) == 2,
       repulsion = rep(FALSE, length(groups)))
}

# Labels of the rows of a random term with one value per observation (nested
# terms of the dense code, or (1 | sp__) of pglmm_compare()): the grouping
# variables of the term in the rows of the data used for the fit, from the
# terms stored in the model; otherwise from the row names of its matrix
# (labels, see re_obs_labels()). obs: the names of the observations.
pglmm_obs_labels <- function(object, term_name, labels, obs) {
  term.info <- object$re_terms[[term_name]]
  keep <- pglmm_kept_rows(object)
  if (!is.null(term.info) && !is.null(keep) && length(keep) == length(obs) && !anyDuplicated(term.info$group) &&
      all(term.info$group %in% names(object$data))) {
    d <- as.data.frame(lapply(term.info$group, function(g) as.character(object$data[[g]][keep])),
                       stringsAsFactors = FALSE)
    names(d) <- term.info$group
    return(d)
  }
  re_obs_labels(labels, term_name, obs)
}

# names of the grouping variables of a random term, from its name,
# e.g. "1|sp__@site" gives c("sp", "site"); NULL if the name has no such info.
re_group_vars <- function(term_name) {
  if (is.null(term_name) || is.na(term_name) || !grepl("|", term_name, fixed = TRUE)) {
    return(NULL)
  }
  group.parts <- sub("^[^|]*[|]", "", term_name)
  group.parts <- trimws(strsplit(group.parts, "@", fixed = TRUE)[[1]])
  gsub("__$", "", group.parts)
}

# data frame to identify the rows of a random term with one value per observation.
# labels are the dimnames set by prep_dat_pglmm(), i.e. "B___A" for a term "1|A@B".
re_obs_labels <- function(labels, term_name, obs) {
  groups <- re_group_vars(term_name)
  if (!is.null(labels) && length(groups) == 2 && groups[1] != groups[2]) {
    parts <- strsplit(labels, "___", fixed = TRUE)
    if (all(lengths(parts) == 2)) {
      out <- data.frame(
        vapply(parts, `[`, "", 2), vapply(parts, `[`, "", 1),
        stringsAsFactors = FALSE
      )
      names(out) <- groups
      return(out)
    }
  }
  if (!is.null(labels)) {
    out <- data.frame(level = labels, stringsAsFactors = FALSE)
    # a phylogenetic term without its non-phylogenetic partner (pglmm_compare()),
    # e.g. "1|sp__": the labels are the levels of sp
    if (length(groups) == 1 && grepl("__$", term_name) && groups != "obs") names(out) <- groups
    return(out)
  }
  data.frame(obs = obs, stringsAsFactors = FALSE)
}

# rows of object$data that were used to fit the model (rows with NA in
# predictors are dropped by get_design_matrix()); NULL if it cannot be determined.
pglmm_kept_rows <- function(object) {
  n <- nrow(object$X)
  n.data <- nrow(object$data)
  if (is.null(n.data) || n.data == n) {
    return(seq_len(n))
  }
  keep <- match(rownames(object$X), rownames(object$data))
  if (length(keep) != n || anyNA(keep)) {
    return(NULL)
  }
  keep
}

# drop the rows that have the same labels as an earlier row, if their values
# are the same too (repeated observations of the same combination of levels).
re_drop_repeated <- function(d, n_label_cols) {
  dup <- duplicated(d[, seq_len(n_label_cols), drop = FALSE])
  if (!any(dup)) {
    return(d)
  }
  key <- do.call(paste, c(d[, seq_len(n_label_cols), drop = FALSE], sep = "\r"))
  first <- match(key, key)
  vals <- as.matrix(d[, -seq_len(n_label_cols), drop = FALSE])
  if (isTRUE(all.equal(vals, vals[first, , drop = FALSE], check.attributes = FALSE))) {
    d <- d[!dup, , drop = FALSE]
    rownames(d) <- NULL
  }
  d
}

# Conditional modes (BLUPs) of the random effects of a model fitted by maximum
# likelihood. With V the marginal covariance matrix of the (working) response,
# H the (working) residuals, and G_k = s2_k * C_k the covariance matrix of the
# random effects u_k of term k, u_k = G_k Z_k' V^-1 H and
# var(u_k | y) = G_k - G_k Z_k' V^-1 Z_k G_k.
pglmm_cond_modes <- function(object, condVar = FALSE) {
  if (!is.null(object$sparse)) {
    return(pglmm_cond_modes_sparse(object, condVar = condVar))
  }
  re <- object$random.effects
  if (is.null(object$H) || !length(re)) {
    phyr_abort("The fitted model does not have the information needed to estimate random effects.")
  }
  re.len <- vapply(re, length, 1L)
  i.nn <- which(re.len == 3) # non-nested terms, in the order of object$s2r and St
  i.ne <- which(re.len %in% c(1, 2, 4)) # nested terms, in the order of object$s2n and nested
  s2r <- as.numeric(object$s2r)
  s2n <- as.numeric(object$s2n)
  if (length(i.nn) != length(s2r) || length(i.ne) != length(s2n) ||
    length(i.ne) != length(object$nested)) {
    phyr_abort("The random terms of the fitted model do not match its variance estimates.")
  }
  term.names <- re_term_names(object)
  n <- length(object$H)
  iV.factors <- if (is.null(object$iV)) pglmm_iV_object_factors(object) else NULL
  iVH <- as.vector(pglmm_iV_mult(object, as.vector(object$H), iV.factors))
  ZiVZt <- NULL
  obs <- rownames(object$X)
  if (is.null(obs)) obs <- seq_len(n)

  out <- vector("list", length(re))
  names(out) <- term.names

  for (k in seq_along(i.nn)) {
    i <- i.nn[k]
    re.i <- re[[i]]
    rows <- which(as.vector(object$St[k, ]) != 0)
    # rows of Zt are chol(C_k) %*% t(Z_k), thus GZt is G_k %*% t(Z_k)
    groups <- gsub("__$", "", names(re.i)[2])
    if (!length(groups) || is.na(groups) || groups == "") groups <- "level"
    d <- data.frame(levels(re.i[[2]]), stringsAsFactors = FALSE)
    names(d) <- groups
    d$estimate <- s2r[k] * as.vector(crossprod(
      chol(as.matrix(re.i[[3]])), as.vector(object$Zt[rows, , drop = FALSE] %*% iVH)
    ))
    if (condVar) {
      # diag(G Z' iV Z G), with G Z' = s2 R' Zt_k and R = chol(C_k)
      if (is.null(ZiVZt)) ZiVZt <- pglmm_ZiVZt(object, iV.factors)
      chol.cov <- t(chol(as.matrix(re.i[[3]])))
      v <- s2r[k] * diag(as.matrix(re.i[[3]])) - s2r[k]^2 * rowSums((chol.cov %*% ZiVZt[rows, rows, drop = FALSE]) * chol.cov)
      d$se <- sqrt(pmax(v, 0))
    }
    out[[i]] <- d
  }

  for (j in seq_along(i.ne)) {
    i <- i.ne[j]
    re.i <- re[[i]]
    N <- object$nested[[j]]
    if (re.len[i] == 4) { # list(1, sp, covar, site)
      keep <- pglmm_kept_rows(object)
      groups <- names(re.i)[c(2, 4)]
      if (is.null(groups) || anyNA(groups) || any(groups == "")) groups <- re_group_vars(term.names[i])
      if (length(groups) != 2 || groups[1] == groups[2]) groups <- c("group1", "group2")
      if (is.null(keep) || length(re.i[[2]]) < max(keep)) {
        d <- data.frame(obs = obs, stringsAsFactors = FALSE)
      } else {
        d <- data.frame(as.character(re.i[[2]])[keep], as.character(re.i[[4]])[keep],
          stringsAsFactors = FALSE
        )
        names(d) <- gsub("__$", "", groups)
      }
    } else {
      d <- pglmm_obs_labels(object, term.names[i], rownames(N), obs)
    }
    n.lab <- ncol(d)
    # the covariance matrix of the values (slopes: list(covariate, V)), and with the
    # linear predictor
    V.dense <- as.matrix(if (re.len[i] == 2) re.i[[2]] else N)
    N.dense <- if (re.len[i] == 2) V.dense * rep(rep_len(as.numeric(re.i[[1]]), n), each = n) else V.dense
    d$estimate <- s2n[j] * as.vector(N.dense %*% iVH)
    if (condVar) {
      v <- s2n[j] * diag(V.dense) - s2n[j]^2 * rowSums(t(pglmm_iV_mult(object, t(N.dense), iV.factors)) * N.dense)
      d$se <- sqrt(pmax(v, 0))
    }
    if (names(d)[1] != "obs") d <- re_drop_repeated(d, n.lab)
    out[[i]] <- d
  }

  out
}

#' Extract the variances of random terms
#'
#' Extract the estimated variances (and standard deviations) of the random
#' terms from a fitted model. For Bayesian models, the credible intervals of
#' the variances are also returned. Use [ranef()] to get the estimates for each
#' level of the random terms.
#'
#' Before version 1.5.0, this table was returned by `ranef()`.
#'
#' The variances are the elements `s2r`, `s2n` and `s2resid` of the fitted
#' model. The variance of a term with a covariance matrix (e.g. a phylogenetic
#' term such as `1|sp__`) is on the scale of that matrix after its
#' standardization (`standardize_cov` of [pglmm()]). With the default,
#' `standardize_cov = "diag"`, the matrix has a mean diagonal of one (for an
#' ultrametric phylogeny, it is its correlation matrix), so the variance is that
#' of an average level: it can be compared directly with the variances of terms
#' without a covariance matrix (e.g. `1|sp`), with the residual variance, and
#' with the variances reported by software given a phylogenetic correlation
#' matrix (e.g. glmmTMB, brms, MCMCglmm). With `standardize_cov = "det"` (the
#' default before phyr 1.9.7) or `"none"`, it is not: multiply the variances by
#' `scale_factors` of the fitted model first (see "Extracting the variances of
#' random terms" in the Details of [pglmm()]).
#'
#' @name VarCorr
#' @title Extract variances of random terms
#' @aliases VarCorr VarCorr.communityPGLMM
#' @docType methods
#' @param x A fitted model with class communityPGLMM.
#' @param sigma Ignored.
#' @param ... Ignored.
#' @return A data frame with one row for each random term (and the residual
#'   for gaussian models), with columns `Variance` and `Std.Dev`, and for
#'   `bayes = TRUE`, `lower.CI` and `upper.CI` (95% credible interval of the
#'   variance). With correlated random intercepts and slopes, `(1 + x | sp)`, the
#'   column `Corr` has the correlation of each slope with its intercept (`NA` for
#'   the other terms, and when one of the two variances is zero). The dispersion parameters of the other families are not
#'   included (see `theta`, `shape`, `phi` and `zi` of the fitted model, and
#'   [sigma.communityPGLMM()]).
#' @seealso [ranef()] for the estimates of each level of the random terms.
#' @examples
#' # community data: abundance of each species at each site
#' dat <- data.frame(
#'   site = rep(rownames(comm_a), times = ncol(comm_a)),
#'   sp = rep(colnames(comm_a), each = nrow(comm_a)),
#'   freq = unlist(comm_a, use.names = FALSE)
#' )
#' dat$shade <- envi$shade[match(dat$site, envi$site)]
#' phy <- ape::keep.tip(phylotree, unique(dat$sp))
#' fit <- pglmm(freq ~ shade + (1 | sp__) + (1 | site),
#'   data = dat, cov_ranef = list(sp = phy)
#' )
#'
#' v <- VarCorr(fit)
#' v
#' # proportion of the variance among species that is phylogenetic
#' v_sp <- v[c("1|sp", "1|sp__"), "Variance"]
#' v_sp[2] / sum(v_sp)
#' # with standardize_cov = "det" (the default before phyr 1.9.7), the variance
#' # of 1|sp__ is on another scale: multiply it by its scale factor first
#' fit_det <- update(fit, standardize_cov = "det")
#' fit_det$scale_factors
#' VarCorr(fit_det)[c("1|sp", "1|sp__"), "Variance"] * fit_det$scale_factors[c("1|sp", "1|sp__")]
#' @importFrom nlme VarCorr
#' @export VarCorr
#' @method VarCorr communityPGLMM
#' @export
VarCorr.communityPGLMM <- function(x, sigma = 1, ...) {
  object <- x
  w <- data.frame(Variance = c(object$s2r, object$s2n, object$s2resid))
  w$Std.Dev <- sqrt(w$Variance)

  if (pglmm_is_bayes(object)) {
    w$lower.CI <- c(object$s2r.ci[, 1], object$s2n.ci[, 1], object$s2resid.ci[, 1])
    w$upper.CI <- c(object$s2r.ci[, 2], object$s2n.ci[, 2], object$s2resid.ci[, 2])
  }

  random.effects <- object$random.effects
  if (!is.null(names(random.effects))) {
    re.names <- names(random.effects)
  } else {
    re.names <- NULL
    if (length(object$s2r) > 0) {
      for (i in 1:length(object$s2r)) re.names <- c(re.names, paste("non-nested ", i, sep = ""))
    }
    if (length(object$s2n) > 0) {
      for (i in 1:length(object$s2n)) re.names <- c(re.names, paste("nested ", i, sep = ""))
    }
  }

  if (object$family == "gaussian" && !is.null(object$s2resid)) re.names <- c(re.names, "residual")

  if (!is.null(names(random.effects))) {
    w <- w[re.names, ] # print in the same order of random terms
  } else {
    row.names(w) <- re.names
  }
  # (the correlation of a random slope with its intercept, (1 + x | sp))
  cor.values <- pglmm_cor_values(object)
  if (length(cor.values)) {
    w$Corr <- NA_real_
    w[vapply(pglmm_cor_pairs(object), `[`, "", 2), "Corr"] <- cor.values
  }

  w
}

# summary() and print() of fitted models ----

#' Summary information of fitted model
#'
#' The variances of random terms that are printed are those of [VarCorr()]. For
#' a term with a covariance matrix (e.g. `1|sp__`) they are on the scale of the
#' standardized matrix: with the default `standardize_cov = "diag"` of
#' [pglmm()], the variance of an average level, comparable with the variances
#' of other terms; with `"det"` or `"none"`, multiply them by `scale_factors` of
#' the fitted model first (see the Details of [pglmm()]).
#'
#' For models fitted by maximum likelihood (`REML = FALSE`, the default), a note
#' gives the grouping variables with few levels: less than 10, or less than 30
#' species for phylogenetic terms (less than 100 for [pglmm_compare()], with one value
#' per species). Their variances are underestimated, by more than
#' about 10% compared with `REML = TRUE` in simulations.
#'
#' @example inst/examples/pglmm-fit.R
#' @examples
#' summary(fit)
#' @method summary communityPGLMM
#' @param object A fitted model with class communityPGLMM.
#' @param digits Minimal number of significant digits for printing, as in \code{\link{print.default}}.
#' @param ... Additional arguments, currently ignored.
#' @return An object of class `summary.communityPGLMM`, printed by its
#'   `print()` method: a list with the fitted model (`fit`), the table of the
#'   fixed effects (`coefficients`, as [fixef()]), the variances of the random
#'   terms (`varcor`, as [VarCorr()]), for models with known sampling variances
#'   (`samp_var`) the heterogeneity statistics of [pglmm_heterogeneity()]
#'   (`heterogeneity`: the I2 of each term and the test of residual
#'   heterogeneity, also printed), and `digits`.
#' @export
summary.communityPGLMM <- function(object, digits = max(3, getOption("digits") - 3), ...) {
  structure(list(fit = object, coefficients = fixef.communityPGLMM(object),
                 varcor = tryCatch(VarCorr(object), error = function(e) NULL),
                 heterogeneity = if (!is.null(object$samp_var)) {
                   tryCatch(pglmm_heterogeneity(object), error = function(e) NULL)
                 },
                 digits = digits),
            class = "summary.communityPGLMM")
}

#' @rdname summary.communityPGLMM
#' @param x Output of `summary()`.
#' @export
print.summary.communityPGLMM <- function(x, digits = x$digits, ...) {
  pglmm_print_summary(x$fit, digits)
  invisible(x)
}

# The number of observations, and of the levels of the grouping variables of
# the random terms (as lme4), for the printed summaries
pglmm_print_nobs <- function(x, label = "Number of observations", groups = TRUE) {
  group.parts <- if (groups) unique(unlist(lapply(x$re_terms, `[[`, "group")))
  group.parts <- group.parts[group.parts %in% names(x$data)]
  lv <- vapply(group.parts, function(v) length(unique(x$data[[v]][!is.na(x$data[[v]])])), 1L)
  cat("\n", label, ": ", nobs(x),
      if (length(group.parts)) paste0("; groups: ", paste(group.parts, lv, sep = ", ", collapse = "; ")),
      "\n", sep = "")
}

# The observations of a fit with information about the fixed effects and the random terms: all, or the
# positive values in hurdle models
pglmm_positive_part <- function(x) {
  if (x$family == "hurdle.Gamma") as.vector(x$Y) > 0 else rep(TRUE, nrow(x$X))
}

# The grouping variables with few levels of a fit by maximum likelihood, whose
# variances are then too small (named numbers of levels; empty for REML fits
# and bayes = TRUE). In simulations, the variances were over 10% smaller than
# those of REML with less than 10 levels, and with less than about 30 species
# for phylogenetic terms; with one value per species (pglmm_compare()), 5 to 17%
# smaller with 100 species. Nested terms, whose levels are combinations, are
# not considered.
pglmm_few_levels <- function(x) {
  if (pglmm_is_bayes(x) || isTRUE(x$REML)) return(integer(0))
  # (the random terms of hurdle models are for the positive values)
  used <- pglmm_positive_part(x)
  if (inherits(x, "pglmm_compare")) {
    n.species <- sum(used)
    return(if (n.species < 100) c(species = n.species) else integer(0))
  }
  autocorrelated <- names(c(x$spatial$range, x$spatial$rho))
  few <- integer(0)
  rows <- pglmm_kept_rows(x)
  rows <- if (is.null(rows)) seq_len(NROW(x$data)) else rows[used]
  for (term.name in names(x$re_terms)) {
    re.term <- x$re_terms[[term.name]]
    group <- re.term$group
    if (length(group) != 1 || group %nin% names(x$data)) next
    n.levels <- length(unique(stats::na.omit(x$data[[group]][rows])))
    limit <- if (isTRUE(re.term$phy) && term.name %nin% autocorrelated) 30 else 10
    if (n.levels < limit) few[group] <- n.levels
  }
  few
}

# The note about them in the printed summaries
pglmm_print_ml_note <- function(x) {
  few <- pglmm_few_levels(x)
  if (length(few)) {
    cat("(maximum likelihood underestimates variances with few levels (", paste(names(few), few, sep = ", ", collapse = "; "),
        "):\n use REML = TRUE if they are of interest)\n", sep = "")
  }
}

# The printed summary of a fitted model (summary() and print())
pglmm_print_summary <- function(x, digits) {

  cat(if (pglmm_is_bayes(x)) pglmm_bayes_title(x) else pglmm_fit_title(x))

  # the formula with the random terms, without its environment
  cat("\n\nFormula: ", deparse1(formula(x)), "\n\n", sep = "")

  if (pglmm_is_bayes(x)) {
    log.lik <- c(
      "marginal logLik" = unname(x$logLik),
      "DIC" = unname(x$DIC),
      "WAIC" = unname(x$WAIC)
    )
    print(log.lik, digits = digits)
  } else {
    log.lik <- x$logLik
    aic <- x$AIC
    bic <- x$BIC

    names(log.lik) <- "logLik"
    names(aic) <- "AIC"
    names(bic) <- "BIC"
    print(c(log.lik, aic, bic), digits = digits)
    if (pglmm_is_pql(x)) {
      cat("(PQL: the log-likelihood of the gaussian model of the working response, which cannot\n",
          "be used to compare models; fit them with method = \"Laplace\" for that)\n", sep = "")
    }
  }

  # (dispersion and zero inflation, with their credible intervals)
  pglmm_print_disp(x, digits)

  cat("\nRandom effects:\n")
  w <- VarCorr(x)
  w$Corr <- NULL # (in a table of their own, with their credible intervals)
  print(w, digits = digits)
  if (pglmm_added_obs(x)) {
    cat("(1|obs: observation-level term for overdispersion, added by add.obs.re = TRUE)\n")
  }
  if (!is.null(x$spatial)) pglmm_print_fields(x, digits)
  # (I2 of the terms and test of residual heterogeneity, with known sampling variances)
  if (!is.null(x$samp_var)) {
    het <- tryCatch(pglmm_heterogeneity(x), error = function(e) NULL)
    if (!is.null(het)) pglmm_print_heterogeneity(het, digits)
  }
  pglmm_print_nobs(x)
  pglmm_print_ml_note(x)

  cat("\nFixed effects:\n")
  fixed.table <- fixef.communityPGLMM(x)
  if (pglmm_is_bayes(x)) {
    printCoefmat(fixed.table, digits = digits, cs.ind = 1:4, tst.ind = integer(0), P.values = FALSE, has.Pvalue = FALSE)
  } else {
    printCoefmat(fixed.table, digits = digits, P.values = TRUE, has.Pvalue = TRUE)
  }
  cat("\n")
}

#' Print summary information of fitted model
#'
#' @example inst/examples/pglmm-fit.R
#' @examples
#' print(fit, digits = 3)
#' @method print communityPGLMM
#' @param x A fitted communityPGLMM model.
#' @param digits Minimal number of significant digits for printing, as in \code{\link{print.default}}.
#' @param ... Additional arguments, currently ignored.
#' @return `x`, invisibly.
#' @export
print.communityPGLMM <- function(x, digits = max(3, getOption("digits") - 3), ...) {
  pglmm_print_summary(x, digits)
  invisible(x)
}


# name of the distribution of a family for printing; family can be the name
# used by INLA for zero-inflated models (e.g. zeroinflatedpoisson1)
pglmm_family_label <- function(family) {
  spec <- pglmm_family_spec(family)
  if (!is.null(spec)) {
    return(if (is.null(attr(family, "link"))) spec$label else paste0(spec$label, " (", spec$link, " link)"))
  }
  if (grepl("nbinomial", family)) return("negative binomial")
  if (grepl("binomial", family)) return("binomial")
  if (grepl("poisson", family)) return("poisson")
  family
}

# title of the summary of a model fitted with bayes = TRUE
pglmm_bayes_title <- function(x) {
  if (x$family == "gaussian") return("Linear mixed model fit by Bayesian INLA")
  # (the labels of zero-inflated families say so)
  paste0("Generalized linear mixed model for ", pglmm_family_label(x$family), " data",
         " fit by Bayesian INLA")
}

# the dispersion parameter of the family (if any; e.g. theta of negative
# binomial models, the shape of Gamma models), for summary(); with
# bayes = TRUE, with its credible interval (element <name>.ci)
pglmm_print_disp <- function(x, digits) {
  spec <- pglmm_family_spec(x$family)
  if (is.null(spec) || is.null(spec$disp)) return(invisible(NULL))
  if (x$family == "ordinal") {
    cat("\nCutpoints between the categories (logit scale; the first one is fixed at 0):\n")
    table <- data.frame(Estimate = x$cutpoints, row.names = names(x$cutpoints))
    if (pglmm_is_bayes(x)) {
      table$lower.CI <- x$cutpoints.ci[, 1]
      table$upper.CI <- x$cutpoints.ci[, 2]
    } else if (!is.null(x$cut.cov)) {
      table$Std.Error <- c(NA, sqrt(diag(x$cut.cov)))
    }
    print(table, digits = digits)
    return(invisible(NULL))
  }
  for (i in seq_along(spec$disp$name)) {
    nm <- spec$disp$name[i]
    value <- x[[nm]]
    if (is.null(value)) next
    if (nm == "zi" && !is.null(x$zi.coef)) {
      # a ziformula: its coefficients (logit scale), as glmmTMB
      cat(if (x$family == "hurdle.Gamma") "\nProbability of zero (logit link): " else "\nZero-inflation model (logit link): ", deparse1(x$ziformula), "\n", sep = "")
      if (pglmm_is_bayes(x)) {
        print(data.frame(Value = x$zi.coef, Std.Error = x$zi.se, lower.CI = x$zi.coef.ci[, 1],
                         upper.CI = x$zi.coef.ci[, 2], row.names = names(x$zi.coef)), digits = digits)
        next
      }
      z <- x$zi.coef / x$zi.se
      tab <- cbind(Estimate = x$zi.coef, Std.Error = x$zi.se, Zscore = z,
                   Pvalue = 2 * stats::pnorm(abs(z), lower.tail = FALSE))
      stats::printCoefmat(tab, digits = digits, P.values = TRUE, has.Pvalue = TRUE)
      next
    }
    cat("\n", spec$disp$label[i], ":\n", sep = "")
    ci <- x[[paste0(nm, ".ci")]]
    if (pglmm_is_bayes(x) && !is.null(ci)) {
      print(data.frame(Estimate = value, lower.CI = ci[1, 1], upper.CI = ci[1, 2], row.names = nm),
            digits = digits)
    } else {
      print(setNames(value, nm), digits = digits)
    }
  }
  invisible(NULL)
}

# Whether the term 1|obs of a model is an observation-level term, i.e. not a
# random term of the formula with a variable called obs (re_terms; for fits
# without them, of random.effects lists or phyr before 1.5.0, by its name)
pglmm_has_obs_term <- function(x) {
  "1|obs" %in% names(x$ss) && !"1|obs" %in% names(x$re_terms)
}

# Whether pglmm() added the observation-level term 1|obs to the model (a term
# that is not in its formula)
pglmm_added_obs <- function(x) {
  is.null(x$call$random.effects) && "1|obs" %in% names(x$random.effects) && !"1|obs" %in% names(x$re_terms) &&
    x$family %in% c("poisson", "binomial", pglmm_obs_integrated_families)
}

# title of the summary of a model fitted with bayes = FALSE
pglmm_fit_title <- function(x) {
  lik <- if (isTRUE(x$REML)) "restricted maximum likelihood" else "maximum likelihood"
  if (x$family == "gaussian") return(paste("Linear mixed model fit by", lik))
  out <- paste("Generalized linear mixed model for", pglmm_family_label(x$family), "data fit by")
  if (pglmm_is_laplace(x)) {
    paste0(out, " Laplace approximation (", lik, ")")
  } else if (pglmm_is_pql(x)) {
    paste0(out, " penalized quasi-likelihood (PQL, ", lik, ")")
  } else {
    paste(out, lik)
  }
}

#' Is a fitted PGLMM at the boundary (singular)?
#'
#' A fit is at the boundary (or singular) when the variance of one or more of
#' its random terms is estimated at, or very close to, zero. This is common
#' with phylogenetic models: for a term `(1 | sp__)`, `pglmm()` fits both a
#' phylogenetic term (`1|sp__`) and a non-phylogenetic one (`1|sp`), and the
#' data often support only one of them, so the other is estimated at zero.
#' Such a fit is not wrong, but the likelihood is maximized on the edge of the
#' parameter space: the term could be dropped without changing the fit, and the
#' usual chi-square reference of a likelihood ratio test of that variance is
#' conservative (see [pglmm_profile_LRT()]; [confint.communityPGLMM()] gives a
#' lower limit of zero).
#'
#' `pglmm()` and `pglmm_compare()` show a message when the fit is at the
#' boundary (with `bayes = FALSE`), as `lme4::lmer()` does; use
#' `options(phyr.boundary.message = FALSE)` to turn it off.
#'
#' The correlation of a random intercept and slope, `(1 + x | sp)`, estimated at -1 or 1 is
#' also at the boundary (over 0.999 in absolute value); it is `"1+x|sp:cor"` in the terms. It
#' is common with few levels, and seldom means that the intercepts and the slopes are
#' perfectly correlated: the likelihood is then flat over a wide range of correlations, as
#' the interval of [confint()][confint.communityPGLMM()] shows. With `bayes = TRUE`, the estimate is
#' the mean of the posterior distribution of the correlation, away from -1 and 1, with a credible
#' interval; as the data say little, it also depends on the prior (uniform between
#' -1 and 1). Independent terms, `(1 | sp) + (0 + x | sp)`, are the simpler choice when the correlation
#' is not of interest.
#'
#' @param x A model fitted by [pglmm()] or [pglmm_compare()].
#' @param tol Tolerance: a term is at the boundary when its standard deviation
#'   (for an average level, i.e. with the mean diagonal of its covariance
#'   matrix) is smaller than `tol`, relative to the residual standard deviation
#'   for gaussian models (on the scale of the link function for the other
#'   families). The default, `1e-4`, is that of `lme4::isSingular()`.
#' @return `pglmm_is_singular()`: `TRUE` or `FALSE`, with the names of the
#'   terms at the boundary in the attribute `"terms"`. Always `FALSE` for models
#'   fitted with `bayes = TRUE`, which have posterior distributions instead.
#' @export
#' @examples
#' set.seed(1)
#' phy <- ape::rcoal(30, tip.label = paste0("sp", 1:30))
#' d <- expand.grid(sp = phy$tip.label, site = paste0("s", 1:10))
#' d$y <- rnorm(10)[as.integer(d$site)] + rnorm(nrow(d)) # no variation among species
#' m <- pglmm(y ~ 1 + (1 | sp__) + (1 | site), data = d, cov_ranef = list(sp = phy))
#' pglmm_is_singular(m)
pglmm_is_singular <- function(x, tol = 1e-4) {
  b <- pglmm_boundary_terms(x, tol)
  structure(length(b) > 0, terms = b)
}

# Names of the random terms whose standard deviation is below tol (for
# gaussian models, sd.terms is already relative to the residual standard deviation;
# with known sampling variances, it is divided by their root mean square),
# for an average level: multiplied by the square root of the mean variance of
# the levels of the term (the scale factor), which is far from one for
# covariance matrices that are not standardized or for large phylogenies
# standardized to a determinant of one
pglmm_zero_terms <- function(x, tol = 1e-4) {
  if (pglmm_is_bayes(x) || is.null(x$ss)) return(character(0))
  sd.terms <- abs(x$ss)
  sd.terms <- sd.terms[names(sd.terms) != "residual"]
  if (!is.null(x$samp_var)) sd.terms <- sd.terms / sqrt(mean(x$samp_var))
  scale.factors <- rep(1, length(sd.terms))
  if (!is.null(names(sd.terms)) && !is.null(names(x$scale_factors))) {
    scale.terms <- x$scale_factors[names(sd.terms)]
    ok <- is.finite(scale.terms) & scale.terms > 0
    scale.factors[ok] <- scale.terms[ok]
    # (dense code: times the mean square of the covariate of random slopes, as pglmm_sparse_sf())
    covariate <- lapply(x$random.effects[names(sd.terms)], function(z) if (is.list(z)) z[[1]])
    slope <- vapply(covariate, function(v) is.numeric(v) && is.null(dim(v)) && length(v) > 1, TRUE)
    scale.factors[slope] <- scale.factors[slope] * vapply(covariate[slope], pglmm_rms, 1)^2
  }
  # (sparse code: those of the optimizer, with the units of the covariates of
  # random slopes, see pglmm_sparse_sf())
  if (length(x$sparse$sf) == length(sd.terms)) scale.factors <- x$sparse$sf
  names(sd.terms)[is.finite(sd.terms) & sd.terms * sqrt(scale.factors) < tol]
}

# These terms, and the correlations of intercepts and slopes at 1 or -1 (over
# 0.999 in absolute value: a few fits stop just before the bound of the
# estimates, pglmm_cor_max): "1+x|sp:cor"
pglmm_boundary_terms <- function(x, tol = 1e-4) {
  cor.values <- pglmm_cor_values(x, tol)
  if (!length(cor.values)) return(pglmm_zero_terms(x, tol))
  # (covariates far from zero, whose correlation at zero is always close to 1 or -1: that at
  # their means, or 1 when the values at the means have no variance, see pglmm_cor_fit())
  first <- x$sparse$cor.first
  for (nm in names(first$means)) {
    intercept <- match(pglmm_cor_pairs(x)[[nm]][1], names(x$ss))
    sf <- if (length(x$sparse$sf) >= intercept) x$sparse$sf[[intercept]] else 1
    if (!is.na(cor.values[[nm]])) cor.values[[nm]] <- if (first$theta[[intercept]] * sqrt(sf) < tol) 1 else tanh(first$par[[paste0(nm, ":atanh.cor")]])
  }
  c(pglmm_zero_terms(x, tol), paste0(names(cor.values), rep(":cor", length(cor.values)))[!is.na(cor.values) & abs(cor.values) > 0.999])
}

# Message of pglmm() and pglmm_compare() for a fit at the boundary
pglmm_boundary_message <- function(x) {
  if (!isTRUE(getOption("phyr.boundary.message", TRUE))) return(invisible(NULL))
  b <- pglmm_boundary_terms(x)
  is.cor <- grepl(":cor$", b)
  part <- function(b, what, value) {
    if (length(b)) paste0("the ", what, if (length(b) > 1) "s", " of ", paste(b, collapse = ", "),
                          if (length(b) > 1) " are" else " is", " (close to) ", value)
  }
  if (length(b)) {
    phyr_inform("boundary (singular) fit: ",
                paste(c(part(b[!is.cor], "variance", "zero"), part(sub(":cor$", "", b[is.cor]), "correlation", "1 or -1")),
                      collapse = "; "),
                if (any(sub(":cor$", "", b[is.cor]) %in% names(x$sparse$cor.first$means))) {
                  # (independent terms would depend on where the covariate is zero)
                  paste0(". The data do not determine the variation of the intercepts apart from that of the slopes well, also at the ",
                         "mean of the covariate, which is far from zero: center it to see which variance or correlation is at its limit")
                } else if (any(is.cor)) {
                  paste0(". The data do not determine the correlation", if (sum(is.cor) > 1) "s",
                         " well: bayes = TRUE gives estimates away from these limits, with credible intervals, or use ",
                         "independent terms, (1 | g) + (x | g)")
                },
                if ("1|obs" %in% b && pglmm_added_obs(x)) {
                  paste0(". 1|obs, the term that pglmm() adds for overdispersion, at zero means that the data ",
                         "have none (add.obs.re = FALSE leaves it out)")
                },
                "; see ?pglmm_is_singular", class = "phyr_message_boundary")
  }
  invisible(NULL)
}

# The parameters of the spatial and temporal terms of a fit (x$spatial): the
# ranges and the AR1 correlations (rho), estimated or fixed, with the 95%
# credible intervals of the estimated ones for bayes = TRUE
pglmm_print_fields <- function(x, digits) {
  for (what in c("range", "rho", "cor")) {
    values <- x$spatial[[what]]
    if (!length(values)) next
    estimated <- if (pglmm_is_bayes(x)) {
      paste0(names(values), ":", what) %in% rownames(x$spatial$ci)
    } else if (!is.null(x$spatial$estimated[[what]])) {
      x$spatial$estimated[[what]][names(values)]
    } else {
      paste0(names(values), ":", if (what == "range") "log.range" else paste0("atanh.", what)) %in% names(x$spatial$par)
    }
    cat("\n", switch(what, range = "Range of the spatial terms", rho = "Correlation of the AR1 terms (rho)",
                     cor = "Correlation of the random intercepts and slopes"),
        if (what == "cor") "" else if (all(estimated)) " (estimated)" else if (!any(estimated)) " (fixed)", ":\n", sep = "")
    tab <- data.frame(values, row.names = names(values))
    names(tab) <- c(range = "Range", rho = "rho", cor = "Corr")[[what]]
    if (!all(estimated) && any(estimated)) tab$estimated <- estimated
    if (pglmm_is_bayes(x)) {
      tab$lower.CI <- NA_real_
      tab$upper.CI <- NA_real_
      rows <- paste0(names(values), ":", what)[estimated]
      tab[estimated, c("lower.CI", "upper.CI")] <- as.matrix(x$spatial$ci[rows, , drop = FALSE])
    }
    # (the likelihood does not depend on the parameter of terms whose variances
    # are zero: its value is arbitrary)
    if (!pglmm_is_bayes(x)) {
      undefined <- vapply(names(values), function(term) {
        members <- Filter(function(z) term %in% z, x$spatial$shared)
        members <- unique(c(term, unlist(members)))
        if (what == "cor") return(is.na(pglmm_cor_values(x)[[term]]))
        isTRUE(estimated[[match(term, names(values))]]) && all(x$ss[members] <= 0)
      }, TRUE)
      tab[undefined, 1] <- NA
    }
    print(tab, digits = digits)
    if (!pglmm_is_bayes(x) && any(undefined)) {
      cat("(NA: not defined, ", if (what == "cor") "a" else "the", " variance of the term is zero)\n", sep = "")
    }
  }
  # (the terms that share their range or rho, pglmm_mesh(share_range = TRUE)
  # and pglmm_ar1(share_rho = TRUE))
  for (g in names(x$spatial$shared)) {
    what <- if (paste0(g, ":atanh.rho") %in% names(x$spatial$par)) "rho" else "range"
    cat("(", paste(x$spatial$shared[[g]], collapse = ", "), ": one ", what, ", ", g, ":", what, " in confint())\n", sep = "")
  }
}
