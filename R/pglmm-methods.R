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
#' @method vcov communityPGLMM
#' @export
vcov.communityPGLMM <- function(object, full = FALSE, ...) {
  if (isTRUE(full)) {
    zc <- pglmm_zi_coefs(object)
    if (!is.null(zc) && !is.null(object$zi.Bcov)) {
      V <- vcov.communityPGLMM(object)
      zn <- paste0("zi~", names(zc$coef))
      C <- object$zi.Bcov
      out <- rbind(cbind(V, C), cbind(t(C), zc$cov))
      dimnames(out) <- list(c(rownames(V), zn), c(rownames(V), zn))
      return(out)
    }
    warning("vcov(full = TRUE): only the covariance matrix of the fixed effects is available ",
            "for this model.", call. = FALSE)
  }
  if (isTRUE(object$bayes) && (is.null(object$B.cov) || is.null(object$B.se))) {
    stop("vcov() needs the posterior covariance matrix of the fixed effects, which this fit ",
         "does not have (fitted by phyr 1.9.7 or earlier, or with control.fixed = list(",
         "correlation.matrix = FALSE) in bayes_options); refit the model.", call. = FALSE)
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
  npar <- if (!isTRUE(object$bayes) && !is.null(object$AIC)) {
    attr(pglmm_logLik(object), "df")
  } else {
    # (with the dispersion of the families that have one: theta of negative
    # binomial models, zi of zero-inflated models)
    ncol(object$X) + nrow(VarCorr(object)) + pglmm_n_disp(object)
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
#' @method formula communityPGLMM
#' @export
formula.communityPGLMM <- function(x, fixed.only = FALSE, ...) {
  if (fixed.only) return(reformulas::nobars(x$formula))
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
#' @param object A model fitted by [pglmm()] or [pglmm_compare()].
#' @param ... Other models fitted to the same data.
#' @param refit Refit the REML fits by maximum likelihood when the fixed
#'   effects of the models differ, or when some of the models are fitted by
#'   REML and others by maximum likelihood.
#' @return A data frame of class `anova`, with the number of parameters,
#'   `AIC`, `BIC` (with `log(nobs)`), the log-likelihood, the deviance (minus
#'   twice the log-likelihood), and the likelihood ratio statistic `Chisq`, its
#'   degrees of freedom and p-value.
#' @method anova communityPGLMM
#' @export
anova.communityPGLMM <- function(object, ..., refit = TRUE) {
  mods <- c(list(object), list(...))
  args <- as.list(match.call(expand.dots = TRUE))[-1]
  args$refit <- NULL
  # the names of the models as given; models given as objects (do.call()) or
  # as long expressions are named MODEL1, MODEL2, ... (as lme4)
  nms <- vapply(seq_along(args), function(i) {
    z <- args[[i]]
    nm <- if (is.name(z) || is.call(z)) deparse1(z) else ""
    if (nm == "" || nchar(nm) > 60) paste0("MODEL", i) else nm
  }, "")
  nms <- make.unique(nms)
  if (length(mods) < 2 || !all(vapply(mods, inherits, TRUE, "communityPGLMM"))) {
    stop("anova() compares two or more models fitted by pglmm().", call. = FALSE)
  }
  for (m in mods) {
    if (isTRUE(m$bayes)) {
      stop("anova() needs models fitted with bayes = FALSE (compare models fitted with ",
           "bayes = TRUE with their DIC or WAIC).", call. = FALSE)
    }
    if (identical(m$method, "PQL")) {
      stop("anova() needs models fitted with method = \"Laplace\": the log-likelihood of PQL ",
           "is that of the working gaussian model, not of the model.", call. = FALSE)
    }
  }
  pglmm_check_same_data(mods)
  n <- vapply(mods, function(m) nrow(m$X), 1)
  if (length(unique(vapply(mods, function(m) m$family, ""))) > 1) {
    stop("The models must have the same family.", call. = FALSE)
  }
  mods <- pglmm_ml_models(mods, refit)
  ll <- lapply(mods, logLik)
  npar <- vapply(ll, function(z) attr(z, "df"), 1)
  llv <- vapply(ll, as.numeric, 1)
  o <- order(npar)
  npar <- npar[o]
  llv <- llv[o]
  nobs <- n[1]
  chisq <- c(NA, 2 * diff(llv))
  df <- c(NA, diff(npar))
  tab <- data.frame(
    npar = npar, AIC = -2 * llv + 2 * npar, BIC = -2 * llv + log(nobs) * npar,
    logLik = llv, deviance = -2 * llv, Chisq = chisq, Df = df,
    "Pr(>Chisq)" = ifelse(!is.na(df) & df > 0, pchisq(pmax(chisq, 0), df, lower.tail = FALSE), NA),
    row.names = nms[o], check.names = FALSE
  )
  forms <- vapply(mods[o], function(m) deparse1(formula(m)), "")
  structure(tab, heading = c(paste0(nms[o], ": ", forms, collapse = "\n"), ""),
            class = c("anova", "data.frame"))
}

# Models whose log-likelihoods can be compared (for anova() and
# pglmm_boot_LRT()): the REML fits are refitted by ML when the fixed effects
# differ, or when some models are fitted by REML and others by ML (a
# restricted log-likelihood cannot be compared with a full one). With refit =
# FALSE, a warning instead.
pglmm_ml_models <- function(mods, refit = TRUE) {
  reml <- vapply(mods, function(m) isTRUE(m$REML), TRUE)
  same.fixed <- all(vapply(mods[-1], function(m) {
    ncol(m$X) == ncol(mods[[1]]$X) && isTRUE(all.equal(unname(m$X), unname(mods[[1]]$X)))
  }, TRUE))
  if (any(reml) && (!same.fixed || !all(reml))) {
    if (!refit) {
      warning(if (!same.fixed && all(reml)) {
        "Restricted log-likelihoods (REML = TRUE) of models with different fixed effects "
      } else {
        "Restricted log-likelihoods (REML = TRUE) and log-likelihoods (REML = FALSE) "
      }, "are not comparable; use refit = TRUE.", call. = FALSE)
    } else {
      message("refitting model(s) with ML (instead of REML)")
      mods[reml] <- lapply(mods[reml], pglmm_refit, REML = FALSE)
    }
  }
  mods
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
  cl <- object$call
  if (is.null(cl)) {
    stop("The model has no call (fitted with an earlier version of phyr): refit it.",
         call. = FALSE)
  }
  env <- environment(formula(object))
  if (is.null(env)) env <- parent.frame(2)
  args <- list(...)
  if ("formula" %nin% names(args)) cl$formula <- formula(object)
  stored <- pglmm_refit_stored(object)
  if (stored) {
    if (is.null(data)) data <- object$data
    cl$subset <- NULL
    if (".pglmm_weights" %in% names(data)) cl$weights <- quote(.pglmm_weights)
    if (".pglmm_samp_var" %in% names(data)) cl$samp_var <- quote(.pglmm_samp_var)
    if (".pglmm_offset" %in% names(data)) cl$offset <- quote(.pglmm_offset)
    env <- new.env(parent = env)
    env$.pglmm_refit_data <- data
    cl$data <- quote(.pglmm_refit_data)
  } else if (!is.null(data)) {
    args$data <- data
  }
  for (a in names(args)) cl[[a]] <- args[[a]]
  r <- suppressMessages(eval(cl, env))
  if (!stored && is.null(data) && !isTRUE(all.equal(as.vector(r$Y), as.vector(object$Y)))) {
    stop("The data of the model have changed since it was fitted (its refit, from the data of its ",
         "call, has another response): fit it again.", call. = FALSE)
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
#' @param ... Other arguments of [pglmm()] to change.
#' @param evaluate If `FALSE`, the updated call is returned instead.
#' @return The refitted model (or its call).
#' @method update communityPGLMM
#' @export
update.communityPGLMM <- function(object, formula., ..., evaluate = TRUE) {
  cl <- object$call
  if (is.null(cl)) {
    stop("The model has no call (fitted with an earlier version of phyr): refit it.",
         call. = FALSE)
  }
  extras <- match.call(expand.dots = FALSE)$...
  # (the formula of the model, not its expression in the call, which may be a
  # variable of a function that is gone)
  cl$formula <- if (!missing(formula.)) {
    stats::update.formula(formula(object), formula.)
  } else {
    formula(object)
  }
  for (a in names(extras)) cl[[a]] <- extras[[a]]
  if (!evaluate) return(cl)
  ff <- environment(formula(object))
  pf <- parent.frame()
  if (is.null(ff)) ff <- pf
  eval(cl, pglmm_update_env(cl, list(ff, sys.frames()[[1]], pf)))
}

# The environment where update() evaluates the call of a model: the first of
# envs (that of the formula, the global environment, where update() is
# called) where the variables of its arguments (data, cov_ranef, ...; not
# those evaluated in the data, such as weights) are found, the first one if
# none has them all. The call is evaluated once, so that the errors of the fit
# are those of this environment.
pglmm_update_env <- function(cl, envs) {
  in.data <- c("formula", "ziformula", "weights", "samp_var", "offset", "subset")
  args <- as.list(cl)[-1]
  args <- args[setdiff(names(args), c("", in.data))]
  v <- unique(unlist(lapply(args, all.vars)))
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
#' @param effects The rows to return: `"fixed"`, `"ran_pars"` or both. For
#'   zero-inflated models fitted with `bayes = FALSE`, the fixed effects include
#'   the coefficients of zero inflation (logit scale; those of `ziformula`, or
#'   the intercept of a constant zi), and a column `component` tells them
#'   (`"zi"`) from the others (`"cond"`), as `broom.mixed` for `glmmTMB`.
#' @param labels The labels of the random terms: `"phyr"` (variances, labeled by the
#'   names of the terms) or `"broom.mixed"` (standard deviations, labeled as
#'   `broom.mixed`, see Details).
#' @param conf.int Add confidence intervals (`conf.low`, `conf.high`)?
#' @param conf.level Their confidence level.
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
                                conf.level = 0.95, labels = c("phyr", "broom.mixed"), ...) {
  effects <- match.arg(effects, several.ok = TRUE)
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
    zc <- pglmm_zi_coefs(x)
    if (!is.null(zc)) {
      zse <- sqrt(diag(zc$cov))
      z <- data.frame(effect = "fixed", group = NA_character_, term = names(zc$coef),
                      estimate = unname(zc$coef), std.error = unname(zse),
                      statistic = unname(zc$coef / zse),
                      p.value = unname(2 * stats::pnorm(-abs(zc$coef / zse))),
                      stringsAsFactors = FALSE)
      if (conf.int) {
        zci <- confint(x, parm = "zi", level = conf.level)
        z$conf.low <- unname(zci[, 1])
        z$conf.high <- unname(zci[, 2])
      }
      out$zi <- z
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
        l <- if (is.null(info)) sub("\\|.*$", "", k) else info$lhs
        if (l == "1") "(Intercept)" else l
      }, "")
      r$group <- ifelse(res, "Residual", sub("^[^|]*\\|", "", rownames(vc)))
      r$term <- paste0("sd__", lhs)
      r$estimate <- sqrt(r$estimate)
      if (conf.int) {
        r$conf.low <- sqrt(pmax(r$conf.low, 0))
        r$conf.high <- sqrt(pmax(r$conf.high, 0))
      }
    }
    out$ran_pars <- r
  }
  comp <- if (!is.null(out$zi)) rep(ifelse(names(out) == "zi", "zi", "cond"), vapply(out, nrow, 1L))
  out <- do.call(rbind, unname(out))
  if (!is.null(comp)) out <- cbind(out[1], component = comp, out[-1], stringsAsFactors = FALSE)
  rownames(out) <- NULL
  out
}

#' @rdname tidy.communityPGLMM
#' @method glance communityPGLMM
#' @export
glance.communityPGLMM <- function(x, ...) {
  bayes <- isTRUE(x$bayes)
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

#' Family Objects for communityPGLMM objects
#'
#' @inheritParams stats::family
#' @return An object of class `family` (see [stats::family()]), with the
#'   estimated dispersion parameter of the families that have one (e.g. the
#'   `theta` of negative binomial models).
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
#' `bayes = TRUE`). For Gamma models it is the square root of the dispersion
#' (`1 / shape`, as `sigma()` of [lme4::glmer()] and `glmmTMB`). As `sigma()` of
#' `glmmTMB`, it is the dispersion parameter `theta` of negative binomial models
#' (also zero-inflated ones) and the precision parameter `phi` of beta and
#' beta-binomial models; 1 for binomial and poisson models and their
#' zero-inflated versions (no dispersion parameter).
#' The probability of zero inflation `zi` is not part of `sigma()`.
#'
#' `deviance()` gives minus twice the log-likelihood (the restricted
#' log-likelihood for `REML = TRUE`) of models fitted with `bayes = FALSE`, as
#' `deviance()` of `lme4` for maximum likelihood fits; `NA` for `bayes = TRUE`.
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
  if (identical(object$family, "Gamma") && !is.null(object$shape)) {
    return(sqrt(1 / as.numeric(object$shape)))
  }
  if (isTRUE(object$family %in% c("nbinomial", "zeroinflated.nbinomial", "zeroinflatednbinomial1")) &&
      !is.null(object$theta)) {
    return(as.numeric(object$theta[[1]]))
  }
  if (isTRUE(object$family %in% c("beta", "betabinomial")) && !is.null(object$phi)) {
    return(as.numeric(object$phi[[1]]))
  }
  if (isTRUE(object$family %in% c("binomial", "poisson", "zeroinflated.poisson",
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
  if (isTRUE(object$bayes) || is.null(object$logLik)) return(NA_real_)
  -2 * as.numeric(object$logLik)
}

#' Number of Observation in a communityPGLMM Model
#'
#' @inheritParams stats::nobs
#' @return The number of observations used to fit the model (an integer).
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
#' @method logLik communityPGLMM
#' @export
logLik.communityPGLMM <- function(object, ...) {
  ll <- pglmm_logLik(object)
  if (identical(object$method, "PQL")) {
    warning("The log-likelihood of PQL fits is that of the gaussian model of the working ",
            "response: it cannot be used to compare models (AIC(), BIC(), likelihood ratio ",
            "tests). Fit the models with method = \"Laplace\" for that.", call. = FALSE)
  }
  ll
}

# logLik() without the warning for PQL fits (for the number of parameters)
pglmm_logLik <- function(object) {
  if (isTRUE(object$bayes)) {
    stop("logLik() is not available for models fitted with bayes = TRUE; ",
         "the marginal log-likelihood of INLA is in $logLik, and DIC and WAIC in $DIC and $WAIC.",
         call. = FALSE)
  }
  if (is.null(object$logLik) || is.null(object$AIC)) {
    stop("The fitted model does not have a log-likelihood.", call. = FALSE)
  }
  ll <- as.numeric(object$logLik)
  # the number of parameters (from AIC for fits of older versions of phyr)
  df <- if (!is.null(object$df)) object$df else round((as.numeric(object$AIC) + 2 * ll) / 2)
  structure(ll, df = as.numeric(df), nobs = nobs(object), class = "logLik")
}

#' AIC of a communityPGLMM model for drop1() and step()
#'
#' `extractAIC()` gives the number of parameters and the AIC of a model fitted
#' by maximum likelihood (`REML = FALSE`) with `method = "Laplace"` (the
#' default), so that [stats::drop1()] and [stats::step()] can compare models
#' with different fixed effects. Restricted likelihoods (`REML = TRUE`, the
#' default of gaussian models) of models with different fixed effects cannot be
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
#' @method extractAIC communityPGLMM
#' @export
extractAIC.communityPGLMM <- function(fit, scale = 0, k = 2, ...) {
  if (isTRUE(fit$bayes)) {
    stop("extractAIC() (drop1(), step()) is for models fitted by maximum likelihood ",
         "(bayes = FALSE); models fitted with bayes = TRUE have the DIC and WAIC (calc.DIC, ",
         "calc.WAIC).", call. = FALSE)
  }
  if (isTRUE(fit$REML)) {
    stop("The model was fitted by REML (REML = TRUE, the default of gaussian models), whose ",
         "log-likelihoods cannot be compared between models with different fixed effects. To use ",
         "extractAIC(), drop1() or step(), refit it by maximum likelihood, e.g. ",
         "fit <- update(fit, REML = FALSE).", call. = FALSE)
  }
  if (identical(fit$method, "PQL")) {
    stop("extractAIC() (drop1(), step()) needs models fitted with method = \"Laplace\": the ",
         "log-likelihood of PQL is that of the working gaussian model.", call. = FALSE)
  }
  ll <- pglmm_logLik(fit)
  df <- attr(ll, "df")
  c(df, -2 * as.numeric(ll) + k * df)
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
#' @method model.frame communityPGLMM
#'
#' @export
model.frame.communityPGLMM <- function(formula, ...) {
  model.frame(formula$formula, formula$data)
}

# Models compared by anova() and pglmm_boot_LRT() must be fitted to the same
# data (the same response and observations)
pglmm_check_same_data <- function(mods) {
  n <- vapply(mods, function(m) nrow(m$X), 1)
  same.y <- all(vapply(mods[-1], function(m) {
    length(m$Y) == length(mods[[1]]$Y) && isTRUE(all.equal(as.vector(m$Y), as.vector(mods[[1]]$Y)))
  }, TRUE))
  if (length(unique(n)) > 1 || !same.y) {
    stop("The models must be fitted to the same data (the same response and observations).",
         call. = FALSE)
  }
  invisible(NULL)
}
