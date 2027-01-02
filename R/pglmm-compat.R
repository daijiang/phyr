# Methods for other packages: emmeans, marginaleffects, effects, MuMIn,
# ggeffects, insight, parameters and performance (all in
# Suggests; their generics are registered when the packages are installed,
# with @exportS3Method pkg::generic), and the base methods terms() and
# model.matrix() that they (and other packages) use. All of them work with the
# fixed effects of the model: estimated marginal means, marginal effects and
# effect plots of the fixed effects, with the random effects at zero (as for
# lme4 and glmmTMB models), on the scale of the link function or of the
# response.

#' Marginal effects, effect plots and tables of pglmm() models with other packages
#'
#' phyr has no function of its own for marginal effects: `pglmm()` and [pglmm_compare()]
#' models work with these packages, with `bayes = FALSE` and `bayes = TRUE`.
#'
#' | To get | Package | Example |
#' |---|---|---|
#' | Marginal means, contrasts between groups | emmeans | `emmeans(fit, "treatment")` |
#' | Slopes and comparisons, averaged over the data | marginaleffects | `avg_slopes(fit, variables = "x", re.form = NA)` |
#' | Curves of predictions, as tables or plots | ggeffects | `ggpredict(fit, "x")` |
#' | Effect plots | effects | `plot(Effect("x", fit))` |
#'
#' Without other packages, [predict()][predict.communityPGLMM()] gives the same curves, with
#' `re.form = NA`, `type = "response"` and `interval = "confidence"` (`"credible"` for `bayes = TRUE`),
#' and [tidy()][tidy.communityPGLMM()], `glance()` and [augment()][augment.communityPGLMM()]
#' work without broom or broom.mixed.
#'
#' @details
#' Estimated marginal means and contrasts with `emmeans::emmeans()`, marginal
#' effects and predictions with the marginaleffects package (e.g.
#' `marginaleffects::avg_slopes()`, `marginaleffects::predictions()`), and
#' effect plots with `effects::Effect()` and `effects::allEffects()` work with
#' these models. They use the fixed effects and their
#' covariance matrix, with the random effects at zero, as for `lme4` models;
#' with marginaleffects, use `re.form = NA` for predictions without the random
#' effects (the default, `re.form = NULL`, gives predictions conditional on the
#' estimated random effects for the levels in the data, but for models fitted with `bayes = FALSE`,
#' the standard errors and intervals of marginaleffects have the uncertainty of the fixed effects only, as for `lme4` and
#' `glmmTMB` models, with a warning: use the intervals of `predict()`, or `bayes = TRUE`). Degrees of freedom are
#' asymptotic (z tests), as with `glmmTMB()`.
#'
#' For models fitted with `bayes = TRUE`, emmeans and marginaleffects use samples of the
#' posterior, as for models of brms and rstanarm, and give credible
#' intervals without p-values (emmeans: medians and highest posterior density
#' intervals, which need the coda package; marginaleffects: with `re.form = NULL`, from the
#' joint posterior of the fixed and random effects; more than the 1000 samples with
#' e.g. `nsamp = 4000`; it needs the collapse package). The samples are the same ones each time. effects uses the
#' posterior means and covariance matrix, so its intervals are symmetric on
#' the scale of the link function.
#'
#' marginaleffects accepts only the model classes it knows: until it knows
#' those of phyr, set `options(marginaleffects_model_classes = "communityPGLMM")`
#' before using it with `pglmm()` models. For zero-inflated models fitted with `bayes = FALSE`, the
#' standard errors include the uncertainty of the coefficients of zero inflation (named `zi~x`, as in
#' `confint()`; for hurdle Gamma models whose zeros are predicted perfectly for some observations (separation),
#' the standard errors of their predictions, and of averages and contrasts that include them, are missing), and for ordered beta models, that of the cutpoints. emmeans (`type = "response"`)
#' gives the mean `mu` of the beta distribution of ordered beta models, not the mean of the response with
#' its values of 0 and 1, which marginaleffects, ggeffects and `predict(type = "response")` give.
#' For ordinal models, emmeans and effects use the linear predictor (the latent scale of the cumulative logit model), and
#' marginaleffects and ggeffects the mean category number, or with `type = "prob"` in marginaleffects
#' (e.g. `avg_slopes(fit, variables = "x", type = "prob", re.form = NA)`), the probability of each category.
#' For hurdle Gamma models, emmeans and effects give the mean of the positive values, and
#' marginaleffects the mean with the zeros.
#'
#' Other packages that work with these models, through `coef()`, `vcov()`,
#' `terms()`, `model.matrix()`, `logLik()`, `nobs()` and `update()`: Wald tests
#' of the terms with `car::Anova()` and of linear hypotheses with
#' `car::linearHypothesis()`; multiple comparisons with `multcomp::glht()`;
#' likelihood ratio tests with `lmtest::lrtest()`; model selection and
#' averaging with `MuMIn::dredge()` (with `options(na.action = "na.fail")`),
#' `MuMIn::model.sel()` and `MuMIn::model.avg()`, which keep the random terms
#' of the global model in all the submodels. For models fitted with `bayes =
#' TRUE`, `car::Anova()`, `car::linearHypothesis()`, `multcomp::glht()` and
#' `lmtest::coeftest()` also run, but their p-values come from the posterior means and
#' covariance matrix as if these were maximum likelihood estimates: use credible
#' intervals (e.g. of `pairs(emmeans::emmeans(fit, "x"))`) instead. Tests and
#' comparisons that need the likelihood stop.
#'
#' Plots and tables of predictions with ggeffects: `ggeffects::ggpredict()`
#' and `ggeffects::predict_response()` (with its default `margin =
#' "mean_reference"`) use `predict()` (phyr has a method for the ggeffects
#' generic `get_predictions()`, and for the insight generics `find_formula()`,
#' `get_data()` and `model_info()` that ggeffects uses to find the random
#' terms, as insight and ggeffects have for `glmmTMB()` models). With `type =
#' "fixed"` (the default), the predictions are those of the fixed effects
#' (`re.form = NA`), with confidence intervals from their covariance matrix,
#' on the scale of the response; for zero-inflated models, they are the
#' conditional mean, and with `type = "zero_inflated"`, the mean times
#' \eqn{1 - zi}{1 - zi}. ggeffects gives the grouping variables of the random
#' terms that are not in `terms` a typical level, which it lists under
#' "Adjusted for" (it sets them to `NA`, the population level, only for the
#' model classes that it knows): with `type = "fixed"`, these levels are not
#' used. With `type = "random"` (or `"zero_inflated_random"`), the
#' predictions are conditional on the random effects of the levels of the
#' grid: those given in `terms` (e.g. `ggpredict(fit, c("x", "sp [sp1, sp2]"),
#' type = "random")`), and the typical levels of the other grouping variables.
#' `interval = "prediction"` adds the residual variance of gaussian models.
#' Models fitted with `bayes = TRUE` get credible intervals, from samples of
#' the posterior (see [predict.communityPGLMM()]; with `type = "random"`, of
#' the joint posterior; `ci_level = NA` gives the predictions without
#' intervals).
#' `ggeffects::ggemmeans()` (`margin = "marginalmeans"`) works through
#' emmeans. Another covariance matrix of the fixed effects can be given, as a matrix or a
#' function of the model, with `vcov` (`type = "fixed"`), with `vcov.` of `emmeans::emmeans()`, and with
#' `vcov` of marginaleffects (for zero-inflated models, with the coefficients of zero inflation, as
#' `marginaleffects::get_vcov(fit)`), for models fitted with `bayes = FALSE`.
#'
#' Tables of the estimates: with [tidy()][tidy.communityPGLMM()], those of gtsummary, and with
#' `parameters::model_parameters()`, those of modelsummary and `sjPlot::tab_model()`.
#' The random terms are standard deviations, with credible intervals for `bayes = TRUE`;
#' `model_parameters(ci_random = TRUE)` adds the profile likelihood intervals of
#' models fitted with `bayes = FALSE`, which need several fits. For zero-inflated models,
#' modelsummary needs `shape = component + term ~ model`, as for `glmmTMB()`.
#'
#' performance does not know the variances of these models: `performance::icc()` gives
#' `NA`, and `performance::r2()` an error. For R2 of these models, use `rr2::R2()`.
#'
#' visreg does not work with these models, and `jtools::effect_plot()` shows the
#' predictions for the first level of the random terms, not for the population: use
#' ggeffects.
#'
#' @name pglmm-packages
#' @aliases pglmm-marginal-effects pglmm-emmeans pglmm-marginaleffects pglmm-ggeffects
#' @seealso [terms.communityPGLMM()], [vcov.communityPGLMM()], [predict.communityPGLMM()]
#' @example inst/examples/pglmm-fit.R
#' @examples
#' # the fixed effect of shade, without other packages
#' new <- data.frame(shade = seq(min(dat$shade), max(dat$shade), length.out = 5))
#' cbind(new, predict(fit, newdata = new, re.form = NA, interval = "confidence"))
#'
#' if (requireNamespace("emmeans", quietly = TRUE)) {
#'   emmeans::emmeans(fit, ~ shade, at = list(shade = range(dat$shade)))
#' }
#' if (requireNamespace("ggeffects", quietly = TRUE)) {
#'   ggeffects::ggpredict(fit, "shade")
#' }
NULL

#' Terms and model matrix of the fixed effects of a PGLMM
#'
#' `terms()` gives the terms object of the fixed effects of a model fitted by
#' [pglmm()] or [pglmm_compare()], and `model.matrix()` its design matrix of the
#' fixed effects. They are used, with [vcov()][vcov.communityPGLMM()] and
#' [fixef()][fixef.communityPGLMM()], by packages such as emmeans,
#' marginaleffects and effects (see [pglmm-packages]).
#'
#' @param x,object A model fitted by [pglmm()] or [pglmm_compare()].
#' @param fixed.only Only `TRUE` (the fixed effects) is available.
#' @param ... Ignored.
#' @return `terms()`: a terms object; `model.matrix()`: the design matrix of the
#'   fixed effects, with one row per observation used in the fit.
#' @rdname pglmm-terms
#' @example inst/examples/pglmm-fit.R
#' @examples
#' terms(fit)
#' head(model.matrix(fit))
#' @export
terms.communityPGLMM <- function(x, fixed.only = TRUE, ...) {
  if (!isTRUE(fixed.only)) phyr_abort("only the terms of the fixed effects are available.")
  fixed <- formula(x, fixed.only = TRUE)
  attr(stats::model.frame(fixed, data = x$data, na.action = stats::na.pass), "terms")
}

#' @rdname pglmm-terms
#' @export
model.matrix.communityPGLMM <- function(object, ...) {
  type <- list(...)$type
  if (!is.null(type) && !identical(type, "fixed")) {
    phyr_abort("model.matrix() of pglmm fits gives the model matrix of the fixed effects only ",
               "(type = \"fixed\").")
  }
  object$X
}

# emmeans ----

#' @exportS3Method emmeans::recover_data
recover_data.communityPGLMM <- function(object, data = NULL, component = "cond", ...) {
  component <- pglmm_emm_component(object, component)
  trms <- if (component == "zi") pglmm_emm_zi_terms(object) else stats::delete.response(terms(object))
  # (without the offset argument of the call: the fit has it in its formula,
  # as an offset() term, which emmeans would add a second time)
  fit.call <- object$call
  fit.call$offset <- NULL
  emmeans::recover_data(fit.call, trms, na.action = NULL,
                        data = if (is.null(data)) object$data else data, ...)
}

#' @exportS3Method emmeans::emm_basis
emm_basis.communityPGLMM <- function(object, trms, xlev, grid, component = "cond", ...) {
  component <- pglmm_emm_component(object, component)
  mframe <- stats::model.frame(trms, grid, na.action = stats::na.pass, xlev = xlev)
  override <- list(...)$vcov.
  if (component == "zi") {
    if (!is.null(override)) {
      phyr_abort("vcov. is available for the fixed effects (component = \"cond\"), not for zero inflation.")
    }
    # the coefficients of zero inflation (logit scale), as glmmTMB
    zi.coefs <- pglmm_zi_coefs(object)
    X <- stats::model.matrix(trms, mframe, contrasts.arg = object$zi.contrasts)
    misc <- emmeans::.std.link.labels(stats::binomial(), list())
    out <- list(X = X, bhat = zi.coefs$coef, nbasis = estimability::all.estble, V = zi.coefs$cov,
                dffun = function(k, dfargs) Inf, dfargs = list(), misc = misc)
    if (pglmm_is_bayes(object)) {
      out$post.beta <- t(pglmm_bayes_zi_draws(object$inla.model, object$zi.scaling, 4000, fixed.seed = TRUE))
    }
    return(out)
  }
  X <- stats::model.matrix(trms, mframe, contrasts.arg = attr(object$X, "contrasts"))
  bhat <- fixef(object)[, 1]
  V <- pglmm_vcov_arg(object, override, name = "vcov.")
  # (ordinal models: the linear predictor only, the latent scale of the cutpoints)
  misc <- if (identical(object$family, "ordinal")) list() else emmeans::.std.link.labels(family.communityPGLMM(object), list())
  out <- list(X = X, bhat = bhat, nbasis = estimability::all.estble, V = V,
              dffun = function(k, dfargs) Inf, dfargs = list(), misc = misc)
  # bayes = TRUE: draws of the fixed effects from their posterior, as emmeans
  # has for the models of rstanarm and brms (medians and HPD intervals; the
  # same draws each time)
  if (pglmm_is_bayes(object)) {
    out$post.beta <- t(pglmm_fixed_seed(pglmm_bayes_draw_fixed(object, 4000)))
  }
  out
}

# The covariance matrix of the fixed effects given by the user to emmeans (vcov.) or
# ggeffects (vcov, with vcov_args) as a matrix or a function of the model, with the
# coefficients in the order of the model; NULL: that of the fit. coefs: the names of the
# coefficients (marginaleffects: with those of zero inflation)
pglmm_vcov_arg <- function(object, V, vcov.args = NULL, name = "vcov", coefs = pglmm_coef_names(object)) {
  if (is.null(V)) return(vcov(object))
  if (pglmm_is_bayes(object)) {
    phyr_abort(name, " is not available for models fitted with bayes = TRUE, whose intervals are from samples of ",
               "the posterior.")
  }
  if (is.function(V)) V <- do.call(V, c(list(object), as.list(vcov.args)))
  if (inherits(V, "Matrix")) V <- as.matrix(V)
  if (!is.matrix(V) || !is.numeric(V)) {
    phyr_abort(name, " should be a covariance matrix of the coefficients, or a function of the model that gives it.")
  }
  if (nrow(V) != length(coefs) || ncol(V) != length(coefs) || anyNA(V)) {
    phyr_abort(name, " should have one row and one column, without missing values, for each of the ", length(coefs),
               " coefficients: ", paste(coefs, collapse = ", "), ".")
  }
  if (!is.null(rownames(V)) || !is.null(colnames(V))) {
    if (is.null(rownames(V))) rownames(V) <- colnames(V)
    if (is.null(colnames(V))) colnames(V) <- rownames(V)
    if (!setequal(rownames(V), coefs) || !setequal(colnames(V), coefs)) {
      phyr_abort("The names of ", name, " are not those of the coefficients: ", paste(coefs, collapse = ", "), ".")
    }
    V <- V[coefs, coefs, drop = FALSE]
  }
  dimnames(V) <- list(coefs, coefs)
  if (!isSymmetric(V, tol = 1e-6)) phyr_abort(name, " should be symmetric.")
  V
}

# The component of the model for emmeans: "cond" (the fixed effects, on the
# scale of the link) or, for zero-inflated models, "zi" (the coefficients of
# zero inflation, logit scale; with bayes = TRUE, those of ziformula); an error for others
# (e.g. "response": predict(type = "response") or ggeffects give the mean)
pglmm_emm_component <- function(object, component) {
  if (is.null(component)) return("cond")
  component <- match.arg(component, c("cond", "zi", "response", "all", "disp"))
  if (component == "cond") return(component)
  if (component == "zi") {
    if (!pglmm_is_zi(object)) {
      phyr_abort("component = \"zi\" is for zero-inflated models.")
    }
    zi.coefs <- pglmm_zi_coefs(object)
    if (is.null(zi.coefs) || anyNA(zi.coefs$cov)) {
      phyr_abort("component = \"zi\" needs the covariance matrix of the coefficients of zero inflation ",
                 "(models fitted with bayes = FALSE or with covariates in ziformula, by this version ",
                 "of phyr).")
    }
    return(component)
  }
  phyr_abort("emmeans of pglmm() models has the components \"cond\" (fixed effects) and \"zi\" ",
             "(zero inflation); for the mean of the response of zero-inflated models, use ",
             "predict(type = \"response\") or ggeffects.")
}

# The terms of the zero inflation of a model (those of its ziformula, or ~1
# for a constant zi), without the offset
pglmm_emm_zi_terms <- function(object) {
  if (is.null(object$ziformula)) return(stats::terms(stats::as.formula("~1", env = globalenv())))
  terms.zi <- object$zi.terms
  if (is.null(attr(terms.zi, "offset"))) return(terms.zi)
  zi.labels <- attr(terms.zi, "term.labels")
  f <- if (length(zi.labels)) {
    stats::reformulate(zi.labels, intercept = attr(terms.zi, "intercept") == 1, env = environment(terms.zi))
  } else {
    stats::as.formula("~1", env = environment(terms.zi))
  }
  stats::terms(f)
}

# marginaleffects ----

# The coefficients of zero inflation of a zero-inflated model for marginaleffects,
# after the fixed effects, named as in confint() (zi~x), and their joint covariance
# matrix (cov): the mean of the response depends on both. NULL for the other models and for
# bayes = TRUE, or if their covariances are not available (as in
# pglmm_zi_joint())
pglmm_marginaleffects_zi <- function(model) {
  if (pglmm_is_bayes(model)) return(NULL)
  if (pglmm_has_cuts(model)) {
    # (the cutpoints of ordered beta models, cutzero and cutone, and of ordinal models)
    if (is.null(model$cut.Bcov) || anyNA(model$cut.cov) || anyNA(model$cut.Bcov)) return(NULL)
    cut.names <- colnames(model$cut.cov)
    parameter.names <- c(pglmm_coef_names(model), cut.names)
    V <- rbind(cbind(vcov(model), model$cut.Bcov), cbind(t(model$cut.Bcov), model$cut.cov))
    dimnames(V) <- list(parameter.names, parameter.names)
    coefs <- if (model$family == "ordinal") model$cutpoints[cut.names] else unlist(model[cut.names])
    return(list(coef = coefs, cov = V))
  }
  zi.coefs <- pglmm_zi_coefs(model)
  estimable <- model$zi.estimable
  if (!is.null(estimable)) {
    # (separation in a hurdle model: the covariance matrix is only for the predictions that the data determine;
    # get_predict() gives no derivatives, and so no standard errors, for the others)
    zi.coefs$cov <- estimable$cov
    model$zi.Bcov <- matrix(0, length(model$B), length(zi.coefs$coef))
  }
  if (is.null(zi.coefs) || is.null(model$zi.Bcov) || anyNA(zi.coefs$cov) || anyNA(model$zi.Bcov)) return(NULL)
  coefs <- stats::setNames(as.numeric(zi.coefs$coef), paste0("zi~", names(zi.coefs$coef)))
  parameter.names <- c(pglmm_coef_names(model), names(coefs))
  V <- rbind(cbind(vcov(model), model$zi.Bcov), cbind(t(model$zi.Bcov), zi.coefs$cov))
  dimnames(V) <- list(parameter.names, parameter.names)
  list(coef = coefs, cov = V)
}

#' @exportS3Method marginaleffects::get_coef
get_coef.communityPGLMM <- function(model, ...) {
  c(stats::setNames(as.numeric(model$B), pglmm_coef_names(model)), pglmm_marginaleffects_zi(model)$coef)
}

#' @exportS3Method marginaleffects::set_coef
set_coef.communityPGLMM <- function(model, coefs, ...) {
  # (for the derivatives of the predictions in the coefficients, see get_predict())
  if (!is.null(model$zi.estimable)) {
    estimates <- get_coef.communityPGLMM(model)
    model$coefs.changed <- !isTRUE(all.equal(coefs[names(estimates)], estimates, tolerance = 0))
  }
  model$B[] <- coefs[pglmm_coef_names(model)]
  zi.joint <- pglmm_marginaleffects_zi(model)
  zi.names <- names(zi.joint$coef)
  if (length(zi.names) && all(zi.names %in% names(coefs))) {
    if (model$family == "ordinal") {
      model$cutpoints[zi.names] <- unname(coefs[zi.names])
    } else if (model$family == "ordbeta") {
      model[zi.names] <- as.list(unname(coefs[zi.names]))
    } else if (is.null(model$zi.coef)) {
      model$zi <- unname(stats::plogis(coefs[[zi.names]]))
    } else {
      model$zi.coef[] <- coefs[zi.names]
    }
  }
  model
}

#' @exportS3Method marginaleffects::get_vcov
get_vcov.communityPGLMM <- function(model, vcov = NULL, ...) {
  if (isFALSE(vcov)) return(NULL)
  if (!is.null(vcov) && !isTRUE(vcov)) {
    return(pglmm_vcov_arg(model, vcov, coefs = names(get_coef.communityPGLMM(model))))
  }
  # (bayes = TRUE: intervals from the draws of get_predict(), no z tests, as for
  # brms models)
  if (pglmm_is_bayes(model)) return(NULL)
  # (predictions(), comparisons() and slopes() give type and re.form in ...)
  dots <- list(...)
  if ("type" %in% names(dots) && !pglmm_no_ranef(model, dots$re.form) && !isFALSE(getOption("marginaleffects_safe"))) {
    phyr_warn("The estimates of marginaleffects include the random effects (re.form = NULL, its default), but ",
              "their standard errors and intervals have the uncertainty of the fixed effects only. Use re.form = NA ",
              "for the estimates without the random effects, predict(fit, interval = \"confidence\") for predictions with them, ",
              "or a model fitted with bayes = TRUE. options(marginaleffects_safe = FALSE) silences this warning.")
  }
  zi.joint <- pglmm_marginaleffects_zi(model)
  if (is.null(zi.joint)) stats::vcov(model) else zi.joint$cov
}

# Whether re.form leaves out all the random terms (NA or ~0)
pglmm_no_ranef <- function(model, re.form) identical(pglmm_re_form_terms(model, re.form), character(0))

#' @exportS3Method marginaleffects::get_predict
get_predict.communityPGLMM <- function(model, newdata, type = "response", ...) {
  type <- if (is.null(type) || identical(type, "invlink(link)")) "response" else type
  dots <- list(...)
  re.form <- if ("re.form" %in% names(dots)) dots$re.form else NULL
  if (pglmm_is_bayes(model)) {
    nsamp <- if (is.null(dots$nsamp)) 1000L else as.integer(dots$nsamp)
    return(pglmm_marginaleffects_bayes(model, as.data.frame(newdata), type, re.form, nsamp))
  }
  p <- predict(model, newdata = as.data.frame(newdata), type = type, re.form = re.form,
               allow.new.levels = TRUE)
  if (type == "prob") return(pglmm_marginaleffects_prob(model, p, newdata))
  out <- data.frame(estimate = as.numeric(p))
  if (isTRUE(model$coefs.changed) && type %in% c("response", "zprob", "zlink")) {
    # separation in a hurdle model: no derivatives for the rows whose probability of zero is not determined by the
    # data, so that their standard errors, and those of contrasts and averages with them, are missing (infinite
    # values: averages leave out NA)
    Z <- pglmm_zi_X(model, as.data.frame(newdata))$X
    out$estimate[stats::complete.cases(Z) & pglmm_zi_unknown(Z, model$zi.estimable$null)] <- Inf
  }
  if ("rowid" %in% names(newdata)) out$rowid <- newdata$rowid
  out
}

# The probabilities of the categories (p: one column for each) as marginaleffects has them: one row
# for each row of newdata and category (group)
pglmm_marginaleffects_prob <- function(model, p, newdata) {
  n <- nrow(newdata)
  categories <- factor(model$categories, levels = model$categories)
  rows <- if ("rowid" %in% names(newdata)) newdata$rowid else seq_len(n)
  data.frame(rowid = rep(rows, length(categories)), group = rep(categories, each = n), estimate = as.vector(p))
}

# get_predict() of models fitted with bayes = TRUE: samples of the posterior of
# the predictions in the attribute posterior_draws (rows: those of newdata), as
# the methods of marginaleffects for brms and rstanarm models. marginaleffects
# computes the slopes, contrasts and averages of each sample, from several calls
# (e.g. at x and x + h): the samples must be the same ones each time
pglmm_marginaleffects_bayes <- function(model, newdata, type, re.form, nsamp) {
  if (type == "prob") pglmm_check_prob_type(model)
  if (!type %in% c("response", "link", "conditional", "prob")) {
    phyr_abort("marginaleffects of pglmm() models fitted with bayes = TRUE has the types \"response\", ",
               "\"link\", \"conditional\" and \"prob\" (ordinal models).")
  }
  re.terms <- pglmm_re_form_terms(model, re.form)
  no.re <- identical(re.terms, character(0))
  if (!is.null(re.terms) && !no.re) {
    phyr_abort("marginaleffects of pglmm() models fitted with bayes = TRUE needs re.form = NULL (all the ",
               "random terms) or NA (none).")
  }
  grid.values <- pglmm_add_group_cols_newdata(model, newdata)
  samples <- pglmm_fixed_seed(pglmm_bayes_predict_samples(
    model, grid.values, pglmm_predict_X(model, grid.values), in.sample = FALSE, no.re = no.re,
    type = if (type %in% c("response", "prob")) type else "link", allow.new.levels = TRUE,
    cov_ranef = NULL, nsamp = nsamp
  ))
  if (type == "prob") {
    samples <- do.call(rbind, samples)
    dimnames(samples) <- NULL
    p <- apply(samples, 1, pglmm_quantile, 0.5)
    return(structure(pglmm_marginaleffects_prob(model, p, newdata), posterior_draws = samples))
  }
  if (type == "conditional") samples <- family.communityPGLMM(model)$linkinv(samples)
  dimnames(samples) <- NULL
  out <- data.frame(estimate = apply(samples, 1, pglmm_quantile, 0.5))
  if ("rowid" %in% names(newdata)) out$rowid <- newdata$rowid
  attr(out, "posterior_draws") <- samples
  out
}

# effects ----

#' @exportS3Method effects::effSources
effSources.communityPGLMM <- function(mod) {
  fixed <- formula(mod, fixed.only = TRUE)
  b <- fixef(mod)[, 1]
  # the data of the fit are in the call, so that effects does not need to find
  # them where the model was fitted
  list(type = "glm",
       call = as.call(list(as.name("glm"), formula = fixed, data = mod$data)),
       formula = fixed, family = pglmm_effects_family(mod),
       coefficients = b, vcov = vcov(mod))
}

# The family for effects, which fits glm() to the data to have its parts and then sets the coefficients:
# ordinal models: effects on the latent scale, with the category numbers as the response of glm(); hurdle
# Gamma models: the mean of the positive values, with a start that accepts the zeros
pglmm_effects_family <- function(mod) {
  fam <- if (identical(mod$family, "ordinal")) stats::gaussian() else family.communityPGLMM(mod)
  if (identical(mod$family, "ordinal")) {
    fam$initialize <- expression({
      y <- as.numeric(factor(y))
      n <- rep.int(1, nobs)
      mustart <- y
    })
  } else if (identical(mod$family, "hurdle.Gamma")) {
    fam <- stats::Gamma("log")
    fam$initialize <- expression({
      y <- pmax(y, min(y[y > 0]))
      n <- rep.int(1, nobs)
      mustart <- y
    })
  }
  fam
}

# MuMIn ----

# The arguments of the submodels of MuMIn::dredge(): the formula of the fixed
# terms, with the random terms of the global model (as MuMIn does for lme4
# models, makeArgs.merMod())
#' @exportS3Method MuMIn::makeArgs
makeArgs.communityPGLMM <- function(obj, termNames, opt, ...) {
  termNames[termNames %in% opt$interceptLabel] <- "1"
  f <- stats::reformulate(c(if (!opt$intercept) "0" else if (!length(termNames)) "1", termNames),
                          response = opt$response)
  if (!is.null(opt$random)) f <- stats::update.formula(f, opt$random)
  environment(f) <- opt$gmFormulaEnv
  ret <- list(formula = f)
  attr(ret, "problems") <- character(0)
  ret
}

# The terms of the fixed effects that dredge() includes or not. The offset argument of pglmm() is
# added to the formula of the fit as offset(), which was a term to include or
# not too: each model was fitted twice, as the submodels also have the argument.
#' @exportS3Method MuMIn::getAllTerms
getAllTerms.communityPGLMM <- function(x, ...) {
  MuMIn::getAllTerms(if (is.null(x$formula.given)) formula(x) else x$formula.given, ...)
}

# insight and ggeffects ----

# The grouping variables of the random terms, as insight gives them for lme4
# and glmmTMB models: sp for 1|sp__, sp:site for 1|sp__@site (pglmm_compare():
# the implicit term 1|sp__ of the species)
pglmm_insight_random <- function(x) {
  if (inherits(x, "pglmm_compare")) {
    return(list(stats::as.formula(call("~", call("|", 1, as.name(pglmm_sp_var(x)))), env = globalenv())))
  }
  bars <- reformulas::findbars(formula(x))
  unique(lapply(bars, function(b) {
    group.names <- gsub("__", "", deparse1(b[[3]]), fixed = TRUE)
    group.names <- gsub("@", ":", group.names, fixed = TRUE)
    stats::as.formula(paste0("~", deparse1(b[[2]]), " | ", group.names), env = globalenv())
  }))
}

# The grouping variables (columns of data) of the random terms
pglmm_insight_groups <- function(x) {
  unique(unlist(lapply(pglmm_insight_random(x), function(f) all.vars(f[[2]][[3]]))))
}

# The formula of the fixed effects (conditional) and the random terms (random),
# as insight::find_formula() gives them for glmmTMB models
#' @exportS3Method insight::find_formula
find_formula.communityPGLMM <- function(x, verbose = TRUE, ...) {
  random.terms <- pglmm_insight_random(x)
  if (length(random.terms) == 1) random.terms <- random.terms[[1]]
  # (and the ziformula of zero-inflated models, ~1 for a constant zi, as for
  # glmmTMB: ggeffects then finds its variables)
  zf <- if (pglmm_is_zi(x)) {
    if (is.null(x$ziformula)) stats::as.formula("~1", env = globalenv()) else x$ziformula
  }
  out <- list(conditional = formula(x, fixed.only = TRUE), random = if (length(random.terms)) random.terms,
              zero_inflated = zf)
  out <- out[!vapply(out, is.null, TRUE)]
  class(out) <- c("insight_formula", "list")
  out
}

# The transformation of the response: that of log(y) was not found by the default method, so that
# ggeffects::ggpredict() left the predictions on the log scale, unlike those of glmmTMB
#' @exportS3Method insight::find_transformation
find_transformation.communityPGLMM <- function(x, ...) {
  insight::find_transformation(insight::find_terms(x)$response, ...)
}

# The data of the fit (the rows used), as insight::get_data() gives it for
# lm(), lme4 and glmmTMB models: the variables (raw columns of data, e.g. x and
# o for log(x + 5) + offset(log(o))) of the fixed effects and the response, of
# the ziformula, of the weights and the grouping variables of the random terms
#' @exportS3Method insight::get_data
get_data.communityPGLMM <- function(x, source = "environment", verbose = TRUE, ...) {
  d <- as.data.frame(x$data)
  # (in the order of the data given, as fitted(), residuals() and model.frame())
  if (inherits(x, "pglmm_compare")) d <- pglmm_compare_reorder(x, d)
  arg <- function(nm) {
    e <- x$call[[nm]]
    if (is.name(e)) as.character(e) else if (is.character(e) && length(e) == 1) e
  }
  v <- unique(c(all.vars(formula(x, fixed.only = TRUE)),
                if (!is.null(x$ziformula)) all.vars(x$ziformula),
                pglmm_insight_groups(x), arg("weights"), arg("offset")))
  d[intersect(v, names(d))]
}

# insight's information on the model, with zero inflation (insight does not
# recognize the zero-inflated families of phyr by their names)
#' @exportS3Method insight::model_info
model_info.communityPGLMM <- function(x, ...) {
  out <- NextMethod()
  if (pglmm_is_zi(x)) out$is_zero_inflated <- out$is_zeroinf <- TRUE
  if (identical(x$family, "ordinal")) {
    out$is_ordinal <- TRUE
    out$is_binomial <- out$is_logit <- out$is_bernoulli <- FALSE
  }
  out
}

# Predictions of ggeffects::predict_response() and ggeffects::ggpredict()
# (margin = "mean_reference"), as ggeffects makes them for glmmTMB models:
# data_grid with the columns predicted, conf.low and conf.high, on the scale
# of the response (see ?`pglmm-packages`)
#' @exportS3Method ggeffects::get_predictions
get_predictions.communityPGLMM <- function(model, data_grid = NULL, terms = NULL, ci_level = 0.95,
                                           type = NULL, typical = NULL, vcov = NULL, vcov_args = NULL,
                                           condition = NULL, interval = "confidence",
                                           bias_correction = FALSE, link_inverse = NULL,
                                           model_info = NULL, verbose = TRUE, ...) {
  if (is.null(type)) type <- "fixed"
  zi <- pglmm_is_zi(model)
  if (!type %in% c("fixed", "random", "zero_inflated", "zero_inflated_random")) {
    phyr_abort("pglmm() models have the prediction types \"fixed\", \"random\" and, for zero-inflated ",
               "models, \"zero_inflated\" and \"zero_inflated_random\".")
  }
  if (type %in% c("zero_inflated", "zero_inflated_random") && !zi) {
    phyr_abort("type = \"", type, "\" is for zero-inflated models.")
  }
  random <- type %in% c("random", "zero_inflated_random")
  if (random) {
    if (inherits(model, "pglmm_compare")) {
      phyr_abort("pglmm_compare() models have predictions of the fixed effects only (type = \"fixed\").")
    }
    group.names <- pglmm_insight_groups(model)
    miss <- group.names[vapply(group.names, function(v) is.null(data_grid[[v]]) || anyNA(data_grid[[v]]), TRUE)]
    if (length(miss)) {
      phyr_abort("type = \"random\" gives the predictions for the levels of the random terms given in ",
                 "`terms`, which must include the grouping variables of all of them (missing: ",
                 paste(miss, collapse = ", "), "), e.g. terms = c(\"x\", \"", miss[1], " [a, b]\"). ",
                 "type = \"fixed\" gives the predictions of the fixed effects.")
    }
  }
  if (!is.null(vcov) && type != "fixed") {
    phyr_abort("vcov is available for the predictions of the fixed effects only (type = \"fixed\").")
  }
  ci <- !is.null(ci_level) && !is.na(ci_level)
  se <- ci && !pglmm_is_bayes(model)
  # (ordered beta models: the mean of the response, with its values of 0 and 1; ordinal models: the
  # mean of the number of the category)
  linkinv <- if (pglmm_has_cuts(model)) {
    pglmm_linkinv(model$family, model)
  } else {
    family.communityPGLMM(model)$linkinv
  }
  # zero-inflated types: the mean times 1 - zi, as predict(type = "response")
  # (with a ziformula, zi of each row of the grid)
  scale.value <- if (type %in% c("zero_inflated", "zero_inflated_random")) {
    if (is.null(model$zi.coef)) 1 - model$zi else 1 - pglmm_zi_predict(model, as.data.frame(data_grid))
  } else {
    1
  }
  if (ci && pglmm_is_bayes(model)) {
    if (!is.null(vcov)) pglmm_vcov_arg(model, vcov) # (its error)
    # credible intervals from the samples of the posterior (see
    # predict.communityPGLMM()): of the linear predictor, transformed, or for
    # the zero-inflated types, of the mean (1 - zi) mu
    is.zi.type <- type %in% c("zero_inflated", "zero_inflated_random")
    p <- predict(model, newdata = as.data.frame(data_grid), re.form = if (random) NULL else NA,
                 type = if (is.zi.type) "response" else "link", se.fit = TRUE, interval = "credible",
                 level = ci_level, allow.new.levels = TRUE)
    tr <- if (is.zi.type) identity else linkinv
    data_grid$predicted <- tr(as.numeric(p$fit[, "Y_hat"]))
    data_grid$conf.low <- tr(as.numeric(p$fit[, "lower"]))
    data_grid$conf.high <- tr(as.numeric(p$fit[, "upper"]))
    if (!is.zi.type) attr(data_grid, "std.error") <- as.numeric(p$se.fit)
    if (identical(interval, "prediction") && verbose) {
      phyr_inform("Prediction intervals are not available for models fitted with bayes = TRUE; these are ",
                  "credible intervals.")
    }
    attr(data_grid, "prediction.interval") <- FALSE
    return(data_grid)
  }
  if (se && type %in% c("zero_inflated", "zero_inflated_random")) {
    # the intervals of predict(type = "response") of the mean (1 - zi) mu, with
    # the uncertainty of zi (they had zi fixed at its estimate)
    p <- predict(model, newdata = as.data.frame(data_grid), re.form = if (random) NULL else NA,
                 type = "response", interval = "confidence", level = ci_level,
                 allow.new.levels = TRUE)
    data_grid$predicted <- as.numeric(p[, "Y_hat"])
    data_grid$conf.low <- as.numeric(p[, "lower"])
    data_grid$conf.high <- as.numeric(p[, "upper"])
    if (identical(interval, "prediction") && verbose) {
      phyr_inform("Prediction intervals are available for gaussian models; these are confidence intervals.")
    }
    attr(data_grid, "prediction.interval") <- FALSE
    return(data_grid)
  }
  p <- predict(model, newdata = as.data.frame(data_grid), re.form = if (random) NULL else NA,
               type = "link", se.fit = se, allow.new.levels = TRUE)
  fit <- as.numeric(if (se) p$fit[, 1] else p[, 1])
  data_grid$predicted <- scale.value * linkinv(fit)
  pred.interval <- FALSE
  if (se) {
    s <- as.numeric(p$se.fit)
    if (!is.null(vcov)) {
      X <- pglmm_predict_X(model, pglmm_add_group_cols_newdata(model, as.data.frame(data_grid)))$X
      s <- sqrt(pmax(rowSums((X %*% pglmm_vcov_arg(model, vcov, vcov_args)) * X), 0))
    }
    if (identical(interval, "prediction")) {
      if (model$family == "gaussian") {
        s <- sqrt(s^2 + stats::sigma(model)^2)
        pred.interval <- TRUE
      } else if (verbose) {
        phyr_inform("Prediction intervals are available for gaussian models; these are confidence intervals.")
      }
    }
    z <- stats::qnorm((1 + ci_level) / 2)
    data_grid$conf.low <- scale.value * linkinv(fit - z * s)
    data_grid$conf.high <- scale.value * linkinv(fit + z * s)
    attr(data_grid, "std.error") <- s
  } else {
    data_grid$conf.low <- data_grid$conf.high <- NA_real_
  }
  attr(data_grid, "prediction.interval") <- pred.interval
  data_grid
}

# DHARMa ----

# DHARMa compares the simulations with the response of the rows of the fit: with
# na.action = na.exclude, simulate(), predict() and residuals() have rows of NA
# for the others, with which it stopped. simulateREs (DHARMa >= 0.5.0): "unconditional" for new values of
# the random effects, which its default method ignores (re.form, if given, is used instead)
#' @exportS3Method DHARMa::getSimulations
getSimulations.communityPGLMM <- function(object, nsim = 1, simulateREs = "conditional", ...) {
  dot.args <- list(...)
  if (identical(simulateREs[1], "unconditional") && "re.form" %nin% names(dot.args)) dot.args$re.form <- NA
  default.method <- utils::getS3method("getSimulations", "default", envir = asNamespace("DHARMa"))
  if (pglmm_na_pad(object)) object <- pglmm_na_strip(object)
  do.call(default.method, c(list(object, nsim = nsim), dot.args))
}

# The model refitted to a simulated response (newresp: a column of simulate(), for the rows of the fit), for
# simulateResiduals(refit = TRUE). ...: the arguments of simulateResiduals() for the simulations, not used
#' @exportS3Method DHARMa::getRefit
getRefit.communityPGLMM <- function(object, newresp, ...) {
  if (!pglmm_refit_stored(object)) {
    phyr_abort("refit = TRUE is not available for models fitted with the argument random.effects.")
  }
  object <- pglmm_na_strip(object)
  dat <- object$data
  if (length(newresp) != nrow(dat)) phyr_abort("The new response should have one value for each row used in the fit.")
  # (pglmm_compare(): the simulations are in the order of the rows of the data given, the fit in that of the tips)
  rows <- seq_along(newresp)
  if (inherits(object, "pglmm_compare")) rows <- as.vector(pglmm_compare_reorder(object, rows))
  dat$.pglmm_ysim <- NA_real_
  dat$.pglmm_ysim[rows] <- as.vector(newresp)
  size <- if (pglmm_trials_family(object$family)) rep_len(pglmm_binomial_size(object), nrow(dat)) else 1
  dat$.pglmm_size <- size
  pglmm_refit(object, formula = pglmm_sim_formula(object, size), data = dat)
}

# (the categories of ordinal models as numbers, as their simulations)
#' @exportS3Method DHARMa::getObservedResponse
getObservedResponse.communityPGLMM <- function(object, ...) {
  if (identical(object$family, "ordinal")) return(as.numeric(pglmm_na_strip(object)$Y))
  if (pglmm_na_pad(object)) return(DHARMa::getObservedResponse(pglmm_na_strip(object), ...))
  NextMethod()
}

#' @exportS3Method DHARMa::getFitted
getFitted.communityPGLMM <- function(object, ...) {
  if (pglmm_na_pad(object)) return(DHARMa::getFitted(pglmm_na_strip(object), ...))
  NextMethod()
}

#' @exportS3Method DHARMa::getResiduals
getResiduals.communityPGLMM <- function(object, ...) {
  if (pglmm_na_pad(object)) return(DHARMa::getResiduals(pglmm_na_strip(object), ...))
  NextMethod()
}

# parameters and performance ----

# parameters::model_parameters() (also used by sjPlot::tab_model() and
# modelsummary), with the columns it has for glmmTMB models, from tidy():
# standard deviations of the random terms, with the names of the terms as Group.
# bayes = TRUE: posterior means and standard deviations, without tests
#' @exportS3Method parameters::model_parameters
model_parameters.communityPGLMM <- function(model, ci = 0.95, effects = "all", component = "all",
                                            exponentiate = FALSE, ci_random = NULL, keep = NULL,
                                            drop = NULL, verbose = TRUE, ...) {
  effects <- match.arg(effects, c("all", "fixed", "random"))
  component <- match.arg(component, c("all", "conditional", "zi", "zero_inflated"))
  bayes <- pglmm_is_bayes(model)
  if (!is.null(list(...)$vcov)) {
    phyr_abort("model_parameters() of pglmm() models has no vcov argument: the standard errors are those of the fit.")
  }
  has.ci <- !is.null(ci) && !anyNA(ci)
  if (has.ci && length(ci) > 1) phyr_abort("ci should be one confidence level, e.g. 0.95.")
  exponentiate <- isTRUE(exponentiate) ||
    identical(exponentiate, "nongaussian") && model$family != "gaussian"
  columns <- function(td) {
    zi <- if (is.null(td$component)) FALSE else td$component == "zi"
    out <- data.frame(Parameter = td$term, Coefficient = td$estimate, SE = td$std.error,
                      stringsAsFactors = FALSE)
    if (has.ci) {
      out$CI <- ci
      out$CI_low <- if (is.null(td$conf.low)) NA_real_ else td$conf.low
      out$CI_high <- if (is.null(td$conf.high)) NA_real_ else td$conf.high
    }
    # (bayes = TRUE: missing; sjPlot::plot_model() needs the columns)
    out$z <- td$statistic
    out$df_error <- ifelse(is.na(td$statistic), NA_real_, Inf)
    out$p <- td$p.value
    out$Effects <- ifelse(td$effect == "fixed", "fixed", "random")
    out$Group <- ifelse(is.na(td$group), "", td$group)
    out$Component <- ifelse(zi, "zero_inflated", "conditional")
    out
  }
  out <- list()
  if (effects != "random") {
    out$fixed <- columns(tidy(model, effects = "fixed", conf.int = has.ci,
                              conf.level = if (has.ci) ci else 0.95, exponentiate = exponentiate))
  }
  if (effects != "fixed" && component %in% c("all", "conditional")) {
    # (profile likelihood intervals need several fits: only if asked for)
    ran.ci <- has.ci && (bayes || isTRUE(ci_random))
    td <- tidy(model, effects = "ran_pars", conf.int = ran.ci, conf.level = if (has.ci) ci else 0.95,
               labels = "broom.mixed")
    td$term <- sub("^cor__(.*)[.]([^.]*)$", "Cor (\\1~\\2)", td$term)
    td$term <- sub("^sd__Observation$", "SD (Observations)", td$term)
    td$term <- sub("^sd__[(]Intercept[)]$", "SD (Intercept)", td$term)
    td$term <- sub("^sd__(.*)$", "SD (\\1)", td$term)
    out$random <- columns(td)
  }
  out <- do.call(rbind, unname(out))
  if (component != "all") {
    out <- out[out$Component == if (component == "conditional") "conditional" else "zero_inflated", , drop = FALSE]
  }
  if (!is.null(keep)) out <- out[grepl(paste(keep, collapse = "|"), out$Parameter), , drop = FALSE]
  if (!is.null(drop)) out <- out[!grepl(paste(drop, collapse = "|"), out$Parameter), , drop = FALSE]
  rownames(out) <- NULL
  link <- family.communityPGLMM(model)$link
  fixed.names <- pglmm_coef_names(model)
  attributes(out) <- c(attributes(out), list(
    pretty_names = stats::setNames(fixed.names, fixed.names), ci = if (has.ci) ci,
    ci_method = if (bayes) "ETI" else "Wald", verbose = verbose, exponentiate = exponentiate,
    ordinal_model = FALSE, linear_model = model$family == "gaussian", mixed_model = TRUE,
    n_obs = nrow(model$X), model_class = class(model)[1], bootstrap = FALSE, iterations = NULL,
    ignore_group = TRUE, ran_pars = TRUE, show_summary = FALSE, log_link = link == "log",
    logit_link = link == "logit", test_statistic = if (!bayes) "z-statistic",
    model_formula = deparse1(formula(model, fixed.only = TRUE)),
    coefficient_name = switch(link, log = if (exponentiate) "IRR" else "Log-Mean",
                              logit = if (exponentiate) "Odds Ratio" else "Log-Odds", "Coefficient"),
    zi_coefficient_name = if (exponentiate) "Odds Ratio" else "Log-Odds",
    digits = 2, p_digits = 3, footer_digits = 3
  ))
  class(out) <- c("parameters_model", "see_parameters_model", "data.frame")
  out
}

# (the default method gave the squared correlation of the data and the fitted
# values, as for a model without random terms)
#' @exportS3Method performance::r2
r2.communityPGLMM <- function(model, ...) {
  phyr_abort("performance::r2() has no R2 for pglmm() models. Use rr2::R2() (for counts, rr2::R2_lik()).")
}
