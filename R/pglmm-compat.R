# Methods for other packages: emmeans, marginaleffects, effects, MuMIn,
# ggeffects and insight (all in
# Suggests; their generics are registered when the packages are installed,
# with @exportS3Method pkg::generic), and the base methods terms() and
# model.matrix() that they (and other packages) use. All of them work with the
# fixed effects of the model: estimated marginal means, marginal effects and
# effect plots of the fixed effects, with the random effects at zero (as for
# lme4 and glmmTMB models), on the scale of the link function or of the
# response.

#' Terms and model matrix of the fixed effects of a PGLMM
#'
#' `terms()` gives the terms object of the fixed effects of a model fitted by
#' [pglmm()] or [pglmm_compare()], and `model.matrix()` its design matrix of the
#' fixed effects. They are used, with [vcov()][vcov.communityPGLMM()] and
#' [fixef()][fixef.communityPGLMM()], by packages such as emmeans,
#' marginaleffects and effects, which work with `pglmm()` models (see Details).
#'
#' @details
#' Estimated marginal means and contrasts with `emmeans::emmeans()`, marginal
#' effects and predictions with the marginaleffects package (e.g.
#' `marginaleffects::avg_slopes()`, `marginaleffects::predictions()`), and
#' effect plots with `effects::Effect()` and `effects::allEffects()` work with
#' models fitted with `bayes = FALSE`. They use the fixed effects and their
#' covariance matrix, with the random effects at zero, as for `lme4` models;
#' with marginaleffects, use `re.form = NA` for predictions without the random
#' effects (the default, `re.form = NULL`, gives predictions conditional on the
#' estimated random effects for the levels in the data). Degrees of freedom are
#' asymptotic (z tests), as with `glmmTMB()`.
#'
#' marginaleffects accepts only the model classes it knows: until it knows
#' those of phyr, set `options(marginaleffects_model_classes = "communityPGLMM")`
#' before using it with `pglmm()` models.
#'
#' Other packages that work with these models, through `coef()`, `vcov()`,
#' `terms()`, `model.matrix()`, `logLik()`, `nobs()` and `update()`: Wald tests
#' of the terms with `car::Anova()` and of linear hypotheses with
#' `car::linearHypothesis()`; multiple comparisons with `multcomp::glht()`;
#' likelihood ratio tests with `lmtest::lrtest()`; model selection and
#' averaging with `MuMIn::dredge()` (with `options(na.action = "na.fail")`),
#' `MuMIn::model.sel()` and `MuMIn::model.avg()`, which keep the random terms
#' of the global model in all the submodels.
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
#' the joint posterior, which takes a few seconds or more; `ci_level = NA`
#' gives the predictions without intervals).
#' `ggeffects::ggemmeans()` (`margin = "marginalmeans"`) works through
#' emmeans.
#'
#' performance does not know these models: `performance::r2()` and
#' `performance::icc()` do not give the values of mixed models. For R2 of these
#' models, use `rr2::R2()`.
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

pglmm_compat_check <- function(object, pkg) {
  if (pglmm_is_bayes(object)) {
    phyr_abort(pkg, " is available for models fitted with bayes = FALSE.")
  }
  invisible(NULL)
}

# emmeans ----

#' @exportS3Method emmeans::recover_data
recover_data.communityPGLMM <- function(object, data = NULL, component = "cond", ...) {
  pglmm_compat_check(object, "emmeans")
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
  if (component == "zi") {
    # the coefficients of zero inflation (logit scale), as glmmTMB
    zi.coefs <- pglmm_zi_coefs(object)
    X <- stats::model.matrix(trms, mframe, contrasts.arg = object$zi.contrasts)
    misc <- emmeans::.std.link.labels(stats::binomial(), list())
    return(list(X = X, bhat = zi.coefs$coef, nbasis = estimability::all.estble, V = zi.coefs$cov,
                dffun = function(k, dfargs) Inf, dfargs = list(), misc = misc))
  }
  X <- stats::model.matrix(trms, mframe, contrasts.arg = attr(object$X, "contrasts"))
  bhat <- fixef(object)[, 1]
  V <- vcov(object)
  misc <- emmeans::.std.link.labels(family.communityPGLMM(object), list())
  list(X = X, bhat = bhat, nbasis = estimability::all.estble, V = V,
       dffun = function(k, dfargs) Inf, dfargs = list(), misc = misc)
}

# The component of the model for emmeans: "cond" (the fixed effects, on the
# scale of the link) or, for zero-inflated models fitted with bayes = FALSE,
# "zi" (the coefficients of zero inflation, logit scale); an error for others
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
                 "(models fitted with bayes = FALSE, by this version of phyr).")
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

#' @exportS3Method marginaleffects::get_coef
get_coef.communityPGLMM <- function(model, ...) {
  pglmm_compat_check(model, "marginaleffects")
  stats::setNames(as.numeric(model$B), rownames(model$B))
}

#' @exportS3Method marginaleffects::set_coef
set_coef.communityPGLMM <- function(model, coefs, ...) {
  model$B[, 1] <- coefs[rownames(model$B)]
  model
}

#' @exportS3Method marginaleffects::get_vcov
get_vcov.communityPGLMM <- function(model, ...) {
  vcov(model)
}

#' @exportS3Method marginaleffects::get_predict
get_predict.communityPGLMM <- function(model, newdata, type = "response", ...) {
  type <- if (is.null(type) || identical(type, "invlink(link)")) "response" else type
  dots <- list(...)
  re.form <- if ("re.form" %in% names(dots)) dots$re.form else NULL
  p <- predict(model, newdata = as.data.frame(newdata), type = type, re.form = re.form,
               allow.new.levels = TRUE)
  out <- data.frame(estimate = as.numeric(p))
  if ("rowid" %in% names(newdata)) out$rowid <- newdata$rowid
  out
}

# effects ----

#' @exportS3Method effects::effSources
effSources.communityPGLMM <- function(mod) {
  pglmm_compat_check(mod, "effects")
  fixed <- formula(mod, fixed.only = TRUE)
  b <- fixef(mod)[, 1]
  # the data of the fit are in the call, so that effects does not need to find
  # them where the model was fitted
  list(type = "glm",
       call = as.call(list(as.name("glm"), formula = fixed, data = mod$data)),
       formula = fixed, family = family.communityPGLMM(mod),
       coefficients = b, vcov = vcov(mod))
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

# insight and ggeffects ----

# The grouping variables of the random terms, as insight gives them for lme4
# and glmmTMB models: sp for 1|sp__, sp:site for 1|sp__@site (pglmm_compare():
# the implicit term 1|sp__ of the species)
pglmm_insight_random <- function(x) {
  if (inherits(x, "pglmm_compare")) return(list(~ 1 | sp))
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

# The data of the fit (the rows used), as insight::get_data() gives it for
# lm(), lme4 and glmmTMB models: the variables (raw columns of data, e.g. x and
# o for log(x + 5) + offset(log(o))) of the fixed effects and the response, of
# the ziformula, of the weights and the grouping variables of the random terms
#' @exportS3Method insight::get_data
get_data.communityPGLMM <- function(x, source = "environment", verbose = TRUE, ...) {
  d <- as.data.frame(x$data)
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
  out
}

# Predictions of ggeffects::predict_response() and ggeffects::ggpredict()
# (margin = "mean_reference"), as ggeffects makes them for glmmTMB models:
# data_grid with the columns predicted, conf.low and conf.high, on the scale
# of the response (see ?pglmm-terms)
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
  ci <- !is.null(ci_level) && !is.na(ci_level)
  se <- ci && !pglmm_is_bayes(model)
  linkinv <- family.communityPGLMM(model)$linkinv
  # zero-inflated types: the mean times 1 - zi, as predict(type = "response")
  # (with a ziformula, zi of each row of the grid)
  scale <- if (type %in% c("zero_inflated", "zero_inflated_random")) {
    if (is.null(model$zi.coef)) 1 - model$zi else 1 - pglmm_zi_predict(model, as.data.frame(data_grid))
  } else {
    1
  }
  if (ci && pglmm_is_bayes(model)) {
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
  data_grid$predicted <- scale * linkinv(fit)
  pred.interval <- FALSE
  if (se) {
    s <- as.numeric(p$se.fit)
    if (identical(interval, "prediction")) {
      if (model$family == "gaussian") {
        s <- sqrt(s^2 + stats::sigma(model)^2)
        pred.interval <- TRUE
      } else if (verbose) {
        phyr_inform("Prediction intervals are available for gaussian models; these are confidence intervals.")
      }
    }
    z <- stats::qnorm((1 + ci_level) / 2)
    data_grid$conf.low <- scale * linkinv(fit - z * s)
    data_grid$conf.high <- scale * linkinv(fit + z * s)
    attr(data_grid, "std.error") <- s
  } else {
    data_grid$conf.low <- data_grid$conf.high <- NA_real_
  }
  attr(data_grid, "prediction.interval") <- pred.interval
  data_grid
}
