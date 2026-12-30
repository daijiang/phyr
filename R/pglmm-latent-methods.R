# Methods of models with latent factors (class "pglmm_latent", see R/pglmm-latent.R) ----
#
# Most of them are those of the other models, applied to the model without factors with the estimates of
# the model with factors (pglmm_latent_model()): given the loadings and scores, the
# factors are an offset of the linear predictor.

# The fit without factors (class communityPGLMM) with the estimates of object. The factors are in its
# offset (factors = TRUE) or left out of the linear predictor (e.g. for predictions)
pglmm_latent_model <- function(object, factors = TRUE) {
  model <- object$base
  gaussian <- !is.null(object$s2resid)
  model$B[] <- object$B
  se <- sqrt(diag(object$B.cov))
  model$B.cov <- object$B.cov
  model$B.se[] <- se
  model$B.zscore[] <- object$B / se
  model$B.pvalue[] <- 2 * stats::pnorm(-abs(object$B / se))
  # (gaussian models: relative to the residual standard deviation, except this one)
  relative <- if (gaussian) object$s2 / as.numeric(object$s2resid) else object$s2
  model$sparse$theta[] <- sqrt(relative[seq_along(model$sparse$theta)])
  model$ss[] <- c(sqrt(relative), if (gaussian) sqrt(object$s2resid))
  model$s2r[] <- object$s2[names(model$s2r)]
  model$s2n[] <- object$s2[names(model$s2n)]
  model$sparse$u[] <- object$u
  if (!is.null(object$u.obs)) model$sparse$u.obs[] <- object$u.obs
  if (gaussian) model$s2resid[] <- object$s2resid
  if (!is.null(object$phi)) {
    spec <- pglmm_latent_spec(object$family, model$Y)
    value <- spec$disp$value(object$phi)
    model[spec$disp$name] <- as.list(value)
    model$sparse$phi <- object$phi
  }
  model$logLik <- object$logLik
  model$df <- object$df
  model$AIC <- -2 * object$logLik + 2 * object$df
  model$BIC <- -2 * object$logLik + log(object$nobs) * object$df
  offset <- pglmm_offset(model)
  if (factors) offset <- offset + pglmm_latent_part(object)
  eta <- if (factors) object$eta else object$eta - pglmm_latent_part(object)
  model$offset <- rep_len(offset, nrow(model$X))
  model$H[] <- (if (gaussian) as.numeric(model$Y) - offset - as.vector(model$X %*% model$B) else NA_real_)
  if (!gaussian) {
    model$eta <- eta
    model$mu[] <- pglmm_family_spec(object$family)$linkinv(eta)
  }
  # (what depends on the fit without factors)
  model[c("B.cov.scaled", "B.cov.given", "par.cov", "cut.cov", "cut.Bcov")] <- NULL
  model
}

# The part of the factors in the linear predictor of the rows of the fit
pglmm_latent_part <- function(object, scores = object$scores) {
  data <- object$base$data
  species <- match(as.character(data[[object$latent$species]]), rownames(object$loadings))
  site <- match(as.character(data[[object$latent$site]]), rownames(object$scores))
  part <- rowSums(object$loadings[species, , drop = FALSE] * scores[site, , drop = FALSE])
  # (species without loadings)
  unname(ifelse(is.na(part), 0, part))
}

#' Methods for models with latent factors
#'
#' Methods for the models fitted by [pglmm()] with latent factors ([pglmm_latent()]). Those that are
#' not described here give the same as for the other models fitted by [pglmm()]
#' ([fixef()], [ranef()], [VarCorr()], [residuals.communityPGLMM()], ...).
#'
#' The standard errors of the fixed effects (`summary()`, `fixef()`, `vcov()`, `confint()`,
#' `tidy()`) include the uncertainty of the variances and of the loadings. As those of the other models, they
#' are too small with few species or sites. They are given the number of factors and the prior of the
#' loadings.
#'
#' `AIC()` and `BIC()` use the log-likelihood without the prior, and the number of loadings, although
#' the prior makes the effective number of parameters smaller. Compare the number of factors with the element
#' `factors` of the model instead (see [pglmm_latent()]). Likelihood ratio tests (`anova()`) are not
#' available, as the loadings are not maximum likelihood estimates.
#'
#' `confint()` has no intervals of the variances. For those of the covariances
#' among species, use [pglmm_associations()].
#'
#' @param object,x,formula A model fitted by [pglmm()] with `latent`.
#' @param re.form `simulate()`: `NULL` (the default) for simulations given the estimated random effects and
#'   the scores of the sites, or `NA` for new random effects and new scores (with the estimated loadings).
#' @param nsim,seed The number of simulated data sets, and the seed of the random number generator.
#' @param parm The names or numbers of fixed effects. All of them if missing.
#' @param level,conf.level The level of the confidence intervals.
#' @param effects `tidy()`: `"fixed"`, `"ran_pars"` (variances) or both.
#' @param conf.int `tidy()`: whether to add the confidence intervals of the fixed effects.
#' @param newdata,type.predict `augment()`: as `newdata` and `type` of `predict()`, see [pglmm_latent()].
#' @param formula. Changes to the formula. `update(m, latent = NULL)` fits the model without factors.
#' @param evaluate If `FALSE`, `update()` returns the call.
#' @param digits The number of significant digits.
#' @param ... For the methods of the other models, e.g. `type` of [residuals.communityPGLMM()].
#' @return As those of the other models. `ranef()` also has the scores of the sites, as the terms
#'   `factor1|site`, ..., without standard errors. `augment()` has the columns `.fitted`, `.resid` and
#'   `.fixed` (without the random effects and factors).
#' @name pglmm_latent-methods
#' @examples
#' \donttest{
#' set.seed(1)
#' d <- expand.grid(sp = paste0("sp", 1:12), site = paste0("s", 1:40))
#' d$x <- rnorm(40)[d$site]
#' d$y <- rpois(nrow(d), exp(0.5 + 0.3 * d$x + rnorm(12, 0, 0.8)[d$sp] * rnorm(40)[d$site]))
#' m <- pglmm(y ~ x + (1 | sp), data = d, family = "poisson", add.obs.re = FALSE,
#'            latent = pglmm_latent(~ sp | site, k = 1))
#' summary(m)
#' confint(m)
#' head(residuals(m))
#' head(ranef(m)[["factor1|site"]])
#' # new data sets, with other sites
#' head(simulate(m, nsim = 2, seed = 1, re.form = NA))
#' }
NULL

#' @rdname pglmm_latent-methods
#' @export
summary.pglmm_latent <- function(object, digits = max(3, getOption("digits") - 3), ...) {
  structure(list(fit = object, coefficients = fixef(object), varcor = VarCorr(object), digits = digits),
            class = "summary.pglmm_latent")
}

#' @export
print.summary.pglmm_latent <- function(x, digits = x$digits, ...) {
  object <- x$fit
  model <- pglmm_latent_model(object)
  pglmm_latent_print_title(object, digits)
  cat("\nFormula: ", deparse1(formula(model)), "\n\n", sep = "")
  print(c(logLik = model$logLik, AIC = model$AIC, BIC = model$BIC), digits = digits)
  pglmm_print_disp(model, digits)
  cat("\nRandom effects:\n")
  print(x$varcor, digits = digits)
  cat("\nMean variance of the species due to each factor:\n")
  print(colMeans(object$loadings^2), digits = digits)
  cat("\nFixed effects:\n")
  stats::printCoefmat(x$coefficients, digits = digits, P.values = TRUE, has.Pvalue = TRUE)
  if (object$convcode != 0) cat("The optimizer did not converge.\n")
  cat("\n")
  invisible(x)
}

#' @rdname pglmm_latent-methods
#' @export
fixef.pglmm_latent <- function(object, ...) fixef(pglmm_latent_model(object))

#' @rdname pglmm_latent-methods
#' @export
coef.pglmm_latent <- function(object, ...) object$B[, 1]

#' @rdname pglmm_latent-methods
#' @export
vcov.pglmm_latent <- function(object, ...) object$B.cov

#' @rdname pglmm_latent-methods
#' @export
confint.pglmm_latent <- function(object, parm, level = 0.95, ...) {
  names.fixed <- rownames(object$B)
  if (missing(parm) || identical(parm, "fixed")) parm <- names.fixed
  if (is.numeric(parm)) parm <- names.fixed[parm]
  if (anyNA(parm) || !all(parm %in% names.fixed)) {
    phyr_abort("confint() of models with latent factors only has the intervals of the fixed effects: ",
               paste(names.fixed, collapse = ", "), ". See pglmm_associations() for the covariances among species.")
  }
  stats::confint(pglmm_latent_model(object), parm = parm, level = level)
}

#' @rdname pglmm_latent-methods
#' @export
VarCorr.pglmm_latent <- function(x, ...) VarCorr(pglmm_latent_model(x))

#' @rdname pglmm_latent-methods
#' @export
ranef.pglmm_latent <- function(object, ...) {
  if (!is.null(list(...)$condVar) && !isFALSE(list(...)$condVar)) {
    phyr_abort("The standard errors of the random effects (condVar) are not available with latent factors.")
  }
  out <- ranef(pglmm_latent_model(object))
  for (j in colnames(object$scores)) {
    values <- data.frame(rownames(object$scores), object$scores[, j], stringsAsFactors = FALSE)
    out[[paste0(j, "|", object$latent$site)]] <- stats::setNames(values, c(object$latent$site, "estimate"))
    rownames(out[[length(out)]]) <- NULL
  }
  out
}

#' @rdname pglmm_latent-methods
#' @export
fitted.pglmm_latent <- function(object, ...) stats::fitted(pglmm_latent_model(object))

#' @rdname pglmm_latent-methods
#' @export
residuals.pglmm_latent <- function(object, ...) stats::residuals(pglmm_latent_model(object), ...)

#' @rdname pglmm_latent-methods
#' @export
simulate.pglmm_latent <- function(object, nsim = 1, seed = NULL, re.form = NULL, ...) {
  if (is.null(re.form)) return(stats::simulate(pglmm_latent_model(object), nsim = nsim, seed = seed, ...))
  if (!(identical(re.form, NA) || (inherits(re.form, "formula") && identical(deparse(re.form), "~0")))) {
    phyr_abort("re.form should be NULL or NA with latent factors.")
  }
  if (!is.null(list(...)$newdata)) phyr_abort("simulate() with newdata is not available with re.form = NA and latent factors.")
  if (!is_whole_number(nsim) || nsim < 1) {
    phyr_abort("nsim, the number of simulated data sets, should be a positive integer.")
  }
  # (the random number generator: as in simulate.communityPGLMM())
  if (!exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) stats::runif(1)
  rng <- old <- get(".Random.seed", envir = .GlobalEnv)
  if (!is.null(seed)) {
    on.exit(assign(".Random.seed", old, envir = .GlobalEnv))
    set.seed(seed)
    rng <- structure(seed, kind = as.list(RNGkind()))
  }
  model <- pglmm_latent_model(object, factors = FALSE)
  eta <- as.vector(model$X %*% model$B) + pglmm_offset(model) + pglmm_sim_ranef(model, nsim)
  for (i in seq_len(nsim)) {
    eta[, i] <- eta[, i] + pglmm_latent_part(object, scores = matrix(stats::rnorm(length(object$scores)), nrow(object$scores)))
  }
  sim <- pglmm_simulate_response(model, as.matrix(eta))
  rownames(sim) <- names(stats::fitted(pglmm_na_strip(model)))
  pglmm_sim_frame(pglmm_napad(model, sim), rng)
}

#' @rdname pglmm_latent-methods
#' @export
update.pglmm_latent <- function(object, formula., ..., evaluate = TRUE) {
  # (called again from where update() was, whose variables it looks for)
  update.call <- match.call()
  update.call[[1]] <- quote(stats::update)
  update.call$object <- object$base
  eval(update.call, parent.frame())
}

#' @rdname pglmm_latent-methods
#' @export
nobs.pglmm_latent <- function(object, ...) object$nobs

#' @rdname pglmm_latent-methods
#' @export
logLik.pglmm_latent <- function(object, ...) {
  structure(object$logLik, df = object$df, nobs = object$nobs, class = "logLik")
}

#' @rdname pglmm_latent-methods
#' @export
deviance.pglmm_latent <- function(object, ...) -2 * object$logLik

#' @rdname pglmm_latent-methods
#' @export
df.residual.pglmm_latent <- function(object, ...) object$nobs - object$df

#' @rdname pglmm_latent-methods
#' @export
sigma.pglmm_latent <- function(object, ...) stats::sigma(pglmm_latent_model(object))

#' @rdname pglmm_latent-methods
#' @export
family.pglmm_latent <- function(object, ...) stats::family(pglmm_latent_model(object))

#' @rdname pglmm_latent-methods
#' @export
formula.pglmm_latent <- function(x, ...) stats::formula(x$base, ...)

#' @rdname pglmm_latent-methods
#' @export
terms.pglmm_latent <- function(x, ...) stats::terms(x$base, ...)

#' @rdname pglmm_latent-methods
#' @export
model.frame.pglmm_latent <- function(formula, ...) stats::model.frame(formula$base, ...)

#' @rdname pglmm_latent-methods
#' @export
model.matrix.pglmm_latent <- function(object, ...) stats::model.matrix(object$base, ...)

#' @rdname pglmm_latent-methods
#' @export
weights.pglmm_latent <- function(object, ...) stats::weights(object$base, ...)

#' @rdname pglmm_latent-methods
#' @export
anova.pglmm_latent <- function(object, ...) {
  phyr_abort("anova() is not available with latent factors: their loadings are not maximum likelihood estimates. ",
             "See the element factors of the model for the support of the number of factors.")
}

#' @rdname pglmm_latent-methods
#' @export
tidy.pglmm_latent <- function(x, effects = c("fixed", "ran_pars"), conf.int = FALSE, conf.level = 0.95, ...) {
  effects <- match.arg(effects, c("fixed", "ran_pars"), several.ok = TRUE)
  model <- pglmm_latent_model(x)
  out <- lapply(effects, function(effect) {
    d <- generics::tidy(model, effects = effect, conf.int = conf.int && effect == "fixed", conf.level = conf.level, ...)
    if (conf.int && effect != "fixed") d[c("conf.low", "conf.high")] <- NA_real_
    d
  })
  do.call(rbind, out)
}

#' @rdname pglmm_latent-methods
#' @export
glance.pglmm_latent <- function(x, ...) cbind(generics::glance(pglmm_latent_model(x)), k = ncol(x$loadings))

#' @rdname pglmm_latent-methods
#' @export
augment.pglmm_latent <- function(x, newdata = NULL, type.predict = c("link", "response"), ...) {
  type.predict <- match.arg(type.predict)
  if (!is.null(newdata)) {
    out <- as.data.frame(newdata)
    out$.fitted <- stats::predict(x, newdata = newdata, type = type.predict)
    return(out)
  }
  out <- generics::augment(pglmm_latent_model(x), type.predict = type.predict, ...)
  # (without the factors, which are in the offset of the model above)
  out$.fixed <- pglmm_predicted_values(pglmm_latent_model(x, factors = FALSE), re.form = NA, type = type.predict)$Y_hat
  out
}
