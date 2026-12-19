# Fitted and predicted values, residuals and simulations of fitted models ----

#' Predicted values of PGLMM
#'
#' \code{pglmm_predicted_values} calculates the predicted values of Y. By
#' default, they are on the scale of the linear predictor (i.e. in the
#' transformed space of the link function, e.g. logit for binomial and log for
#' poisson models, for the families other than gaussian).
#'
#' @rdname pglmm-predicted-values
#' @param x A fitted model with class communityPGLMM.
#' @param gaussian.pred When family is gaussian and `bayes = FALSE`, which type
#'   of prediction to calculate? Option `nearest_node` (default) gives the
#'   fitted values conditional on the estimated random effects (i.e. Xb + Zu,
#'   with u from [ranef()]), which is the same as `fitted()` or `predict()` of
#'   `lme4`. Option `tip_rm` gives leave-one-out predictions: each data point is
#'   removed, then predicted with the remaining ones (i.e. Xb plus the
#'   prediction of its residual given the residuals of all other data points).
#' @param re.form (formula, `NULL`, or `NA`) specify which random effects to condition on when predicting.
#' If `NULL`, include all random effects (i.e Xb + Zu);
#' if `NA` or `~0`, include no random effects (i.e. Xb); a formula of some of
#' the random terms (e.g. `~ (1 | site)`) includes these, as [predict()].
#' @param type Whether the predicted values are on the scale of the linear
#'   predictor (`"link"`, default) or of the response (`"response"`: the mean
#'   of the response, the inverse link of the linear predictor, times
#'   \eqn{1 - zi}{1 - zi} for the zero-inflated families).
#' @param ... Not used (nor is the argument `cpp` of older versions of phyr).
#' @export
#' @return A data frame with column Y_hat (predicted values accounting for
#'   both fixed and random terms, unless `re.form` is `NA` or `~0`).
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
#' # fitted values conditional on the estimates of random effects: Xb + Zu
#' head(pglmm_predicted_values(fit))
#' # leave-one-out predictions
#' head(pglmm_predicted_values(fit, gaussian.pred = "tip_rm"))
#' # without random effects: Xb
#' head(pglmm_predicted_values(fit, re.form = NA))
#'
#' # binomial model: scale of the linear predictor (logit) or of the response
#' dat$pa <- as.numeric(dat$freq > 0)
#' fit_pa <- pglmm(pa ~ shade + (1 | sp__) + (1 | site),
#'   data = dat, family = "binomial", cov_ranef = list(sp = phy)
#' )
#' head(pglmm_predicted_values(fit_pa))
#' head(pglmm_predicted_values(fit_pa, type = "response"))
pglmm_predicted_values <- function(x,
                                   gaussian.pred = c("nearest_node", "tip_rm"),
                                   re.form = NULL,
                                   type = c("link", "response"), ...) {
  ptype <- match.arg(gaussian.pred)
  type <- match.arg(type)
  linkinv <- pglmm_linkinv(x$family, x)

  # re.form: NULL (all the random terms), NA or ~0 (none), or a formula of
  # some of them (it was taken as NA, and anything else too), as predict()
  re.terms <- pglmm_re_form_terms(x, re.form)
  if (!is.null(re.terms) && length(re.terms)) {
    return(data.frame(Y_hat = as.vector(predict.communityPGLMM(x, re.form = re.form, type = type))))
  }
  if (!is.null(re.terms)) { # re.form = NA or ~0: no random effects, Xb (+ offset)
    predicted.values <- as.vector(x$X %*% x$B) + pglmm_offset(x)
    if (type == "response") predicted.values <- linkinv(predicted.values)
  } else if (isTRUE(x$bayes)) {
    marginal.summ <- x$marginal.summ
    if (marginal.summ == "median") marginal.summ <- "0.5quant"
    # the first rows are those of the observations (more rows with the matrix
    # A of sparse_method = "flow")
    if (type == "link") {
      predicted.values <- x$inla.model$summary.linear.predictor[seq_len(nrow(x$X)), marginal.summ, drop = TRUE]
    } else {
      predicted.values <- x$inla.model$summary.fitted.values[seq_len(nrow(x$X)), marginal.summ, drop = TRUE]
      # zero-inflated families: the fitted values of INLA are the means of the
      # count (or binomial) distribution; the mean of y is (1 - zi) times them
      predicted.values <- pglmm_response_mean(x, predicted.values)
    }
  } else {
    if (x$family == "gaussian") {
      H <- as.vector(x$H) # H is Y - X %*% B
      if (!is.null(x$sparse) && ptype == "nearest_node") {
        # Xb + Zu (+ offset)
        return(data.frame(Y_hat = as.vector(x$X %*% x$B) + as.vector(x$sparse$pre$Z %*% x$sparse$u) +
                            pglmm_offset(x)))
      }
      if (!is.null(x$sparse)) { # tip_rm, with the sparse factorization
        pc <- pglmm_sparse_iV_pieces(x)
        iVH <- as.vector(pglmm_sparse_iV_mult(pc, H))
        iVd <- pglmm_sparse_iV_diag(pc)
      } else {
        iVH <- as.vector(pglmm_iV_mult(x, H))
        iVd <- if (ptype == "tip_rm") pglmm_iV_diag(x)
      }
      if (ptype == "nearest_node") {
        # Xb + Zu (+ offset): the random effects are (V - D) %*% iV %*% H, with
        # D the variances of the residuals (H = Y - offset - Xb)
        predicted.values <- as.vector(x$Y) - pglmm_gaussian_obs_var(x) * iVH
      }
      if (ptype == "tip_rm") {
        # prediction of H[i] given H[-i], V[i, -i] %*% solve(V[-i, -i]) %*% H[-i],
        # which is H[i] - (iV %*% H)[i] / iV[i, i]
        h <- H - iVH / iVd
        predicted.values <- as.vector(x$X %*% x$B) + h + pglmm_offset(x)
      }
    } else if (!is.null(spec <- pglmm_family_spec(x$family))) {
      # mu is linkinv(X %*% B + b), with b the estimates of the random effects
      predicted.values <- spec$linkfun(as.vector(x$mu))
    } else {
      stop("no predicted values for family ", x$family, " yet", call. = FALSE)
    }
    if (type == "response") predicted.values <- linkinv(predicted.values)
  }

  data.frame(Y_hat = predicted.values)
}

# offset of the linear predictor for the observations of a fitted model (zero
# if none): stored by the Laplace code; for bayes = TRUE (INLA uses the offset()
# terms of the formula), calculated from the formula and the data
pglmm_offset <- function(object) {
  if (!is.null(object$offset)) return(as.numeric(object$offset))
  fm <- object$formula
  if (!inherits(fm, "formula") || is.null(attr(terms(fm), "offset"))) return(0)
  mf <- tryCatch(model.frame(fm, data = object$data, na.action = NULL), error = function(e) NULL)
  off <- if (!is.null(mf)) model.offset(mf)
  if (is.null(off) || length(off) != nrow(object$X)) return(0)
  as.numeric(off)
}

# inverse link function of a fitted model; family is a string, which can be the
# name used by INLA for zero-inflated models (e.g. zeroinflatedbinomial1). With
# the fitted model (object), the mean of the response (for zero-inflated
# families, (1 - zi) times the inverse link)
pglmm_linkinv <- function(family, object = NULL, newdata = NULL) {
  spec <- pglmm_family_spec(family)
  if (!is.null(spec) && !is.null(object) && !is.null(spec$response)) {
    return(function(eta) pglmm_response_mean(object, spec$linkinv(eta), spec, newdata))
  }
  if (!is.null(spec)) return(spec$linkinv)
  if (grepl("poisson", family) || grepl("nbinomial", family)) {
    return(make.link("log")$linkinv)
  }
  if (grepl("binomial", family)) {
    return(make.link("logit")$linkinv)
  }
  identity
}

# family object of negative binomial models with the dispersion theta (the
# poisson family for theta = Inf)
pglmm_nb_family <- function(theta) {
  if (is.null(theta) || !is.finite(theta)) return(stats::poisson())
  MASS::negative.binomial(theta)
}

# number of trials of binomial models
pglmm_binomial_size <- function(object) {
  size <- object$size
  if (is.null(size) && isTRUE(object$bayes)) size <- object$inla.model$.args$Ntrials
  if (is.null(size)) size <- 1
  as.numeric(size)
}

# the variance of a response y given the mean mu of its distribution, from
# the variance function of the stats family object fam, for Pearson residuals
# (y are proportions of the wt trials for binomial models): V(mu) / wt, with
# the overdispersion of beta-binomial models, and for zero-inflated models,
# (1 - zi) (V(mu) / wt + zi mu^2)
pglmm_response_var <- function(fam, mu, wt, value, family, zi.family) {
  v <- fam$variance(mu) / wt
  if (identical(family, "betabinomial")) v <- v * (1 + (wt - 1) / (value[1] + 1))
  if (zi.family) {
    zi <- if (identical(family, "zeroinflated.nbinomial")) value[-1] else value
    v <- (1 - zi) * (v + zi * mu^2)
  }
  v
}

#' Residuals of communityPGLMM objects
#'
#' Getting different types of residuals for communityPGLMM objects. The
#' residuals are conditional on the estimated random effects, i.e. the observed
#' values minus the fitted values (see [fitted.communityPGLMM()]).
#'
#' @param object A fitted model with class communityPGLMM.
#' @param type Type of residuals:
#'   - `"response"` (the default for gaussian models): the observed values minus
#'     the fitted values.
#'   - `"deviance"` (the default for the other families): the signed square
#'     roots of the contributions to the deviance (not for gaussian models).
#'   - `"pearson"`: the response residuals divided by the standard deviation
#'     given by the variance function of the family, times the square root of
#'     the prior weights (as [stats::glm()] and `lme4`): with the estimated
#'     `theta` of negative binomial models, `phi` of beta and beta-binomial
#'     models and `zi` of zero-inflated models, but without the dispersion of
#'     Gamma models. For gaussian models, the response residuals times the
#'     square root of the prior weights (as `lme4`). The sum of their squares divided by the
#'     residual degrees of freedom is the usual check of overdispersion.
#'   - `"working"`: the residuals on the scale of the linear predictor,
#'     \eqn{(y - \mu) / (d\mu / d\eta)} (not for zero-inflated families).
#'
#'   For binomial models with more than one trial, the response is the
#'   proportion of successes.
#' @param scaled For gaussian models, divide the response and Pearson
#'   residuals by the residual standard deviation of each observation
#'   (\eqn{\sqrt{s2resid / w}} with prior weights \eqn{w}), so that both are
#'   standardized residuals.
#' @param \dots Additional arguments, ignored for method compatibility.
#' @method residuals communityPGLMM
#' @return A vector of residuals.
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
#' # observed values minus fitted values (conditional on random effects)
#' head(residuals(fit))
#' all.equal(residuals(fit), dat$freq - fitted(fit))
#' # divided by the residual standard deviation
#' head(residuals(fit, scaled = TRUE))
#'
#' # binomial model: deviance (default) or response residuals
#' dat$pa <- as.numeric(dat$freq > 0)
#' fit_pa <- pglmm(pa ~ shade + (1 | sp__) + (1 | site),
#'   data = dat, family = "binomial", cov_ranef = list(sp = phy)
#' )
#' head(residuals(fit_pa))
#' head(residuals(fit_pa, type = "response"))
#'
#' # poisson model: a check of overdispersion with the Pearson residuals
#' fit_p <- pglmm(freq ~ shade + (1 | sp__) + (1 | site),
#'   data = dat, family = "poisson", cov_ranef = list(sp = phy)
#' )
#' sum(residuals(fit_p, type = "pearson")^2) / df.residual(fit_p)
#' @export
residuals.communityPGLMM <- function(
  object,
  type = if (object$family == "gaussian") "response" else "deviance",
  scaled = FALSE, ...
) {
  if (pglmm_na_pad(object)) {
    return(pglmm_napad(object, residuals.communityPGLMM(pglmm_na_strip(object), type = type,
                                                        scaled = scaled, ...)))
  }
  spec <- pglmm_family_spec(object$family)
  if (object$family != "gaussian" && is.null(spec)) {
    stop("no residual methods for family ", object$family, " yet", call. = FALSE)
  }
  type <- match.arg(type, c("deviance", "response", "pearson", "working"))

  if (object$family == "gaussian") {
    # (deviance residuals of gaussian models are the response residuals, as
    # lme4 and glm(); they were an error)
    if (type == "deviance") type <- "response"
    res <- as.numeric(object$Y) - pglmm_predicted_values(object)$Y_hat
    # with prior weights w, the residual variance of an observation is s2resid / w
    # (v + s2_e with known sampling variances v, see pglmm_gaussian_obs_var())
    ov <- pglmm_gaussian_obs_var(object)
    if (scaled && type != "working") {
      res <- res / sqrt(ov)
    } else if (type == "pearson") {
      res <- res * sqrt(pglmm_gaussian_scale(object) / ov)
    }
  } else {
    y <- as.numeric(object$Y)
    mu <- as.numeric(object$mu[, 1])
    # prior weights (for binomial models, the numbers of trials, in size)
    wt <- if (is.null(object$prior.weights)) rep(1, length(y)) else object$prior.weights
    if (pglmm_trials_family(object$family)) {
      wt <- rep_len(pglmm_binomial_size(object), length(y))
      y <- y / wt # proportion of successes
    }
    value <- pglmm_disp_value(object, spec)
    # the stats family object of the family (with the estimated dispersion
    # parameter, e.g. theta of negative binomial models)
    fam <- spec$glm.family(value)
    zi.family <- grepl("^zeroinflated", spec$family)
    # the mean of y (zero-inflated families: (1 - zi) mu)
    mr <- pglmm_response_mean(object, mu, spec)
    res <- switch(type,
      deviance = {
        dres <- sqrt(pmax(fam$dev.resids(y, mu, wt), 0))
        ifelse(y > mr, dres, -dres)
      },
      response = y - mr,
      pearson = (y - mr) / sqrt(pglmm_response_var(fam, mu, wt, value, spec$family, zi.family)),
      working = {
        if (zi.family) {
          stop("no working residuals for zero-inflated families", call. = FALSE)
        }
        (y - mu) / fam$mu.eta(fam$linkfun(mu))
      }
    )
  }

  pglmm_obs_names(object, unname(res))
}

# Values of the observations of the fit named by the row names of the data
# (as lm() and lme4)
pglmm_obs_names <- function(object, x) {
  keep <- pglmm_kept_rows(object)
  rn <- rownames(object$data)
  if (!is.null(keep) && !is.null(rn) && length(keep) == length(x)) names(x) <- rn[keep]
  x
}

#' Fitted values for communityPGLMM
#'
#' Fitted values on the scale of the response, conditional on the estimated
#' random effects.
#'
#' @method fitted communityPGLMM
#' @param object A fitted model with class communityPGLMM.
#' @param \dots Additional arguments passed to [pglmm_predicted_values()] for
#'   gaussian models fitted with `bayes = FALSE` (e.g. `gaussian.pred`).
#' @return Fitted values: the means of the response, i.e. mu, the inverse link of
#'   the linear predictor (for binomial models, the probabilities of success), and
#'   for the zero-inflated families \eqn{(1 - zi) \mu}{(1 - zi) mu}, the mean of the
#'   zero-inflated distribution.
#' @examples
#' # community data: presence or absence of each species at each site
#' dat <- data.frame(
#'   site = rep(rownames(comm_a), times = ncol(comm_a)),
#'   sp = rep(colnames(comm_a), each = nrow(comm_a)),
#'   freq = unlist(comm_a, use.names = FALSE)
#' )
#' dat$pa <- as.numeric(dat$freq > 0)
#' dat$shade <- envi$shade[match(dat$site, envi$site)]
#' phy <- ape::keep.tip(phylotree, unique(dat$sp))
#'
#' # gaussian model: fixed part plus the estimates of random effects
#' fit <- pglmm(freq ~ shade + (1 | sp__) + (1 | site),
#'   data = dat, cov_ranef = list(sp = phy)
#' )
#' head(fitted(fit))
#'
#' # binomial model: fitted probabilities
#' fit_pa <- pglmm(pa ~ shade + (1 | sp__) + (1 | site),
#'   data = dat, family = "binomial", cov_ranef = list(sp = phy)
#' )
#' head(fitted(fit_pa))
#' @export
fitted.communityPGLMM <- function(object, ...) {
  if (pglmm_na_pad(object)) return(pglmm_napad(object, fitted.communityPGLMM(pglmm_na_strip(object), ...)))
  if (isTRUE(object$bayes)) {
    ft <- pglmm_predicted_values(object, type = "response")$Y_hat
  } else {
    if (!is.null(pglmm_family_spec(object$family))) {
      ft <- pglmm_response_mean(object, object$mu[, 1])
    } else {
      ft <- pglmm_predicted_values(object, ...)$Y_hat
    }
  }

  pglmm_obs_names(object, unname(ft))
}

#' Predict Function for communityPGLMM Model Objects
#'
#' Predicted values of a fitted model, for the data used to fit the model or
#' for new data.
#'
#' With `newdata`, the predicted values are the fixed part (Xb) calculated
#' with the predictors in `newdata`, plus (unless `re.form` is `NA` or `~0`)
#' the estimates of the random effects (see [ranef()]) of the levels of the
#' grouping variables in `newdata`:
#'
#' * For phylogenetic terms such as `(1 | sp__)`, the estimates of both the
#'   non-phylogenetic and the phylogenetic random terms are added.
#' * For random slopes such as `(x | sp)`, the estimates are multiplied by
#'   the values of `x` in `newdata`.
#' * For nested terms such as `(1 | sp__@site)`, the estimates are those of
#'   the combinations of levels (e.g. of `sp` and `site`) in `newdata`.
#' * Levels (or combinations of levels for nested terms) that were not in the
#'   data used to fit the model have no estimate. They give an error, unless
#'   `allow.new.levels = TRUE`, in which case their random effects are set to
#'   zero (the predictions for them are then unconditional on these random
#'   terms). This also applies to species that are in the phylogeny but not in
#'   the data used to fit the model, unless `cov_ranef` is given (see below).
#' * New species of phylogenetic terms (e.g. `(1 | sp__)`, and new combinations of
#'   nested terms such as `(1 | sp__@site)`) are predicted from the phylogeny when
#'   `cov_ranef` gives a phylogeny (or covariance matrix) that includes them: their
#'   random effects are the best linear unbiased predictions from the estimates of
#'   the species of the data, \eqn{u_s = C_{sS} C_{SS}^{-1} u_S}{u_s = C[s, S]
#'   C[S, S]^-1 u_S}, with \eqn{S}{S} the species of the data (at the same site for
#'   `(1 | sp__@site)`), and their standard errors (`se.fit`) include the variance of
#'   \eqn{u_s}{u_s} given \eqn{u_S}{u_S}. The non-phylogenetic term `(1 | sp)` of a new
#'   species still needs `allow.new.levels = TRUE`.
#' * The observation-level random term (`1|obs`), which is added by default
#'   for poisson and binomial (with more than one trial) models, is always set
#'   to zero, as the rows of `newdata` are treated as new observations. As a
#'   result, for these models, predictions with `newdata` being the data used
#'   to fit the model are different from those without `newdata`.
#'
#' For models fitted with `bayes = TRUE`, predictions with `newdata` are
#' calculated in the same way, with the posterior summaries (see
#' `marginal.summ` of [pglmm()]) of fixed and random effects. On the scale of
#' the response (`type = "response"`), they are the inverse link of the
#' posterior mean of the linear predictor, while the fitted values (and the
#' predictions without `newdata`) are the posterior means of the inverse link:
#' for the families other than gaussian, the predictions of `newdata` with the
#' data of the fit differ from them (e.g. by a few percent for Gamma and
#' zero-inflated poisson models). With `marginal.summ = "median"` or `"mode"`,
#' they also differ on the scale of the link (by up to a fifth of a posterior
#' standard deviation), as the median or mode of a sum (the linear predictor
#' of an observation) is not the sum of the medians or modes of its parts.
#'
#' For models fitted with `bayes = TRUE`, `se.fit` gives the posterior
#' standard deviations of the predictions, and `interval = "confidence"` (or
#' its synonym `"credible"`) equal-tailed credible intervals, the quantiles
#' \eqn{(1 - level) / 2}{(1 - level) / 2} and \eqn{(1 + level) / 2}{(1 +
#' level) / 2}, both from `nsamp` samples of the posterior:
#' * With the random effects (`re.form = NULL`), samples of the joint
#'   posterior distribution of the fixed and random effects
#'   (`INLA::inla.posterior.sample()`, which needs a model fitted with
#'   `posterior.sample = TRUE`, the default), or with `newdata = NULL`, of the
#'   linear predictor of the observations (with the observation-level term
#'   `1|obs`). As with `bayes = FALSE`, levels of random terms without
#'   phylogeny that are not in the data (`allow.new.levels = TRUE`) are drawn
#'   with the variance of the term (of each sample), new species predicted
#'   from the phylogeny (`cov_ranef`) include their variance given the species
#'   of the data, and other new levels of phylogenetic terms give `NA`.
#' * Without random effects (`re.form = NA`), samples of the fixed effects
#'   from their posterior marginals with their posterior correlations (as
#'   [simulate()] with `re.form = NA`), so that the standard deviations are
#'   those of the posterior covariance matrix of the fixed effects
#'   ([vcov()][vcov.communityPGLMM()]); for the mean of the response of
#'   zero-inflated models (`type = "response"`), samples of the joint posterior
#'   of the fixed effects and zi (when the model has them), as zi and the
#'   intercept are often correlated.
#'
#' With `type = "response"`, the standard deviations and intervals are those
#' of the samples transformed to the scale of the response (for the
#' zero-inflated families, times \eqn{1 - zi}{1 - zi} with the value of zi of
#' each sample), not transformed standard errors. The predictions themselves
#' are those without `se.fit` and `interval` (posterior summaries, not
#' summaries of the samples). The samples are drawn with seeds from the
#' random number generator of R: use [set.seed()] for reproducible intervals.
#' Samples of the joint posterior take a few seconds or more (one call of the
#' inla program for each configuration of the hyperparameters).
#'
#' Predictions with `newdata` and random effects are only available for
#' models with random terms specified in the formula (i.e. not via the
#' argument `random.effects` of [pglmm()]).
#'
#' @param object A fitted model with class communityPGLMM.
#' @param newdata An optional data frame with the predictors (and the grouping
#'   variables of random terms, unless `re.form` is `NA` or `~0`) to predict
#'   with. The response is not needed. If `NULL` (default), predictions are for
#'   the data used to fit the model, see [pglmm_predicted_values()].
#' @param re.form (formula, `NULL`, or `NA`) specify which random effects to condition on when predicting.
#'   If `NULL`, include all random effects (i.e Xb + Zu);
#'   if `NA` or `~0`, include no random effects (i.e. Xb); a formula with random terms
#'   (e.g. `~ (1 | sp__) + (1 | site)`, written as in the names of [ranef()]) includes
#'   these terms only (not the observation-level term `1|obs`; without `se.fit` and
#'   `interval`).
#' @param type Whether the predicted values are on the scale of the linear
#'   predictor (`"link"`, default) or of the response (`"response"`: the mean
#'   of the response, the inverse link of the linear predictor, times
#'   \eqn{1 - zi}{1 - zi} for the zero-inflated families). For zero-inflated
#'   models, as `glmmTMB`: `"conditional"`, the mean of the count (or
#'   binomial) distribution, without the zero inflation (the inverse link of
#'   the linear predictor; for other models, the same as `"response"`),
#'   `"zprob"`, the probability of zero inflation `zi`, and `"zlink"`, its
#'   logit (`bayes = FALSE`; these two do not depend on `re.form`).
#' @param cov_ranef A named list as `cov_ranef` of [pglmm()], with phylogenies (or
#'   covariance matrices) that include species of `newdata` that are not in the data
#'   used to fit the model, to predict their random effects from the phylogeny (see
#'   Details).
#' @param allow.new.levels Whether to allow levels of grouping variables in
#'   `newdata` that were not in the data used to fit the model. If `TRUE`,
#'   their random effects are set to zero (also for missing levels, `NA`, as
#'   `lme4`); if `FALSE` (default), they give an error (and missing levels give
#'   `NA`). Only used with `newdata`.
#' @param se.fit Whether to return the standard errors of the predictions
#'   (for models fitted with `bayes = TRUE`, the posterior standard
#'   deviations, see Details). For models fitted with `bayes = FALSE`: without
#'   random effects (`re.form = NA`), they come from the covariance matrix of the fixed effects
#'   ([vcov()][vcov.communityPGLMM()]). With the random effects (`re.form =
#'   NULL`, models fitted with the sparse code or `method = "Laplace"`), they are
#'   the standard errors of prediction of the fixed and random effects together
#'   (from the mixed model equations, conditional on the estimated variances,
#'   as for the conditional modes of [ranef()]); a level of a random term
#'   without phylogeny that is not in the data (`allow.new.levels = TRUE`)
#'   adds the variance of the term, and other new levels give `NA`. With
#'   `type = "response"`, the standard errors are on the scale of the response
#'   (delta method; for zero-inflated models, they include the uncertainty of
#'   zi and its covariance with the fixed effects, as `glmmTMB`). With `newdata = NULL`, the predictions are those of the
#'   rows of the data used for the fit (the same as without `se.fit`, with the
#'   estimates of the observation-level term `1|obs` of binomial and poisson models),
#'   and the standard errors leave out the uncertainty of the estimates of `1|obs`.
#' @param interval `"confidence"` for confidence intervals of the predictions
#'   (on the scale of the linear predictor, transformed with `type =
#'   "response"`), from the standard errors of `se.fit` (for the mean of
#'   zero-inflated models, those of its logarithm, from its standard error). For models fitted
#'   with `bayes = TRUE`, credible intervals from samples of the posterior
#'   (see Details), also given by `"credible"` (only for these models).
#' @param level Confidence (or credible) level of the intervals.
#' @param nsamp Number of samples of the posterior used for `se.fit` and
#'   `interval` of models fitted with `bayes = TRUE`.
#' @param na.action For `newdata`: what to do with its rows whose predictions
#'   are missing (missing values of the predictors), as `predict()` of `lme4`:
#'   [na.pass] (default) and [na.exclude] keep them (`NA`), [na.omit] drops
#'   them, [na.fail] gives an error.
#' @param ... Additional arguments passed to [pglmm_predicted_values()] when
#'   `newdata` is `NULL`, e.g. `gaussian.pred`.
#' @return A matrix with one column (`Y_hat`) and one row for each row of the
#'   data (or of `newdata`), with the columns `lower` and `upper` with
#'   `interval = "confidence"` (or `"credible"`). With `se.fit = TRUE`, a list with this matrix
#'   (`fit`) and the standard errors (`se.fit`). Rows of `newdata` with missing
#'   values in the variables needed have `NA`.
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
#' # predictions for the data used to fit the model
#' head(predict(fit))
#'
#' # predictions for new data: the response is not needed
#' newdat <- data.frame(
#'   sp = c("Acer_rubrum", "Acer_rubrum", "Achillea_millefolium"),
#'   site = c("s3293", "s3294", "s3293"),
#'   shade = c(20, 50, 80)
#' )
#' predict(fit, newdata = newdat)
#' # without random effects (the grouping variables are then not needed)
#' predict(fit, newdata = newdat, re.form = NA)
#'
#' # a site (or species) that was not in the data used to fit the model gives
#' # an error, unless allow.new.levels = TRUE: its random effect is then zero
#' newdat2 <- data.frame(sp = "Acer_rubrum", site = "a_new_site", shade = 50)
#' predict(fit, newdata = newdat2, allow.new.levels = TRUE)
#'
#' # binomial model: predicted probabilities
#' dat$pa <- as.numeric(dat$freq > 0)
#' fit_pa <- pglmm(pa ~ shade + (1 | sp__) + (1 | site),
#'   data = dat, family = "binomial", cov_ranef = list(sp = phy)
#' )
#' predict(fit_pa, newdata = newdat, type = "response")
#'
#' # standard errors and confidence intervals, without and with random effects
#' predict(fit_pa, newdata = newdat, re.form = NA, se.fit = TRUE)
#' predict(fit_pa, newdata = newdat, type = "response", interval = "confidence")
#' @method predict communityPGLMM
#' @export
predict.communityPGLMM <- function(object, newdata = NULL, re.form = NULL,
                                   type = c("link", "response", "conditional", "zprob", "zlink"),
                                   allow.new.levels = FALSE, se.fit = FALSE,
                                   interval = c("none", "confidence", "credible"), level = 0.95,
                                   cov_ranef = NULL, nsamp = 1000, na.action = stats::na.pass, ...) {
  type <- match.arg(type)
  interval <- match.arg(interval)
  # na.action for the rows of newdata whose predictions are missing (missing
  # predictors): na.pass and na.exclude keep them (NA), na.omit drops them, and
  # na.fail stops (as predict() of lme4; it was ignored)
  na <- pglmm_predict_na_arg(na.action)
  if (!is.null(newdata) && na %in% c("omit", "fail")) {
    r <- predict.communityPGLMM(object, newdata = newdata, re.form = re.form, type = type,
                                allow.new.levels = allow.new.levels, se.fit = se.fit,
                                interval = interval, level = level, cov_ranef = cov_ranef,
                                nsamp = nsamp, ...)
    fit <- if (is.list(r)) r$fit else r
    bad <- is.na(fit[, 1])
    if (!any(bad)) return(r)
    if (na == "fail") stop("missing values in the predictions (of rows of newdata with missing values).", call. = FALSE)
    keep <- function(x) if (is.null(dim(x))) x[!bad] else x[!bad, , drop = FALSE]
    return(if (is.list(r)) lapply(r, keep) else keep(r))
  }
  if (interval == "credible") {
    if (!isTRUE(object$bayes)) {
      stop("interval = \"credible\" is for models fitted with bayes = TRUE; use interval = ",
           "\"confidence\".", call. = FALSE)
    }
    interval <- "confidence"
  }
  if (is.null(newdata) && pglmm_na_pad(object)) {
    return(pglmm_napad(object, predict.communityPGLMM(
      pglmm_na_strip(object), re.form = re.form, type = type, allow.new.levels = allow.new.levels,
      se.fit = se.fit, interval = interval, level = level, cov_ranef = cov_ranef, nsamp = nsamp, ...
    )))
  }
  if (interval == "confidence" && (!is.numeric(level) || length(level) != 1 || !is.finite(level) ||
                                   level <= 0 || level >= 1)) {
    stop("level should be a number between 0 and 1 (e.g. 0.95).", call. = FALSE)
  }
  if (type %in% c("conditional", "zprob", "zlink")) {
    return(pglmm_predict_zi_types(object, newdata, re.form, type, allow.new.levels, se.fit,
                                  interval, level, cov_ranef, nsamp, ...))
  }
  re.terms <- pglmm_re_form_terms(object, re.form)
  no.re <- identical(re.terms, character(0))
  want.se <- isTRUE(se.fit) || interval == "confidence"
  if (!is.null(re.terms) && !no.re && want.se) {
    stop("se.fit and interval are available with re.form = NULL (all the random terms) or NA ",
         "(none).", call. = FALSE)
  }
  if (is.null(newdata) && !want.se && (is.null(re.terms) || no.re)) {
    out <- as.matrix(pglmm_predicted_values(object, re.form = if (no.re) NA, type = type, ...))
    # (rows named as those of the data, as fitted())
    rownames(out) <- names(pglmm_obs_names(object, out[, 1]))
    return(out)
  }
  in.sample <- is.null(newdata)
  if (in.sample) {
    # the rows of the data used for the fit
    keep <- pglmm_kept_rows(object)
    newdata <- if (is.null(keep)) object$data else object$data[keep, , drop = FALSE]
  }

  newdata <- pglmm_add_group_cols_newdata(object, as.data.frame(newdata)) # (and tibbles)
  fx <- pglmm_predict_X(object, newdata)
  if (in.sample && is.null(re.terms) || in.sample && no.re) {
    # the predictions of the fit (as without se.fit), with the modes of the
    # observation-level term 1|obs
    eta <- as.vector(pglmm_predicted_values(object, re.form = if (no.re) NA, type = "link", ...)$Y_hat)
  } else {
    eta <- as.vector(fx$X %*% as.vector(object$B))
    if (in.sample) {
      eta <- eta + pglmm_offset(object)
    } else if (!is.null(fx$offset)) {
      eta <- eta + fx$offset
    }
    if (!no.re) {
      eta <- eta + pglmm_predict_ranef(object, newdata, allow.new.levels = allow.new.levels,
                                       cov_ranef = cov_ranef, terms = re.terms)
    }
  }
  if (want.se && isTRUE(object$bayes)) {
    return(pglmm_predict_bayes(object, newdata, fx, eta, in.sample, no.re, type, se.fit, interval,
                               level, allow.new.levels, cov_ranef, nsamp, ...))
  }
  se <- NULL
  if (want.se) {
    se <- if (no.re) {
      V <- vcov(object)
      sqrt(pmax(rowSums((fx$X %*% V) * fx$X), 0))
    } else {
      pglmm_predict_se_re(object, newdata, fx$X, allow.new.levels, cov_ranef = cov_ranef)
    }
  }
  # (with a ziformula, the response mean has zi of the rows of newdata)
  linkinv <- pglmm_linkinv(object$family, object, newdata)
  fit <- matrix(if (type == "response") linkinv(eta) else eta, ncol = 1,
                dimnames = list(rownames(newdata), "Y_hat"))
  # the mean of zero-inflated models, (1 - zi) mu: its standard errors by the
  # delta method, with the uncertainty of zi and its covariance with the fixed
  # effects, and the intervals from those of its log (positive)
  zj <- if (want.se && type == "response") pglmm_zi_joint(object, newdata, fx$X)
  if (!is.null(zj)) {
    spec <- pglmm_family_spec(object$family)
    mu <- spec$linkinv(eta)
    dmu <- abs(stats::make.link(spec$link)$mu.eta(eta))
    a <- (1 - zj$zi) * dmu
    b <- -mu * zj$zi * (1 - zj$zi)
    se <- sqrt(pmax(a^2 * se^2 + b^2 * zj$var + 2 * a * b * zj$cov, 0))
    if (interval == "confidence") {
      z <- stats::qnorm(1 - (1 - level) / 2)
      r <- fit[, 1]
      fit <- cbind(fit, lower = r * exp(-z * se / r), upper = r * exp(z * se / r))
    }
    if (!isTRUE(se.fit)) return(fit)
    return(list(fit = fit, se.fit = stats::setNames(se, rownames(newdata))))
  }
  if (interval == "confidence") {
    z <- stats::qnorm(1 - (1 - level) / 2)
    lu <- cbind(lower = eta - z * se, upper = eta + z * se)
    if (type == "response") lu <- linkinv(lu)
    fit <- cbind(fit, lu)
  }
  if (!isTRUE(se.fit)) return(fit)
  if (type == "response") se <- se * abs(pglmm_mu_eta(object, eta, newdata))
  list(fit = fit, se.fit = stats::setNames(se, rownames(newdata)))
}

# Zero inflation of a model fitted with bayes = FALSE by the rows of newdata
# (X: their model matrix of the fixed effects): the probabilities zi, and the
# variances of the linear predictor of zi (logit scale, var) and its
# covariances with x'b (cov); NULL for other models or when the covariances
# are not available (then those of earlier fits, without the uncertainty of
# zi). See pglmm_zi_coefs().
pglmm_zi_joint <- function(object, newdata, X) {
  zc <- pglmm_zi_coefs(object)
  if (is.null(zc) || is.null(object$zi.Bcov) || anyNA(zc$cov)) return(NULL)
  Z <- pglmm_zi_X(object, newdata)
  lin <- as.vector(Z$X %*% zc$coef) + Z$offset
  list(zi = stats::plogis(lin), var = rowSums((Z$X %*% zc$cov) * Z$X),
       cov = rowSums((X %*% object$zi.Bcov) * Z$X))
}

# The coefficients of zero inflation (logit scale) of a fit with bayes = FALSE
# and their covariance matrix: those of the ziformula, or for a constant zi,
# the intercept logit(zi); NULL for other models
pglmm_zi_coefs <- function(object) {
  if (isTRUE(object$bayes) || !pglmm_is_zi_family(object$family)) return(NULL)
  if (!is.null(object$zi.coef)) {
    return(list(coef = object$zi.coef, cov = object$zi.cov))
  }
  zi <- object$zi
  if (is.null(zi) || length(zi) != 1) return(NULL)
  v <- if (is.null(object$zi.logit.var)) NA_real_ else object$zi.logit.var
  list(coef = c("(Intercept)" = stats::qlogis(zi)),
       cov = matrix(v, 1, 1, dimnames = list("(Intercept)", "(Intercept)")))
}

# The model matrix of zero inflation for the rows of newdata (X; one column
# of ones for a constant zi) and its offset (0 if none)
pglmm_zi_X <- function(object, newdata) {
  if (is.null(object$zi.coef)) {
    return(list(X = matrix(1, nrow(newdata), 1, dimnames = list(NULL, "(Intercept)")), offset = 0))
  }
  pglmm_zi_newX(object, newdata)
}

# predict() with type = "conditional" (the mean of the count distribution
# (zero-inflated models), mu, without the zero inflation: the response for
# the other models), "zprob" (the probability of zero inflation) or "zlink"
# (its logit), as glmmTMB. "conditional" is from the predictions of the link
# (its standard errors by the delta method, its intervals transformed);
# "zprob" and "zlink" from the coefficients of zero inflation (their
# standard errors from their covariance matrix, bayes = FALSE).
pglmm_predict_zi_types <- function(object, newdata, re.form, type, allow.new.levels, se.fit,
                                   interval, level, cov_ranef, nsamp, ...) {
  spec <- pglmm_family_spec(object$family)
  if (type == "conditional") {
    r <- predict.communityPGLMM(object, newdata = newdata, re.form = re.form, type = "link",
                                allow.new.levels = allow.new.levels, se.fit = se.fit,
                                interval = interval, level = level, cov_ranef = cov_ranef,
                                nsamp = nsamp, ...)
    linkinv <- if (is.null(spec)) pglmm_linkinv(object$family) else spec$linkinv
    link <- if (is.null(spec)) "identity" else spec$link
    fit <- if (is.list(r)) r$fit else r
    eta <- fit[, 1]
    fit[] <- linkinv(fit)
    if (!is.list(r)) return(fit)
    list(fit = fit, se.fit = r$se.fit * abs(stats::make.link(link)$mu.eta(eta)))
  } else {
    if (!pglmm_is_zi_family(object$family)) {
      stop("type = \"", type, "\" is for zero-inflated models.", call. = FALSE)
    }
    if (isTRUE(object$bayes)) {
      stop("type = \"", type, "\" is for models fitted with bayes = FALSE (with bayes = TRUE, zi ",
           "is constant: see the fit).", call. = FALSE)
    }
    zc <- pglmm_zi_coefs(object)
    if (is.null(newdata)) {
      keep <- pglmm_kept_rows(object)
      nd <- if (is.null(keep)) object$data else object$data[keep, , drop = FALSE]
      if (pglmm_na_pad(object)) {
        return(pglmm_napad(object, pglmm_predict_zi_types(
          pglmm_na_strip(object), nd, re.form, type, allow.new.levels, se.fit, interval, level,
          cov_ranef, nsamp, ...)))
      }
      newdata <- nd
    }
    newdata <- as.data.frame(newdata)
    Z <- pglmm_zi_X(object, newdata)
    lin <- as.vector(Z$X %*% zc$coef) + Z$offset
    se <- sqrt(pmax(rowSums((Z$X %*% zc$cov) * Z$X), 0))
    tr <- if (type == "zprob") stats::plogis else identity
    fit <- matrix(tr(lin), ncol = 1, dimnames = list(rownames(newdata), "Y_hat"))
    if (interval == "confidence") {
      z <- stats::qnorm(1 - (1 - level) / 2)
      fit <- cbind(fit, lower = tr(lin - z * se), upper = tr(lin + z * se))
    }
    if (!isTRUE(se.fit)) return(fit)
    if (type == "zprob") se <- se * stats::dlogis(lin)
    list(fit = fit, se.fit = stats::setNames(se, rownames(newdata)))
  }
}

# predict(se.fit, interval) of models fitted with bayes = TRUE: the predictions
# (fit) as without them (in.sample and re.form = NULL: the posterior summaries
# of the fitted values; otherwise from the posterior summaries of the fixed
# and random effects, eta), with the posterior standard deviations and the
# equal-tailed credible intervals of nsamp samples of the joint posterior of
# the linear predictor (see pglmm_bayes_predict_draws()), on the scale of
# type: with type = "response", of the transformed samples (times 1 - zi of
# each sample for the zero-inflated families)
pglmm_predict_bayes <- function(object, newdata, fx, eta, in.sample, no.re, type, se.fit, interval,
                                level, allow.new.levels, cov_ranef, nsamp, ...) {
  if (!is.numeric(nsamp) || length(nsamp) != 1 || !is.finite(nsamp) || nsamp < 2) {
    stop("nsamp should be a number of posterior samples (2 or more, e.g. 1000).", call. = FALSE)
  }
  nsamp <- as.integer(nsamp)
  n <- nrow(newdata)
  pred.in <- in.sample && !no.re
  d <- pglmm_bayes_predict_draws(object, nsamp, predictor = pred.in, ranef = !in.sample && !no.re,
                                 zi.joint = type == "response" && startsWith(object$family, "zeroinflated"))
  if (pred.in) {
    smp <- d$eta
  } else {
    off <- if (in.sample) pglmm_offset(object) else if (!is.null(fx$offset)) fx$offset else 0
    smp <- as.matrix(fx$X %*% d$beta) + off
    if (!no.re) {
      smp <- smp + pglmm_predict_ranef(object, newdata, allow.new.levels = allow.new.levels,
                                       cov_ranef = cov_ranef, draws = d)
    }
  }
  if (type == "response") {
    spec <- pglmm_family_spec(object$family)
    if (!is.null(spec)) {
      smp <- spec$linkinv(smp)
      if (!is.null(spec$response)) {
        # the mean of the response, with zi of each sample
        v <- pglmm_disp_value(object, spec)
        zi <- if (is.null(d$zi)) rep(v[length(v)], nsamp) else d$zi
        for (j in seq_len(nsamp)) smp[, j] <- spec$response(smp[, j], replace(v, length(v), zi[j]))
      }
    }
    fit <- if (pred.in) {
      pglmm_predicted_values(object, type = "response", ...)$Y_hat
    } else {
      pglmm_linkinv(object$family, object)(eta)
    }
  } else {
    fit <- eta
  }
  fit <- matrix(fit, ncol = 1, dimnames = list(rownames(newdata), "Y_hat"))
  ok <- rowSums(!is.finite(smp)) == 0
  if (interval == "confidence") {
    lu <- matrix(NA_real_, n, 2, dimnames = list(rownames(newdata), c("lower", "upper")))
    if (any(ok)) {
      lu[ok, ] <- t(apply(smp[ok, , drop = FALSE], 1, stats::quantile,
                          probs = c((1 - level) / 2, (1 + level) / 2), names = FALSE))
    }
    fit <- cbind(fit, lu)
  }
  if (!isTRUE(se.fit)) return(fit)
  se <- rep(NA_real_, n)
  se[ok] <- apply(smp[ok, , drop = FALSE], 1, stats::sd)
  list(fit = fit, se.fit = stats::setNames(se, rownames(newdata)))
}

# d mu / d eta of the link function of a fitted model (for the standard errors
# on the scale of the response)
pglmm_mu_eta <- function(object, eta, newdata = NULL) {
  spec <- pglmm_family_spec(object$family)
  link <- if (is.null(spec)) "identity" else spec$link
  # (zero-inflated families: times 1 - zi)
  pglmm_response_mean(object, stats::make.link(link)$mu.eta(eta), spec, newdata)
}

# Standard errors of the predictions with the random effects (re.form =
# NULL) of models fitted with the sparse code or method = "Laplace", from the
# mixed model equations: with D the weights (prior weights of gaussian models,
# working weights at the mode otherwise) and M = Q + Theta Z' D Z Theta the
# matrix of the fit, the prediction error variance of x'b + z'u for a row
# (x, z) of newdata is, with c = Theta z,
#   (1 / k) [(x - T'c)' S^-1 (x - T'c) + c' M^-1 c],
# with T = M^-1 Theta Z' D X, S = X' D X - X' D Z Theta T (the Schur
# complement: (1 / k) S^-1 is the covariance matrix of the fixed effects
# given the variances) and k = 1 / s2resid for gaussian models (1 otherwise),
# conditional on the estimated variances. New levels of terms without
# phylogeny add the variance of the term; other new levels give NA.
pglmm_predict_se_re <- function(object, newdata, X, allow.new.levels = FALSE, cov_ranef = NULL) {
  if (is.null(object$sparse)) {
    stop("se.fit and interval with the random effects (re.form = NULL) are available for ",
         "models fitted with the sparse code (sparse = TRUE, the default) or method = ",
         "\"Laplace\"; use re.form = NA for the fixed effects only.", call. = FALSE)
  }
  sp <- object$sparse
  pc <- pglmm_sparse_iV_pieces(object)
  pre <- pc$pre
  n <- nrow(newdata)
  q <- pre$q
  offset <- match(seq_along(sp$terms), pre$term.of.col) - 1L
  ii <- jj <- xx <- list()
  ii.extra <- jj.extra <- xx.extra <- list()
  newvar <- numeric(n)
  bad <- rep(FALSE, n)
  for (k in seq_along(sp$terms)) {
    z <- sp$terms[[k]]
    info <- pglmm_term_info(object, z$name)
    gv <- if (is.null(info)) z$group else info$group
    lhs <- if (is.null(info)) "1" else info$lhs
    if (!all(gv %in% names(newdata)) || (lhs != "1" && !lhs %in% names(newdata))) {
      stop("newdata does not have the variables of the random term '", z$name, "'.", call. = FALSE)
    }
    x <- if (lhs == "1") rep(1, n) else as.numeric(newdata[[lhs]])
    key.new <- do.call(paste, c(lapply(gv, function(g) as.character(newdata[[g]])), sep = "\r"))
    if (isTRUE(z$nested)) {
      lab <- z$labels
      key <- do.call(paste, c(lapply(gv, function(g) as.character(lab[[g]])), sep = "\r"))
      col <- z$pick[match(key.new, key)]
    } else {
      col <- match(key.new, as.character(z$labels))
      if (isTRUE(z$phy)) col[!col %in% z$level.order] <- NA # internal nodes are not levels
    }
    miss <- is.na(col) & stats::complete.cases(newdata[gv])
    ph <- if (is.null(info)) z$phy else info$phy
    repul <- !is.null(info) && any(info$repulsion[ph])
    if (any(miss) && repul && !allow.new.levels) pglmm_stop_new_repulsion(z$name)
    if (any(miss) && !is.null(cov_ranef) && sum(ph) == 1 && !repul) {
      # new species of phylogenetic terms (cov_ranef): u = w' u_S + e, with e
      # independent of everything, of variance s2 condvar (C scaled as the
      # covariance matrix of the fit, whose mean variance of the levels is
      # the scale factor of the term)
      C <- pglmm_predict_cov(cov_ranef, gv[ph])
      if (!is.null(C)) {
        if (isTRUE(z$nested)) {
          lev <- as.data.frame(z$labels)
          lcol <- z$pick
        } else {
          lcol <- z$level.order
          lev <- stats::setNames(data.frame(as.character(z$labels)[lcol]), gv)
        }
        bl <- pglmm_blup_new(lev, gv, ph, newdata[miss, gv, drop = FALSE], C)
        sp.lev <- as.character(lev[[gv[ph]]])
        in.C <- sp.lev %in% rownames(C)
        sfk <- object$scale_factors[z$name]
        cs <- if (is.null(sfk) || is.na(sfk) || !any(in.C)) 1 else sfk / mean(diag(C)[sp.lev[in.C]])
        th <- pc$thc[offset[k] + 1L]
        rr <- which(miss)
        for (j in seq_along(rr)) {
          b <- bl[[j]]
          if (is.null(b)) next
          r <- rr[j]
          cc <- offset[k] + lcol[b$idx]
          ii.extra[[length(ii.extra) + 1L]] <- rep(r, length(cc))
          jj.extra[[length(jj.extra) + 1L]] <- cc
          xx.extra[[length(xx.extra) + 1L]] <- x[r] * b$w * pc$thc[cc]
          newvar[r] <- newvar[r] + th^2 / pc$c * x[r]^2 * cs * b$condvar
          miss[r] <- FALSE
        }
      }
    }
    if (any(miss)) {
      if (!allow.new.levels) {
        stop("newdata has levels of the random term '", z$name, "' that were not in the data ",
             "used to fit the model. Use allow.new.levels = TRUE.", call. = FALSE)
      }
      th <- pc$thc[offset[k] + 1L]
      if (!any(z$phy)) newvar[miss] <- newvar[miss] + th^2 / pc$c * x[miss]^2 else bad[miss] <- TRUE
    }
    ok <- !is.na(col) & !is.na(x)
    ii[[k]] <- which(ok)
    jj[[k]] <- offset[k] + col[ok]
    xx[[k]] <- x[ok] * pc$thc[offset[k] + col[ok]]
  }
  C <- Matrix::sparseMatrix(i = c(unlist(ii), unlist(ii.extra)), j = c(unlist(jj), unlist(jj.extra)),
                            x = c(unlist(xx), unlist(xx.extra)), dims = c(n, q))
  # T = M^-1 Theta Z' D X and S
  DX <- pc$dw * object$X
  TZ <- pc$thc * as.matrix(Matrix::crossprod(pre$Z, DX))
  Tm <- pglmm_sparse_solve(pc$L, pre, TZ)
  S <- crossprod(object$X, DX) - crossprod(TZ, Tm)
  A <- X - as.matrix(C %*% Tm)
  fixed.part <- rowSums((A %*% solve(S)) * A)
  # c' M^-1 c of each row, from the entries of M^-1 at the pairs of its columns
  # (selected inverse) when they are on the pattern of M, by solves otherwise
  CT <- as(Matrix::t(C), "CsparseMatrix")
  nr <- diff(CT@p)
  row <- rep.int(seq_len(n), nr)
  col <- CT@i
  val <- CT@x
  quad <- numeric(n)
  qa <- if (is.null(pre$qa)) q else pre$qa
  keys <- pre$mi + as.numeric(pre$mj) * qa
  a <- b <- list()
  for (k in seq_len(max(c(nr, 1L))) - 1L) {
    t1 <- seq_len(max(length(val) - k, 0))
    t1 <- t1[row[t1] == row[t1 + k]]
    a[[k + 1L]] <- t1
    b[[k + 1L]] <- t1 + k
  }
  mult <- rep(c(1, rep(2, length(a) - 1L)), lengths(a))
  a <- unlist(a)
  b <- unlist(b)
  if (length(a)) {
    lo <- pmin(col[a], col[b])
    hi <- pmax(col[a], col[b])
    on <- (lo + as.numeric(hi) * qa) %in% keys
    off.rows <- unique(row[a][!on])
    use <- on & !row[a] %in% off.rows
    if (any(use)) {
      z <- pglmm_sparse_inv_at(pc$L, lo[use], hi[use])
      quad <- quad + pglmm_sum_by(mult[use] * val[a][use] * val[b][use] * z, row[a][use], n)
    }
    for (idx in split(off.rows, ceiling(seq_along(off.rows) / 200))) {
      R <- as.matrix(CT[, idx, drop = FALSE])
      quad[idx] <- colSums(R * pglmm_sparse_solve(pc$L, pre, R))
    }
  }
  out <- sqrt(pmax((fixed.part + quad) / pc$c + newvar, 0))
  out[bad] <- NA
  out
}

# Design matrix of the fixed effects (and offset, NULL if none) for new data,
# built with the factor levels, contrasts, and data-dependent terms (e.g.
# poly(), scale()) of the data used to fit the model
pglmm_predict_X <- function(object, newdata) {
  mf0 <- model.frame(object$formula, data = object$data, na.action = NULL)
  tt <- delete.response(terms(mf0))
  # (an offset given to pglmm() as a vector, not as columns of the data)
  if (".pglmm_offset" %in% all.vars(tt) && ".pglmm_offset" %nin% names(newdata)) {
    stop("The offset of the model was given as a vector (offset = ", deparse1(object$call$offset),
         "), whose values for newdata are not known: fit the model with an offset of columns of ",
         "the data (e.g. offset = log(area)), which newdata then has.", call. = FALSE)
  }
  vars.missing <- setdiff(all.vars(tt), names(newdata))
  if (length(vars.missing)) {
    stop("newdata does not have the predictor(s): ", paste(vars.missing, collapse = ", "),
      call. = FALSE
    )
  }
  # the contrasts of the fit (not those of the current options("contrasts"))
  contr <- attr(object$X, "contrasts")
  if (is.null(contr)) contr <- attr(model.matrix(terms(mf0), data = mf0), "contrasts")
  # (model.frame() drops the contrasts set on the factors of newdata, with a
  # warning; those of the fit are given to model.matrix())
  xl <- .getXlevels(tt, mf0)
  # (logical variables made factors by the fit, e.g. for their contrasts: as
  # factors in newdata too; model.frame() warned that they are not factors)
  for (v in intersect(names(xl), names(newdata))) {
    if (is.logical(newdata[[v]])) newdata[[v]] <- factor(as.character(newdata[[v]]), levels = xl[[v]])
  }
  mf <- withCallingHandlers(
    model.frame(tt, data = newdata, na.action = na.pass, xlev = xl),
    warning = function(w) {
      if (grepl("contrasts dropped from factor", conditionMessage(w))) invokeRestart("muffleWarning")
    }
  )
  X <- model.matrix(tt, data = mf, contrasts.arg = contr)
  if (ncol(X) != length(object$B) || !identical(colnames(X), colnames(object$X))) {
    stop("The design matrix of newdata does not match the fixed effects of the model.",
      call. = FALSE
    )
  }
  off <- model.offset(mf) # offset() terms of the formula, from newdata
  list(X = X, offset = if (!is.null(off)) as.numeric(off))
}

# Random part (Zu) of the predictions for new data: sum of the estimates of the
# random effects of the levels in newdata, over all random terms.
# With draws (models fitted with bayes = TRUE, see
# pglmm_bayes_predict_draws()): the same sums for each of k posterior samples
# of the random effects (draws$u, one matrix per term, with the rows of
# ranef()), an n x k matrix; new levels of terms without phylogeny
# (allow.new.levels = TRUE) are drawn with the variance of the term of each
# sample (draws$s2), and new species predicted from the phylogeny (cov_ranef)
# get their conditional variance (as the standard errors of bayes = FALSE);
# other new levels (of phylogenetic terms) are NA.
pglmm_predict_ranef <- function(object, newdata, allow.new.levels = FALSE, cov_ranef = NULL,
                                terms = NULL, draws = NULL) {
  # (for sparse_method = "flow", the estimates without samples of the posterior)
  r <- if (identical(object$bayes_sparse$method, "flow") && !is.null(object$bayes_sparse$report)) {
    pglmm_ranef_bayes_sparse(object, estimates.only = TRUE)
  } else {
    ranef(object)
  }
  re <- object$random.effects
  n <- nrow(newdata)
  k <- if (is.null(draws)) 1L else ncol(draws$u[[1]])
  out <- if (is.null(draws)) rep(0, n) else matrix(0, n, k)
  # observation-level random term added by pglmm(): rows of newdata are new observations
  # (with length 1; bayesian fits with sparse = TRUE keep length-0 placeholders)
  use <- !(names(r) == "1|obs" & vapply(re, length, 1L) <= 1)
  if (!is.null(terms)) use <- use & names(r) %in% terms

  # variables of each random term: grouping variables, and the covariate of slopes
  term.vars <- vector("list", length(r))
  for (i in which(use)) {
    term <- names(r)[i]
    info <- pglmm_term_info(object, term)
    gv <- info$group
    if (is.null(gv) || !all(gv %in% names(r[[i]]))) {
      stop("Predictions with newdata are not available for the random term '", term,
        "'; they need random terms specified in the formula. Use re.form = NA for ",
        "predictions without random effects.",
        call. = FALSE
      )
    }
    term.vars[[i]] <- list(group = gv, slope = if (info$lhs != "1") info$lhs)
  }
  vars.missing <- setdiff(unlist(term.vars), names(newdata))
  if (length(vars.missing)) {
    stop("newdata does not have the variable(s) of random terms: ",
      paste(vars.missing, collapse = ", "),
      ". Use re.form = NA for predictions without random effects.",
      call. = FALSE
    )
  }

  for (i in which(use)) {
    term <- names(r)[i]
    e <- r[[i]]
    gv <- term.vars[[i]]$group
    lhs <- term.vars[[i]]$slope

    key.est <- do.call(paste, c(lapply(gv, function(g) as.character(e[[g]])), sep = "\r"))
    key.new <- do.call(paste, c(lapply(gv, function(g) as.character(newdata[[g]])), sep = "\r"))
    idx <- match(key.new, key.est)
    U <- if (!is.null(draws)) draws$u[[i]]
    s2 <- if (!is.null(draws)) draws$s2[i, ]
    est <- if (is.null(draws)) e$estimate[idx] else U[idx, , drop = FALSE]
    na.group <- !complete.cases(newdata[gv])
    new.level <- (if (is.null(draws)) is.na(est) else is.na(idx)) & !na.group
    # new species of phylogenetic terms whose covariances with the species of
    # the data are given in cov_ranef: their best linear unbiased predictions
    # (not with repulsion, whose covariance matrix of the species, the inverse
    # of that of the phylogeny over the species of the fit, has no covariances
    # with new species)
    info <- pglmm_term_info(object, term)
    ph <- info$phy
    if (any(new.level) && any(info$repulsion[ph]) && !allow.new.levels) {
      pglmm_stop_new_repulsion(term)
    }
    if (any(new.level) && !is.null(cov_ranef) && sum(ph) == 1 && !any(info$repulsion[ph])) {
      C <- pglmm_predict_cov(cov_ranef, gv[ph])
      if (!is.null(C)) {
        bl <- pglmm_blup_new(e[gv], gv, ph, newdata[new.level, gv, drop = FALSE], C)
        if (!is.null(draws)) {
          # (C scaled as the covariance matrix of the fit, as in pglmm_predict_se_re())
          sp.lev <- as.character(e[[gv[ph]]])
          in.C <- sp.lev %in% rownames(C)
          sfk <- object$scale_factors[term]
          cs <- if (is.null(sfk) || is.na(sfk) || !any(in.C)) 1 else sfk / mean(diag(C)[sp.lev[in.C]])
        }
        rr <- which(new.level)
        for (j in seq_along(rr)) {
          b <- bl[[j]]
          if (is.null(b)) next
          if (is.null(draws)) {
            est[rr[j]] <- sum(b$w * e$estimate[b$idx])
          } else {
            est[rr[j], ] <- colSums(b$w * U[b$idx, , drop = FALSE]) +
              sqrt(s2 * cs * b$condvar) * stats::rnorm(k)
          }
          new.level[rr[j]] <- FALSE
        }
      }
    }
    if (any(new.level)) {
      if (!allow.new.levels) {
        new.labels <- unique(gsub("\r", ":", key.new[new.level], fixed = TRUE))
        stop("newdata has levels of the random term '", term,
          "' that were not in the data used to fit the model: ",
          paste(new.labels[seq_len(min(5, length(new.labels)))], collapse = ", "),
          if (length(new.labels) > 5) ", ...",
          ". Use allow.new.levels = TRUE to set their random effects to zero.",
          call. = FALSE
        )
      }
      if (is.null(draws)) {
        est[new.level] <- 0
      } else if (!any(ph)) {
        # (drawn with the variance of the term in each sample)
        est[new.level, ] <- matrix(stats::rnorm(sum(new.level) * k), ncol = k) * rep(sqrt(s2), each = sum(new.level))
      } else {
        est[new.level, ] <- NA
      }
    }
    # (missing levels: NA, or with allow.new.levels = TRUE, the random effect
    # of a new level, zero, as lme4: the prediction without the term)
    na.val <- if (allow.new.levels) 0 else NA
    if (is.null(draws)) est[na.group] <- na.val else est[na.group, ] <- na.val
    if (!is.null(lhs)) est <- est * as.numeric(newdata[[lhs]])
    out <- out + est
  }
  out
}

#' Simulate from a communityPGLMM object
#'
#' @inheritParams lme4::simulate.merMod
#' @param re.form (formula, `NULL`, or `NA`) specify which random effects to condition on when predicting.
#' If `NULL`, include all random effects and the conditional modes of those random effects will be included in the deterministic part of the simulation (i.e Xb + Zu);
#' if `NA` or `~0`, condition on none of the random effects: new values of the random effects are drawn for each group with the estimated variances of random terms;
#' a formula with random terms (as for [predict.communityPGLMM()]; `bayes = FALSE`) conditions on these terms and
#' draws new values of the others (with the observation-level term `1|obs` drawn for each observation).
#' With `re.form = NA`, simulations are not available yet for models with repulsion fitted with
#' `sparse = TRUE` or `method = "Laplace"`.
#' @param object A fitted model object with class 'communityPGLMM'.
#' @param ntry Number of times to retry simulation in the case of `NA` values. Only applies
#' to models fit with `bayes = TRUE`. If there are still `NA`s after `ntry` times, the
#' simulated values will be returned (with `NA`s) with a warning. If you keep getting `NA`s try
#' rerunning with `full = TRUE`, which simulates in a slower but more stable way.
#' @param full If `TRUE`, and the model was fit using `bayes = TRUE`, then the simulation will be done
#' with an approximation of the full joint posterior (rather than the marginal posterior,
#' which is the default). This method is much slower but is often more stable, and is
#' technically more accurate. With the default (`full = FALSE`) and `re.form = NULL`, the mean
#' of each observation is drawn from its own posterior marginal, so that the posterior
#' correlations between observations (e.g. of a species) are not kept; with `re.form = NA`,
#' the fixed effects are drawn from their marginals with their posterior correlations.
#' @param newdata An optional data frame (models fitted with `bayes = FALSE`): responses are
#'   simulated for its rows, as new observations, from the predictions of [predict()] with
#'   `newdata` (with `re.form = NULL`, conditional on the estimates of the random effects;
#'   with `re.form = NA`, with new values of the random effects of the levels of `newdata`,
#'   drawn with their covariances; with a formula, conditional on its terms and with new
#'   values for the others). The observation-level term `1|obs` is drawn anew for each
#'   row. For binomial models with more than one trial, the numbers of trials are taken
#'   from the response of `newdata` (`cbind(successes, failures)`), or from the variable of
#'   the weights of proportions. Gaussian responses are simulated without prior weights;
#'   with known sampling variances (`samp_var`), those of the variable of `samp_var` in
#'   `newdata` are added.
#' @param allow.new.levels,cov_ranef As for [predict.communityPGLMM()] (with `newdata`);
#'   with `re.form = NA`, the species of phylogenetic terms must be in the phylogeny of
#'   the fit or in `cov_ranef`.
#' @return A data frame of simulated responses, as `simulate()` of [lm()] and `lme4`:
#'   one row per observation (in the order of the data used in the fit, named as its
#'   rows, or of `newdata`) and one column per simulation (`sim_1`, `sim_2`, ...), with
#'   the state of the random number generator (or `seed`) in the attribute `"seed"`.
#'   With `seed`, the state of the random number generator is restored afterwards.
#'   (Earlier versions returned a matrix: use `as.matrix()` for one.)
#'   Binomial responses given as proportions with the numbers of trials as `weights` are
#'   simulated as proportions. Prior weights are used for gaussian models (the residual
#'   variance of an observation is `s2resid / w`) and as the numbers of trials of the binomial
#'   families; the prior weights that multiply the log-likelihood of the other families
#'   (poisson, negative binomial, Gamma, beta, zero-inflated poisson and negative binomial)
#'   are ignored, with a warning.
#'
#' @section Residual diagnostics with DHARMa:
#' The DHARMa package calculates scaled (quantile) residuals from simulations
#' of a fitted model, to check the distribution, dispersion and other
#' assumptions of the model. `DHARMa::simulateResiduals()` works with models
#' fitted by [pglmm()] with `bayes = FALSE` (all families), through
#' `simulate()`, `model.frame()`, `family()` and `predict()`; the simulations
#' are conditional on the estimated random effects (`re.form = NULL`). DHARMa
#' warns that the class of the model is not among those it supports (a fixed
#' list in DHARMa); the residuals are nevertheless correct (we checked the
#' observed responses, the simulations, and the tests of uniformity and
#' dispersion with simulated data of each family, including the detection of
#' overdispersion of counts fitted by a poisson model).
#'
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
#' # conditional on the estimates of random effects: one column per simulation
#' sim <- simulate(fit, nsim = 3, seed = 1)
#' dim(sim)
#' head(sim)
#'
#' # with new values of random effects, drawn with their estimated variances
#' sim <- simulate(fit, nsim = 3, seed = 1, re.form = NA)
#' head(sim)
#'
#' # residual diagnostics with DHARMa (which warns that the class of the model
#' # is not among those it lists)
#' \donttest{
#' if (requireNamespace("DHARMa", quietly = TRUE)) {
#'   res <- suppressWarnings(DHARMa::simulateResiduals(fit, n = 250))
#'   plot(res)
#'   DHARMa::testDispersion(res)
#' }
#' }
#'
#' @export
#'
simulate.communityPGLMM <- function(object, nsim = 1, seed = NULL,
                                    re.form = NULL, ntry = 5, full = FALSE, newdata = NULL,
                                    allow.new.levels = FALSE, cov_ranef = NULL, ...) {
  # the random number generator as in simulate() of lm() and lme4: with seed,
  # its state is restored afterwards, and the seed is kept in the attribute
  # "seed" of the result
  if (!exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) stats::runif(1)
  if (is.null(seed)) {
    rng <- get(".Random.seed", envir = .GlobalEnv)
  } else {
    old <- get(".Random.seed", envir = .GlobalEnv)
    on.exit(assign(".Random.seed", old, envir = .GlobalEnv))
    set.seed(seed)
    rng <- structure(seed, kind = as.list(RNGkind()))
  }
  sim <- pglmm_simulate(object, nsim = nsim, re.form = re.form, ntry = ntry, full = full,
                        newdata = newdata, allow.new.levels = allow.new.levels,
                        cov_ranef = cov_ranef, ...)
  pglmm_sim_frame(sim, rng, if (!is.null(newdata)) rownames(as.data.frame(newdata)))
}

# The simulations (a matrix, one column per simulation) as simulate() of lm()
# and lme4 gives them: a data frame with the columns sim_1, sim_2, ..., the
# rows named as those of the data (or of newdata), and the attribute "seed"
pglmm_sim_frame <- function(sim, rng, rn = NULL) {
  sim <- as.matrix(sim)
  if (is.null(rownames(sim)) && length(rn) == nrow(sim)) rownames(sim) <- rn
  out <- as.data.frame(sim)
  names(out) <- paste0("sim_", seq_len(ncol(sim)))
  attr(out, "seed") <- rng
  out
}

# The simulations of simulate.communityPGLMM(), a matrix
pglmm_simulate <- function(object, nsim = 1, re.form = NULL, ntry = 5, full = FALSE,
                           newdata = NULL, allow.new.levels = FALSE, cov_ranef = NULL, ...) {
  if (!is.null(newdata)) {
    return(pglmm_simulate_newdata(object, newdata, nsim, re.form, allow.new.levels, cov_ranef))
  }
  if (pglmm_na_pad(object)) {
    return(pglmm_napad(object, pglmm_simulate(
      pglmm_na_strip(object), nsim = nsim, re.form = re.form, ntry = ntry, full = full,
      allow.new.levels = allow.new.levels, cov_ranef = cov_ranef, ...
    )))
  }

  # sim <- INLA::inla.posterior.sample(nsim, object$inla.model)

  if (!isTRUE(object$bayes)) {
    nn <- nrow(object$X)

    if (is.null(re.form)) {
      # condition on all random effects: Xb + Zu, with u their estimates
      sim <- pglmm_predicted_values(object, re.form = NULL, type = "link")$Y_hat
      sim <- sim %*% matrix(1, 1, nsim)
    } else if (identical(re.form, NA) ||
      (inherits(re.form, "formula") && identical(deparse(re.form), "~0"))) {
      # condition on none of the random effects: Xb + Zu (+ offset), with new
      # values of u drawn with the estimated variances of random terms
      sim <- (as.vector(object$X %*% object$B) + pglmm_offset(object)) %*% matrix(1, 1, nsim)
      sim <- sim + pglmm_sim_ranef(object, nsim)
    } else {
      # some of the random terms: condition on them, and draw the others anew
      if (full) stop("full = TRUE is available with re.form = NULL or NA.", call. = FALSE)
      # (the rows of the fit, with their prior weights and numbers of trials)
      keep <- pglmm_kept_rows(object)
      nd <- if (is.null(keep)) object$data else object$data[keep, , drop = FALSE]
      sim <- pglmm_simulate_newdata(object, nd, nsim, re.form, allow.new.levels = FALSE,
                                    cov_ranef = NULL, in.sample = TRUE)
      # (rows named as those of the data, as fitted())
      rownames(sim) <- rownames(nd)
      return(sim)
    }
    if (object$family == "gaussian") {
      # with prior weights w, the residual variance is s2resid / w (v + s2_e
      # with known sampling variances v)
      sim <- sim + sqrt(pglmm_gaussian_obs_var(object)) * matrix(rnorm(nsim * nn), nrow = nn)
    } else {
      if (!is.null(pglmm_laplace_wt(object))) warning("ignoring prior weights", call. = FALSE)
      # responses drawn from the family (see pglmm_family_spec()), with the
      # means given by the inverse link of the linear predictor
      spec <- pglmm_family_spec(object$family)
      mu_sim <- spec$linkinv(sim)
      value <- pglmm_disp_value(object, spec)
      size <- if (pglmm_trials_family(object$family)) pglmm_binomial_size(object) else 1
      sim <- apply(mu_sim, MARGIN = 2, FUN = function(x) spec$simulate(x, value, size))
      # binomial proportions with the numbers of trials as weights: proportions,
      # as the response (as lme4)
      if (pglmm_trials_family(object$family) && !is.null(object$prior.weights)) {
        sim <- sim / size
      }
    }
  } else { # beyes version

    sim <- bayes_simulate(object, nsim = nsim, re.form = re.form, ntry = ntry, full = full)
  }

  # (rows named as those of the data, as fitted())
  sim <- as.matrix(sim)
  keep <- pglmm_kept_rows(object)
  rn <- rownames(object$data)
  if (!is.null(keep) && !is.null(rn) && length(keep) == nrow(sim)) rownames(sim) <- rn[keep]
  sim
}

# Draw new values of the random effects of all random terms with their estimated
# variances, and sum them for each observation. Returns a matrix with one row
# per observation and nsim columns.
pglmm_sim_ranef <- function(object, nsim) {
  if (!is.null(object$sparse)) return(pglmm_sim_ranef_sparse(object, nsim))
  n <- nrow(object$X)
  out <- matrix(0, n, nsim)
  s2r <- as.numeric(object$s2r)
  s2n <- as.numeric(object$s2n)
  if (!is.null(object$Zt) && length(s2r)) {
    # rows of Zt are chol(C_k) %*% t(Z_k) for the non-nested term k, thus
    # t(Zt_k) %*% z has covariance matrix Z_k %*% C_k %*% t(Z_k)
    sd.rows <- sqrt(as.vector(crossprod(object$St, s2r)))
    z <- sd.rows * matrix(rnorm(nrow(object$Zt) * nsim), ncol = nsim)
    out <- out + as.matrix(crossprod(object$Zt, z))
  }
  for (j in seq_along(object$nested)) {
    out <- out + sqrt(s2n[j]) * rmvnorm_cov(as.matrix(object$nested[[j]]), nsim)
  }
  out
}

# The same for models fitted with sparse = TRUE or method = "Laplace": the
# values v of all levels (and nodes) are drawn from N(0, Q^-1) with the
# Cholesky factorization of the precision matrix Q = P' L L' P (Matrix
# convention), v = P' L'^-1 z; the random effects are u = Theta v.
pglmm_sim_ranef_sparse <- function(object, nsim) {
  sp <- object$sparse
  pre <- sp$pre
  if (pre$qa > pre$q) {
    stop("simulate() with re.form = NA is not available yet for models with repulsion ",
         "fitted with sparse = TRUE or method = \"Laplace\".", call. = FALSE)
  }
  Q <- pre$M
  Q@x <- pre$qx
  Q@factors <- list() # not the factorization of M cached by pglmm_sparse_setup()
  L <- Matrix::Cholesky(Q, perm = TRUE, LDL = FALSE, super = FALSE)
  z <- matrix(rnorm(pre$q * nsim), ncol = nsim)
  v <- as.matrix(Matrix::solve(L, Matrix::solve(L, z, system = "Lt"), system = "Pt"))
  # standard deviations of the terms: relative to the residual one for
  # gaussian models
  th <- sp$theta * (if (object$family == "gaussian") sqrt(pglmm_gaussian_scale(object)) else 1)
  out <- as.matrix(pre$Z %*% (th[pre$term.of.col] * v))
  if (isTRUE(sp$has.obs)) {
    out <- out + matrix(rnorm(length(out), 0, object$ss[[length(object$ss)]]), ncol = nsim)
  }
  out
}

# nsim draws (as columns) from a multivariate normal distribution with mean zero
# and covariance matrix S, which can be singular.
rmvnorm_cov <- function(S, nsim) {
  n <- nrow(S)
  z <- matrix(rnorm(n * nsim), nrow = n)
  R <- tryCatch(chol(S), error = function(e) NULL)
  if (!is.null(R)) {
    return(crossprod(R, z))
  }
  e <- eigen(S, symmetric = TRUE)
  e$vectors %*% (sqrt(pmax(e$values, 0)) * z)
}

# The covariance matrix of the levels of the phylogenetic grouping variable v
# from cov_ranef (as in pglmm(): a phylogeny or a covariance matrix with the
# names of the levels), or NULL
pglmm_predict_cov <- function(cov_ranef, v) {
  if (is.null(cov_ranef) || is.null(cov_ranef[[v]])) return(NULL)
  x <- cov_ranef[[v]]
  if (inherits(x, "phylo")) {
    if (is.null(x$edge.length)) stop("The phylogeny of ", v, " in cov_ranef has no branch lengths.", call. = FALSE)
    x <- ape::vcv(x)
  }
  x <- as.matrix(x)
  if (is.null(rownames(x)) || !identical(rownames(x), colnames(x))) {
    stop("The covariance matrix of ", v, " in cov_ranef needs the names of the levels as row ",
         "and column names.", call. = FALSE)
  }
  x
}

# Error for new levels (new species) of a random term with repulsion: they
# cannot be predicted from cov_ranef
pglmm_stop_new_repulsion <- function(term) {
  stop("newdata has levels of the random term '", term, "' that were not in the data used to fit ",
       "the model; their random effects cannot be predicted from cov_ranef in a term with ",
       "repulsion. Use allow.new.levels = TRUE to set them to zero.", call. = FALSE)
}

# Best linear unbiased predictions of the random effects of new levels of a
# phylogenetic term from the estimates of its levels: for a new species s,
# u_s = C[s, S] C[S, S]^-1 u_S, with S the species of the estimated levels (for
# a nested term such as sp__@site, those with the same values of the other
# grouping variables, e.g. at the same site), and the variance of u_s given
# u_S, C[s, s] - C[s, S] C[S, S]^-1 C[S, s] (on the scale of C). lev: the group
# values of the estimated levels (columns gv); newgv: those of the rows to
# predict; phy: which of gv is phylogenetic (one); C: covariance matrix of the
# species. Returns a list with one element per row of newgv: NULL (no
# prediction: a species that is not in C) or list(idx = rows of lev, w =
# weights, condvar).
pglmm_blup_new <- function(lev, gv, phy, newgv, C) {
  out <- vector("list", nrow(newgv))
  pv <- gv[phy]
  if (length(pv) != 1 || is.null(C)) return(out)
  ov <- gv[!phy]
  sp.new <- as.character(newgv[[pv]])
  okn <- !is.na(sp.new) & sp.new %in% rownames(C)
  if (length(ov)) {
    for (g in ov) okn <- okn & !is.na(newgv[[g]])
  }
  if (!any(okn)) return(out)
  key.lev <- if (length(ov)) do.call(paste, c(lapply(ov, function(g) as.character(lev[[g]])), sep = "\r")) else rep("", nrow(lev))
  key.new <- if (length(ov)) do.call(paste, c(lapply(ov, function(g) as.character(newgv[[g]])), sep = "\r")) else rep("", nrow(newgv))
  sp.lev <- as.character(lev[[pv]])
  for (k in unique(key.new[okn])) {
    rows <- which(okn & key.new == k)
    cand <- which(key.lev == k & sp.lev %in% rownames(C))
    if (!length(cand)) next
    S <- sp.lev[cand]
    Css <- C[S, S, drop = FALSE]
    news <- unique(sp.new[rows])
    W <- tryCatch(solve(Css, C[S, news, drop = FALSE]), error = function(e) {
      MASS::ginv(Css) %*% C[S, news, drop = FALSE]
    })
    colnames(W) <- news
    cv <- pmax(diag(C)[news] - colSums(C[S, news, drop = FALSE] * W), 0)
    names(cv) <- news
    for (r in rows) {
      out[[r]] <- list(idx = cand, w = as.vector(W[, sp.new[r]]), condvar = unname(cv[sp.new[r]]))
    }
  }
  out
}

# The random terms of re.form for predict() and simulate(): NULL (all the
# terms), character(0) (none: NA or ~0) or the names of the terms of a formula
# such as ~ (1 | sp__) + (1 | site), which must be terms of the fit (names of
# ranef(), spaces ignored)
pglmm_re_form_terms <- function(object, re.form) {
  if (is.null(re.form)) return(NULL)
  if (identical(re.form, NA)) return(character(0))
  if (!inherits(re.form, "formula")) {
    stop("re.form should be NULL, NA or a formula (e.g. ~0, or ~ (1 | sp__)).", call. = FALSE)
  }
  bars <- reformulas::findbars(re.form)
  if (!length(bars)) {
    if (identical(gsub(" ", "", deparse(re.form)), "~0")) return(character(0))
    stop("re.form should be ~0, or a formula with random terms such as ~ (1 | sp__).", call. = FALSE)
  }
  nm <- vapply(bars, function(b) gsub(" ", "", paste(deparse(b), collapse = "")), "")
  avail <- names(object$ss)[names(object$ss) != "residual"]
  bad <- setdiff(nm, avail)
  if (length(bad)) {
    stop("re.form has random terms that are not in the model: ", paste(bad, collapse = ", "),
         ". The terms are ", paste(avail, collapse = ", "), ".", call. = FALSE)
  }
  nm
}

# simulate() with newdata (bayes = FALSE): the linear predictor of predict()
# (conditional on the random terms of re.form), new values of the other random
# terms for the levels of newdata, of 1|obs for each row, and responses from
# the family
# With in.sample = TRUE (simulate(re.form = <formula>) of the data of the
# fit), the prior weights and the numbers of trials are those of the fit, as
# with re.form = NULL or NA (the residual variance of gaussian models is
# s2resid / w; binomial proportions with weights are simulated as proportions;
# other weights are ignored with a warning).
pglmm_simulate_newdata <- function(object, newdata, nsim, re.form, allow.new.levels, cov_ranef,
                                   in.sample = FALSE) {
  if (isTRUE(object$bayes)) {
    stop("simulate() with newdata is available for models fitted with bayes = FALSE.", call. = FALSE)
  }
  newdata <- pglmm_add_group_cols_newdata(object, as.data.frame(newdata))
  n <- nrow(newdata)
  re.terms <- pglmm_re_form_terms(object, re.form)
  all.terms <- names(object$ss)[names(object$ss) != "residual"]
  # the terms conditioned on (predict()), and those drawn anew
  cond <- if (is.null(re.terms)) setdiff(all.terms, "1|obs") else re.terms
  eta <- predict(object, newdata = newdata, re.form = if (length(cond)) re.form else NA,
                 type = "link", allow.new.levels = allow.new.levels, cov_ranef = cov_ranef)[, 1]
  sim <- eta %*% matrix(1, 1, nsim)
  draw <- setdiff(all.terms, c(cond, "1|obs"))
  if (length(draw)) sim <- sim + pglmm_sim_ranef_newdata(object, newdata, nsim, draw, cov_ranef)
  s2 <- c(object$s2r, object$s2n)
  if ("1|obs" %in% all.terms && object$family != "gaussian") {
    sim <- sim + matrix(rnorm(n * nsim, 0, sqrt(as.numeric(s2[["1|obs"]]))), n)
  }
  pw <- if (in.sample && !is.null(object$prior.weights)) object$prior.weights else 1
  if (object$family == "gaussian") {
    # (known sampling variances: those of the fit in sample; for new
    # observations, those of the variable of samp_var in newdata, with the
    # residual variance; without it, the residual variance only, with a
    # warning: models without a residual (add.obs.re = FALSE) had no noise)
    s2e <- if (is.null(object$s2resid)) 0 else as.numeric(object$s2resid)
    ov <- if (in.sample && !is.null(object$samp_var)) {
      pglmm_gaussian_obs_var(object)
    } else if (!is.null(object$samp_var)) {
      v <- pglmm_newdata_arg(object, "samp_var", newdata)
      if (is.null(v)) {
        warning("simulate() with newdata: newdata does not have the sampling variances (samp_var) ",
                "of its rows; the simulations have the residual variance only.", call. = FALSE)
        s2e
      } else {
        v + s2e
      }
    } else {
      s2e / pw
    }
    return(sim + matrix(rnorm(n * nsim, 0, 1), n) * sqrt(ov))
  }
  spec <- pglmm_family_spec(object$family)
  if (is.null(spec)) stop("simulate() with newdata is not available for family ", object$family, ".",
                          call. = FALSE)
  trials <- pglmm_trials_family(object$family)
  size <- 1
  if (in.sample) {
    if (!trials && !is.null(pglmm_laplace_wt(object))) warning("ignoring prior weights", call. = FALSE)
    if (trials) {
      size <- pglmm_binomial_size(object)
      mu <- spec$linkinv(sim)
      out <- matrix(apply(mu, 2, function(m) spec$simulate(m, pglmm_disp_value(object, spec), size)), nrow = n)
      # (proportions with the numbers of trials as weights: proportions)
      return(if (!is.null(object$prior.weights)) out / size else out)
    }
  } else if (trials && any(pglmm_binomial_size(object) != 1)) {
    # the numbers of trials of newdata: from the variable of the weights of
    # proportions (simulated as proportions, as the response; this was an
    # error), or from the response cbind(successes, failures)
    w <- if (!is.null(object$prior.weights)) pglmm_newdata_arg(object, "weights", newdata)
    if (!is.null(w)) {
      mu <- spec$linkinv(sim)
      value <- pglmm_disp_value(object, spec, newdata)
      return(matrix(apply(mu, 2, function(m) spec$simulate(m, value, w)), nrow = n) / w)
    }
    mf <- tryCatch(model.frame(object$formula, data = newdata, na.action = NULL),
                   error = function(e) NULL)
    y <- if (!is.null(mf)) model.response(mf)
    if (!is.matrix(y) || ncol(y) != 2) {
      stop("simulate() with newdata needs the numbers of trials of this binomial model: give the ",
           "response, cbind(successes, failures), or the variable of the weights, in newdata.",
           call. = FALSE)
    }
    size <- rowSums(y)
  }
  mu <- spec$linkinv(sim)
  # (with a ziformula, zi of the rows of newdata)
  value <- pglmm_disp_value(object, spec, if (!in.sample) newdata)
  out <- apply(mu, 2, function(m) spec$simulate(m, value, size))
  matrix(out, nrow = n)
}

# The values of an argument of the call of the fit evaluated as a column (or
# expression of columns) of newdata, e.g. the weights or samp_var: a numeric
# vector with one value per row, or NULL (only the columns of newdata are
# used, not variables of the same names elsewhere)
pglmm_newdata_arg <- function(object, name, newdata) {
  e <- object$call[[name]]
  if (is.null(e)) return(NULL)
  v <- tryCatch(eval(e, as.data.frame(newdata), baseenv()), error = function(err) NULL)
  if (is.character(v) && length(v) == 1 && v %in% names(newdata)) v <- newdata[[v]]
  if (!is.numeric(v) || length(v) != nrow(newdata) || anyNA(v) || any(v <= 0)) return(NULL)
  as.numeric(v)
}

# New values of the random effects of the terms (names) for the rows of
# newdata: for each term, the levels of newdata are drawn from N(0, s2 K), with
# K the product over the grouping variables of the covariance matrix of the
# phylogeny (scaled as in the fit, whose mean variance of the levels is the
# scale factor of the term) or of the identity, times the covariate of slopes.
# Returns a matrix with one row per row of newdata and nsim columns.
pglmm_sim_ranef_newdata <- function(object, newdata, nsim, terms, cov_ranef = NULL) {
  n <- nrow(newdata)
  out <- matrix(0, n, nsim)
  s2 <- c(object$s2r, object$s2n)
  r <- ranef(object)
  for (t in terms) {
    info <- pglmm_term_info(object, t)
    if (is.null(info) || is.null(info$group)) {
      stop("simulate() with newdata is not available for the random term '", t, "' (random ",
           "terms specified with random.effects).", call. = FALSE)
    }
    gv <- info$group
    if (!all(gv %in% names(newdata)) || (info$lhs != "1" && !info$lhs %in% names(newdata))) {
      stop("newdata does not have the variables of the random term '", t, "'.", call. = FALSE)
    }
    ok <- stats::complete.cases(newdata[gv])
    key <- do.call(paste, c(lapply(gv, function(g) as.character(newdata[[g]])), sep = "\r"))
    L <- unique(newdata[ok, gv, drop = FALSE])
    keyL <- do.call(paste, c(lapply(gv, function(g) as.character(L[[g]])), sep = "\r"))
    fit.lev <- r[[t]]
    K <- matrix(1, nrow(L), nrow(L))
    dfit <- rep(1, nrow(fit.lev))
    for (j in seq_along(gv)) {
      g <- gv[j]
      lg <- as.character(L[[g]])
      if (isTRUE(info$phy[j]) && isTRUE(info$repulsion[j])) {
        # repulsion: the covariance matrix of the species is the inverse of
        # that of the phylogeny over the species of the fit (as in the fit);
        # species that were not in the fit have no covariance in the model
        fsp <- unique(as.character(fit.lev[[g]]))
        if (!all(lg %in% fsp)) {
          stop("simulate() with newdata is not available for species that were not in the data ",
               "of the fit in the random term '", t, "' with repulsion.", call. = FALSE)
        }
        C <- pglmm_predict_cov(if (is.list(object$cov_ranef)) object$cov_ranef, g)
        if (is.null(C) || !all(fsp %in% rownames(C))) C <- pglmm_predict_cov(cov_ranef, g)
        if (is.null(C) || !all(fsp %in% rownames(C))) {
          stop("simulate() with newdata and new values of the random term '", t, "' needs the ",
               "phylogeny of the species of the fit: give it in cov_ranef.", call. = FALSE)
        }
        C <- solve(C[fsp, fsp, drop = FALSE])
        K <- K * C[lg, lg, drop = FALSE]
        fl <- as.character(fit.lev[[g]])
        dfit <- dfit * diag(C)[fl]
      } else if (isTRUE(info$phy[j])) {
        C <- pglmm_predict_cov(cov_ranef, g)
        if (is.null(C) || !all(lg %in% rownames(C))) {
          C0 <- pglmm_predict_cov(if (is.list(object$cov_ranef)) object$cov_ranef, g)
          if (!is.null(C0) && all(lg %in% rownames(C0))) C <- C0
        }
        if (is.null(C) || !all(lg %in% rownames(C))) {
          stop("simulate() with newdata and new values of the random term '", t, "' needs the ",
               "phylogeny of the species of newdata: give it in cov_ranef.", call. = FALSE)
        }
        K <- K * C[lg, lg, drop = FALSE]
        fl <- as.character(fit.lev[[g]])
        dfit <- dfit * ifelse(fl %in% rownames(C), diag(C)[fl], NA)
      } else {
        K <- K * outer(lg, lg, "==")
      }
    }
    sf <- object$scale_factors[t]
    cs <- if (is.null(sf) || is.na(sf) || !any(is.finite(dfit))) 1 else sf / mean(dfit, na.rm = TRUE)
    u <- rmvnorm_cov(as.numeric(s2[[t]]) * cs * K, nsim)
    v <- matrix(0, n, nsim)
    v[ok, ] <- u[match(key[ok], keyL), , drop = FALSE]
    if (info$lhs != "1") v <- v * as.numeric(newdata[[info$lhs]])
    out <- out + v
  }
  out
}

# Whether a family is zero-inflated (zeroinflated.poisson, ...)
pglmm_is_zi_family <- function(family) isTRUE(grepl("^zeroinflated", as.character(family)[1]))

# na.action of predict(newdata): "pass", "omit", "exclude" or "fail", from the
# function or its name
pglmm_predict_na_arg <- function(na.action) {
  if (is.null(na.action)) return("pass")
  if (is.function(na.action)) {
    for (a in c("pass", "omit", "exclude", "fail")) {
      if (identical(na.action, get(paste0("na.", a), envir = asNamespace("stats")))) return(a)
    }
    stop("na.action should be na.pass, na.omit, na.exclude or na.fail.", call. = FALSE)
  }
  a <- sub("^na[.]", "", as.character(na.action)[1])
  if (!a %in% c("pass", "omit", "exclude", "fail")) {
    stop("na.action should be na.pass, na.omit, na.exclude or na.fail.", call. = FALSE)
  }
  a
}
