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
#' @param gaussian.pred When family is gaussian, which type
#'   of prediction to calculate? Option `nearest_node` (default) gives the
#'   fitted values conditional on the estimated random effects (i.e. Xb + Zu,
#'   with u from [ranef()]), which is the same as `fitted()` or `predict()` of
#'   `lme4`. Option `tip_rm` gives leave-one-out predictions: each data point is
#'   removed, then predicted with the remaining ones (i.e. Xb plus the
#'   prediction of its residual given the residuals of all other data points).
#'   With `bayes = TRUE`, these are the posterior means given the other data points,
#'   computed from the fit without refitting it (which needs `posterior.sample = TRUE`, the
#'   default of [pglmm()]). The other families have no `tip_rm` predictions: the
#'   argument is not used.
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
  } else if (pglmm_is_bayes(x) && x$family == "gaussian" && ptype == "tip_rm") {
    predicted.values <- pglmm_bayes_leave_one_out(x)
  } else if (pglmm_is_bayes(x)) {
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
        iV.pieces <- pglmm_sparse_iV_pieces(x)
        iVH <- as.vector(pglmm_sparse_iV_mult(iV.pieces, H))
        iVd <- pglmm_sparse_iV_diag(iV.pieces)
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
      # X %*% B + b (+ offset), with b the estimates of the random effects (not
      # from mu, which is rounded or bounded for large values; fits of earlier
      # versions and of the dense code only have mu)
      predicted.values <- if (is.null(x$eta)) spec$linkfun(as.vector(x$mu)) else x$eta
    } else {
      phyr_abort("no predicted values for family ", x$family, " yet")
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
  fit.formula <- object$formula
  if (!inherits(fit.formula, "formula") || is.null(attr(terms(fit.formula), "offset"))) return(0)
  mframe <- tryCatch(model.frame(fit.formula, data = object$data, na.action = NULL), error = function(e) NULL)
  offset.values <- if (!is.null(mframe)) model.offset(mframe)
  if (is.null(offset.values) || length(offset.values) != nrow(object$X)) return(0)
  as.numeric(offset.values)
}

# inverse link function of a fitted model; family is a string, which can be the
# name used by INLA for zero-inflated models (e.g. zeroinflatedbinomial1). With
# the fitted model (object), the mean of the response (for zero-inflated
# families, (1 - zi) times the inverse link)
pglmm_linkinv <- function(family, object = NULL, newdata = NULL) {
  spec <- pglmm_family_spec(family)
  if (identical(family, "ordbeta") && !is.null(object)) {
    # (from eta, not from the probability of the beta, which is bounded)
    return(function(eta) {
      out <- pglmm_ordbeta_mean(eta, pglmm_disp_value(object))$mean
      attributes(out) <- attributes(eta)
      out
    })
  }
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
  if (is.null(size) && pglmm_is_bayes(object)) size <- object$inla.model$.args$Ntrials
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
    phyr_abort("no residual methods for family ", object$family, " yet")
  }
  type <- match.arg(type, c("deviance", "response", "pearson", "working"))

  if (object$family == "gaussian") {
    # (deviance residuals of gaussian models are the response residuals, as
    # lme4 and glm(); they were an error)
    if (type == "deviance") type <- "response"
    res <- as.numeric(object$Y) - pglmm_predicted_values(object)$Y_hat
    # with prior weights w, the residual variance of an observation is s2resid / w
    # (v + s2_e with known sampling variances v, see pglmm_gaussian_obs_var())
    obs.var <- pglmm_gaussian_obs_var(object)
    if (scaled && type != "working") {
      res <- res / sqrt(obs.var)
    } else if (type == "pearson") {
      res <- res * sqrt(pglmm_gaussian_scale(object) / obs.var)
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
    resp.mean <- pglmm_response_mean(object, mu, spec)
    res <- switch(type,
      deviance = {
        dev.res <- sqrt(pmax(fam$dev.resids(y, mu, wt), 0))
        ifelse(y > resp.mean, dev.res, -dev.res)
      },
      response = y - resp.mean,
      pearson = (y - resp.mean) / sqrt(pglmm_response_var(fam, mu, wt, value, spec$family, zi.family)),
      working = {
        if (!is.null(spec$response)) {
          phyr_abort("no working residuals for ", if (zi.family) "zero-inflated" else "ordered beta", " families")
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
  rnames <- rownames(object$data)
  if (!is.null(keep) && !is.null(rnames) && length(keep) == length(x)) names(x) <- rnames[keep]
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
#'   the linear predictor (for binomial models, the probabilities of success), for
#'   the zero-inflated families \eqn{(1 - zi) \mu}{(1 - zi) mu}, the mean of the
#'   zero-inflated distribution, and for ordered beta models, the mean of the response
#'   with its values of 0 and 1.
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
  if (pglmm_is_bayes(object)) {
    fit.resp <- pglmm_predicted_values(object, type = "response")$Y_hat
  } else {
    if (!is.null(pglmm_family_spec(object$family))) {
      fit.resp <- pglmm_response_mean(object, object$mu[, 1])
    } else {
      fit.resp <- pglmm_predicted_values(object, ...)$Y_hat
    }
  }

  pglmm_obs_names(object, unname(fit.resp))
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
#'   terms), except the levels of phylogenetic terms that can be predicted from
#'   the phylogeny (next two points).
#' * Combinations of nested terms with one phylogeny, such as `(1 | sp__@site)`,
#'   that were not in the data (a species at a site where it was not observed) are
#'   predicted from the phylogeny used to fit the model, from the estimates of the
#'   other species at the same site.
#' * New species of phylogenetic terms (e.g. `(1 | sp__)` and `(1 | sp__@site)`) are
#'   predicted from the phylogeny when `cov_ranef` gives a phylogeny (or covariance
#'   matrix) that includes them (the fit only keeps the species of its data): their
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
#'   posterior distribution of the fixed and random effects (as those of
#'   `INLA::inla.posterior.sample()`, but much faster; they need a model fitted
#'   with `posterior.sample = TRUE`, the default), or with `newdata = NULL`, of the
#'   linear predictor of the observations (with the observation-level term
#'   `1|obs`). As with `bayes = FALSE`, levels of random terms without
#'   phylogeny that are not in the data (`allow.new.levels = TRUE`) are drawn
#'   with the variance of the term (of each sample), new species predicted
#'   from the phylogeny (`cov_ranef`) include their variance given the species
#'   of the data, new times or sites whose effect is not predicted (set to zero) are drawn
#'   with the variance of the term, and other new levels of phylogenetic terms give `NA`.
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
#' Samples of the joint posterior take a few seconds at most, except for large models.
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
#'   logit (these two do not depend on `re.form`; with `bayes = TRUE`, for
#'   models with covariates in `ziformula`).
#' @param cov_ranef A named list as `cov_ranef` of [pglmm()], with phylogenies (or
#'   covariance matrices) that include species of `newdata` that are not in the data
#'   used to fit the model, to predict their random effects from the phylogeny (see
#'   Details). Not needed for species of the data (e.g. at new sites or in new
#'   combinations of nested terms): the phylogeny of the fit is used.
#' @param allow.new.levels Whether to allow levels of grouping variables in
#'   `newdata` that were not in the data used to fit the model. If `TRUE`,
#'   their random effects are set to zero, unless they can be predicted from the
#'   phylogeny (see Details; zero also for missing levels, `NA`, as `lme4`); if `FALSE` (default), they give an error (and missing levels give
#'   `NA`). Only used with `newdata`.
#' @param se.fit Whether to return the standard errors of the predictions
#'   (for models fitted with `bayes = TRUE`, the posterior standard
#'   deviations, see Details). For models fitted with `bayes = FALSE`: without
#'   random effects (`re.form = NA`), they come from the covariance matrix of the fixed effects
#'   ([vcov()][vcov.communityPGLMM()]). With the random effects (`re.form =
#'   NULL`, models fitted with the sparse code or `method = "Laplace"`), they are
#'   the standard errors of prediction of the fixed and random effects together
#'   (from the mixed model equations), with the uncertainty of the estimated variances and
#'   other parameters, as those of `glmmTMB`; a level of a random term
#'   without phylogeny that is not in the data (`allow.new.levels = TRUE`)
#'   adds the variance of the term, as does a new site of `(1 | sp__@site)` for
#'   a species of the phylogeny, and other new levels give `NA`. With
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
#'
#' # bayes = TRUE: posterior standard deviations and credible intervals
#' \donttest{
#' if (requireNamespace("INLA", quietly = TRUE)) {
#'   fit_b <- pglmm(pa ~ shade + (1 | sp__) + (1 | site),
#'     data = dat, family = "binomial", cov_ranef = list(sp = phy), bayes = TRUE
#'   )
#'   set.seed(1) # the intervals are from samples of the posterior
#'   print(predict(fit_b, newdata = newdat, type = "response", interval = "credible"))
#'   print(predict(fit_b, newdata = newdat, re.form = NA, se.fit = TRUE))
#' }
#' }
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
  na.fun <- pglmm_predict_na_arg(na.action)
  if (!is.null(newdata) && na.fun %in% c("omit", "fail")) {
    r <- predict.communityPGLMM(object, newdata = newdata, re.form = re.form, type = type,
                                allow.new.levels = allow.new.levels, se.fit = se.fit,
                                interval = interval, level = level, cov_ranef = cov_ranef,
                                nsamp = nsamp, ...)
    fit <- if (is.list(r)) r$fit else r
    bad <- is.na(fit[, 1])
    if (!any(bad)) return(r)
    if (na.fun == "fail") phyr_abort("missing values in the predictions (of rows of newdata with missing values).")
    keep <- function(x) if (is.null(dim(x))) x[!bad] else x[!bad, , drop = FALSE]
    return(if (is.list(r)) lapply(r, keep) else keep(r))
  }
  if (interval == "credible") {
    if (!pglmm_is_bayes(object)) {
      phyr_abort("interval = \"credible\" is for models fitted with bayes = TRUE; use interval = ",
                 "\"confidence\".")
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
    phyr_abort("level should be a number between 0 and 1 (e.g. 0.95).")
  }
  if (type %in% c("conditional", "zprob", "zlink")) {
    return(pglmm_predict_zi_types(object, newdata, re.form, type, allow.new.levels, se.fit,
                                  interval, level, cov_ranef, nsamp, ...))
  }
  re.terms <- pglmm_re_form_terms(object, re.form)
  no.re <- identical(re.terms, character(0))
  want.se <- isTRUE(se.fit) || interval == "confidence"
  if (!is.null(re.terms) && !no.re && want.se) {
    phyr_abort("se.fit and interval are available with re.form = NULL (all the random terms) or NA ",
               "(none).")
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
  newX <- pglmm_predict_X(object, newdata)
  if (in.sample && is.null(re.terms) || in.sample && no.re) {
    # the predictions of the fit (as without se.fit), with the modes of the
    # observation-level term 1|obs
    eta <- as.vector(pglmm_predicted_values(object, re.form = if (no.re) NA, type = "link", ...)$Y_hat)
  } else {
    eta <- as.vector(newX$X %*% as.vector(object$B))
    if (in.sample) {
      eta <- eta + pglmm_offset(object)
    } else if (!is.null(newX$offset)) {
      eta <- eta + newX$offset
    }
    if (!no.re) {
      eta <- eta + pglmm_predict_ranef(object, newdata, allow.new.levels = allow.new.levels,
                                       cov_ranef = cov_ranef, terms = re.terms)
    }
  }
  if (want.se && pglmm_is_bayes(object)) {
    return(pglmm_predict_bayes(object, newdata, newX, eta, in.sample, no.re, type, se.fit, interval,
                               level, allow.new.levels, cov_ranef, nsamp, ...))
  }
  se <- NULL
  if (want.se) {
    se <- if (no.re) {
      sqrt(pglmm_fixed_var(object, newX$X))
    } else {
      pglmm_predict_se_re(object, newdata, newX$X, allow.new.levels, cov_ranef = cov_ranef, par = TRUE)
    }
  }
  # (the derivatives of the predictions in the variances and the other parameters)
  J <- attr(se, "J")
  se <- as.vector(se)
  # (with a ziformula, the response mean has zi of the rows of newdata)
  linkinv <- pglmm_linkinv(object$family, object, newdata)
  fit <- matrix(if (type == "response") linkinv(eta) else eta, ncol = 1,
                dimnames = list(rownames(newdata), "Y_hat"))
  # the mean of zero-inflated models, (1 - zi) mu: its standard errors by the
  # delta method, with the uncertainty of zi and its covariance with the fixed
  # effects, and the intervals from those of its log (positive)
  # (the mean of ordered beta models depends on the cutpoints too)
  if (want.se && type == "response" && identical(object$family, "ordbeta")) {
    return(pglmm_predict_ordbeta(object, newX$X, eta, se, fit, isTRUE(se.fit), interval, level, J))
  }
  zi.joint <- if (want.se && type == "response") pglmm_zi_joint(object, newdata, newX$X)
  if (!is.null(zi.joint)) {
    if (!no.re && !is.null(J) && !is.null(object$par.cov$W.zi)) {
      zi.joint$cov <- rowSums((J %*% object$par.cov$W.zi) * zi.joint$Z)
    }
    spec <- pglmm_family_spec(object$family)
    # (from the derivatives of the log of the mean in the two linear predictors,
    # which are bounded: the mean itself can be as small as 1e-300)
    a <- switch(spec$link, log = 1, logit = stats::plogis(-eta),
                stats::make.link(spec$link)$mu.eta(eta) / spec$linkinv(eta))
    b <- -zi.joint$zi
    se.log <- sqrt(pmax(a^2 * se^2 + b^2 * zi.joint$var + 2 * a * b * zi.joint$cov, 0))
    r <- fit[, 1]
    if (interval == "confidence") {
      z <- stats::qnorm(1 - (1 - level) / 2)
      fit <- cbind(fit, lower = r * exp(-z * se.log), upper = r * exp(z * se.log))
    }
    if (!isTRUE(se.fit)) return(fit)
    return(list(fit = fit, se.fit = stats::setNames(r * se.log, rownames(newdata))))
  }
  if (interval == "confidence") {
    z <- stats::qnorm(1 - (1 - level) / 2)
    bounds <- cbind(lower = eta - z * se, upper = eta + z * se)
    if (type == "response") bounds <- linkinv(bounds)
    fit <- cbind(fit, bounds)
  }
  if (!isTRUE(se.fit)) return(fit)
  if (type == "response") se <- se * abs(pglmm_mu_eta(object, eta, newdata))
  list(fit = fit, se.fit = stats::setNames(se, rownames(newdata)))
}

# predict(type = "response") with standard errors or intervals of ordered beta models: by the
# delta method for the mean of y, a function of the linear predictor eta (standard errors se)
# and of the cutpoints, with their covariance matrix (cut.cov) and their covariances with
# the fixed effects (cut.Bcov; without them, e.g. if the Hessian failed, the uncertainty of
# eta only). The intervals are from the logit of the mean.
pglmm_predict_ordbeta <- function(object, X, eta, se, fit, se.fit, interval, level, J = NULL) {
  value <- pglmm_disp_value(object)
  at <- pglmm_ordbeta_mean(eta, value)
  # (from the linear predictor, not from the bounded probabilities)
  fit[, 1] <- at$mean
  XC <- NULL
  if (!is.null(object$cut.Bcov) && !anyNA(object$cut.cov)) {
    # (the covariances with X b as its variances, see pglmm_fixed_var())
    scaled <- object$B.cov.scaled
    XC <- if (!is.null(J) && !is.null(object$par.cov$W.zi)) {
      J %*% object$par.cov$W.zi
    } else if (is.null(scaled$zi)) {
      X %*% object$cut.Bcov
    } else {
      (X %*% scaled$A) %*% scaled$zi
    }
  }
  # the standard errors of a function with these derivatives
  delta_se <- function(d) {
    v <- (d$d.eta * se)^2
    if (!is.null(XC)) {
      d.cut <- d$d.cut[, is.finite(value[2:3]), drop = FALSE]
      v <- v + rowSums((d.cut %*% object$cut.cov) * d.cut) + 2 * d$d.eta * rowSums(XC * d.cut)
    }
    sqrt(pmax(as.vector(v), 0))
  }
  se.mean <- delta_se(at)
  if (interval == "confidence") {
    z <- stats::qnorm(1 - (1 - level) / 2)
    on.logit <- pglmm_ordbeta_logit_mean(eta, value)
    se.logit <- delta_se(on.logit)
    fit <- cbind(fit, lower = stats::plogis(on.logit$logit - z * se.logit),
                 upper = stats::plogis(on.logit$logit + z * se.logit))
  }
  if (!se.fit) return(fit)
  list(fit = fit, se.fit = stats::setNames(se.mean, rownames(fit)))
}

# Variances of X b, for the rows of X (bayes = FALSE), from the covariance matrix
# of the coefficients of the centred and scaled X (B.cov.scaled): with that of the
# coefficients of X (vcov(); fits of earlier versions), large variances cancel
# for covariates far from zero relative to their variation
pglmm_fixed_var <- function(object, X) {
  scaled <- object$B.cov.scaled
  if (is.null(scaled)) return(pmax(rowSums((X %*% vcov(object)) * X), 0))
  X <- X %*% scaled$A
  pmax(rowSums((X %*% scaled$cov) * X), 0)
}

# Zero inflation of a model fitted with bayes = FALSE by the rows of newdata
# (X: their model matrix of the fixed effects): the probabilities zi, and the
# variances of the linear predictor of zi (logit scale, var) and its
# covariances with x'b (cov); NULL for other models or when the covariances
# are not available (then those of earlier fits, without the uncertainty of
# zi). See pglmm_zi_coefs().
pglmm_zi_joint <- function(object, newdata, X) {
  zi.coefs <- pglmm_zi_coefs(object)
  if (is.null(zi.coefs) || is.null(object$zi.Bcov) || anyNA(zi.coefs$cov)) return(NULL)
  Z <- pglmm_zi_X(object, newdata)
  eta.zi <- as.vector(Z$X %*% zi.coefs$coef) + Z$offset
  # (the covariances with X b as its variances, see pglmm_fixed_var())
  scaled <- object$B.cov.scaled
  XC <- if (is.null(scaled$zi)) X %*% object$zi.Bcov else (X %*% scaled$A) %*% scaled$zi
  list(zi = stats::plogis(eta.zi), Z = Z$X, var = rowSums((Z$X %*% zi.coefs$cov) * Z$X), cov = rowSums(XC * Z$X))
}

# The coefficients of zero inflation (logit scale) of a fit and their covariance
# matrix: those of the ziformula, or for a constant zi (bayes = FALSE), the
# intercept logit(zi); NULL for other models
pglmm_zi_coefs <- function(object) {
  if (!pglmm_is_zi_family(object$family) || (pglmm_is_bayes(object) && is.null(object$zi.coef))) return(NULL)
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
      phyr_abort("type = \"", type, "\" is for zero-inflated models.")
    }
    if (pglmm_is_bayes(object) && is.null(object$zi.coef)) {
      phyr_abort("type = \"", type, "\" is for models fitted with bayes = FALSE or with a ziformula ",
                 "with covariates (here, zi is constant: see the fit).")
    }
    zi.coefs <- pglmm_zi_coefs(object)
    if (is.null(newdata)) {
      keep <- pglmm_kept_rows(object)
      data.used <- if (is.null(keep)) object$data else object$data[keep, , drop = FALSE]
      if (pglmm_na_pad(object)) {
        return(pglmm_napad(object, pglmm_predict_zi_types(
          pglmm_na_strip(object), data.used, re.form, type, allow.new.levels, se.fit, interval, level,
          cov_ranef, nsamp, ...)))
      }
      newdata <- data.used
    }
    newdata <- as.data.frame(newdata)
    Z <- pglmm_zi_X(object, newdata)
    eta.zi <- as.vector(Z$X %*% zi.coefs$coef) + Z$offset
    se <- sqrt(pmax(rowSums((Z$X %*% zi.coefs$cov) * Z$X), 0))
    trans <- if (type == "zprob") stats::plogis else identity
    fit <- matrix(trans(eta.zi), ncol = 1, dimnames = list(rownames(newdata), "Y_hat"))
    if (pglmm_is_bayes(object) && (isTRUE(se.fit) || interval == "confidence")) {
      # (posterior standard deviations and credible intervals)
      samples <- trans(as.matrix(Z$X %*% pglmm_bayes_zi_draws(object$inla.model, object$zi.scaling, as.integer(nsamp))) + Z$offset)
      if (interval == "confidence") {
        fit <- cbind(fit, lower = apply(samples, 1, pglmm_quantile, (1 - level) / 2),
                     upper = apply(samples, 1, pglmm_quantile, (1 + level) / 2))
      }
      if (!isTRUE(se.fit)) return(fit)
      return(list(fit = fit, se.fit = stats::setNames(apply(samples, 1, stats::sd), rownames(newdata))))
    }
    if (interval == "confidence") {
      z <- stats::qnorm(1 - (1 - level) / 2)
      fit <- cbind(fit, lower = trans(eta.zi - z * se), upper = trans(eta.zi + z * se))
    }
    if (!isTRUE(se.fit)) return(fit)
    if (type == "zprob") se <- se * stats::dlogis(eta.zi)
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
pglmm_predict_bayes <- function(object, newdata, newX, eta, in.sample, no.re, type, se.fit, interval,
                                level, allow.new.levels, cov_ranef, nsamp, ...) {
  if (!is.numeric(nsamp) || length(nsamp) != 1 || !is.finite(nsamp) || nsamp < 2) {
    phyr_abort("nsamp should be a number of posterior samples (2 or more, e.g. 1000).")
  }
  n <- nrow(newdata)
  pred.in <- in.sample && !no.re
  samples <- pglmm_bayes_predict_samples(object, newdata, newX, in.sample, no.re, type, allow.new.levels,
                                         cov_ranef, as.integer(nsamp))
  if (type == "response") {
    fit <- if (pred.in) {
      pglmm_predicted_values(object, type = "response", ...)$Y_hat
    } else {
      pglmm_linkinv(object$family, object, newdata)(eta)
    }
  } else {
    fit <- eta
  }
  fit <- matrix(fit, ncol = 1, dimnames = list(rownames(newdata), "Y_hat"))
  ok <- rowSums(!is.finite(samples)) == 0
  if (interval == "confidence") {
    bounds <- matrix(NA_real_, n, 2, dimnames = list(rownames(newdata), c("lower", "upper")))
    if (any(ok)) {
      bounds[ok, ] <- t(apply(samples[ok, , drop = FALSE], 1, stats::quantile,
                          probs = c((1 - level) / 2, (1 + level) / 2), names = FALSE))
    }
    fit <- cbind(fit, bounds)
  }
  if (!isTRUE(se.fit)) return(fit)
  se <- rep(NA_real_, n)
  se[ok] <- apply(samples[ok, , drop = FALSE], 1, stats::sd)
  list(fit = fit, se.fit = stats::setNames(se, rownames(newdata)))
}

# The samples (n x nsamp) of the posterior of the linear predictor (type =
# "link") or of the mean of the response ("response") for the rows of newdata,
# see pglmm_predict_bayes()
pglmm_bayes_predict_samples <- function(object, newdata, newX, in.sample, no.re, type, allow.new.levels,
                                        cov_ranef, nsamp) {
  pred.in <- in.sample && !no.re
  draws <- pglmm_bayes_predict_draws(object, nsamp, predictor = pred.in, ranef = !in.sample && !no.re,
                                     zi.joint = type == "response" && (pglmm_is_zi(object) || identical(object$family, "ordbeta")))
  if (pred.in) {
    samples <- draws$eta
  } else {
    offset.values <- if (in.sample) pglmm_offset(object) else if (!is.null(newX$offset)) newX$offset else 0
    samples <- as.matrix(newX$X %*% draws$beta) + offset.values
    if (!no.re) {
      samples <- samples + pglmm_predict_ranef(object, newdata, allow.new.levels = allow.new.levels,
                                               cov_ranef = cov_ranef, draws = draws)
    }
  }
  spec <- pglmm_family_spec(object$family)
  if (type != "response" || is.null(spec)) return(samples)
  if (!is.null(draws$cuts)) {
    # (ordered beta models: with the cutpoints of each sample)
    for (j in seq_len(ncol(samples))) samples[, j] <- pglmm_ordbeta_mean(samples[, j], c(NA, draws$cuts[, j]))$mean
    return(samples)
  }
  samples <- spec$linkinv(samples)
  if (is.null(spec$response)) return(samples)
  # the mean of the response, with zi of each sample
  if (!is.null(draws$zi.coef)) {
    # (ziformula: poisson and binomial models, whose value is zi)
    Z <- pglmm_zi_newX(object, newdata)
    return(samples * stats::plogis(-(as.matrix(Z$X %*% draws$zi.coef) + Z$offset)))
  }
  v <- pglmm_disp_value(object, spec)
  zi <- if (is.null(draws$zi)) rep(v[length(v)], nsamp) else draws$zi
  for (j in seq_len(nsamp)) samples[, j] <- spec$response(samples[, j], replace(v, length(v), zi[j]))
  samples
}

# (a quantile that is NA with missing values)
pglmm_quantile <- function(x, p) if (anyNA(x)) NA_real_ else stats::quantile(x, p, names = FALSE)

# d mu / d eta of the link function of a fitted model (for the standard errors
# on the scale of the response)
pglmm_mu_eta <- function(object, eta, newdata = NULL) {
  spec <- pglmm_family_spec(object$family)
  link <- if (is.null(spec)) "identity" else spec$link
  if (identical(object$family, "ordbeta")) return(pglmm_ordbeta_mean(eta, pglmm_disp_value(object))$d.eta)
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
# conditional on the estimated variances; with par = TRUE, with their uncertainty (see
# pglmm_fit_derivatives(); the derivatives are then the attribute J). New levels of terms without
# phylogeny, and new levels of the other variable of nested terms with one (e.g. a
# species of the phylogeny at a new site), add the variance of the term; other new
# levels give NA.
# Fits estimated with reduced terms (R/pglmm-reduce.R) use these: new values of
# their spatial terms are a combination of the values of the reduced terms and
# an independent part (pglmm_reduced_rows()). whole: with all the nodes of the
# terms instead (the same values, slower; for the tests).
pglmm_predict_se_re <- function(object, newdata, X, allow.new.levels = FALSE, cov_ranef = NULL, whole = FALSE, par = FALSE) {
  if (is.null(object$sparse)) {
    phyr_abort("se.fit and interval with the random effects (re.form = NULL) are available for ",
               "models fitted with the sparse code (sparse = TRUE, the default) or method = ",
               "\"Laplace\"; use re.form = NA for the fixed effects only.")
  }
  sparse.info <- object$sparse
  # (new species in terms nested with a mesh or times: a row then has several
  # nodes of the phylogeny, with all the nodes of the terms)
  whole <- whole || pglmm_field_has_new_species(object, newdata)
  reduced <- if (!whole && !is.null(sparse.info$pre$parts)) pglmm_field_restore_reduced(object, start = "fit")
  iV.pieces <- pglmm_sparse_iV_pieces(object, if (is.null(reduced)) pglmm_fit_setup(object) else reduced$setup)
  setup <- iV.pieces$pre
  field.of <- vapply(reduced$fields, function(f) f$k, 1)
  n <- nrow(newdata)
  q <- setup$q
  offset <- match(seq_along(sparse.info$terms), setup$term.of.col) - 1L
  ii <- jj <- xx <- list()
  ii.extra <- jj.extra <- xx.extra <- list()
  newvar <- numeric(n)
  # (the part of each term in newvar, for the correlated ones)
  newvar.of <- list()
  bad <- rep(FALSE, n)
  for (k in seq_along(sparse.info$terms)) {
    z <- sparse.info$terms[[k]]
    newvar.before <- newvar
    if (!is.null(reduced) && is.null(z$A.levels)) z$pick <- reduced$terms[[k]]$pick
    info <- pglmm_term_info(object, z$name)
    groups <- if (is.null(info)) z$group else info$group
    lhs <- if (is.null(info)) "1" else info$lhs
    if (!all(groups %in% names(newdata)) || (lhs != "1" && !lhs %in% names(newdata))) {
      phyr_abort("newdata does not have the variables of the random term '", z$name, "'.")
    }
    x <- if (lhs == "1") rep(1, n) else as.numeric(newdata[[lhs]])
    # (as the prediction)
    bad[!stats::complete.cases(newdata[groups])] <- TRUE
    if (!is.null(z$A.levels)) {
      # a spatial term: the rows of A of the sites (and of new locations)
      field.new <- pglmm_field_term_rows(object, z, newdata, new.species = TRUE, cov_ranef = cov_ranef)
      miss <- !field.new$known & stats::complete.cases(newdata[groups])
      if (any(miss)) {
        if (!allow.new.levels) phyr_abort(pglmm_field_rows_msg(object, z, newdata, miss))
      }
      # (the field at an unknown location: its marginal variance; new species:
      # their variance given those of the fit)
      add <- which(field.new$var > 0 & stats::complete.cases(newdata[groups]) & !is.na(x))
      newvar[add] <- newvar[add] + iV.pieces$thc[offset[k] + 1L]^2 / iV.pieces$c * x[add]^2 * field.new$var[add]
      if (!is.null(reduced)) {
        new <- pglmm_reduced_rows(reduced$fields[[match(k, field.of)]]$field, sparse.info$pre$parts[[k]], field.new$A)
        field.new$A <- new$K
        x.new <- ifelse(is.na(x), 0, x)
        newvar <- newvar + iV.pieces$thc[offset[k] + 1L]^2 / iV.pieces$c * x.new^2 * new$var
      }
      A.trip <- Matrix::summary(as(field.new$A, "generalMatrix"))
      ok <- !is.na(x[A.trip$i])
      ii[[k]] <- A.trip$i[ok]
      jj[[k]] <- offset[k] + A.trip$j[ok]
      xx[[k]] <- x[A.trip$i[ok]] * A.trip$x[ok] * iV.pieces$thc[offset[k] + A.trip$j[ok]]
      next
    }
    key.new <- do.call(paste, c(lapply(groups, function(g) as.character(newdata[[g]])), sep = "\r"))
    if (isTRUE(z$nested)) {
      lab <- z$labels
      key <- do.call(paste, c(lapply(groups, function(g) as.character(lab[[g]])), sep = "\r"))
      col <- z$pick[match(key.new, key)]
    } else {
      col <- match(key.new, as.character(z$labels))
      if (isTRUE(z$phy)) col[!col %in% z$level.order] <- NA # internal nodes are not levels
    }
    miss <- is.na(col) & stats::complete.cases(newdata[groups])
    is.phy <- if (is.null(info)) z$phy else info$phy
    repul <- !is.null(info) && any(info$repulsion[is.phy])
    if (any(miss) && repul && !allow.new.levels) pglmm_stop_new_repulsion(z$name)
    if (any(miss) && sum(is.phy) == 1 && !repul) {
      # new levels of phylogenetic terms: u = w' u_S + e, with e
      # independent of everything, of variance s2 condvar (C scaled as the
      # covariance matrix of the fit, whose mean variance of the levels is
      # the scale factor of the term)
      C <- pglmm_predict_cov_new(object, cov_ranef, groups[is.phy])
      if (!is.null(C)) {
        if (isTRUE(z$nested)) {
          lev <- as.data.frame(z$labels)
          level.cols <- z$pick
        } else {
          level.cols <- z$level.order
          lev <- stats::setNames(data.frame(as.character(z$labels)[level.cols]), groups)
        }
        blup <- pglmm_blup_new(lev, groups, is.phy, newdata[miss, groups, drop = FALSE], C)
        cov.scale <- pglmm_new_level_scale(object, z$name, C, groups[is.phy], isTRUE(z$nested), lev[[groups[is.phy]]])
        theta.k <- iV.pieces$thc[offset[k] + 1L]
        rows.miss <- which(miss)
        for (j in seq_along(rows.miss)) {
          b <- blup[[j]]
          r <- rows.miss[j]
          if (is.null(b)) {
            # a nested term at a new level of its other variable, e.g. a
            # species of the phylogeny at a new site: predicted as zero, with
            # the variance of the species
            sp.new <- as.character(newdata[[groups[is.phy]]][r])
            if (allow.new.levels && isTRUE(z$nested) && sp.new %in% rownames(C)) {
              newvar[r] <- newvar[r] + theta.k^2 / iV.pieces$c * x[r]^2 * cov.scale * C[sp.new, sp.new]
              miss[r] <- FALSE
            }
            next
          }
          cols <- offset[k] + level.cols[b$idx]
          ii.extra[[length(ii.extra) + 1L]] <- rep(r, length(cols))
          jj.extra[[length(jj.extra) + 1L]] <- cols
          xx.extra[[length(xx.extra) + 1L]] <- x[r] * b$w * iV.pieces$thc[cols]
          newvar[r] <- newvar[r] + theta.k^2 / iV.pieces$c * x[r]^2 * cov.scale * b$condvar
          miss[r] <- FALSE
        }
      }
    }
    if (any(miss)) {
      if (!allow.new.levels) {
        phyr_abort("newdata has levels of the random term '", z$name, "' that were not in the data ",
                   "used to fit the model. Use allow.new.levels = TRUE.")
      }
      theta.k <- iV.pieces$thc[offset[k] + 1L]
      if (!any(z$phy)) newvar[miss] <- newvar[miss] + theta.k^2 / iV.pieces$c * x[miss]^2 else bad[miss] <- TRUE
    }
    # a slope correlated (r) with its intercept: 2 r x s0 s1 c for the new levels, as
    # their parts are s0^2 c and x^2 s1^2 c (c: the variance of the level given
    # those of the fit, the same for both)
    newvar.of[[z$name]] <- newvar - newvar.before
    cor.with <- pglmm_cor_partner(object, z$name)
    if (!is.null(cor.with)) {
      newvar <- newvar + 2 * cor.with$cor * ifelse(is.na(x), 0, sign(x)) * sqrt(newvar.of[[cor.with$partner]] * newvar.of[[z$name]])
    }
    ok <- !is.na(col) & !is.na(x)
    ii[[k]] <- which(ok)
    jj[[k]] <- offset[k] + col[ok]
    xx[[k]] <- x[ok] * iV.pieces$thc[offset[k] + col[ok]]
  }
  C <- Matrix::sparseMatrix(i = c(unlist(ii), unlist(ii.extra)), j = c(unlist(jj), unlist(jj.extra)),
                            x = c(unlist(xx), unlist(xx.extra)), dims = c(n, q))
  # rows with many columns: by solves
  many <- Matrix::rowSums(C != 0) > 30
  # T = M^-1 Theta Z' D X and S
  # (with X centred and scaled as in the fit: S was singular with e.g. years
  # and their squares, or coordinates in metres)
  scaling <- pglmm_x_cond(object$X)$A
  X.fit <- object$X %*% scaling
  DX <- iV.pieces$dw * X.fit
  TZ <- iV.pieces$thc * as.matrix(Matrix::crossprod(setup$Z, DX))
  Tm <- pglmm_sparse_solve(iV.pieces$L, setup, TZ)
  S <- crossprod(X.fit, DX) - crossprod(TZ, Tm)
  A <- X %*% scaling - as.matrix(C %*% Tm)
  # (the covariance matrix of the fixed effects given the variances: for non-gaussian ML
  # fits, from the Hessian of the likelihood)
  cov.b <- if (par && !is.null(object$par.cov)) object$par.cov$given * iV.pieces$c else solve(S)
  fixed.part <- rowSums((A %*% cov.b) * A)
  # c' M^-1 c of each row, from the entries of M^-1 at the pairs of its columns
  # (selected inverse) when they are on the pattern of M, by solves otherwise
  Ct.csc <- as(Matrix::t(C), "CsparseMatrix")
  n.per.row <- diff(Ct.csc@p)
  row <- rep.int(seq_len(n), n.per.row)
  col <- Ct.csc@i
  val <- Ct.csc@x
  quad <- numeric(n)
  q.aux <- if (is.null(setup$qa)) q else setup$qa
  keys <- setup$mi + as.numeric(setup$mj) * q.aux
  a <- b <- list()
  for (k in seq_len(max(c(n.per.row[!many], 1L))) - 1L) {
    t1 <- seq_len(max(length(val) - k, 0))
    t1 <- t1[row[t1] == row[t1 + k] & !many[row[t1]]]
    a[[k + 1L]] <- t1
    b[[k + 1L]] <- t1 + k
  }
  mult <- rep(c(1, rep(2, length(a) - 1L)), lengths(a))
  a <- unlist(a)
  b <- unlist(b)
  off.rows <- which(many)
  if (length(a)) {
    lo <- pmin(col[a], col[b])
    hi <- pmax(col[a], col[b])
    on.pattern <- (lo + as.numeric(hi) * q.aux) %in% keys
    off.rows <- c(off.rows, unique(row[a][!on.pattern]))
    use <- on.pattern & !row[a] %in% off.rows
    if (any(use)) {
      z <- pglmm_sparse_inv_at(iV.pieces$L, lo[use], hi[use])
      quad <- quad + pglmm_sum_by(mult[use] * val[a][use] * val[b][use] * z, row[a][use], n)
    }
  }
  for (idx in split(off.rows, ceiling(seq_along(off.rows) / 200))) {
    R <- as.matrix(Ct.csc[, idx, drop = FALSE])
    quad[idx] <- colSums(R * pglmm_sparse_solve(iV.pieces$L, setup, R))
  }
  # the uncertainty of the variances and the other parameters
  J <- NULL
  if (par && length(object$par.cov$keep)) {
    par.cov <- object$par.cov
    ranef_of <- function(fit) pglmm_predict_ranef(fit, newdata, allow.new.levels = allow.new.levels, cov_ranef = cov_ranef)
    J <- tryCatch(X %*% (par.cov$A %*% par.cov$D) + pglmm_fit_derivatives(object, ranef_of)$J, error = function(e) NULL)
    if (is.null(J)) phyr_warn("The standard errors do not include the uncertainty of the variances, which could not be computed.")
  }
  out <- sqrt(pmax((fixed.part + quad) / iV.pieces$c + newvar + pglmm_quad_diag(J, object$par.cov$W), 0))
  out[bad] <- NA
  if (!is.null(J)) attr(out, "J") <- J
  out
}

# What pglmm_predict_X() needs from the data of the fit: the terms of the fixed
# effects (with the data-dependent coefficients of poly(), scale(), ...),
# the levels of the factors and the contrasts of the fit (not those of the
# current options("contrasts"))
pglmm_fixed_info <- function(object) {
  mframe <- model.frame(object$formula, data = object$data, na.action = NULL)
  terms.X <- delete.response(terms(mframe))
  contr <- attr(object$X, "contrasts")
  if (is.null(contr)) contr <- attr(model.matrix(terms(mframe), data = mframe), "contrasts")
  list(terms = terms.X, xlevels = .getXlevels(terms.X, mframe), contrasts = contr)
}

# Design matrix of the fixed effects (and offset, NULL if none) for new data,
# built with the factor levels, contrasts, and data-dependent terms (e.g.
# poly(), scale()) of the data used to fit the model
pglmm_predict_X <- function(object, newdata) {
  # (stored by the fit; computed for fits of earlier versions)
  fixed.info <- if (is.null(object$fixed.info)) pglmm_fixed_info(object) else object$fixed.info
  terms.X <- fixed.info$terms
  # (an offset given to pglmm() as a vector, not as columns of the data)
  if (".pglmm_offset" %in% all.vars(terms.X) && ".pglmm_offset" %nin% names(newdata)) {
    phyr_abort("The offset of the model was given as a vector (offset = ", deparse1(object$call$offset),
               "), whose values for newdata are not known: fit the model with an offset of columns of ",
               "the data (e.g. offset = log(area)), which newdata then has.")
  }
  vars.missing <- setdiff(all.vars(terms.X), names(newdata))
  if (length(vars.missing)) {
    phyr_abort("newdata does not have the predictor(s): ", paste(vars.missing, collapse = ", "))
  }
  # (model.frame() drops the contrasts set on the factors of newdata, with a
  # warning; those of the fit are given to model.matrix())
  x.levels <- fixed.info$xlevels
  # (logical variables made factors by the fit, e.g. for their contrasts: as
  # factors in newdata too; model.frame() warned that they are not factors)
  for (v in intersect(names(x.levels), names(newdata))) {
    if (is.logical(newdata[[v]])) newdata[[v]] <- factor(as.character(newdata[[v]]), levels = x.levels[[v]])
  }
  mframe <- withCallingHandlers(
    model.frame(terms.X, data = newdata, na.action = na.pass, xlev = x.levels),
    warning = function(w) {
      if (grepl("contrasts dropped from factor", conditionMessage(w))) invokeRestart("muffleWarning")
    }
  )
  X <- model.matrix(terms.X, data = mframe, contrasts.arg = fixed.info$contrasts)
  if (ncol(X) != length(object$B) || !identical(colnames(X), colnames(object$X))) {
    phyr_abort("The design matrix of newdata does not match the fixed effects of the model.")
  }
  offset.values <- model.offset(mframe) # offset() terms of the formula, from newdata
  list(X = X, offset = if (!is.null(offset.values)) as.numeric(offset.values))
}

# Random part (Zu) of the predictions for new data: sum of the estimates of the
# random effects of the levels in newdata, over all random terms.
# With draws (models fitted with bayes = TRUE, see
# pglmm_bayes_predict_draws()): the same sums for each of k posterior samples
# of the random effects (draws$u, one matrix per term, with the rows of
# ranef()), an n x k matrix; new levels of terms without phylogeny
# (allow.new.levels = TRUE) are drawn with the variance of the term of each
# sample (draws$s2), and new levels predicted from the phylogeny
# with their covariance matrix given the levels of the fit (its diagonal: the variances in
# the standard errors of bayes = FALSE); other new levels (of phylogenetic
# terms) are NA. The rows of newdata with the same new level have the same draws.
pglmm_predict_ranef <- function(object, newdata, allow.new.levels = FALSE, cov_ranef = NULL,
                                terms = NULL, draws = NULL) {
  # (for sparse_method = "flow" and spatial terms, the estimates without
  # samples of the posterior)
  sparse.report <- object$bayes_sparse$report
  r <- if (any(vapply(sparse.report, function(z) !is.null(z$Dlev), TRUE))) {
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
  use <- !(names(r) == "1|obs" & pglmm_has_obs_term(object) & vapply(re, length, 1L) <= 1)
  if (!is.null(terms)) use <- use & names(r) %in% terms

  # variables of each random term: grouping variables, and the covariate of slopes
  term.vars <- vector("list", length(r))
  for (i in which(use)) {
    term <- names(r)[i]
    info <- pglmm_term_info(object, term)
    groups <- info$group
    if (is.null(groups) || !all(groups %in% names(r[[i]]))) {
      phyr_abort("Predictions with newdata are not available for the random term '", term,
              "'; they need random terms specified in the formula. Use re.form = NA for ",
              "predictions without random effects.")
    }
    term.vars[[i]] <- list(group = groups, slope = if (info$lhs != "1") info$lhs)
  }
  vars.missing <- setdiff(unlist(term.vars), names(newdata))
  if (length(vars.missing)) {
    phyr_abort("newdata does not have the variable(s) of random terms: ",
            paste(vars.missing, collapse = ", "),
            ". Use re.form = NA for predictions without random effects.")
  }

  # the standard normal draws of the new levels (posterior draws): those of a
  # slope correlated with its intercept have its correlation in each draw (the
  # same levels are new in both terms)
  noise <- list()
  draw_noise <- function(term, n.new) {
    z <- matrix(stats::rnorm(n.new * k), ncol = k)
    cor.with <- pglmm_cor_partner(object, term)
    if (!is.null(cor.with) && !is.null(noise[[cor.with$partner]])) {
      cor.k <- rep(draws$cor[[cor.with$name]], each = n.new)
      z <- cor.k * noise[[cor.with$partner]] + sqrt(1 - cor.k^2) * z
    }
    noise[[term]] <<- z
    z
  }
  for (i in which(use)) {
    term <- names(r)[i]
    e <- r[[i]]
    groups <- term.vars[[i]]$group
    lhs <- term.vars[[i]]$slope

    key.est <- do.call(paste, c(lapply(groups, function(g) as.character(e[[g]])), sep = "\r"))
    key.new <- do.call(paste, c(lapply(groups, function(g) as.character(newdata[[g]])), sep = "\r"))
    idx <- match(key.new, key.est)
    U <- if (!is.null(draws)) draws$u[[i]]
    s2 <- if (!is.null(draws)) draws$s2[i, ]
    est <- if (is.null(draws)) e$estimate[idx] else U[idx, , drop = FALSE]
    na.group <- !complete.cases(newdata[groups])
    new.level <- (if (is.null(draws)) is.na(est) else is.na(idx)) & !na.group
    # (posterior draws: one draw for each new level, the same for all its rows)
    new_draws <- function(sd) {
      keys <- unique(key.new[new.level])
      z <- draw_noise(term, length(keys))
      z[match(key.new[new.level], keys), , drop = FALSE] * sd
    }
    # new levels of phylogenetic terms whose species are in the phylogeny of the
    # fit or in cov_ranef: their best linear unbiased predictions
    # (not with repulsion, whose covariance matrix of the species, the inverse
    # of that of the phylogeny over the species of the fit, has no covariances
    # with new species)
    info <- pglmm_term_info(object, term)
    is.phy <- info$phy
    field.term <- pglmm_field_term(object, term)
    if (!is.null(field.term)) {
      # a spatial term: the field at the sites (and new locations) of
      # newdata, from the estimates (or the draws) of the columns of the term
      # (e.g. A u_nodes; bayes = TRUE: the latent values of INLA, to.latent)
      field.new <- pglmm_field_term_rows(object, field.term, newdata, new.species = TRUE, cov_ranef = cov_ranef)
      A.new <- if (is.null(field.term$to.latent)) field.new$A else field.new$A %*% field.term$to.latent
      est <- if (is.null(draws)) {
        as.vector(A.new %*% pglmm_field_term_values(object, term))
      } else {
        # (new species: with their variation given those of the fit)
        new.part <- if (any(field.new$known & field.new$var > 0)) {
          pglmm_field_draw_new_species(object, field.term, newdata, cov_ranef, k)
        }
        as.matrix(A.new %*% draws$latent[[term]]) +
          if (is.null(new.part)) 0 else new.part * rep(sqrt(s2), each = n)
      }
      new.level <- !field.new$known & !na.group
      if (any(new.level) && !allow.new.levels) {
        phyr_abort(pglmm_field_rows_msg(object, field.term, newdata, new.level))
      }
      if (any(new.level)) pglmm_field_warn_no_location(object, field.term, newdata[new.level, , drop = FALSE])
    }
    if (any(new.level) && any(info$repulsion[is.phy]) && !allow.new.levels) {
      pglmm_stop_new_repulsion(term)
    }
    if (any(new.level) && is.null(field.term) && sum(is.phy) == 1 && !any(info$repulsion[is.phy])) {
      C <- pglmm_predict_cov_new(object, cov_ranef, groups[is.phy])
      if (!is.null(C) && is.null(draws)) {
        est[new.level] <- pglmm_blup_new(e[groups], groups, is.phy, newdata[new.level, groups, drop = FALSE], C,
                                         estimate = e$estimate)
        new.level <- new.level & is.na(est)
      } else if (!is.null(C)) {
        # one draw for each new level (first: its first row), those of the new
        # species of a site together
        first <- which(new.level)[!duplicated(key.new[new.level])]
        noise.new <- draw_noise(term, length(first))
        draws.new <- matrix(NA_real_, length(first), k)
        for (set in pglmm_blup_sets(e[groups], groups, is.phy, newdata[first, groups, drop = FALSE], C)) {
          # (C scaled as the covariance matrix of the fit, as in pglmm_predict_se_re())
          cov.scale <- pglmm_new_level_scale(object, term, C, groups[is.phy], length(groups) > 1, e[[groups[is.phy]]])
          given <- pglmm_blup_given(set, C)
          at <- NULL
          for (site in seq_along(set$rows)) {
            if (!identical(at, set$at[[site]])) {
              at <- set$at[[site]]
              root <- pglmm_cov_root(cov.scale * given$cov[at, at, drop = FALSE])
            }
            rows <- set$rows[[site]]
            draws.new[rows, ] <- crossprod(given$w[, at, drop = FALSE], U[set$idx[[site]], , drop = FALSE]) +
              root %*% noise.new[rows, , drop = FALSE] * rep(sqrt(s2), each = length(rows))
          }
        }
        est[new.level, ] <- draws.new[match(key.new[new.level], key.new[first]), ]
        new.level[new.level] <- is.na(est[new.level, 1])
      }
    }
    if (any(new.level)) {
      if (!allow.new.levels) {
        new.labels <- unique(gsub("\r", ":", key.new[new.level], fixed = TRUE))
        phyr_abort("newdata has levels of the random term '", term,
                "' that were not in the data used to fit the model: ",
                paste(new.labels[seq_len(min(5, length(new.labels)))], collapse = ", "),
                if (length(new.labels) > 5) ", ...",
                ". Use allow.new.levels = TRUE to set their random effects to zero.")
      }
      if (is.null(draws)) {
        est[new.level] <- 0
      } else if (!any(is.phy)) {
        # (drawn with the variance of the term in each sample)
        est[new.level, ] <- new_draws(rep(sqrt(s2), each = sum(new.level)))
      } else {
        # (a new time or site: with the variance of the term, as bayes = FALSE)
        if (!is.null(field.term)) {
          est[new.level, ] <- new_draws(sqrt(outer(field.new$var[new.level], s2)))
        } else {
          est[new.level, ] <- NA
        }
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
#'   row. For binomial models, the numbers of trials are taken
#'   from the response of `newdata` (`cbind(successes, failures)`), or from the variable of
#'   the weights of proportions; they are needed if the data of the fit had more than one trial
#'   (otherwise, one trial is the default). Gaussian responses are simulated without prior weights;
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
#' overdispersion of counts fitted by a poisson model). With `na.action =
#' na.exclude`, the residuals are those of the rows used in the fit.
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
  if (!is_whole_number(nsim) || nsim < 1) {
    phyr_abort("nsim, the number of simulated data sets, should be a positive integer.")
  }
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
pglmm_sim_frame <- function(sim, rng, rnames = NULL) {
  sim <- as.matrix(sim)
  if (is.null(rownames(sim)) && length(rnames) == nrow(sim)) rownames(sim) <- rnames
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

  if (!pglmm_is_bayes(object)) {
    n.obs <- nrow(object$X)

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
      if (full) phyr_abort("full = TRUE is available with re.form = NULL or NA.")
      # (the rows of the fit, with their prior weights and numbers of trials)
      keep <- pglmm_kept_rows(object)
      data.used <- if (is.null(keep)) object$data else object$data[keep, , drop = FALSE]
      sim <- pglmm_simulate_newdata(object, data.used, nsim, re.form, allow.new.levels = FALSE,
                                    cov_ranef = NULL, in.sample = TRUE)
      # (rows named as those of the data, as fitted())
      rownames(sim) <- rownames(data.used)
      return(sim)
    }
    if (object$family == "gaussian") {
      # with prior weights w, the residual variance is s2resid / w (v + s2_e
      # with known sampling variances v)
      sim <- sim + sqrt(pglmm_gaussian_obs_var(object)) * matrix(rnorm(nsim * n.obs), nrow = n.obs)
    } else {
      if (!is.null(pglmm_laplace_wt(object))) phyr_warn("ignoring prior weights")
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
  rnames <- rownames(object$data)
  if (!is.null(keep) && !is.null(rnames) && length(keep) == nrow(sim)) rownames(sim) <- rnames[keep]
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
  sparse.info <- object$sparse
  setup <- sparse.info$pre
  if (setup$qa > setup$q) {
    phyr_abort("simulate() with re.form = NA is not available yet for models with repulsion ",
               "fitted with sparse = TRUE or method = \"Laplace\".")
  }
  if (!is.null(setup$parts) && isTRUE(sparse.info$reduced)) {
    # (fits with reduced terms, see pglmm_setup_parts())
    v <- do.call(rbind, lapply(setup$parts, function(z) {
      if (is.null(z$kron.factors)) pglmm_draw_precision(z$Q, nsim) else pglmm_draw_kron(z$kron.factors, nsim)
    }))
  } else {
    setup <- pglmm_fit_setup(object)
    Q <- setup$M
    Q@x <- setup$qx
    v <- pglmm_draw_precision(Q, nsim)
  }
  # standard deviations of the terms: relative to the residual one for
  # gaussian models
  theta.k <- sparse.info$theta * (if (object$family == "gaussian") sqrt(pglmm_gaussian_scale(object)) else 1)
  out <- as.matrix(setup$Z %*% (theta.k[setup$term.of.col] * v))
  if (isTRUE(sparse.info$has.obs)) {
    out <- out + matrix(rnorm(length(out), 0, object$ss[[length(object$ss)]]), ncol = nsim)
  }
  out
}

# nsim draws (as columns) from N(0, Q^-1), Q sparse
pglmm_draw_precision <- function(Q, nsim) {
  if (methods::is(Q, "diagonalMatrix")) return(matrix(rnorm(nrow(Q) * nsim), ncol = nsim) / sqrt(Matrix::diag(Q)))
  Q@factors <- list() # not the factorization of M cached by pglmm_sparse_setup()
  L <- Matrix::Cholesky(Q, perm = TRUE, LDL = FALSE, super = FALSE)
  z <- matrix(rnorm(nrow(Q) * nsim), ncol = nsim)
  as.matrix(Matrix::solve(L, Matrix::solve(L, z, system = "Lt"), system = "Pt"))
}

# the same for Q = Q2 x Q1 (factors: Q1, Q2): with draws R1 of N(0, Q1^-1) in
# the columns of an n1 x n2 matrix, those of its rows for Q2 are R1 S2', with
# S2 S2' = Q2^-1
pglmm_draw_kron <- function(factors, nsim) {
  n1 <- nrow(factors[[1]])
  n2 <- nrow(factors[[2]])
  draws <- pglmm_draw_precision(factors[[1]], n2 * nsim)
  if (methods::is(factors[[2]], "diagonalMatrix")) {
    return(matrix(draws * rep(rep(1 / sqrt(Matrix::diag(factors[[2]])), each = n1), nsim), ncol = nsim))
  }
  Q2 <- factors[[2]]
  Q2@factors <- list()
  L <- Matrix::Cholesky(Q2, perm = TRUE, LDL = FALSE, super = FALSE)
  vapply(seq_len(nsim), function(s) {
    W <- t(draws[, (s - 1) * n2 + seq_len(n2), drop = FALSE])
    as.vector(t(as.matrix(Matrix::solve(L, Matrix::solve(L, W, system = "Lt"), system = "Pt"))))
  }, numeric(n1 * n2))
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

# The same draws as rmvnorm_cov(C[level, level] * outer(block, block, "=="), nsim), without
# this matrix: the Cholesky factor of a block, once for the blocks with the same levels
rmvnorm_blocks <- function(C, level, block, nsim) {
  n <- length(level)
  z <- matrix(rnorm(n * nsim), nrow = n)
  rows <- split(seq_len(n), factor(block, levels = unique(block)))
  signature <- vapply(rows, function(i) paste(level[i], collapse = "\r"), "")
  out <- matrix(0, n, nsim)
  for (same in split(rows, match(signature, unique(signature)))) {
    levels.block <- level[same[[1]]]
    R <- tryCatch(chol(C[levels.block, levels.block, drop = FALSE]), error = function(e) NULL)
    if (is.null(R)) {
      # (a singular matrix, e.g. two species at distance zero: that of all the blocks)
      e <- eigen(C[level, level, drop = FALSE] * outer(block, block, "=="), symmetric = TRUE)
      return(e$vectors %*% (sqrt(pmax(e$values, 0)) * z))
    }
    i <- unlist(same, use.names = FALSE)
    out[i, ] <- crossprod(R, matrix(z[i, ], nrow = length(levels.block)))
  }
  out
}

# The covariance matrix of the levels of the phylogenetic grouping variable v
# from cov_ranef (as in pglmm(): a phylogeny or a covariance matrix with the
# names of the levels), or NULL
pglmm_predict_cov <- function(cov_ranef, v) {
  if (is.null(cov_ranef) || is.null(cov_ranef[[v]])) return(NULL)
  x <- cov_ranef[[v]]
  if (inherits(x, "phylo")) {
    if (is.null(x$edge.length)) phyr_abort("The phylogeny of ", v, " in cov_ranef has no branch lengths.")
    x <- ape::vcv(x)
  }
  x <- as.matrix(x)
  if (is.null(rownames(x)) || !identical(rownames(x), colnames(x))) {
    phyr_abort("The covariance matrix of ", v, " in cov_ranef needs the names of the levels as row ",
               "and column names.")
  }
  x
}

# The same for the new levels of predict(): from cov_ranef if it has the
# variable v, otherwise the phylogeny (or covariance matrix) of the fit, which
# has the species of the data only (enough for new combinations of a nested
# term such as sp__@site: a species at a site where it was not observed)
pglmm_predict_cov_new <- function(object, cov_ranef, v) {
  C <- pglmm_predict_cov(cov_ranef, v)
  if (is.null(C) && is.list(object$cov_ranef) && !inherits(object$cov_ranef[[v]], "pglmm_field_spec")) {
    C <- pglmm_predict_cov(object$cov_ranef, v)
  }
  C
}

# Error for new levels (new species) of a random term with repulsion: they
# cannot be predicted from cov_ranef
pglmm_stop_new_repulsion <- function(term) {
  phyr_abort("newdata has levels of the random term '", term, "' that were not in the data used to fit ",
             "the model; their random effects cannot be predicted from cov_ranef in a term with ",
             "repulsion. Use allow.new.levels = TRUE to set them to zero.")
}

# Best linear unbiased predictions of the random effects of new levels of a
# phylogenetic term from the estimates of its levels: for a new species s,
# u_s = C[s, S] C[S, S]^-1 u_S, with S the species of the estimated levels (for
# a nested term such as sp__@site, those with the same values of the other
# grouping variables, e.g. at the same site), and the variance of u_s given
# u_S, C[s, s] - C[s, S] C[S, S]^-1 C[S, s] (on the scale of C). lev: the group
# values of the estimated levels (columns groups); newgv: those of the rows to
# predict; phy: which of groups is phylogenetic (one); C: covariance matrix of the
# species. Returns a list with one element per row of newgv: NULL (no
# prediction: a species that is not in C) or list(idx = rows of lev, w =
# weights, condvar). With the estimates of the levels of lev (estimate): the
# predictions only, a vector (NA: no prediction), without keeping the weights
# (as many as species of the site for each row).
pglmm_blup_new <- function(lev, groups, phy, newgv, C, estimate = NULL) {
  out <- if (is.null(estimate)) vector("list", nrow(newgv)) else rep(NA_real_, nrow(newgv))
  for (set in pglmm_blup_sets(lev, groups, phy, newgv, C)) {
    if (!is.null(estimate)) {
      # (one column per site)
      a <- pglmm_solve_ginv(C[set$species, set$species, drop = FALSE],
                            matrix(estimate[unlist(set$idx)], nrow = length(set$species)))
      pred <- C[set$new.species, set$species, drop = FALSE] %*% a
      out[unlist(set$rows)] <- pred[cbind(unlist(set$at), rep(seq_along(set$rows), lengths(set$rows)))]
      next
    }
    given <- pglmm_blup_given(set, C, var.only = TRUE)
    cond.var <- given$var
    for (k in seq_along(set$rows)) {
      for (i in seq_along(set$rows[[k]])) {
        at <- set$at[[k]][i]
        out[[set$rows[[k]][i]]] <- list(idx = set$idx[[k]], w = given$w[, at], condvar = cond.var[at])
      }
    }
  }
  out
}

# The rows of newgv with predictions of pglmm_blup_new(), by sets of sites (the
# other grouping variables) with estimates for the same species, whose
# covariance matrix is then factorized once: a list with, for each set, the
# species with estimates (species, in the order of C), the new species (new.species), and for each
# site, its rows of newgv (rows), their positions in new.species (at), and the
# rows of lev of its species (idx)
pglmm_blup_sets <- function(lev, groups, phy, newgv, C) {
  phy.groups <- groups[phy]
  if (length(phy.groups) != 1 || is.null(C) || !nrow(newgv)) return(list())
  obs.var <- groups[!phy]
  sp.new <- as.character(newgv[[phy.groups]])
  sp.lev <- as.character(lev[[phy.groups]])
  site_key <- function(d) {
    if (!length(obs.var)) return(rep("", nrow(d)))
    do.call(paste, c(lapply(obs.var, function(g) as.character(d[[g]])), sep = "\r"))
  }
  ok.new <- !is.na(sp.new) & sp.new %in% rownames(C)
  for (g in obs.var) ok.new <- ok.new & !is.na(newgv[[g]])
  key.lev <- site_key(lev)
  key.new <- site_key(newgv)
  sites <- intersect(unique(key.new[ok.new]), key.lev)
  if (!length(sites)) return(list())
  rows <- split(which(ok.new), factor(key.new[ok.new], levels = sites))
  # (in the order of C: the same for all sites)
  position <- match(sp.lev, rownames(C))
  use <- which(key.lev %in% sites & !is.na(position))
  use <- use[order(position[use])]
  idx <- split(use, factor(key.lev[use], levels = sites))
  some <- lengths(idx) > 0
  rows <- unname(rows[some])
  idx <- unname(idx[some])
  if (!length(idx)) return(list())
  signature <- vapply(idx, function(i) paste(sp.lev[i], collapse = "\r"), "")
  lapply(unname(split(seq_along(idx), match(signature, unique(signature)))), function(k) {
    new.species <- unique(sp.new[unlist(rows[k])])
    list(species = sp.lev[idx[[k[1]]]], new.species = new.species, rows = rows[k], idx = idx[k],
         at = lapply(rows[k], function(i) match(sp.new[i], new.species)))
  })
}

# For a set of pglmm_blup_sets(): the weights of the species with estimates in the
# predictions of the new ones (w, one column per new species), and the
# covariance matrix of the new species given them (cov, on the scale of C), or with
# var.only, its diagonal only (var)
pglmm_blup_given <- function(set, C, var.only = FALSE) {
  C.new <- C[set$species, set$new.species, drop = FALSE]
  w <- unname(pglmm_solve_ginv(C[set$species, set$species, drop = FALSE], C.new))
  if (var.only) {
    own.var <- C[cbind(match(set$new.species, rownames(C)), match(set$new.species, colnames(C)))]
    return(list(w = w, var = pmax(own.var - unname(colSums(C.new * w)), 0)))
  }
  cond.cov <- unname(C[set$new.species, set$new.species, drop = FALSE] - crossprod(C.new, w))
  cond.cov <- (cond.cov + t(cond.cov)) / 2
  diag(cond.cov) <- pmax(diag(cond.cov), 0)
  list(w = w, cov = cond.cov)
}

pglmm_solve_ginv <- function(A, b) tryCatch(solve(A, b), error = function(e) MASS::ginv(A) %*% b)

# A matrix R with R R' = S, for a covariance matrix S that can be singular
pglmm_cov_root <- function(S) {
  if (nrow(S) == 1) return(sqrt(pmax(S, 0)))
  R <- tryCatch(t(chol(S)), error = function(e) NULL)
  if (!is.null(R)) return(R)
  e <- eigen(S, symmetric = TRUE)
  e$vectors %*% (sqrt(pmax(e$values, 0)) * diag(nrow(S)))
}

# The random terms of re.form for predict() and simulate(): NULL (all the
# terms), character(0) (none: NA or ~0) or the names of the terms of a formula
# such as ~ (1 | sp__) + (1 | site), which must be terms of the fit (names of
# ranef(), spaces ignored)
pglmm_re_form_terms <- function(object, re.form) {
  if (is.null(re.form)) return(NULL)
  if (identical(re.form, NA)) return(character(0))
  if (!inherits(re.form, "formula")) {
    phyr_abort("re.form should be NULL, NA or a formula (e.g. ~0, or ~ (1 | sp__)).")
  }
  bars <- reformulas::findbars(re.form)
  if (!length(bars)) {
    if (identical(gsub(" ", "", deparse(re.form)), "~0")) return(character(0))
    phyr_abort("re.form should be ~0, or a formula with random terms such as ~ (1 | sp__).")
  }
  nm <- vapply(bars, function(b) gsub(" ", "", paste(deparse(b), collapse = "")), "")
  # ((1 + x | sp): both terms)
  nm <- pglmm_cor_split_names(nm)
  avail <- names(object$ss)[names(object$ss) != "residual"]
  bad <- setdiff(nm, avail)
  if (length(bad)) {
    phyr_abort("re.form has random terms that are not in the model: ", paste(bad, collapse = ", "),
               ". The terms are ", paste(avail, collapse = ", "), ".")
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
  if (pglmm_is_bayes(object)) {
    phyr_abort("simulate() with newdata is available for models fitted with bayes = FALSE.")
  }
  newdata <- pglmm_add_group_cols_newdata(object, as.data.frame(newdata))
  n <- nrow(newdata)
  re.terms <- pglmm_re_form_terms(object, re.form)
  all.terms <- names(object$ss)[names(object$ss) != "residual"]
  # (the observation-level term added by pglmm(), not a term of a variable
  # called obs)
  obs.term <- if (pglmm_has_obs_term(object)) "1|obs"
  # the terms conditioned on (predict()), and those drawn anew
  cond <- if (is.null(re.terms)) setdiff(all.terms, obs.term) else re.terms
  eta <- predict(object, newdata = newdata, re.form = if (length(cond)) re.form else NA,
                 type = "link", allow.new.levels = allow.new.levels, cov_ranef = cov_ranef)[, 1]
  sim <- eta %*% matrix(1, 1, nsim)
  draw <- setdiff(all.terms, c(cond, obs.term))
  for (pair in pglmm_cor_pairs(object)) {
    if (sum(pair %in% draw) == 1) {
      phyr_abort("simulate() with re.form: the terms ", pair[1], " and ", pair[2], " are correlated; give both in ",
                 "re.form, (1 + ", sub("|", " | ", pair[2], fixed = TRUE), "), or none.")
    }
  }
  if (length(draw)) sim <- sim + pglmm_sim_ranef_newdata(object, newdata, nsim, draw, cov_ranef)
  s2 <- c(object$s2r, object$s2n)
  if (!is.null(obs.term) && object$family != "gaussian") {
    sim <- sim + matrix(rnorm(n * nsim, 0, sqrt(as.numeric(s2[["1|obs"]]))), n)
  }
  prior.w <- if (in.sample && !is.null(object$prior.weights)) object$prior.weights else 1
  if (object$family == "gaussian" && !in.sample && !is.null(object$prior.weights)) {
    # (the weights of the rows of newdata, as for the other families)
    prior.w <- pglmm_newdata_arg(object, "weights", newdata)
    if (is.null(prior.w)) {
      phyr_warn("simulate() with newdata: newdata does not have the prior weights of its rows; ",
                "weights of one are used.")
      prior.w <- 1
    }
  }
  if (object$family == "gaussian") {
    # (known sampling variances: those of the fit in sample; for new
    # observations, those of the variable of samp_var in newdata, with the
    # residual variance; without it, the residual variance only, with a
    # warning: models without a residual (add.obs.re = FALSE) had no noise)
    s2.resid <- if (is.null(object$s2resid)) 0 else as.numeric(object$s2resid)
    obs.var <- if (in.sample && !is.null(object$samp_var)) {
      pglmm_gaussian_obs_var(object)
    } else if (!is.null(object$samp_var)) {
      v <- pglmm_newdata_arg(object, "samp_var", newdata)
      if (is.null(v)) {
        phyr_warn("simulate() with newdata: newdata does not have the sampling variances (samp_var) ",
                  "of its rows; the simulations have the residual variance only.")
        s2.resid
      } else {
        v + s2.resid
      }
    } else {
      s2.resid / prior.w
    }
    return(sim + matrix(rnorm(n * nsim, 0, 1), n) * sqrt(obs.var))
  }
  spec <- pglmm_family_spec(object$family)
  if (is.null(spec)) phyr_abort("simulate() with newdata is not available for family ", object$family, ".")
  trials <- pglmm_trials_family(object$family)
  size <- 1
  if (in.sample) {
    if (!trials && !is.null(pglmm_laplace_wt(object))) phyr_warn("ignoring prior weights")
    if (trials) {
      size <- pglmm_binomial_size(object)
      mu <- spec$linkinv(sim)
      out <- matrix(apply(mu, 2, function(m) spec$simulate(m, pglmm_disp_value(object, spec), size)), nrow = n)
      # (proportions with the numbers of trials as weights: proportions)
      return(if (!is.null(object$prior.weights)) out / size else out)
    }
  } else if (trials) {
    # the numbers of trials of newdata: from the variable of the weights of
    # proportions (simulated as proportions, as the response; this was an
    # error), or from the response cbind(successes, failures), also when the data of the
    # fit had one trial each
    w <- if (!is.null(object$prior.weights)) pglmm_newdata_arg(object, "weights", newdata)
    if (!is.null(w)) {
      bad <- which(abs(w - round(w)) > 1e-8)
      if (length(bad)) {
        phyr_abort("weights of newdata, the numbers of trials, should be integers (rows ",
                   paste(utils::head(bad, 5), collapse = ", "), if (length(bad) > 5) ", ...", ").")
      }
      w <- round(w)
      mu <- spec$linkinv(sim)
      value <- pglmm_disp_value(object, spec, newdata)
      return(matrix(apply(mu, 2, function(m) spec$simulate(m, value, w)), nrow = n) / w)
    }
    mframe <- tryCatch(model.frame(object$formula, data = newdata, na.action = NULL),
                   error = function(e) NULL)
    y <- if (!is.null(mframe)) model.response(mframe)
    if (is.matrix(y) && ncol(y) == 2) {
      size <- rowSums(y)
      if (all(pglmm_binomial_size(object) == 1)) size[is.na(size)] <- 1
    } else if (any(pglmm_binomial_size(object) != 1)) {
      phyr_abort("simulate() with newdata needs the numbers of trials of this binomial model: give the ",
                 "response, cbind(successes, failures), or the variable of the weights, in newdata.")
    }
    # (otherwise binary data: one trial)
  }
  mu <- spec$linkinv(sim)
  # (with a ziformula, zi of the rows of newdata)
  value <- pglmm_disp_value(object, spec, if (!in.sample) newdata)
  out <- apply(mu, 2, function(m) spec$simulate(m, value, size))
  matrix(out, nrow = n)
}

# The values of an argument of the call of the fit evaluated as a column (or
# expression of columns) of newdata, e.g. the weights or samp_var: a numeric
# vector with one value per row (an error if some are not valid), or NULL without these
# columns (only the columns of newdata are
# used, not variables of the same names elsewhere)
pglmm_newdata_arg <- function(object, name, newdata) {
  e <- object$call[[name]]
  if (is.null(e)) return(NULL)
  v <- tryCatch(eval(e, as.data.frame(newdata), baseenv()), error = function(err) NULL)
  if (is.character(v) && length(v) == 1 && v %in% names(newdata)) v <- newdata[[v]]
  if (is.null(v) || length(v) != nrow(newdata)) return(NULL)
  # (values that are given but cannot be used are an error)
  if (!is.numeric(v)) phyr_abort(name, " of newdata should be numeric.")
  bad <- which(!is.finite(v) | v <= 0)
  if (length(bad)) {
    phyr_abort(name, " of newdata should be positive and finite (rows ", paste(utils::head(bad, 5), collapse = ", "), if (length(bad) > 5) ", ...", ").")
  }
  as.numeric(v)
}

# New values of the random effects of the terms (names) for the rows of
# newdata: for each term, the levels of newdata are drawn from N(0, s2 K), with
# K the product over the grouping variables of the covariance matrix of the
# phylogeny (scaled as in the fit, whose mean variance of the levels, or of the
# observations for nested terms, is the scale factor of the term) or of the
# identity, times the covariate of slopes.
# Returns a matrix with one row per row of newdata and nsim columns.
pglmm_sim_ranef_newdata <- function(object, newdata, nsim, terms, cov_ranef = NULL) {
  n <- nrow(newdata)
  out <- matrix(0, n, nsim)
  s2 <- c(object$s2r, object$s2n)
  r <- ranef(object)
  # (the draws of the levels, of variance one, for the slopes correlated with an
  # intercept)
  u.of <- list()
  for (t in terms[order(!terms %in% vapply(pglmm_cor_pairs(object), `[`, "", 1))]) {
    info <- pglmm_term_info(object, t)
    if (is.null(info) || is.null(info$group)) {
      phyr_abort("simulate() with newdata is not available for the random term '", t, "' (random ",
                 "terms specified with random.effects).")
    }
    groups <- info$group
    if (!all(groups %in% names(newdata)) || (info$lhs != "1" && !info$lhs %in% names(newdata))) {
      phyr_abort("newdata does not have the variables of the random term '", t, "'.")
    }
    ok <- stats::complete.cases(newdata[groups])
    if (!is.null(object$sparse$terms[[t]]$A.levels)) {
      # a spatial term: new values of the field at the sites of newdata
      out <- out + pglmm_field_sim_newdata(object, t, newdata, nsim, as.numeric(s2[[t]]))
      next
    }
    key <- do.call(paste, c(lapply(groups, function(g) as.character(newdata[[g]])), sep = "\r"))
    L <- unique(newdata[ok, groups, drop = FALSE])
    keyL <- do.call(paste, c(lapply(groups, function(g) as.character(L[[g]])), sep = "\r"))
    fit.lev <- r[[t]]
    if (length(groups) > 1 && is.null(object$call$random.effects) && all(groups %in% names(object$data))) {
      # nested terms: the scale factor is the mean over the observations of the
      # fit, not over the combinations of levels
      keep <- pglmm_kept_rows(object)
      if (!is.null(keep)) fit.lev <- as.data.frame(object$data)[keep, groups, drop = FALSE]
    }
    # (independent levels: without their covariance matrix, the identity)
    independent <- !any(info$phy)
    # nested terms with one phylogeny, (1 | sp__@site): the covariance matrix has a block
    # for each value of the other groups, and is not needed
    blocks <- length(groups) > 1 && sum(info$phy) == 1 && !any(info$repulsion %in% TRUE)
    K <- if (!independent && !blocks) matrix(1, nrow(L), nrow(L))
    dfit <- rep(1, nrow(fit.lev))
    for (j in seq_along(groups)) {
      g <- groups[j]
      levels.g <- as.character(L[[g]])
      if (isTRUE(info$phy[j]) && isTRUE(info$repulsion[j])) {
        # repulsion: the covariance matrix of the species is the inverse of
        # that of the phylogeny over the species of the fit (as in the fit);
        # species that were not in the fit have no covariance in the model
        fit.levels.g <- unique(as.character(fit.lev[[g]]))
        if (!all(levels.g %in% fit.levels.g)) {
          phyr_abort("simulate() with newdata is not available for species that were not in the data ",
                     "of the fit in the random term '", t, "' with repulsion.")
        }
        C <- pglmm_predict_cov(if (is.list(object$cov_ranef)) object$cov_ranef, g)
        if (is.null(C) || !all(fit.levels.g %in% rownames(C))) C <- pglmm_predict_cov(cov_ranef, g)
        if (is.null(C) || !all(fit.levels.g %in% rownames(C))) {
          phyr_abort("simulate() with newdata and new values of the random term '", t, "' needs the ",
                     "phylogeny of the species of the fit: give it in cov_ranef.")
        }
        C <- solve(C[fit.levels.g, fit.levels.g, drop = FALSE])
        K <- K * C[levels.g, levels.g, drop = FALSE]
        fit.levels <- as.character(fit.lev[[g]])
        dfit <- dfit * diag(C)[fit.levels]
      } else if (isTRUE(info$phy[j])) {
        C <- pglmm_predict_cov(cov_ranef, g)
        if (is.null(C) || !all(levels.g %in% rownames(C))) {
          cov.g <- pglmm_predict_cov(if (is.list(object$cov_ranef)) object$cov_ranef, g)
          if (!is.null(cov.g) && all(levels.g %in% rownames(cov.g))) C <- cov.g
        }
        if (is.null(C) || !all(levels.g %in% rownames(C))) {
          phyr_abort("simulate() with newdata and new values of the random term '", t, "' needs the ",
                     "phylogeny of the species of newdata: give it in cov_ranef.")
        }
        if (blocks) {
          C.phy <- C
          levels.phy <- levels.g
        } else {
          K <- K * C[levels.g, levels.g, drop = FALSE]
        }
        fit.levels <- as.character(fit.lev[[g]])
        dfit <- dfit * ifelse(fit.levels %in% rownames(C), diag(C)[fit.levels], NA)
      } else if (!independent && !blocks) {
        K <- K * outer(levels.g, levels.g, "==")
      }
    }
    scale.factor <- object$scale_factors[t]
    cov.scale <- if (is.null(scale.factor) || is.na(scale.factor) || !any(is.finite(dfit))) 1 else scale.factor / mean(dfit, na.rm = TRUE)
    u <- if (independent) {
      sqrt(cov.scale) * matrix(rnorm(nrow(L) * nsim), nrow = nrow(L))
    } else if (blocks) {
      others <- do.call(paste, c(lapply(groups[!info$phy], function(g) as.character(L[[g]])), sep = "\r"))
      rmvnorm_blocks(cov.scale * C.phy, levels.phy, others, nsim)
    } else {
      rmvnorm_cov(cov.scale * K, nsim)
    }
    cor.with <- pglmm_cor_partner(object, t)
    if (!is.null(cor.with)) u <- cor.with$cor * u.of[[cor.with$partner]] + sqrt(1 - cor.with$cor^2) * u
    u.of[[t]] <- u
    u <- sqrt(as.numeric(s2[[t]])) * u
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
    phyr_abort("na.action should be na.pass, na.omit, na.exclude or na.fail.")
  }
  a <- sub("^na[.]", "", as.character(na.action)[1])
  if (!a %in% c("pass", "omit", "exclude", "fail")) {
    phyr_abort("na.action should be na.pass, na.omit, na.exclude or na.fail.")
  }
  a
}
