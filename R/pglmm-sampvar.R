# Gaussian models with known sampling variances (samp_var of pglmm()) ----
#
# Phylogenetic meta-analysis (effect sizes y_i with known sampling variances
# v_i, as metafor::rma.mv(yi, V = vi, random = ..., R = ...)), or species
# means with their standard errors:
#   y = X b + Z u + e + m,  m ~ N(0, diag(v)) (v known),
#   e ~ N(0, s2_e I) (the residual, unless add.obs.re = FALSE),
# so that V = diag(v + s2_e) + Z Theta Q^-1 Theta Z'. The residual variance is
# no longer a scale of V that can be profiled out (as in
# pglmm_engine_sparse_gaussian()): the standard deviations Theta of the
# terms are absolute ones, and s2_e is a parameter of its own, with a lower
# bound of zero. This is the gaussian model of the variance step of PQL
# (pglmm_sparse_weval(), with the working weights w = 1 / v and s2_e the
# variance of 1|obs), with the fixed effects profiled out: for given
# variances, b is the generalized least squares estimate, and the gradient of
# the (restricted) likelihood is that of pglmm_sparse_glmm_LL_grad() at
# H = y - X b (the derivative of the likelihood over b is zero there).

# The sampling variances of pglmm() (samp_var): evaluated as the weights (a
# column of data, given by name, or a vector with one value per row of data),
# and kept in data as the column .pglmm_samp_var, so that the rows with
# missing values are dropped with the others
pglmm_add_samp_var <- function(data, expr, env, value) {
  if (is.null(expr)) return(data)
  if (is.null(data)) phyr_abort("samp_var needs data.")
  v <- pglmm_eval_row_arg(expr, data, env, value, "samp_var")$v
  if (is.null(v)) return(data)
  if (!is.numeric(v) || length(v) != nrow(data)) {
    phyr_abort("samp_var should be numeric, with one value per row of data.")
  }
  if (any(!is.na(v) & (!is.finite(v) | v <= 0))) {
    phyr_abort("samp_var (the known sampling variances) should be positive.")
  }
  data$.pglmm_samp_var <- as.numeric(v)
  data
}

# The sampling variances of the rows of data (after rows were dropped), or NULL
pglmm_samp_var <- function(data) {
  if (is.null(data) || ".pglmm_samp_var" %nin% names(data)) NULL else data$.pglmm_samp_var
}

# Pieces of the likelihood for the standard deviations sd.terms (of the terms, then
# of the residual if has.resid) and the weights w = 1 / v: those of
# pglmm_sparse_weval() for the columns XY = [X y], with the fixed effects B.scaled
# (generalized least squares) and G, MiR and ZW transformed to the columns
# [X H], H = y - X B.scaled: G[p + 1, p + 1] is then the residual sum of squares
# H' V^-1 H.
pglmm_sv_eval <- function(sd.terms, setup, w, XY, has.resid) {
  evaluation <- pglmm_sparse_weval(sd.terms, setup, w, XY, has.resid, full = TRUE)
  p <- ncol(XY) - 1L
  cols.X <- seq_len(p)
  B.scaled <- if (p) solve(evaluation$G[cols.X, cols.X, drop = FALSE], evaluation$G[cols.X, p + 1L]) else numeric(0)
  T.scale <- diag(p + 1L)
  T.scale[cols.X, p + 1L] <- -B.scaled
  evaluation$G <- crossprod(T.scale, evaluation$G %*% T.scale)
  evaluation$MiR <- evaluation$MiR %*% T.scale
  evaluation$ZW <- evaluation$ZW %*% T.scale
  evaluation$Bs <- B.scaled
  evaluation$XH <- XY %*% T.scale
  evaluation
}

# Maximum (restricted) likelihood fit of the gaussian model with sampling
# variances samp.var, from setup (pglmm_sparse_setup(weights = TRUE)), the response Y
# (minus the offset), X, the scale factors scale.factors of the terms and their pairs
# (pglmm_sparse_pairs()). s2.init: starting values of the variances of the
# terms (absolute ones) and of the residual (NULL: the default). X is centred
# and scaled (pglmm_x_cond()), y centred (with an intercept) and scaled by its
# standard deviation sd.y, and v by sd.y^2, so that the bounds and tolerances do
# not depend on the units of y. Returns the estimates on the scale of the
# data: B, B.cov, theta (standard deviations of the terms), s2e (residual
# variance, 0 without residual), the conditional modes u, logLik, and the
# convergence code and message (NULL if it converged), and the number of
# evaluations. cov = FALSE: without the uncertainty of the variances in B.cov (refits).
# Used by pglmm_engine_sparse_sv() and
# pglmm_refitter().
pglmm_sv_optim <- function(setup, X, Y, samp.var, scale.factors, pairs, REML, has.resid, s2.init = NULL,
                           reltol = 1e-10, maxit = 500, verbose = FALSE, cov = TRUE) {
  n <- nrow(X)
  p <- ncol(X)
  n.terms <- length(scale.factors)
  n.re <- n.terms + has.resid
  x.scaling <- pglmm_x_cond(X)
  X.scaled <- X %*% x.scaling$A
  Y.center <- if (!is.null(x.scaling$ones)) mean(Y) else 0
  sd.y <- stats::sd(Y)
  if (!is.finite(sd.y) || sd.y <= 0) sd.y <- 1
  Y.scaled <- (Y - Y.center) / sd.y
  w <- sd.y^2 / samp.var
  XY <- cbind(X.scaled, Y.scaled)
  scale.factors <- c(scale.factors, if (has.resid) 1)
  # starting values (variances times their scale factors): the residual
  # variance of lm() beyond the mean sampling variance, split equally among
  # the terms and the residual
  v0 <- if (is.null(s2.init)) {
    var.resid <- stats::var(stats::lm.fit(X.scaled, Y.scaled)$residuals)
    rep(max(var.resid - mean(1 / w), 0.1 * var.resid) / n.re, n.re)
  } else {
    pglmm_s2_init(s2.init, n.re) / sd.y^2 * scale.factors
  }
  cache <- new.env(parent = emptyenv())
  fn <- function(v) {
    sd.v <- sqrt(pmax(v, 0) / scale.factors)
    cache$ev <- NULL
    evaluation <- tryCatch(pglmm_sv_eval(sd.v, setup, w, XY, has.resid), error = function(e) NULL)
    cache$v <- v
    cache$ev <- evaluation
    LL <- pglmm_sparse_glmm_LL_value(evaluation, REML)
    if (verbose) show(c(LL, sd.v * sd.y))
    LL
  }
  gr <- function(v) {
    if (!identical(cache$v, v)) fn(v)
    evaluation <- cache$ev
    if (is.null(evaluation)) return(rep(NA_real_, n.re))
    grad <- pglmm_sparse_glmm_LL_grad(evaluation, setup, evaluation$XH, REML, has.resid)
    term.idx <- seq_len(n.terms)
    # d / dv = d / d theta / (2 theta scale.factors) for the terms; d / d s2 for the residual
    grad[term.idx] <- grad[term.idx] / (2 * evaluation$th * scale.factors[term.idx])
    grad[!is.finite(grad)] <- NA
    grad
  }
  # lower bounds: pglmm_var_lb for the terms, zero for the residual (its
  # derivative is defined at zero)
  lower <- c(rep(pglmm_var_lb, n.terms), if (has.resid) 0)
  run <- function(x, iter.max = maxit) {
    pglmm_grad_optim(fn, gr, pmax(x, lower), lower,
                     list(rel.tol = reltol, eval.max = maxit, iter.max = iter.max))
  }
  corner.fit <- pglmm_optim_corners(run, v0, pairs)
  vv <- c(pglmm_var_snap(corner.fit$par[seq_len(n.terms)]), corner.fit$par[-seq_len(n.terms)])
  sd.terms <- sqrt(vv / scale.factors)
  evaluation <- pglmm_sv_eval(sd.terms, setup, w, XY, has.resid)
  LL <- pglmm_sparse_glmm_LL_value(evaluation, REML)
  # (1e10: the value of pglmm_sparse_glmm_LL_value() where the likelihood
  # cannot be evaluated)
  if (LL >= 1e10) {
    phyr_abort("The likelihood of the gaussian model could not be evaluated at any value of the ",
               "variances: check the response, the fixed effects and samp_var.")
  }

  # back to the scale of the data
  cols.X <- seq_len(p)
  B <- as.vector(x.scaling$A %*% evaluation$Bs)
  if (!is.null(x.scaling$ones)) B <- B + x.scaling$ones * Y.center / sd.y
  # log-likelihood of the data: log|V| = log|V_s| + 2 n log(sd.y), and
  # log|X' V^-1 X| = log|X.scaled' V_s^-1 X.scaled| - 2 log|det A| - 2 p log(sd.y)
  log.lik <- if (REML) {
    -0.5 * (n - p) * log(2 * pi) - LL + x.scaling$logdetA - (n - p) * log(sd.y)
  } else {
    -0.5 * n * log(2 * pi) - LL - n * log(sd.y)
  }
  cov.s <- cov.given <- solve(evaluation$G[cols.X, cols.X, drop = FALSE])
  par.cov <- NULL
  if (cov) {
    par.cov <- pglmm_weighted_par_cov(sd.terms, setup, w, XY, has.resid, scale.factors, REML)
    if (is.null(par.cov)) {
      pglmm_warn_given()
    } else {
      cov.s <- pglmm_add_par_cov(cov.s, par.cov)
      # (in the units of the response: D does not depend on them)
      par.cov[c("psi", "h")] <- lapply(par.cov[c("psi", "h")], `*`, sd.y)
      par.cov$W <- par.cov$W * sd.y^2
    }
  }
  list(
    B = sd.y * B, B.cov = sd.y^2 * pglmm_x_unscale_cov(x.scaling$A, cov.s),
    B.cov.scaled = pglmm_scaled_bcov(x.scaling$A, sd.y^2 * cov.s),
    par.cov = pglmm_keep_par_cov(par.cov, sd.y^2 * cov.given, x.scaling$A),
    B.cov.given = sd.y^2 * pglmm_x_unscale_cov(x.scaling$A, cov.given),
    theta = sd.terms[seq_len(n.terms)] * sd.y, s2e = if (has.resid) sd.terms[n.re]^2 * sd.y^2 else 0,
    # conditional modes u = Theta M^-1 Theta Z' Wt H
    u = sd.y * evaluation$th[setup$term.of.col] * evaluation$MiR[, p + 1L],
    logLik = log.lik, convcode = corner.fit$convergence,
    conv.msg = if (corner.fit$convergence != 0) paste0("nlminb: ", corner.fit$message),
    n.eval = corner.fit$evaluations[["function"]]
  )
}

# Fit a gaussian pglmm with known sampling variances (samp_var) with the
# sparse code (see pglmm_sv_optim()). With add.obs.re = FALSE, the model has
# no residual variance (as metafor::rma.mv() without a term ~ 1 | obs).
pglmm_engine_sparse_sv <- function(model) {
  dat <- model$data
  reltol <- pglmm_default_reltol("sparse_sv", model)
  model.data <- pglmm_gaussian_data(model$formula, dat, model$re.parsed, model$phylo_only)
  formula.nobars <- model.data$formula.nobars
  dat <- model.data$data
  X <- model.data$X
  Y0 <- model.data$Y0
  offset.values <- model.data$offset
  Y <- model.data$Y
  samp.var <- pglmm_samp_var(dat)
  n <- nrow(X)
  p <- ncol(X)
  has.resid <- isTRUE(model$add.obs.re)

  model.terms <- pglmm_sparse_model_terms(model$formula, dat, model$cov_ranef, model$standardize_cov,
                                          model$repulsion, model$phylo_only,
                                 model$re.terms, model.data$re)
  term.list <- model.terms$terms
  n.terms <- length(term.list)
  nested <- model.terms$nested
  # (the values of Z' W Z change with the residual variance: weights = TRUE)
  setup <- pglmm_sparse_setup(X, NULL, term.list, weights = TRUE)
  scale.factors <- pglmm_sparse_sf(term.list)
  index.pairs <- pglmm_sparse_pairs(term.list)
  fit <- pglmm_sv_optim(setup, X, Y, samp.var, scale.factors, index.pairs, model$REML, has.resid, model$s2.init, reltol,
                        model$maxit, model$verbose)
  if (!is.null(fit$conv.msg)) {
    phyr_warn(check = "convergence", "The optimizer did not converge (", fit$conv.msg,
              "). Estimates may be unreliable. Consider increasing maxit.")
  }
  B <- matrix(fit$B, ncol = 1, dimnames = list(colnames(X), NULL))
  B.cov <- fit$B.cov
  dimnames(B.cov) <- NULL
  B.se <- matrix(sqrt(diag(B.cov)), ncol = 1)
  B.zscore <- B / B.se
  H <- Y - as.vector(X %*% B)
  theta <- fit$theta
  s2 <- theta^2
  names(theta) <- names(s2) <- names(term.list)
  k <- p + n.terms + has.resid
  log.lik <- fit$logLik

  random.effects <- pglmm_sparse_re_store(term.list, dat, model.terms, model$re.terms)
  results <- list(
    formula = formula.nobars, data = dat, family = "gaussian",
    random.effects = random.effects,
    B = B, B.se = B.se, B.cov = B.cov, B.cov.scaled = fit$B.cov.scaled, B.cov.given = fit$B.cov.given, B.zscore = B.zscore,
    B.pvalue = 2 * pnorm(abs(B.zscore), lower.tail = FALSE),
    # (standard deviations of the terms, absolute ones, and of the residual)
    ss = c(theta, if (has.resid) c(residual = sqrt(fit$s2e))),
    s2n = if (any(nested)) s2[nested] else numeric(0),
    s2r = if (any(!nested)) s2[!nested] else numeric(0),
    # (NULL without residual, add.obs.re = FALSE)
    s2resid = if (has.resid) c(residual = fit$s2e),
    scale_factors = pglmm_sparse_scale_factors(term.list, model.terms),
    logLik = log.lik, df = k, AIC = -2 * log.lik + 2 * k, BIC = -2 * log.lik + k * log(n),
    REML = model$REML, bayes = FALSE, s2.init = model$s2.init, B.init = NULL, Y = Y0, X = X, offset = offset.values,
    prior.weights = NULL,
    # the known sampling variances, and whether the model has a residual variance
    samp_var = samp.var, samp_var.resid = has.resid,
    H = matrix(H, ncol = 1), mu = NULL, nested = list(), Zt = NULL, St = NULL,
    convcode = fit$convcode, niter = fit$n.eval,
    sparse = list(
      pre = pglmm_sparse_keep(setup, term.list, X, weights = TRUE), u = fit$u, theta = theta, formula.order = model.terms$formula.order,
      # for refits to new responses (pglmm_refitter())
      sf = scale.factors, pairs = index.pairs,
      control = list(reltol = reltol, maxit = model$maxit, optimizer = "nlminb"),
      terms = pglmm_sparse_keep_terms(term.list)
    ),
    par.cov = fit$par.cov,
    cov_ranef_updated = model.terms$cov_ranef_updated
  )
  results <- new_communityPGLMM(results, "sparse_sv")
  results
}

# The pieces of pglmm_sparse_weval() of a fitted model with sampling
# variances: V = diag(v + s2_e) + Z Theta Q^-1 Theta Z' (weights 1 / v, the
# residual as the observation-level variance), for the columns XR
pglmm_sv_weval <- function(object, XR = object$X) {
  pglmm_sparse_weval(object$ss, pglmm_fit_setup(object), 1 / object$samp_var, XR,
                     isTRUE(object$samp_var.resid), full = TRUE)
}

# The scale c of the marginal covariance matrix V = c (D + Z Theta Q^-1 Theta
# Z') of gaussian models: the residual variance (Theta relative to the
# residual standard deviation, D = diag(1 / w) with prior weights w), or 1 for
# models with known sampling variances (Theta absolute, D = diag(v + s2_e))
pglmm_gaussian_scale <- function(object) {
  if (!is.null(object$samp_var)) 1 else as.numeric(object$s2resid)
}

# The variances of the residuals of the observations of a gaussian model
# (s2resid / w with prior weights w; v + s2_e with sampling variances v)
pglmm_gaussian_obs_var <- function(object) {
  if (!is.null(object$samp_var)) {
    return(object$samp_var + (if (is.null(object$s2resid)) 0 else as.numeric(object$s2resid)))
  }
  pw <- if (is.null(object$prior.weights)) 1 else object$prior.weights
  rep_len(as.numeric(object$s2resid) / pw, nrow(object$X))
}

#' Heterogeneity of models with known sampling variances
#'
#' Summaries of the heterogeneity of a gaussian model fitted by [pglmm()] or
#' [pglmm_compare()] with known sampling variances (`samp_var`), as in a
#' (phylogenetic) meta-analysis: how much of the variation of the effect sizes
#' beyond their sampling variances each random term (and the residual) explains,
#' and the test of residual heterogeneity. `summary()` shows them.
#'
#' With the sampling variances \eqn{v_i}, \eqn{W = diag(1 / v_i)} and the
#' model matrix \eqn{X} of the fixed effects (\eqn{n} rows, \eqn{p} columns),
#' \eqn{P = W - W X (X' W X)^{-1} X' W}:
#' * the typical sampling variance is \eqn{\tilde v = (n - p) / tr(P)} (Higgins and
#'   Thompson 2002, with the moderators of Nakagawa and Santos 2012; with an
#'   intercept only, \eqn{(n - 1) \sum w_i / ((\sum w_i)^2 - \sum w_i^2)});
#' * the variance of each term is that of an average observation: its variance
#'   times the mean diagonal of its covariance matrix (one with
#'   `standardize_cov = "diag"`, the default) and, for slopes (`x | sp`), the mean
#'   of the squares of the covariate;
#' * `I2` of a term is its variance over the total variance
#'   \eqn{\sum_k \sigma^2_k + \tilde v}, so that the `I2` of the terms add up to the total
#'   \eqn{I^2 = \sum_k \sigma^2_k / (\sum_k \sigma^2_k + \tilde v)}, the proportion of the
#'   variance of the effect sizes that is not sampling variance (Nakagawa and Santos 2012;
#'   the formula of the metafor FAQ for `rma.mv()`);
#' * `share` is the variance of the term over the variance of all the terms (without the
#'   sampling variances): for the phylogenetic term, the phylogenetic heritability
#'   \eqn{H^2} of Nakagawa and Santos (2012);
#' * `QE` is the test of residual heterogeneity, \eqn{Q_E = y' P y} (the response minus
#'   its offset), with \eqn{n - p} degrees of freedom under the null hypothesis that the
#'   effect sizes differ only by their sampling variances (as `metafor::rma.mv()`).
#'
#' @param x A gaussian model fitted by [pglmm()] or [pglmm_compare()] with `samp_var`.
#' @return A list of class `"pglmm_heterogeneity"`: `table`, a data frame with one row
#'   per random term, then the residual (unless `add.obs.re = FALSE`) and `"total"`, and
#'   the columns `Variance`, `I2` and `share` (proportions); `typical.samp_var`, `QE`,
#'   `QE.df` and `QE.pvalue`.
#' @references
#' Higgins JPT, Thompson SG (2002) Quantifying heterogeneity in a meta-analysis.
#' Statistics in Medicine 21: 1539-1558.
#'
#' Nakagawa S, Santos ESA (2012) Methodological issues and advances in biological
#' meta-analysis. Evolutionary Ecology 26: 1253-1274.
#' @export
#' @examples
#' set.seed(1)
#' phy <- ape::rcoal(40, tip.label = paste0("sp", 1:40))
#' d <- data.frame(sp = rep(phy$tip.label, each = 2))
#' d$vi <- runif(nrow(d), 0.05, 0.3) # known sampling variances of the effect sizes
#' u <- t(chol(ape::vcv(phy, corr = TRUE))) %*% rnorm(40)
#' d$yi <- 0.2 + 0.5 * u[match(d$sp, phy$tip.label)] + rnorm(nrow(d), 0, sqrt(0.05 + d$vi))
#' m <- pglmm(yi ~ 1 + (1 | sp__), data = d, cov_ranef = list(sp = phy), samp_var = vi)
#' pglmm_heterogeneity(m)
pglmm_heterogeneity <- function(x) {
  if (!inherits(x, "communityPGLMM") || is.null(x$samp_var)) {
    phyr_abort("pglmm_heterogeneity() needs a model fitted with known sampling variances (samp_var).")
  }
  v <- x$samp_var
  X <- x$X
  n <- nrow(X)
  p <- ncol(X)
  y <- x$Y - (if (is.null(x$offset)) 0 else x$offset)
  w <- 1 / v
  # P = W - W X (X' W X)^-1 X' W
  # (from the weighted residuals, and with centred y and X: y' P y as a difference of sums of squares could be
  # negative for a response far from zero)
  x.scaling <- pglmm_x_cond(X)
  if (!is.null(x.scaling$ones)) y <- y - mean(y)
  if (p) {
    qr.X <- qr(sqrt(w) * (X %*% x.scaling$A), tol = 0)
    trP <- sum(w * (1 - rowSums(qr.Q(qr.X)^2)))
    QE <- sum(qr.resid(qr.X, sqrt(w) * y)^2)
  } else {
    trP <- sum(w)
    QE <- sum(w * y^2)
  }
  var.typical <- (n - p) / trP
  # variance of each term for an average observation: its variance, times the
  # mean diagonal of its covariance matrix and the mean square of the
  # covariate of slopes (sf has both, see pglmm_sparse_sf())
  sparse.info <- x$sparse
  s2 <- sparse.info$theta^2 * sparse.info$sf
  s2 <- s2[sparse.info$formula.order]
  names(s2) <- names(sparse.info$theta)[sparse.info$formula.order]
  if (isTRUE(x$samp_var.resid)) s2 <- c(s2, residual = as.numeric(x$s2resid))
  total.var <- sum(s2)
  tab <- data.frame(Variance = c(s2, total = total.var), I2 = c(s2, total.var) / (total.var + var.typical),
                    share = if (total.var > 0) c(s2, total.var) / total.var else NA_real_)
  structure(list(table = tab, typical.samp_var = var.typical, QE = QE, QE.df = n - p,
                 QE.pvalue = stats::pchisq(QE, n - p, lower.tail = FALSE)),
            class = "pglmm_heterogeneity")
}

#' @rdname pglmm_heterogeneity
#' @param digits Minimal number of significant digits for printing.
#' @param ... Not used.
#' @export
print.pglmm_heterogeneity <- function(x, digits = max(3, getOption("digits") - 3), ...) {
  pglmm_print_heterogeneity(x, digits)
  invisible(x)
}

# the heterogeneity block of summary() of models with sampling variances
pglmm_print_heterogeneity <- function(h, digits) {
  cat("\nHeterogeneity (known sampling variances; typical sampling variance ",
      format(h$typical.samp_var, digits = digits), "):\n", sep = "")
  tab <- h$table
  tab$I2 <- paste0(formatC(100 * tab$I2, format = "f", digits = 1), "%")
  tab$share <- if (all(is.na(h$table$share))) NA else paste0(formatC(100 * h$table$share, format = "f", digits = 1), "%")
  print(tab, digits = digits)
  cat("Test of residual heterogeneity: QE(df = ", h$QE.df, ") = ", format(h$QE, digits = digits),
      ", p-value ", format.pval(h$QE.pvalue, digits = digits), "\n", sep = "")
}
