# Gaussian models with known sampling variances (samp_var of pglmm()) ----
#
# Phylogenetic meta-analysis (effect sizes y_i with known sampling variances
# v_i, as metafor::rma.mv(yi, V = vi, random = ..., R = ...)), or species
# means with their standard errors:
#   y = X b + Z u + e + m,  m ~ N(0, diag(v)) (v known),
#   e ~ N(0, s2_e I) (the residual, unless add.obs.re = FALSE),
# so that V = diag(v + s2_e) + Z Theta Q^-1 Theta Z'. The residual variance is
# no longer a scale of V that can be profiled out (as in
# communityPGLMM.gaussian.sparse()): the standard deviations Theta of the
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
  if (is.null(data)) stop("samp_var needs data.", call. = FALSE)
  v <- tryCatch(eval(expr, data, env), error = function(e) value())
  if (is.null(v)) return(data)
  if (is.character(v) && length(v) == 1 && nrow(data) != 1) {
    if (v %nin% names(data)) stop("column \"", v, "\" (samp_var) not found in data.", call. = FALSE)
    v <- data[[v]]
  }
  if (!is.numeric(v) || length(v) != nrow(data)) {
    stop("samp_var should be numeric, with one value per row of data.", call. = FALSE)
  }
  if (any(!is.na(v) & (!is.finite(v) | v <= 0))) {
    stop("samp_var (the known sampling variances) should be positive.", call. = FALSE)
  }
  data$.pglmm_samp_var <- as.numeric(v)
  data
}

# The sampling variances of the rows of data (after rows were dropped), or NULL
pglmm_samp_var <- function(data) {
  if (is.null(data) || ".pglmm_samp_var" %nin% names(data)) NULL else data$.pglmm_samp_var
}

# Pieces of the likelihood for the standard deviations ss (of the terms, then
# of the residual if has.resid) and the weights w = 1 / v: those of
# pglmm_sparse_weval() for the columns XY = [X y], with the fixed effects Bs
# (generalized least squares) and G, MiR and ZW transformed to the columns
# [X H], H = y - X Bs: G[p + 1, p + 1] is then the residual sum of squares
# H' V^-1 H.
pglmm_sv_eval <- function(ss, pre, w, XY, has.resid) {
  ev <- pglmm_sparse_weval(ss, pre, w, XY, has.resid, full = TRUE)
  p <- ncol(XY) - 1L
  ip <- seq_len(p)
  Bs <- if (p) solve(ev$G[ip, ip, drop = FALSE], ev$G[ip, p + 1L]) else numeric(0)
  Tm <- diag(p + 1L)
  Tm[ip, p + 1L] <- -Bs
  ev$G <- crossprod(Tm, ev$G %*% Tm)
  ev$MiR <- ev$MiR %*% Tm
  ev$ZW <- ev$ZW %*% Tm
  ev$Bs <- Bs
  ev$XH <- XY %*% Tm
  ev
}

# Maximum (restricted) likelihood fit of the gaussian model with sampling
# variances sv, from pre (pglmm_sparse_setup(weights = TRUE)), the response Y
# (minus the offset), X, the scale factors sf of the terms and their pairs
# (pglmm_sparse_pairs()). s2.init: starting values of the variances of the
# terms (absolute ones) and of the residual (NULL: the default). X is centred
# and scaled (pglmm_x_cond()), y centred (with an intercept) and scaled by its
# standard deviation sy, and v by sy^2, so that the bounds and tolerances do
# not depend on the units of y. Returns the estimates on the scale of the
# data: B, B.cov, theta (standard deviations of the terms), s2e (residual
# variance, 0 without residual), the conditional modes u, logLik, and the
# convergence code and message (NULL if it converged), and the number of
# evaluations. Used by communityPGLMM.gaussian.sparse.sv() and
# pglmm_refitter().
pglmm_sv_optim <- function(pre, X, Y, sv, sf, pairs, REML, has.resid, s2.init = NULL,
                           reltol = 1e-10, maxit = 500, verbose = FALSE) {
  n <- nrow(X)
  p <- ncol(X)
  nt <- length(sf)
  q <- nt + has.resid
  cx <- pglmm_x_cond(X)
  Xs <- X %*% cx$A
  yc <- if (!is.na(cx$int)) mean(Y) else 0
  sy <- stats::sd(Y)
  if (!is.finite(sy) || sy <= 0) sy <- 1
  Ys <- (Y - yc) / sy
  w <- sy^2 / sv
  XY <- cbind(Xs, Ys)
  sf <- c(sf, if (has.resid) 1)
  # starting values (variances times their scale factors): the residual
  # variance of lm() beyond the mean sampling variance, split equally among
  # the terms and the residual
  v0 <- if (is.null(s2.init)) {
    r2 <- stats::var(stats::lm.fit(Xs, Ys)$residuals)
    rep(max(r2 - mean(1 / w), 0.1 * r2) / q, q)
  } else {
    pglmm_s2_init(s2.init, q) / sy^2 * sf
  }
  cache <- new.env(parent = emptyenv())
  fn <- function(v) {
    s <- sqrt(pmax(v, 0) / sf)
    cache$ev <- NULL
    ev <- tryCatch(pglmm_sv_eval(s, pre, w, XY, has.resid), error = function(e) NULL)
    cache$v <- v
    cache$ev <- ev
    LL <- pglmm_sparse_glmm_LL_value(ev, REML)
    if (verbose) show(c(LL, s * sy))
    LL
  }
  gr <- function(v) {
    if (!identical(cache$v, v)) fn(v)
    ev <- cache$ev
    if (is.null(ev)) return(rep(NA_real_, q))
    g <- pglmm_sparse_glmm_LL_grad(ev, pre, ev$XH, REML, has.resid)
    it <- seq_len(nt)
    # d / dv = d / d theta / (2 theta sf) for the terms; d / d s2 for the residual
    g[it] <- g[it] / (2 * ev$th * sf[it])
    g[!is.finite(g)] <- NA
    g
  }
  # lower bounds: pglmm_var_lb for the terms, zero for the residual (its
  # derivative is defined at zero)
  lower <- c(rep(pglmm_var_lb, nt), if (has.resid) 0)
  run <- function(x, iter.max = maxit) {
    pglmm_grad_optim(fn, gr, pmax(x, lower), lower,
                     list(rel.tol = reltol, eval.max = maxit, iter.max = iter.max))
  }
  S0 <- pglmm_optim_corners(run, v0, pairs)
  vv <- c(pglmm_var_snap(S0$par[seq_len(nt)]), S0$par[-seq_len(nt)])
  ss <- sqrt(vv / sf)
  ev <- pglmm_sv_eval(ss, pre, w, XY, has.resid)
  LL <- pglmm_sparse_glmm_LL_value(ev, REML)

  # back to the scale of the data
  ip <- seq_len(p)
  B <- as.vector(cx$A %*% ev$Bs)
  if (!is.na(cx$int)) B[cx$int] <- B[cx$int] + yc / sy
  # log-likelihood of the data: log|V| = log|V_s| + 2 n log(sy), and
  # log|X' V^-1 X| = log|Xs' V_s^-1 Xs| - 2 log|det A| - 2 p log(sy)
  logLik <- if (REML) {
    -0.5 * (n - p) * log(2 * pi) - LL + cx$logdetA - (n - p) * log(sy)
  } else {
    -0.5 * n * log(2 * pi) - LL - n * log(sy)
  }
  list(
    B = sy * B, B.cov = sy^2 * cx$A %*% solve(ev$G[ip, ip, drop = FALSE]) %*% t(cx$A),
    theta = ss[seq_len(nt)] * sy, s2e = if (has.resid) ss[q]^2 * sy^2 else 0,
    # conditional modes u = Theta M^-1 Theta Z' Wt H
    u = sy * ev$th[pre$term.of.col] * ev$MiR[, p + 1L],
    logLik = logLik, convcode = S0$convergence,
    conv.msg = if (S0$convergence != 0) paste0("nlminb: ", S0$message),
    n.eval = S0$evaluations[["function"]]
  )
}

# Fit a gaussian pglmm with known sampling variances (samp_var) with the
# sparse code (see pglmm_sv_optim()). With add.obs.re = FALSE, the model has
# no residual variance (as metafor::rma.mv() without a term ~ 1 | obs).
communityPGLMM.gaussian.sparse.sv <- function(formula, data, cov_ranef = NULL, REML = TRUE,
                                              s2.init = NULL, reltol = 10^-10, maxit = 500,
                                              verbose = FALSE, standardize_cov = "diag",
                                              repulsion = FALSE, add.obs.re = TRUE,
                                              phylo_only = FALSE, re.terms = NULL,
                                              re.parsed = NULL) {
  formula.nobars <- reformulas::nobars(formula)
  re <- if (is.null(re.parsed)) pglmm_parse_re(formula, data, phylo_only = phylo_only) else re.parsed
  data <- data[pglmm_complete_rows(formula, data, re$vars), , drop = FALSE]
  mf <- model.frame(formula.nobars, data = data, na.action = NULL)
  X <- model.matrix(attr(mf, "terms"), data = mf)
  Y0 <- as.numeric(model.response(mf))
  offset <- model.offset(mf)
  if (!is.null(offset)) offset <- as.numeric(offset)
  Y <- if (is.null(offset)) Y0 else Y0 - offset
  sv <- pglmm_samp_var(data)
  n <- nrow(X)
  p <- ncol(X)
  has.resid <- isTRUE(add.obs.re)

  tm <- if (is.null(re.terms)) {
    pglmm_sparse_terms(formula, data, cov_ranef, standardize_cov, repulsion, phylo_only,
                       re.parsed = re)
  } else {
    re.terms
  }
  terms <- tm$terms
  nt <- length(terms)
  nested <- vapply(terms, function(z) z$nested, TRUE)
  # (the values of Z' W Z change with the residual variance: weights = TRUE)
  pre <- pglmm_sparse_setup(X, NULL, terms, weights = TRUE)
  sf <- pglmm_sparse_sf(terms)
  pairs <- pglmm_sparse_pairs(terms)
  fit <- pglmm_sv_optim(pre, X, Y, sv, sf, pairs, REML, has.resid, s2.init, reltol, maxit, verbose)
  if (!is.null(fit$conv.msg)) {
    warning("The optimizer did not converge (", fit$conv.msg,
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
  names(theta) <- names(s2) <- names(terms)
  k <- p + nt + has.resid
  logLik <- fit$logLik

  random.effects <- if (is.null(re.terms)) pglmm_sparse_random_effects(terms, data)[tm$formula.order]
  results <- list(
    formula = formula.nobars, data = data, family = "gaussian",
    random.effects = random.effects,
    B = B, B.se = B.se, B.cov = B.cov, B.zscore = B.zscore,
    B.pvalue = 2 * pnorm(abs(B.zscore), lower.tail = FALSE),
    # (standard deviations of the terms, absolute ones, and of the residual)
    ss = c(theta, if (has.resid) c(residual = sqrt(fit$s2e))),
    s2n = if (any(nested)) s2[nested] else numeric(0),
    s2r = if (any(!nested)) s2[!nested] else numeric(0),
    # (NULL without residual, add.obs.re = FALSE)
    s2resid = if (has.resid) c(residual = fit$s2e),
    scale_factors = vapply(terms, function(z) z$mean.diag, 1)[tm$formula.order],
    logLik = logLik, df = k, AIC = -2 * logLik + 2 * k, BIC = -2 * logLik + k * log(n),
    REML = REML, bayes = FALSE, s2.init = s2.init, B.init = NULL, Y = Y0, X = X, offset = offset,
    prior.weights = NULL,
    # the known sampling variances, and whether the model has a residual variance
    samp_var = sv, samp_var.resid = has.resid,
    H = matrix(H, ncol = 1), mu = NULL, nested = list(), Zt = NULL, St = NULL,
    convcode = fit$convcode, niter = fit$n.eval,
    sparse = list(
      pre = pglmm_sparse_keep(pre), u = fit$u, theta = theta, formula.order = tm$formula.order,
      # for refits to new responses (pglmm_refitter())
      sf = sf, pairs = pairs,
      control = list(reltol = reltol, maxit = maxit, optimizer = "nlminb"),
      terms = lapply(terms, function(z) {
        z[intersect(c("name", "group", "phy", "nested", "labels", "n.levels", "level.order", "pick"),
                    names(z))]
      })
    ),
    cov_ranef_updated = tm$cov_ranef_updated
  )
  class(results) <- c("communityPGLMM", "pglmm")
  results
}

# The pieces of pglmm_sparse_weval() of a fitted model with sampling
# variances: V = diag(v + s2_e) + Z Theta Q^-1 Theta Z' (weights 1 / v, the
# residual as the observation-level variance), for the columns XR
pglmm_sv_weval <- function(object, XR = object$X) {
  pglmm_sparse_weval(object$ss, object$sparse$pre, 1 / object$samp_var, XR,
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
