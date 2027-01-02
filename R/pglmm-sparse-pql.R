# Binomial and poisson models (PQL) ----
#
# Each step of the penalized quasi-likelihood fit is a gaussian model for the
# working response z with V = W^-1 + s2_obs I + Z G Z' (W: the working
# weights, s2_obs: the variance of the observation-level term 1|obs, if any;
# no residual variance to profile out). The diagonal part is folded into the
# weights w.tilde = 1 / (1 / w + s2_obs), and with u ~ N(0, Theta Q^-1 Theta)
# (Theta: standard deviations of the terms, not relative ones),
#   M = Q + Theta Z' Wt Z Theta,
#   V^-1 = Wt - Wt Z Theta M^-1 Theta Z' Wt,
#   log|V| = log|M| - log|Q| - sum(log(w.tilde)).
# The pattern of M is that of the gaussian model: only its values change with
# the weights (see pglmm_sparse_setup(weights = TRUE)).

# weighted pieces for the standard deviations sd.terms (terms, then 1|obs if
# has.obs) and the working weights w: the factorization L of M, and
# G = [X R]' V^-1 [X R] for the columns XR (n by k). With full = TRUE,
# also Minv.R = M^-1 Theta Z' diag(w.tilde) XR and w.tilde.
pglmm_sparse_weval <- function(sd.terms, setup, w, XR, has.obs, full = FALSE) {
  n.terms <- length(sd.terms) - has.obs
  theta <- abs(sd.terms[seq_len(n.terms)])
  w.tilde <- if (has.obs) w / (1 + sd.terms[n.terms + 1]^2 * w) else w
  M <- setup$M
  ZtWZ.values <- as.vector(setup$wmap %*% w.tilde) # values of Z' Wt Z on the pattern of M
  M@x <- pglmm_sparse_mvals(setup, theta, ZtWZ.values)
  L <- pglmm_sparse_factor(setup, M)
  w.tilde.XR <- w.tilde * XR
  Zt.W.XR <- as.matrix(Matrix::crossprod(setup$Z, w.tilde.XR))
  R <- theta[setup$term.of.col] * Zt.W.XR
  Minv.R <- pglmm_sparse_solve(L, setup, R)
  G <- crossprod(XR, w.tilde.XR) - crossprod(R, Minv.R)
  logdetM <- if (isTRUE(setup$ldl)) {
    sum(log(abs(Matrix::diag(L))))
  } else {
    pglmm_factor_logdet(L)
  }
  # (the weights of the Laplace approximation, used for the conditional
  # variances, can be negative where the log density is not concave: V is then
  # not a covariance matrix, and log|V| is not used)
  out <- list(L = L, G = G, logdetV = if (all(w.tilde > 0)) logdetM - setup$logdetQ - sum(log(w.tilde)) else NaN)
  if (full) {
    out$MiR <- Minv.R
    out$wt <- w.tilde
    out$th <- theta
    out$aw <- ZtWZ.values
    out$ZW <- Zt.W.XR
  }
  out
}

# The same function to minimize as pglmm_LL_cpp() (the variance step of PQL):
# 0.5 * (log|V| + H' V^-1 H + log|X' V^-1 X| (REML)), from the pieces evaluation of
# pglmm_sparse_weval() (NULL if the evaluation failed)
pglmm_sparse_glmm_LL_value <- function(evaluation, REML) {
  if (is.null(evaluation)) return(1e10)
  p <- ncol(evaluation$G) - 1L
  cols.X <- seq_len(p)
  LL <- 0.5 * (evaluation$logdetV + evaluation$G[p + 1L, p + 1L])
  if (REML) LL <- LL + 0.5 * as.numeric(determinant(evaluation$G[cols.X, cols.X, drop = FALSE])$modulus)
  if (!is.finite(LL)) LL <- 1e10
  LL
}

pglmm_sparse_glmm_LL <- function(sd.terms, setup, w, XH, REML, has.obs, verbose = FALSE) {
  evaluation <- tryCatch(pglmm_sparse_weval(sd.terms, setup, w, XH, has.obs), error = function(e) NULL)
  LL <- pglmm_sparse_glmm_LL_value(evaluation, REML)
  if (verbose) show(c(LL, sd.terms))
  LL
}

# Gradient of pglmm_sparse_glmm_LL() over the standard deviations of the terms
# and the variance s2 of 1|obs (if any), from evaluation = pglmm_sparse_weval(full =
# TRUE), as pglmm_sparse_LL_grad() with A = Z' Wt Z and R = Theta Z' Wt [X H]
# (H is not profiled out here). For s2, with d wt / d s2 = -wt^2:
#   d log|V| / d s2 = tr(M^-1 Theta Z' diag(-w.tilde^2) Z Theta) + sum(wt),
#   dG = -[X H]' diag(w.tilde^2) [X H] - d.R' U - U' d.R + U' dM U,
#   d.R = Theta Z' diag(-w.tilde^2) [X H].
pglmm_sparse_glmm_LL_grad <- function(evaluation, setup, XH, REML, has.obs) {
  theta <- evaluation$th
  n.terms <- length(theta)
  p <- ncol(XH) - 1L
  cols.X <- seq_len(p)
  col.Y <- p + 1L
  A.entries <- setup$ia
  entry.terms <- pglmm_sparse_ia_terms(setup)
  term.i <- entry.terms$ti
  term.j <- entry.terms$tj
  z <- setup$amult * pglmm_sparse_inv_ia(evaluation$L, setup)
  dlogdetM <- sparse_trace_terms_cpp(z, evaluation$aw[A.entries], entry.terms$ti, entry.terms$tj, as.numeric(theta))
  U <- evaluation$MiR
  theta.U <- theta[setup$term.of.col] * U
  A.sym <- setup$Asym
  A.sym@x <- evaluation$aw[A.entries]
  A.theta.U <- as.matrix(A.sym %*% theta.U)
  XiVX.inv <- if (REML) solve(evaluation$G[cols.X, cols.X, drop = FALSE])
  dfun <- function(dG, dlogdet) {
    0.5 * (dlogdet + dG[col.Y, col.Y] + (if (REML) sum(XiVX.inv * dG[cols.X, cols.X, drop = FALSE]) else 0))
  }
  grad <- vapply(seq_len(n.terms), function(k) {
    cols.k <- setup$cols[[k]]
    S <- crossprod(U[cols.k, , drop = FALSE], A.theta.U[cols.k, , drop = FALSE])
    E <- crossprod(evaluation$ZW[cols.k, , drop = FALSE], U[cols.k, , drop = FALSE])
    dfun(S + t(S) - E - t(E), dlogdetM[k])
  }, 1)
  if (has.obs) {
    w.tilde2 <- evaluation$wt^2
    dA.values <- -as.vector(setup$wmap.ia %*% w.tilde2) # values of Z' diag(-w.tilde^2) Z
    dA.sym <- setup$Asym
    dA.sym@x <- dA.values
    d.R <- theta[setup$term.of.col] * as.matrix(Matrix::crossprod(setup$Z, -w.tilde2 * XH))
    E <- crossprod(d.R, U)
    dG <- -crossprod(XH, w.tilde2 * XH) - E - t(E) + crossprod(theta.U, as.matrix(dA.sym %*% theta.U))
    grad <- c(grad, dfun(dG, sum(z * theta[term.i] * theta[term.j] * dA.values) + sum(evaluation$wt)))
  }
  grad
}

# Data of a binomial or poisson model for the sparse and Laplace code: the
# observation-level term (as in prep_dat_pglmm()): for poisson models and
# binomial models with more than one trial, unless a nested term without
# phylogeny already has one level per observation; rows with missing values
# in the response, predictors, or random terms are dropped.
pglmm_glmm_data <- function(formula, data, family, add.obs.re = TRUE, re.list = FALSE,
                            re.parsed = NULL) {
  formula.nobars <- pglmm_nobars(formula)
  parsed.re <- if (is.null(re.parsed)) pglmm_parse_re(formula, data) else re.parsed
  # observation-level term (as prep_dat_pglmm()); not with random.effects
  # lists (re.list = TRUE), which give all the random terms
  has.obs <- !re.list && pglmm_re_obs(parsed.re$terms, data, formula.nobars, family, add.obs.re)
  # rows with missing values in the response, predictors, or random terms are dropped
  data <- data[pglmm_complete_rows(formula, data, parsed.re$vars), , drop = FALSE]
  mframe <- model.frame(formula.nobars, data = data, na.action = NULL)
  X <- model.matrix(attr(mframe, "terms"), data = mframe)
  Y <- model.response(mframe)
  categories <- if (identical(as.character(family), "ordinal")) as.character(pglmm_categories(Y))
  Y <- pglmm_response_numeric(Y, family)
  if (is.matrix(Y) && ncol(Y) == 2) { # success, failure
    size <- rowSums(Y)
    Y <- Y[, 1]
  } else {
    size <- rep(1, length(Y))
  }
  Y <- as.numeric(Y)
  # prior weights (weights of pglmm()): for binomial models, the numbers of
  # trials of a proportion as response, as in glm(), so that they go in size;
  # for the other families, they multiply the log density (wt)
  prior.weights <- pglmm_prior_weights(data)
  wt <- NULL
  if (!is.null(prior.weights)) {
    if (pglmm_trials_family(family)) {
      if (any(size != 1)) {
        phyr_abort("give binomial data either as cbind(successes, failures) or as proportions with ",
                   "weights (the numbers of trials), not both.")
      }
      if (any(Y < 0 | Y > 1)) {
        phyr_abort("with weights, the response of binomial models should be proportions ",
                   "(successes / trials, the weights).")
      }
      Y <- Y * prior.weights
      size <- prior.weights
      # (non-integer numbers of successes: an error of the check of the family)
    } else {
      wt <- prior.weights
    }
  }
  # the response is valid for the family (also checked by the Laplace code)
  spec <- pglmm_family_spec(family)
  if (!is.null(spec)) spec$check(Y, size)
  if (pglmm_trials_family(family)) {
    size <- pglmm_round_trials(size)
    Y <- round(Y) # (integers up to rounding errors, see check())
  }
  # offset() terms of the formula (NULL if none), used with method = "Laplace"
  offset.values <- model.offset(mframe)
  if (!is.null(offset.values)) offset.values <- as.numeric(offset.values)
  list(formula.nobars = formula.nobars, data = data, X = X, Y = Y, size = size,
       has.obs = has.obs, offset = offset.values, wt = wt, prior.weights = prior.weights,
       categories = categories)
}

# Fit a binomial or poisson pglmm (PQL) with the sparse precision matrix of the
# phylogeny. The PQL loop is the same as in pglmm_engine_dense_pql() (and
# pglmm_internal_cpp()): the same updates, convergence rules and tolerances.
pglmm_engine_sparse_pql <- function(model) {
  dat <- model$data
  s2.init <- model$s2.init
  B.init <- model$B.init
  reltol <- pglmm_default_reltol("sparse", model)
  optimizer <- pglmm_sparse_optimizer(model)
  model.data <- pglmm_glmm_data(model$formula, dat, model$family, model$add.obs.re, re.list = !is.null(model$re.terms),
                        re.parsed = model$re.parsed)
  formula.nobars <- model.data$formula.nobars
  dat <- model.data$data
  X.orig <- model.data$X
  Y <- model.data$Y
  size <- model.data$size
  has.obs <- model.data$has.obs
  n <- nrow(X.orig)
  p <- ncol(X.orig)
  # the fixed effects are estimated for X centred and scaled (pglmm_x_cond()),
  # and transformed back at the end: the log-likelihood (with that at zero
  # variances computed with the same X) needs no correction
  x.scaling <- pglmm_x_cond(X.orig)
  X <- X.orig %*% x.scaling$A
  dimnames(X) <- dimnames(X.orig)

  model.terms <- pglmm_sparse_model_terms(model$formula, dat, model$cov_ranef, model$standardize_cov,
                                          model$repulsion, model$phylo_only,
                                 model$re.terms, model$re.parsed)
  term.list <- model.terms$terms
  n.terms <- length(term.list)
  nested <- model.terms$nested
  setup <- pglmm_sparse_setup(X, NULL, term.list, weights = TRUE)
  n.re <- n.terms + has.obs

  if (!is.null(B.init) && length(B.init) != p) {
    phyr_warn("B.init not correct length, so computed B.init using glm()")
    B.init <- NULL
  }
  if (is.null(B.init)) {
    B.init <- glm(formula = formula.nobars, data = dat, family = model$family, na.action = na.omit)$coefficients
  }
  B.init <- matrix(as.numeric(B.init), ncol = 1)
  B <- solve(x.scaling$A, B.init)
  # scale factors of the variances (terms, then 1|obs), for nlminb()
  scale.factors <- c(pglmm_sparse_sf(term.list), if (has.obs) 1)
  use.grad <- optimizer %in% c("nlminb", "lbfgs")
  # starting values: 0.25 (by default) for the variances, or with nlminb()
  # for the variances multiplied by the scale factors
  sd.terms <- if (is.null(s2.init)) {
    if (use.grad) sqrt(0.25 / scale.factors) else rep(sqrt(0.25), n.re)
  } else {
    sqrt(pglmm_s2_init(s2.init, n.re))
  }
  s2.init <- sd.terms^2

  linkinv <- if (model$family == "binomial") stats::plogis else exp
  workW <- function(mu) if (model$family == "binomial") size * mu * (1 - mu) else mu
  workZ <- function(B, b, mu) {
    if (model$family == "binomial") {
      as.vector(X %*% B) + b + (Y / size - mu) / (mu * (1 - mu))
    } else {
      as.vector(X %*% B) + b + (Y - mu) / mu
    }
  }

  nlopt_algor <- switch(optimizer,
    "bobyqa" = "NLOPT_LN_BOBYQA", "nelder-mead-nlopt" = , "Nelder-Mead" = "NLOPT_LN_NELDERMEAD",
    "NLOPT_LN_SBPLX"
  )
  lower.bound <- if (nlopt_algor == "NLOPT_LN_BOBYQA") rep(0, n.re)
  opts <- list(algorithm = nlopt_algor, ftol_rel = reltol, ftol_abs = reltol,
               xtol_rel = 1e-6, maxeval = model$maxit)

  b <- rep(0, n)
  mu <- linkinv(as.vector(X %*% B))
  tol2 <- model$tol.pql^2
  est.ss <- sd.terms
  est.B <- B
  old.ss <- rep(1e6, n.re)
  old.B <- rep(1e6, p)
  iteration <- 0
  n.eval <- 0
  LL <- NA
  convcode <- 0
  while ((sum((est.ss - old.ss)^2) > tol2 || sum((est.B - old.B)^2) > tol2) &&
         iteration <= model$maxit.pql) {
    old.ss <- est.ss
    old.B <- est.B
    iteration.m <- 0
    est.B.m <- B
    old.B.m <- rep(1e6, p)
    # mean component: B and b for the current sd.terms
    while (sum((est.B.m - old.B.m)^2) > tol2 && iteration.m <= model$maxit.pql) {
      old.B.m <- est.B.m
      w <- workW(mu)
      z <- workZ(B, b, mu)
      evaluation <- pglmm_sparse_weval(sd.terms, setup, w, cbind(X, z), has.obs, full = TRUE)
      cols.X <- seq_len(p)
      B <- solve(evaluation$G[cols.X, cols.X, drop = FALSE], evaluation$G[cols.X, p + 1L])
      # V^-1 r = Wt (r - Z Theta M^-1 Theta Z' Wt r), r = z - X B;
      # b = (V - W^-1) V^-1 r = r - V^-1 r / w
      r <- z - as.vector(X %*% B)
      v <- evaluation$th[setup$term.of.col] * as.vector(evaluation$MiR[, p + 1L] - evaluation$MiR[, cols.X, drop = FALSE] %*% B)
      iV.r <- evaluation$wt * (r - as.vector(setup$Z %*% v))
      b <- r - iV.r / w
      mu <- linkinv(as.vector(X %*% B) + b)
      B <- matrix(B, ncol = 1)
      est.B.m <- B
      iteration.m <- iteration.m + 1
      if (model$verbose) show(c(iteration, B))
      if (any(is.nan(B))) {
        phyr_abort("Estimation of B failed. Check for lack of variation in Y. You could try with a smaller s2.init, but this might not help.")
      }
    }
    # variance component
    w <- workW(mu)
    H <- workZ(B, b, mu) - as.vector(X %*% B)
    XH <- cbind(X, H)
    if (use.grad) {
      # nlminb() with the analytic gradient (pglmm_sparse_glmm_LL_grad()), on
      # the scale of the variances multiplied by their scale factors, as for
      # gaussian models (pglmm_engine_sparse_gaussian())
      cache <- new.env(parent = emptyenv())
      fn <- function(v) {
        s <- sqrt(pmax(v, 0) / scale.factors)
        cache$ev <- NULL # (frees the previous factorization before the next one)
        evaluation <- tryCatch(pglmm_sparse_weval(s, setup, w, XH, has.obs, full = TRUE), error = function(e) NULL)
        cache$v <- v
        cache$ev <- evaluation
        LL <- pglmm_sparse_glmm_LL_value(evaluation, model$REML)
        if (model$verbose) show(c(LL, s))
        LL
      }
      gradient <- function(v) {
        if (!identical(cache$v, v)) fn(v)
        if (is.null(cache$ev)) return(rep(NA_real_, n.re))
        grad <- pglmm_sparse_glmm_LL_grad(cache$ev, setup, XH, model$REML, has.obs)
        term.idx <- seq_len(n.terms)
        # d / dv = d / d theta / (2 theta scale.factors) for the terms; d / d s2 for 1|obs
        grad[term.idx] <- grad[term.idx] / (2 * cache$ev$th * scale.factors[term.idx])
        grad[!is.finite(grad)] <- NA
        grad
      }
      # lower bound: pglmm_var_lb for the terms, zero for 1|obs (its
      # derivative is defined at zero)
      lower <- c(rep(pglmm_var_lb, n.terms), if (has.obs) 0)
      run <- function(x, iter.max = model$maxit) {
        pglmm_grad_optim(fn, gradient, pmax(x, lower), lower,
                         list(rel.tol = reltol, eval.max = model$maxit, iter.max = iter.max))
      }
      # the corners of phylogenetic terms and their partners (see
      # pglmm_optim_corners()) at the first iteration only: the next ones start
      # from the solution of the previous one
      corner.fit <- pglmm_optim_corners(run, sd.terms^2 * scale.factors, if (iteration == 0) pglmm_sparse_pairs(term.list) else list(),
                                zeros = iteration == 0)
      n.eval <- n.eval + corner.fit$evaluations[["function"]]
      sd.terms <- sqrt(c(pglmm_var_snap(corner.fit$par[seq_len(n.terms)]), corner.fit$par[-seq_len(n.terms)]) / scale.factors)
      LL <- corner.fit$objective
      convcode <- corner.fit$convergence
    } else {
      corner.fit <- nloptr::nloptr(
        x0 = sd.terms, eval_f = pglmm_sparse_glmm_LL, lb = lower.bound, opts = opts, setup = setup, w = w, XH = XH,
        REML = model$REML, has.obs = has.obs, verbose = model$verbose
      )
      n.eval <- n.eval + corner.fit$iterations
      sd.terms <- abs(corner.fit$solution)
      LL <- corner.fit$objective
      convcode <- corner.fit$status
    }
    if (model$verbose) cat("var part:", iteration, LL, sd.terms, "\n")
    est.ss <- sd.terms
    est.B <- B
    iteration <- iteration + 1
  }
  rownames(B) <- colnames(X)

  # final pieces, at the final sd.terms and mu
  w <- workW(mu)
  evaluation <- pglmm_sparse_weval(sd.terms, setup, w, cbind(X, H), has.obs, full = TRUE)
  cols.X <- seq_len(p)
  B.cov <- B.cov.given <- solve(evaluation$G[cols.X, cols.X, drop = FALSE])
  par.cov <- pglmm_weighted_par_cov(sd.terms, setup, w, cbind(X, H + as.vector(X %*% B)), has.obs, scale.factors, model$REML)
  if (is.null(par.cov)) pglmm_warn_given() else B.cov <- pglmm_add_par_cov(B.cov, par.cov)
  par.cov <- pglmm_keep_par_cov(par.cov, B.cov.given, x.scaling$A)
  # the fixed effects of the data (X.orig); B and X stay centred and scaled for the
  # log-likelihood below
  B.orig <- x.scaling$A %*% B
  rownames(B.orig) <- colnames(X.orig)
  B.cov.scaled <- pglmm_scaled_bcov(x.scaling$A, B.cov)
  B.cov <- as.matrix(pglmm_x_unscale_cov(x.scaling$A, B.cov))
  B.cov.given <- as.matrix(pglmm_x_unscale_cov(x.scaling$A, B.cov.given))
  dimnames(B.cov) <- list(colnames(X.orig), colnames(X.orig))
  B.se <- as.matrix(unname(diag(B.cov)))^0.5
  B.zscore <- B.orig / B.se
  # conditional modes: u = Theta M^-1 Theta Z' Wt H for the terms, and
  # s2_obs V^-1 H for 1|obs
  th.col <- evaluation$th[setup$term.of.col]
  u <- th.col * evaluation$MiR[, p + 1L]
  iV.H <- evaluation$wt * (H - as.vector(setup$Z %*% u))
  u.obs <- if (has.obs) sd.terms[n.re]^2 * iV.H

  names(sd.terms) <- c(names(term.list), if (has.obs) "1|obs")
  s2 <- sd.terms^2
  i.nested <- c(which(nested), if (has.obs) n.re)
  s2n <- if (length(i.nested)) s2[i.nested] else NULL
  s2r <- if (any(!nested)) s2[which(!nested)] else NULL

  # log-likelihood, as pglmm_engine_dense_pql()
  # (on the log scale: plogis(eta) is 0 or 1 for large |eta|, which gave
  # 0 * log(0) = NaN)
  eta_hat <- as.vector(X %*% B)
  if (model$family == "binomial") {
    logLik.glm <- sum(Y * plogis(eta_hat, log.p = TRUE) + (size - Y) * plogis(-eta_hat, log.p = TRUE) +
                        lchoose(size, Y))
  } else {
    logLik.glm <- sum(-exp(eta_hat) + Y * eta_hat - lfactorial(Y))
  }
  logdetV_null <- -sum(log(w))
  HiVH_null <- sum(H^2 * w)
  if (model$REML) {
    LL_null <- 0.5 * (logdetV_null + HiVH_null + as.numeric(determinant(crossprod(X * sqrt(w)))$modulus))
  } else {
    LL_null <- 0.5 * (logdetV_null + HiVH_null)
  }
  log.lik <- logLik.glm + as.numeric(-LL + LL_null)
  # the fixed effects and the variances (binomial and poisson models have no
  # residual variance)
  k <- p + n.re
  if (if (use.grad) convcode != 0 else (convcode >= 5 || convcode < 0)) {
    phyr_warn(check = "convergence", "Optimizer (", optimizer, ") did not converge (",
              if (use.grad) paste("nlminb:", corner.fit$message) else paste("nloptr status =", convcode),
              "). Estimates may be unreliable. Consider increasing maxit.")
  }
  # (convcode 0 for success with all optimizers: nloptr's 1-4)
  if (!use.grad && convcode >= 1 && convcode <= 4) convcode <- 0
  if (iteration > model$maxit.pql) {
    phyr_warn(check = "convergence", "The PQL iterations did not converge (maxit.pql = ", model$maxit.pql, ").")
  }

  # (random.effects lists are stored as given, by pglmm_fit())
  random.effects <- pglmm_sparse_re_store(term.list, dat, model.terms, model$re.terms, has.obs)

  results <- list(
    formula = formula.nobars, data = dat, family = model$family, random.effects = random.effects,
    B = B.orig, B.se = B.se, B.cov = B.cov, B.cov.scaled = B.cov.scaled, B.cov.given = B.cov.given, B.zscore = B.zscore,
    B.pvalue = 2 * pnorm(abs(B.zscore), lower.tail = FALSE),
    ss = sd.terms, s2n = s2n, s2r = s2r, s2resid = NULL,
    scale_factors = pglmm_sparse_scale_factors(term.list, model.terms, has.obs),
    logLik = log.lik, df = k, AIC = -2 * log.lik + 2 * k, BIC = -2 * log.lik + k * log(n),
    REML = model$REML, bayes = FALSE, s2.init = s2.init, B.init = B.init, Y = Y, size = size, X = X.orig,
    H = matrix(H, ncol = 1), mu = matrix(mu, ncol = 1, dimnames = list(seq_len(n), NULL)),
    eta = as.vector(X %*% B) + b,
    nested = list(), Zt = NULL, St = NULL,
    convcode = convcode, niter = n.eval, iterations.pql = iteration,
    sparse = list(
      pre = pglmm_sparse_keep(setup, term.list, X, weights = TRUE), u = u, u.obs = u.obs, theta = evaluation$th, has.obs = has.obs, w = w,
      formula.order = model.terms$formula.order,
      terms = pglmm_sparse_keep_terms(term.list)
    ),
    par.cov = par.cov,
    cov_ranef_updated = model.terms$cov_ranef_updated
  )
  results <- new_communityPGLMM(results, "sparse_pql")
  results
}
