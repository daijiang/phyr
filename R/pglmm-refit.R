# Refits of a model to new responses ----
#
# As refit() of MixedModels.jl: when only the response changes (parametric
# bootstrap, simulations), what does not depend on it is kept: the random
# terms, their precision matrices, the setup of pglmm_sparse_setup() and its
# symbolic factorization (the pattern of M does not depend on the response or
# on the parameters). For gaussian models, only the columns of the response in
# the cross products (Z'Y and [X Y]'Y) change; for the Laplace approximation,
# the functions of the family. The optimization is that of the fit (same
# starting values of the variances, restarts of pglmm_optim_corners() and
# tolerances), so that the log-likelihood is that of a refit from the call
# (to about 1e-7), and the covariance matrix of the fixed effects (a
# numerical Hessian for ML fits by the Laplace approximation) is not computed.
# The fixed effects (Laplace) and the dispersion start from the estimates of
# the fitted model instead of those of glm().
#
# Warm starts of the variances (start = "fit") save another 10-30% of the
# time, but the likelihood can have several local optima (e.g. the variances
# of 1|sp and 1|sp__, nearly confounded), and the fit then sometimes reaches
# another one than a refit from the call (1 of 100 simulated data sets of a
# gaussian model of 300 species), so they are not the default.

# A function of a new response y (for the rows of object$data, in their order;
# the numbers of successes for binomial models) that returns the maximized
# log-likelihood of the model refitted to y (an error if it cannot be fitted).
# NULL if the model is not supported, which is then refitted from its call:
# fits without the sparse code, with bayes = TRUE, by PQL, with a
# derivative-free optimizer, or by earlier versions of phyr. start: the
# starting values of the variances, those of the fit ("default") or its
# estimates ("fit", with variances at or near zero from the default).
pglmm_refitter <- function(object, start = c("default", "fit")) {
  start <- match.arg(start)
  sp <- object$sparse
  if (isTRUE(object$bayes) || is.null(sp$pre) || is.null(sp$sf) || is.null(sp$control)) {
    return(NULL)
  }
  # the symbolic factorization (and the positions of the entries of M^-1 of
  # the gradients), once
  pre <- pglmm_sparse_with_L(sp$pre)
  REML <- isTRUE(object$REML)
  ctl <- sp$control
  X <- object$X
  n <- nrow(X)
  p <- ncol(X)
  if (!is.null(object$samp_var)) {
    # known sampling variances (pglmm_sv_optim())
    has.resid <- isTRUE(object$samp_var.resid)
    # (with start = "fit", variances at or near zero start from their mean)
    v <- c(unname(sp$theta)^2, if (has.resid) as.numeric(object$s2resid))
    s2.init <- if (start == "fit") ifelse(v < 1e-4 * max(v), mean(v), v) else object$s2.init
    off <- pglmm_offset(object)
    return(function(y) {
      y <- as.numeric(y)
      if (length(y) != n || anyNA(y)) stop("the response must have one value for each row of the fit")
      pglmm_sv_optim(pre, X, y - off, object$samp_var, sp$sf, sp$pairs, REML, has.resid, s2.init,
                     ctl$reltol, ctl$maxit)$logLik
    })
  }
  if (identical(object$family, "gaussian") && is.null(object$method)) {
    if (!ctl$optimizer %in% c("nlminb", "lbfgs")) return(NULL)
    # (scaled) variances at or near zero start from the default (1) instead:
    # pglmm_optim_corners() checks for a better optimum inside only the
    # variances that do not start at zero
    v0 <- unname(sp$theta)^2 * sp$sf
    s2.init <- ifelse(v0 < 1e-4, 1, v0) / sp$sf
    if (start == "default") s2.init <- object$s2.init # (NULL: the default of the fit)
    const <- -0.5 * (if (REML) n - p else n) * log(2 * pi)
    off <- pglmm_offset(object) # (the model is fitted to y - offset)
    function(y) {
      y <- as.numeric(y)
      if (length(y) != n || anyNA(y)) stop("the response must have one value for each row of the fit")
      pr <- pglmm_sparse_set_y(pre, X, y - off)
      op <- pglmm_sparse_gaussian_optim(pr, sp$sf, sp$pairs, REML, s2.init, ctl$reltol, ctl$maxit)
      const - op$LL
    }
  } else if (identical(object$method, "Laplace")) {
    family <- object$family
    size <- object$size
    has.obs <- isTRUE(sp$has.obs)
    wt <- pglmm_laplace_wt(object)
    B.init <- matrix(as.numeric(object$B), ncol = 1)
    lp0 <- pglmm_laplace_prep(pre, X, object$Y, size, family, has.obs, object$offset, wt = wt,
                              Zz = object$sparse$Zz)
    q <- lp0$nt + has.obs
    if (length(sp$sf) != q || length(object$ss) != q) return(NULL)
    lower <- c(rep(pglmm_var_lb, q), if (lp0$has.disp) lp0$disp.lower)
    # variances at or near zero start from the default (0.25) instead (see above)
    v0 <- unname(object$ss)^2 * sp$sf
    s20 <- c(ifelse(v0 < 1e-4 * 0.25, 0.25, v0), sp$phi)
    if (start == "default") {
      # the starting values of the fit (s2.init: on the scale of the
      # standardized matrices)
      s0 <- if (length(object$s2.init) == q) object$s2.init * sp$sf else rep(0.25, q)
      s20 <- c(s0, sp$phi)
    }
    if (length(s20) != length(lower)) return(NULL)
    s20 <- pmax(s20, lower)
    function(y) {
      y <- as.numeric(y)
      if (length(y) != n || anyNA(y)) stop("the response must have one value for each row of the fit")
      lp <- pglmm_laplace_prep(pre, X, y, size, family, has.obs, object$offset, wt = wt,
                               Zz = object$sparse$Zz)
      lp$spec$check(y, size)
      fit <- pglmm_laplace_fit(lp, sp$sf, sp$pairs, s20, B.init, REML, ctl$reltol, ctl$maxit,
                               cov = FALSE)
      fit$LL
    }
  } else {
    NULL
  }
}
