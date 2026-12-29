# Laplace approximation for binomial, poisson, negative binomial and Gamma pglmm ----
#
# With method = "Laplace", the marginal likelihood of a binomial or poisson
# model is approximated with the Laplace approximation, as lme4::glmer() (with
# nAGQ = 1) and glmmTMB do, instead of the penalized quasi-likelihood (PQL).
# Negative binomial and Gamma models are only fitted this way. The functions of
# each family are in pglmm_family_spec().
# It uses the precision matrices of pglmm_sparse_terms() and the weighted setup
# of pglmm_sparse_setup(weights = TRUE). With the random effects u = Theta v of
# all terms, v ~ N(0, Q^-1), and the effects o ~ N(0, s2 I) of the
# observation-level term 1|obs (if any), the linear predictor is
#   eta = X b + Z Theta v + o (+ the offset, if any).
# For given b, Theta and s2, let (v, o) be the mode of the joint density
# p(y | eta) p(v) p(o), and W = diag(w) the observed information
# -d2 log p(y | eta) / d eta2 at the mode. With the canonical links of binomial
# and poisson models, this is the variance of y given eta, and the score
# d log p(y | eta) / d eta is y - m (m: the mean of y given eta). For the
# negative binomial (NB2: Var(y) = m + phi m^2, with the dispersion
# phi = 1 / theta) with a log link, the score is g = (y - m) / (1 + phi m) and
# w = m (1 + phi y) / (1 + phi m)^2 > 0; below, y - m stands for the score g.
# The Laplace approximation of the log-likelihood is
#   log L = log p(y | eta) - v'Q v / 2 - o'o / (2 s2) + log|Q| / 2
#           - n log(s2) / 2 - log|H| / 2,
# with H = [M_W, Theta Z'W; W Z Theta, W + I / s2] the Hessian of minus the log
# joint density, and M_W = Q + Theta Z'W Z Theta (the constants with 2 pi
# cancel). The block of o is diagonal; eliminating it (Schur complement) gives
#   log|H| = sum(log(w + 1 / s2)) + log|M|,  M = Q + Theta Z'Wt Z Theta,
#   w.tilde = w / (1 + s2 w),
# which is the matrix M of the PQL code, with the same pattern for all
# weights. Thus
#   log L = log p(y | eta) - v'Q v / 2 - o'o / (2 s2)
#           - (log|M| - log|Q|) / 2 - sum(log(1 + s2 w)) / 2,
# and log|M| - log|Q| comes from the factorization of M as for gaussian
# models (with the auxiliary variables of repulsion terms, see
# pglmm_sparse_setup()). Without 1|obs, s2 = 0 and o = 0.
#
# The mode is found by Newton iterations (penalized iteratively reweighted
# least squares) with step halving. The same elimination of o gives the
# Newton step of v from M only:
#   M dv = Theta Z' e - Q v,  e = (y - m + w o) / (1 + s2 w)
#   do = (s2 (y - m) - o) / (1 + s2 w) - s2 w.tilde Z Theta dv.
# The mode of the previous evaluation is the starting point of the next one.
#
# REML: the fixed effects b are integrated out too (flat prior), as glmmTMB
# does with REML = TRUE. Then b is part of the mode (its Newton step uses the
# Schur complement G = X'Wt X - X'Wt Z Theta M^-1 Theta Z'Wt X =
# X' V^-1 X), and log L gets the extra terms - log|G| / 2 + p log(2 pi) / 2.
#
# Families with a dispersion parameter (negative binomial: phi = 1 / theta >=
# 0, phi = 0 being the poisson model; Gamma: phi = 1 / shape): phi is
# estimated with the variances of the random terms; it is the last element of
# the parameters of pglmm_laplace_ll().

# Pieces of the Laplace approximation that do not depend on the parameters:
# the products with the precision matrix Q of all terms (with auxiliary
# variables of repulsion terms, Q = M0 + C B^-1 C', with B factorized once),
# and the functions of the family: for the linear predictor eta (and the
# dispersion phi of negative binomial models), the mean m, the score g, the
# observed information w, and the log density logp (without const). offset:
# the offset of the linear predictor (NULL if none).
pglmm_laplace_prep <- function(setup, X, Y, size, family, has.obs, offset = NULL, wt = NULL,
                               Zz = NULL, spec = NULL) {
  Qmult <- pglmm_laplace_qmult(setup)
  # the functions of the family (see pglmm_family_spec()): fam(eta, phi) gives
  # m, g, w, dw (the derivative of w in eta, for the gradient,
  # pglmm_laplace_grad()) and logp
  # (spec: that of the fit for refits to other responses, with the same parameters)
  if (is.null(spec)) {
    spec <- pglmm_family_spec(family)
    if (!is.null(spec$for_response)) spec <- spec$for_response(Y)
  }
  if (is.null(spec)) phyr_abort("internal error: no Laplace code for family ", family)
  # wt: prior weights (not for binomial models); Zz: the model matrix of the
  # ziformula of zero-inflated families (NULL: a constant zi)
  # (obs.integrated: 1|obs is integrated out in the family, whose fam() and
  # dphi() have its variance s2 as the last element of phi)
  obs.integrated <- has.obs && family %in% pglmm_obs_integrated_families
  fam.funs <- if (obs.integrated) {
    spec$laplace(Y, size, wt, Zz, obs = TRUE)
  } else if (is.null(Zz)) {
    spec$laplace(Y, size, wt)
  } else {
    spec$laplace(Y, size, wt, Zz)
  }
  disp.lower <- if (!is.null(spec$disp)) spec$disp$lower
  if (!is.null(Zz)) {
    # 1 / theta (negative binomial), then the coefficients of the ziformula
    disp.lower <- c(disp.lower[-length(disp.lower)], rep(-Inf, ncol(Zz)))
  }
  list(pre = setup, X = X, Y = Y, size = size, family = family, has.obs = has.obs, obs.integrated = obs.integrated,
       n = nrow(X), p = ncol(X), nt = max(setup$term.of.col), Qmult = Qmult, fam = fam.funs$fam,
       const = fam.funs$const, dphi = fam.funs$dphi, spec = spec, has.disp = !is.null(spec$disp),
       # the dispersion parameters (e.g. 1 / theta; for zero-inflated families,
       # also the odds of zero inflation): their number and lower bounds
       ndisp = length(disp.lower), disp.lower = disp.lower,
       nzi = if (is.null(Zz)) 0L else ncol(Zz),
       offset = if (is.null(offset)) 0 else offset)
}

# The mode of a fit with 1|obs integrated out in the family, with the posterior means
# o = s2 g of 1|obs, and eta with them. wt: the prior weights (NULL: 1). An observation
# with the weight k stands for k copies of its row, each with its own value of 1|obs, and
# the score g of the family is the sum over the copies: the mean of one of them is from
# the score of one copy, g / k. The weights w stay those of the integrated density (the
# sums over the copies, as the other random terms need), see pglmm_fit_weval().
pglmm_laplace_obs_mode <- function(current, s2, wt = NULL) {
  current$o <- s2 * current$g / (if (is.null(wt)) 1 else wt)
  current$eta <- current$eta + current$o
  current
}

# Q v for the precision matrix Q of the random effects of setup (with
# auxiliary variables, M0 v + C B^-1 C' v, the Schur complement), a function of v
pglmm_laplace_qmult <- function(setup) {
  M.pattern <- setup$M
  M.pattern@x <- setup$qx
  q <- setup$q
  if (setup$qa > q) {
    Q.general <- as(M.pattern, "generalMatrix")
    idx.var <- seq_len(q)
    cols.aux <- (q + 1):setup$qa
    M0 <- Q.general[idx.var, idx.var, drop = FALSE]
    C <- Q.general[idx.var, cols.aux, drop = FALSE]
    L.B <- Matrix::Cholesky(Matrix::forceSymmetric(-Q.general[cols.aux, cols.aux, drop = FALSE]), perm = TRUE,
                           LDL = FALSE)
    Qmult <- function(v) {
      as.vector(M0 %*% v) +
        as.vector(C %*% Matrix::solve(L.B, as.matrix(Matrix::crossprod(C, v)), system = "A"))
    }
  } else {
    Q.general <- as(as(M.pattern, "generalMatrix"), "CsparseMatrix") # both triangles, for pglmm_spmv()
    Qmult <- function(v) pglmm_spmv(Q.general, v)
  }
  Qmult
}

# Mode of the random effects and Laplace approximation of the log-likelihood
# for the fixed effects beta (ignored with fit.beta = TRUE: b is then part of
# the mode) and the standard deviations sd.terms (terms, then 1|obs if any). state is an
# environment with the starting point (v, o, and beta with fit.beta = TRUE),
# updated with the mode. Returns the log-likelihood ll (without the REML
# terms), the mode (current), the factorization L of M and, with fit.beta = TRUE,
# G = X' V^-1 X, all at the mode. phi: the dispersion of negative binomial
# models.
pglmm_laplace_mode <- function(beta, sd.terms, lap, state, fit.beta = FALSE, maxit = 50,
                               tol = if (is.null(state$tol)) 1e-20 else state$tol,
                               phi = 0) {
  setup <- lap$pre
  X <- lap$X
  Z <- setup$Z
  n <- lap$n
  p <- lap$p
  n.terms <- lap$nt
  theta <- abs(unname(sd.terms[seq_len(n.terms)]))
  s2.obs <- if (lap$has.obs) unname(sd.terms[n.terms + 1])^2 else 0
  # (1|obs integrated out in the family: s2 is one of its parameters, and there is no o)
  s2 <- if (lap$obs.integrated) 0 else s2.obs
  phi.fam <- if (lap$obs.integrated) c(phi, s2.obs) else phi
  theta.col <- theta[setup$term.of.col]
  point <- function(beta, v, o) {
    eta <- as.vector(X %*% beta) + pglmm_spmv(Z, theta.col * v) + o + lap$offset
    fam.at <- lap$fam(eta, phi.fam)
    Qv <- lap$Qmult(v)
    pen.logp <- fam.at$logp - 0.5 * sum(v * Qv) - (if (s2 > 0) 0.5 * sum(o^2) / s2 else 0)
    if (!is.finite(pen.logp)) pen.logp <- -Inf
    c(fam.at, list(eta = eta, Qv = Qv, pen = pen.logp, beta = beta, v = v, o = o))
  }
  current <- pglmm_laplace_start(point, beta, theta, s2, phi.fam, lap, state, fit.beta)
  M <- setup$M
  G <- NULL
  converged <- FALSE
  dec.old <- Inf
  n.factor <- 0L
  # Close to the mode, the weights w hardly change between iterations, and the
  # factorization of the last one is used again (chord steps: the Newton step
  # with the weights w.L of the factorization L, and the exact gradient; the
  # error decreases by a factor of at most `change`, the largest relative
  # change of the weights, in each step), until convergence. The matrix is then
  # factored with the weights at the mode, for the log determinant.
  w.L <- NULL
  modified <- FALSE
  cols.X <- seq_len(p)
  for (iteration in 0:maxit) {
    reuse <- FALSE
    if (!is.null(w.L) && !modified && dec.old < 1e-2 && all(current$w > 0)) {
      change <- max(abs(current$w / w.L - 1))
      # (at most about 3 chord steps to go: the decrement decreases with the
      # square of the error)
      reuse <- change < 1e-8 || log(tol / dec.old) / (2 * log(change)) < 3
    }
    if (!reuse) {
      w <- current$w
      # The Newton step needs M positive definite. It is when w > 0 (log
      # densities concave in eta), but the observed information w of a zero of
      # the zero-inflated families, or of beta data near 0 or 1, is negative
      # where the log density is convex, e.g. at the start (v = 0) with large
      # variances, where the search failed. The step is then that of a modified
      # Newton method, with w at least zero (an ascent direction, with the line
      # search below); the log determinant at the mode uses the exact w.
      L <- NULL
      modified <- FALSE
      if (any(w < 0)) {
        L <- tryCatch(pglmm_laplace_factor(setup, pglmm_laplace_mvals(M, setup, theta, w, s2)),
                      error = function(e) NULL)
        modified <- is.null(L)
        if (modified) w <- pmax(w, 0)
      }
      denom <- 1 + s2 * w
      w.tilde <- w / denom
      if (is.null(L)) L <- pglmm_laplace_factor(setup, pglmm_laplace_mvals(M, setup, theta, w, s2))
      n.factor <- n.factor + 1L
      w.L <- w
      if (fit.beta) {
        w.tilde.X <- w.tilde * X
        R <- theta.col * pglmm_sptmm(Z, w.tilde.X)
      }
    }
    res <- current$g # the score of log p(y | eta): y - m for canonical links
    e <- (res + w * current$o) / denom
    grad.v <- theta.col * pglmm_sptmv(Z, e) - current$Qv
    if (fit.beta) {
      if (reuse) {
        S.v <- as.vector(pglmm_sparse_solve(L, setup, grad.v))
      } else {
        S <- pglmm_sparse_solve(L, setup, cbind(R, grad.v))
        S.X <- S[, cols.X, drop = FALSE]
        S.v <- S[, p + 1L]
        G <- crossprod(X, w.tilde.X) - crossprod(R, S.X)
      }
      db <- as.vector(solve(G, crossprod(X, e) - crossprod(R, S.v)))
      dv <- S.v - as.vector(S.X %*% db)
      dA <- as.vector(X %*% db)
    } else {
      dv <- as.vector(pglmm_sparse_solve(L, setup, grad.v))
      db <- 0
      dA <- 0
    }
    dA <- dA + pglmm_spmv(Z, theta.col * dv)
    do <- if (s2 > 0) (s2 * res - current$o) / denom - s2 * w.tilde * dA else 0
    # Newton decrement: the step times the gradient of the log joint density
    newton.dec <- sum((dA + do) * res) - sum(dv * current$Qv) -
      (if (s2 > 0) sum(do * current$o) / s2 else 0)
    if (!is.finite(newton.dec)) break
    # converged, or no more progress (rounding errors)
    if (newton.dec < tol || (newton.dec < 1e-12 && newton.dec > 0.5 * dec.old)) {
      converged <- TRUE
      break
    }
    if (iteration == maxit) break
    dec.old <- newton.dec
    pen.noise <- 10 * .Machine$double.eps * sum(abs(current$w))
    step <- 1
    repeat {
      new <- point(current$beta + step * db, current$v + step * dv, current$o + step * do)
      # close to the mode, the Newton step is taken without checking (the
      # change of the objective is then below its rounding errors)
      # (they are proportional to the weights, e.g. 1e8 for Gamma models with a
      # shape of 1e8: good steps were halved until they changed nothing, and
      # the search stopped before the mode, with wrong standard errors)
      if (new$pen >= current$pen ||
          (step == 1 && is.finite(new$pen) &&
           (newton.dec < 1e-8 || (newton.dec < pen.noise && new$pen >= current$pen - pen.noise)))) break
      step <- step / 2
      if (step < 1e-10) break
    }
    if (step < 1e-10) {
      converged <- newton.dec < 1e-8
      break
    }
    current <- new
  }
  state$v <- current$v
  state$o <- current$o
  state$theta <- theta
  state$eta <- current$eta
  if (fit.beta) state$beta <- current$beta
  if (modified || !identical(w.L, current$w)) {
    # M with the exact weights at the mode (an error if it is not positive
    # definite: the mode is then not a maximum), and G = X' V^-1 X with them
    n.factor <- n.factor + 1L
    w <- current$w
    w.tilde <- w / (1 + s2 * w)
    L <- pglmm_laplace_factor(setup, pglmm_laplace_mvals(M, setup, theta, w, s2))
    if (fit.beta) {
      w.tilde.X <- w.tilde * X
      R <- theta.col * pglmm_sptmm(Z, w.tilde.X)
      G <- crossprod(X, w.tilde.X) - crossprod(R, pglmm_sparse_solve(L, setup, R))
    }
  }
  logdetK <- if (isTRUE(setup$ldl)) {
    sum(log(abs(Matrix::diag(L))))
  } else {
    pglmm_factor_logdet(L)
  }
  ll <- current$pen + lap$const - 0.5 * (logdetK - setup$logdetQ) - 0.5 * sum(log1p(s2 * current$w))
  # near: converged, or the log-likelihood is that of the mode within 1e-4 (half of the
  # Newton decrement) or its rounding errors (large with e.g. phi of 1e-8)
  list(ll = ll, cur = current, L = L, G = G, conv = converged,
       near = converged || (is.finite(newton.dec) && newton.dec < max(2e-4, 10 * .Machine$double.eps * sum(abs(current$w)))), iterations = iteration, n.factor = n.factor)
}

# The starting point of the mode search (pglmm_laplace_mode(), with its
# function point()), from the modes of previous evaluations (state). Near the
# parameters where the derivatives of the mode were computed (state$path,
# pglmm_laplace_curvature()), the mode is predicted from them (to first order);
# otherwise from the linear predictor eta of the previous mode, which the data
# determine more than the random effects of each term: v (and b, o) are those
# of the linear mixed model of the working response at eta, with the new
# parameters (pglmm_laplace_from_eta()). When this fails or is worse than zero
# random effects (e.g. when eta is extreme and the weights vanish), the start
# is the best of the previous u = theta v, the previous v and zero.
pglmm_laplace_start <- function(point, beta, theta, s2, phi, lap, state, fit.beta) {
  # (theta of zero: nothing changes in the products theta v)
  change.of <- function(theta0) ifelse(theta0 == theta, 1, pmax(theta0, 1e-10) / pmax(theta, 1e-10))
  close.to <- function(theta0) !is.null(theta0) && all(abs(log(change.of(theta0))) < 0.7)
  path <- state$path
  if (!is.null(path) && path$fit.beta == fit.beta && close.to(path$theta)) {
    # (phi: with s2 last when 1|obs is integrated out in the family)
    idx.disp <- seq_len(lap$ndisp)
    s2.obs <- if (lap$obs.integrated) phi[lap$ndisp + 1L] else s2
    change <- c(if (!fit.beta) beta - path$beta, theta - path$theta, if (lap$has.obs) s2.obs - path$s2,
                if (lap$has.disp) phi[idx.disp] - path$phi, lap$field.par - path$field.par)
    current <- point(if (fit.beta) path$beta + as.vector(path$d.beta %*% change) else beta,
                     path$v + as.vector(path$d.v %*% change),
                     if (s2 > 0) path$o + as.vector(path$d.o %*% change) else rep(0, lap$n))
    if (is.finite(current$pen)) return(current)
  }
  if (fit.beta) beta <- state$beta
  o <- if (s2 > 0) state$o else rep(0, lap$n)
  if (all(state$v == 0) && all(o == 0) && is.null(state$eta)) return(point(beta, state$v, o))
  same.u <- if (is.null(state$theta)) state$v else state$v * change.of(state$theta)[lap$pre$term.of.col]
  current <- point(beta, same.u, o)
  if (is.finite(current$pen) && close.to(state$theta)) return(current)
  zero <- point(if (fit.beta) state$beta0 else beta, rep(0, lap$pre$q), rep(0, lap$n))
  if (!is.null(state$eta)) {
    start <- tryCatch(pglmm_laplace_from_eta(state$eta, beta, theta, s2, phi, lap, fit.beta), error = function(e) NULL)
    if (!is.null(start)) start <- point(start$beta, start$v, start$o)
    if (!is.null(start) && is.finite(start$pen) && start$pen >= max(zero$pen, current$pen)) return(start)
  }
  for (start in list(point(beta, state$v, o), zero)) {
    if (start$pen > current$pen) current <- start
  }
  current
}

# The random effects v and o (and b with fit.beta) of the linear mixed model of
# the working response z = eta - offset + g / w, with the weights w at eta
# (one step of iteratively reweighted least squares from eta): with
# Wt = w / (1 + s2 w),
#   v = M^-1 Theta Z' Wt (z - X b),  o = s2 Wt (z - X b - Z Theta v)
pglmm_laplace_from_eta <- function(eta, beta, theta, s2, phi, lap, fit.beta) {
  setup <- lap$pre
  X <- lap$X
  theta.col <- theta[setup$term.of.col]
  fam.at <- lap$fam(eta, phi)
  w <- pmax(fam.at$w, 0)
  denom <- 1 + s2 * w
  w.tilde <- w / denom
  L <- pglmm_laplace_factor(setup, pglmm_laplace_mvals(setup$M, setup, theta, w, s2))
  wz <- (w * (eta - lap$offset) + fam.at$g) / denom # Wt z
  if (fit.beta) {
    w.tilde.X <- w.tilde * X
    R <- theta.col * pglmm_sptmm(setup$Z, cbind(w.tilde.X, wz))
    S <- pglmm_sparse_solve(L, setup, R)
    cols.X <- seq_len(lap$p)
    G <- crossprod(X, w.tilde.X) - crossprod(R[, cols.X, drop = FALSE], S[, cols.X, drop = FALSE])
    rhs <- crossprod(X, wz) - crossprod(R[, cols.X, drop = FALSE], S[, lap$p + 1L])
    beta <- as.vector(solve(G, rhs))
    v <- S[, lap$p + 1L] - as.vector(S[, cols.X, drop = FALSE] %*% beta)
  } else {
    v <- as.vector(pglmm_sparse_solve(L, setup, theta.col * pglmm_sptmv(setup$Z, wz - w.tilde * as.vector(X %*% beta))))
  }
  o <- if (s2 > 0) {
    s2 * (wz - w.tilde * (as.vector(X %*% beta) + pglmm_spmv(setup$Z, theta.col * v)))
  } else {
    rep(0, lap$n)
  }
  list(beta = beta, v = v, o = o)
}

# The state of the searches of the mode of the random effects (pglmm_laplace_mode(), which start
# from the mode of the previous one): without random effects, and with the fixed effects beta
pglmm_laplace_state <- function(beta, lap) {
  state <- new.env(parent = emptyenv())
  state$beta <- state$beta0 <- as.vector(beta)
  state$v <- rep(0, lap$pre$q)
  state$o <- rep(0, lap$n)
  state
}

# state of pglmm_laplace_mode() without random effects and with the starting
# fixed effects
pglmm_laplace_reset <- function(state) {
  state$v <- rep(0, length(state$v))
  state$o <- rep(0, length(state$o))
  state$beta <- state$beta0
  state$theta <- NULL
  state$eta <- NULL
  state$path <- NULL
}

# M = Q / s2 + Z' W Z of pglmm_laplace_mode() for the weights w of the
# observations (with 1|obs of variance s2, w / (1 + s2 w))
pglmm_laplace_mvals <- function(M, setup, theta, w, s2) {
  M@x <- pglmm_sparse_mvals(setup, theta, pglmm_spmv(setup$wmap, w / (1 + s2 * w)))
  M
}

# The factorization of M in pglmm_laplace_mode(): an error when M is not
# positive definite, which CHOLMOD only warns about (the factor is then
# unusable). M = Q / s2 + Z' W Z is positive definite for w > 0: it is not
# when eta and the weights overflow at a bad start (e.g. exp(-eta) of Gamma
# models), and the mode is then sought again from zero random effects
# (pglmm_laplace_mode_retry()).
pglmm_laplace_factor <- function(setup, M) {
  # (the warning is muffled and the error given after the factorization has
  # returned: an error from the handler would leave CHOLMOD in the middle of
  # its computation, which then hung the next factorizations; recent versions
  # of Matrix give an error after the warning, "leading principal minor of
  # order k is not positive", which is given as the same error)
  bad <- FALSE
  L <- tryCatch(
    withCallingHandlers(pglmm_sparse_factor(setup, M), warning = function(w) {
      if (grepl("not positive definite", conditionMessage(w), fixed = TRUE)) {
        bad <<- TRUE
        invokeRestart("muffleWarning")
      }
    }),
    error = function(e) {
      if (!grepl("not positive", conditionMessage(e), fixed = TRUE)) stop(e)
      bad <<- TRUE
      NULL
    }
  )
  # with auxiliary variables (repulsion), the LDL' factorization of
  # K = [M0 C; C' -B] never fails: M (the Schur complement M0 + C B^-1 C') is
  # positive definite if and only if D has as many negative pivots as there
  # are auxiliary variables (Sylvester's law of inertia, with B positive
  # definite), and none zero; otherwise the mode found would be a saddle point
  if (!bad && isTRUE(setup$ldl)) {
    L.diag <- Matrix::diag(L)
    bad <- !all(is.finite(L.diag)) || any(L.diag == 0) || sum(L.diag < 0) != setup$qa - setup$q
  }
  if (bad) phyr_abort("The matrix of the mode is not positive definite.")
  L
}

# pglmm_laplace_mode(), and again from zero random effects (and the starting
# fixed effects) when it fails: after a large change of the parameters (e.g.
# from variances near zero, where the values v of the mode can be large), the
# previous mode can be a bad start (eta and the weights overflow, or the search is
# still far from the mode after its last iteration, e.g. with exp(eta) = 1e28 at the start
# of a poisson model: the log-likelihood was then -19613500 instead of -461).
# When the penalized log density is concave (w > 0), the mode does not depend on
# the start. NULL if both fail, also when the second search ends far from a mode
# (then from the mode of no parameters: the next one starts from zero too).
pglmm_laplace_mode_retry <- function(beta, sd.terms, lap, state, fit.beta = FALSE, phi = 0) {
  search <- function(maxit = 50) {
    tryCatch(pglmm_laplace_mode(beta, sd.terms, lap, state, fit.beta, maxit = maxit, phi = phi), error = function(e) NULL)
  }
  found <- function(mode) !is.null(mode) && is.finite(mode$ll) && mode$near
  mode <- search()
  if (!found(mode)) {
    pglmm_laplace_reset(state)
    mode <- search(200)
    if (!found(mode)) {
      pglmm_laplace_reset(state)
      return(NULL)
    }
  }
  mode
}

# pglmm_laplace_mode() at the estimates (after the optimization), again from
# zero random effects only when its matrix is not positive definite or the search does not
# converge (a bad start): other errors are those of the model (e.g. a singular matrix of the
# fixed effects with complete separation), and are passed on
pglmm_laplace_mode_final <- function(beta, sd.terms, lap, state, fit.beta = FALSE, phi = 0) {
  mode <- tryCatch(pglmm_laplace_mode(beta, sd.terms, lap, state, fit.beta, phi = phi), error = function(e) e)
  if (inherits(mode, "error")) {
    if (!grepl("not positive definite", conditionMessage(mode), fixed = TRUE)) stop(mode)
    pglmm_laplace_reset(state)
    mode <- pglmm_laplace_mode(beta, sd.terms, lap, state, fit.beta, phi = phi)
  } else if (!mode$conv) {
    pglmm_laplace_reset(state)
    again <- tryCatch(pglmm_laplace_mode(beta, sd.terms, lap, state, fit.beta, maxit = 200, phi = phi), error = function(e) NULL)
    if (!is.null(again) && (again$conv || isTRUE(again$cur$pen > mode$cur$pen))) mode <- again
  }
  mode
}

# Laplace approximation of the log-likelihood (ML: par = c(beta, sd.terms); REML or
# fit.beta = TRUE: par = sd.terms, with b in the mode; for families with a dispersion
# parameter, e.g. negative binomial and Gamma, the dispersion phi is the last
# element of par). Returns -Inf when the mode
# cannot be found. With an environment keep, the mode and the parameters are
# saved in it, for pglmm_laplace_grad().
pglmm_laplace_ll <- function(par, lap, state, REML = FALSE, fit.beta = REML, keep = NULL) {
  phi <- 0
  if (lap$has.disp) {
    idx.disp <- length(par) - lap$ndisp + seq_len(lap$ndisp)
    phi <- unname(pmax(par[idx.disp], lap$disp.lower))
    par <- par[-idx.disp]
  }
  if (fit.beta) {
    beta <- NULL
    sd.terms <- par
  } else {
    beta <- par[seq_len(lap$p)]
    sd.terms <- par[-seq_len(lap$p)]
  }
  if (!is.null(keep)) keep$md <- NULL # (frees the previous factorization before the next one)
  mode <- pglmm_laplace_mode_retry(beta, sd.terms, lap, state, fit.beta, phi = phi)
  if (!is.null(keep)) {
    keep$md <- if (!is.null(mode) && is.finite(mode$ll)) mode
    keep$ss <- sd.terms
    keep$phi <- phi
  }
  if (is.null(mode) || !is.finite(mode$ll)) return(-Inf)
  ll <- mode$ll
  if (fit.beta && REML) {
    ll <- ll - 0.5 * as.numeric(determinant(mode$G)$modulus) + 0.5 * lap$p * log(2 * pi)
  }
  ll
}

# Gradient of the Laplace approximation of the log-likelihood
# (pglmm_laplace_ll()) at the mode (mode), over the standard deviations of the
# terms (theta), the variance s2 of 1|obs (if any) and, for ML (fit.beta =
# FALSE), the fixed effects, and the dispersion phi of families that have one
# (when the family gives its derivatives: dphi of pglmm_family_spec(); NA
# otherwise, for finite differences). sd.terms: the standard deviations (terms, then
# 1|obs).
#
# With the mode x = (v, o, b) (b only with fit.beta) of the penalized log
# density P = log p(y | eta) - v'Qv / 2 - o'o / (2 s2), the log-likelihood is
# P(x) + D(eta(x), psi), with D = -(log|M| + sum(log(1 + s2 w)) + REML log|G|)
# / 2, where w depends on the mode through eta. As dP/dx = 0 at the mode,
#   dl / dpsi = dP/dpsi + dD/dpsi + c' J dx/dpsi,
# with c = dD/deta, J = d eta / dx = [Z Theta, I, X], and dx/dpsi = H^-1 b_psi
# (H: minus the Hessian of P, factorized as in pglmm_laplace_mode();
# b_psi = d2P / dx dpsi). The last term is lambda' b_psi with the single
# solve lambda = H^-1 J'c (adjoint). With dZ = diag(Z Theta M^-1 Theta Z')
# (from the selected inverse of M on the pattern of Z'Z) and, for REML,
# qi = diag(Xt G^-1 Xt') with Xt = X - Z Theta M^-1 Theta Z' Wt X (so that
# d log|G| / d w.tilde_i = qi),
#   c = w' (-(dZ + qi) / (1 + s2 w)^2 - s2 / (1 + s2 w)) / 2  (w' = dw/deta).
# For theta_k, with a_k = Z D_k v (the change of eta) and zeta = J lambda:
#   dl/dtheta_k = (g + c - w zeta)' a_k + (D_k lambda_v)' Z'g
#                 - tr(M^-1 dM_k) / 2 - REML tr(G^-1 dG_k) / 2,
# for s2: dl/ds2 = o'o / (2 s2^2) + lambda_o' o / s2^2
#                  + sum(w.tilde^2 (dZ + qi)) / 2 - sum(w.tilde) / 2,
# for b (ML): dl/db = X'(g + c - w zeta), and for phi, which changes the log
# density at a given eta (b_phi = J' dg/dphi):
#   dl/dphi = sum(d log p / dphi) + (dD/dw)' dw/dphi + zeta' dg/dphi,
#   dD/dw = -(dZ + qi) / (2 (1 + s2 w)^2) - s2 / (2 (1 + s2 w)).
pglmm_laplace_grad <- function(mode, sd.terms, lap, REML = FALSE, fit.beta = REML, phi = 0, fields = NULL) {
  setup <- lap$pre
  X <- lap$X
  Z <- setup$Z
  n.terms <- lap$nt
  theta <- abs(unname(sd.terms[seq_len(n.terms)]))
  s2.obs <- if (lap$has.obs) unname(sd.terms[n.terms + 1])^2 else 0
  # (1|obs integrated out in the family: s2 is one of its parameters, and there is no o)
  s2 <- if (lap$obs.integrated) 0 else s2.obs
  phi.fam <- if (lap$obs.integrated) c(phi, s2.obs) else phi
  theta.col <- theta[setup$term.of.col]
  current <- mode$cur
  w <- current$w
  g <- current$g
  denom <- 1 + s2 * w
  w.tilde <- w / denom
  L <- mode$L
  entry.terms <- pglmm_sparse_ia_terms(setup)
  term.i <- entry.terms$ti
  term.j <- entry.terms$tj
  ZtWZ.values <- pglmm_spmv(setup$wmap.ia, w.tilde)
  # (with fields, one selected inverse for the entries of M^-1 of the
  # variances and those of the fields)
  free <- which(vapply(fields, function(f) !f$field$fixed, TRUE))
  Minv <- if (length(free)) pglmm_field_Minv(L, setup, fields[free])
  Minv.entries <- setup$amult * (if (is.null(Minv)) pglmm_sparse_inv_ia(L, setup) else Minv$ia)
  dZ <- pglmm_sptmv(setup$wmap.ia, Minv.entries * theta[term.i] * theta[term.j])
  reml <- fit.beta && REML
  qi <- 0
  if (fit.beta) {
    Zt.wt.X <- pglmm_sptmm(Z, w.tilde * X) # Z' Wt X
    S <- pglmm_sparse_solve(L, setup, theta.col * Zt.wt.X) # M^-1 Theta Z' Wt X
    G <- mode$G
    if (reml) {
      G.inv <- solve(G)
      Xt <- X - as.matrix(Z %*% (theta.col * S))
      qi <- rowSums((Xt %*% G.inv) * Xt)
    }
  }
  dD.dw <- -0.5 * (dZ + qi) / denom^2 - 0.5 * s2 / denom # dD/dw
  # (a family can give dw as a function, computed only here)
  c.eta <- (if (is.function(current$dw)) current$dw() else current$dw) * dD.dw
  # adjoint: lambda = H^-1 J'c, with o eliminated as in pglmm_laplace_mode()
  c.scaled <- c.eta / denom
  rv <- theta.col * pglmm_sptmv(Z, c.scaled)
  if (fit.beta) {
    Sr <- as.vector(pglmm_sparse_solve(L, setup, rv))
    lambda.b <- solve(G, as.vector(crossprod(X, c.scaled)) - as.vector(crossprod(theta.col * Zt.wt.X, Sr)))
    lambda.v <- Sr - as.vector(S %*% lambda.b)
    zeta <- pglmm_spmv(Z, theta.col * lambda.v) + as.vector(X %*% lambda.b)
  } else {
    lambda.v <- as.vector(pglmm_sparse_solve(L, setup, rv))
    zeta <- pglmm_spmv(Z, theta.col * lambda.v)
  }
  lo <- if (s2 > 0) (s2 / denom) * (c.eta - w * zeta) else 0
  zeta <- zeta + lo
  u <- g + c.eta - w * zeta
  Zg <- pglmm_sptmv(Z, g)
  Zu <- pglmm_sptmv(Z, u) # sum(u * Z[, cols.k] v[cols.k]) = sum(Zu[cols.k] * v[cols.k])
  v <- current$v
  trace.dM <- sparse_trace_terms_cpp(Minv.entries, ZtWZ.values, term.i, term.j, as.numeric(theta))
  if (reml) {
    A.sym <- setup$Asym
    A.sym@x <- ZtWZ.values
    A.theta.S <- as.matrix(A.sym %*% (theta.col * S))
  }
  grad.theta <- vapply(seq_len(n.terms), function(k) {
    cols.k <- setup$cols[[k]]
    out <- sum(Zu[cols.k] * v[cols.k]) + sum(lambda.v[cols.k] * Zg[cols.k]) - 0.5 * trace.dM[k]
    if (reml) {
      E <- crossprod(Zt.wt.X[cols.k, , drop = FALSE], S[cols.k, , drop = FALSE])
      Sk <- crossprod(S[cols.k, , drop = FALSE], A.theta.S[cols.k, , drop = FALSE])
      out <- out - 0.5 * sum(G.inv * (Sk + t(Sk) - E - t(E)))
    }
    out
  }, 1)
  # the parameters of the fields (e.g. the log range), which change only Q
  # (dQ on the block of the term): with b_par = (-dQ v, 0, 0),
  #   dl/dpar = -v'dQv / 2 - lambda_v' dQ v - tr(M^-1 dQ) / 2 + d log|Q| / 2
  #             - REML tr(G^-1 S' dQ S) / 2,
  # as dM = dQ and, for REML, dG = S' dQ S (S = M^-1 Theta Z' Wt X)
  grad.field <- pglmm_field_sum_groups(fields, lapply(seq_along(free), function(i.free) {
    f <- fields[[free[i.free]]]
    field <- f$field
    cols.k <- pglmm_field_cols(f, setup)
    dQ.values <- field$dvalues(field$par)
    dlogdetQ <- field$dlogdet(field$par, f$state)
    tr.Minv.dQ <- as.vector(crossprod(f$mult * Minv$fields[[i.free]], dQ.values))
    v.k <- v[cols.k]
    lambda.k <- lambda.v[cols.k]
    vapply(seq_len(ncol(dQ.values)), function(l) {
      dQv <- as.vector(pglmm_field_dQ_mult(field, v.k, l, dQ.values))
      out <- -0.5 * sum(v.k * dQv) - sum(lambda.k * dQv) - 0.5 * tr.Minv.dQ[l] + 0.5 * dlogdetQ[l]
      if (reml) {
        S.k <- S[cols.k, , drop = FALSE]
        out <- out - 0.5 * sum(G.inv * crossprod(S.k, pglmm_field_dQ_mult(field, S.k, l, dQ.values)))
      }
      out
    }, 1)
  }))
  grad.s2 <- NULL
  if (lap$has.obs && !lap$obs.integrated) {
    o <- current$o
    grad.s2 <- if (s2 > 0) {
      0.5 * sum(o^2) / s2^2 + sum(lo * o) / s2^2 + 0.5 * sum(w.tilde^2 * (dZ + qi)) - 0.5 * sum(w.tilde)
    } else {
      NA_real_
    }
  }
  grad.phi <- NULL
  if (lap$has.disp) {
    # (one column of grad.phi and wphi for each dispersion parameter)
    dg.dphi <- if (!is.null(lap$dphi)) lap$dphi(current$eta, phi.fam)
    grad.phi <- if (is.null(dg.dphi)) {
      rep(NA_real_, lap$ndisp)
    } else {
      dg.dphi$lphi + colSums(dD.dw * as.matrix(dg.dphi$wphi)) + colSums(zeta * as.matrix(dg.dphi$gphi))
    }
    if (lap$obs.integrated) {
      grad.s2 <- grad.phi[lap$ndisp + 1L]
      grad.phi <- grad.phi[seq_len(lap$ndisp)]
    }
  }
  list(theta = grad.theta, s2 = grad.s2, beta = if (!fit.beta) as.vector(crossprod(X, u)), phi = grad.phi,
       field = grad.field)
}

# Approximate information matrix (the Hessian of minus the log-likelihood) of
# the Laplace approximation at the mode (mode, of pglmm_laplace_mode()), over
# the same parameters as pglmm_laplace_grad() (b for ML, the standard
# deviations theta, the variance s2 of 1|obs, the dispersion phi, and the
# parameters of the fields), for the steps of the optimizer. It is the average
# information of the linear mixed model of the working response z at the mode
# (Gilmour, Thompson and Cullis 1995: the mean of the observed and expected
# information, without their traces), with V = W^-1 + s2 I + Z G Z':
#   I_kl = q_k' P q_l / 2, q_k = dV_k V^-1 (z - X b),
# (P: V^-1, with b projected out when it is in the mode). V^-1 (z - X b) is the
# score g at the mode, and Q v = Theta Z'g, so that the q_k need no solve:
#   theta_k: 2 a_k, a_k = Z D_k v;  s2: g;  field: - Z Theta Q^-1 dQ v.
# With b, I_bb = X' V^-1 X and I_bk = X' V^-1 q_k. The products with V^-1 take
# one solve with M for all the columns. phi: the second derivative of the log
# density (a diagonal block).
#
# The same solve gives the derivatives of the mode in the parameters,
#   M dv = - Theta Z' Wt a + (theta_k: D_k Z'g; field: - dQ v; phi: Theta Z'
#          dg / (1 + s2 w)),
# (a: the change of eta at fixed v: a_k, g for s2, X for b), saved in
# state$path for the start of the next mode searches (pglmm_laplace_start()).
pglmm_laplace_curvature <- function(mode, sd.terms, lap, state, fit.beta, phi = 0, fields = NULL) {
  setup <- lap$pre
  X <- lap$X
  Z <- setup$Z
  p <- lap$p
  cols.X <- seq_len(p)
  n.terms <- lap$nt
  theta <- abs(unname(sd.terms[seq_len(n.terms)]))
  s2.obs <- if (lap$has.obs) unname(sd.terms[n.terms + 1])^2 else 0
  # (1|obs integrated out in the family: s2 is one of its parameters, and there is no o)
  s2 <- if (lap$obs.integrated) 0 else s2.obs
  phi.fam <- if (lap$obs.integrated) c(phi, s2.obs) else phi
  theta.col <- theta[setup$term.of.col]
  current <- mode$cur
  v <- current$v
  g <- current$g
  denom <- 1 + s2 * current$w
  w.tilde <- current$w / denom
  Zg <- pglmm_sptmv(Z, g)
  only <- function(k, x) { # x on the columns of term k, zero elsewhere
    out <- numeric(setup$q)
    out[setup$cols[[k]]] <- x[setup$cols[[k]]]
    out
  }
  # the columns a (the changes of eta at fixed v) and the other parts of the
  # right-hand sides of dv, for each parameter other than b
  a <- lapply(seq_len(n.terms), function(k) pglmm_spmv(Z, only(k, v)))
  rhs <- lapply(seq_len(n.terms), function(k) only(k, Zg))
  q.columns <- lapply(a, function(x) 2 * x)
  d.phi <- if (lap$has.disp && !is.null(lap$dphi)) lap$dphi(current$eta, phi.fam)
  if (lap$obs.integrated) {
    # (s2 changes the score at a given eta, as phi)
    g.s2 <- d.phi$gphi[, lap$ndisp + 1L]
    a <- c(a, list(numeric(lap$n)))
    rhs <- c(rhs, list(theta.col * pglmm_sptmv(Z, g.s2)))
    q.columns <- c(q.columns, list(g))
  } else if (lap$has.obs) {
    a <- c(a, list(g))
    rhs <- c(rhs, list(0))
    q.columns <- c(q.columns, list(g))
  }
  info.phi <- NULL
  if (lap$has.disp) {
    if (is.null(d.phi)) return(NULL)
    g.phi <- as.matrix(d.phi$gphi)[, seq_len(lap$ndisp), drop = FALSE]
    for (k in seq_len(lap$ndisp)) {
      h <- 1e-4 * max(abs(phi[k]), 1e-2)
      up <- lap$dphi(current$eta, replace(phi.fam, k, phi[k] + h))
      if (is.null(up)) return(NULL)
      info.phi <- c(info.phi, abs(up$lphi[k] - d.phi$lphi[k]) / h)
      a <- c(a, list(numeric(lap$n)))
      rhs <- c(rhs, list(theta.col * pglmm_sptmv(Z, g.phi[, k] / denom)))
      q.columns <- c(q.columns, list(numeric(lap$n)))
    }
  }
  directions <- pglmm_field_directions(fields, setup, v)
  if (is.null(directions)) return(NULL)
  for (k in seq_len(ncol(directions$dQv))) {
    a <- c(a, list(numeric(lap$n)))
    rhs <- c(rhs, list(-directions$dQv[, k]))
    q.columns <- c(q.columns, list(-pglmm_spmv(Z, theta.col * directions$Qi.dQv[, k])))
  }
  n.par <- length(a)
  a <- do.call(cbind, a)
  C <- cbind(X, do.call(cbind, q.columns))
  R <- theta.col * pglmm_sptmm(Z, w.tilde * cbind(C, a))
  R.C <- R[, seq_len(p + n.par), drop = FALSE]
  b.par <- do.call(cbind, lapply(rhs, function(x) if (length(x) == 1) numeric(setup$q) else x)) -
    R[, p + n.par + seq_len(n.par), drop = FALSE]
  S <- pglmm_sparse_solve(mode$L, setup, cbind(R.C, b.par))
  S.C <- S[, seq_len(p + n.par), drop = FALSE]
  d.v <- S[, p + n.par + seq_len(n.par), drop = FALSE]
  info <- crossprod(C, w.tilde * C) - crossprod(R.C, S.C)
  G <- info[cols.X, cols.X, drop = FALSE]
  cross <- info[cols.X, -cols.X, drop = FALSE]
  info.par <- info[-cols.X, -cols.X, drop = FALSE] / 2
  d.beta <- NULL
  if (fit.beta) {
    # b in the mode: its derivatives, from the Schur complement G
    rhs.b <- -crossprod(X, w.tilde * a) - crossprod(R.C[, cols.X, drop = FALSE], d.v)
    if (lap$has.disp) {
      idx.phi <- n.terms + lap$has.obs + seq_len(lap$ndisp)
      rhs.b[, idx.phi] <- rhs.b[, idx.phi] + crossprod(X, g.phi / denom)
    }
    if (lap$obs.integrated) rhs.b[, n.terms + 1L] <- rhs.b[, n.terms + 1L] + crossprod(X, g.s2)
    G.solve <- tryCatch(solve(G, cbind(rhs.b, cross)), error = function(e) NULL)
    if (is.null(G.solve)) return(NULL)
    d.beta <- G.solve[, seq_len(n.par), drop = FALSE]
    d.v <- d.v - S.C[, cols.X, drop = FALSE] %*% d.beta
    out <- info.par - crossprod(cross, G.solve[, n.par + seq_len(n.par), drop = FALSE]) / 2
  } else {
    out <- rbind(cbind(G, cross), cbind(t(cross), info.par))
    d.v <- cbind(-S.C[, cols.X, drop = FALSE], d.v)
  }
  if (lap$has.disp) {
    idx.phi <- (if (fit.beta) 0 else p) + n.terms + lap$has.obs + seq_len(lap$ndisp)
    out[cbind(idx.phi, idx.phi)] <- out[cbind(idx.phi, idx.phi)] + info.phi
  }
  d.o <- NULL
  if (s2 > 0) {
    # o = s2 g(eta): do = (- s2 w (d eta at fixed o) + g ds2 + s2 dg) / (1 + s2 w)
    d.eta <- as.matrix(Z %*% (theta.col * d.v)) + (if (fit.beta) a + X %*% d.beta else cbind(X, a))
    at.s2 <- (if (fit.beta) 0 else p) + n.terms + 1L
    d.eta[, at.s2] <- d.eta[, at.s2] - g # (a of s2 is the change of o itself)
    d.o <- -s2 * w.tilde * d.eta
    d.o[, at.s2] <- d.o[, at.s2] + g / denom
    if (lap$has.disp) d.o[, idx.phi] <- d.o[, idx.phi] + s2 * g.phi / denom
  }
  state$path <- list(fit.beta = fit.beta, theta = theta, s2 = s2.obs, phi = phi, field.par = lap$field.par,
                     beta = current$beta, v = v, o = current$o, d.v = d.v, d.beta = d.beta, d.o = d.o)
  out
}

# dQ v and Q^-1 dQ v for the precision matrix Q of a field (f: an element of
# pglmm_field_terms(), with the factorization of its Q), for its parameter l;
# NULL when they are not available
pglmm_field_direction <- function(f, v, l = 1L) {
  field <- f$field
  if (!field$type %in% c("spde", "ar1", "kron", "reduced", "pruned")) return(NULL)
  dQv <- as.vector(pglmm_field_dQ_mult(field, v, l))
  if (identical(field$type, "kron")) {
    # (Q2 x Q1)^-1 (Q2 x dQ1) v = vec(Q1^-1 dQ1 W), v = vec(W), and as well for
    # a parameter of Q2: without a solve with the other factor
    side <- which(vapply(field$par.of, function(z) l %in% z, TRUE))
    z <- field$factors[[side]]
    z$par <- field$par[field$par.of[[side]]]
    W <- matrix(v, field$factors[[1]]$n)
    if (side == 2) W <- t(W)
    out <- as.matrix(pglmm_field_solve(z, f$state[[side]], pglmm_field_dQ_mult(z, W, match(l, field$par.of[[side]]))))
    return(list(dQv = dQv, Qi.dQv = as.vector(if (side == 2) t(out) else out)))
  }
  list(dQv = dQv, Qi.dQv = as.vector(pglmm_field_solve(field, f$state, dQv)))
}

# Q^-1 B for the precision matrix Q of a field at its parameters (state: its
# factorization). For the Kronecker products of nested terms,
# (Q2 x Q1)^-1 vec(B) = vec(Q1^-1 B Q2^-1).
pglmm_field_solve <- function(field, state, B) {
  if (identical(field$type, "kron")) {
    factors <- lapply(1:2, function(side) {
      z <- field$factors[[side]]
      z$par <- field$par[field$par.of[[side]]]
      z
    })
    B <- matrix(B, factors[[1]]$n, factors[[2]]$n)
    left <- as.matrix(pglmm_field_solve(factors[[1]], state[[1]], B))
    return(t(as.matrix(pglmm_field_solve(factors[[2]], state[[2]], t(left)))))
  }
  if (identical(field$type, "reduced")) return(state$C %*% as.matrix(B))
  if (identical(field$type, "pruned")) return(field$solve(state, as.vector(B)))
  chol.Q <- if (methods::is(state, "CHMfactor")) state else Matrix::Cholesky(pglmm_field_Q(field))
  Matrix::solve(chol.Q, B, system = "A")
}

# Minimize f with nlminb(), with the gradient by finite differences (central,
# or one-sided of second order at the lower bounds). The parameters are the
# fixed effects (ML only) and the variances of the random terms: the
# log-likelihood is a smooth function of a variance at zero, with a
# derivative there that tells whether the variance should be larger. (With
# standard deviations, the log-likelihood is even in each of them, so that zero
# is always a stationary point, where a gradient-based optimizer can stop.)
# With grad (a function of x), the gradient is analytic, except for its NA
# values (computed by finite differences).
pglmm_laplace_optim <- function(f, x0, lower, control, grad = NULL, upper = Inf, info = NULL, hessian = NULL,
                                stop.near = NULL) {
  if (!is.null(stop.near)) {
    # (a check of pglmm_field_restarts(): ends at the first point for which
    # stop.near(x, f(x)) is TRUE, without its gradient)
    n.eval <- 0L
    f.checked <- function(x) {
      n.eval <<- n.eval + 1L
      value <- f(x)
      if (stop.near(x, value)) {
        signalCondition(structure(class = c("pglmm_near", "condition"),
                                  list(message = "near", call = NULL, par = x, objective = value)))
      }
      value
    }
    return(tryCatch(
      pglmm_laplace_optim(f.checked, x0, lower, control, grad, upper, info, hessian),
      pglmm_near = function(near) {
        list(par = near$par, objective = near$objective, convergence = 0L, iterations = 0L,
             evaluations = c("function" = n.eval, gradient = 0L), message = "near the solution", near = TRUE)
      }
    ))
  }
  last.x <- NULL
  last.f <- NULL
  best.x <- NULL
  best.f <- Inf
  obj.fun <- function(x) {
    if (!identical(x, last.x)) {
      last.x <<- x
      last.f <<- f(x)
      if (is.finite(last.f) && last.f < best.f) {
        best.x <<- x
        best.f <<- last.f
      }
    }
    last.f
  }
  # nlminb() can return the parameters of a rejected step with the objective of the
  # best point (seen with "singular convergence"): the best point instead. (Without
  # this, all the restarts from the solution started from the wrong point.)
  at_best <- function(fit) {
    if (!is.null(best.x) && !identical(as.numeric(fit$par), as.numeric(best.x)) &&
        !isTRUE(obj.fun(fit$par) <= best.f + 1e-9 * (abs(best.f) + 1))) {
      fit$par <- best.x
      fit$objective <- best.f
    }
    fit
  }
  gradient <- function(x) {
    grad.x <- if (is.null(grad)) rep(NA_real_, length(x)) else grad(x)
    fd.coords <- which(is.na(grad.x))
    if (!length(fd.coords)) return(grad.x)
    f0 <- obj.fun(x)
    step.size <- 1e-4 * pmax(abs(x), 0.1)
    grad.x[fd.coords] <- vapply(fd.coords, function(i) {
      x.plus <- x.minus <- x
      if (x[i] - step.size[i] < lower[i]) {
        x.plus[i] <- x[i] + step.size[i]
        x.minus[i] <- x[i] + 2 * step.size[i]
        (4 * f(x.plus) - 3 * f0 - f(x.minus)) / (2 * step.size[i])
      } else {
        x.plus[i] <- x[i] + step.size[i]
        x.minus[i] <- x[i] - step.size[i]
        (f(x.plus) - f(x.minus)) / (2 * step.size[i])
      }
    }, 1)
    grad.x
  }
  # (without info, or when it is not available at the start: the quasi-Newton
  # updates of nlminb())
  hess <- if (!is.null(hessian)) {
    list(gradient = gradient, hessian = hessian) # (that of the profiles, pglmm_profile_fun())
  } else if (!is.null(info) && !is.null(info(x0))) {
    pglmm_secant_hessian(info, gradient)
  }
  opt.fit <- stats::nlminb(x0, obj.fun, if (is.null(hess)) gradient else hess$gradient, hess$hessian, lower = lower,
                           upper = upper, control = control)
  opt.fit <- at_best(opt.fit)
  if (opt.fit$convergence != 0 && !grepl("limit", opt.fit$message)) {
    # singular or false convergence, which happens on flat or badly
    # conditioned likelihoods (e.g. with variances at zero), where the
    # function has rounding errors at the scale of the remaining
    # improvement: restart once, then accept the solution if no step along
    # the projected gradient (steps of 1e-7 to 0.1 for its largest element)
    # decreases the function by more than 1e-9 (relative)
    nlminb.fit <- at_best(stats::nlminb(opt.fit$par, obj.fun, gradient, lower = lower, upper = upper, control = control))
    nlminb.fit$evaluations <- opt.fit$evaluations + nlminb.fit$evaluations
    nlminb.fit$iterations <- opt.fit$iterations + nlminb.fit$iterations
    if (nlminb.fit$objective <= opt.fit$objective) {
      opt.fit <- nlminb.fit
    } else {
      opt.fit$evaluations <- nlminb.fit$evaluations
    }
    if (opt.fit$convergence != 0 && !grepl("limit", opt.fit$message)) {
      grad.x <- tryCatch(gradient(opt.fit$par), error = function(e) NA)
      at.lower <- opt.fit$par <= lower * (1 + 1e-8) + 1e-12 * (lower == 0)
      at.upper <- is.finite(upper) & opt.fit$par >= upper - 1e-8 * abs(upper) # (Inf - Inf: NaN)
      proj.grad <- ifelse(at.lower, pmin(grad.x, 0), ifelse(at.upper, pmax(grad.x, 0), grad.x))
      if (all(is.finite(proj.grad))) {
        f0 <- opt.fit$objective
        # (a gradient of zero up to rounding errors: at the optimum)
        better <- if (max(abs(proj.grad)) > 1e-9) {
          vapply(10^-(1:7) / max(abs(proj.grad)), function(t) {
            f(pmin(pmax(opt.fit$par - t * proj.grad, lower), upper)) < f0 - 1e-9 * (abs(f0) + 1)
          }, TRUE)
        } else {
          FALSE
        }
        if (!any(better)) {
          opt.fit$message <- paste0(opt.fit$message, "; accepted: no step along the gradient improves it")
          opt.fit$convergence <- 0L
        }
      }
    }
  }
  opt.fit
}

# The last step of an optimization (best, from pglmm_optim_corners()), for small
# variances of correlated intercepts and slopes: their covariance has the square
# root of the product of the two variances, whose derivatives go to infinity at
# zero (they depend on the ratio of the variances). On the way to zero the
# optimizer can then stop at variances of 1e-10 to 1e-3 with the other parameters
# not at their optimum (a gamma model with (1 + x | sp__): up to 0.004
# log-likelihood units too low, the intercept by 0.05 standard errors). If the
# likelihood is not lower with these variances at zero, the other parameters are
# optimized from there. Not within pglmm_optim_corners(), which skips some of its
# restarts for variances at zero: fits were then up to 2.3 units worse.
# vars: positions of the variances of correlated terms.
pglmm_finish_zeros <- function(best, f, grad, lower, upper, control, vars) {
  if (grepl("limit", best$message)) return(best)
  at.zero <- function(x) seq_along(x) %in% vars & x <= lower * (1 + 1e-8)
  tol <- 1e-9 * (abs(best$objective) + 1) # (rounding errors)
  # (the largest set of small variances that can be zero: one of 0.005 can be real)
  x <- NULL
  last <- integer(0)
  for (limit in c(1e-2, 1e-4, 1e-6)) {
    small <- vars[best$par[vars] < limit]
    if (identical(small, last)) next
    last <- small
    if (!length(small)) break
    # (all at zero already: only after a false convergence)
    if (all(at.zero(best$par)[small]) && best$message == "relative convergence (4)") break
    x.zero <- replace(best$par, small, lower[small])
    f.zero <- f(x.zero)
    best$evaluations[["function"]] <- best$evaluations[["function"]] + 1L
    if (is.finite(f.zero) && f.zero <= best$objective + tol) {
      x <- x.zero
      break
    }
  }
  if (is.null(x)) return(best)
  held <- at.zero(x)
  if (all(held)) return(best)
  full <- function(x.free) replace(x, !held, x.free)
  fit <- pglmm_laplace_optim(function(x.free) f(full(x.free)), x[!held], lower[!held], control,
                             grad = function(x.free) grad(full(x.free))[!held], upper = upper[!held])
  n.eval <- best$evaluations[["function"]] + fit$evaluations[["function"]]
  if (fit$objective <= best$objective + if (fit$convergence == 0) tol else 0) {
    best[c("objective", "convergence", "message")] <- fit[c("objective", "convergence", "message")]
    best$par <- full(fit$par)
  }
  best$evaluations[["function"]] <- n.eval
  best
}

# Upper bound of the variances (scaled, see scale.factors: those of the values
# of the terms): a standard deviation of 100 on the link scale. When all the
# presences (or counts) are in one level, the likelihood increases with the
# variance of the term towards a limit, and the restricted likelihood of the
# Laplace approximation without one: the variances went to 1e16, where
# evaluations failed. Odds ratios of exp(100) are beyond any data: such
# estimates get a warning (pglmm_laplace_warn_var()).
pglmm_laplace_var_upper <- 100^2

# Warning for random terms whose standard deviation on the link scale (sd.link,
# named) is over 10: estimates that the data do not determine
pglmm_laplace_warn_var <- function(sd.link) {
  bad <- sd.link > 10
  if (!any(bad)) return(invisible(NULL))
  phyr_warn("The estimated standard deviation of ", paste(names(sd.link)[bad], collapse = ", "),
            " is very large on the scale of the link function (",
            paste(signif(sd.link[bad], 2), collapse = ", "), "), and not determined by the data: this happens when ",
            "the response is all zeros (or all ones) in most levels of the term, e.g. when all the presences are in ",
            "one species. The log-likelihood hardly changes with it, and the fixed effects and their standard errors ",
            "depend on it. Consider removing the term or the levels without variation, or bayes = TRUE, whose ",
            "priors keep the variances finite.")
  invisible(NULL)
}

# The Hessian of pglmm_laplace_optim(): the approximate information matrix
# info(x) (pglmm_laplace_curvature(); NULL if not available: the last one)
# plus a correction E for what it leaves out (e.g. the third derivatives of the
# log density, or the covariances of the dispersion), learned from the changes
# of the gradient between iterations by symmetric rank-one updates: E is
# changed so that (info + E) s = y for the last step s and change y of the
# gradient. nlminb() asks for the gradient, then the Hessian, at each accepted
# point (a trust-region method, which takes indefinite matrices).
pglmm_secant_hessian <- function(info, gradient) {
  last <- new.env(parent = emptyenv())
  E <- 0
  list(
    gradient = function(x) {
      last$g <- gradient(x)
      last$g.x <- x
      last$g
    },
    hessian = function(x) {
      H <- info(x)
      if (is.null(H) || any(!is.finite(H))) H <- if (is.null(last$H)) diag(length(x)) else last$H
      g <- if (identical(last$g.x, x)) last$g else gradient(x)
      if (!is.null(last$x)) {
        s <- x - last$x
        r <- g - last$g.H - as.vector((H + E) %*% s)
        rs <- sum(r * s)
        if (is.finite(rs) && abs(rs) > 1e-8 * sqrt(sum(r^2) * sum(s^2))) E <<- E + tcrossprod(r) / rs
      }
      last$x <- x
      last$g.H <- g
      last$H <- H
      H + E
    }
  )
}

# The largest difference between a Hessian H from finite differences of a
# gradient and its transpose, relative to its diagonal: under 1e-3 with accurate
# gradients. An inaccurate one (e.g. a mode search stopped early) gives a wrong
# column, and wrong standard errors without a warning: when it is over 0.02,
# the differences are computed again with larger steps, on which its error has
# less weight, and H is not used if it is still over 0.2.
pglmm_hess_asymmetry <- function(H) {
  if (is.null(H)) return(Inf)
  scale <- sqrt(abs(diag(H)))
  out <- max(abs(H - t(H)) / outer(scale, scale))
  if (is.na(out)) Inf else out
}

# Hessian from central differences of the gradient g (a function of x), with
# steps h; NULL if g fails (returns NULL or non-finite values)
pglmm_num_hessian_grad <- function(g, x, h = 1e-4 * pmax(abs(x), 1)) {
  n.par <- length(x)
  hess <- function(h) {
    H <- matrix(0, n.par, n.par)
    for (i in seq_len(n.par)) {
      e <- replace(numeric(n.par), i, h[i])
      grad.plus <- g(x + e)
      grad.minus <- g(x - e)
      if (is.null(grad.plus) || is.null(grad.minus) || length(grad.plus) != n.par || length(grad.minus) != n.par ||
          any(!is.finite(c(grad.plus, grad.minus)))) {
        return(NULL)
      }
      H[, i] <- (grad.plus - grad.minus) / (2 * h[i])
    }
    H
  }
  H <- hess(h)
  if (is.null(H)) return(NULL)
  if (pglmm_hess_asymmetry(H) > 0.02) {
    H.large <- hess(10 * h)
    if (pglmm_hess_asymmetry(H.large) < pglmm_hess_asymmetry(H)) H <- H.large
    if (pglmm_hess_asymmetry(H) > 0.2) return(NULL)
  }
  (H + t(H)) / 2
}

# Covariance matrix of the fixed effects (positions cols.X) from the Hessian hess
# of -log L: the block of its inverse, or the inverse of its block (when hess
# is singular, e.g. with a parameter of the random terms that is not
# identified); NULL if neither is a covariance matrix
pglmm_laplace_bcov <- function(hess, cols.X) {
  ok <- function(V) !is.null(V) && all(is.finite(V)) && all(diag(V) > 0)
  if (is.null(hess) || any(!is.finite(hess))) return(NULL)
  V <- tryCatch(solve(hess)[cols.X, cols.X, drop = FALSE], error = function(e) NULL)
  if (!ok(V)) V <- tryCatch(solve(hess[cols.X, cols.X, drop = FALSE]), error = function(e) NULL)
  if (ok(V)) V else NULL
}

# For the covariance matrices of pglmm_laplace_hess_cov() and
# pglmm_laplace_reml_cov() with spatial terms: the parameters x of
# pglmm_laplace_ll() followed by those of the fields (fields: at the
# estimates, pglmm_field_par()), split into x without them, and lap and the
# fields for them (pglmm_laplace_fields()); NULL when Q cannot be factored
pglmm_laplace_at_fields <- function(x, lap, fields) {
  n.field <- length(pglmm_field_par(fields)$par)
  if (!n.field) return(list(x = x, lap = lap, fields = NULL))
  at.field <- length(x) - n.field + seq_len(n.field)
  updated <- tryCatch(pglmm_laplace_fields(lap, fields, unname(x[at.field])), error = function(e) NULL)
  if (is.null(updated)) return(NULL)
  list(x = x[-at.field], lap = updated$lap, fields = updated$fields)
}

# Covariance matrices of blocks of the parameters par of
# pglmm_laplace_ll() (ML: b, the standard deviations, phi; REML: without b),
# from the Hessian of -log L over the parameters at the positions keep (the
# others fixed at par): one matrix (or NULL) for each element of `blocks`
# (positions in par, all in keep). The Hessian is from central differences
# of the analytic gradient, or of log L when the gradient is not available
# or too inaccurate (e.g. no derivatives in phi, or badly scaled parameters).
pglmm_laplace_hess_cov <- function(lap, state, par, keep, blocks, REML = FALSE, fields = list(), unit = 1) {
  fit.beta <- REML
  q <- lap$nt + lap$has.obs
  fam.at <- function(x1) {
    x <- par
    x[keep] <- x1
    at <- pglmm_laplace_at_fields(x, lap, fields)
    if (is.null(at)) return(Inf)
    -pglmm_laplace_ll(at$x, at$lap, state, REML, fit.beta)
  }
  grad.fun <- function(x1) {
    x <- par
    x[keep] <- x1
    at <- pglmm_laplace_at_fields(x, lap, fields)
    if (is.null(at)) return(NULL)
    cache <- new.env(parent = emptyenv())
    pglmm_laplace_ll(at$x, at$lap, state, REML, fit.beta, keep = cache)
    if (is.null(cache$md)) return(NULL)
    grad.list <- tryCatch(pglmm_laplace_grad(cache$md, cache$ss, at$lap, REML, fit.beta, phi = cache$phi,
                                             fields = at$fields),
                   error = function(e) NULL)
    if (is.null(grad.list)) return(NULL)
    -c(if (!fit.beta) grad.list$beta, grad.list$theta, if (lap$has.obs) 2 * cache$ss[q] * grad.list$s2,
       if (lap$has.disp) grad.list$phi, grad.list$field)[keep]
  }
  block.idx <- lapply(blocks, function(b) match(b, keep))
  h <- 1e-4 * pmax(abs(par), unit)[keep]
  hess <- pglmm_num_hessian_grad(grad.fun, par[keep], h)
  out <- lapply(block.idx, function(i) pglmm_laplace_bcov(hess, i))
  if (is.null(out[[1]])) {
    hess <- pglmm_num_hessian(fam.at, par[keep], h)
    out <- lapply(block.idx, function(i) pglmm_laplace_bcov(hess, i))
  }
  out
}

# For REML fits (b in the mode): the covariance matrix V of the parameters psi
# = par[keep] (standard deviations and dispersion, see pglmm_laplace_ll()),
# the inverse of the Hessian of minus the restricted log-likelihood, and J = d
# b / d psi, the derivatives of the fixed effects at the mode, both from
# central differences of the analytic gradient and of the mode, with steps h;
# NULL when the gradient is not available or V is not a covariance matrix
pglmm_laplace_reml_cov <- function(lap, state, par, keep, fields = list(), unit = 1) {
  h <- 1e-4 * pmax(abs(par), unit)[keep]
  q <- lap$nt + lap$has.obs
  grad.at <- function(x1) {
    x <- par
    x[keep] <- x1
    at <- pglmm_laplace_at_fields(x, lap, fields)
    if (is.null(at)) return(NULL)
    cache <- new.env(parent = emptyenv())
    pglmm_laplace_ll(at$x, at$lap, state, REML = TRUE, fit.beta = TRUE, keep = cache)
    if (is.null(cache$md)) return(NULL)
    grad.list <- tryCatch(pglmm_laplace_grad(cache$md, cache$ss, at$lap, REML = TRUE, fit.beta = TRUE, phi = cache$phi,
                                             fields = at$fields),
                   error = function(e) NULL)
    if (is.null(grad.list) || is.null(cache$md$cur$beta)) return(NULL)
    grad.fun <- -c(grad.list$theta, if (lap$has.obs) 2 * cache$ss[q] * grad.list$s2, if (lap$has.disp) grad.list$phi,
                   grad.list$field)[keep]
    if (length(grad.fun) != length(keep) || any(!is.finite(grad.fun))) return(NULL)
    list(g = grad.fun, b = cache$md$cur$beta)
  }
  n.par <- length(keep)
  x0 <- par[keep]
  derivatives <- function(h) {
    H <- matrix(0, n.par, n.par)
    J <- matrix(0, lap$p, n.par)
    for (i in seq_len(n.par)) {
      e <- replace(numeric(n.par), i, h[i])
      grad.plus <- grad.at(x0 + e)
      grad.minus <- grad.at(x0 - e)
      if (is.null(grad.plus) || is.null(grad.minus)) return(NULL)
      H[, i] <- (grad.plus$g - grad.minus$g) / (2 * h[i])
      J[, i] <- (grad.plus$b - grad.minus$b) / (2 * h[i])
    }
    list(H = H, J = J)
  }
  d <- derivatives(h)
  if (is.null(d)) return(NULL)
  if (pglmm_hess_asymmetry(d$H) > 0.02) {
    d.large <- derivatives(10 * h)
    if (pglmm_hess_asymmetry(d.large$H) < pglmm_hess_asymmetry(d$H)) d <- d.large
    if (pglmm_hess_asymmetry(d$H) > 0.2) return(NULL)
  }
  H <- d$H
  J <- d$J
  V <- tryCatch(solve((H + t(H)) / 2), error = function(e) NULL)
  if (is.null(V) || any(!is.finite(V)) || any(diag(V) <= 0)) return(NULL)
  list(V = V, J = J)
}

# Hessian of f at x by central differences, with steps h
pglmm_num_hessian <- function(f, x, h = 1e-4 * pmax(abs(x), 1)) {
  n.par <- length(x)
  H <- matrix(0, n.par, n.par)
  f0 <- f(x)
  fe <- function(i, j, si, sj) {
    y <- x
    y[i] <- y[i] + si * h[i]
    y[j] <- y[j] + sj * h[j]
    f(y)
  }
  for (i in seq_len(n.par)) {
    H[i, i] <- (fe(i, i, 1, 0) - 2 * f0 + fe(i, i, -1, 0)) / h[i]^2
    for (j in seq_len(i - 1)) {
      H[i, j] <- H[j, i] <- (fe(i, j, 1, 1) - fe(i, j, 1, -1) - fe(i, j, -1, 1) +
        fe(i, j, -1, -1)) / (4 * h[i] * h[j])
    }
  }
  H
}

# Fit a pglmm of a family of pglmm_laplace_families with the Laplace
# approximation. The variances of the random terms (and the dispersion phi of
# families that have one) are first estimated with b in the mode (as
# lme4::glmer() with nAGQ = 0; with REML = TRUE, b is integrated out and this
# is the final fit), then, for ML, b and the variances are estimated jointly
# (as glmer() with nAGQ = 1, and glmmTMB), with nlminb() and analytic gradients
# (also for phi, if the family gives its derivatives in phi; finite
# differences otherwise). The starting values are from glm() (for
# negative binomial models, MASS::glm.nb()); see pglmm_family_spec().
pglmm_engine_laplace <- function(model) {
  data <- model$data
  B.init <- model$B.init
  reltol <- pglmm_default_reltol("laplace", model)
  model.data <- pglmm_glmm_data(model$formula, data, model$family, model$add.obs.re, re.list = !is.null(model$re.terms),
                        re.parsed = model$re.parsed)
  formula.nobars <- model.data$formula.nobars
  data <- model.data$data
  X <- model.data$X
  Y <- model.data$Y
  size <- model.data$size
  has.obs <- model.data$has.obs
  n <- nrow(X)
  p <- ncol(X)

  model.terms <- pglmm_sparse_model_terms(model$formula, data, model$cov_ranef, model$standardize_cov,
                                          model$repulsion, model$phylo_only,
                                 model$re.terms, model$re.parsed, lazy = TRUE)
  terms <- pglmm_cor_terms(model.terms$terms, model)
  n.terms <- length(terms)
  nested <- model.terms$nested
  # (terms estimated with less random effects, see pglmm_reduce())
  model.setup <- pglmm_reduce(terms, function(z, factor = TRUE) pglmm_sparse_setup(X, NULL, z, weights = TRUE, factor = factor))
  reduced <- model.setup$reduced
  terms <- model.setup$terms
  # (the setup of the estimation)
  setup <- if (is.null(reduced)) model.setup$setup else reduced$setup
  q <- n.terms + has.obs
  offset <- model.data$offset # offset() terms of the formula (NULL if none)
  # the model matrix of the zero inflation (ziformula with covariates; NULL for
  # a constant zi)
  zi.design <- if (!is.null(model$ziformula)) pglmm_zi_design(model$ziformula, data)
  # its coefficients are estimated for the model matrix centred and scaled (as
  # b, see pglmm_laplace_fit()), then transformed back: with covariates that
  # have a large mean (e.g. years), the numerical Hessian is otherwise too
  # inaccurate for their standard errors
  zi.scaling <- if (!is.null(zi.design)) pglmm_x_cond(zi.design$X)
  zi.X <- if (!is.null(zi.design)) zi.design$X %*% zi.scaling$A
  if (!is.null(zi.design) && any(zi.design$offset != 0)) attr(zi.X, "zi.offset") <- zi.design$offset
  lap <- pglmm_laplace_prep(setup, X, Y, size, model$family, has.obs, offset, wt = model.data$wt, Zz = zi.X)
  spec <- lap$spec
  spec$check(Y, size)
  if (!is.null(spec$cuts)) pglmm_ordbeta_inform(spec$cuts)
  has.disp <- lap$has.disp # e.g. the dispersion of negative binomial models
  n.disp <- lap$ndisp
  idx.var <- seq_len(q)

  if (!is.null(B.init) && length(B.init) != p) {
    phyr_warn("B.init not correct length, so computed B.init using glm()")
    B.init <- NULL
  }
  # starting values of b and of the dispersion phi (if any)
  start <- spec$start(formula.nobars, data, X, Y, size, offset)
  phi.init <- start$phi
  if (!is.null(zi.design)) {
    # the coefficients of the ziformula instead of the odds of zero inflation:
    # zi = 0.1 for all observations
    zi.init <- stats::lm.fit(zi.X, rep(stats::qlogis(0.1), n))$coefficients
    phi.init <- c(phi.init[-length(phi.init)], ifelse(is.na(zi.init), 0, zi.init))
  }
  if (is.null(B.init)) B.init <- start$B
  B.init <- matrix(as.numeric(B.init), ncol = 1)
  # The variances are optimized multiplied by the scale factors of their terms
  # (the mean diagonal of the standardized covariance matrices), i.e. as the
  # variances of an average level: with a covariance matrix standardized to a
  # determinant of one, the variance of a phylogenetic term can be orders of
  # magnitude smaller than the other parameters for large phylogenies, which
  # makes the finite-difference gradients and nlminb() unreliable. The default
  # starting values are 0.25 on this scale; s2.init is on the scale of the
  # standardized matrices.
  scale.factors <- c(pglmm_sparse_sf(terms), if (has.obs) 1)
  # the scaled variances, then the dispersion phi (if any)
  var.init <- c(if (is.null(model$s2.init)) rep(0.25, q) else pglmm_s2_init(model$s2.init, q) * scale.factors, phi.init)
  # lower bounds: pglmm_var_lb for the variances (d/dv is computed analytically
  # down to it), and that of the family for the dispersion (zero for negative
  # binomial models: the poisson model)
  lower <- c(rep(pglmm_var_lb, q), if (has.disp) lap$disp.lower)
  var.init <- pmax(var.init, lower)
  # spatial terms (fields): their parameters (e.g. the range) are estimated
  # with the variances (pglmm_laplace_fit())
  fields <- pglmm_field_terms(setup, if (is.null(reduced)) terms else reduced$terms)
  fit <- tryCatch(
    pglmm_laplace_fit(lap, scale.factors, pglmm_sparse_pairs(terms), var.init, B.init, model$REML, reltol,
                      model$maxit, model$verbose, fields = fields),
    error = function(e) {
      if (!grepl("NA/NaN|singular", conditionMessage(e))) stop(e)
      phyr_abort("The model could not be fitted: the log-likelihood or the fixed effects could not be computed near the ",
                 "estimates (", conditionMessage(e), "). ",
                 if (nzchar(at.bound <- pglmm_extreme_levels_msg(formula.nobars, data, model$family))) {
                   at.bound
                 } else if (pglmm_trials_family(model$family)) {
                   paste0("With binomial data, this can happen with complete separation: a predictor ",
                          "(or a combination of them) predicts the response perfectly (glm() then ",
                          "warns that fitted probabilities are numerically 0 or 1). ")
                 },
                 "Check the fixed effects, try other starting values (s2.init), or simplify the model.")
    }
  )
  B <- fit$B
  B.cov <- fit$B.cov
  sd.terms <- fit$ss
  if (length(fields)) {
    setup <- fit$setup
    fields <- fit$fields
    pglmm_field_warn_bound(fit$field.par, pglmm_field_par(fields))
  }
  if (!is.null(reduced)) {
    # the parts of the setup of the fit, and the random effects of all its
    # nodes (the linear predictor is the same)
    setup <- pglmm_setup_parts(X, terms, fields, weights = TRUE)
    fit$md$cur$v <- pglmm_field_expand(fit$md$cur$v, reduced$setup, setup, fields, reduced$terms)
  }
  phi <- fit$phi
  mode <- fit$md
  LL <- fit$LL
  convcode <- fit$convcode
  message.opt <- fit$message.opt
  n.eval <- fit$n.eval
  sd.terms <- abs(sd.terms)
  if (convcode != 0) {
    phyr_warn("The optimizer (nlminb) did not converge: ", message.opt,
              ". Estimates may be unreliable. Consider increasing maxit.")
  }
  # beta and ordered beta models: with few values strictly between 0 and 1, the random effects
  # can fit them exactly, and the likelihood increases without limit with phi
  few.inside <- model$family %in% c("beta", "ordbeta") && phi[1] < 1e-6
  if (few.inside) {
    phyr_warn("The precision phi of the beta distribution is at the limit of its range (", signif(1 / phi[1], 2),
              "): the model fits the ", sum(lap$Y > 0 & lap$Y < 1), " values between 0 and 1 almost exactly, and the ",
              "estimates are not reliable. Use fewer random terms or fixed effects",
              if (model$family == "ordbeta") ", or model the presence only (family = \"binomial\")", ".")
  }
  if (!mode$conv && !few.inside) {
    phyr_warn("The search for the mode of the random effects did not converge.")
  }
  B <- matrix(B, ncol = 1, dimnames = list(colnames(X), NULL))
  dimnames(B.cov) <- list(colnames(X), colnames(X))
  # (negative variances, with a covariance matrix that is not positive
  # definite: NaN, with the warning below)
  B.se <- as.matrix(suppressWarnings(sqrt(diag(B.cov))))
  B.zscore <- B / B.se
  pglmm_laplace_warn_var(stats::setNames(sd.terms * sqrt(scale.factors),
                                         c(names(terms), if (has.obs) "1|obs")))
  # fixed effects that the data do not determine: standard errors that are
  # not available or huge (e.g. 1e12 with complete separation, which gave no
  # warning)
  bad <- !is.finite(B.se[, 1]) | B.se[, 1] > 1e4 * (1 + abs(B[, 1]))
  # (first the breakdown of the approximation, which can also make them not available)
  if (pglmm_laplace_warn_ratio(fit$var.ratio, model$family)) {
    bad[] <- FALSE
  } else if (any(bad)) {
    phyr_warn("The standard errors of the fixed effects ", paste(rownames(B)[bad], collapse = ", "),
              " are huge or not available: the data may not determine them, e.g. with ",
              "complete separation (a predictor, or a combination of them, predicts a ",
              "response at its bound perfectly, as all zeros above a value of a covariate). ",
              pglmm_extreme_levels_msg(formula.nobars, data, model$family),
              "Check the data and the fixed effects, or simplify the model.")
  } else if (any(abs(B[, 1]) > 10 | B.se[, 1] > 10) &&
             nzchar(at.bound <- pglmm_extreme_levels_msg(formula.nobars, data, model$family))) {
    # (the optimizer can also stop at a large finite value, e.g. -37 with a standard error
    # of 200, where the likelihood is flat)
    phyr_warn("Some estimates of the fixed effects have no meaning: they only show where the optimizer stopped. ", at.bound)
  }

  if (!isTRUE(fit$var.ratio > pglmm_var_ratio_max)) pglmm_laplace_warn_degenerate(X, B.se[, 1], mode$cur$w)

  current <- mode$cur
  # working residuals, as for PQL (without the offset, and without 1|obs when it is
  # integrated out in the family)
  H <- unname(current$eta - as.vector(X %*% B) - lap$offset + current$g / current$w)
  if (lap$obs.integrated) current <- pglmm_laplace_obs_mode(current, unname(sd.terms[q])^2, model.data$wt)
  theta <- unname(sd.terms[seq_len(n.terms)])
  u <- unname(theta[setup$term.of.col] * current$v)
  u.obs <- if (has.obs) unname(current$o)
  mu <- unname(spec$linkinv(current$eta))
  w <- unname(current$w)

  names(sd.terms) <- c(names(terms), if (has.obs) "1|obs")
  s2 <- sd.terms^2
  i.nested <- c(which(nested), if (has.obs) q)
  s2n <- if (length(i.nested)) s2[i.nested] else NULL
  s2r <- if (any(!nested)) s2[which(!nested)] else NULL
  k <- p + q + n.disp + length(fit$field.par)

  # (random.effects lists are stored as given, by pglmm_fit())
  random.effects <- pglmm_sparse_re_store(terms, data, model.terms, model$re.terms, has.obs)

  results <- list(
    formula = formula.nobars, data = data, family = model$family, random.effects = random.effects,
    B = B, B.se = B.se, B.cov = B.cov, B.cov.scaled = fit$B.cov.scaled, B.zscore = B.zscore,
    B.pvalue = 2 * pnorm(abs(B.zscore), lower.tail = FALSE),
    ss = sd.terms, s2n = s2n, s2r = s2r, s2resid = NULL,
    scale_factors = pglmm_sparse_scale_factors(terms, model.terms, has.obs),
    logLik = LL, df = k, AIC = -2 * LL + 2 * k, BIC = -2 * LL + k * log(n),
    REML = model$REML, bayes = FALSE, method = "Laplace",
    s2.init = unname(var.init[idx.var] / scale.factors), B.init = B.init,
    Y = Y, size = size, X = X, offset = offset, prior.weights = model.data$prior.weights,
    H = matrix(H, ncol = 1), mu = matrix(mu, ncol = 1, dimnames = list(seq_len(n), NULL)),
    eta = unname(as.vector(current$eta)),
    nested = list(), Zt = NULL, St = NULL,
    convcode = convcode, niter = n.eval,
    sparse = list(
      pre = pglmm_sparse_keep(setup, terms, X, fields, weights = TRUE), u = u, u.obs = u.obs, theta = theta, has.obs = has.obs, w = w,
      formula.order = model.terms$formula.order,
      # for refits to new responses (pglmm_refitter())
      sf = scale.factors, pairs = pglmm_sparse_pairs(terms), phi = if (has.disp) phi,
      control = list(reltol = reltol, maxit = model$maxit),
      terms = pglmm_sparse_keep_terms(terms),
      fields = if (length(fields)) pglmm_field_keep(fields, !is.null(reduced)),
      reduced = !is.null(reduced) # (pglmm_field_restore_reduced())
    ),
    # spatial terms: their ranges (estimated or fixed), and the parameters
    # estimated (see pglmm_engine_sparse_gaussian())
    spatial = if (length(fields)) pglmm_field_summary(fields, fit$field.par),
    par.cov = fit$par.cov,
    cov_ranef_updated = model.terms$cov_ranef_updated
  )
  # the dispersion parameter, as reported by the family (e.g. theta = 1 / phi
  # of negative binomial models, Inf for phi = 0)
  if (has.disp && is.null(zi.design)) {
    results <- append(results, setNames(as.list(spec$disp$value(phi)), spec$disp$name),
                      after = match("s2resid", names(results)))
  } else if (has.disp) {
    # with a ziformula: theta (negative binomial), the probability of zero
    # inflation of each observation, the coefficients of the ziformula (logit
    # scale) and their covariance matrix, and what predict() needs for newdata
    idx.zi <- n.disp - lap$nzi + seq_len(lap$nzi)
    zi.coef <- stats::setNames(as.vector(zi.scaling$A %*% phi[idx.zi]), colnames(zi.design$X))
    zi.cov <- if (is.null(fit$zi.cov)) matrix(NA_real_, lap$nzi, lap$nzi) else zi.scaling$A %*% fit$zi.cov %*% t(zi.scaling$A)
    dimnames(zi.cov) <- list(names(zi.coef), names(zi.coef))
    zi <- list(
      zi = unname(stats::plogis(as.vector(zi.design$X %*% zi.coef) + zi.design$offset)), zi.coef = zi.coef,
      zi.cov = zi.cov, zi.se = sqrt(diag(zi.cov)), ziformula = model$ziformula,
      zi.terms = zi.design$terms, zi.xlevels = zi.design$xlevels, zi.contrasts = zi.design$contrasts
    )
    zi.weights <- if (is.null(model.data$prior.weights) || pglmm_trials_family(model$family)) 1 else model.data$prior.weights
    if (any(bad.zi <- pglmm_zi_se_impossible(zi.design$X, zi$zi, zi$zi.se, zi.weights))) {
      phyr_warn("The standard errors of the coefficients of ziformula (", paste(names(zi.coef)[bad.zi], collapse = ", "),
                ") are smaller than possible: the fit is not reliable, e.g. at a degenerate solution, where the Laplace ",
                "approximation breaks down. Simplify the random terms (e.g. without repulsion) or ziformula.")
    }
    # (for refits and profiles: the model matrix of the estimated coefficients,
    # with phi)
    results$sparse$Zz <- zi.X
    if (length(phi) > lap$nzi) zi <- c(list(theta = 1 / phi[1]), zi)
    results <- append(results, zi, after = match("s2resid", names(results)))
  }
  # the covariance of the fixed effects and the coefficients of zero
  # inflation (logit scale: those of the ziformula, or for a constant zi,
  # logit(zi) = log(odds)), see pglmm_zi_joint()
  W.zi <- fit$par.cov$W.zi
  if (!is.null(fit$zi.Bcov)) {
    if (lap$nzi) {
      if (!is.null(W.zi)) results$par.cov$W.zi <- W.zi %*% t(zi.scaling$A)
      results$zi.Bcov <- fit$zi.Bcov %*% t(zi.scaling$A)
      if (!is.null(results$B.cov.scaled)) results$B.cov.scaled$zi <- results$B.cov.scaled$zi %*% t(zi.scaling$A)
    } else if (!is.null(spec$cuts)) {
      # (ordered beta models: the cutpoints estimated, see pglmm_cut_joint())
      J <- spec$cut.jacobian(phi)
      results$cut.Bcov <- fit$zi.Bcov %*% t(J)
      if (!is.null(W.zi)) results$par.cov$W.zi <- W.zi %*% t(J)
      if (!is.null(results$B.cov.scaled)) results$B.cov.scaled$zi <- results$B.cov.scaled$zi %*% t(J)
      results$cut.cov <- J %*% fit$zi.var %*% t(J)
      cut.names <- c("cutzero", "cutone")[spec$cuts]
      dimnames(results$cut.cov) <- list(cut.names, cut.names)
      colnames(results$cut.Bcov) <- cut.names
    } else {
      odds <- phi[which(spec$disp$name == "zi")]
      results$zi.Bcov <- fit$zi.Bcov / odds
      if (!is.null(W.zi)) results$par.cov$W.zi <- W.zi / odds
      if (!is.null(results$B.cov.scaled)) results$B.cov.scaled$zi <- results$B.cov.scaled$zi / odds
      results$zi.logit.var <- unname(fit$zi.var[1, 1] / odds^2)
    }
  }
  results <- new_communityPGLMM(results, "laplace")
  results
}

# Maximization of the Laplace approximation of the log-likelihood, from lap
# (pglmm_laplace_prep()), the scale factors scale.factors of the variances (terms, then
# 1|obs if any), the pairs of terms (pglmm_sparse_pairs()), the starting
# values var.init (the scaled variances, then the dispersion phi, if any, within
# their lower bounds) and B.init (the fixed effects). With cov = FALSE, the
# covariance matrix of b (numerical Hessian of ML fits) is not computed
# (B.cov = NULL). Used by pglmm_engine_laplace() and pglmm_refitter().
pglmm_laplace_fit <- function(lap, scale.factors, pairs, var.init, B.init, REML = TRUE, reltol = 1e-10, maxit = 500,
                              verbose = FALSE, cov = TRUE, fields = list()) {
  # spatial terms (fields, pglmm_field_terms()): their parameters (e.g. the
  # log range) are estimated with the variances, after them (and the
  # dispersion) in the parameters of nlminb(); lap is updated for them
  # (pglmm_laplace_fields()). The covariance matrix of b includes their
  # uncertainty (as that of the variances).
  field.par <- pglmm_field_par(fields)
  n.field <- length(field.par$par)
  if (length(fields)) {
    updated <- pglmm_laplace_fields(lap, fields)
    lap <- updated$lap
    fields <- updated$fields
  }
  set.fields <- function(par.field) {
    if (!n.field || identical(par.field, unname(pglmm_field_par(fields)$par))) return(invisible())
    updated <- pglmm_laplace_fields(lap, fields, par.field)
    lap <<- updated$lap
    fields <<- updated$fields
  }
  setup <- lap$pre
  n <- lap$n
  p <- lap$p
  cols.X <- seq_len(p)
  n.terms <- lap$nt
  has.obs <- lap$has.obs
  q <- n.terms + has.obs
  idx.var <- seq_len(q)
  has.disp <- lap$has.disp
  n.disp <- lap$ndisp
  idx.disp <- seq_len(n.disp)
  # the dispersions with a lower bound above zero (Gamma and beta models):
  # when a random term can take all the residual variation, the likelihood can
  # have an optimum at a dispersion of zero and another one inside, which the
  # optimizer checks as for the variances at zero (up to 0.11 log-likelihood
  # units better in simulated Gamma models with (1|sp@year__))
  disp.check <- if (has.disp) which(lap$disp.lower > 0) else integer(0)
  # positions of the coefficients of the ziformula (if any) in phi, and their
  # covariance matrix (NULL without them)
  nzi.at <- n.disp - lap$nzi + seq_len(lap$nzi)
  zi.cov <- NULL
  # the parameters of zero inflation in phi (the coefficients of the
  # ziformula, or the odds of a constant zi), their covariance matrix with
  # the fixed effects (zi.Bcov: the uncertainty of predictions of the mean of
  # the response, (1 - zi) mu, includes that of zi), and for a constant zi,
  # the variance of its odds (zi.var)
  # (and the same for the cutpoints of ordered beta models, after 1 / phi)
  zi.at <- if (lap$nzi) {
    nzi.at
  } else if (!is.null(lap$spec$cuts)) {
    1L + seq_len(sum(lap$spec$cuts))
  } else if (has.disp) {
    which(lap$spec$disp$name == "zi")
  } else {
    integer(0)
  }
  zi.Bcov <- NULL
  zi.var <- NULL
  par.cov <- NULL
  lower <- c(rep(pglmm_var_lb, q), if (has.disp) lap$disp.lower)
  # the fixed effects are estimated for X centred and scaled (pglmm_x_cond()),
  # then transformed back: with covariates that have a large mean, the
  # Hessian in b (and its finite differences) is otherwise badly conditioned
  x.scaling <- pglmm_x_cond(lap$X)
  lap$X <- lap$X %*% x.scaling$A
  B.init <- solve(x.scaling$A, as.vector(B.init))
  state <- pglmm_laplace_state(B.init, lap)
  n.par <- length(var.init)
  nlminb.control <- list(rel.tol = reltol, eval.max = maxit, iter.max = maxit)
  n.eval <- 0
  last.eval <- new.env(parent = emptyenv()) # the mode at the last evaluation, for the gradient
  # minus the log-likelihood, for the scaled variances (and b for ML) in par
  objective <- function(par, REML, fit.beta) {
    n.eval <<- n.eval + 1
    if (n.field) {
      at.field <- length(par) - n.field + seq_len(n.field)
      ok <- tryCatch({
        set.fields(unname(par[at.field]))
        TRUE
      }, error = function(e) FALSE)
      if (!ok) return(Inf)
      par.all <- par
      par <- par[-at.field]
    }
    x <- par
    idx.var.par <- (if (fit.beta) 0 else p) + idx.var
    x[idx.var.par] <- sqrt(pmax(x[idx.var.par], 0) / scale.factors)
    ll <- pglmm_laplace_ll(x, lap, state, REML, fit.beta, keep = last.eval)
    last.eval$par <- if (n.field) par.all else par
    last.eval$fields <- fields
    if (verbose) show(c(ll, x, if (n.field) par.all[at.field]))
    if (is.finite(ll)) -ll else Inf
  }
  # its analytic gradient (pglmm_laplace_grad()); NA (finite differences) for
  # the dispersion phi when the family has no derivatives in phi
  gradient <- function(par, REML, fit.beta) {
    if (!identical(last.eval$par, par)) objective(par, REML, fit.beta)
    out <- rep(NA_real_, length(par))
    if (is.null(last.eval$md)) return(out)
    grad.list <- tryCatch(pglmm_laplace_grad(last.eval$md, last.eval$ss, lap, REML, fit.beta, phi = last.eval$phi,
                                             fields = last.eval$fields),
                   error = function(e) NULL)
    if (is.null(grad.list)) return(out)
    offset.par <- if (fit.beta) 0 else p
    if (!fit.beta) out[cols.X] <- -grad.list$beta
    term.idx <- seq_len(n.terms)
    grad.theta <- -grad.list$theta / (2 * last.eval$ss[term.idx] * scale.factors[term.idx])
    out[offset.par + term.idx] <- grad.theta
    if (has.obs) out[offset.par + q] <- -grad.list$s2
    if (has.disp && !is.null(grad.list$phi)) out[offset.par + q + idx.disp] <- -grad.list$phi
    if (n.field) out[length(par) - n.field + seq_len(n.field)] <- -grad.list$field
    out[!is.finite(out)] <- NA
    out
  }
  # its approximate Hessian (pglmm_laplace_curvature()), for the scaled
  # variances: d theta / d v = 1 / (2 theta sf)
  information <- function(par, fit.beta) {
    if (!identical(last.eval$par, par)) objective(par, REML && fit.beta, fit.beta)
    if (is.null(last.eval$md)) return(NULL)
    H <- tryCatch(pglmm_laplace_curvature(last.eval$md, last.eval$ss, lap, state, fit.beta, phi = last.eval$phi,
                                          fields = last.eval$fields),
                  error = function(e) NULL)
    if (is.null(H)) return(NULL)
    H <- pglmm_field_info_floor(H, n.field)
    chain <- rep(1, length(par))
    term.idx <- seq_len(n.terms)
    chain[(if (fit.beta) 0 else p) + term.idx] <- 1 / (2 * last.eval$ss[term.idx] * scale.factors[term.idx])
    H * tcrossprod(chain)
  }
  # (the parameters of the fields after the variances and the dispersion)
  var.init <- c(var.init, field.par$par)
  n.par <- length(var.init)
  # (larger when a fit starts from larger variances: that of the intercepts of correlated
  # slopes at x = 0, far from the data, see pglmm_cor_fit(), or those of s2.init)
  upper <- c(pmax(pglmm_laplace_var_upper, 100 * var.init[idx.var]), rep(Inf, length(lower) - q), field.par$upper)
  lower <- c(lower, field.par$lower)
  at.field <- n.par - n.field + seq_len(n.field)
  # (each evaluation of models with fields also factors their Q: the
  # variances at zero are checked with screened starting values, see
  # pglmm_optim_corners())
  zero.screen.of <- function(f, lo, up) if (n.field) function(x) f(pmin(pmax(x, lo), up))

  # variances, with b in the mode (for ML, only the starting point of the
  # joint estimation: a lower tolerance is enough)
  ctrl1 <- nlminb.control
  if (!REML) ctrl1$rel.tol <- max(reltol, 1e-6)
  # with restarts from the corners of phylogenetic terms and their partners
  # (pglmm_optim_corners())
  corner.fit <- pglmm_optim_corners(function(x, iter.max = maxit, stop.near = NULL) {
    # (the short runs that screen the restarts need less accurate modes)
    if (iter.max <= 10) state$tol <- 1e-12
    on.exit(state$tol <- NULL)
    pglmm_laplace_optim(function(par) objective(par, REML, TRUE), pmin(pmax(x, lower), upper), lower,
                        modifyList(ctrl1, list(iter.max = iter.max)),
                        grad = function(par) gradient(par, REML, TRUE), upper = upper,
                        info = function(par) information(par, TRUE), stop.near = stop.near)
  }, var.init, pairs, var.idx = idx.var, disp.idx = q + disp.check,
  zero.screen = zero.screen.of(function(par) objective(par, REML, TRUE), lower, upper),
  field.vars = pglmm_field_vars(fields, n.par - n.field))
  cor.vars <- unlist(lapply(Filter(function(v) v$all, pglmm_field_vars(fields, 0L)), `[[`, "vars"))
  if (REML && length(cor.vars)) {
    corner.fit <- pglmm_finish_zeros(corner.fit, function(par) objective(par, TRUE, TRUE), function(par) gradient(par, TRUE, TRUE),
                                     lower, upper, ctrl1, cor.vars)
  }
  set.fields(unname(corner.fit$par[at.field]))
  convcode <- corner.fit$convergence
  message.opt <- corner.fit$message
  # the estimated parameters of the fields and those not at their bounds,
  # for the covariance matrix of b (field.est is updated for ML fits below)
  # (nor those of fields whose variances, var.scaled, are all at zero, on
  # which the likelihood does not depend: they made the Hessian singular, and
  # the covariance matrix of b that given the variances)
  field.at <- function(var.scaled) {
    est <- unname(pglmm_field_par(fields)$par)
    used <- vapply(pglmm_field_vars(fields, 0L), function(f) {
      pglmm_field_defined(f, sqrt(var.scaled) > 1e-4)
    }, TRUE)
    list(est = est, keep = which(est > field.par$lower + 1e-3 & est < field.par$upper - 1e-3 & used))
  }
  field.est <- field.at(corner.fit$par[idx.var])$est
  field.keep <- field.at(corner.fit$par[idx.var])$keep
  # (the scale of each parameter, for the steps of the differences of the
  # covariance matrix of b: the standard deviations of random slopes are small
  # with covariates in large units)
  par.unit <- c(1 / sqrt(scale.factors), rep(1, n.disp + n.field))
  if (REML) {
    sd.terms <- sqrt(pglmm_var_snap(corner.fit$par[idx.var]) / scale.factors)
    phi <- if (has.disp) unname(pmax(corner.fit$par[q + idx.disp], lap$disp.lower)) else 0
    mode <- pglmm_laplace_mode_final(NULL, sd.terms, lap, state, fit.beta = TRUE, phi = phi)
    B <- mode$cur$beta
    B.cov <- solve(mode$G)
    LL <- pglmm_laplace_ll(c(sd.terms, if (has.disp) phi), lap, state, REML = TRUE)
    if (cov) {
      # G^-1 is the covariance matrix of b given the standard deviations and
      # the dispersion psi; their uncertainty adds J V J' (as the REML fits of
      # glmmTMB, from the joint precision of TMB), with V the inverse of the
      # Hessian of minus the restricted log-likelihood over psi and J = d b / d
      # psi (b at the mode): for zero-inflated models, whose probability of
      # zero inflation is correlated with the intercept, the standard errors
      # were 3 to 4% too small. The standard deviations at (nearly) zero, and
      # a dispersion at (nearly) its lower bound, are left out, as for ML.
      # (The covariance matrix of the coefficients of the ziformula is the
      # block of V.)
      # (with spatial terms, the parameters of the fields are included,
      # after phi, except those at their bounds: their uncertainty adds to
      # that of b, by 1 to 3% of the standard errors of the intercept and
      # of spatially structured covariates in our simulations, as in sdmTMB)
      par <- c(sd.terms, if (has.disp) phi, field.est)
      keep <- c(which(sd.terms * sqrt(scale.factors) > 1e-4), if (has.disp) q + which(phi > lap$disp.lower + 1e-3),
                q + n.disp + field.keep)
      reml.cov <- if (length(keep)) pglmm_laplace_reml_cov(lap, state, par, keep, fields = fields, unit = par.unit)
      pos.zi <- match(q + zi.at, keep)
      par.cov <- if (!length(keep)) {
        list(psi = unname(par), keep = keep, h = numeric(0), W = matrix(0, 0, 0), D = matrix(0, p, 0))
      } else if (!is.null(reml.cov)) {
        list(psi = unname(par), keep = keep, h = unname(1e-4 * pmax(abs(par), par.unit)[keep]), W = reml.cov$V, D = reml.cov$J)
      }
      cov.given <- B.cov
      if (!is.null(reml.cov)) {
        B.cov <- B.cov + reml.cov$J %*% reml.cov$V %*% t(reml.cov$J)
        if (lap$nzi) zi.cov <- reml.cov$V[match(q + nzi.at, keep), match(q + nzi.at, keep), drop = FALSE]
        # (b depends on psi through J: the covariance of b and zi is J V)
        if (length(zi.at) && !anyNA(pos.zi)) {
          zi.Bcov <- reml.cov$J %*% reml.cov$V[, pos.zi, drop = FALSE]
          zi.var <- reml.cov$V[pos.zi, pos.zi, drop = FALSE]
        }
      } else if (lap$nzi) {
        zi.cov <- pglmm_laplace_hess_cov(lap, state, par, keep, list(q + nzi.at), REML = TRUE, fields = fields,
                                         unit = par.unit)[[1]]
      }
    }
  } else {
    mode.final <- pglmm_laplace_mode_final(NULL, sqrt(corner.fit$par[idx.var] / scale.factors), lap, state, fit.beta = TRUE,
                              phi = if (has.disp) unname(pmax(corner.fit$par[q + idx.disp], lap$disp.lower)) else 0) # b at the mode
    # b is optimized divided by its standard errors at the variances of corner.fit
    # (sqrt(diag(G^-1))), i.e. with curvatures of about one: on badly scaled
    # data (e.g. counts of up to 1e9, with standard errors of 1e-6 for the
    # slopes), nlminb() otherwise stops early, at points where the gradient in
    # b is far from zero
    sd.B <- tryCatch(sqrt(diag(solve(mode.final$G))), error = function(e) NULL)
    if (length(sd.B) != p || !all(is.finite(sd.B) & sd.B > 0)) sd.B <- rep(1, p)
    par.scale <- c(sd.B, rep(1, n.par))
    # with the restarts of pglmm_optim_corners() too (from the corners of the
    # pairs of terms, and inside the variances at zero): from the solution of
    # corner.fit, the joint fit could stay at a boundary optimum (a variance at zero)
    # of the likelihood of zero-inflated negative binomial models, below a
    # better one (by 0.4 to 0.7 in 2 of 20 simulated data sets); with the
    # fixed effects and the dispersion, the restarts are screened with 10
    # iterations (2 did not reach the better optimum). With fields (spatial
    # and temporal terms), whose evaluations are expensive, the corners of the
    # pairs (screened in corner.fit) are tried again only for zero-inflated
    # models (in 24 simulated binomial and poisson models with spatial terms,
    # 8 of them with (1|sp__@site__), the same fits in half the time). For
    # zero-inflated models, trying again only the corners close to the solution
    # of corner.fit, or with fewer iterations, lost up to 7.5 log-likelihood
    # units in 5 to 7 of 1440 simulated data sets with half of zeros added)
    lower.ml <- c(rep(-Inf, p), lower) / par.scale
    zi <- lap$nzi > 0 || isTRUE(startsWith(as.character(lap$family)[1], "zeroinflated"))
    pairs.ml <- if (zi) pairs else list()
    near <- if (!zi) Filter(function(trial) trial$objective < corner.fit$objective + 2, corner.fit$trials)
    if (n.field) near <- list()
    starts.ml <- lapply(near, function(trial) c(state$beta, trial$par) / par.scale)
    upper.ml <- c(rep(Inf, p), upper) / par.scale
    nlminb.fit <- pglmm_optim_corners(function(x, iter.max = maxit) {
      if (iter.max <= 10) state$tol <- 1e-12
      on.exit(state$tol <- NULL)
      pglmm_laplace_optim(function(par) objective(par * par.scale, FALSE, FALSE), pmin(pmax(x, lower.ml), upper.ml),
                          lower.ml, modifyList(nlminb.control, list(iter.max = iter.max)),
                          grad = function(par) gradient(par * par.scale, FALSE, FALSE) * par.scale, upper = upper.ml,
                          info = function(par) {
                            H <- information(par * par.scale, FALSE)
                            if (!is.null(H)) H * tcrossprod(par.scale)
                          })
    }, c(state$beta, corner.fit$par) / par.scale, lapply(pairs.ml, function(pr) pr + p), var.idx = p + idx.var, disp.idx = p + q + disp.check, screen = if (zi) 10 else 4, starts = starts.ml,
    zero.screen = zero.screen.of(function(par) objective(par * par.scale, FALSE, FALSE), lower.ml, upper.ml),
    # (the parameters of the fields: checked in corner.fit)
    field.vars = pglmm_field_vars(fields, p + n.par - n.field, p), field.restart = FALSE)
    if (length(cor.vars)) {
      nlminb.fit <- pglmm_finish_zeros(nlminb.fit, function(par) objective(par * par.scale, FALSE, FALSE),
                                       function(par) gradient(par * par.scale, FALSE, FALSE) * par.scale,
                                       lower.ml, upper.ml, nlminb.control, p + cor.vars)
    }
    nlminb.fit$par <- nlminb.fit$par * par.scale
    if (n.field) {
      set.fields(unname(nlminb.fit$par[p + at.field]))
      nlminb.fit$par <- nlminb.fit$par[-(p + at.field)]
      field.est <- field.at(nlminb.fit$par[p + idx.var])$est
      field.keep <- field.at(nlminb.fit$par[p + idx.var])$keep
    }
    convcode <- nlminb.fit$convergence
    message.opt <- nlminb.fit$message
    B <- nlminb.fit$par[cols.X]
    sd.terms <- sqrt(pglmm_var_snap(nlminb.fit$par[p + idx.var]) / scale.factors)
    phi <- if (has.disp) unname(pmax(nlminb.fit$par[p + q + idx.disp], lap$disp.lower)) else 0
    nlminb.fit$par[p + idx.var] <- sd.terms
    B.cov <- NULL
    if (cov) {
      # covariance matrix of b: inverse of the Hessian of -log L over b, the
      # standard deviations and the dispersion (as glmmTMB and glmer); the
      # standard deviations at (nearly) zero are left out (the log-likelihood is
      # even in them, so that its second derivatives with b are zero at zero),
      # as is a dispersion at (nearly) zero (e.g. the poisson model for negative
      # binomial models)
      keep <- c(cols.X, p + which(sd.terms * sqrt(scale.factors) > 1e-4), if (has.disp) p + q + which(phi > lap$disp.lower + 1e-3),
                p + q + n.disp + field.keep)
      # (the derivatives of the mode at the estimates, for the starts of the
      # mode searches at the points of the differences)
      if (n.field) lap$field.par <- field.est
      par.est <- replace(nlminb.fit$par, p + idx.var, sd.terms^2 * scale.factors)
      information(c(par.est, if (n.field) field.est), FALSE)
      # from central differences of the analytic gradient (the errors of the
      # mode search in log L, amplified by 1 / h^2 in second differences of
      # log L, change the standard errors by up to about 1e-3), or of log L
      # when the gradient is not available (e.g. no derivatives in phi)
      # (with badly scaled parameters, e.g. counts of up to 1e9, the gradient
      # can be too inaccurate for its differences: then from log L too)
      pos.zi.B <- p + q + zi.at
      joint <- length(zi.at) && all(pos.zi.B %in% keep)
      hess.cov <- pglmm_laplace_hess_cov(lap, state, c(nlminb.fit$par, field.est), keep,
                                   c(list(cols.X, p + q + nzi.at, keep), if (joint) list(c(cols.X, pos.zi.B))),
                                   REML = FALSE, fields = fields, unit = c(rep(1, p), par.unit))
      B.cov <- hess.cov[[1]]
      if (lap$nzi) zi.cov <- hess.cov[[2]]
      if (joint && !is.null(hess.cov[[4]])) {
        pos.zi <- p + seq_along(zi.at)
        zi.Bcov <- hess.cov[[4]][cols.X, pos.zi, drop = FALSE]
        zi.var <- hess.cov[[4]][pos.zi, pos.zi, drop = FALSE]
      }
      # (the covariance matrix of b and psi as that of psi, W, and of b given psi, with the
      # regression D of b on psi)
      if (!is.null(V <- hess.cov[[3]])) {
        psi.at <- seq_along(keep)[-cols.X]
        W <- V[psi.at, psi.at, drop = FALSE]
        # (solve.default(): with RTMB loaded, solve() has no argument tol)
        D <- if (length(psi.at)) t(solve.default(W, V[psi.at, cols.X, drop = FALSE], tol = 0)) else matrix(0, p, 0)
        psi <- unname(c(nlminb.fit$par[-cols.X], field.est))
        par.cov <- list(psi = psi, keep = keep[psi.at] - p, h = unname(1e-4 * pmax(abs(psi), par.unit)[keep[psi.at] - p]),
                        W = W, D = D)
        cov.given <- V[cols.X, cols.X, drop = FALSE] - D %*% W %*% t(D)
      }
      if (is.null(B.cov)) B.cov <- matrix(NA_real_, p, p)
    }
    mode <- pglmm_laplace_mode_final(B, sd.terms, lap, state, phi = phi)
    LL <- mode$ll
  }
  # back to the coefficients of X; the REML log-likelihood has
  # -log|X' V^-1 X| / 2 = -log|Xs' V^-1 Xs| / 2 + log|det A|
  B <- as.vector(x.scaling$A %*% B)
  B.cov.scaled <- if (!is.null(B.cov)) pglmm_scaled_bcov(x.scaling$A, B.cov, zi.Bcov)
  if (!is.null(B.cov)) B.cov <- x.scaling$A %*% B.cov %*% t(x.scaling$A)
  if (!is.null(zi.Bcov)) zi.Bcov <- x.scaling$A %*% zi.Bcov
  if (REML) LL <- LL + x.scaling$logdetA
  # (W.zi: the covariances of psi with the parameters of zi or the cutpoints, for the
  # predictions of the mean of the response)
  if (!is.null(par.cov)) {
    at.zi <- match(q + zi.at, par.cov$keep)
    W.zi <- if (length(zi.at) && !anyNA(at.zi)) par.cov$W[, at.zi, drop = FALSE]
    par.cov <- c(pglmm_keep_par_cov(par.cov, cov.given, x.scaling$A), list(W.zi = W.zi))
  }
  list(B = B, B.cov = B.cov, B.cov.scaled = B.cov.scaled, par.cov = par.cov, zi.cov = zi.cov, zi.Bcov = zi.Bcov, zi.var = zi.var, ss = sd.terms,
       phi = phi, md = mode, LL = LL,
       convcode = convcode, message.opt = message.opt, n.eval = n.eval, var.ratio = pglmm_laplace_var_ratio(mode, lap),
       # (with fields: the setup and the fields at the estimates)
       setup = lap$pre, fields = fields,
       field.par = if (n.field) stats::setNames(pglmm_field_par(fields)$par, names(field.par$par)) else numeric(0))
}

# A warning for degenerate solutions: the log density of zero-inflated models (and
# of a few others) is not concave, and the Laplace approximation goes to
# infinity where the Hessian of the random effects becomes singular. The
# optimizer can converge there, with a log-likelihood that is too large and
# standard errors near zero (3e-5 instead of 0.06, in 1 of 20 simulated
# zero-inflated poisson models with nested terms). The standard errors
# cannot be much smaller than those with known random effects, from X' W X
# (w: the weights at the mode).
pglmm_laplace_warn_degenerate <- function(X, B.se, w) {
  if (!ncol(X) || !any(is.finite(B.se))) return(invisible(FALSE))
  known <- tryCatch(sqrt(diag(solve(crossprod(X * sqrt(pmax(w, 0)))))), error = function(e) NULL)
  if (is.null(known)) return(invisible(FALSE))
  bad <- is.finite(B.se) & is.finite(known) & B.se < 0.1 * known
  if (any(bad)) {
    phyr_warn("The standard errors of the fixed effects ", paste(colnames(X)[bad], collapse = ", "),
              " are smaller than possible: the fit is at a degenerate solution, where the Laplace approximation ",
              "breaks down, and its log-likelihood, estimates and tests are not reliable. Simplify the random terms, ",
              "or try other starting values (s2.init, e.g. 0.5) and check that the standard errors are plausible.")
  }
  invisible(any(bad))
}

# Another sign of it: the largest variance of a random effect given the data, relative to
# its variance in the model (from the diagonals of M^-1 and Q^-1). It is at most 1 when the log
# density is concave. In a group with only zeros of a zero-inflated model, the posterior can be
# nearly flat between two explanations (extra zeros, or a small mean): log|M| then goes to -Inf,
# and the approximate log-likelihood to infinity. Against the likelihood by quadrature (170
# simulated data sets with 40 groups, most with 4 rows), it was at most 1.4 units too high for
# ratios up to 6, and 0.9 to 9 units for ratios of 15 to 1e8. NULL when all the weights are positive.
pglmm_laplace_var_ratio <- function(mode, lap) {
  w <- mode$cur$w
  if (all(w >= 0)) return(NULL)
  setup <- lap$pre
  at <- seq_len(setup$q) - 1L
  tryCatch({
    prior <- pglmm_laplace_factor(setup, pglmm_laplace_mvals(setup$M, setup, numeric(lap$nt), numeric(lap$n), 0))
    max(pglmm_sparse_inv_at(mode$L, at, at) / pglmm_sparse_inv_at(prior, at, at))
  }, error = function(e) NULL)
}
pglmm_var_ratio_max <- 10

pglmm_laplace_warn_ratio <- function(ratio, family) {
  if (!isTRUE(ratio > pglmm_var_ratio_max)) return(invisible(FALSE))
  phyr_warn("The Laplace approximation breaks down at the estimates of this model: the data say almost nothing about the ",
            "random effects of some levels, ",
            if (startsWith(family, "zeroinflated.")) "e.g. groups with only zeros, which can be extra zeros or have a small mean, ",
            "and the log-likelihood is too high there. The estimates, standard errors and tests are not reliable. ",
            "Simplify the random terms, ", if (startsWith(family, "zeroinflated.")) "compare with the model without zero inflation, ",
            "or try other starting values (s2.init).")
  invisible(TRUE)
}

# prior weights that multiply the log density (NULL for binomial models,
# whose weights are numbers of trials, in size)
pglmm_laplace_wt <- function(object) {
  if (pglmm_trials_family(object$family)) NULL else object$prior.weights
}

# The likelihood of a Laplace fit (lap, pglmm_laplace_prep()) with its fixed
# effects centred and scaled as in the fit (pglmm_x_cond()): with the X of the
# data, X' V^-1 X is singular with e.g. years and their squares. B, B.se: the
# estimates of the fixed effects of the scaled X; logdetA: to be added to the
# REML log-likelihood.
pglmm_laplace_prep_fit <- function(object, setup) {
  scaling <- pglmm_x_cond(object$X)
  lap <- pglmm_laplace_prep(setup, object$X %*% scaling$A, object$Y, object$size, object$family,
                            object$sparse$has.obs, object$offset, wt = pglmm_laplace_wt(object), Zz = object$sparse$Zz)
  back <- if (ncol(object$X)) solve.default(scaling$A, tol = 0) else scaling$A
  list(lap = lap, B = as.vector(back %*% as.vector(object$B)),
       B.se = sqrt(pmax(diag(back %*% object$B.cov %*% t(back)), 0)), logdetA = scaling$logdetA)
}

# Laplace approximation of the log-likelihood of a fitted model at the
# standard deviations sd.terms (and its fixed effects, for ML; for REML, b is
# integrated out; and its dispersion, for families that have one)
pglmm_laplace_logLik_at <- function(object, sd.terms) {
  setup <- pglmm_likelihood_setup(object)
  prep <- pglmm_laplace_prep_fit(object, setup)
  lap <- prep$lap
  if (lap$has.disp) sd.terms <- c(sd.terms, pglmm_phi_of(object, lap))
  state <- pglmm_laplace_state(prep$B, lap)
  if (isTRUE(object$REML)) {
    pglmm_laplace_ll(sd.terms, lap, state, REML = TRUE) + prep$logdetA
  } else {
    pglmm_laplace_ll(c(prep$B, sd.terms), lap, state)
  }
}

# the dispersion parameters phi of a fitted Laplace model, as estimated (e.g.
# 1 / theta, the odds of zero inflation or the coefficients of the ziformula)
pglmm_phi_of <- function(object, lap) {
  if (!is.null(object$sparse$phi)) return(object$sparse$phi)
  lap$spec$disp$phi(pglmm_disp_value(object, lap$spec))
}

# The model matrix of a ziformula for the rows of data (those of the fit), with
# what predict() needs to build it for newdata (terms, levels of the factors
# and contrasts); stops when it has missing or infinite values or is not of
# full rank
pglmm_zi_design <- function(ziformula, data) {
  mframe <- stats::model.frame(ziformula, data, na.action = stats::na.pass, drop.unused.levels = TRUE)
  zi.terms <- attr(mframe, "terms")
  X <- stats::model.matrix(zi.terms, mframe)
  if (nrow(X) != nrow(data)) phyr_abort("internal error: the rows of the ziformula")
  if (any(!is.finite(X))) {
    phyr_abort("The model matrix of ziformula has missing or infinite values (e.g. log(0)).")
  }
  offset <- stats::model.offset(mframe)
  if (is.null(offset)) offset <- rep(0, nrow(X))
  if (any(!is.finite(offset))) {
    phyr_abort("The offset of ziformula has missing or infinite values.")
  }
  if (qr(X)$rank < ncol(X)) {
    phyr_abort("The model matrix of ziformula is not of full rank: some of its coefficients cannot be ",
               "estimated (e.g. collinear covariates, or an empty level of a factor).")
  }
  attr(zi.terms, ".Environment") <- environment(ziformula)
  list(X = X, offset = as.vector(offset), terms = zi.terms, xlevels = stats::.getXlevels(zi.terms, mframe),
       contrasts = attr(X, "contrasts"))
}

# The model matrix of the ziformula of a fit for the rows of newdata (X), and
# its offset (0 if none). The variables of the ziformula must be in newdata
# (as those of the fixed effects, pglmm_predict_X()): model.frame() would
# otherwise take them from the environment of the formula, e.g. a variable of
# the same name in the global environment.
pglmm_zi_newX <- function(object, newdata) {
  terms.zi <- object$zi.terms
  newdata <- as.data.frame(newdata)
  vars <- all.vars(terms.zi)
  missing.vars <- setdiff(vars, names(newdata))
  if (length(missing.vars)) {
    phyr_abort("newdata does not have the variable", if (length(missing.vars) > 1) "s", " of the ziformula: ",
               paste(missing.vars, collapse = ", "), ".")
  }
  mframe <- stats::model.frame(terms.zi, newdata, xlev = object$zi.xlevels, na.action = stats::na.pass)
  X.new <- stats::model.matrix(terms.zi, mframe, contrasts.arg = object$zi.contrasts)
  offset.zi <- stats::model.offset(mframe)
  list(X = X.new, offset = if (is.null(offset.zi)) 0 else as.vector(offset.zi))
}

# The probabilities of zero inflation of a fit with a ziformula for the rows
# of newdata
pglmm_zi_predict <- function(object, newdata) {
  Z <- pglmm_zi_newX(object, newdata)
  unname(stats::plogis(as.vector(Z$X %*% object$zi.coef) + Z$offset))
}
