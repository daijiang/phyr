# Laplace approximation: the mode of the random effects ----
#
# Newton iterations for the mode (v, o) of the random effects, and of the fixed effects with
# REML (their derivation is at the top of R/pglmm-laplace.R), their starting points, and the
# searches done again when they fail.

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
  # With lap$reuse.factor (latent factors), the first steps use the factorization of the previous
  # evaluation (previous), of other parameters, as long as they converge fast: most
  # evaluations then only need the factorization at the mode
  previous <- isTRUE(lap$reuse.factor) && !fit.beta && !is.null(state$L) && all(state$w.L > 0)
  if (previous) {
    L <- state$L
    w <- state$w.L
    denom <- 1 + s2 * w
    w.tilde <- w / denom
  }
  for (iteration in 0:maxit) {
    reuse <- previous
    if (!is.null(w.L) && !modified && all(current$w > 0)) {
      change <- max(abs(current$w / w.L - 1))
      # (at most about 3 chord steps to go: the decrement decreases with the
      # square of the error; the weights of gaussian models do not change)
      reuse <- change < 1e-8 || (dec.old < 1e-2 && log(tol / dec.old) / (2 * log(change)) < 3)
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
    if (previous && newton.dec >= tol) {
      # (too slow with the previous factorization, from the ratio of the last two decrements)
      rate <- newton.dec / dec.old
      if (!is.finite(newton.dec) || (iteration > 0 && (rate > 0.3 || log(tol / newton.dec) / log(rate) > 6))) {
        previous <- FALSE
        dec.old <- Inf
        next
      }
    }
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
      if (previous) {
        previous <- FALSE
        dec.old <- Inf
        next
      }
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
  if (isTRUE(lap$reuse.factor)) {
    state$L <- L
    state$w.L <- current$w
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
  state$L <- NULL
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
