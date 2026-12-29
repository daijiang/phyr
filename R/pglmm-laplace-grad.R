# Laplace approximation: analytic gradient and curvature ----
#
# The derivatives of the log-likelihood of pglmm_laplace_ll() (R/pglmm-laplace.R) at the mode of
# the random effects.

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
# pieces: also return u, lambda_v, w.tilde and the entries of M^-1.
pglmm_laplace_grad <- function(mode, sd.terms, lap, REML = FALSE, fit.beta = REML, phi = 0, fields = NULL,
                               pieces = FALSE) {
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
       field = grad.field,
       # (for the loadings of latent factors, pglmm_latent_grad())
       pieces = if (pieces) list(u = u, lambda.v = lambda.v, w.tilde = w.tilde, Minv = Minv.entries / setup$amult))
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
