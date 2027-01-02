# The uncertainty of the variances in the standard errors of the fixed effects ----
#
# Given the parameters psi (the variances of the random terms, ranges, ...), the covariance
# matrix of the fixed effects b is (X' V^-1 X)^-1. The estimates of psi are uncertain too, and
# b depends on them. As glmmTMB (the inverse of the Hessian of the log-likelihood over b and
# psi), the standard errors of all the models include it:
#   (X' V^-1 X)^-1 + J W J',  J = d b / d psi,
# with W the inverse of the Hessian of minus the (restricted) log-likelihood, profiled over
# b, in psi. (For the ML fits by the Laplace approximation, it is the block of b of the
# inverse of the whole Hessian.) lme4, nlme, metafor and phylolm report the first part
# only: the element B.cov.given of gaussian and PQL fits.

# W and J from central differences. at(psi): a list with g, the gradient of minus the
# log-likelihood in psi[keep], and values (e.g. b) whose derivatives are wanted; h: the
# steps of psi[keep]. Returns list(W, J: one matrix per value), or NULL if the Hessian is not
# positive definite.
pglmm_par_cov <- function(at, psi, keep, h) {
  k <- length(keep)
  derivatives <- function(h) {
    sides <- lapply(seq_len(k), function(i) {
      step.psi <- replace(numeric(length(psi)), keep[i], h[i])
      tryCatch(list(at(psi + step.psi), at(psi - step.psi)), error = function(e) NULL)
    })
    if (any(vapply(sides, is.null, TRUE))) return(NULL)
    difference <- function(name) {
      out <- lapply(seq_len(k), function(i) (sides[[i]][[1]][[name]] - sides[[i]][[2]][[name]]) / (2 * h[i]))
      matrix(unlist(out), ncol = k)
    }
    stats::setNames(lapply(names(sides[[1]][[1]]), difference), names(sides[[1]][[1]]))
  }
  for (step.factor in c(1, 10)) {
    d <- derivatives(step.factor * h)
    W <- if (!is.null(d)) pglmm_solve_information(d$g)
    if (!is.null(W)) return(list(W = W, J = d[names(d) != "g"]))
  }
  NULL
}

# The inverse of an information matrix (scaled, as its parameters can have very different
# sizes); NULL if it is not positive definite. It is singular when only the sum of two variances can be
# estimated (e.g. 1|sp and the residual with one row per species): b does not
# change along this direction, so its eigenvalue, zero up to numerical errors, is set to a
# small value, which adds nothing to the covariance matrix of b (and
# a lot if b did change).
pglmm_solve_information <- function(H, tol = 1e-6) {
  H <- (H + t(H)) / 2
  if (any(!is.finite(H)) || any(diag(H) <= 0)) return(NULL)
  d <- 1 / sqrt(diag(H))
  eig <- eigen(H * tcrossprod(d), symmetric = TRUE)
  if (min(eig$values) < -1e-4) return(NULL)
  half <- d * eig$vectors %*% diag(1 / sqrt(pmax(eig$values, tol)), length(d))
  tcrossprod(half)
}

# W and D (see pglmm_add_par_cov()) for the dense code, exact. iV.factors: of the (working)
# response (pglmm_iV_factors()), X, r = y - X b, and G, the derivatives of V in its variances
# (pglmm_dense_G()), without those at zero. With P = V^-1 - V^-1 X (X' V^-1 X)^-1 X' V^-1, the
# observed information is
#   r' V^-1 G_i P G_j V^-1 r - tr(A G_i A G_j) / 2,  A = V^-1 (ML) or P (REML).
# NULL if it is not positive definite.
# No n by n matrix is formed (each needs 2 GB with 16,000 observations). For G_i = U_i U_i', the
# trace is the sum of squares of U_i' A U_j, or the sum of A U_i * G_j A U_i; for the
# other pairs (nested terms and the residual), it is summed over blocks of columns k:
# A G_i[, k] * G_j A[, k].
pglmm_dense_par_cov <- function(iV.factors, X, r, G, REML, block = 500L) {
  p <- ncol(X)
  n <- nrow(X)
  if (!length(G)) return(list(keep = integer(0), W = matrix(0, 0, 0), D = matrix(0, p, 0)))
  iV_mult <- function(M) pglmm_iV_mult_factors(iV.factors, M)
  iV.X <- iV_mult(X)
  cov.b <- solve(crossprod(X, iV.X))
  P_mult <- function(M) {
    M <- as.matrix(M)
    iV_mult(M) - iV.X %*% (cov.b %*% crossprod(iV.X, M))
  }
  A_mult <- if (REML) P_mult else iV_mult
  iV.r <- iV_mult(r)
  G.iV.r <- vapply(G, function(g) {
    as.vector(if (g$low.rank) g$U %*% Matrix::crossprod(g$U, iV.r) else if (g$identity) iV.r else g$G %*% iV.r)
  }, numeric(n))
  k <- length(G)
  low.rank <- vapply(G, `[[`, TRUE, "low.rank")
  traces <- matrix(0, k, k)
  for (i in which(low.rank)) {
    A.U <- A_mult(G[[i]]$U)
    for (j in seq_len(k)) {
      if (low.rank[j] && j < i) next
      traces[i, j] <- traces[j, i] <- if (low.rank[j]) {
        sum(Matrix::crossprod(G[[j]]$U, A.U)^2)
      } else {
        sum(A.U * (if (G[[j]]$identity) A.U else as.matrix(G[[j]]$G %*% A.U)))
      }
    }
  }
  others <- which(!low.rank)
  if (length(others)) {
    for (columns in split(seq_len(n), (seq_len(n) - 1L) %/% block)) {
      identity.columns <- matrix(0, n, length(columns))
      identity.columns[cbind(columns, seq_along(columns))] <- 1
      A.columns <- A_mult(identity.columns)
      G.A <- lapply(G[others], function(g) if (g$identity) A.columns else as.matrix(g$G %*% A.columns))
      for (a in seq_along(others)) {
        A.G <- if (G[[others[a]]]$identity) A.columns else A_mult(G[[others[a]]]$G[, columns, drop = FALSE])
        for (b in a:length(others)) {
          traces[others[a], others[b]] <- traces[others[a], others[b]] + sum(A.G * G.A[[b]])
        }
      }
    }
    for (a in others) for (b in others[others > a]) traces[b, a] <- traces[a, b]
  }
  W <- pglmm_solve_information(crossprod(G.iV.r, P_mult(G.iV.r)) - traces / 2)
  if (is.null(W)) return(NULL)
  list(keep = seq_along(G), W = W, D = -cov.b %*% crossprod(iV.X, G.iV.r))
}

# The derivatives of the covariance matrix V of the dense code (see get_design_matrix()) in
# the variances of its terms that are not zero, and in the residual variance (residual =
# TRUE): U, with the derivative U U', for the terms that are not nested, or G (sparse)
pglmm_dense_G <- function(Zt, St, nested, s2r, s2n, residual = FALSE) {
  c(
    lapply(which(s2r > 0), function(k) list(low.rank = TRUE, U = Matrix::t(Zt[St[k, ] != 0, , drop = FALSE]))),
    lapply(nested[which(s2n > 0)], function(g) list(low.rank = FALSE, identity = FALSE, G = g)),
    if (residual) list(list(low.rank = FALSE, identity = TRUE))
  )
}

# W and D (see pglmm_add_par_cov()) for the sparse code with weights (known sampling variances; PQL, with the weights and
# the working response of the last iteration, whose Newton step gives the derivatives of the fixed
# effects). sd.terms: the standard deviations (of the terms, and of the residual or 1|obs if has.obs);
# XY: cbind(X, response). For the coefficients of X as given (centred and scaled).
pglmm_weighted_par_cov <- function(sd.terms, setup, w, XY, has.obs, scale.factors, REML) {
  p <- ncol(XY) - 1L
  n.terms <- length(sd.terms) - has.obs
  unit <- 1 / sqrt(scale.factors)
  keep <- which(sd.terms / unit > 1e-4)
  if (!length(keep)) return(list(psi = unname(sd.terms), keep = keep, h = numeric(0), W = matrix(0, 0, 0), D = matrix(0, p, 0)))
  at <- function(x) {
    evaluation <- pglmm_sv_eval(x, setup, w, XY, has.obs)
    g <- pglmm_sparse_glmm_LL_grad(evaluation, setup, evaluation$XH, REML, has.obs)
    # (the gradient is in the variance of 1|obs or the residual)
    if (has.obs) g[n.terms + 1L] <- g[n.terms + 1L] * 2 * x[n.terms + 1L]
    list(g = g[keep], b = evaluation$Bs)
  }
  h <- unname(1e-4 * pmax(sd.terms, unit)[keep])
  par.cov <- pglmm_par_cov(at, unname(sd.terms), keep, h)
  if (is.null(par.cov)) return(NULL)
  list(psi = unname(sd.terms), keep = keep, h = h, W = par.cov$W, D = par.cov$J$b)
}

# The covariance matrix of b given psi (cov, for the centred and scaled X) with the
# uncertainty of psi: par.cov is a list with W (the covariance matrix of the parameters
# psi[keep]) and D = d b / d psi[keep]
pglmm_add_par_cov <- function(cov, par.cov) {
  if (!length(par.cov$keep)) return(cov)
  as.matrix(cov) + par.cov$D %*% par.cov$W %*% t(par.cov$D)
}

# What a fit keeps for the standard errors of its random effects and predictions
# (pglmm_shifted_fits()): psi, keep, h (the steps of the differences), W, D, the covariance
# matrix of b given psi (given), and A, the scaling of X (b = A b.scaled). NULL without par.cov.
pglmm_keep_par_cov <- function(par.cov, given, A) {
  if (is.null(par.cov)) return(NULL)
  c(par.cov[c("psi", "keep", "h", "W", "D")], list(given = unname(as.matrix(given)), A = unname(as.matrix(A))))
}

# (the dense code: psi are the variances, of which those above limit are in par.cov)
pglmm_dense_keep_par_cov <- function(par.cov, psi, limit, given, A) {
  if (is.null(par.cov)) return(NULL)
  par.cov$psi <- psi
  par.cov$keep <- which(psi > limit)
  par.cov$h <- 1e-4 * psi[par.cov$keep]
  pglmm_keep_par_cov(par.cov, given, A)
}

pglmm_warn_given <- function() {
  phyr_warn(check = "fixed effects", "The standard errors of the fixed effects do not include the uncertainty of the variances of the random ",
            "terms, which could not be computed: the log-likelihood is too flat around the estimates. They can be too small; ",
            "consider a model with fewer random terms.")
}

# Standard errors of the random effects and of predictions ----
#
# They are functions f(b, psi, y) of the parameters, e.g. x'b + z'u, with u at its
# conditional mode given b and psi. As glmmTMB, their variance is
#   Var(f | b, psi) + J.b Var(b | psi) J.b' + J W J',
# with J.b = d f / d b and J = d f / d psi along b(psi), i.e. d f / d psi + J.b D. The
# derivatives are central differences between fits with shifted parameters, whose random effects
# are calculated again; f is then what predict() and ranef() give for these fits, for any
# type of random term.

# A function(psi, b) giving the fit object with these parameters: with their B, random
# effects, variances and the parameters of its spatial and temporal terms (b: the shift of the
# coefficients of the scaled X). restored: that of pglmm_fit_restore(), if it is available
pglmm_fit_shifter <- function(object, restored = NULL) {
  par.cov <- object$par.cov
  B.at <- function(b) replace(object$B, TRUE, as.vector(object$B) + as.vector(par.cov$A %*% b))
  if (is.null(object$sparse)) return(pglmm_fit_shifter_dense(object, B.at))
  sparse.info <- object$sparse
  if (!is.null(first <- object$sparse$cor.first)) {
    # (correlated slopes of a covariate far from zero: psi is for the covariate minus its mean)
    centered_at <- pglmm_fit_shifter(pglmm_cor_centered(object))
    at_zero <- function(fit) pglmm_cor_transform(fit, lapply(pglmm_cor_basis(first$means), pglmm_cor_inverse), as = object)
    moved_at <- function(psi, b = numeric(ncol(object$X))) at_zero(centered_at(psi, b))
    if (!is.null(db <- attr(centered_at, "db"))) attr(moved_at, "db") <- function() lapply(db(), at_zero)
    return(moved_at)
  }
  X <- object$X
  # (reduced terms: when the fit keeps the parts of the whole ones, for pglmm_field_expand())
  if (is.null(restored)) restored <- pglmm_fit_restore(object, start = "fit", reduce = !is.null(sparse.info$pre$parts))
  setup <- restored$setup
  fields <- restored$fields
  n.field <- length(pglmm_field_par(fields)$par)
  n.terms <- length(sparse.info$terms)
  idx.field <- length(par.cov$psi) - n.field + seq_len(n.field)
  laplace <- pglmm_is_laplace(object)
  has.obs <- isTRUE(sparse.info$has.obs)
  if (laplace) {
    prep <- pglmm_laplace_prep_fit(object, setup)
    lap <- prep$lap
    state <- pglmm_laplace_state(prep$B, lap)
  }
  is.gaussian <- object$family == "gaussian"
  # the random effects of gaussian fits, for the residuals H = y - X b (a matrix: for each column)
  gaussian_u <- function(setup, theta, H) {
    w <- if (is.null(object$prior.weights)) 1 else object$prior.weights
    theta.col <- theta[setup$term.of.col]
    R <- theta.col * as.matrix(Matrix::crossprod(setup$Z, w * H))
    theta.col * as.matrix(pglmm_sparse_solve(pglmm_sparse_eval(theta, setup)$L, setup, R))
  }
  Y <- if (is.gaussian) as.numeric(object$Y) - pglmm_offset(object) else if (!laplace) as.vector(object$H) + as.vector(X %*% object$B)
  fit_at <- function(psi, b = numeric(ncol(X))) {
    out <- object
    out$B <- B.at(b)
    sd.terms <- psi[seq_len(n.terms + (has.obs || isTRUE(object$samp_var.resid)))]
    at <- list(setup = setup, fields = fields)
    if (n.field) {
      at <- pglmm_field_update(setup, fields, psi[idx.field])
      out$spatial <- pglmm_field_summary(at$fields, replace(object$spatial$par, TRUE, psi[idx.field]))
    }
    term.of.col <- at$setup$term.of.col
    theta <- sd.terms[seq_len(n.terms)]
    u.obs <- NULL
    if (laplace) {
      lap$pre <- at$setup
      if (n.field) {
        lap$Qmult <- pglmm_laplace_qmult(at$setup)
        lap$field.par <- psi[idx.field]
      }
      phi <- if (lap$has.disp) psi[length(sd.terms) + seq_len(lap$ndisp)] else 0
      mode.fit <- pglmm_laplace_mode_retry(prep$B + b, sd.terms, lap, state, phi = phi)
      # (the derivatives from this fit would be wrong: they are not available)
      if (is.null(mode.fit)) stop("the mode of the random effects was not found")
      mode.fit <- mode.fit$cur
      if (lap$obs.integrated) mode.fit <- pglmm_laplace_obs_mode(mode.fit, sd.terms[n.terms + 1L]^2, pglmm_laplace_wt(object))
      u <- theta[term.of.col] * mode.fit$v
      if (has.obs) u.obs <- mode.fit$o
    } else {
      H <- Y - as.vector(X %*% out$B)
      if (is.gaussian && is.null(object$samp_var)) {
        u <- as.vector(gaussian_u(at$setup, theta, H))
      } else {
        w <- if (is.gaussian) 1 / object$samp_var else sparse.info$w
        evaluation <- pglmm_sparse_weval(sd.terms, at$setup, w, matrix(H), length(sd.terms) > n.terms, full = TRUE)
        u <- theta[term.of.col] * as.vector(evaluation$MiR)
        if (has.obs) u.obs <- sd.terms[n.terms + 1L]^2 * evaluation$wt * (H - as.vector(at$setup$Z %*% u))
      }
    }
    if (restored$is.reduced) u <- pglmm_field_expand(u, at$setup, sparse.info$pre, at$fields, restored$terms)
    out$sparse$u <- replace(sparse.info$u, TRUE, as.vector(u))
    if (has.obs) out$sparse$u.obs <- unname(u.obs)
    out$sparse$theta <- replace(sparse.info$theta, TRUE, theta)
    out
  }
  if (is.gaussian && is.null(object$samp_var)) {
    # fits with du / db_j for u, for each coefficient of the scaled X (see pglmm_ranef_db())
    attr(fit_at, "db") <- function() {
      U <- -gaussian_u(setup, as.numeric(sparse.info$theta), X %*% par.cov$A)
      lapply(seq_len(ncol(U)), function(j) {
        out <- object
        u <- U[, j]
        if (restored$is.reduced) u <- pglmm_field_expand(u, setup, sparse.info$pre, fields, restored$terms)
        out$sparse$u <- replace(sparse.info$u, TRUE, as.vector(u))
        out
      })
    }
  }
  fit_at
}

# The same for the fits of the dense code: psi are the variances (of the terms, then the
# residual)
pglmm_fit_shifter_dense <- function(object, B.at) {
  n.r <- length(object$s2r)
  n.n <- length(object$s2n)
  H0 <- as.vector(object$H) + as.vector(object$X %*% object$B)
  function(psi, b = numeric(ncol(object$X))) {
    out <- object
    out$iV <- NULL
    out$B <- B.at(b)
    out$H <- matrix(H0 - as.vector(object$X %*% out$B), ncol = 1)
    if (n.r) out$s2r[] <- psi[seq_len(n.r)]
    if (n.n) out$s2n[] <- psi[n.r + seq_len(n.n)]
    if (length(psi) > n.r + n.n) out$s2resid[] <- psi[n.r + n.n + 1L]
    out
  }
}

# The derivatives of f(fit), a vector, along each parameter psi[keep] (J, with b at b(psi)),
# and with fixed = TRUE, in each coefficient of the scaled X (J.b)
pglmm_fit_derivatives <- function(object, f, fixed = FALSE, restored = NULL) {
  par.cov <- object$par.cov
  fit_at <- pglmm_fit_shifter(object, restored)
  value <- function(psi, b) suppressWarnings(f(fit_at(psi, b)))
  p <- ncol(par.cov$A)
  J <- lapply(seq_along(par.cov$keep), function(i) {
    h <- par.cov$h[i]
    step.psi <- replace(numeric(length(par.cov$psi)), par.cov$keep[i], h)
    b <- h * par.cov$D[, i]
    (value(par.cov$psi + step.psi, b) - value(par.cov$psi - step.psi, -b)) / (2 * h)
  })
  J.b <- if (fixed) pglmm_ranef_db(f, fit_at)
  if (fixed && is.null(J.b)) {
    J.b <- do.call(cbind, lapply(seq_len(p), function(j) {
      h <- 1e-2 * sqrt(par.cov$given[j, j])
      b <- replace(numeric(p), j, h)
      (value(par.cov$psi, b) - value(par.cov$psi, -b)) / (2 * h)
    }))
  }
  list(J = if (length(J)) do.call(cbind, J), J.b = J.b)
}

# J.b of pglmm_fit_derivatives() for gaussian fits, whose random effects u are linear in the fixed
# effects: with one solve for all the coefficients of the scaled X (D: the prior weights, if any),
#   du / db = - Theta M^-1 Theta Z' D X.
# f(fit) is linear in u (the estimates of ranef(), also those of spatial and temporal terms at
# their sites). NULL for other fits.
pglmm_ranef_db <- function(f, fit_at) {
  fits <- attr(fit_at, "db")
  if (is.null(fits)) return(NULL)
  do.call(cbind, lapply(fits(), f))
}

# diag(J V J')
pglmm_quad_diag <- function(J, V) if (is.null(J)) 0 else rowSums((J %*% V) * J)

# ranef(condVar = TRUE): se of r (pglmm_cond_modes()), given b and psi, with their uncertainty
pglmm_ranef_add_par <- function(object, r) {
  if (is.null(object$par.cov)) return(r)
  d <- tryCatch(
    pglmm_fit_derivatives(object, function(fit) unlist(lapply(pglmm_cond_modes(fit), `[[`, "estimate"), use.names = FALSE), fixed = TRUE),
    error = function(e) NULL
  )
  if (is.null(d) || nrow(d$J.b) != sum(vapply(r, nrow, 1L))) {
    phyr_warn("The standard errors do not include the uncertainty of the fixed effects and variances, which could not be computed.")
    return(r)
  }
  add <- pglmm_quad_diag(d$J.b, object$par.cov$given) + pglmm_quad_diag(d$J, object$par.cov$W)
  add <- split(add, rep(factor(seq_along(r)), vapply(r, nrow, 1L)))
  for (k in seq_along(r)) r[[k]]$se <- sqrt(r[[k]]$se^2 + add[[k]])
  r
}
