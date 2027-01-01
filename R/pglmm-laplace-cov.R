# Laplace approximation: Hessians and covariance matrices of the estimates ----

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
  scale.value <- sqrt(abs(diag(H)))
  out <- max(abs(H - t(H)) / outer(scale.value, scale.value))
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
  n.re <- lap$nt + lap$has.obs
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
    -c(if (!fit.beta) grad.list$beta, grad.list$theta, if (lap$has.obs) 2 * cache$ss[n.re] * grad.list$s2,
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
  n.re <- lap$nt + lap$has.obs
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
    grad.fun <- -c(grad.list$theta, if (lap$has.obs) 2 * cache$ss[n.re] * grad.list$s2, if (lap$has.disp) grad.list$phi,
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
