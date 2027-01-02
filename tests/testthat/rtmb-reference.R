# Likelihoods of the models of pglmm() written for the package RTMB, whose automatic
# derivatives are the reference for the analytic ones of phyr: for test-rtmb.R (which sources
# this file) and for the longer comparisons of data-raw/rtmb-check. They are written from the
# definitions of the models, without the code of phyr. To be sourced in an environment where
# the functions of RTMB (solve(), determinant(), dnorm(), ...) are found first.

# Families ----
#
# Log densities, one value per observation, constants included: function(eta, phi, y, n, Z).
# phi: the parameters as phyr estimates them (dispersions 1 / theta, 1 / shape,
# 1 / precision; the odds of zero inflation, or the coefficients of the ziformula, with model
# matrix Z).

ref_softplus <- function(x) logspace_add(0 * x, x) # log(1 + exp(x))
ref_binomial <- function(eta, y, n) base::lchoose(n, y) - y * ref_softplus(-eta) - (n - y) * ref_softplus(eta)
ref_poisson <- function(eta, y) y * eta - exp(eta) - base::lgamma(y + 1)
ref_nbinomial <- function(eta, y, phi) {
  theta <- 1 / phi
  lgamma(y + theta) - lgamma(theta) - base::lgamma(y + 1) - theta * log(1 + phi * exp(eta)) +
    y * (log(phi) + eta - log(1 + phi * exp(eta)))
}
ref_lbeta <- function(a, b) lgamma(a) + lgamma(b) - lgamma(a + b)
ref_beta <- function(eta, y, precision) {
  a <- precision / (1 + exp(-eta))
  b <- precision / (1 + exp(eta))
  -ref_lbeta(a, b) + (a - 1) * log(y) + (b - 1) * log1p(-y)
}
# zero inflation, from the log density of the counts and the logit of zi
ref_zero_inflated <- function(log.count, y, logit.zi) {
  log.zero <- -ref_softplus(-logit.zi) + 0 * log.count
  out <- log.count - ref_softplus(logit.zi)
  zero <- which(y == 0)
  out[zero] <- logspace_add(log.zero[zero], out[zero])
  out
}
ref_logit_zi <- function(phi, Z) if (is.null(Z)) log(phi[1]) else as.vector(Z %*% phi)

ref_density <- function(family, link = "logit") {
  "[<-" <- RTMB::ADoverload("[<-")
  switch(family,
    binomial = switch(link,
      logit = function(eta, phi, y, n, Z) ref_binomial(eta, y, n),
      probit = function(eta, phi, y, n, Z) base::lchoose(n, y) + y * log(pnorm(eta)) + (n - y) * log(pnorm(-eta)),
      cloglog = function(eta, phi, y, n, Z) base::lchoose(n, y) + y * log(1 - exp(-exp(eta))) - (n - y) * exp(eta)),
    poisson = function(eta, phi, y, n, Z) ref_poisson(eta, y),
    nbinomial = function(eta, phi, y, n, Z) ref_nbinomial(eta, y, phi[1]),
    Gamma = function(eta, phi, y, n, Z) {
      shape <- 1 / phi[1]
      # (log(y / mu) - y / mu + 1 without cancellation, and for very large shapes, the
      # series of the normalizing constant: option large.shape, for data-raw/rtmb-check)
      r <- log(y) - eta
      const <- if (isTRUE(getOption("large.shape"))) {
        0.5 * log(shape / (2 * pi)) - 1 / (12 * shape) + 1 / (360 * shape^3)
      } else {
        shape * log(shape) - shape - lgamma(shape)
      }
      const - log(y) - shape * (expm1(r) - r)
    },
    beta = function(eta, phi, y, n, Z) ref_beta(eta, y, 1 / phi[1]),
    betabinomial = function(eta, phi, y, n, Z) {
      a <- 1 / phi[1] / (1 + exp(-eta))
      b <- 1 / phi[1] / (1 + exp(eta))
      base::lchoose(n, y) + ref_lbeta(y + a, n - y + b) - ref_lbeta(a, b)
    },
    # (phi: 1 / precision, the first cutpoint, and the log of the difference of the second one)
    ordbeta = function(eta, phi, y, n, Z) {
      cut0 <- phi[2]
      cut1 <- cut0 + exp(phi[3])
      out <- 0 * eta
      zero <- which(y == 0)
      one <- which(y == 1)
      inside <- which(y > 0 & y < 1)
      out[zero] <- -ref_softplus(eta[zero] - cut0)
      out[one] <- -ref_softplus(-(eta[one] - cut1))
      out[inside] <- log(1 / (1 + exp(-(eta[inside] - cut0))) - 1 / (1 + exp(-(eta[inside] - cut1)))) +
        ref_beta(eta[inside], y[inside], 1 / phi[1])
      out
    },
    # (y: the number of the category; phi: the logs of the differences of the cutpoints, the
    # first of which is zero)
    ordinal = function(eta, phi, y, n, Z) {
      at.or.below <- function(k) { # P(y <= k)
        if (k == 0) return(0 * eta)
        if (k > length(phi) + 1) return(0 * eta + 1)
        cut.value <- if (k == 1) 0 else sum(exp(phi[seq_len(k - 1)]))
        1 / (1 + exp(eta - cut.value))
      }
      out <- 0 * eta
      for (k in seq_len(length(phi) + 2)) {
        i <- which(y == k)
        if (length(i)) out[i] <- log(at.or.below(k)[i] - at.or.below(k - 1)[i])
      }
      out
    },
    # (phi: the log of the dispersion, and the logit of the power minus one) The distribution
    # of the sum of N gamma variables, N ~ poisson: the sum over N
    tweedie = function(eta, phi, y, n, Z) {
      dispersion <- exp(phi[1])
      power <- 1 + 1 / (1 + exp(-phi[2]))
      mu <- exp(eta)
      rate <- mu^(2 - power) / (dispersion * (2 - power))
      shape <- (2 - power) / (power - 1)
      scale <- dispersion * (power - 1) * mu^(power - 1)
      out <- -rate
      i <- which(y > 0)
      if (length(i)) {
        total <- NULL
        for (N in seq_len(getOption("tweedie.terms", 150))) {
          term <- N * log(rate[i]) - base::lgamma(N + 1) + (N * shape - 1) * log(y[i]) - y[i] / scale[i] -
            lgamma(N * shape) - N * shape * log(scale[i])
          total <- if (is.null(total)) term else logspace_add(total, term)
        }
        out[i] <- out[i] + total
      }
      out
    },
    # (phi: 1 / shape, then the zero probability as in the zero-inflated families)
    hurdle.Gamma = function(eta, phi, y, n, Z) {
      logit.zi <- ref_logit_zi(phi[-1], Z) + 0 * eta
      shape <- 1 / phi[1]
      out <- -ref_softplus(-logit.zi)
      i <- which(y > 0)
      out[i] <- -ref_softplus(logit.zi[i]) + shape * log(shape) - lgamma(shape) + (shape - 1) * log(y[i]) -
        shape * (eta[i] + y[i] * exp(-eta[i]))
      out
    },
    zeroinflated.poisson = function(eta, phi, y, n, Z) ref_zero_inflated(ref_poisson(eta, y), y, ref_logit_zi(phi, Z)),
    zeroinflated.nbinomial = function(eta, phi, y, n, Z) {
      ref_zero_inflated(ref_nbinomial(eta, y, phi[1]), y, ref_logit_zi(phi[-1], Z))
    },
    zeroinflated.binomial = function(eta, phi, y, n, Z) {
      ref_zero_inflated(ref_binomial(eta, y, n), y, ref_logit_zi(phi, Z))
    },
    stop(family)
  )
}

# With 1|obs (its variance is the last element of phi) integrated out of the distribution of
# the counts, by the trapezoidal rule on a fine grid
ref_density_obs <- function(family) {
  z <- seq(-10, 10, by = 0.05)
  log.weights <- stats::dnorm(z, log = TRUE) + log(0.05)
  function(eta, phi, y, n, Z) {
    k <- length(phi)
    sd <- sqrt(phi[k])
    count <- if (family == "zeroinflated.poisson") function(e) ref_poisson(e, y) else function(e) ref_binomial(e, y, n)
    total <- count(eta + sd * z[1]) + log.weights[1]
    for (j in 2:length(z)) total <- logspace_add(total, count(eta + sd * z[j]) + log.weights[j])
    ref_zero_inflated(total, y, ref_logit_zi(phi[seq_len(k - 1)], Z))
  }
}

# The derivatives of the log densities that the Laplace code uses (see pglmm-family.R): the
# score g, w = -d g / d eta and dw / d eta of each observation, and the derivatives over phi
# of the sum (lphi), of g and of w. Each observation has its own eta, so that the gradients of
# sums are those of the observations. wt: prior weights
ref_family_derivatives <- function(density, eta, phi, y, n, Z = NULL, wt = 1) {
  N <- length(eta)
  i <- seq_len(N)
  at <- c(eta, phi)
  gradient_of <- function(f) MakeTape(f, at)$jacfun()
  value <- MakeTape(function(p) sum(wt * density(p[i], p[N + seq_along(phi)], y, n, Z)), at)
  g <- value$jacfun()
  w <- gradient_of(function(p) -sum(g(p)[i]))
  dw <- gradient_of(function(p) sum(w(p)[i]))
  out <- list(logp = value(at), g = g(at)[i], w = w(at)[i], dw = dw(at)[i])
  if (length(phi)) {
    out$lphi <- g(at)[N + seq_along(phi)]
    over <- lapply(seq_along(phi), function(k) {
      dg <- gradient_of(function(p) g(p)[N + k])
      list(g = dg(at)[i], w = -gradient_of(function(p) sum(dg(p)[i]))(at)[i])
    })
    out$gphi <- vapply(over, `[[`, numeric(N), "g")
    out$wphi <- vapply(over, `[[`, numeric(N), "w")
  }
  out
}

# Random terms ----

# The values of a variable (sp: a phylogeny, site: a mesh of pglmm_mesh(), year: AR1 times;
# without __: independent levels) of the data d: their number q, the rows A of the
# observations, and their precision (P) and covariance (C) matrices for the parameter of the
# variable (what), the log of the range or the atanh of the correlation over the smallest step.
ref_variable <- function(variable, d, tree, mesh) {
  if (is.na(variable)) {
    one <- function(par) base::diag(1)
    return(list(q = 1, A = matrix(1, nrow(d), 1), P = one, C = one))
  }
  group <- sub("__$", "", variable)
  levels <- switch(group, sp = tree$tip.label, site = sort(unique(d$site)), year = sort(unique(d$year)))
  q <- length(levels)
  Z <- base::diag(q)[match(d[[group]], levels), , drop = FALSE]
  if (group == variable) {
    identity <- function(par) base::diag(q)
    return(list(q = q, A = Z, P = identity, C = identity))
  }
  if (group == "sp") {
    V <- ape::vcv(tree)[levels, levels]
    V <- V / mean(base::diag(V))
    P <- base::solve(V)
    return(list(q = q, A = Z, P = function(par) P, C = function(par) V))
  }
  if (group == "site") {
    fem <- lapply(mesh$fem[c("c0", "g1", "g2")], as.matrix)
    Q <- function(par) {
      kappa2 <- 8 * exp(-2 * par)
      (kappa2 * fem$c0 + 2 * fem$g1 + (1 / kappa2) * fem$g2) / (4 * pi)
    }
    A <- as.matrix(phyr:::pglmm_mesh_A(mesh$mesh, as.matrix(d[c("X", "Y")])))
    return(list(q = ncol(A), A = A, P = Q, C = function(par) solve(Q(par)), what = "log.range"))
  }
  lag <- abs(outer(levels, levels, "-"))
  step <- min(diff(levels))
  lag <- lag / step
  # (negative correlations: for whole steps of one unit only)
  whole <- step == 1 && all(abs(lag - round(lag)) < 1e-8)
  C <- function(par) {
    "[<-" <- RTMB::ADoverload("[<-")
    rho <- tanh(par)
    out <- 0 * rho * base::diag(q)
    for (a in seq_len(q)) {
      for (b in seq_len(q)) {
        out[a, b] <- if (a == b) {
          1 + 0 * rho
        } else if (whole) {
          Reduce(`*`, rep(list(rho), round(lag[a, b])))
        } else {
          exp(lag[a, b] * log(rho))
        }
      }
    }
    out
  }
  list(q = q, A = Z, P = function(par) solve(C(par)), C = C, what = "atanh.rho")
}

# The random terms with the names names.terms ("1|sp__@site", "x|sp") for the data d. fields:
# the parameters of the terms, a list of list(k = the first term, names = the names of the
# parameters, at = their positions in the vector of parameters); those named "atanh.cor" are
# the correlations of the terms k and k + 1.
ref_terms <- function(names.terms, fields, d, tree = NULL, mesh = NULL) {
  terms <- lapply(strsplit(names.terms, "|", fixed = TRUE), function(z) {
    groups <- strsplit(z[2], "@", fixed = TRUE)[[1]]
    list(x = if (z[1] == "1") rep(1, nrow(d)) else d[[z[1]]], par1 = 0, par2 = 0,
         v1 = ref_variable(groups[1], d, tree, mesh), v2 = ref_variable(groups[2], d, tree, mesh))
  })
  pairs <- list()
  for (f in fields) {
    for (l in seq_along(f$names)) {
      if (f$names[l] == "atanh.cor") {
        pairs[[length(pairs) + 1]] <- c(f$k, f$k + 1, f$at[l])
      } else {
        for (v in 1:2) if (identical(terms[[f$k]][[paste0("v", v)]]$what, f$names[l])) terms[[f$k]][[paste0("par", v)]] <- f$at[l]
      }
    }
  }
  list(terms = terms, pairs = pairs)
}
ref_pick <- function(par, k) if (k > 0) par[k] else 0
ref_logdet <- function(M) determinant(M, logarithm = TRUE)$modulus

# Models ----

# Minus the (restricted) log-likelihood of a gaussian model, with the fixed effects and the
# residual variance s2 profiled out, without the constant log(2 pi) terms: a function of the
# standard deviations of the terms relative to the residual one and of the parameters of the
# terms, from V / s2 = W^-1 + sum of the covariance matrices of the terms
ref_gaussian <- function(random, X, y, REML, wt = NULL) {
  n <- length(y)
  n.terms <- length(random$terms)
  W.inv <- base::diag(if (is.null(wt)) rep(1, n) else 1 / wt)
  m <- n - if (REML) ncol(X) else 0
  function(p) {
    sd <- p[seq_len(n.terms)]
    par <- p[-seq_len(n.terms)]
    cov_of <- function(z) {
      (z$v1$A %*% z$v1$C(ref_pick(par, z$par1)) %*% t(z$v1$A)) * (z$v2$A %*% z$v2$C(ref_pick(par, z$par2)) %*% t(z$v2$A))
    }
    V <- W.inv + 0 * p[1]
    for (k in seq_len(n.terms)) {
      z <- random$terms[[k]]
      V <- V + sd[k]^2 * cov_of(z) * base::outer(z$x, z$x)
    }
    for (pair in random$pairs) {
      x1 <- random$terms[[pair[1]]]$x
      x2 <- random$terms[[pair[2]]]$x
      V <- V + tanh(par[pair[3]]) * sd[pair[1]] * sd[pair[2]] * cov_of(random$terms[[pair[1]]]) *
        (base::outer(x1, x2) + base::outer(x2, x1))
    }
    V.inv <- solve(V)
    XtVi <- t(X) %*% V.inv
    XtViX <- XtVi %*% X
    XtViy <- XtVi %*% y
    rss <- sum(y * as.vector(V.inv %*% y)) - sum(as.vector(XtViy) * as.vector(solve(XtViX) %*% XtViy))
    0.5 * (m * log(rss / m) + ref_logdet(V) + m + if (REML) ref_logdet(XtViX) else 0)
  }
}

# Minus the log of the joint density of the response and the random effects, for
# RTMB::MakeADFun(random = ...): a function of the list of the fixed effects b, the standard
# deviations sd, the parameters of the terms par, the dispersions phi, the variance s2 of
# 1|obs, the values of the terms u1, u2, ... (matrices) and of 1|obs, o
ref_joint <- function(random, X, y, density, size = rep(1, length(y)), wt = 1, offset = 0, Z = NULL) {
  function(p) {
    eta <- as.vector(X %*% p$b) + offset
    out <- 0
    in.pairs <- unlist(lapply(random$pairs, `[`, 1:2))
    for (k in seq_along(random$terms)) {
      z <- random$terms[[k]]
      u <- p[[paste0("u", k)]]
      eta <- eta + p$sd[k] * z$x * rowSums((z$v1$A %*% u) * z$v2$A)
      out <- out + 0.5 * length(u) * log(2 * pi)
      if (k %in% in.pairs) next
      P1 <- z$v1$P(ref_pick(p$par, z$par1))
      P2 <- z$v2$P(ref_pick(p$par, z$par2))
      out <- out + 0.5 * sum((P1 %*% u %*% P2) * u) - 0.5 * (z$v2$q * ref_logdet(P1) + z$v1$q * ref_logdet(P2))
    }
    for (pair in random$pairs) {
      r <- tanh(p$par[pair[3]])
      P <- random$terms[[pair[1]]]$v1$P(0)
      u1 <- p[[paste0("u", pair[1])]]
      u2 <- p[[paste0("u", pair[2])]]
      out <- out + 0.5 * (sum(u1 * (P %*% u1)) + sum(u2 * (P %*% u2)) - 2 * r * sum(u1 * (P %*% u2))) / (1 - r^2) +
        0.5 * nrow(P) * log(1 - r^2) - as.numeric(ref_logdet(P))
    }
    if (!is.null(p$o)) {
      eta <- eta + sqrt(p$s2) * p$o
      out <- out - sum(dnorm(p$o, log = TRUE))
    }
    out - sum(wt * density(eta, p$phi, y, size, Z))
  }
}

# The Laplace approximation of ref_joint() (minus the log-likelihood) and its gradient at the
# parameters p, a list(b, sd, par, phi, s2) without the elements that the model does not have
ref_laplace <- function(joint, random, p, REML) {
  p <- p[lengths(p) > 0]
  u <- lapply(random$terms, function(z) matrix(0, z$v1$q, z$v2$q))
  names(u) <- paste0("u", seq_along(u))
  n <- nrow(random$terms[[1]]$v1$A)
  random.names <- c(names(u), if (length(p$s2)) "o", if (REML) "b")
  obj <- suppressWarnings(MakeADFun(joint, c(p, u, if (length(p$s2)) list(o = numeric(n))), random = random.names,
                                    silent = TRUE, inner.control = list(tol = 1e-12, tol10 = 0, maxit = 200)))
  list(value = as.numeric(obj$fn(obj$par)), gradient = split(as.vector(obj$gr(obj$par)), names(obj$par)))
}
