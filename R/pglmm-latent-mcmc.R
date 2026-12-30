# Intervals of the covariances of latent factors: draws from the posterior distribution ----
#
# The intervals of pglmm_associations() are quantiles of Lambda Lambda' over draws of a Markov
# chain with the posterior distribution of the model with k factors. A normal approximation at
# the mode is not good enough: with binary data of few sites, the loadings at the mode are too
# close to zero (as is the standard deviation of their prior chosen from the data), and so
# were 90% intervals (dev/latent-factors/intervals).
#
# The parameters are x = (fixed effects, effects v of the random terms), o (1|obs), the scores F,
# the loadings Lambda, the standard deviation of their prior and its phylogenetic signal,
# the standard deviations theta of the terms, and the dispersion phi, with flat priors for the
# fixed effects, the standard deviations and phi (within their bounds). Each block is
# updated given the others, by a Metropolis-Hastings step whose proposal
#   y ~ N(x + a H^-1 grad(x), (2 a - a^2) H^-1)
# has the posterior distribution for a normal density of precision H, for any 0 < a <= 1. H uses
# fixed weights w0 of the observations (at the mode, and then their means over the first
# iterations), and thus does not depend on the block itself. The scores of the sites are independent given the rest, and so are the
# loadings of the species (without phylogenetic signal): each has its own acceptance.

# The log density of each observation (up to constants), a function of eta and phi. The
# functions of the families (pglmm_family_spec()) only give the sum
pglmm_latent_row_logp <- function(lap, wt = NULL) {
  y <- lap$Y
  size <- if (is.null(lap$size)) rep(1, length(y)) else lap$size
  if (is.null(wt)) wt <- 1
  spec <- lap$spec
  link <- spec$link
  switch(if (identical(spec$disp$name, "log.sd")) "gaussian" else lap$family,
    gaussian = function(eta, phi) -phi - 0.5 * wt * exp(-2 * phi) * (y - eta)^2,
    poisson = function(eta, phi) wt * (y * eta - exp(eta)),
    binomial = {
      if (identical(link, "logit")) {
        function(eta, phi) y * eta + size * stats::plogis(-eta, log.p = TRUE)
      } else if (identical(link, "probit")) {
        function(eta, phi) y * stats::pnorm(eta, log.p = TRUE) + (size - y) * stats::pnorm(-eta, log.p = TRUE)
      } else {
        # (cloglog; log(p) = log(1 - exp(-exp(eta))))
        function(eta, phi) ifelse(y > 0, y * log(-expm1(-exp(eta))), 0) - (size - y) * exp(eta)
      }
    },
    betabinomial = function(eta, phi) {
      if (phi < 1e-8) return(y * eta + size * stats::plogis(-eta, log.p = TRUE) + lchoose(size, y))
      a <- stats::plogis(eta) / phi
      b <- stats::plogis(-eta) / phi
      lchoose(size, y) + lbeta(y + a, size - y + b) - lbeta(a, b)
    },
    nbinomial = function(eta, phi) wt * stats::dnbinom(y, size = 1 / phi, mu = exp(eta), log = TRUE),
    Gamma = function(eta, phi) wt * stats::dgamma(y, shape = 1 / phi, scale = exp(eta) * phi, log = TRUE),
    beta = function(eta, phi) wt * stats::dbeta(y, stats::plogis(eta) / phi, stats::plogis(-eta) / phi, log = TRUE),
    ordbeta = {
      zero <- which(y <= 0)
      one <- which(y >= 1)
      inside <- which(y > 0 & y < 1)
      wt <- rep_len(wt, length(y))
      function(eta, phi) {
        cut <- spec$disp$value(phi)[-1]
        out <- numeric(length(eta))
        out[zero] <- stats::plogis(cut[1] - eta[zero], log.p = TRUE)
        out[one] <- stats::plogis(eta[one] - cut[2], log.p = TRUE)
        e <- eta[inside]
        # (the probability of a value between 0 and 1: a difference of two plogis())
        out[inside] <- stats::plogis(e - cut[1], log.p = TRUE) + stats::plogis(cut[2] - e, log.p = TRUE) +
          log(-expm1(cut[1] - cut[2])) +
          stats::dbeta(y[inside], stats::plogis(e) / phi[1], stats::plogis(-e) / phi[1], log = TRUE)
        wt * out
      }
    }
  )
}

# Cholesky factors of many k x k matrices (A: a matrix with one of them per row, by column), and their use
pglmm_batch_chol <- function(A, k) {
  U <- A
  at <- function(i, j) (j - 1L) * k + i
  for (j in seq_len(k)) {
    for (i in seq_len(j)) {
      s <- A[, at(i, j)]
      for (l in seq_len(i - 1L)) s <- s - U[, at(l, i)] * U[, at(l, j)]
      U[, at(i, j)] <- if (i == j) sqrt(s) else s / U[, at(i, i)]
    }
  }
  U
}
# U^-T b (transpose) or U^-1 b, by row
pglmm_batch_solve <- function(U, b, k, transpose) {
  at <- function(i, j) (j - 1L) * k + i
  for (i in if (transpose) seq_len(k) else rev(seq_len(k))) {
    for (l in if (transpose) seq_len(i - 1L) else seq_len(k)[-seq_len(i)]) {
      b[, i] <- b[, i] - (if (transpose) U[, at(l, i)] else U[, at(i, l)]) * b[, l]
    }
    b[, i] <- b[, i] / U[, at(i, i)]
  }
  b
}
# U b, by row
pglmm_batch_mult <- function(U, b, k) {
  out <- b
  for (i in seq_len(k)) {
    out[, i] <- 0
    for (l in i:k) out[, i] <- out[, i] + U[, (l - 1L) * k + i] * b[, l]
  }
  out
}
# n.draws draws of Lambda Lambda' (its lower triangle, by column, one draw per column), after
# burn iterations, one every thin
pglmm_latent_mcmc <- function(object, n.draws = 1000, thin = 2, burn = 500, sd.max = 3) {
  k <- object$latent$k
  at.fit <- object$objective$at(object$par)
  lap <- at.fit$lap
  setup <- lap$pre
  current <- at.fit$md$cur
  if (setup$qa > setup$q) phyr_abort("internal error: auxiliary variables in a model with latent factors")
  n <- lap$n
  logp <- pglmm_latent_row_logp(lap, pglmm_laplace_wt(object$base))
  data <- object$base$data
  species <- as.integer(factor(data[[object$latent$species]], levels = rownames(object$loadings)))
  site <- as.integer(factor(data[[object$latent$site]], levels = rownames(object$scores)))
  with.loading <- which(!is.na(species))
  all.rows <- length(with.loading) == n
  sp <- species[with.loading]
  st <- site[with.loading]
  m <- nrow(object$loadings)
  n.site <- nrow(object$scores)
  part <- object$objective$part
  n.terms <- lap$nt - k
  base.cols <- unlist(setup$cols[seq_len(n.terms)])
  term.of.col <- setup$term.of.col[base.cols]
  Z <- setup$Z[, base.cols, drop = FALSE]
  M.pattern <- setup$M
  M.pattern@x <- setup$qx
  Q <- as(as(M.pattern, "generalMatrix"), "CsparseMatrix")[base.cols, base.cols, drop = FALSE]
  theta <- abs(unname(at.fit$ss[seq_len(n.terms)]))
  s.obs <- if (lap$has.obs) abs(unname(at.fit$ss[lap$nt + 1L])) else 0
  phi <- at.fit$phi
  p <- lap$p
  w0 <- pmax(current$w, 1e-6 * max(current$w))
  beta <- current$beta
  v <- current$v[base.cols]
  o <- rep_len(current$o, n)
  loadings <- matrix(object$par[part$loadings], ncol = k)
  scores <- matrix(current$v[unlist(setup$cols[n.terms + seq_len(k)])], ncol = k)
  # the prior of the loadings: sd in the units of the fit
  sd.fixed <- !is.null(object$latent$prior.sd)
  prior.sd <- object$prior.sd / object$unit.y
  sd.max <- sd.max * if (identical(lap$spec$link, "logit")) 1.8 else 1
  signals <- if (!isTRUE(object$latent$phylo)) 0 else if (!is.null(object$latent$signal)) object$latent$signal else c(0, 0.5, 0.95)
  prior.cors <- if (isTRUE(object$latent$phylo)) {
    C <- pglmm_latent_species_cor(object$latent$covariance, rownames(object$loadings), object$latent$fitted)
    lapply(signals, function(s) pglmm_latent_prior_cor(C, s))
  } else {
    list(NULL)
  }
  i.signal <- if (length(signals) > 1) match(object$signal, signals) else 1L
  prior_times <- function(L, cor) if (is.null(cor)) L else cor$inverse %*% L

  # the block x of the fixed effects and of the standardized effects v of the random terms (their
  # values divided by theta, whose prior does not depend on theta): the precision H = A' W0 A +
  # blockdiag(0, Q), with A = (X, Z theta), and its Cholesky factorization P'LL'P, are computed again
  # when theta changes (theta is given in the update of x). w0: at the mode, and then the mean
  # weights over the first iterations (those of rare species differ much from those at the mode)
  X <- lap$X
  q <- length(base.cols)
  design <- cbind(as(Matrix::Matrix(X, sparse = TRUE), "CsparseMatrix"), Z)
  prior.H <- Matrix::forceSymmetric(Matrix::bdiag(Matrix::Diagonal(p, 1e-8), Q), uplo = "U")
  dense <- ncol(design) <= 150
  # the values of A' W0 A for theta = 1 and of the prior, on the pattern of H
  weighted_design <- function() {
    products <- Matrix::forceSymmetric(Matrix::crossprod(design * sqrt(w0 / (1 + s.obs^2 * w0))), uplo = "U")
    if (dense) return(list(products = as.matrix(products), prior = as.matrix(prior.H)))
    pattern <- as(as(products, "TsparseMatrix"), "generalMatrix")
    other <- as(as(prior.H, "TsparseMatrix"), "generalMatrix")
    upper <- function(z) z@i <= z@j
    entries <- function(x1, x2) {
      Matrix::sparseMatrix(i = c(pattern@i[upper(pattern)], other@i[upper(other)]), j = c(pattern@j[upper(pattern)], other@j[upper(other)]),
                           x = c(x1 * pattern@x[upper(pattern)], x2 * other@x[upper(other)]), dims = dim(prior.H), symmetric = TRUE, index1 = FALSE)
    }
    H <- entries(1, 1)
    list(H = H, i = H@i + 1L, j = rep.int(seq_len(ncol(H)), diff(H@p)), products = entries(1, 0)@x, prior = entries(0, 1)@x,
         L = Matrix::Cholesky(H, LDL = FALSE, perm = TRUE))
  }
  factor_H <- function(theta) {
    unit <- unit_x(theta)
    if (dense) {
      R <- chol(parts.H$products * tcrossprod(unit) + parts.H$prior)
      return(list(solve = function(b) backsolve(R, backsolve(R, b, transpose = TRUE)), draw = function(z) backsolve(R, z),
                  square = function(d) sum((R %*% d)^2)))
    }
    H <- parts.H$H
    H@x <- parts.H$products * unit[parts.H$i] * unit[parts.H$j] + parts.H$prior
    L <- Matrix::update(parts.H$L, H)
    H.general <- as(as(H, "generalMatrix"), "CsparseMatrix")
    list(solve = function(b) as.vector(Matrix::solve(L, b, system = "A")),
         draw = function(z) as.vector(Matrix::solve(L, Matrix::solve(L, z, system = "Lt"), system = "Pt")),
         square = function(d) sum(d * pglmm_spmv(H.general, d)))
  }
  unit_x <- function(theta) c(rep(1, p), theta[term.of.col])
  parts.H <- weighted_design()
  theta <- pmax(theta, 0.02)
  x <- c(beta, v)
  x.random <- p + seq_len(q)
  Q_times <- function(x) c(numeric(p), pglmm_spmv(Q, x[x.random]))
  sum.w <- 0

  eta.x <- as.vector(pglmm_spmv(design, unit_x(theta) * x))
  factor_part <- function(loadings, scores) {
    out <- numeric(n)
    out[with.loading] <- latent_row_products_cpp(loadings, scores, sp, st)
    out
  }
  eta.f <- factor_part(loadings, scores)
  eta <- eta.x + eta.f + o + lap$offset
  l <- logp(eta, phi)
  g <- lap$fam(eta, phi)$g
  w1 <- w0[with.loading]

  # step sizes, adapted during the first iterations
  # (and then their geometric means over the second half of these)
  a <- c(x = 0.8, scores = 1, loadings = 1)
  log.sizes <- 0
  target <- c(x = 0.7, scores = 0.8, loadings = 0.8)
  step <- c(rep(0.2, n.terms), if (lap$has.obs) 0.2, rep(0.1, lap$ndisp))
  adapt <- function(size, accepted, goal, i, max.size = Inf) min(max.size, size * exp((accepted - goal) * 5 / (5 + i)^0.6))
  noise <- function(a) sqrt(2 * a - a^2)
  # (the log ratio of the densities of the proposal and of its reverse, with delta = new - old:
  # (|delta - a H^-1 grad(old)|^2 - |delta + a H^-1 grad(new)|^2) / (2 (2 a - a^2)), in the norm of H)
  lower <- lap$disp.lower
  low <- lower.tri(diag(m), diag = TRUE)
  out <- matrix(0, sum(low), n.draws)
  trace <- matrix(0, n.draws, 3, dimnames = list(NULL, c("sd", "signal", "variance")))
  beta <- matrix(0, p, n.draws) # (of the scaled X)
  rates <- numeric(3)
  n.iter <- burn + n.draws * thin
  for (iteration in seq_len(n.iter)) {
    burning <- iteration <= burn
    # fixed and random effects
    H <- factor_H(theta)
    unit <- unit_x(theta)
    Qx <- Q_times(x)
    grad <- unit * pglmm_sptmv(design, g) - Qx
    move <- H$solve(grad)
    delta <- a[["x"]] * move + noise(a[["x"]]) * H$draw(stats::rnorm(p + q))
    x.new <- x + delta
    eta.x.new <- as.vector(pglmm_spmv(design, unit * x.new))
    eta.new <- eta + eta.x.new - eta.x
    l.new <- logp(eta.new, phi)
    rate <- 0
    if (all(is.finite(l.new))) {
      g.new <- lap$fam(eta.new, phi)$g
      Qx.new <- Q_times(x.new)
      grad.new <- unit * pglmm_sptmv(design, g.new) - Qx.new
      log.ratio <- sum(l.new - l) + 0.5 * (sum(x * Qx) - sum(x.new * Qx.new)) +
        (H$square(delta - a[["x"]] * move) - H$square(delta + a[["x"]] * H$solve(grad.new))) / (2 * noise(a[["x"]])^2)
      if (is.finite(log.ratio)) {
        rate <- min(1, exp(log.ratio))
        if (stats::runif(1) < rate) {
          x <- x.new
          eta.x <- eta.x.new
          eta <- eta.new
          l <- l.new
          g <- g.new
        }
      }
    }
    if (burning) a[["x"]] <- adapt(a[["x"]], rate, target[["x"]], iteration, 1) else rates[1] <- rates[1] + rate

    # 1|obs: one value per observation
    if (lap$has.obs) {
      precision <- w0 + 1 / s.obs^2
      o.new <- o + (g - o / s.obs^2) / precision + stats::rnorm(n) / sqrt(precision)
      eta.new <- eta + o.new - o
      l.new <- logp(eta.new, phi)
      g.new <- lap$fam(eta.new, phi)$g
      delta <- o.new - o
      log.ratio <- l.new - l + 0.5 * (o^2 - o.new^2) / s.obs^2 +
        0.5 * precision * ((delta - (g - o / s.obs^2) / precision)^2 - (delta + (g.new - o.new / s.obs^2) / precision)^2)
      take <- which(log(stats::runif(n)) < log.ratio)
      o[take] <- o.new[take]
      eta[take] <- eta.new[take]
      l[take] <- l.new[take]
      g[take] <- g.new[take]
    }

    # scores (by site), then loadings (by species, or all together with phylogenetic signal)
    for (block in c("scores", "loadings")) {
      of.scores <- block == "scores"
      value <- if (of.scores) scores else loadings
      other <- if (of.scores) loadings else scores
      of.other <- if (of.scores) sp else st
      group <- if (of.scores) st else sp
      size <- nrow(value)
      cor <- if (of.scores) NULL else prior.cors[[i.signal]]
      precision <- if (of.scores) 1 else 1 / prior.sd^2
      products <- latent_group_crossprod_cpp(other, of.other, w1, group, size)
      gradient <- function(g, value) latent_group_score_cpp(other, of.other, g[with.loading], group, size) - precision * prior_times(value, cor)
      step.a <- a[[block]]
      z <- matrix(stats::rnorm(size * k), size)
      if (is.null(cor)) {
        diagonal <- (seq_len(k) - 1L) * k + seq_len(k)
        products[, diagonal] <- products[, diagonal] + precision
        U <- pglmm_batch_chol(products, k)
        solve_H <- function(b) pglmm_batch_solve(U, pglmm_batch_solve(U, b, k, TRUE), k, FALSE)
        draw <- pglmm_batch_solve(U, z, k, FALSE)
        square <- function(d) rowSums(pglmm_batch_mult(U, d, k)^2)
      } else {
        ab <- cbind(rep(seq_len(k), k), rep(seq_len(k), each = k))
        H.block <- kronecker(diag(k), cor$inverse * precision)
        at <- cbind(as.vector(outer(seq_len(size), (ab[, 1] - 1L) * size, "+")), as.vector(outer(seq_len(size), (ab[, 2] - 1L) * size, "+")))
        H.block[at] <- H.block[at] + as.vector(products)
        U <- chol(H.block)
        solve_H <- function(b) matrix(backsolve(U, backsolve(U, as.vector(b), transpose = TRUE)), size)
        draw <- matrix(backsolve(U, as.vector(z)), size)
        square <- function(d) sum((U %*% as.vector(d))^2)
      }
      move <- solve_H(gradient(g, value))
      delta <- step.a * move + noise(step.a) * draw
      value.new <- value + delta
      eta.f.new <- if (of.scores) factor_part(loadings, value.new) else factor_part(value.new, scores)
      eta.new <- eta + eta.f.new - eta.f
      l.new <- logp(eta.new, phi)
      g.new <- lap$fam(eta.new, phi)$g
      move.new <- solve_H(gradient(g.new, value.new))
      prior <- -0.5 * precision * (value.new * prior_times(value.new, cor) - value * prior_times(value, cor))
      proposal <- (square(delta - step.a * move) - square(delta + step.a * move.new)) / (2 * noise(step.a)^2)
      change <- (l.new - l)[with.loading]
      log.ratio <- if (is.null(cor)) pglmm_sum_by(change, group, size) + rowSums(prior) + proposal else sum(change) + sum(prior) + proposal
      log.ratio[!is.finite(log.ratio)] <- -Inf
      rate <- mean(pmin(1, exp(log.ratio)))
      yes <- log(stats::runif(length(log.ratio))) < log.ratio
      if (!is.null(cor)) yes <- rep(yes, size)
      if (any(yes)) {
        value[yes, ] <- value.new[yes, ]
        rows <- with.loading[yes[group]]
        eta[rows] <- eta.new[rows]
        eta.f[rows] <- eta.f.new[rows]
        l[rows] <- l.new[rows]
        g[rows] <- g.new[rows]
        if (of.scores) scores <- value else loadings <- value
      }
      if (burning) a[[block]] <- adapt(step.a, rate, target[[block]], iteration, 1) else rates[if (of.scores) 2 else 3] <- rates[if (of.scores) 2 else 3] + rate
    }

    # the scale of each factor (eta does not change): loadings c, scores / c
    for (j in seq_len(k)) {
      cor <- prior.cors[[i.signal]]
      c.new <- exp(stats::rnorm(1, 0, 0.2))
      ssq <- sum(loadings[, j] * prior_times(loadings[, j, drop = FALSE], cor)) / prior.sd^2
      log.ratio <- -0.5 * (c.new^2 - 1) * ssq - 0.5 * (1 / c.new^2 - 1) * sum(scores[, j]^2) + (m - n.site) * log(c.new)
      if (log(stats::runif(1)) < log.ratio) {
        loadings[, j] <- loadings[, j] * c.new
        scores[, j] <- scores[, j] / c.new
      }
    }
    # the prior of the loadings
    if (length(signals) > 1) {
      log.weight <- vapply(prior.cors, function(cor) {
        -0.5 * sum(loadings * prior_times(loadings, cor)) / prior.sd^2 - (if (is.null(cor)) 0 else 0.5 * k * cor$logdet)
      }, 1)
      i.signal <- sample.int(length(signals), 1, prob = exp(log.weight - max(log.weight)))
    }
    if (!sd.fixed) {
      # (given the loadings: 1 / sd^2 has a gamma distribution, with sd < sd.max)
      ssq <- sum(loadings * prior_times(loadings, prior.cors[[i.signal]]))
      shape <- (m * k - 1) / 2
      least <- stats::pgamma(1 / sd.max^2, shape, rate = ssq / 2)
      prior.sd <- max(1 / sqrt(max(stats::qgamma(least + stats::runif(1) * (1 - least), shape, rate = ssq / 2), 1 / sd.max^2)), 1e-4)
      # and the scale of all the loadings with it, scores / c
      c.new <- exp(stats::rnorm(1, 0, 0.2))
      log.ratio <- -0.5 * (1 / c.new^2 - 1) * sum(scores^2) + (1 - n.site * k) * log(c.new)
      if (prior.sd * c.new < sd.max && log(stats::runif(1)) < log.ratio) {
        prior.sd <- prior.sd * c.new
        loadings <- loadings * c.new
        scores <- scores / c.new
      }
    }
    # the standard deviations of the terms, and the dispersion
    for (t in seq_along(step)) {
      new <- NULL
      if (t <= n.terms) {
        # with the effects theta v fixed or, every second time, with v fixed
        old <- theta[t]
        new <- old * exp(stats::rnorm(1, 0, step[t]))
        cols <- p + which(term.of.col == t)
        if (iteration %% 2) {
          quad <- sum(x[cols] * Q_times(replace(0 * x, cols, x[cols]))[cols])
          log.ratio <- -0.5 * quad * (old^2 / new^2 - 1) + (1 - length(cols)) * log(new / old)
          rate <- min(1, exp(log.ratio))
          if (is.finite(rate) && stats::runif(1) < rate) {
            theta[t] <- new
            x[cols] <- x[cols] * old / new
          }
        } else {
          eta.x.new <- as.vector(pglmm_spmv(design, unit_x(replace(theta, t, new)) * x))
          eta.new <- eta + eta.x.new - eta.x
          l.new <- logp(eta.new, phi)
          rate <- min(1, exp(sum(l.new - l) + log(new / old)))
          if (is.finite(rate) && stats::runif(1) < rate) {
            theta[t] <- new
            eta.x <- eta.x.new
            eta <- eta.new
            l <- l.new
            g <- lap$fam(eta, phi)$g
          }
        }
      } else if (lap$has.obs && t == n.terms + 1L) {
        new <- s.obs * exp(stats::rnorm(1, 0, step[t]))
        rate <- min(1, exp(-0.5 * sum(o^2) * (1 / new^2 - 1 / s.obs^2) + (1 - n) * log(new / s.obs)))
        if (is.finite(rate) && stats::runif(1) < rate) s.obs <- new
      } else {
        j <- t - n.terms - lap$has.obs
        new <- phi
        new[j] <- phi[j] + stats::rnorm(1, 0, step[t])
        rate <- 0
        if (new[j] > lower[j]) {
          l.new <- logp(eta, new)
          rate <- min(1, exp(sum(l.new - l)))
          if (is.finite(rate) && stats::runif(1) < rate) {
            phi <- new
            l <- l.new
            g <- lap$fam(eta, phi)$g
          }
        }
      }
      if (burning && is.finite(rate)) step[t] <- adapt(step[t], rate, 0.4, iteration)
    }

    # (the weights and step sizes stay the same after the first iterations)
    if (burning) {
      if (iteration > burn / 2) log.sizes <- log.sizes + log(c(a, step))
      if (iteration == burn) {
        sizes <- exp(log.sizes / (burn - floor(burn / 2)))
        a[] <- sizes[seq_along(a)]
        step <- unname(sizes[-seq_along(a)])
      }
      sum.w <- sum.w + pmax(lap$fam(eta, phi)$w, 0)
      if (iteration %% (burn / 5) == 0 && iteration < burn) {
        w0 <- pmax(sum.w / (burn / 5), 1e-6 * max(sum.w / (burn / 5)))
        w1 <- w0[with.loading]
        parts.H <- weighted_design()
        sum.w <- 0
      }
    }
    if (!burning && (iteration - burn) %% thin == 0) {
      draw <- (iteration - burn) / thin
      omega <- tcrossprod(loadings)
      out[, draw] <- omega[low]
      beta[, draw] <- x[seq_len(p)]
      trace[draw, ] <- c(prior.sd, signals[i.signal], sum(diag(omega)))
    }
  }
  trace[, "sd"] <- object$unit.y * trace[, "sd"]
  list(cov = object$unit.y^2 * out, beta = object$unit.y * beta, trace = trace, accepted = c(rates / (n.iter - burn)), a = a, step = step)
}

# The draws, with a longer chain (up to 20 times) if they are worth less than 200 independent ones
pglmm_latent_chain <- function(object, n.draws) {
  thin <- 2
  repeat {
    chain <- pglmm_latent_mcmc(object, n.draws, thin = thin, burn = 250 * thin)
    chain$ess <- min(pglmm_chain_ess(chain$trace[, "variance"]), pglmm_chain_ess(chain$trace[, "sd"]))
    if (chain$ess >= min(200, n.draws / 5) || thin >= 40) return(chain)
    thin <- min(40, thin * max(2, ceiling(300 / chain$ess)))
  }
}

# The effective number of independent draws of the chain x, from its autocorrelations until the first below 0.05
pglmm_chain_ess <- function(x) {
  if (stats::var(x) == 0) return(length(x))
  autocorrelation <- stats::acf(x, plot = FALSE, lag.max = min(length(x) - 1, 500))$acf[-1]
  last <- which(autocorrelation < 0.05)[1]
  length(x) / (1 + 2 * sum(autocorrelation[seq_len(if (is.na(last)) length(autocorrelation) else last - 1)]))
}
