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
# loadings of the species (without phylogenetic signal): each has its own acceptance, as have the
# groups of large nested terms (pglmm_latent_split()). With little information, the loadings and
# the scores depend strongly on each other, so the scale of the loadings of each factor is also updated given
# the scores.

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

# The log density of each observation (l) and its derivative over eta (g), which is a function where it is not
# needed for all the proposals (gradient = FALSE) and takes time
pglmm_latent_rows <- function(lap, wt = NULL) {
  n <- length(lap$Y)
  family <- if (identical(lap$spec$disp$name, "log.sd")) "gaussian" else lap$family
  code <- match(family, c("binomial", "poisson", "gaussian")) - 1L
  if (is.na(code) || (family == "binomial" && !identical(lap$spec$link, "logit"))) {
    logp <- pglmm_latent_row_logp(lap, wt)
    return(function(eta, phi, gradient = TRUE) {
      list(l = logp(eta, phi), g = if (gradient) lap$fam(eta, phi)$g else function() lap$fam(eta, phi)$g)
    })
  }
  y <- as.numeric(lap$Y)
  size <- rep_len(as.numeric(if (is.null(lap$size)) 1 else lap$size), n)
  wt <- rep_len(as.numeric(if (is.null(wt)) 1 else wt), n)
  function(eta, phi, gradient = TRUE) latent_family_rows_cpp(eta, y, size, wt, code, if (length(phi)) phi[1] else 0)
}

# The group of each column of Z, for the terms that are updated by group: the connected components of the
# columns that share an observation or are correlated (Q). Zero for the other terms
pglmm_latent_split <- function(Z, Q, term.of.col, min.size = 200, min.groups = 5) {
  out <- integer(ncol(Z))
  if (ncol(Z) < 2 * min.size) return(out)
  components <- function(cols) {
    linked <- as(as(Matrix::crossprod(Z[, cols, drop = FALSE]), "generalMatrix"), "TsparseMatrix")
    prior <- as(as(Q[cols, cols, drop = FALSE], "generalMatrix"), "TsparseMatrix")
    i <- c(linked@i, prior@i) + 1L
    j <- c(linked@j, prior@j) + 1L
    label <- seq_along(cols)
    # (the smallest label among those linked to a column, until nothing changes)
    repeat {
      least <- label
      by.label <- order(label[j], decreasing = TRUE)
      least[i[by.label]] <- pmin(label[i[by.label]], label[j[by.label]])
      least <- pmin(least, label)
      least <- least[least]
      if (identical(least, label)) return(match(label, unique(label)))
      label <- least
    }
  }
  # from the largest term, as long as the groups stay as many
  size <- tabulate(term.of.col)
  chosen <- integer(0)
  n.groups <- 0
  for (t in order(size, decreasing = TRUE)) {
    if (size[t] < min.size) break
    cols <- which(term.of.col %in% c(chosen, t))
    group <- components(cols)
    if (max(group) < max(min.groups, n.groups)) next
    n.groups <- max(group)
    chosen <- c(chosen, t)
    out[] <- 0L
    out[cols] <- group
  }
  out
}

# A block of columns (cols) of the design matrix of the fixed and random effects, for pglmm_latent_mcmc(), whose
# proposals are accepted by group (group: that of each column; NULL: all together)
pglmm_latent_x_block <- function(design, prior.H, cols, group = NULL) {
  design <- design[, cols, drop = FALSE]
  prior.H <- Matrix::forceSymmetric(prior.H[cols, cols, drop = FALSE], uplo = "U")
  prior <- as(as(prior.H, "generalMatrix"), "CsparseMatrix")
  dense <- length(cols) <= 150
  parts <- NULL
  n.groups <- if (is.null(group)) 1L else max(group)
  if (is.null(group)) {
    row.group <- NULL
    sum_rows <- sum_cols <- sum
  } else {
    entries <- as(design, "TsparseMatrix")
    row.group <- integer(nrow(design))
    row.group[entries@i + 1L] <- group[entries@j + 1L]
    with.group <- which(row.group > 0)
    sum_rows <- function(x) pglmm_sum_by(x[with.group], row.group[with.group], n.groups)
    sum_cols <- function(x) pglmm_sum_by(x, group, n.groups)
  }
  # the values of A' W A for theta = 1 and of the prior, on the pattern of H
  weigh <- function(w) {
    products <- Matrix::forceSymmetric(Matrix::crossprod(design * sqrt(w)), uplo = "U")
    if (dense) {
      parts <<- list(products = as.matrix(products), prior = as.matrix(prior.H))
      return(invisible(NULL))
    }
    pattern <- as(as(products, "TsparseMatrix"), "generalMatrix")
    other <- as(as(prior.H, "TsparseMatrix"), "generalMatrix")
    upper <- function(z) z@i <= z@j
    entries <- function(x1, x2) {
      Matrix::sparseMatrix(i = c(pattern@i[upper(pattern)], other@i[upper(other)]), j = c(pattern@j[upper(pattern)], other@j[upper(other)]),
                           x = c(x1 * pattern@x[upper(pattern)], x2 * other@x[upper(other)]), dims = dim(prior.H), symmetric = TRUE, index1 = FALSE)
    }
    H <- entries(1, 1)
    parts <<- list(H = H, i = H@i + 1L, j = rep.int(seq_len(ncol(H)), diff(H@p)), products = entries(1, 0)@x, prior = entries(0, 1)@x,
                   L = Matrix::Cholesky(H, LDL = FALSE, perm = TRUE))
    invisible(NULL)
  }
  # solve(b) = H^-1 b, draw(z) = R^-1 z with H = R'R, and square(d) = d' H d (by group), for the
  # standard deviations unit of the columns of the whole design matrix
  factor <- function(unit) {
    unit <- unit[cols]
    if (dense) {
      H <- parts$products * tcrossprod(unit) + parts$prior
      R <- chol(H)
      return(list(solve = function(b) backsolve(R, backsolve(R, b, transpose = TRUE)), draw = function(z) backsolve(R, z),
                  square = function(d) sum_cols(d * as.vector(H %*% d))))
    }
    H <- parts$H
    H@x <- parts$products * unit[parts$i] * unit[parts$j] + parts$prior
    L <- Matrix::update(parts$L, H)
    list(solve = function(b) as.vector(Matrix::solve(L, b, system = "A")),
         draw = function(z) as.vector(Matrix::solve(L, Matrix::solve(L, z, system = "Lt"), system = "Pt")),
         square = function(d) sum_cols(d * as.vector(H %*% d)))
  }
  list(cols = cols, group = group, row.group = row.group, design = design, prior_times = function(x) as.vector(pglmm_spmv(prior, x)),
       sum_rows = sum_rows, sum_cols = sum_cols, weigh = weigh, factor = factor)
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
  density_at <- pglmm_latent_rows(lap, pglmm_laplace_wt(object$base))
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

  # the fixed effects and the standardized effects v of the random terms (their
  # values divided by theta, whose prior does not depend on theta), x: the precision H = A' W0 A +
  # blockdiag(0, Q), with A = (X, Z theta), and its Cholesky factorization P'LL'P, are computed again
  # when theta changes (theta is given in the update of x). w0: at the mode, and then the mean
  # weights over the first iterations (those of rare species differ much from those at the mode)
  # Large terms whose effects are independent among groups given the rest (e.g. the sites of
  # (1 | sp__@site)) are a second block, updated by group: the steps of thousands of effects accepted or not
  # together would be small
  X <- lap$X
  q <- length(base.cols)
  design <- cbind(as(Matrix::Matrix(X, sparse = TRUE), "CsparseMatrix"), Z)
  prior.H <- Matrix::forceSymmetric(Matrix::bdiag(Matrix::Diagonal(p, 1e-8), Q), uplo = "U")
  unit_x <- function(theta) c(rep(1, p), theta[term.of.col])
  split <- pglmm_latent_split(Z, Q, term.of.col)
  x.blocks <- list(x = pglmm_latent_x_block(design, prior.H, c(seq_len(p), p + which(split == 0))))
  if (any(split > 0)) x.blocks$groups <- pglmm_latent_x_block(design, prior.H, p + which(split > 0), split[split > 0])
  weigh_blocks <- function() lapply(x.blocks, function(block) block$weigh(w0 / (1 + s.obs^2 * w0)))
  weigh_blocks()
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
  eta <- eta.x + factor_part(loadings, scores) + o + lap$offset
  now <- density_at(eta, phi)
  l <- now$l
  g <- now$g
  w1 <- w0[with.loading]

  # step sizes, adapted during the first iterations
  # (and then their geometric means over the second half of these)
  a <- c(x = 0.8, groups = 0.8, scores = 1, loadings = 1)[c(names(x.blocks), "scores", "loadings")]
  log.sizes <- 0
  target <- c(x = 0.7, groups = 0.8, scores = 0.8, loadings = 0.8)
  step <- c(rep(0.2, n.terms), if (lap$has.obs) 0.2, rep(0.1, lap$ndisp))
  adapt <- function(size, accepted, goal, i, max.size = Inf) min(max.size, size * exp((accepted - goal) * 5 / (5 + i)^0.6))
  scale.step <- rep(0.3, k + 1)
  scale.moves <- seq_len(k + !sd.fixed)
  noise <- function(a) sqrt(2 * a - a^2)
  # (the log ratio of the densities of the proposal and of its reverse, with delta = new - old:
  # (|delta - a H^-1 grad(old)|^2 - |delta + a H^-1 grad(new)|^2) / (2 (2 a - a^2)), in the norm of H)
  lower <- lap$disp.lower
  low <- lower.tri(diag(m), diag = TRUE)
  out <- matrix(0, sum(low), n.draws)
  trace <- matrix(0, n.draws, 3, dimnames = list(NULL, c("sd", "signal", "variance")))
  beta <- matrix(0, p, n.draws) # (of the scaled X)
  rates <- 0 * a
  n.iter <- burn + n.draws * thin
  for (iteration in seq_len(n.iter)) {
    burning <- iteration <= burn
    # fixed and random effects
    unit <- unit_x(theta)
    for (name in names(x.blocks)) {
      block <- x.blocks[[name]]
      H <- block$factor(unit)
      cols <- block$cols
      step.a <- a[[name]]
      Qx <- block$prior_times(x[cols])
      move <- H$solve(unit[cols] * pglmm_sptmv(block$design, g) - Qx)
      delta <- step.a * move + noise(step.a) * H$draw(stats::rnorm(length(cols)))
      x.new <- x[cols] + delta
      d.eta <- as.vector(pglmm_spmv(block$design, unit[cols] * delta))
      eta.new <- eta + d.eta
      new.rows <- density_at(eta.new, phi)
      Qx.new <- block$prior_times(x.new)
      move.new <- H$solve(unit[cols] * pglmm_sptmv(block$design, new.rows$g) - Qx.new)
      log.ratio <- block$sum_rows(new.rows$l - l) + block$sum_cols(0.5 * (x[cols] * Qx - x.new * Qx.new)) +
        (H$square(delta - step.a * move) - H$square(delta + step.a * move.new)) / (2 * noise(step.a)^2)
      log.ratio[!is.finite(log.ratio)] <- -Inf
      rate <- mean(pmin(1, exp(log.ratio)))
      yes <- stats::runif(length(log.ratio)) < exp(log.ratio)
      if (all(yes)) {
        x[cols] <- x.new
        eta.x <- eta.x + d.eta
        eta <- eta.new
        l <- new.rows$l
        g <- new.rows$g
      } else if (any(yes)) {
        x[cols[yes[block$group]]] <- x.new[yes[block$group]]
        of.yes <- which(block$row.group > 0)
        of.yes <- of.yes[yes[block$row.group[of.yes]]]
        eta.x[of.yes] <- eta.x[of.yes] + d.eta[of.yes]
        eta[of.yes] <- eta.new[of.yes]
        l[of.yes] <- new.rows$l[of.yes]
        g[of.yes] <- new.rows$g[of.yes]
      }
      if (burning) a[[name]] <- adapt(step.a, rate, target[[name]], iteration, 1) else rates[[name]] <- rates[[name]] + rate
    }

    # 1|obs: one value per observation
    if (lap$has.obs) {
      precision <- w0 + 1 / s.obs^2
      o.new <- o + (g - o / s.obs^2) / precision + stats::rnorm(n) / sqrt(precision)
      eta.new <- eta + o.new - o
      new.rows <- density_at(eta.new, phi)
      l.new <- new.rows$l
      g.new <- new.rows$g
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
      step.a <- a[[block]]
      if (is.null(cor)) {
        # (independent groups)
        z <- matrix(stats::rnorm(size * k), size)
        proposal <- latent_propose_cpp(value, other, of.other, group, with.loading, w1, g, eta, precision, step.a, z)
        new.rows <- density_at(proposal$eta, phi)
        accepted <- latent_accept_cpp(proposal, value, other, of.other, group, with.loading, eta, l, g, new.rows$l, new.rows$g,
                                      precision, step.a, log(stats::runif(size)))
        value <- accepted$value
        eta <- accepted$eta
        l <- accepted$l
        g <- accepted$g
        rate <- accepted$rate
      } else {
        products <- latent_group_crossprod_cpp(other, of.other, w1, group, size)
        gradient <- function(g, value) latent_group_score_cpp(other, of.other, g[with.loading], group, size) - precision * prior_times(value, cor)
        z <- stats::rnorm(size * k)
        ab <- cbind(rep(seq_len(k), k), rep(seq_len(k), each = k))
        H.block <- kronecker(diag(k), cor$inverse * precision)
        at <- cbind(as.vector(outer(seq_len(size), (ab[, 1] - 1L) * size, "+")), as.vector(outer(seq_len(size), (ab[, 2] - 1L) * size, "+")))
        H.block[at] <- H.block[at] + as.vector(products)
        U <- chol(H.block)
        solve_H <- function(b) matrix(backsolve(U, backsolve(U, as.vector(b), transpose = TRUE)), size)
        square <- function(d) sum((U %*% as.vector(d))^2)
        move <- solve_H(gradient(g, value))
        delta <- step.a * move + noise(step.a) * matrix(backsolve(U, z), size)
        value.new <- value + delta
        eta.new <- eta + factor_part(delta, other)
        new.rows <- density_at(eta.new, phi)
        move.new <- solve_H(gradient(new.rows$g, value.new))
        log.ratio <- sum(new.rows$l - l) - 0.5 * precision * sum(value.new * prior_times(value.new, cor) - value * prior_times(value, cor)) +
          (square(delta - step.a * move) - square(delta + step.a * move.new)) / (2 * noise(step.a)^2)
        rate <- if (is.finite(log.ratio)) min(1, exp(log.ratio)) else 0
        if (stats::runif(1) < rate) {
          value <- value.new
          eta <- eta.new
          l <- new.rows$l
          g <- new.rows$g
        }
      }
      if (of.scores) scores <- value else loadings <- value
      if (burning) a[[block]] <- adapt(step.a, rate, target[[block]], iteration, 1) else rates[[block]] <- rates[[block]] + rate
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
    # the scale of the loadings of each factor with the same scores, and that of all of them together with
    # prior.sd: eta changes. With little information, the steps above change them slowly, as
    # they depend on each other
    for (j in scale.moves) {
      together <- j > k
      part <- if (together) factor_part(loadings, scores) else factor_part(loadings[, j, drop = FALSE], scores[, j, drop = FALSE])
      c.new <- exp(stats::rnorm(1, 0, scale.step[j]))
      eta.new <- eta + (c.new - 1) * part
      new.rows <- density_at(eta.new, phi, gradient = FALSE)
      l.new <- new.rows$l
      log.ratio <- sum(l.new - l) + if (together) {
        log(c.new)
      } else {
        m * log(c.new) - 0.5 * (c.new^2 - 1) * sum(loadings[, j] * prior_times(loadings[, j, drop = FALSE], prior.cors[[i.signal]])) / prior.sd^2
      }
      rate <- if (is.finite(log.ratio) && !(together && prior.sd * c.new >= sd.max)) min(1, exp(log.ratio)) else 0
      if (stats::runif(1) < rate) {
        if (together) {
          loadings <- loadings * c.new
          prior.sd <- prior.sd * c.new
        } else {
          loadings[, j] <- loadings[, j] * c.new
        }
        eta <- eta.new
        l <- l.new
        g <- if (is.function(new.rows$g)) new.rows$g() else new.rows$g
      }
      if (burning) scale.step[j] <- adapt(scale.step[j], rate, 0.4, iteration)
    }
    # (when the data determine the scales well, only small steps are accepted, which change little)
    if (iteration == floor(burn / 2)) scale.moves <- scale.moves[scale.step[scale.moves] > 0.1]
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
          new.rows <- density_at(eta.new, phi, gradient = FALSE)
          l.new <- new.rows$l
          rate <- min(1, exp(sum(l.new - l) + log(new / old)))
          if (is.finite(rate) && stats::runif(1) < rate) {
            theta[t] <- new
            eta.x <- eta.x.new
            eta <- eta.new
            l <- l.new
            g <- if (is.function(new.rows$g)) new.rows$g() else new.rows$g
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
          new.rows <- density_at(eta, new, gradient = FALSE)
          l.new <- new.rows$l
          rate <- min(1, exp(sum(l.new - l)))
          if (is.finite(rate) && stats::runif(1) < rate) {
            phi <- new
            l <- l.new
            g <- if (is.function(new.rows$g)) new.rows$g() else new.rows$g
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
        weigh_blocks()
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
  list(cov = object$unit.y^2 * out, beta = object$unit.y * beta, trace = trace, accepted = rates / (n.iter - burn), a = a, step = step, scale.step = scale.step)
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
