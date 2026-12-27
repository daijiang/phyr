# Latent factors (prototype) ----
#
# pglmm(latent = pglmm_latent(~ sp | site, k = 2)) adds k latent factors to a
# model fitted with the Laplace approximation:
#   eta_ij = X b + (random terms) + sum_k lambda_jk f_ik,  f_ik ~ N(0, 1),
# with the loadings lambda of species j and the scores f of site i. The factors add
# the covariance matrix Omega = Lambda Lambda' among the species of a site, with
# positive and negative values.
#
# Given the loadings, factor k is a random term like the others: one column of
# Z per site, with the values lambda_jk of the species of the rows, the precision
# matrix I and a standard deviation of one. So the mode, the likelihood and the
# gradient over the other parameters are those of R/pglmm-laplace.R. Only the
# values of Z (and of Z' W Z) change with the loadings, not their pattern
# (pglmm_latent_update()), and the gradient over the loadings is
# pglmm_latent_grad().
#
# The loadings have a normal prior, N(0, prior.sd^2), whose log density is added to the
# log-likelihood (a penalty). Without it, the estimates are often infinite with
# binary data. The likelihood and the prior do not change when the factors are
# rotated, so the loadings are estimated without constraints (which would depend on
# the order of the species), and rotated after the fit to the principal axes of
# Omega. The Hessian then has k (k - 1) / 2 eigenvalues of zero, the
# rotations, which do not change Omega.

#' Latent factors of `pglmm()` (experimental)
#'
#' `pglmm_latent()` describes latent factors for the argument `latent` of
#' [pglmm()]: unmeasured variables of the sites to which the species respond differently.
#' They describe positive and negative associations among species that do not
#' follow the phylogeny. **This is a prototype**: the results and arguments can change, and
#' the methods of other `pglmm()` models are not available.
#'
#' The linear predictor of species j at site i has the additional term
#' \eqn{\sum_k \lambda_{jk} f_{ik}}, with the scores \eqn{f_{ik} \sim N(0, 1)} of the site
#' and the loadings \eqn{\lambda_{jk}} of the species, so that the
#' covariance matrix of the species of a site due to the factors is
#' \eqn{\Omega = \Lambda \Lambda^\top}{Omega = Lambda Lambda'}.
#'
#' The loadings are estimated by maximum penalized likelihood, with the prior
#' \eqn{N(0, sd^2)} (`prior.sd`). Without the prior (`prior.sd = Inf`), loadings are often
#' infinite with binary data. The factors are not identified individually (they can be
#' rotated): interpret `pglmm_associations()` rather than single loadings.
#'
#' Available for the families fitted with the Laplace approximation (`bayes = FALSE`,
#' `REML = FALSE`), without nested, spatial or temporal terms, repulsion or `ziformula`.
#'
#' @param formula A formula `~ species | site`: the variable with loadings, and
#'   that with scores.
#' @param k The number of factors.
#' @param prior.sd The standard deviation of the normal prior of the loadings, on the scale
#'   of the linear predictor. `NULL` (the default): the one of 0.1, 0.25, 0.5 and 1 (times
#'   1.8 with a logit link) with the largest approximate marginal likelihood, so that the
#'   loadings are close to zero when the data have no factors. The standard errors do not
#'   include the uncertainty of this choice.
#' @param n.start The number of starting values of the loadings: the first one is from the
#'   residuals of the model without factors, the others are random (the state of the
#'   random number generator is restored).
#' @param maxit The maximum number of iterations of the optimizer.
#' @return `pglmm_latent()`: a list of settings. `pglmm()` with `latent` returns an object
#'   of class `"pglmm_latent"`, with the elements `loadings`, `scores`, `B`, `s2` (the
#'   variances of the random terms), `logLik` (without the prior), `eta`, `convcode`, `prior.sd`, `priors`
#'   (the approximate log marginal likelihood of each `prior.sd` tried) and `base` (the model
#'   without factors).
#' @export
#' @examples
#' \donttest{
#' set.seed(1)
#' phy <- ape::rcoal(12, tip.label = paste0("sp", 1:12))
#' d <- expand.grid(sp = phy$tip.label, site = paste0("s", 1:40))
#' d$x <- rnorm(40)[d$site]
#' f <- rnorm(40)
#' loading <- rnorm(12, 0, 0.8)
#' d$y <- rpois(nrow(d), exp(0.5 + 0.3 * d$x + loading[d$sp] * f[d$site]))
#' m <- pglmm(y ~ x + (1 | sp__), data = d, family = "poisson", cov_ranef = list(sp = phy),
#'            add.obs.re = FALSE, latent = pglmm_latent(~ sp | site, k = 1))
#' m
#' pglmm_associations(m)$cor[1:4, 1:4]
#' }
pglmm_latent <- function(formula, k = 2, prior.sd = NULL, n.start = 3, maxit = 500) {
  bar <- if (inherits(formula, "formula") && length(formula) == 2) formula[[2]]
  if (!is.call(bar) || !identical(bar[[1]], as.name("|")) || !is.name(bar[[2]]) || !is.name(bar[[3]])) {
    phyr_abort("The formula of pglmm_latent() should be ~ species | site, with the names of two variables.")
  }
  whole <- function(x) is.numeric(x) && length(x) == 1 && is.finite(x) && x >= 1 && x == round(x)
  if (!whole(k)) phyr_abort("k (the number of latent factors) should be a whole number of at least 1.")
  if (!whole(n.start)) phyr_abort("n.start should be a whole number of at least 1.")
  if (!whole(maxit)) phyr_abort("maxit should be a whole number of at least 1.")
  if (!is.null(prior.sd) && !(is.numeric(prior.sd) && length(prior.sd) == 1 && !is.na(prior.sd) && prior.sd > 0)) {
    phyr_abort("prior.sd should be a positive number (Inf: no prior).")
  }
  structure(list(species = gsub("__$", "", as.character(bar[[2]])), site = gsub("__$", "", as.character(bar[[3]])),
                 k = as.integer(k), prior.sd = prior.sd, n.start = n.start, maxit = maxit),
            class = "pglmm_latent_spec")
}

# Checks of the arguments of pglmm() with latent factors, before the fit
pglmm_latent_check <- function(latent, bayes, REML, ziformula, random.effects) {
  if (!inherits(latent, "pglmm_latent_spec")) {
    phyr_abort("latent should be given by pglmm_latent(), e.g. latent = pglmm_latent(~ sp | site, k = 2).")
  }
  if (!isFALSE(bayes)) phyr_abort("Latent factors are not available with bayes = TRUE yet.")
  if (!isFALSE(REML)) phyr_abort("Latent factors are not available with REML = TRUE yet.")
  if (!is.null(ziformula)) phyr_abort("Latent factors are not available with ziformula yet.")
  if (!is.null(random.effects)) phyr_abort("Latent factors need random terms in the formula, not random.effects.")
}

# The setup (pglmm_sparse_setup()) of the terms of the fit base and of k factors, and the
# positions of the loadings in its matrices
pglmm_latent_setup <- function(base, X, species, site, k) {
  pre <- base$sparse$pre
  parts <- if (is.null(pre$parts)) {
    phyr_abort("internal error: the fit has no parts of its setup")
  } else {
    lapply(seq_along(pre$parts), function(t) {
      z <- pre$parts[[t]]
      list(Z = pre$Z[, pre$cols[[t]], drop = FALSE], Q = z$Q, logdetQ = z$logdetQ, aux = z$aux)
    })
  }
  n <- length(species)
  n.site <- nlevels(site)
  # (values of one, for the pattern)
  factor.term <- list(Z = Matrix::sparseMatrix(i = seq_len(n), j = as.integer(site), x = 1, dims = c(n, n.site)),
                      Q = Matrix::Diagonal(n.site), logdetQ = 0, aux = NULL)
  setup <- pglmm_sparse_setup(X, NULL, c(parts, rep(list(factor.term), k)), weights = TRUE)
  n.base <- length(parts)

  # the nonzeros of Z: their row, and which loading they are (0: a value of another term)
  Zt <- as(setup$Z, "TsparseMatrix") # (the order of the slots x of Z)
  term <- setup$term.of.col[Zt@j + 1L]
  row <- Zt@i + 1L
  loading <- ifelse(term > n.base, (term - n.base - 1L) * nlevels(species) + as.integer(species)[row], 0L)
  stopifnot(length(Zt@x) == length(setup$Z@x))
  # the pairs of nonzeros of the same row (as in pglmm_sparse_row_pairs()), by
  # their positions in Z@x
  by.row <- order(row, Zt@j)
  row.sorted <- row[by.row]
  nn <- length(by.row)
  pairs <- lapply(seq_len(max(tabulate(row))) - 1L, function(d) {
    first <- seq_len(nn - d)
    first <- first[row.sorted[first] == row.sorted[first + d]]
    cbind(by.row[first], by.row[first + d])
  })
  pairs <- do.call(rbind, pairs)
  a <- pairs[, 1]
  b <- pairs[, 2]
  # their positions in the slots x of wmap and wmap.ia (entries of the pattern
  # of A x rows): each pair is the only one of its entry and row, as all the terms have
  # one value per row
  ia.i <- setup$wmap.ia@i + 1L
  ia.row <- rep.int(seq_len(n), diff(setup$wmap.ia@p))
  rows.A <- setup$mi[setup$ia] + 1L
  cols.A <- setup$mj[setup$ia] + 1L
  key <- function(i, j) (pmin(i, j) - 1) * ncol(setup$Z) + pmax(i, j)
  entry <- match(key(Zt@j[a] + 1L, Zt@j[b] + 1L), key(rows.A, cols.A))
  position <- match((row[a] - 1) * length(rows.A) + entry, (ia.row - 1) * length(rows.A) + ia.i)
  stopifnot(!anyNA(position), !anyDuplicated(position), length(position) == length(setup$wmap.ia@x),
            length(setup$wmap@x) == length(setup$wmap.ia@x))
  # (wmap has the same entries in the same order: its rows are those of wmap.ia among
  # others, in increasing order)
  idx <- which(loading > 0)
  pair.a <- which(loading[a] > 0)
  pair.b <- which(loading[b] > 0 & a != b)
  map <- list(
    n.base = n.base, k = k, n.loadings = nlevels(species) * k, idx = idx, loading = loading[idx], a = a, b = b, position = position,
    # for the gradient: the nonzeros of Z that are loadings (col: their column) ...
    row = row[idx], col = Zt@j[idx] + 1L,
    # ... and the pairs with a loading: the loading, the other value of the
    # pair, the entry of M^-1 and the row
    pair = list(loading = c(loading[a[pair.a]], loading[b[pair.b]]), other = c(b[pair.a], a[pair.b]),
                entry = c(entry[pair.a], entry[pair.b]), row = row[c(a[pair.a], b[pair.b])],
                term = term[c(b[pair.a], a[pair.b])])
  )
  list(setup = setup, map = map)
}

# The setup with new loadings (a vector: the species vary the fastest)
pglmm_latent_update <- function(setup, map, loadings) {
  setup$Z@x[map$idx] <- loadings[map$loading]
  products <- setup$Z@x[map$a] * setup$Z@x[map$b]
  setup$wmap.ia@x[map$position] <- products
  setup$wmap@x <- setup$wmap.ia@x
  setup
}

# Gradient of the Laplace approximation over the loadings, at the mode (see
# pglmm_laplace_grad(), which gives u, the scores g and lambda.v). Changing the
# value z_ic of Z changes eta_i by v_c and M by dZ'Wt Z + Z'Wt dZ, so that (with the
# standard deviation of one of the factors)
#   dl / dz_ic = u_i v_c + g_i lambda_c - Wt_i (Z Theta M^-1)_ic,
# and that of a loading is the sum over the rows of its species. The last
# term only needs the entries of M^-1 on the pattern of Z'Z.
pglmm_latent_grad <- function(mode, gradient, lap, map, theta) {
  pair <- map$pair
  setup <- lap$pre
  by.value <- (gradient$u[map$row] * mode$cur$v[map$col] + mode$cur$g[map$row] * gradient$lambda.v[map$col])
  by.pair <- gradient$w.tilde[pair$row] * gradient$Minv[pair$entry] * theta[pair$term] * setup$Z@x[pair$other]
  sum.by <- function(x, loading) {
    out <- numeric(map$n.loadings)
    s <- rowsum(x, loading)
    out[as.integer(rownames(s))] <- s
    out
  }
  sum.by(by.value, map$loading) - sum.by(by.pair, pair$loading)
}

# The functions of the fit: par = c(fixed effects (of the scaled X), standard deviations of
# the terms (times the square roots of their scale factors), that of 1|obs, dispersion,
# loadings)
pglmm_latent_objective <- function(lap, map, scale, prior.sd) {
  n.par <- c(beta = lap$p, theta = map$n.base, obs = as.integer(lap$has.obs), phi = lap$ndisp, loadings = map$n.loadings)
  part <- split(seq_len(sum(n.par)), factor(rep(names(n.par), n.par), levels = names(n.par)))
  state <- new.env(parent = emptyenv())
  state$v <- rep(0, lap$pre$q)
  state$o <- rep(0, lap$n)
  cache <- new.env(parent = emptyenv())
  penalty <- function(loadings) if (is.finite(prior.sd)) 0.5 * sum(loadings^2) / prior.sd^2 else 0
  at <- function(par) {
    if (!identical(par, cache$par)) {
      cache$par <- par
      cache$gradient <- NULL
      cache$lap <- lap
      cache$lap$pre <- pglmm_latent_update(lap$pre, map, par[part$loadings])
      sd.terms <- c(par[part$theta] / scale, rep(1, map$k), par[part$obs])
      cache$ll <- pglmm_laplace_ll(c(par[part$beta], sd.terms, par[part$phi]), cache$lap, state, keep = cache)
    }
    cache
  }
  fn <- function(par) {
    ll <- at(par)$ll
    if (is.finite(ll)) penalty(par[part$loadings]) - ll else Inf
  }
  gr <- function(par) {
    now <- at(par)
    if (is.null(now$md)) return(rep(0, length(par)))
    g <- pglmm_laplace_grad(now$md, now$ss, now$lap, phi = now$phi, pieces = TRUE)
    theta <- abs(now$ss[seq_len(lap$nt)])
    # (1|obs: over its standard deviation; its derivative is not computed at zero)
    g.obs <- if (lap$has.obs) 2 * par[part$obs] * g$s2
    if (length(g.obs) && !is.finite(g.obs)) g.obs <- 0
    loadings <- pglmm_latent_grad(now$md, g$pieces, now$lap, map, theta)
    -c(g$beta, g$theta[seq_len(map$n.base)] / scale, g.obs, if (lap$has.disp) g$phi,
       loadings - (if (is.finite(prior.sd)) par[part$loadings] / prior.sd^2 else 0))
  }
  list(fn = fn, gr = gr, at = at, part = part, penalty = penalty)
}

# Starting values of the loadings: the first principal axes of the residuals (score over
# information, shrunk) of the model without factors, by species and site
pglmm_latent_start <- function(mode, species, site, k, size) {
  r <- mode$cur$g / (pmax(mode$cur$w, 0) + 1)
  R <- matrix(0, nlevels(site), nlevels(species))
  sums <- rowsum(r, (as.integer(species) - 1L) * nlevels(site) + as.integer(site))
  R[as.integer(rownames(sums))] <- sums
  decomposition <- svd(R, nu = 0, nv = k)
  loadings <- decomposition$v %*% diag(decomposition$d[seq_len(k)], k)
  as.vector(loadings * size / sqrt(mean(loadings[, 1]^2)))
}

# The approximate log marginal likelihood of a fit of pglmm_latent_fit(), with the loadings
# integrated out by the Laplace approximation (the other parameters at their
# estimates), to choose the standard deviation of their prior. H: the Hessian over the
# loadings. The rotations of the factors, along which the density is constant, are
# integrated exactly: they multiply the integral by the volume of the matrices
# Lambda R, vol(O(k)) prod_{a < b} sqrt(s_a^2 + s_b^2) (s: the singular values of Lambda).
# With many loadings, the numerical Hessian is slow: only the k x k blocks of the
# species are then used, given the scores. This is more conservative: it chooses a small prior
# for weak factors.
pglmm_latent_marginal <- function(fit, map, species, site) {
  k <- map$k
  idx <- fit$objective$part$loadings
  par <- fit$par
  n.par <- length(idx)
  out <- -fit$objective$fn(par) - n.par * log(fit$prior.sd)
  if (n.par > 100) {
    now <- fit$objective$at(par)
    w <- pmax(now$md$cur$w, 0)
    scores <- matrix(now$md$cur$v[unlist(now$lap$pre$cols[map$n.base + seq_len(k)])], ncol = k)[as.integer(site), , drop = FALSE]
    logdet <- vapply(split(seq_along(species), species), function(rows) {
      H <- crossprod(scores[rows, , drop = FALSE] * sqrt(w[rows])) + diag(k) / fit$prior.sd^2
      as.numeric(determinant(H)$modulus)
    }, 1)
    return(out - 0.5 * sum(logdet))
  }
  h <- 1e-4
  H <- vapply(idx, function(i) {
    e <- replace(numeric(length(par)), i, h)
    (fit$objective$gr(par + e) - fit$objective$gr(par - e))[idx] / (2 * h)
  }, numeric(n.par))
  n.rotations <- k * (k - 1) / 2
  values <- eigen((H + t(H)) / 2, symmetric = TRUE, only.values = TRUE)$values[seq_len(n.par - n.rotations)]
  if (any(!is.finite(values)) || any(values <= 0)) return(-Inf)
  s <- svd(matrix(par[idx], ncol = k), nu = 0, nv = 0)$d
  pairs <- which(upper.tri(diag(k)), arr.ind = TRUE)
  # (the volume of O(k): that of the spheres of dimensions 0 to k - 1)
  log.volume <- sum(log(2) + seq_len(k) / 2 * log(pi) - lgamma(seq_len(k) / 2)) +
    0.5 * sum(log(s[pairs[, 1]]^2 + s[pairs[, 2]]^2))
  out - 0.5 * sum(log(values)) - 0.5 * n.rotations * log(2 * pi) + log.volume
}

# Adds the latent factors latent (pglmm_latent()) to the fitted model base
pglmm_latent_fit <- function(base, latent, verbose = FALSE) {
  if (!identical(base$engine, "laplace") || isTRUE(base$sparse$reduced) || length(base$sparse$fields)) {
    phyr_abort("Latent factors are only available with the Laplace approximation (families other than gaussian), ",
               "without spatial or temporal terms.")
  }
  if (any(vapply(base$sparse$terms, function(z) isTRUE(z$nested), TRUE)) ||
      any(vapply(base$sparse$pre$parts, function(z) length(z$aux) > 0, TRUE))) {
    phyr_abort("Latent factors are not available with nested terms (e.g. (1 | sp__@site)) or repulsion yet.")
  }
  for (v in c(latent$species, latent$site)) {
    if (!v %in% names(base$data)) phyr_abort("The variable ", v, " of pglmm_latent() is not in data.")
    if (anyNA(base$data[[v]])) phyr_abort("The variable ", v, " of pglmm_latent() has missing values.")
  }
  species <- droplevels(as.factor(base$data[[latent$species]]))
  site <- droplevels(as.factor(base$data[[latent$site]]))
  k <- latent$k
  if (k >= min(nlevels(species), nlevels(site))) {
    phyr_abort("The number of latent factors (k = ", k, ") should be less than the numbers of species (",
               nlevels(species), ") and sites (", nlevels(site), ").")
  }
  # the prior of the loadings: given, or the best of some values (0.5 first, from several
  # starting values; the others from its estimates)
  priors <- latent$prior.sd
  if (is.null(priors)) {
    priors <- c(0.5, 1, 0.25, 0.1) * (if (identical(pglmm_family_spec(base$family)$link, "logit")) 1.8 else 1)
  }
  scaled <- pglmm_laplace_prep_fit(base, pglmm_fit_setup(base))
  new <- pglmm_latent_setup(base, scaled$lap$X, species, site, k)
  map <- new$map
  lap <- pglmm_laplace_prep(new$setup, scaled$lap$X, base$Y, base$size, base$family, base$sparse$has.obs, base$offset,
                            wt = pglmm_laplace_wt(base))
  n.terms <- map$n.base
  scale <- sqrt(unname(base$sparse$sf[seq_len(n.terms)]))
  part <- pglmm_latent_objective(lap, map, scale, priors[1])$part

  # from the estimates without factors, with the variances away from zero, where the
  # gradient over the standard deviations is zero
  sd.start <- pmax(abs(base$sparse$theta) * scale, 0.2)
  sd.obs <- if (lap$has.obs) max(abs(unname(base$ss[n.terms + 1L])), 0.2)
  start <- unname(c(scaled$B, sd.start, sd.obs, if (lap$has.disp) base$sparse$phi))
  zero <- c(start, rep(0, map$n.loadings))
  mode0 <- pglmm_latent_objective(lap, map, scale, priors[1])$at(zero)$md
  if (is.null(mode0)) phyr_abort("The likelihood could not be computed at the estimates of the model without latent factors.")
  size <- min(priors[1], 0.5)
  starts <- pglmm_fixed_seed(c(
    list(pglmm_latent_start(mode0, species, site, k, size)),
    lapply(seq_len(latent$n.start - 1), function(i) stats::rnorm(map$n.loadings, 0, size))
  ))
  starts <- lapply(starts, function(loadings) c(start, loadings))
  # the optimizer works on parameters times the square roots of their approximate curvatures
  # (from the weights of the observations: those of abundant species are much larger
  # than those of rare ones, and the optimizer needed several times more iterations)
  w <- pmax(mode0$cur$w, 0)
  w.species <- as.vector(rowsum(w, as.integer(species)))
  lower <- c(rep(-Inf, lap$p), rep(0, n.terms + lap$has.obs), if (lap$has.disp) lap$disp.lower, rep(-Inf, map$n.loadings))
  fit_prior <- function(prior.sd, starts) {
    objective <- pglmm_latent_objective(lap, map, scale, prior.sd)
    curvature <- c(colSums(w * lap$X^2), rep(1, n.terms + lap$has.obs + lap$ndisp),
                   rep(w.species + if (is.finite(prior.sd)) 1 / prior.sd^2 else 0, k))
    unit <- 1 / sqrt(pmax(curvature, 1))
    runs <- lapply(starts, function(par) {
      tryCatch(stats::nlminb(par / unit, function(x) objective$fn(x * unit),
                             function(x) objective$gr(x * unit) * unit, lower = lower / unit,
                             control = list(iter.max = latent$maxit, eval.max = 2 * latent$maxit, rel.tol = 1e-9,
                                            trace = as.integer(verbose))),
               error = function(e) NULL)
    })
    values <- vapply(runs, function(r) if (is.null(r)) Inf else r$objective, 1)
    if (!any(is.finite(values))) return(NULL)
    best <- runs[[which.min(values)]]
    list(prior.sd = prior.sd, objective = objective, best = best, values = values, par = best$par * unit)
  }
  fits <- list(fit_prior(priors[1], starts))
  if (is.null(fits[[1]])) phyr_abort("The model with latent factors could not be fitted.")
  for (prior.sd in priors[-1]) {
    near <- fits[[1]]$par
    # (loadings of zero are a stationary point: not from there)
    fits <- c(fits, list(fit_prior(prior.sd, list(near, starts[[1]]))))
  }
  fits <- Filter(Negate(is.null), fits)
  marginal <- if (length(fits) > 1) vapply(fits, pglmm_latent_marginal, 1, map = map, species = species, site = site)
  chosen <- fits[[if (any(is.finite(marginal))) which.max(marginal) else 1L]]
  if (length(marginal)) {
    marginal <- data.frame(prior.sd = vapply(fits, `[[`, 1, "prior.sd"), logLik.marginal = marginal)
    marginal <- marginal[order(marginal$prior.sd), ]
    rownames(marginal) <- NULL
  }
  prior.sd <- chosen$prior.sd
  objective <- chosen$objective
  best <- chosen$best
  par <- chosen$par
  if (best$convergence != 0) {
    phyr_warn("The optimizer did not converge: ", best$message, ". Consider increasing maxit of pglmm_latent().")
  }
  now <- objective$at(par)
  current <- now$md$cur

  # rotated to the principal axes of Omega; the largest loading of each factor is positive
  loadings <- matrix(par[part$loadings], ncol = k)
  scores <- matrix(current$v[unlist(now$lap$pre$cols[n.terms + seq_len(k)])], ncol = k)
  rotation <- svd(loadings, nu = 0, nv = k)$v
  sign <- apply(loadings %*% rotation, 2, function(l) if (l[which.max(abs(l))] < 0) -1 else 1)
  rotation <- rotation %*% diag(sign, k)
  factor.names <- paste0("factor", seq_len(k))
  B <- pglmm_x_cond(base$X)$A %*% par[part$beta]
  s2 <- c(par[part$theta] / scale, par[part$obs])^2
  names(s2) <- c(names(base$sparse$theta), if (lap$has.obs) "1|obs")
  if (is.null(names(base$sparse$theta))) names(s2) <- names(base$ss)
  structure(list(
    loadings = matrix(loadings %*% rotation, ncol = k, dimnames = list(levels(species), factor.names)),
    scores = matrix(scores %*% rotation, ncol = k, dimnames = list(levels(site), factor.names)),
    B = matrix(B, ncol = 1, dimnames = list(colnames(base$X), NULL)), s2 = s2,
    phi = if (lap$has.disp) par[part$phi], logLik = now$ll, penalty = objective$penalty(loadings), prior.sd = prior.sd,
    # (the free parameters of the loadings, without the rotations)
    df = length(par) - k * (k - 1) / 2, nobs = lap$n, eta = current$eta, u = unname(c(
      (par[part$theta] / scale)[now$lap$pre$term.of.col[now$lap$pre$term.of.col <= n.terms]] *
        current$v[now$lap$pre$term.of.col <= n.terms])),
    convcode = best$convergence, iterations = best$iterations, objectives = chosen$values, priors = marginal, gradient = objective$gr(par),
    latent = latent, family = base$family, base = base,
    par = par, lower = lower, rotation = rotation, objective = objective
  ), class = "pglmm_latent")
}

# The covariance matrix of the parameters: the inverse of the Hessian (central
# differences of the gradient), without the directions of the rotations of the factors and
# the variances at zero
pglmm_latent_vcov <- function(object) {
  par <- object$par
  free <- which(par > object$lower + 1e-3)
  gr <- object$objective$gr
  h <- 1e-4 * pmax(abs(par[free]), 1)
  H <- vapply(seq_along(free), function(i) {
    e <- replace(numeric(length(par)), free[i], h[i])
    (gr(par + e) - gr(par - e))[free] / (2 * h[i])
  }, numeric(length(free)))
  k <- object$latent$k
  decomposition <- eigen((H + t(H)) / 2, symmetric = TRUE)
  keep <- seq_len(length(free) - k * (k - 1) / 2)
  bad <- decomposition$values[keep] <= 1e-8 * decomposition$values[1]
  if (any(bad)) {
    phyr_warn("The Hessian is not positive definite: the standard errors are not reliable.")
    keep <- keep[!bad]
  }
  vectors <- decomposition$vectors[, keep, drop = FALSE]
  V <- matrix(0, length(par), length(par))
  V[free, free] <- tcrossprod(vectors %*% diag(1 / sqrt(decomposition$values[keep]), length(keep)))
  V
}

#' @rdname pglmm_latent
#' @param object,x A model fitted with `latent`.
#' @param se Whether to compute the standard errors of the covariances (from the
#'   curvature of the log-likelihood with the prior; not valid for covariances close to zero
#'   when all loadings of a species are).
#' @return `pglmm_associations()`: a list with the matrices `cov` (\eqn{\Lambda \Lambda^\top}{Lambda Lambda'}),
#'   `cor`, and, with `se = TRUE`, `se` (the standard errors of `cov`).
#' @export
pglmm_associations <- function(object, se = FALSE) {
  if (!inherits(object, "pglmm_latent")) phyr_abort("pglmm_associations() needs a model fitted with latent factors.")
  loadings <- object$loadings
  covariance <- tcrossprod(loadings)
  size <- sqrt(diag(covariance))
  out <- list(cov = covariance, cor = covariance / outer(size, size))
  if (se) {
    # delta method: d Omega_ij = dl_i . l_j + l_i . dl_j, with the loadings
    # before the rotation (those of par)
    n.species <- nrow(loadings)
    idx <- matrix(object$objective$part$loadings, n.species)
    raw <- matrix(object$par[idx], n.species)
    V <- pglmm_latent_vcov(object)
    out$se <- covariance
    for (i in seq_len(n.species)) for (j in seq_len(i)) {
      d <- c(raw[j, ], raw[i, ])
      at <- c(idx[i, ], idx[j, ])
      out$se[i, j] <- out$se[j, i] <- sqrt(max(sum(d * (V[at, at] %*% d)), 0))
    }
  }
  out
}

#' @rdname pglmm_latent
#' @param newdata A data frame with the variables of the model, for species and sites of
#'   the fit (new sites have scores of zero). `NULL`: the data of the fit.
#' @param type `"link"` or `"response"`.
#' @export
predict.pglmm_latent <- function(object, newdata = NULL, type = c("link", "response"), ...) {
  type <- match.arg(type)
  if (is.null(newdata)) {
    eta <- object$eta
  } else {
    # the predictions of the model without factors, with the estimates of this one
    base <- object$base
    base$B[] <- object$B
    base$sparse$u <- object$u
    base$sparse$theta[] <- sqrt(object$s2[seq_along(base$sparse$theta)])
    base$ss[] <- sqrt(object$s2)
    eta <- stats::predict(base, newdata = newdata, type = "link", allow.new.levels = TRUE)
    eta <- as.numeric(if (is.data.frame(eta)) eta[[1]] else as.matrix(eta)[, 1])
    sp <- match(as.character(newdata[[object$latent$species]]), rownames(object$loadings))
    if (anyNA(sp)) phyr_abort("newdata has species that are not in the fit: they have no loadings.")
    site <- match(as.character(newdata[[object$latent$site]]), rownames(object$scores))
    part <- rowSums(object$loadings[sp, , drop = FALSE] * object$scores[site, , drop = FALSE])
    eta <- eta + ifelse(is.na(site), 0, part)
  }
  if (type == "link") eta else pglmm_family_spec(object$family)$linkinv(eta)
}

#' @export
logLik.pglmm_latent <- function(object, ...) {
  structure(object$logLik, df = object$df, nobs = object$nobs, class = "logLik")
}

#' @rdname pglmm_latent
#' @param digits The number of significant digits.
#' @param ... Not used.
#' @export
print.pglmm_latent <- function(x, digits = max(3, getOption("digits") - 3), ...) {
  cat("pglmm with ", x$latent$k, " latent factor", if (x$latent$k > 1) "s", " (experimental), family ", x$family, "\n",
      nrow(x$loadings), " species (", x$latent$species, "), ", nrow(x$scores), " sites (", x$latent$site, "), ",
      x$nobs, " observations\n", sep = "")
  cat("logLik ", format(x$logLik, digits = digits), " (without factors: ", format(x$base$logLik, digits = digits),
      "); prior of the loadings N(0, ", format(x$prior.sd, digits = digits), "^2)",
      if (!is.null(x$priors)) ", chosen from the data", "\n", sep = "")
  cat("\nVariances of the random terms:\n")
  print(x$s2, digits = digits)
  cat("\nFixed effects:\n")
  print(x$B[, 1], digits = digits)
  cat("\nMean variance of the species due to the factors:", format(mean(rowSums(x$loadings^2)), digits = digits), "\n")
  if (x$convcode != 0) cat("The optimizer did not converge.\n")
  invisible(x)
}
