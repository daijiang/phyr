# Latent factors (prototype) ----
#
# pglmm(latent = pglmm_latent(~ sp | site)) adds k latent factors to a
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
#
# The maximum of the penalized likelihood gives covariances that are too small (by 25%
# with 20 species and 60 sites, with the right prior): the prior pulls the scale of a factor
# with the loadings of all the species, but the likelihood only informs it by the
# scores of the sites. In the posterior distribution, this is compensated by the volume
# of the loadings, which is larger when they are (given the scores, their
# uncertainty is proportional to the scale). So the scale of each factor is estimated again
# with this volume (pglmm_latent_rescale()), which also gives the marginal likelihood
# used to choose the standard deviation of the prior and the number of factors: the
# models with 0, 1, 2, ... factors are fitted until it does not increase. In simulations
# (dev/latent-factors) it found the number of factors more often than BIC and than the AICc
# of gllvm, and no factors in data without them. A Laplace approximation over all the
# loadings together (instead of the loadings given the scores) found factors
# in data without them.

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
#' \eqn{N(0, sd^2)} (`prior.sd`), and the scale of each factor is then estimated again with the
#' other uncertainty of the loadings integrated out (approximately), as the penalized
#' estimates of the covariances are too small. Without the prior (`prior.sd = Inf`), loadings are often
#' infinite with binary data. The factors are not identified individually (they can be
#' rotated): interpret `pglmm_associations()` rather than single loadings. With one factor, all
#' the correlations are 1 or -1, whatever the data: use the covariances.
#'
#' Available for `bayes = FALSE` and `REML = FALSE`, for gaussian models (whose likelihood is
#' exact) and the families fitted with the Laplace approximation, with nested terms (e.g.
#' `(1 | sp__@site)`) but without spatial or temporal terms, repulsion, `samp_var` or `ziformula`. Gaussian models have the same residual
#' variance for all species: standardize the response of each species if their scales
#' differ.
#'
#' With a nested term `(1 | sp__@site)`, the covariance matrix of the species of a site is the
#' sum of a part that follows the phylogeny (closely related species occur together) and of
#' \eqn{\Omega}{Omega}, the associations that the phylogeny does not explain. If related species
#' occur together, include this term: without it, the factors describe that pattern too, and
#' `k` is often too large.
#'
#' @param formula A formula `~ species | site`: the variable with loadings, and
#'   that with scores.
#' @param k The number of factors. `NULL` (the default): chosen from the data. Models with 1, 2, ...
#'   factors are fitted until the approximate marginal likelihood does not increase (this one is
#'   the element `factors` of the result, with that of the model without factors). If the
#'   data support no factors, a message says so and the model with one factor is returned,
#'   whose loadings are close to zero. With little information (e.g. binary data of few
#'   sites), weak factors can be missed.
#' @param k.max The largest number of factors tried with `k = NULL`.
#' @param min.n The smallest number of records of a species for it to have loadings: of
#'   presences (or of absences, if there are fewer) for binomial models, of observations
#'   above zero for counts, and of observations for the other families. The other species stay in the
#'   model, without loadings: the factors do not change their predictions, and they are not
#'   in the results of `pglmm_associations()`. Species with few records say little about
#'   the factors, and can hide factors of the other species when `k` or `prior.sd` are chosen from
#'   the data. The default, 1, only leaves out species without information.
#' @param prior.sd The standard deviation of the normal prior of the loadings, on the scale
#'   of the linear predictor (of the response, for gaussian models). `NULL` (the default): the one of 0.1, 0.2, 0.35, 0.6 and 1 (times
#'   1.8 with a logit link, or the residual standard deviation of the gaussian model without
#'   factors) with the largest approximate marginal likelihood, so that the
#'   loadings are close to zero when the data have no factors. Values further from the best one
#'   than others without support from the data are not tried.
#' @param n.start The number of starting values of the loadings: the first one is from the
#'   residuals of the model without factors, the second one from the model with one factor
#'   less (with `k = NULL`), and the others are random (the state of the random number
#'   generator is restored).
#' @param maxit The maximum number of iterations of the optimizer.
#' @return `pglmm_latent()`: a list of settings. `pglmm()` with `latent` returns an object
#'   of class `"pglmm_latent"`, with the elements `loadings`, `scores`, `B`, `s2` (the
#'   variances of the random terms), `s2resid` (gaussian models), `logLik` (without the prior), `eta`, `convcode`, `prior.sd`, `priors`
#'   (the approximate log marginal likelihood of each `prior.sd` tried), `factors` (that of
#'   each number of factors tried) and `base` (the model
#'   without factors), and `without.loadings` (the species left out by `min.n`).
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
#' pglmm_associations(m)$cov[1:4, 1:4]
#' }
pglmm_latent <- function(formula, k = NULL, prior.sd = NULL, n.start = 3, maxit = 500, k.max = 8, min.n = 1) {
  bar <- if (inherits(formula, "formula") && length(formula) == 2) formula[[2]]
  if (!is.call(bar) || !identical(bar[[1]], as.name("|")) || !is.name(bar[[2]]) || !is.name(bar[[3]])) {
    phyr_abort("The formula of pglmm_latent() should be ~ species | site, with the names of two variables.")
  }
  whole <- function(x) is.numeric(x) && length(x) == 1 && is.finite(x) && x >= 1 && x == round(x)
  if (!is.null(k) && !whole(k)) {
    phyr_abort("k (the number of latent factors) should be a whole number of at least 1, or NULL (chosen from the data).")
  }
  if (!whole(min.n)) phyr_abort("min.n should be a whole number of at least 1.")
  if (!whole(k.max)) phyr_abort("k.max should be a whole number of at least 1.")
  if (!whole(n.start)) phyr_abort("n.start should be a whole number of at least 1.")
  if (!whole(maxit)) phyr_abort("maxit should be a whole number of at least 1.")
  if (!is.null(prior.sd) && !(is.numeric(prior.sd) && length(prior.sd) == 1 && !is.na(prior.sd) && prior.sd > 0)) {
    phyr_abort("prior.sd should be a positive number (Inf: no prior).")
  }
  if (is.null(k) && identical(prior.sd, Inf)) {
    phyr_abort("The number of factors cannot be chosen without a prior of the loadings (prior.sd = Inf): give k.")
  }
  structure(list(species = gsub("__$", "", as.character(bar[[2]])), site = gsub("__$", "", as.character(bar[[3]])),
                 k = if (!is.null(k)) as.integer(k), prior.sd = prior.sd, n.start = n.start, maxit = maxit, k.max = k.max,
                 min.n = min.n),
            class = "pglmm_latent_spec")
}

# Checks of the arguments of pglmm() with latent factors, before the fit
pglmm_latent_check <- function(latent, bayes, REML, ziformula, random.effects) {
  if (!inherits(latent, "pglmm_latent_spec")) {
    phyr_abort("latent should be given by pglmm_latent(), e.g. latent = pglmm_latent(~ sp | site).")
  }
  if (!isFALSE(bayes)) phyr_abort("Latent factors are not available with bayes = TRUE yet.")
  if (!isFALSE(REML)) phyr_abort("Latent factors are not available with REML = TRUE yet.")
  if (!is.null(ziformula)) phyr_abort("Latent factors are not available with ziformula yet.")
  if (!is.null(random.effects)) phyr_abort("Latent factors need random terms in the formula, not random.effects.")
}

# The functions of gaussian models for the Laplace code (see pglmm_family_spec()), which is
# then exact: the residual variance is exp(2 phi) / wt, with the dispersion phi = log of the
# residual standard deviation
pglmm_latent_gaussian <- function() {
  list(
    link = "identity", linkinv = function(eta) eta,
    disp = list(name = "log.sd", lower = -Inf),
    laplace = function(Y, size, wt = NULL) {
      if (is.null(wt)) wt <- rep(1, length(Y))
      n <- length(Y)
      list(
        const = -0.5 * n * log(2 * pi) + 0.5 * sum(log(wt)),
        fam = function(eta, phi) {
          w <- wt * exp(-2 * phi)
          r <- Y - eta
          list(m = eta, g = w * r, w = w, dw = numeric(n), logp = -n * phi - 0.5 * sum(w * r^2))
        },
        dphi = function(eta, phi) {
          w <- wt * exp(-2 * phi)
          r <- Y - eta
          list(lphi = sum(w * r^2) - n, gphi = -2 * w * r, wphi = -2 * w)
        }
      )
    }
  )
}

# The number of records of each species, for the argument min.n of pglmm_latent()
pglmm_latent_records <- function(base, species) {
  count <- function(x) as.vector(rowsum(as.numeric(x), as.integer(species)))
  switch(base$family,
    binomial = , betabinomial = {
      size <- if (is.null(base$size)) rep(1, length(base$Y)) else base$size
      pmin(count(base$Y), count(size - base$Y))
    },
    poisson = , nbinomial = count(base$Y > 0),
    count(rep(1, length(base$Y)))
  )
}

# The random terms of the fit base (Z, Q, logdetQ, aux), and a function that gives all the random
# effects of the fit from those of these terms. Nested terms of a phylogeny with incomplete data
# are estimated with the trees of the species of each site (pglmm_prune_terms()), as in base
pglmm_latent_terms <- function(base) {
  pre <- base$sparse$pre
  if (isTRUE(base$sparse$reduced)) {
    reduced <- pglmm_field_restore_reduced(base, start = "fit")
    if (is.null(reduced)) phyr_abort("internal error: the terms of the fit could not be restored")
    return(list(terms = lapply(reduced$terms, function(z) z[c("Z", "Q", "logdetQ", "aux")]),
                expand = function(u) pglmm_field_expand(u, reduced$setup, pre, list(), reduced$terms)))
  }
  if (is.null(pre$parts)) phyr_abort("internal error: the fit has no parts of its setup")
  terms <- lapply(seq_along(pre$parts), function(t) {
    z <- pre$parts[[t]]
    list(Z = pre$Z[, pre$cols[[t]], drop = FALSE], Q = z$Q, logdetQ = z$logdetQ, aux = z$aux)
  })
  list(terms = terms, expand = identity)
}

# The setup (pglmm_sparse_setup()) of the random terms parts (pglmm_latent_terms()) and of k factors, and the
# positions of the loadings in its matrices. species: NA for the rows of the species without
# loadings, which have no values in the columns of the factors
pglmm_latent_setup <- function(parts, X, species, site, k) {
  n <- length(species)
  n.site <- nlevels(site)
  # (values of one, for the pattern)
  with.loading <- which(!is.na(species))
  factor.term <- list(Z = Matrix::sparseMatrix(i = with.loading, j = as.integer(site)[with.loading], x = 1, dims = c(n, n.site)),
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
  # (frees the last factorization)
  clear <- function() rm(list = ls(cache), envir = cache)
  list(fn = fn, gr = gr, at = at, part = part, penalty = penalty, clear = clear)
}

# Starting values of the loadings: the first principal axes of the residuals (score over
# information, shrunk) of the model without factors, by species and site
pglmm_latent_start <- function(mode, species, site, k, size) {
  rows <- which(!is.na(species))
  r <- (mode$cur$g / (pmax(mode$cur$w, 0) + 1))[rows]
  R <- matrix(0, nlevels(site), nlevels(species))
  sums <- rowsum(r, ((as.integer(species) - 1L) * nlevels(site) + as.integer(site))[rows])
  R[as.integer(rownames(sums))] <- sums
  decomposition <- svd(R, nu = 0, nv = k)
  loadings <- decomposition$v %*% diag(decomposition$d[seq_len(k)], k)
  as.vector(loadings * size / sqrt(mean(loadings[, 1]^2)))
}

# The scale of each factor (on the principal axes of Omega) of a fit of pglmm_latent_fit(),
# estimated again with the loadings integrated out given the scores (see the top of this
# file): the maximum over the scales c of
#   log posterior(Lambda diag(c)) - sum_j log|F' W_j F + I / prior.sd^2| / 2,
# with the scores F and weights W_j (of species j) at the mode for these loadings. Returns
# the parameters with these loadings, the rotation and the scales, and the
# approximate log marginal likelihood (up to a constant). (Weights that also include the
# variance of the nested terms gave false factors in 4 of 24 simulated data sets without
# factors, these weights in none, with similar estimates and intervals.)
pglmm_latent_rescale <- function(fit, map, species, site) {
  k <- map$k
  idx <- fit$objective$part$loadings
  raw <- matrix(fit$par[idx], ncol = k)
  rotation <- svd(raw, nu = 0, nv = k)$v
  rotated <- raw %*% rotation
  par_at <- function(scale) replace(fit$par, idx, rotated %*% diag(scale, k))
  if (!is.finite(fit$prior.sd)) return(list(par = par_at(rep(1, k)), rotation = rotation, scale = rep(1, k), logLik = NA_real_))
  species.rows <- split(seq_along(species), species)
  value <- function(log.scale) {
    par <- par_at(exp(log.scale))
    now <- fit$objective$at(par)
    if (is.null(now$md)) return(Inf)
    w <- pmax(now$md$cur$w, 0)
    scores <- matrix(now$md$cur$v[unlist(now$lap$pre$cols[map$n.base + seq_len(k)])], ncol = k)[as.integer(site), , drop = FALSE]
    logdet <- vapply(species.rows, function(rows) {
      H <- crossprod(scores[rows, , drop = FALSE] * sqrt(w[rows])) + diag(k) / fit$prior.sd^2
      as.numeric(determinant(H)$modulus)
    }, 1)
    fit$objective$fn(par) + 0.5 * sum(logdet)
  }
  best <- stats::nlminb(rep(0, k), value, lower = -5, upper = 2, control = list(rel.tol = 1e-7))
  scale <- exp(best$par)
  list(par = par_at(scale), rotation = rotation, scale = scale, logLik = -best$objective - length(idx) * log(fit$prior.sd))
}

# Adds the latent factors latent (pglmm_latent()) to the fitted model base
pglmm_latent_fit <- function(base, latent, verbose = FALSE) {
  gaussian <- identical(base$engine, "sparse_gaussian")
  if (!(gaussian || identical(base$engine, "laplace")) || length(base$sparse$fields)) {
    phyr_abort("Latent factors are only available for gaussian models with the sparse code (without samp_var) and with the ",
               "Laplace approximation, without spatial or temporal terms.")
  }
  if (any(vapply(base$sparse$pre$parts, function(z) length(z$aux) > 0, TRUE))) {
    phyr_abort("Latent factors are not available with repulsion yet.")
  }
  for (v in c(latent$species, latent$site)) {
    if (!v %in% names(base$data)) phyr_abort("The variable ", v, " of pglmm_latent() is not in data.")
    if (anyNA(base$data[[v]])) phyr_abort("The variable ", v, " of pglmm_latent() has missing values.")
  }
  species <- droplevels(as.factor(base$data[[latent$species]]))
  site <- droplevels(as.factor(base$data[[latent$site]]))
  # (species with few records: no loadings)
  records <- pglmm_latent_records(base, species)
  without.loadings <- levels(species)[records < latent$min.n]
  species <- factor(species, levels = levels(species)[records >= latent$min.n])
  n.few <- sum(records >= latent$min.n & records < 4)
  k.limit <- min(nlevels(species), nlevels(site)) - 1L
  if (max(latent$k, 1) > k.limit) {
    phyr_abort("The number of latent factors (k = ", max(latent$k, 1), ") should be less than the numbers of species ",
               if (length(without.loadings)) "with loadings ", "(", nlevels(species), ") and sites (", nlevels(site), ").")
  }
  base.terms <- pglmm_latent_terms(base)
  # gaussian models: fitted to the response divided by the residual standard deviation without
  # factors (unit.y), so that the starting values and the priors do not depend on its units
  unit.y <- if (gaussian) sqrt(as.numeric(base$s2resid)) else 1
  spec <- if (gaussian) pglmm_latent_gaussian() else pglmm_family_spec(base$family)
  has.obs <- isTRUE(base$sparse$has.obs)
  scaling <- pglmm_x_cond(base$X)
  X <- base$X %*% scaling$A
  # the values of the standard deviation of the prior, relative to unit.y
  priors <- if (is.null(latent$prior.sd)) {
    c(0.1, 0.2, 0.35, 0.6, 1) * (if (identical(spec$link, "logit")) 1.8 else 1)
  } else {
    latent$prior.sd / unit.y
  }
  n.terms <- length(base.terms$terms)
  scale <- sqrt(unname(base$sparse$sf[seq_len(n.terms)]))

  # from the estimates without factors, with the variances away from zero, where the
  # gradient over the standard deviations is zero
  # (theta: relative to the residual standard deviation in gaussian models, as here)
  sd.base <- c(abs(base$sparse$theta) * scale, if (has.obs) abs(unname(base$ss[n.terms + 1L])))
  phi.start <- if (gaussian) 0 else if (length(spec$disp)) base$sparse$phi
  B.start <- if (ncol(X)) solve(scaling$A, base$B[, 1], tol = 0) / unit.y
  start <- unname(c(B.start, pmax(sd.base, 0.2), phi.start))
  at.base <- unname(c(B.start, sd.base, phi.start))

  # The model with k factors. previous: that with k - 1 factors, if fitted
  fit_factors <- function(k, previous = NULL) {
    new <- pglmm_latent_setup(base.terms$terms, X, species, site, k)
    map <- new$map
    lap <- pglmm_laplace_prep(new$setup, X, base$Y / unit.y, base$size, base$family, has.obs,
                              if (!is.null(base$offset)) base$offset / unit.y, wt = pglmm_laplace_wt(base), spec = spec)
    no.loadings <- rep(0, map$n.loadings)
    first <- if (is.null(previous)) max(length(priors) - 1L, 1L) else max(match(previous$chosen$prior.sd, priors), min(3L, length(priors)))
    objective <- pglmm_latent_objective(lap, map, scale, priors[first])
    part <- objective$part
    mode0 <- objective$at(c(start, no.loadings))$md
    if (is.null(mode0)) phyr_abort("The likelihood could not be computed at the estimates of the model without latent factors.")
    without <- -objective$fn(c(at.base, no.loadings))
    size <- min(priors[first], 0.5)
    starts <- pglmm_fixed_seed({
      warm <- if (!is.null(previous)) c(previous$chosen$par, stats::rnorm(nlevels(species), 0, size / 2))
      n.random <- max(latent$n.start - 1 - !is.null(warm), 0)
      c(list(c(start, pglmm_latent_start(mode0, species, site, k, size))), if (!is.null(warm) && latent$n.start > 1) list(warm),
        lapply(seq_len(n.random), function(i) c(start, stats::rnorm(map$n.loadings, 0, size))))
    })
    # the optimizer works on parameters times the square roots of their approximate curvatures
    # (from the weights of the observations: those of abundant species are much larger
    # than those of rare ones, and the optimizer needed several times more iterations)
    w <- pmax(mode0$cur$w, 0)
    w.species <- as.vector(rowsum(w[!is.na(species)], as.integer(species)[!is.na(species)]))
    lower <- c(rep(-Inf, lap$p), rep(0, n.terms + lap$has.obs), if (lap$has.disp) lap$disp.lower, rep(-Inf, map$n.loadings))
    fit_prior <- function(prior.sd, starts) {
      objective <- pglmm_latent_objective(lap, map, scale, prior.sd)
      curvature <- c(colSums(w * lap$X^2), rep(1, n.terms + lap$has.obs), rep(if (gaussian) 2 * lap$n else 1, lap$ndisp),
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
      fit <- list(prior.sd = prior.sd, objective = objective, best = best, values = values, par = best$par * unit)
      c(fit, list(rescaled = pglmm_latent_rescale(fit, map, species, site)))
    }
    # the priors: from the first one to smaller and to larger values, until the marginal
    # likelihood is so much lower than the best one that the prior has no weight (the
    # same limit as for the intervals: log(0.02) = -3.9)
    fits <- vector("list", length(priors))
    fits[[first]] <- fit_prior(priors[first], starts)
    if (is.null(fits[[first]])) phyr_abort("The model with latent factors could not be fitted.")
    marginal <- rep(-Inf, length(priors))
    marginal[first] <- fits[[first]]$rescaled$logLik
    for (side in list(rev(seq_len(first - 1L)), seq_along(priors)[-seq_len(first)])) {
      near <- fits[[first]]$par
      for (i in side) {
        # (loadings of zero are a stationary point: not only from there)
        fit <- fit_prior(priors[i], list(near, starts[[1]]))
        if (is.null(fit)) next
        fits[[i]] <- fit
        marginal[i] <- fit$rescaled$logLik
        near <- fit$par
        if (marginal[i] < max(marginal) - 4) break
      }
    }
    tried <- !vapply(fits, is.null, TRUE)
    fits <- fits[tried]
    marginal <- marginal[tried]
    chosen <- fits[[if (length(fits) > 1) which.max(marginal) else 1L]]
    list(k = k, lap = lap, part = part, lower = lower, fits = fits, marginal = marginal, chosen = chosen, without = without)
  }

  if (!is.null(latent$k)) {
    k <- latent$k
    fitted <- fit_factors(k)
    factors <- NULL
  } else {
    k.max <- min(latent$k.max, k.limit)
    fitted <- fit_factors(1L)
    factors <- data.frame(k = 0:1, prior.sd = c(NA, unit.y * fitted$chosen$prior.sd),
                          logLik.marginal = c(fitted$without, max(fitted$marginal)))
    while (fitted$k < k.max && which.max(factors$logLik.marginal) == nrow(factors)) {
      more <- fit_factors(fitted$k + 1L, fitted)
      factors <- rbind(factors, data.frame(k = more$k, prior.sd = unit.y * more$chosen$prior.sd, logLik.marginal = max(more$marginal)))
      if (max(more$marginal) <= max(fitted$marginal)) break
      fitted <- more
    }
    k <- fitted$k
    if (which.max(factors$logLik.marginal) == 1L) {
      phyr_inform("The data support no latent factors: the model with one factor is returned, with loadings close to zero.",
                  if (n.few > 0) paste0(" ", n.few, " species with loadings have less than 4 records, which can hide factors of the other species: see min.n of pglmm_latent()."))
    } else if (k == k.max && k.max < k.limit) {
      phyr_warn("The largest number of latent factors tried (", k.max, ") was chosen. Consider increasing k.max of pglmm_latent().")
    }
    latent$k <- k
  }
  lap <- fitted$lap
  part <- fitted$part
  lower <- fitted$lower
  fits <- fitted$fits
  marginal <- fitted$marginal
  chosen <- fitted$chosen
  weights <- if (length(fits) > 1) exp(marginal - max(marginal)) / sum(exp(marginal - max(marginal))) else 1
  prior.sd <- chosen$prior.sd
  priors <- if (length(fits) > 1) {
    data.frame(prior.sd = unit.y * vapply(fits, `[[`, 1, "prior.sd"), logLik.marginal = marginal, weight = weights)
  }
  objective <- chosen$objective
  best <- chosen$best
  par <- chosen$rescaled$par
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
  B <- unit.y * scaling$A %*% par[part$beta]
  s2 <- (unit.y * c(par[part$theta] / scale, par[part$obs]))^2
  names(s2) <- c(names(base$sparse$theta), if (lap$has.obs) "1|obs")
  if (is.null(names(base$sparse$theta))) names(s2) <- names(base$ss)
  structure(list(
    loadings = matrix(unit.y * loadings %*% rotation, ncol = k, dimnames = list(levels(species), factor.names)),
    scores = matrix(scores %*% rotation, ncol = k, dimnames = list(levels(site), factor.names)),
    B = matrix(B, ncol = 1, dimnames = list(colnames(base$X), NULL)), s2 = s2,
    s2resid = if (gaussian) c(residual = unname(unit.y * exp(par[part$phi]))^2), phi = if (lap$has.disp && !gaussian) par[part$phi],
    logLik = now$ll - (if (gaussian) lap$n * log(unit.y) else 0), penalty = objective$penalty(loadings),
    prior.sd = prior.sd * unit.y, unit.y = unit.y,
    # (the free parameters of the loadings, without the rotations)
    df = length(par) - k * (k - 1) / 2, nobs = lap$n, eta = unit.y * current$eta, u = unit.y * unname(as.vector(base.terms$expand(
      (par[part$theta] / scale)[now$lap$pre$term.of.col[now$lap$pre$term.of.col <= n.terms]] *
        current$v[now$lap$pre$term.of.col <= n.terms]))),
    convcode = best$convergence, iterations = best$iterations, objectives = chosen$values, priors = priors, factors = factors,
    latent = latent, family = base$family, base = base, without.loadings = without.loadings,
    par = par, par.mode = chosen$par, lower = lower, objective = objective,
    # (for the intervals of pglmm_associations(): the fits with the other priors)
    fits = lapply(which(weights > 0.02), function(i) {
      fits[[i]]$objective$clear()
      list(par = fits[[i]]$par, objective = fits[[i]]$objective, rotation = fits[[i]]$rescaled$rotation,
           scale = fits[[i]]$rescaled$scale, weight = weights[i])
    })
  ), class = "pglmm_latent")
}

# The covariance matrix of the parameters at the mode par of the penalized likelihood
# objective: the inverse of the Hessian (central differences of the gradient), without the
# directions of the rotations of the k factors and the variances at zero (lower: the
# lower bounds)
pglmm_latent_vcov <- function(par, objective, lower, k) {
  free <- which(par > lower + 1e-3)
  gr <- objective$gr
  h <- 1e-4 * pmax(abs(par[free]), 1)
  H <- vapply(seq_along(free), function(i) {
    e <- replace(numeric(length(par)), free[i], h[i])
    (gr(par + e) - gr(par - e))[free] / (2 * h[i])
  }, numeric(length(free)))
  objective$clear()
  decomposition <- eigen((H + t(H)) / 2, symmetric = TRUE)
  keep <- seq_len(length(free) - k * (k - 1) / 2)
  bad <- decomposition$values[keep] <= 1e-8 * decomposition$values[1]
  if (any(bad)) {
    phyr_warn("The Hessian is not positive definite: the intervals are not reliable.")
    keep <- keep[!bad]
  }
  vectors <- decomposition$vectors[, keep, drop = FALSE]
  V <- matrix(0, length(par), length(par))
  V[free, free] <- tcrossprod(vectors %*% diag(1 / sqrt(decomposition$values[keep]), length(keep)))
  V
}

# nsim draws of the loadings (an array species x factors x draws), from the normal
# approximation at the mode, with the factors scaled as in the estimates
# (pglmm_latent_rescale()), and from the fits with the different standard deviations of the
# prior in proportion to their weights
pglmm_latent_draws <- function(object, nsim) {
  k <- object$latent$k
  n.species <- nrow(object$loadings)
  weights <- vapply(object$fits, `[[`, 1, "weight")
  of.fit <- sample.int(length(weights), nsim, replace = TRUE, prob = weights)
  out <- array(0, c(n.species, k, nsim), dimnames = list(rownames(object$loadings), NULL, NULL))
  for (i in unique(of.fit)) {
    fit <- object$fits[[i]]
    idx <- fit$objective$part$loadings
    decomposition <- eigen(pglmm_latent_vcov(fit$par, fit$objective, object$lower, k)[idx, idx], symmetric = TRUE)
    # (the symmetric square root, which is unique: rounding errors change the eigenvectors)
    root <- decomposition$vectors %*% (sqrt(pmax(decomposition$values, 0)) * t(decomposition$vectors))
    for (draw in which(of.fit == i)) {
      loadings <- matrix(fit$par[idx] + root %*% stats::rnorm(length(idx)), ncol = k)
      out[, , draw] <- object$unit.y * loadings %*% fit$rotation %*% diag(fit$scale, k)
    }
  }
  out
}

#' @rdname pglmm_latent
#' @param object,x A model fitted with `latent`.
#' @param conf.int Whether to compute intervals of the covariances and correlations, from
#'   simulated loadings (normal approximation, averaged over the standard deviations of the
#'   prior that the data support). This takes several times longer than the fit with
#'   hundreds of species.
#' @param level The level of the intervals.
#' @param nsim The number of simulated loadings.
#' @return `pglmm_associations()`: a list with the matrices `cov` (\eqn{\Lambda \Lambda^\top}{Lambda Lambda'}) and
#'   `cor`, and, with `conf.int = TRUE`, `cov.lower`, `cov.upper`, `cor.lower` and `cor.upper`.
#' @export
pglmm_associations <- function(object, conf.int = FALSE, level = 0.95, nsim = 1000) {
  if (!inherits(object, "pglmm_latent")) phyr_abort("pglmm_associations() needs a model fitted with latent factors.")
  if (!is.numeric(level) || length(level) != 1 || is.na(level) || level <= 0 || level >= 1) {
    phyr_abort("level should be a number between 0 and 1.")
  }
  to_cor <- function(covariance) {
    size <- sqrt(diag(covariance))
    # (rounding errors: exactly one on the diagonal)
    out <- covariance / outer(size, size)
    diag(out) <- 1
    out
  }
  if (ncol(object$loadings) == 1) {
    phyr_inform("With one latent factor, all the correlations are 1 or -1, and so are their intervals: use the covariances (cov).")
  }
  covariance <- tcrossprod(object$loadings)
  out <- list(cov = covariance, cor = to_cor(covariance))
  if (conf.int) {
    draws <- pglmm_fixed_seed(pglmm_latent_draws(object, nsim))
    low <- lower.tri(covariance, diag = TRUE)
    samples <- vapply(seq_len(nsim), function(i) {
      sample <- tcrossprod(matrix(draws[, , i], nrow(covariance)))
      c(sample[low], to_cor(sample)[low])
    }, numeric(2 * sum(low)))
    limits <- apply(samples, 1, stats::quantile, probs = c((1 - level) / 2, (1 + level) / 2), names = FALSE)
    full <- function(values) {
      M <- covariance
      M[low] <- values
      M[upper.tri(M)] <- t(M)[upper.tri(M)]
      M
    }
    of.cov <- seq_len(sum(low))
    out <- c(out, list(cov.lower = full(limits[1, of.cov]), cov.upper = full(limits[2, of.cov]),
                       cor.lower = full(limits[1, -of.cov]), cor.upper = full(limits[2, -of.cov])))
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
    base$sparse$theta[] <- sqrt(object$s2[seq_along(base$sparse$theta)] / (if (is.null(object$s2resid)) 1 else object$s2resid))
    # (gaussian models: relative to the residual standard deviation, except this one)
    base$ss[] <- if (is.null(object$s2resid)) sqrt(object$s2) else c(base$sparse$theta, sqrt(object$s2resid))
    eta <- stats::predict(base, newdata = newdata, type = "link", allow.new.levels = TRUE)
    eta <- as.numeric(if (is.data.frame(eta)) eta[[1]] else as.matrix(eta)[, 1])
    sp <- match(as.character(newdata[[object$latent$species]]), rownames(object$loadings))
    no.loadings <- as.character(newdata[[object$latent$species]]) %in% object$without.loadings
    if (anyNA(sp[!no.loadings])) phyr_abort("newdata has species that are not in the fit: they have no loadings.")
    site <- match(as.character(newdata[[object$latent$site]]), rownames(object$scores))
    part <- rowSums(object$loadings[sp, , drop = FALSE] * object$scores[site, , drop = FALSE])
    eta <- eta + ifelse(is.na(site) | no.loadings, 0, part)
  }
  if (type == "link" || !is.null(object$s2resid)) eta else pglmm_family_spec(object$family)$linkinv(eta)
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
  cat("pglmm with ", x$latent$k, " latent factor", if (x$latent$k > 1) "s", if (!is.null(x$factors)) " (chosen from the data)",
      " (experimental), family ", x$family, "\n",
      nrow(x$loadings) + length(x$without.loadings), " species (", x$latent$species,
      if (length(x$without.loadings)) paste0("; ", length(x$without.loadings), " without loadings, with less than ", x$latent$min.n, " records"), "), ", nrow(x$scores), " sites (", x$latent$site, "), ",
      x$nobs, " observations\n", sep = "")
  cat("logLik ", format(x$logLik, digits = digits), " (without factors: ", format(x$base$logLik, digits = digits),
      "); prior of the loadings N(0, ", format(x$prior.sd, digits = digits), "^2)",
      if (!is.null(x$priors)) ", chosen from the data", "\n", sep = "")
  cat("\nVariances of the random terms:\n")
  print(c(x$s2, x$s2resid), digits = digits)
  cat("\nFixed effects:\n")
  print(x$B[, 1], digits = digits)
  cat("\nMean variance of the species due to the factors:", format(mean(rowSums(x$loadings^2)), digits = digits), "\n")
  if (x$convcode != 0) cat("The optimizer did not converge.\n")
  invisible(x)
}
