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
#' see [`pglmm_latent-methods`] for the methods available.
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
#' `(1 | sp__@site)`) but without spatial or temporal terms, correlated intercepts and slopes (`(1 + x | sp)`: use `(1 | sp) + (x | sp)`), repulsion, `samp_var` or `ziformula`. Gaussian models have the same residual
#' variance for all species: standardize the response of each species if their scales
#' differ.
#'
#' REML is not available because it would change little in most models: it corrects the
#' variances for the estimation of the fixed effects, not of the loadings, which are usually
#' many more. It would matter with many fixed effects compared with the number of sites, e.g. a
#' fixed intercept and slope for each species and few sites: the variances and covariances are
#' then somewhat too small (for gaussian models, by a factor of about \eqn{(m - p) / m} with
#' \eqn{m} sites and \eqn{p} fixed effects per species). Random effects of species, e.g.
#' `(1 | sp__)`, avoid this.
#'
#' With a nested term `(1 | sp__@site)`, the covariance matrix of the species of a site is the
#' sum of a part that follows the phylogeny (closely related species occur together) and of
#' \eqn{\Omega}{Omega}, the associations that the phylogeny does not explain. If related species
#' occur together, include this term: without it, the factors describe that pattern too, and
#' `k` is often too large.
#'
#' @section Phylogenetic loadings:
#' With `~ sp__ | site` (two underscores, as in the random terms), closely related species have
#' similar loadings: they respond similarly to the unmeasured variables. The prior correlations
#' of the loadings of a factor are \eqn{h C + (1 - h) I}, with the correlations \eqn{C} from
#' `cov_ranef` and the phylogenetic signal \eqn{h} (`signal`), chosen among 0 (the model
#' `~ sp | site`), 0.5 and 0.95. This helps when the loadings have phylogenetic signal,
#' as species then also learn from their relatives, and [predict()] gives the
#' loadings of new species of the phylogeny. In simulations without signal in the loadings, the estimates were as
#' good as those of `~ sp | site`; in data without factors, one was found somewhat more
#' often (in 4% instead of 1% of the data sets). The nested term `(1 | sp__@site)` is different:
#' it gives related species positive covariances only, the same in all clades.
#'
#' @param formula A formula `~ species | site`: the variable with loadings, and
#'   that with scores. `~ species__ | site`: phylogenetic loadings (see below), with the phylogeny or covariance
#'   matrix of the species in `cov_ranef`.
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
#' @param signal For phylogenetic loadings: the share of the phylogeny in the prior variance of the loadings, from
#'   0 (independent species) to 1. `NULL` (the default): chosen from the data, as `prior.sd`.
#' @return `pglmm_latent()`: a list of settings. `pglmm()` with `latent` returns an object
#'   of class `"pglmm_latent"`, with the elements `loadings`, `scores`, `B`, `B.cov`, `s2` (the
#'   variances of the random terms), `s2resid` (gaussian models), `logLik` (without the prior), `eta`, `convcode`, `prior.sd`, `signal` (phylogenetic loadings), `priors`
#'   (the approximate log marginal likelihood of each `prior.sd`, and `signal`, tried), `factors` (that of
#'   each number of factors tried; when one more factor increases it by more than 10, the model
#'   with fewer factors is only fitted with the `prior.sd` given there, not with its best one) and `base` (the model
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
pglmm_latent <- function(formula, k = NULL, prior.sd = NULL, n.start = 3, maxit = 500, k.max = 8, min.n = 1, signal = NULL) {
  bar <- if (inherits(formula, "formula") && length(formula) == 2) formula[[2]]
  if (!is.call(bar) || !identical(bar[[1]], as.name("|")) || !is.name(bar[[2]]) || !is.name(bar[[3]])) {
    phyr_abort("The formula of pglmm_latent() should be ~ species | site, with the names of two variables.")
  }
  phylo <- grepl("__$", as.character(bar[[2]]))
  if (grepl("__$", as.character(bar[[3]]))) {
    phyr_abort("The scores of the sites are independent: a covariance matrix of the sites (", as.character(bar[[3]]),
               ") is not available in pglmm_latent().")
  }
  if (!is.null(signal)) {
    if (!phylo) {
      phyr_abort("signal is only used with phylogenetic loadings: write the species with two underscores, ",
                 "e.g. pglmm_latent(~ ", as.character(bar[[2]]), "__ | ", as.character(bar[[3]]), ").")
    }
    if (!(is.numeric(signal) && length(signal) == 1 && !is.na(signal) && signal >= 0 && signal <= 1)) {
      phyr_abort("signal should be a number between 0 and 1, or NULL (chosen from the data).")
    }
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
                 min.n = min.n, phylo = phylo, signal = if (phylo) signal else 0),
            class = "pglmm_latent_spec")
}

# Checks of the arguments of pglmm() with latent factors, before the fit
pglmm_latent_check <- function(latent, bayes, REML, ziformula, random.effects) {
  if (!inherits(latent, "pglmm_latent_spec")) {
    phyr_abort("latent should be given by pglmm_latent(), e.g. latent = pglmm_latent(~ sp | site).")
  }
  if (!isFALSE(bayes)) phyr_abort("Latent factors are not available with bayes = TRUE yet.")
  # (no statistical reason against REML, but log|X' V^-1 X| depends on the loadings too: it would
  # be needed in the gradients, the scales of the factors and the intervals, for a small gain)
  if (!isFALSE(REML)) {
    phyr_abort("Latent factors are not available with REML = TRUE: use REML = FALSE (the default). ",
               "REML only corrects the variances for the estimation of the fixed effects, which matters little ",
               "unless there are many of them compared with the number of sites ",
               "(e.g. a fixed intercept for each species and few sites).")
  }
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

# The functions of the family, without the parameters that the response does not determine
# (the cutpoints of ordered beta models without 0 or 1), as in the fit without factors
pglmm_latent_spec <- function(family, Y) {
  spec <- pglmm_family_spec(family)
  if (is.null(spec$for_response)) spec else spec$for_response(Y)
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
    n.base = n.base, k = k, n.loadings = nlevels(species) * k, idx = idx, loading = as.integer(loading[idx]), a = a, b = b, position = position,
    # for the gradient: the nonzeros of Z that are loadings (col: their column) ...
    row = row[idx], col = Zt@j[idx] + 1L,
    # ... and the pairs with a loading: the loading, the other value of the
    # pair, the entry of M^-1 and the row
    pair = list(loading = as.integer(c(loading[a[pair.a]], loading[b[pair.b]])), other = c(b[pair.a], a[pair.b]),
                entry = c(entry[pair.a], entry[pair.b]), row = row[c(a[pair.a], b[pair.b])],
                term = term[c(b[pair.a], a[pair.b])])
  )
  list(setup = setup, map = map)
}

# The setup with new loadings (a vector: the species vary the fastest)
pglmm_latent_update <- function(setup, map, loadings) {
  setup$Z@x[map$idx] <- loadings[map$loading]
  setup$wmap.ia@x <- latent_products_cpp(setup$Z@x, map$a, map$b, map$position)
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
  latent_grad_cpp(map$n.loadings, map$loading, map$row, map$col, gradient$u, mode$cur$v, mode$cur$g, gradient$lambda.v,
                  pair$loading, pair$other, pair$entry, pair$row, pair$term, gradient$w.tilde, gradient$Minv,
                  as.numeric(theta), lap$pre$Z@x)
}

# The functions of the fit: par = c(fixed effects (of the scaled X), standard deviations of
# the terms (times the square roots of their scale factors), that of 1|obs, dispersion,
# loadings). prior.cor: the correlations of the loadings of a factor among species
# (pglmm_latent_prior_cor()), NULL if they are independent
pglmm_latent_objective <- function(lap, map, scale, prior.sd, prior.cor = NULL) {
  n.par <- c(beta = lap$p, theta = map$n.base, obs = as.integer(lap$has.obs), phi = lap$ndisp, loadings = map$n.loadings)
  part <- split(seq_len(sum(n.par)), factor(rep(names(n.par), n.par), levels = names(n.par)))
  state <- new.env(parent = emptyenv())
  state$v <- rep(0, lap$pre$q)
  state$o <- rep(0, lap$n)
  # (errors of the mode of about 1e-6 for the optimizer, which change the likelihood much less
  # than its tolerance; see precise())
  state$tol <- 1e-12
  cache <- new.env(parent = emptyenv())
  # the inverse of the prior covariance matrix times the loadings
  prior_times <- function(loadings) {
    if (!is.finite(prior.sd)) return(0 * loadings)
    (if (is.null(prior.cor)) loadings else as.vector(prior.cor$inverse %*% matrix(loadings, ncol = map$k))) / prior.sd^2
  }
  penalty <- function(loadings) 0.5 * sum(loadings * prior_times(loadings))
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
       loadings - prior_times(par[part$loadings]))
  }
  # (frees the last factorization)
  clear <- function() {
    rm(list = ls(cache), envir = cache)
    state$L <- NULL
  }
  # the next modes with the precision of the other models (estimates, second derivatives)
  precise <- function() {
    clear()
    state$tol <- NULL
  }
  list(fn = fn, gr = gr, at = at, part = part, penalty = penalty, clear = clear, precise = precise, prior.cor = prior.cor)
}

# The correlations C of the species (levels) for phylogenetic loadings, from the phylogeny or
# covariance matrix covariance of cov_ranef. The tree starts at the most recent common ancestor of
# the species of the fit (fitted), as in the random terms; species outside of that clade (for
# predictions) are independent of the others
pglmm_latent_species_cor <- function(covariance, levels, fitted = levels) {
  if (inherits(covariance, "phylo")) {
    both <- union(levels, fitted)
    if (length(both) < length(covariance$tip.label)) covariance <- ape::keep.tip(covariance, both)
    V <- ape::vcv(covariance)
    root <- if (length(fitted) > 1) min(V[fitted, fitted]) else 0
    size <- diag(V) - root
    V <- pmax(V - root, 0)
    size[size <= 0] <- 1
    diag(V) <- size
  } else {
    V <- as.matrix(covariance)
  }
  stats::cov2cor(V[levels, levels, drop = FALSE])
}

# The prior correlations of the loadings: signal * C + (1 - signal) * I
pglmm_latent_prior_cor <- function(C, signal) {
  if (is.null(C) || signal == 0) return(NULL)
  K <- signal * C
  diag(K) <- 1
  R <- tryCatch(chol(K), error = function(e) NULL)
  if (is.null(R)) {
    phyr_abort("The covariance matrix of the loadings is not positive definite: use a signal below 1 in pglmm_latent().")
  }
  list(inverse = chol2inv(R), logdet = 2 * sum(log(diag(R))))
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
  # The matrices H_j = F' W_j F + I / prior.sd^2, their inverses and log determinants
  with.loading <- which(!is.na(species))
  of.species <- as.integer(species)[with.loading]
  of.site <- as.integer(site)[with.loading]
  factor.cols <- fit$objective$at(fit$par)$lap$pre$cols[map$n.base + seq_len(k)]
  # (phylogenetic loadings: those of different species are not independent, so H is one matrix
  # over all the loadings, with the blocks F' W_j F and the inverse of the prior covariance
  # matrix; blocks.inverse has the block of each species of H^-1, by row)
  prior.cor <- fit$objective$prior.cor
  species_information <- function(now, inverse = FALSE) {
    w <- pmax(now$md$cur$w, 0)[with.loading]
    scores <- matrix(now$md$cur$v[unlist(factor.cols)], ncol = k)[of.site, , drop = FALSE]
    products <- rowsum(w * scores[, rep(seq_len(k), k), drop = FALSE] * scores[, rep(seq_len(k), each = k), drop = FALSE], of.species)
    if (!is.null(prior.cor)) {
      m <- nrow(products)
      H <- kronecker(diag(k), prior.cor$inverse / fit$prior.sd^2)
      # (the positions of the entries (a, b) of the block of each species)
      a <- rep(seq_len(k), k)
      b <- rep(seq_len(k), each = k)
      at <- cbind(as.vector(outer(seq_len(m), (a - 1L) * m, "+")), as.vector(outer(seq_len(m), (b - 1L) * m, "+")))
      H[at] <- H[at] + as.vector(products)
      R <- chol(H)
      return(list(w = w, scores = scores, logdet = 2 * sum(log(diag(R))),
                  blocks.inverse = if (inverse) matrix(chol2inv(R)[at], m)))
    }
    R <- lapply(seq_len(nrow(products)), function(j) chol(matrix(products[j, ], k) + diag(k) / fit$prior.sd^2))
    blocks.inverse <- if (inverse) matrix(t(vapply(R, function(r) as.vector(chol2inv(r)), numeric(k^2))), ncol = k^2)
    if (inverse && k == 1L) blocks.inverse <- matrix(blocks.inverse, ncol = 1)
    list(w = w, scores = scores, logdet = 2 * sum(vapply(R, function(r) sum(log(diag(r))), 1)), blocks.inverse = blocks.inverse)
  }
  value <- function(log.scale) {
    par <- par_at(exp(log.scale))
    now <- fit$objective$at(par)
    if (is.null(now$md)) return(Inf)
    fit$objective$fn(par) + 0.5 * species_information(now)$logdet
  }
  # its gradient: the log scale of a factor changes eta by a (its part of eta) at fixed random effects,
  # which change by dv = M^-1 (D Z'g - Theta Z' Wt a) (see pglmm_laplace_curvature())
  value_gradient <- function(log.scale) {
    par <- par_at(exp(log.scale))
    now <- fit$objective$at(par)
    if (is.null(now$md)) return(rep(0, k))
    of.objective <- colSums(matrix(fit$objective$gr(par)[idx] * par[idx], ncol = k))
    setup <- now$lap$pre
    current <- now$md$cur
    theta.col <- abs(now$ss[seq_len(now$lap$nt)])[setup$term.of.col]
    s2 <- if (now$lap$has.obs) now$ss[now$lap$nt + 1L]^2 else 0
    denom <- 1 + s2 * current$w
    information <- species_information(now, inverse = TRUE)
    a <- matrix(0, now$lap$n, k)
    a[with.loading, ] <- matrix(par[idx], ncol = k)[of.species, ] * information$scores
    rhs <- -theta.col * pglmm_sptmm(setup$Z, a * (current$w / denom))
    for (l in seq_len(k)) rhs[factor.cols[[l]], l] <- rhs[factor.cols[[l]], l] + pglmm_sptmv(setup$Z, current$g)[factor.cols[[l]]]
    dv <- pglmm_sparse_solve(now$md$L, setup, rhs)
    dw.eta <- (if (is.function(current$dw)) current$dw() else current$dw) * (current$w > 0)
    # (the scores times H_j^-1, by row)
    H.inv <- information$blocks.inverse
    solved <- vapply(seq_len(k), function(l) rowSums(information$scores * H.inv[of.species, (l - 1L) * k + seq_len(k), drop = FALSE]),
                     numeric(length(with.loading)))
    leverage <- rowSums(solved * information$scores)
    of.logdet <- vapply(seq_len(k), function(l) {
      dw <- (dw.eta * (a[, l] + pglmm_spmv(setup$Z, theta.col * dv[, l])) / denom)[with.loading]
      d.scores <- matrix(dv[unlist(factor.cols), l], ncol = k)[of.site, , drop = FALSE]
      sum(dw * leverage) + 2 * sum(information$w * rowSums(solved * d.scores))
    }, 1)
    of.objective + 0.5 * of.logdet
  }
  best <- stats::nlminb(rep(0, k), value, value_gradient, lower = -5, upper = 2, control = list(rel.tol = 1e-9))
  scale <- exp(best$par)
  list(par = par_at(scale), rotation = rotation, scale = scale, logLik = -best$objective - length(idx) * log(fit$prior.sd) - (if (is.null(prior.cor)) 0 else 0.5 * k * prior.cor$logdet))
}

# The covariance matrix of the fixed effects (of the scaled X) of a fit of pglmm_latent_fit(), as
# in the other models (see R/pglmm-se.R): that given the other parameters (the inverse of the block
# H_bb of the Hessian), plus the part of the uncertainty of the variances, dispersion and
# loadings. The first one is at the estimates. The second one is at the maximum of the penalized
# likelihood, where the Hessian is positive definite (it is not always, at the loadings whose scale was
# estimated again), as the difference between the block of the fixed effects of its inverse
# and H_bb^-1. The columns of the inverse are solved with conjugate directions, whose products with the
# Hessian are differences of gradients: with the scaling of the optimizer, a few tens of gradients,
# instead of two for each loading. The directions are kept for the next columns.
# The Hessian is singular along the rotations of the factors, but the solutions are not changed by them.
pglmm_latent_bcov <- function(fit, lower, tol = 1e-4) {
  objective <- fit$objective
  beta <- objective$part$beta
  p <- length(beta)
  if (!p) return(matrix(0, 0, 0))
  given_at <- function(par) {
    H <- vapply(beta, function(j) {
      h <- 1e-4 * max(abs(par[j]), 1)
      e <- replace(numeric(length(par)), j, h)
      (objective$gr(par + e) - objective$gr(par - e))[beta] / (2 * h)
    }, numeric(p))
    tryCatch(solve((H + t(H)) / 2), error = function(e) matrix(NA_real_, p, p))
  }
  given <- given_at(fit$rescaled$par)
  mode <- fit$par
  scaled <- fit$scaled_at(mode)
  # (without the variances at zero)
  free <- as.numeric(mode > lower + 1e-3)
  gradient_at <- function(par) scaled$to_x_gradient(free * objective$gr(par))
  H_times <- function(d) {
    h <- 1e-3 / sqrt(sum(d^2))
    move <- h * free * scaled$to_par(d)
    (gradient_at(mode + move) - gradient_at(mode - move)) / (2 * h)
  }
  # directions D with D' H D = I, and H D
  D <- H.D <- matrix(0, length(mode), 0)
  total <- matrix(0, p, p)
  failed <- FALSE
  for (j in seq_len(p)) {
    rhs <- scaled$to_x_gradient(replace(numeric(length(mode)), beta[j], 1))
    x <- as.vector(D %*% crossprod(D, rhs))
    residual <- rhs - as.vector(H.D %*% crossprod(D, rhs))
    while (sqrt(sum(residual^2)) > tol * sqrt(sum(rhs^2))) {
      d <- residual - as.vector(D %*% crossprod(H.D, residual))
      H.d <- H_times(d)
      size <- sum(d * H.d)
      failed <- !is.finite(size) || size <= 1e-8 * sum(d^2) || ncol(D) > 2 * sum(free)
      if (failed) break
      d <- d / sqrt(size)
      H.d <- H.d / sqrt(size)
      D <- cbind(D, d, deparse.level = 0)
      H.D <- cbind(H.D, H.d, deparse.level = 0)
      along <- sum(d * residual)
      x <- x + along * d
      residual <- residual - along * H.d
    }
    if (failed) break
    total[, j] <- scaled$to_par(x)[beta]
  }
  added <- if (!failed) (total + t(total)) / 2 - given_at(mode)
  if (failed || !all(is.finite(added))) {
    pglmm_warn_given()
    return(given)
  }
  # (positive semidefinite, up to rounding errors)
  decomposition <- eigen(added, symmetric = TRUE)
  given + decomposition$vectors %*% (pmax(decomposition$values, 0) * t(decomposition$vectors))
}

# Adds the latent factors latent (pglmm_latent()) to the fitted model base
# (cov_ranef: that given to pglmm(), for phylogenetic loadings)
pglmm_latent_fit <- function(base, latent, verbose = FALSE, cov_ranef = NULL) {
  gaussian <- identical(base$engine, "sparse_gaussian")
  if (length(pglmm_cor_pairs(base))) {
    phyr_abort("Latent factors are not available with correlated random intercepts and slopes yet: use independent ones, ",
               "e.g. (1 | sp) + (x | sp) instead of (1 + x | sp).")
  }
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
  if (latent$phylo) {
    covariance <- cov_ranef[[latent$species]]
    if (!inherits(covariance, c("phylo", "matrix", "Matrix"))) {
      phyr_abort("Phylogenetic loadings (", latent$species, "__) need the phylogeny or covariance matrix of ", latent$species,
                 " in cov_ranef.")
    }
    all.species <- levels(droplevels(as.factor(base$data[[latent$species]])))
    absent <- setdiff(all.species, if (inherits(covariance, "phylo")) covariance$tip.label else rownames(covariance))
    if (length(absent)) {
      phyr_abort("Species that are not in cov_ranef: ", paste(utils::head(absent, 5), collapse = ", "), if (length(absent) > 5) ", ...", ".")
    }
    # (for the predictions of new species)
    latent$covariance <- covariance
    latent$fitted <- all.species
    species.cor <- pglmm_latent_species_cor(covariance, levels(species), all.species)
  } else {
    species.cor <- NULL
  }
  # the shares of the phylogeny in the prior variance of the loadings (0.95: 1 can be nearly singular)
  signals <- if (!is.null(latent$signal)) latent$signal else c(0, 0.5, 0.95)
  prior.cors <- lapply(signals, function(signal) pglmm_latent_prior_cor(species.cor, signal))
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
  spec <- if (gaussian) pglmm_latent_gaussian() else pglmm_latent_spec(base$family, base$Y)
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
    # (the weights of gaussian models are constant: one factorization gives the mode)
    lap$reuse.factor <- !gaussian
    no.loadings <- rep(0, map$n.loadings)
    first <- if (is.null(previous)) max(length(priors) - 1L, 1L) else max(match(previous$chosen$prior.sd, priors), min(3L, length(priors)))
    first.signal <- if (is.null(previous)) (length(signals) + 1L) %/% 2L else previous$chosen$i.signal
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
    lower <- c(rep(-Inf, lap$p), rep(0, n.terms + lap$has.obs), if (lap$has.disp) lap$disp.lower, rep(-Inf, map$n.loadings))
    with.loading <- which(!is.na(species))
    fit_prior <- function(prior.sd, i.signal, starts) {
      prior.cor <- prior.cors[[i.signal]]
      objective <- pglmm_latent_objective(lap, map, scale, prior.sd, prior.cor)
      # the optimizer works on parameters times the square roots of their approximate curvatures at the
      # start par: the average information (pglmm_laplace_curvature()) and, for the loadings, the
      # weights of the observations of their species (those of abundant species are much larger
      # than those of rare ones). Without them it needs several times more iterations
      # (phylogenetic loadings: the Cholesky factor R of these weights plus the inverse of the prior
      # covariance matrix, as closely related species have strongly correlated loadings. The
      # optimizer works on x = (others / unit, R loadings))
      unit_at <- function(par) {
        now <- objective$at(par)
        if (is.null(now$md)) now <- objective$at(c(start, no.loadings))
        w <- pmax(now$md$cur$w, 0)
        information <- tryCatch(diag(pglmm_laplace_curvature(now$md, now$ss, now$lap, new.env(), fit.beta = FALSE, phi = now$phi)),
                                error = function(e) NULL)
        others <- if (is.null(information) || !all(is.finite(information))) {
          c(colSums(w * lap$X^2), rep(1, n.terms + lap$has.obs + lap$ndisp))
        } else {
          # (over the parameters of the optimizer, and without the standard deviations of the
          # factors, which are fixed)
          information[-(lap$p + n.terms + seq_len(k))] *
            c(rep(1, lap$p), 1 / scale, if (lap$has.obs) 2 * par[part$obs], rep(1, lap$ndisp))^2
        }
        of.species <- as.vector(rowsum(w[with.loading], as.integer(species)[with.loading]))
        if (!is.null(prior.cor)) {
          return(list(unit = c(1 / sqrt(pmax(others, 1)), rep(1, map$n.loadings)),
                      R = chol(prior.cor$inverse / prior.sd^2 + diag(of.species, length(of.species)))))
        }
        of.loadings <- of.species + if (is.finite(prior.sd)) 1 / prior.sd^2 else 0
        list(unit = 1 / sqrt(pmax(c(others, rep(of.loadings, k)), 1)))
      }
      transform_loadings <- function(x, scaling, f) {
        if (!is.null(scaling$R)) x[part$loadings] <- as.vector(f(scaling$R, matrix(x[part$loadings], ncol = k)))
        x
      }
      to_par <- function(x, scaling) transform_loadings(x * scaling$unit, scaling, backsolve)
      to_x <- function(par, scaling) transform_loadings(par / scaling$unit, scaling, `%*%`)
      to_x_gradient <- function(g, scaling) {
        transform_loadings(g * scaling$unit, scaling, function(R, G) backsolve(R, G, transpose = TRUE))
      }
      # (the search from another start stops when it is at the best solution found so far: about
      # the same objective and the same linear predictor)
      found <- NULL
      runs <- vector("list", length(starts))
      for (i in seq_along(starts)) {
        scaling <- unit_at(starts[[i]])
        gradient <- function(x) {
          if (!is.null(found) && abs(objective$fn(to_par(x, scaling)) - found$objective) < 0.5) {
            now <- objective$at(to_par(x, scaling))$md
            if (!is.null(now) && sum(found$w * (now$cur$eta - found$eta)^2) < 1) {
              stop(structure(class = c("phyr_same_solution", "error", "condition"), list(message = "same solution", call = NULL)))
            }
          }
          to_x_gradient(objective$gr(to_par(x, scaling)), scaling)
        }
        run <- tryCatch(stats::nlminb(to_x(starts[[i]], scaling), function(x) objective$fn(to_par(x, scaling)), gradient, lower = lower / scaling$unit,
                                      control = list(iter.max = latent$maxit, eval.max = 2 * latent$maxit, rel.tol = 1e-9,
                                                     trace = as.integer(verbose))),
                        phyr_same_solution = function(e) replace(found, "par", list(to_x(found$par, scaling))), error = function(e) NULL)
        if (is.null(run)) next
        run$par <- to_par(run$par, scaling)
        runs[[i]] <- run
        if (i < length(starts) && (is.null(found) || run$objective < found$objective)) {
          current <- objective$at(run$par)$md$cur
          found <- c(run[c("par", "objective", "convergence", "iterations", "evaluations", "message")],
                     list(eta = current$eta, w = pmax(current$w, 0)))
        }
      }
      values <- vapply(runs, function(r) if (is.null(r)) Inf else r$objective, 1)
      if (!any(is.finite(values))) return(NULL)
      best <- runs[[which.min(values)]]
      fit <- list(prior.sd = prior.sd, i.signal = i.signal, signal = signals[i.signal], objective = objective, best = best, values = values, par = best$par)
      scaled_at <- function(par) {
        scaling <- unit_at(par)
        list(to_par = function(x) to_par(x, scaling), to_x_gradient = function(g) to_x_gradient(g, scaling))
      }
      c(fit, list(scaled_at = scaled_at, rescaled = pglmm_latent_rescale(fit, map, species, site)))
    }
    # (a matrix of fits: prior.sd x signal; not all are tried)
    fits <- matrix(list(), length(priors), length(signals))
    marginal <- matrix(-Inf, length(priors), length(signals))
    cell <- cbind(first, first.signal)
    fits[[first, first.signal]] <- fit_prior(priors[first], first.signal, starts)
    if (is.null(fits[[first, first.signal]])) phyr_abort("The model with latent factors could not be fitted.")
    marginal[cell] <- fits[[first, first.signal]]$rescaled$logLik
    list(k = k, lap = lap, part = part, lower = lower, first = cell, fits = fits, marginal = marginal,
         chosen = fits[[first, first.signal]], without = without, start = starts[[1]], fit_prior = fit_prior, complete = FALSE)
  }
  # The model fitted (fit_factors()) with the other priors: from the first one to smaller and to larger
  # values, until the marginal likelihood is so much lower than the best one that the prior
  # has no weight (the same limit as for the intervals: log(0.02) = -3.9). Phylogenetic loadings:
  # over the signals with the first prior.sd, and then over prior.sd with the best signal
  fit_other_priors <- function(fitted) {
    if (fitted$complete) return(fitted)
    along <- function(fitted, from, over) {
      n <- dim(fitted$marginal)[over]
      for (side in list(rev(seq_len(from[over] - 1L)), seq_len(n)[-seq_len(from[over])])) {
        near <- fitted$fits[[from[1], from[2]]]$par
        for (i in side) {
          cell <- replace(from, over, i)
          # (loadings of zero are a stationary point: then not only from there)
          small <- sqrt(mean(near[fitted$part$loadings]^2)) < 0.1 * priors[cell[1]]
          fit <- fitted$fit_prior(priors[cell[1]], cell[2], c(list(near), if (small) list(fitted$start)))
          if (is.null(fit)) next
          fitted$fits[[cell[1], cell[2]]] <- fit
          fitted$marginal[cell[1], cell[2]] <- fit$rescaled$logLik
          near <- fit$par
          if (fit$rescaled$logLik < max(fitted$marginal) - 4) break
        }
      }
      fitted
    }
    from <- as.integer(fitted$first)
    if (length(signals) > 1) {
      fitted <- along(fitted, from, 2L)
      from[2] <- which.max(fitted$marginal[from[1], ])
    }
    fitted <- along(fitted, from, 1L)
    # (one prior given by the user can be infinite, without a marginal likelihood)
    if (length(fitted$marginal) > 1) fitted$chosen <- fitted$fits[[which.max(fitted$marginal)]]
    fitted$complete <- TRUE
    fitted
  }

  if (!is.null(latent$k)) {
    k <- latent$k
    fitted <- fit_other_priors(fit_factors(k))
    factors <- NULL
  } else {
    # One factor more until the marginal likelihood does not increase. When it changes by more than
    # clear with the first prior, the other priors, which change it much less, are not needed
    # for this decision
    clear <- 10
    # (a factor whose loadings are estimated as zero gives the same likelihood as without it, up
    # to rounding errors: not a gain)
    min.gain <- 0.01
    k.max <- min(latent$k.max, k.limit)
    row_of <- function(fitted) data.frame(k = fitted$k, prior.sd = unit.y * fitted$chosen$prior.sd, logLik.marginal = max(fitted$marginal))
    if (latent$phylo) {
      row_without_signal <- row_of
      row_of <- function(fitted) cbind(row_without_signal(fitted), signal = fitted$chosen$signal)[c("k", "prior.sd", "signal", "logLik.marginal")]
    }
    fitted <- fit_factors(1L)
    if (max(fitted$marginal) < fitted$without + clear) fitted <- fit_other_priors(fitted)
    factors <- row_of(fitted)[c(1, 1), ]
    factors[1, ] <- NA
    factors$k[1] <- 0L
    factors$logLik.marginal[1] <- fitted$without
    rownames(factors) <- NULL
    supported <- max(fitted$marginal) > fitted$without + min.gain
    while (supported && fitted$k < k.max) {
      more <- fit_factors(fitted$k + 1L, fitted)
      if (more$marginal[more$first] < fitted$marginal[more$first] + clear) {
        fitted <- fit_other_priors(fitted)
        factors[nrow(factors), ] <- row_of(fitted)
        if (more$marginal[more$first] > max(fitted$marginal) - clear) more <- fit_other_priors(more)
      }
      factors <- rbind(factors, row_of(more))
      if (max(more$marginal) <= max(fitted$marginal) + min.gain) break
      fitted <- more
    }
    fitted <- fit_other_priors(fitted)
    k <- fitted$k
    factors[factors$k == k, ] <- row_of(fitted)
    if (!supported) {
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
  tried <- !vapply(fitted$fits, is.null, TRUE)
  fits <- fitted$fits[tried]
  marginal <- fitted$marginal[tried]
  chosen <- fitted$chosen
  weights <- if (length(fits) > 1) exp(marginal - max(marginal)) / sum(exp(marginal - max(marginal))) else 1
  prior.sd <- chosen$prior.sd
  priors <- if (length(fits) > 1) {
    of.fits <- data.frame(prior.sd = unit.y * vapply(fits, `[[`, 1, "prior.sd"))
    if (latent$phylo) of.fits$signal <- vapply(fits, `[[`, 1, "signal")
    cbind(of.fits, logLik.marginal = marginal, weight = weights)
  }
  objective <- chosen$objective
  best <- chosen$best
  par <- chosen$rescaled$par
  if (best$convergence != 0) {
    phyr_warn("The optimizer did not converge: ", best$message, ". Consider increasing maxit of pglmm_latent().")
  }
  objective$precise()
  B.cov <- pglmm_latent_bcov(chosen, lower)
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
  B.cov <- unit.y^2 * scaling$A %*% B.cov %*% t(scaling$A)
  s2 <- (unit.y * c(par[part$theta] / scale, par[part$obs]))^2
  names(s2) <- c(names(base$sparse$theta), if (lap$has.obs) "1|obs")
  if (is.null(names(base$sparse$theta))) names(s2) <- names(base$ss)
  structure(list(
    loadings = matrix(unit.y * loadings %*% rotation, ncol = k, dimnames = list(levels(species), factor.names)),
    scores = matrix(scores %*% rotation, ncol = k, dimnames = list(levels(site), factor.names)),
    B = matrix(B, ncol = 1, dimnames = list(colnames(base$X), NULL)),
    B.cov = matrix(B.cov, ncol(X), dimnames = list(colnames(base$X), colnames(base$X))), s2 = s2,
    s2resid = if (gaussian) c(residual = unname(unit.y * exp(par[part$phi]))^2), phi = if (lap$has.disp && !gaussian) par[part$phi],
    logLik = now$ll - (if (gaussian) lap$n * log(unit.y) else 0), penalty = objective$penalty(loadings),
    prior.sd = prior.sd * unit.y, signal = if (latent$phylo) chosen$signal, unit.y = unit.y,
    # (the free parameters of the loadings, without the rotations)
    df = length(par) - k * (k - 1) / 2, nobs = lap$n, eta = unit.y * current$eta, u = unit.y * unname(as.vector(base.terms$expand(
      (par[part$theta] / scale)[now$lap$pre$term.of.col[now$lap$pre$term.of.col <= n.terms]] *
        current$v[now$lap$pre$term.of.col <= n.terms]))),
    u.obs = if (lap$has.obs) unit.y * rep_len(current$o, lap$n),
    convcode = best$convergence, iterations = best$iterations, objectives = chosen$values, priors = priors, factors = factors,
    latent = latent, family = base$family, base = base, without.loadings = without.loadings,
    par = par, par.mode = chosen$par, lower = lower, objective = objective
  ), class = "pglmm_latent")
}

#' @rdname pglmm_latent
#' @param object,x A model fitted with `latent`.
#' @param conf.int Whether to compute intervals of the covariances and correlations: quantiles of
#'   draws from the posterior distribution of the model with `k` factors (Markov chain Monte Carlo), with
#'   flat priors for the fixed effects, the standard deviations (also `prior.sd`, if it was not given) and the
#'   dispersion. This often takes longer than the fit.
#' @param level The level of the intervals.
#' @param nsim The number of draws from the posterior distribution. The chain is made longer (up to
#'   20 times) if they are strongly correlated, e.g. with binary data of few sites, and a warning is given if
#'   this is not enough for reliable intervals.
#' @return `pglmm_associations()`: a list with the matrices `cov` (\eqn{\Lambda \Lambda^\top}{Lambda Lambda'}) and
#'   `cor`, and, with `conf.int = TRUE`, the posterior means `cov.mean` and
#'   `cor.mean`, and `cov.lower`, `cov.upper`, `cor.lower` and `cor.upper`. With little information (e.g. binary data
#'   of few sites), the estimates `cov` are too close to zero, and `cov.mean` is better.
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
    if (!all(is.finite(object$latent$prior.sd))) {
      phyr_abort("The intervals need a prior of the loadings: prior.sd should not be Inf in pglmm_latent().")
    }
    chain <- pglmm_fixed_seed(pglmm_latent_chain(object, nsim))
    ess <- chain$ess
    if (ess < min(100, nsim / 10)) {
      phyr_warn("The draws of the intervals are strongly correlated (they are worth about ", round(ess),
                " independent draws), so the intervals are not reliable: increase nsim.")
    }
    low <- lower.tri(covariance, diag = TRUE)
    full <- function(values) {
      M <- covariance
      M[low] <- values
      M[upper.tri(M)] <- t(M)[upper.tri(M)]
      M
    }
    samples <- rbind(chain$cov, apply(chain$cov, 2, function(draw) to_cor(full(draw))[low]))
    limits <- apply(samples, 1, stats::quantile, probs = c((1 - level) / 2, (1 + level) / 2), names = FALSE)
    means <- rowMeans(samples)
    of.cov <- seq_len(sum(low))
    out <- c(out, list(cov.mean = full(means[of.cov]), cor.mean = full(means[-of.cov]), cov.lower = full(limits[1, of.cov]), cov.upper = full(limits[2, of.cov]),
                       cor.lower = full(limits[1, -of.cov]), cor.upper = full(limits[2, -of.cov])))
  }
  out
}

# The expected loadings of species that are not in the fit, given those of the fit (their
# relatives), with phylogenetic loadings
pglmm_latent_new_loadings <- function(object, new) {
  latent <- object$latent
  if (!isTRUE(latent$phylo)) {
    phyr_abort("newdata has species that are not in the fit: they have no loadings (only phylogenetic loadings, ",
               "pglmm_latent(~ ", latent$species, "__ | ", latent$site, "), can be predicted for them).")
  }
  known <- if (inherits(latent$covariance, "phylo")) latent$covariance$tip.label else rownames(latent$covariance)
  if (!all(new %in% known)) {
    phyr_abort("newdata has species that are neither in the fit nor in cov_ranef: ",
               paste(utils::head(setdiff(new, known), 5), collapse = ", "), ".")
  }
  old <- rownames(object$loadings)
  K <- object$signal * pglmm_latent_species_cor(latent$covariance, c(old, new), latent$fitted)
  diag(K) <- 1
  K[new, old, drop = FALSE] %*% solve(K[old, old], object$loadings)
}

#' @rdname pglmm_latent
#' @param newdata A data frame with the variables of the model, for species and sites of
#'   the fit (new sites have scores of zero). With phylogenetic loadings, also for new species of `cov_ranef`, with
#'   their expected loadings given those of the other species. `NULL`: the data of the fit.
#' @param type `"link"` or `"response"`.
#' @export
predict.pglmm_latent <- function(object, newdata = NULL, type = c("link", "response"), ...) {
  type <- match.arg(type)
  unused <- intersect(...names(), c("se.fit", "re.form", "interval"))
  if (length(unused)) {
    phyr_abort("predict() does not have the argument ", unused[1], " for models with latent factors.",
               if (unused[1] == "re.form") " See the column .fixed of augment() for the predictions without random effects and factors.")
  }
  if (is.null(newdata)) {
    # (with missing values for the rows left out, with na.action = na.exclude)
    eta <- pglmm_napad(object$base, object$eta)
  } else {
    # the predictions of the model without factors, with the estimates of this one
    eta <- stats::predict(pglmm_latent_model(object, factors = FALSE), newdata = newdata, type = "link", allow.new.levels = TRUE)
    eta <- as.numeric(if (is.data.frame(eta)) eta[[1]] else as.matrix(eta)[, 1])
    sp <- match(as.character(newdata[[object$latent$species]]), rownames(object$loadings))
    no.loadings <- as.character(newdata[[object$latent$species]]) %in% object$without.loadings
    loadings <- object$loadings
    if (anyNA(sp[!no.loadings])) {
      new <- unique(as.character(newdata[[object$latent$species]])[is.na(sp) & !no.loadings])
      loadings <- rbind(loadings, pglmm_latent_new_loadings(object, new))
      sp <- match(as.character(newdata[[object$latent$species]]), rownames(loadings))
    }
    site <- match(as.character(newdata[[object$latent$site]]), rownames(object$scores))
    part <- rowSums(loadings[sp, , drop = FALSE] * object$scores[site, , drop = FALSE])
    eta <- eta + ifelse(is.na(site) | no.loadings, 0, part)
  }
  if (type == "link" || !is.null(object$s2resid)) return(eta)
  spec <- pglmm_latent_spec(object$family, object$base$Y)
  mu <- spec$linkinv(eta)
  # (e.g. ordered beta models: the mean also depends on the cutpoints)
  if (is.null(spec$response)) mu else spec$response(mu, spec$disp$value(object$phi))
}

#' @rdname pglmm_latent
#' @param digits The number of significant digits.
#' @param ... Not used.
#' @export
print.pglmm_latent <- function(x, digits = max(3, getOption("digits") - 3), ...) {
  pglmm_latent_print_title(x, digits)
  cat("\nVariances of the random terms:\n")
  print(c(x$s2, x$s2resid), digits = digits)
  cat("\nFixed effects:\n")
  print(x$B[, 1], digits = digits)
  cat("\nMean variance of the species due to the factors:", format(mean(rowSums(x$loadings^2)), digits = digits), "\n")
  if (x$convcode != 0) cat("The optimizer did not converge.\n")
  invisible(x)
}

# The first lines of print() and summary()
pglmm_latent_print_title <- function(x, digits) {
  cat("pglmm with ", x$latent$k, " latent factor", if (x$latent$k > 1) "s", if (!is.null(x$factors)) " (chosen from the data)",
      " (experimental), family ", x$family, "\n",
      nrow(x$loadings) + length(x$without.loadings), " species (", x$latent$species,
      if (length(x$without.loadings)) paste0("; ", length(x$without.loadings), " without loadings, with less than ", x$latent$min.n, " records"), "), ", nrow(x$scores), " sites (", x$latent$site, "), ",
      x$nobs, " observations\n", sep = "")
  cat("logLik ", format(x$logLik, digits = digits), " (without factors: ", format(x$base$logLik, digits = digits),
      "); prior of the loadings N(0, ", format(x$prior.sd, digits = digits), "^2)",
      if (isTRUE(x$latent$phylo)) paste0(", phylogenetic signal ", format(x$signal, digits = digits)),
      if (!is.null(x$priors)) ", chosen from the data", "\n", sep = "")
}
