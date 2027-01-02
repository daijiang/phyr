# Combinations of the features of pglmm() that the other test files test one at a
# time: families, weights, offsets and zero inflation with spatial, temporal and
# correlated terms. Each fit is compared with an equivalent model: a covariance
# matrix instead of the field, duplicated rows instead of weights, an offset moved
# to the intercept or to the response.

combination_data <- function(seed = 3, n = 180) {
  s <- sim_pglmm_data(nsp = 12, nsite = 20, seed = seed, sd_sp = 0.3)
  d <- s$d
  site <- match(d$site, unique(d$site))
  d$lon <- runif(20)[site]
  d$lat <- runif(20)[site]
  d$year <- 2000 + site %% 7
  u.year <- as.vector(t(chol(0.7^abs(outer(1:7, 1:7, "-")))) %*% rnorm(7)) * 0.7
  eta <- 0.3 + 0.4 * d$x + u.year[d$year - 1999] + rnorm(12, sd = 0.5)[match(d$sp, unique(d$sp))]
  keep <- sort(sample(nrow(d), n)) # (not all the species at all the sites)
  d <- d[keep, ]
  eta <- eta[keep]
  rownames(d) <- NULL
  beta <- function(phi) pmin(pmax(rbeta(n, plogis(eta) * phi, (1 - plogis(eta)) * phi), 1e-3), 1 - 1e-3)
  present <- rbinom(n, 1, 0.75)
  d$gaussian <- eta + rnorm(n)
  d$poisson <- rpois(n, exp(eta))
  d$nbinomial <- rnbinom(n, mu = exp(eta), size = 2)
  d$Gamma <- rgamma(n, 3, 3 / exp(eta))
  d$beta <- beta(8)
  d$ordbeta <- replace(replace(d$beta, d$beta < 0.25, 0), d$beta > 0.9, 1)
  d$zeroinflated.poisson <- present * d$poisson
  d$zeroinflated.nbinomial <- present * d$nbinomial
  d$hurdle.Gamma <- present * d$Gamma
  d$tweedie <- pglmm_family_tweedie()$simulate(exp(eta), c(1.2, 1.5), 1)
  d$ordinal <- 1 + findInterval(eta + rlogis(n), c(0, 1, 2))
  d$n <- sample(2:6, n, replace = TRUE)
  d$binomial <- rbinom(n, d$n, plogis(eta))
  d$betabinomial <- rbinom(n, d$n, beta(5))
  d$o <- rnorm(n)
  d$w <- sample(1:3, n, replace = TRUE)
  list(d = d, phy = s$phy)
}
s.comb <- combination_data()

# the model of a family (whose response has its name), fitted by ML
fit_combination <- function(family, terms, data = s.comb$d, offset = "", ...) {
  y <- if (family %in% c("binomial", "betabinomial")) paste0("cbind(", family, ", n - ", family, ")") else family
  qpglmm(as.formula(paste(y, "~ x", offset, "+", terms)), data, family = family, REML = FALSE, add.obs.re = FALSE, ...)
}

# the same fit, except for the intercept (by `shift`)
expect_same_model <- function(a, b, info, shift = 0) {
  expect_equal(a$logLik, b$logLik, tolerance = 1e-6, info = info)
  expect_equal(as.vector(a$B), as.vector(b$B) + c(shift, 0), tolerance = 1e-3, info = info)
  expect_equal(as.vector(a$B.se), as.vector(b$B.se), tolerance = 1e-3, info = info)
  expect_lt(max(abs(c(a$s2r, a$s2n) - c(b$s2r, b$s2n))), 1e-2, label = info)
}

all.families <- c("poisson", "binomial", "nbinomial", "Gamma", "beta", "ordbeta", "betabinomial", "zeroinflated.poisson",
                  "zeroinflated.nbinomial", "ordinal", "tweedie", "hurdle.Gamma")

test_that("temporal terms of all the families are the models with their covariance matrix", {
  V <- 0.6^abs(outer(2000:2006, 2000:2006, "-"))
  dimnames(V) <- list(2000:2006, 2000:2006)
  C <- ape::vcv(s.comb$phy, corr = TRUE)
  for (family in all.families) {
    a <- fit_combination(family, "(1 | year__) + (1 | sp)", cov_ranef = list(year = pglmm_ar1(rho = 0.6)))
    b <- fit_combination(family, "(1 | year__) + (1 | sp)", cov_ranef = list(year = V), standardize_cov = "none")
    expect_same_model(a, b, paste(family, "year__"))
    a <- fit_combination(family, "(1 | sp) + (1 | sp__@year__)",
                         cov_ranef = list(year = pglmm_ar1(rho = 0.6), sp = s.comb$phy))
    b <- fit_combination(family, "(1 | sp) + (1 | sp__@year__)", cov_ranef = list(year = V, sp = C),
                         standardize_cov = "none")
    expect_same_model(a, b, paste(family, "sp__@year__"))
  }
})

test_that("spatial terms of all the families are the models with their covariance matrix", {
  skip_if_not_installed("fmesher")
  mesh <- pglmm_mesh(~ lon + lat, data = s.comb$d, group = "site", range = 0.4)
  sites <- unique(s.comb$d[c("site", "lon", "lat")])
  A <- fmesher::fm_basis(mesh$mesh, loc = as.matrix(sites[c("lon", "lat")]))
  V <- as.matrix(A %*% Matrix::solve(pglmm_field_Q(pglmm_field_spde(mesh)), Matrix::t(A)))
  dimnames(V) <- list(sites$site, sites$site)
  for (family in all.families) {
    a <- fit_combination(family, "(1 | site__) + (1 | sp)", cov_ranef = list(site = mesh))
    b <- fit_combination(family, "(1 | site__) + (1 | sp)", cov_ranef = list(site = V), standardize_cov = "none")
    expect_same_model(a, b, paste(family, "site__"))
  }
})

# random terms to combine with weights and offsets, and their cov_ranef
combined_terms <- function() {
  terms <- list(
    temporal = list("(1 | year__) + (1 | sp)", list(year = pglmm_ar1())),
    correlated = list("(1 + x | sp) + (1 | site)", NULL),
    phylo.correlated = list("(1 + x | sp__)", list(sp = s.comb$phy)),
    nested.temporal = list("(1 | sp) + (1 | sp__@year__)", list(sp = s.comb$phy, year = pglmm_ar1()))
  )
  if (requireNamespace("fmesher", quietly = TRUE)) {
    terms$spatial <- list("(1 | site__) + (1 | sp)",
                          list(site = pglmm_mesh(~ lon + lat, data = s.comb$d, group = "site")))
  }
  terms
}

test_that("weights with spatial, temporal and correlated terms are duplicated rows", {
  skip_long_on_cran()
  d <- s.comb$d
  repeated <- d[rep(seq_len(nrow(d)), d$w), ]
  rownames(repeated) <- NULL
  d$two <- 2
  terms <- combined_terms()
  for (k in names(terms)) {
    cr <- terms[[k]][[2]]
    for (family in c("poisson", "nbinomial", "Gamma", "zeroinflated.poisson", "ordinal", "tweedie", "hurdle.Gamma")) {
      if (family == "zeroinflated.poisson" && k == "nested.temporal") next
      # (two optima, 0.45 apart in log-likelihood, and the two fits end at different ones)
      if (family == "tweedie" && k == "phylo.correlated") next
      expect_same_model(fit_combination(family, terms[[k]][[1]], cov_ranef = cr, weights = "w"),
                        fit_combination(family, terms[[k]][[1]], repeated, cov_ranef = cr), paste(family, k))
    }
    # gaussian: the weights divide the residual variance
    a <- fit_combination("gaussian", terms[[k]][[1]], d, cov_ranef = cr, weights = "two")
    b <- fit_combination("gaussian", terms[[k]][[1]], d, cov_ranef = cr)
    expect_same_model(a, b, paste("gaussian", k))
    expect_equal(unname(a$s2resid), 2 * unname(b$s2resid), tolerance = 1e-4, info = k)
  }
})

test_that("fits with correlated variances at zero do not depend on the path of the optimizer", {
  skip_long_on_cran()
  # (the phylogenetic variances go to zero, where the derivatives of their
  # covariance are infinite: a quarter of these fits ended there 0.0014
  # log-likelihood units too low)
  set.seed(1)
  fits <- lapply(1:8, function(i) {
    d <- s.comb$d[sample(nrow(s.comb$d)), ]
    d$Gamma <- d$Gamma * (1 + 1e-9 * rnorm(nrow(d)))
    fit_combination("Gamma", "(1 + x | sp__)", d, cov_ranef = list(sp = s.comb$phy), weights = "w")
  })
  expect_lt(diff(range(vapply(fits, `[[`, 1, "logLik"))), 1e-4)
  expect_lt(diff(range(vapply(fits, function(m) m$B[1], 1))), 1e-3)
  expect_true(all(vapply(fits, `[[`, 1, "convcode") == 0))
})

test_that("pglmm_finish_zeros() finishes optimizations that stopped near variances of zero", {
  # f has the shape of the likelihood: the square root of the product of x[2] and x[3]
  f <- function(x) (x[1] - 1)^2 + 2 * x[2] + 3 * x[3] - sqrt(x[2] * x[3]) + 10
  grad <- function(x) c(2 * (x[1] - 1), 2 - sqrt(x[3] / x[2]) / 2, 3 - sqrt(x[2] / x[3]) / 2)
  lower <- c(-Inf, 1e-12, 1e-12)
  finish <- function(x, f, message = "false convergence (8)") {
    best <- list(par = x, objective = f(x), convergence = 1L, message = message, evaluations = c("function" = 1, gradient = 1))
    pglmm_finish_zeros(best, f, grad, lower, rep(Inf, 3), list(rel.tol = 1e-10), 2:3)
  }
  for (v in c(1e-10, 1e-6, 1e-4)) {
    z <- finish(c(0.9, v, v / 10), f)
    expect_equal(z$par, c(1, 1e-12, 1e-12), tolerance = 1e-5)
    expect_equal(z$convergence, 0)
  }
  # a small variance that is not zero is kept, with the other one at zero
  g <- function(x) (x[1] - 1)^2 + 1e4 * (x[2] - 0.005)^2 + 3 * x[3] + 10
  grad <- function(x) c(2 * (x[1] - 1), 2e4 * (x[2] - 0.005), 3)
  expect_equal(finish(c(0.9, 0.005, 1e-9), g)$par, c(1, 0.005, 1e-12), tolerance = 1e-5)
  # not the screening runs, which end at the limit of iterations
  expect_equal(finish(c(0.9, 1e-10, 1e-11), f, "iteration limit reached without convergence (10)")$par[1], 0.9)
})

test_that("offsets with spatial, temporal and correlated terms", {
  skip_long_on_cran()
  d <- s.comb$d
  d$k <- 0.7
  shifted <- d
  shifted$gaussian <- d$gaussian - d$o
  terms <- combined_terms()
  for (k in names(terms)) {
    cr <- terms[[k]][[2]]
    expect_same_model(fit_combination("gaussian", terms[[k]][[1]], d, "+ offset(o)", cov_ranef = cr),
                      fit_combination("gaussian", terms[[k]][[1]], shifted, cov_ranef = cr), paste("gaussian", k))
    # a constant offset is subtracted from the intercept
    for (family in c("poisson", "binomial", "beta", "zeroinflated.nbinomial")) {
      expect_same_model(fit_combination(family, terms[[k]][[1]], d, "+ offset(k)", cov_ranef = cr),
                        fit_combination(family, terms[[k]][[1]], d, cov_ranef = cr), paste(family, k), shift = -0.7)
    }
  }
})

test_that("predict(newdata = data) is predict(), with weights, offsets and all the kinds of terms", {
  skip_long_on_cran()
  d <- s.comb$d
  terms <- combined_terms()
  for (k in names(terms)) {
    for (family in c("gaussian", "Gamma", "zeroinflated.poisson")) {
      m <- fit_combination(family, terms[[k]][[1]], d, "+ offset(o)", cov_ranef = terms[[k]][[2]], weights = "w")
      info <- paste(family, k)
      p <- predict(m, type = "link", se.fit = TRUE)
      new <- predict(m, newdata = d, type = "link", se.fit = TRUE)
      expect_equal(as.vector(new$fit), as.vector(p$fit), tolerance = 1e-6, info = info)
      expect_equal(unname(new$se.fit), unname(p$se.fit), tolerance = 1e-4, info = info)
      expect_equal(as.vector(predict(m, re.form = NA, type = "link")), as.vector(m$X %*% m$B) + d$o, info = info)
      sim <- simulate(m, nsim = 2, seed = 1)
      expect_equal(dim(sim), c(nrow(d), 2), info = info)
      expect_false(anyNA(sim), info = info)
    }
  }
})
