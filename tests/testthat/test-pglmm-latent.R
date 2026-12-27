# Latent factors (pglmm_latent(), prototype)

latent_data <- function(seed = 1, m = 8, n = 30, family = "poisson", sd = 0.8, k = 1) {
  set.seed(seed)
  phy <- ape::rcoal(m, tip.label = paste0("sp", seq_len(m)))
  d <- expand.grid(sp = phy$tip.label, site = paste0("s", seq_len(n)))
  d$x <- rnorm(n)[d$site]
  loadings <- matrix(rnorm(m * k, 0, sd), m)
  eta <- 0.4 + 0.3 * d$x + rowSums(loadings[d$sp, , drop = FALSE] * matrix(rnorm(n * k), n)[d$site, , drop = FALSE])
  d$y <- if (family == "poisson") rpois(nrow(d), exp(eta)) else rbinom(nrow(d), 1, pnorm(eta))
  list(d = d, phy = phy, loadings = loadings)
}

test_that("equal loadings of one factor: the likelihood of a random intercept of the sites", {
  b <- latent_data()
  d <- b$d[-(1:25), ]
  with.site <- qpglmm(y ~ x + (1 | sp) + (1 | site), data = d, family = "poisson", add.obs.re = FALSE)
  m <- qpglmm(y ~ x + (1 | sp), data = d, family = "poisson", add.obs.re = FALSE,
              latent = pglmm_latent(~ sp | site, k = 1, prior.sd = 1, n.start = 1))
  part <- m$objective$part
  scaling <- pglmm_x_cond(with.site$X)
  par <- m$par
  par[part$beta] <- solve(scaling$A, with.site$B[, 1])
  par[part$theta] <- sqrt(with.site$s2r["1|sp"])
  par[part$loadings] <- sqrt(with.site$s2r["1|site"])
  expect_equal(m$objective$at(par)$ll, with.site$logLik, tolerance = 1e-8)
  # and the estimate of the general model has a higher penalized likelihood
  expect_lt(m$objective$fn(m$par), m$objective$fn(par))
})

test_that("gradient of the penalized likelihood: as finite differences", {
  for (family in c("poisson", "binomial")) {
    b <- latent_data(2, family = family)
    m <- qpglmm(y ~ x + (1 | sp__) + (x | sp), data = b$d[-(1:20), ], cov_ranef = list(sp = b$phy),
                family = if (family == "poisson") family else binomial("probit"), add.obs.re = family == "poisson",
                latent = pglmm_latent(~ sp | site, k = 2, prior.sd = 0.5, n.start = 1))
    set.seed(3)
    par <- m$par + rnorm(length(m$par), 0, 0.05)
    par[m$lower == 0] <- pmax(par[m$lower == 0], 0.2)
    numeric.gradient <- vapply(seq_along(par), function(i) {
      e <- replace(numeric(length(par)), i, 1e-4)
      (m$objective$fn(par + e) - m$objective$fn(par - e)) / 2e-4
    }, 1)
    expect_equal(m$objective$gr(par), numeric.gradient, tolerance = 1e-5)
  }
})

test_that("estimates: associations, predictions, and no effect of the order of the species", {
  b <- latent_data(4, m = 10, n = 60, k = 2)
  fit <- function(d) {
    qpglmm(y ~ x + (1 | sp), data = d, family = "poisson", add.obs.re = FALSE,
           latent = pglmm_latent(~ sp | site, k = 2, prior.sd = 1))
  }
  m <- fit(b$d)
  a <- pglmm_associations(m, se = TRUE)
  truth <- tcrossprod(b$loadings)
  low <- lower.tri(truth)
  expect_gt(cor(a$cov[low], truth[low]), 0.85)
  expect_equal(diag(a$cor), rep(1, 10), ignore_attr = TRUE)
  expect_true(all(is.finite(a$se)) && all(a$se[low] > 0))
  # principal axes: uncorrelated loadings, in decreasing order
  expect_equal(crossprod(m$loadings)[1, 2], 0, tolerance = 1e-8)
  expect_gt(sum(m$loadings[, 1]^2), sum(m$loadings[, 2]^2))
  expect_equal(predict(m, newdata = b$d), m$eta, tolerance = 1e-8)
  expect_equal(predict(m, type = "response"), exp(m$eta))
  expect_gt(as.numeric(logLik(m)), m$base$logLik + 20)
  d2 <- b$d
  d2$sp <- factor(d2$sp, levels = rev(levels(d2$sp)))
  a2 <- pglmm_associations(fit(d2))
  expect_equal(a2$cov[rownames(a$cov), colnames(a$cov)], a$cov, tolerance = 1e-3)
  expect_output(print(m), "2 latent factors")
})

test_that("the prior chosen from the data: loadings close to zero without factors", {
  none <- latent_data(5, sd = 0)
  strong <- latent_data(5, sd = 1)
  set.seed(9)
  before <- .Random.seed
  fits <- lapply(list(none, strong), function(b) {
    qpglmm(y ~ x + (1 | sp), data = b$d, family = "poisson", add.obs.re = FALSE, latent = pglmm_latent(~ sp | site, k = 1))
  })
  expect_identical(.Random.seed, before)
  expect_lt(mean(fits[[1]]$loadings^2), 0.02)
  expect_gt(mean(fits[[2]]$loadings^2), 0.2)
  expect_gt(fits[[2]]$prior.sd, fits[[1]]$prior.sd)
  expect_equal(nrow(fits[[2]]$priors), 4)
})

test_that("errors for what latent factors do not support", {
  b <- latent_data()
  fit <- function(..., formula = y ~ x + (1 | sp), latent = pglmm_latent(~ sp | site), family = "poisson") {
    qpglmm(formula, data = b$d, family = family, latent = latent, ...)
  }
  expect_error(pglmm_latent(~ sp), "species \\| site")
  expect_error(pglmm_latent(~ sp | site, k = 0), "whole number")
  expect_error(pglmm_latent(~ sp | site, prior.sd = -1), "positive")
  expect_error(fit(latent = 2), "pglmm_latent")
  expect_error(fit(bayes = TRUE), "bayes")
  expect_error(fit(REML = TRUE), "REML")
  expect_error(fit(family = "gaussian"), "Laplace")
  expect_error(fit(latent = pglmm_latent(~ sp | plot)), "not in data")
  expect_error(fit(latent = pglmm_latent(~ sp | site, k = 8)), "less than")
  expect_error(fit(formula = y ~ x + (1 | sp@site), family = "nbinomial"), "nested")
  expect_error(pglmm_associations(1), "latent")
})
