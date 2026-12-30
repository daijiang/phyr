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
  expect_lt(m$objective$fn(m$par.mode), m$objective$fn(par))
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
  a <- pglmm_associations(m, conf.int = TRUE, level = 0.9)
  truth <- tcrossprod(b$loadings)
  low <- lower.tri(truth)
  expect_gt(cor(a$cov[low], truth[low]), 0.85)
  expect_equal(diag(a$cor), rep(1, 10), ignore_attr = TRUE)
  expect_true(all(a$cov.lower <= a$cov & a$cov <= a$cov.upper))
  expect_gt(mean(a$cov.lower[low] <= truth[low] & truth[low] <= a$cov.upper[low]), 0.7)
  expect_true(all(a$cor.lower >= -1 & a$cor.upper <= 1))
  expect_equal(pglmm_associations(m, conf.int = TRUE, level = 0.9), a, tolerance = 1e-5)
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
  # (priors without support from the data are not tried)
  expect_gt(nrow(fits[[2]]$priors), 1)
  expect_true(fits[[2]]$prior.sd %in% fits[[2]]$priors$prior.sd)
  expect_equal(sum(fits[[2]]$priors$weight), 1)
})

test_that("the number of factors chosen from the data", {
  fit <- function(b, ...) {
    pglmm(y ~ x + (1 | sp), data = b$d, family = "poisson", add.obs.re = FALSE, latent = pglmm_latent(~ sp | site, ...))
  }
  b <- latent_data(4, m = 10, n = 60, k = 2)
  m <- quiet(fit(b))
  expect_equal(m$latent$k, 2)
  expect_equal(m$factors$k, 0:3)
  expect_equal(which.max(m$factors$logLik.marginal), 3)
  # without factors: the likelihood of the ordinary model
  expect_equal(m$factors$logLik.marginal[1], m$base$logLik, tolerance = 1e-6)
  expect_output(print(m), "2 latent factors \\(chosen from the data")
  # the same model as with this number of factors given
  given <- quiet(fit(b, k = 2))
  expect_null(given$factors)
  expect_equal(max(given$priors$logLik.marginal), m$factors$logLik.marginal[3], tolerance = 1e-5)
  expect_equal(pglmm_associations(given)$cov, pglmm_associations(m)$cov, tolerance = 1e-2)
  expect_warning(suppressMessages(fit(b, k.max = 1)), "k.max")

  none <- latent_data(5, sd = 0)
  expect_message(m <- fit(none), "no latent factors")
  expect_equal(m$factors$k, 0:1)
  few <- none
  few$d$y[few$d$sp == "sp2"] <- rep(1:0, c(2, 28))
  expect_message(fit(few), "min.n")
  base.eta <- as.matrix(predict(m$base, newdata = none$d, type = "link"))[, 1]
  expect_lt(max(abs(m$eta - as.numeric(base.eta))), 0.1)
})

test_that("min.n: species with few records have no loadings", {
  b <- latent_data(7, m = 10, n = 40, k = 1)
  d <- b$d
  set.seed(1)
  rare <- c("sp3", "sp8")
  d$y[d$sp %in% rare] <- 0
  d$y[d$sp == "sp3"][1:2] <- 1
  d$y[d$sp == "sp8"][5] <- 2
  fit <- function(...) {
    qpglmm(y ~ x + (1 | sp), data = d, family = "poisson", add.obs.re = FALSE,
           latent = pglmm_latent(~ sp | site, k = 1, prior.sd = 0.6, ...))
  }
  m <- fit(min.n = 3)
  expect_setequal(m$without.loadings, rare)
  expect_equal(sort(c(rownames(m$loadings), rare)), sort(levels(d$sp)))
  expect_equal(dim(suppressMessages(pglmm_associations(m))$cov), c(8, 8))
  expect_equal(predict(m, newdata = d), m$eta, tolerance = 1e-8)
  # the same likelihood as with loadings of zero for these species
  all <- fit()
  expect_length(all$without.loadings, 0)
  part <- m$objective$part
  par <- all$par
  loadings <- setNames(numeric(10), levels(d$sp))
  loadings[rownames(m$loadings)] <- m$par[part$loadings]
  par[-all$objective$part$loadings] <- m$par[-part$loadings]
  par[all$objective$part$loadings] <- loadings
  expect_equal(all$objective$at(par)$ll, m$objective$at(m$par)$ll, tolerance = 1e-8)
  set.seed(2)
  par <- m$par + rnorm(length(m$par), 0, 0.05)
  par[part$theta] <- 0.4
  numeric.gradient <- vapply(seq_along(par), function(i) {
    e <- replace(numeric(length(par)), i, 1e-4)
    (m$objective$fn(par + e) - m$objective$fn(par - e)) / 2e-4
  }, 1)
  expect_equal(m$objective$gr(par), numeric.gradient, tolerance = 1e-5)
  expect_output(print(m), "2 without loadings")
  expect_error(fit(min.n = 40), "with loadings")
  expect_error(pglmm_latent(~ sp | site, min.n = 0), "min.n")

  # binary data: the presences or the absences, the fewer; numbers of trials
  species <- factor(rep(c("a", "b"), each = 5))
  y <- c(1, 0, 0, 0, 0, 1, 1, 1, 0, 0)
  expect_equal(pglmm_latent_records(list(family = "binomial", Y = y, size = rep(1, 10)), species), c(1, 2))
  expect_equal(pglmm_latent_records(list(family = "binomial", Y = 2 * y, size = rep(3, 10)), species), c(2, 6))
  expect_equal(pglmm_latent_records(list(family = "gaussian", Y = y), species), c(5, 5))
})

test_that("one factor: the correlations are not informative", {
  m <- qpglmm(y ~ x + (1 | sp), data = latent_data()$d, family = "poisson", add.obs.re = FALSE,
              latent = pglmm_latent(~ sp | site, k = 1, prior.sd = 0.6))
  expect_message(a <- pglmm_associations(m), "use the covariances")
  expect_equal(abs(range(a$cor)), c(1, 1))
})

test_that("nested terms with latent factors", {
  b <- latent_data(8, m = 8, n = 25)
  phy.site <- ape::rcoal(25, tip.label = levels(b$d$site))
  chol.phy <- t(chol(ape::vcv(b$phy, corr = TRUE)))
  set.seed(8)
  nested <- as.vector(chol.phy %*% matrix(rnorm(200, 0, 0.6), 8))
  signal <- 0.3 + nested + b$loadings[b$d$sp, 1] * rnorm(25)[b$d$site]
  b$d$count <- rpois(200, exp(signal))
  b$d$value <- 3 * (signal + rnorm(200, 0, 0.4))
  d <- b$d[-c(3, 50:60, 190), ]
  fit <- function(formula, family, ...) {
    qpglmm(formula, data = d, family = family, cov_ranef = list(sp = b$phy, site = phy.site), add.obs.re = FALSE, ...)
  }
  for (family in c("gaussian", "poisson")) {
    for (term in c("(1 | sp__@site)", "(1 | sp__@site) + (1 | sp@site__)")) {
      formula <- as.formula(paste(if (family == "gaussian") "value" else "count", "~ x + (1 | sp) +", term))
      # equal loadings: a random intercept of the sites
      with.site <- fit(update(formula, . ~ . + (1 | site)), family)
      m <- fit(formula, family, latent = pglmm_latent(~ sp | site, k = 1, prior.sd = 0.6 * if (family == "gaussian") 3 else 1, n.start = 1))
      part <- m$objective$part
      s2 <- c(with.site$s2r, with.site$s2n)
      par <- m$par
      par[part$beta] <- solve(pglmm_x_cond(with.site$X)$A, with.site$B[, 1]) / m$unit.y
      par[part$theta] <- sqrt(s2[names(m$s2)] * m$base$sparse$sf) / m$unit.y
      if (family == "gaussian") par[part$phi] <- log(sqrt(with.site$s2resid) / m$unit.y)
      par[part$loadings] <- sqrt(s2["1|site"]) / m$unit.y
      expect_equal(m$objective$at(par)$ll - nrow(d) * log(m$unit.y), with.site$logLik, tolerance = 1e-8)
      set.seed(1)
      par <- m$par + rnorm(length(m$par), 0, 0.03)
      par[part$theta] <- 0.4
      numeric.gradient <- vapply(seq_along(par), function(i) {
        e <- replace(numeric(length(par)), i, 1e-4)
        (m$objective$fn(par + e) - m$objective$fn(par - e)) / 2e-4
      }, 1)
      expect_equal(m$objective$gr(par), numeric.gradient, tolerance = 1e-5)
      expect_equal(predict(m, newdata = d), m$eta, tolerance = 1e-7)
    }
  }

  # gaussian: the predictions of cells that are not in the data are their conditional means
  # (the second time with many missing cells and more species: the nested term is estimated with
  # the trees of the species of each site)
  big <- latent_data(9, m = 20, n = 40)
  big$d$value <- big$d$x + as.vector(t(chol(ape::vcv(big$phy, corr = TRUE))) %*% matrix(rnorm(800), 20)) +
    big$loadings[big$d$sp, 1] * rnorm(40)[big$d$site] + rnorm(800, 0, 0.4)
  cases <- list(list(data = b$d, phy = b$phy, rows = setdiff(1:200, c(3, 50:60, 190))),
                list(data = big$d, phy = big$phy, rows = sort(sample(800, 250))))
  for (case in cases) {
    d <- case$data[case$rows, ]
    held.out <- case$data[-case$rows, ]
    m <- qpglmm(value ~ x + (1 | sp) + (1 | sp__@site), data = d, cov_ranef = list(sp = case$phy),
                latent = pglmm_latent(~ sp | site, k = 1, prior.sd = 1))
    expect_identical(isTRUE(m$base$sparse$reduced), nrow(case$data) == 800)
    expect_equal(predict(m, newdata = d), m$eta, tolerance = 1e-7)
    both <- rbind(d, held.out)
    sp <- as.character(both$sp)
    same.site <- outer(as.character(both$site), as.character(both$site), "==")
    covariance <- m$s2["1|sp"] * outer(sp, sp, "==") +
      same.site * (m$s2["1|sp__@site"] * ape::vcv(case$phy, corr = TRUE)[sp, sp] + tcrossprod(m$loadings)[sp, sp])
    old <- seq_len(nrow(d))
    fixed <- m$B[1] + m$B[2] * both$x
    V <- covariance[old, old] + diag(m$s2resid, length(old))
    expected <- fixed[-old] + covariance[-old, old] %*% solve(V, d$value - fixed[old])
    expect_gt(m$s2["1|sp__@site"], 0.1)
    expect_equal(predict(m, newdata = held.out), as.vector(expected), tolerance = 1e-5)
  }
})

test_that("errors for what latent factors do not support", {
  b <- latent_data()
  fit <- function(..., formula = y ~ x + (1 | sp), latent = pglmm_latent(~ sp | site), family = "poisson") {
    qpglmm(formula, data = b$d, family = family, latent = latent, ...)
  }
  expect_error(pglmm_latent(~ sp), "species \\| site")
  expect_error(pglmm_latent(~ sp | site, k = 0), "whole number")
  expect_error(pglmm_latent(~ sp | site, prior.sd = -1), "positive")
  expect_error(pglmm_latent(~ sp | site, prior.sd = Inf), "give k")
  expect_error(pglmm_latent(~ sp | site, k.max = 0), "k.max")
  expect_error(fit(latent = 2), "pglmm_latent")
  expect_error(fit(bayes = TRUE), "bayes")
  expect_error(fit(REML = TRUE), "use REML = FALSE")
  b$d$v <- 0.1
  expect_error(quiet(pglmm(y ~ x + (1 | sp), data = b$d, samp_var = v, latent = pglmm_latent(~ sp | site))), "samp_var")
  expect_error(fit(latent = pglmm_latent(~ sp | plot)), "not in data")
  expect_error(fit(latent = pglmm_latent(~ sp | site, k = 8)), "less than")
  expect_error(quiet(pglmm(y ~ x + (1 | sp__) + (1 | sp__@site), data = b$d, family = "poisson", cov_ranef = list(sp = b$phy),
                           repulsion = TRUE, latent = pglmm_latent(~ sp | site))), "repulsion")
  expect_error(fit(formula = y ~ x + (1 + x | sp)), "correlated random intercepts")
  expect_error(pglmm_associations(1), "latent")
})

test_that("gaussian models: the exact likelihood, in the units of the response", {
  b <- latent_data(6, m = 8, n = 40)
  set.seed(6)
  d <- b$d
  d$y <- 100 + 20 * (0.3 * d$x + b$loadings[d$sp, 1] * rnorm(40)[d$site] + rnorm(nrow(d), 0, 0.6))
  d$w <- runif(nrow(d), 0.5, 2)
  # (with prior weights and rows left out) equal loadings: a random intercept of the sites
  some <- d[-(1:30), ]
  with.site <- qpglmm(y ~ x + (1 | sp) + (1 | site), data = some, weights = w)
  m <- qpglmm(y ~ x + (1 | sp), data = some, weights = w, latent = pglmm_latent(~ sp | site, k = 1, n.start = 1))
  part <- m$objective$part
  par <- m$par
  par[part$beta] <- solve(pglmm_x_cond(with.site$X)$A, with.site$B[, 1]) / m$unit.y
  par[part$theta] <- sqrt(with.site$s2r["1|sp"]) / m$unit.y
  par[part$phi] <- log(sqrt(with.site$s2resid) / m$unit.y)
  par[part$loadings] <- sqrt(with.site$s2r["1|site"]) / m$unit.y
  expect_equal(m$objective$at(par)$ll - nrow(some) * log(m$unit.y), with.site$logLik, tolerance = 1e-8)
  set.seed(1)
  par <- m$par + rnorm(length(m$par), 0, 0.05)
  par[part$theta] <- 0.3
  numeric.gradient <- vapply(seq_along(par), function(i) {
    e <- replace(numeric(length(par)), i, 1e-4)
    (m$objective$fn(par + e) - m$objective$fn(par - e)) / 2e-4
  }, 1)
  expect_equal(m$objective$gr(par), numeric.gradient, tolerance = 1e-5)
  expect_equal(predict(m, newdata = some), m$eta, tolerance = 1e-7)
  expect_equal(predict(m, type = "response"), m$eta)

  # without prior, and with a mean per species: probabilistic principal components, whose
  # maximum likelihood is known (Tipping and Bishop 1999)
  ppca <- qpglmm(y ~ 0 + sp + (1 | sp), data = d, latent = pglmm_latent(~ sp | site, k = 2, prior.sd = Inf))
  Y <- matrix(d$y[order(d$sp, d$site)], 40)
  S <- crossprod(scale(Y, scale = FALSE)) / 40
  e <- eigen(S)
  s2 <- mean(e$values[-(1:2)])
  expect_equal(unname(ppca$s2resid), s2, tolerance = 1e-4)
  expect_equal(ppca$logLik, -20 * (8 * log(2 * pi) + sum(log(e$values[1:2])) + 6 * log(s2) + 8), tolerance = 1e-7)
  omega <- e$vectors[, 1:2] %*% diag(e$values[1:2] - s2) %*% t(e$vectors[, 1:2])
  expect_equal(unname(pglmm_associations(ppca)$cov), omega, tolerance = 1e-3)

  # other units of the response
  d$y1000 <- 1000 * d$y
  fits <- lapply(list(y ~ x + (1 | sp), y1000 ~ x + (1 | sp)), function(f) qpglmm(f, data = d, latent = pglmm_latent(~ sp | site, k = 1)))
  expect_equal(fits[[2]]$loadings, 1000 * fits[[1]]$loadings, tolerance = 1e-3)
  a <- quiet(lapply(fits, pglmm_associations, conf.int = TRUE, nsim = 200))
  expect_equal(a[[2]]$cov.upper, 1e6 * a[[1]]$cov.upper, tolerance = 1e-2)
  expect_output(print(fits[[1]]), "residual")
})

test_that("data without factors: k does not depend on rounding errors", {
  b <- latent_data(3, m = 10, n = 40, family = "binomial", sd = 0)
  expect_message(m <- pglmm(y ~ x + (1 | sp), data = b$d, family = binomial("probit"), add.obs.re = FALSE,
                            latent = pglmm_latent(~ sp | site)), "support no latent factors")
  expect_equal(m$factors$k, 0:1)
})

test_that("the gradient for the scales of the factors", {
  for (obs in c(FALSE, TRUE)) {
    b <- latent_data(4, m = 8, n = 30, k = 2)
    m <- quiet(pglmm(y ~ x + (1 | sp), data = b$d, family = "poisson", add.obs.re = obs,
                     latent = pglmm_latent(~ sp | site, k = 2, prior.sd = 0.6, n.start = 1)))
    # (at the maximum over the scales, estimating them again does not change them)
    fit <- list(par = m$par, prior.sd = 0.6, objective = m$objective)
    map <- list(k = 2, n.base = length(m$base$sparse$theta))
    again <- pglmm_latent_rescale(fit, map, factor(m$base$data$sp), factor(m$base$data$site))
    expect_equal(again$scale, c(1, 1), tolerance = 1e-3)
    # and other scales have a lower marginal likelihood
    for (scale in list(c(1.05, 1), c(1, 0.95))) {
      idx <- m$objective$part$loadings
      moved <- fit
      raw <- matrix(m$par[idx], ncol = 2)
      moved$par[idx] <- raw %*% again$rotation %*% diag(scale)
      back <- pglmm_latent_rescale(moved, map, factor(m$base$data$sp), factor(m$base$data$site))
      expect_equal(back$logLik, again$logLik, tolerance = 1e-6)
      expect_equal(back$scale * scale, again$scale, tolerance = 1e-2)
    }
  }
})

test_that("reusing factorizations gives the same likelihood and gradient", {
  b <- latent_data(5, k = 2, family = "binomial")
  m <- quiet(pglmm(y ~ x + (1 | sp), data = b$d, family = binomial("probit"), add.obs.re = FALSE,
                   latent = pglmm_latent(~ sp | site, k = 2, prior.sd = 0.6, n.start = 1)))
  objective <- m$objective
  moved <- m$par * 1.1
  objective$precise()
  cold <- list(objective$fn(moved), objective$gr(moved))
  objective$fn(m$par)
  expect_equal(objective$fn(moved), cold[[1]], tolerance = 1e-10)
  expect_equal(objective$gr(moved), cold[[2]], tolerance = 1e-7)
})

test_that("the intervals do not depend on the rotation of the loadings found by the optimizer", {
  b <- latent_data(6, k = 2)
  m <- quiet(pglmm(y ~ x + (1 | sp), data = b$d, family = "poisson", add.obs.re = FALSE,
                   latent = pglmm_latent(~ sp | site, k = 2, prior.sd = 0.6, n.start = 1)))
  other <- quiet(pglmm(y ~ x + (1 | sp), data = b$d, family = "poisson", add.obs.re = FALSE,
                       latent = pglmm_latent(~ sp | site, k = 2, prior.sd = 0.6, n.start = 3)))
  expect_equal(quiet(pglmm_associations(m, TRUE, nsim = 300)), quiet(pglmm_associations(other, TRUE, nsim = 300)), tolerance = 1e-2)
})

test_that("ordered beta models: only the cutpoints that the data determine, and the mean of the response", {
  d <- latent_data(3, m = 8, n = 40)$d
  set.seed(3)
  eta <- 0.3 * d$x + rnorm(8, 0, 0.8)[as.integer(factor(d$sp))] * rnorm(40)[as.integer(factor(d$site))]
  d$y <- pmin(pmax(rbeta(nrow(d), plogis(eta) * 6, (1 - plogis(eta)) * 6), 0.01), 0.99)
  d$y[runif(nrow(d)) > plogis(eta + 2)] <- 0
  for (one in c(FALSE, TRUE)) {
    if (one) d$y[runif(nrow(d)) < plogis(eta - 2.5)] <- 1
    # (without any 1, the upper cutpoint is not a parameter)
    m <- qpglmm(y ~ x + (1 | sp), data = d, family = "ordbeta", latent = pglmm_latent(~ sp | site, k = 1))
    expect_length(m$phi, 2 + one)
    expect_gt(m$logLik, as.numeric(logLik(m$base)))
    # the gradient, for the cutpoints too
    par <- m$par.mode + 0.05
    numeric.grad <- vapply(seq_along(par), function(i) {
      h <- replace(numeric(length(par)), i, 1e-4)
      (m$objective$fn(par + h) - m$objective$fn(par - h)) / 2e-4
    }, 0)
    expect_equal(as.vector(m$objective$gr(par)), numeric.grad, tolerance = 1e-5)
    # the mean of y: P(y = 1) + P(0 < y < 1) mu
    value <- pglmm_latent_spec("ordbeta", d$y)$disp$value(m$phi)
    link <- predict(m)
    above <- plogis(link - value[2])
    at.one <- if (one) plogis(link - value[3]) else 0
    expect_equal(as.vector(predict(m, type = "response")), at.one + (above - at.one) * plogis(link))
    expect_equal(as.vector(predict(m, newdata = d)), as.vector(link), tolerance = 1e-6)
  }
})

test_that("phylogenetic loadings: the independent ones with an identity matrix or without signal", {
  b <- latent_data(3, m = 10, n = 40, k = 2)
  b$d$value <- b$d$x + b$loadings[b$d$sp, 1] * rnorm(40)[b$d$site] + rnorm(400, 0, 0.5)
  identity.cov <- diag(10)
  dimnames(identity.cov) <- list(levels(b$d$sp), levels(b$d$sp))
  for (family in c("poisson", "gaussian")) {
    fit <- function(latent, covariance) {
      qpglmm(if (family == "gaussian") value ~ x + (1 | sp) else y ~ x + (1 | sp), data = b$d, family = family,
             cov_ranef = list(sp = covariance), add.obs.re = FALSE, latent = latent)
    }
    for (k in 1:2) {
      independent <- fit(pglmm_latent(~ sp | site, k = k), b$phy)
      # (the matrix of all the loadings together, against one per species)
      joint <- fit(pglmm_latent(~ sp__ | site, k = k, signal = 0.5), identity.cov)
      expect_equal(joint$priors$logLik.marginal, independent$priors$logLik.marginal, tolerance = 1e-9)
      expect_equal(tcrossprod(joint$loadings), tcrossprod(independent$loadings), tolerance = 1e-6)
      none <- fit(pglmm_latent(~ sp__ | site, k = k, signal = 0), b$phy)
      expect_equal(none$loadings, independent$loadings, tolerance = 1e-6)
    }
  }
})

test_that("phylogenetic loadings: gradients, choice of the signal and new species", {
  set.seed(12)
  phy <- ape::rcoal(16, tip.label = paste0("sp", 1:16))
  C <- ape::vcv(phy, corr = TRUE)
  loadings <- t(chol(C)) %*% matrix(rnorm(32, 0, 0.8), 16)
  d <- expand.grid(sp = phy$tip.label, site = paste0("s", 1:50))
  d$x <- rnorm(50)[d$site]
  d$eta <- 0.3 * d$x + rowSums(loadings[d$sp, ] * matrix(rnorm(100), 50)[d$site, ])
  d$y <- rpois(800, exp(d$eta))
  new <- c("sp4", "sp11")
  old <- d[!d$sp %in% new, ]
  fit <- function(...) {
    qpglmm(y ~ x + (1 | sp), data = old, family = "poisson", cov_ranef = list(sp = phy), add.obs.re = FALSE, latent = pglmm_latent(...))
  }
  m <- fit(~ sp__ | site)
  expect_gt(m$signal, 0)
  expect_true(all(c("signal", "prior.sd") %in% names(m$priors)))
  expect_named(m$factors, c("k", "prior.sd", "signal", "logLik.marginal"))
  expect_gt(max(m$factors$logLik.marginal), max(fit(~ sp | site)$factors$logLik.marginal))
  expect_output(print(m), "phylogenetic signal")
  expect_equal(predict(m, newdata = old), m$eta, tolerance = 1e-8)

  one <- fit(~ sp__ | site, k = 2, prior.sd = 0.6, signal = 0.9, n.start = 1)
  par <- one$par + 0.02
  par[one$objective$part$theta] <- 0.3
  numeric.gradient <- vapply(seq_along(par), function(i) {
    e <- replace(numeric(length(par)), i, 1e-4)
    (one$objective$fn(par + e) - one$objective$fn(par - e)) / 2e-4
  }, 1)
  expect_equal(one$objective$gr(par), numeric.gradient, tolerance = 1e-5)
  # the penalty: the log density of the prior
  kept <- rownames(one$loadings)
  root <- min(ape::vcv(phy)[kept, kept])
  K <- 0.9 * cov2cor(ape::vcv(phy)[kept, kept] - root)
  diag(K) <- 1
  raw <- matrix(par[one$objective$part$loadings], ncol = 2)
  expect_equal(one$objective$penalty(as.vector(raw)), sum(raw * solve(K, raw)) / (2 * 0.6^2), tolerance = 1e-8)
  again <- pglmm_latent_rescale(list(par = one$par, prior.sd = 0.6, objective = one$objective), list(k = 2, n.base = 1),
                                factor(one$base$data$sp), factor(one$base$data$site))
  expect_equal(again$scale, c(1, 1), tolerance = 1e-3)

  # new species: the expected loadings given those of the others, in a multivariate normal distribution
  held.out <- d[d$sp %in% new, ]
  K <- m$signal * C
  diag(K) <- 1
  expected <- K[new, kept] %*% solve(K[kept, kept], m$loadings)
  part <- rowSums(expected[as.character(held.out$sp), ] * m$scores[as.character(held.out$site), ])
  expect_gt(max(abs(part)), 0.1)
  expect_equal(predict(m, newdata = held.out), m$B[1] + m$B[2] * held.out$x + part, tolerance = 1e-6, ignore_attr = TRUE)
  held.out$sp <- "unknown"
  expect_error(predict(m, newdata = held.out), "neither in the fit nor in cov_ranef")
  held.out$sp <- "sp4"
  expect_error(predict(fit(~ sp | site, k = 1), newdata = held.out), "phylogenetic loadings")

  expect_error(pglmm_latent(~ sp | site__), "scores of the sites are independent")
  expect_error(pglmm_latent(~ sp | site, signal = 0.5), "two underscores")
  expect_error(pglmm_latent(~ sp__ | site, signal = 2), "between 0 and 1")
  expect_error(qpglmm(y ~ x + (1 | sp), data = old, family = "poisson", latent = pglmm_latent(~ sp__ | site)), "in cov_ranef")
  expect_error(qpglmm(y ~ x + (1 | sp), data = old, family = "poisson", cov_ranef = list(sp = C[-1, -1]),
                      latent = pglmm_latent(~ sp__ | site)), "not in cov_ranef")
})

test_that("intervals: the log density of each observation is that of the family", {
  set.seed(5)
  n <- 60
  d <- expand.grid(sp = paste0("sp", 1:6), site = paste0("s", 1:10))
  eta <- rnorm(n)
  responses <- list(poisson = rpois(n, exp(eta)), nbinomial = rnbinom(n, size = 2, mu = exp(eta)), Gamma = rgamma(n, 3, scale = exp(eta)),
                    beta = plogis(eta), betabinomial = rbinom(n, 5, plogis(eta)), binomial = rbinom(n, 5, plogis(eta)),
                    ordbeta = replace(plogis(eta), c(1:4, 50:53), rep(0:1, each = 4)))
  setup <- function(family, y, spec) {
    list(Y = y, size = rep(5, n), family = family, spec = spec, fam = spec$laplace(y, rep(5, n))$fam)
  }
  cases <- c(lapply(names(responses), function(f) setup(f, responses[[f]], pglmm_latent_spec(f, responses[[f]]))),
             lapply(c("probit", "cloglog"), function(link) setup("binomial", responses$binomial, pglmm_family_binomial(link))),
             list(setup("gaussian", eta, pglmm_latent_gaussian())))
  for (case in cases) {
    logp <- pglmm_latent_row_logp(case)
    phi <- if (case$family == "ordbeta") c(0.3, -1, 0.8) else 0.3
    # (differences between two values of the parameters: without the constants)
    expect_equal(sum(logp(eta + 0.2, 1.2 * phi) - logp(eta, phi)), case$fam(eta + 0.2, 1.2 * phi)$logp - case$fam(eta, phi)$logp,
                 tolerance = 1e-9)
  }
})

test_that("intervals: draws from the posterior distribution", {
  # one site effect with known loadings has no simple posterior, but a gaussian model without
  # species or site effects has: its draws are compared with those of a Gibbs sampler
  set.seed(8)
  m <- 6
  n <- 40
  loadings <- rnorm(m, 0, 1)
  d <- expand.grid(sp = paste0("sp", 1:m), site = paste0("s", 1:n))
  d$y <- loadings[as.integer(d$sp)] * rnorm(n)[as.integer(d$site)] + rnorm(m * n, 0, 0.6)
  fit <- qpglmm(y ~ 1 + (1 | sp), data = d, latent = pglmm_latent(~ sp | site, k = 1, prior.sd = 1))
  chain <- pglmm_fixed_seed(pglmm_latent_mcmc(fit, 3000))
  Y <- matrix(d$y, m)
  # (the intercepts of the species are nearly known in both; their variance and the residual one at their estimates)
  s2 <- unname(fit$s2resid)
  L <- fit$loadings[levels(d$sp), 1]
  a <- rowMeans(Y)
  gibbs <- matrix(0, m * (m + 1) / 2, 6000)
  for (i in 1:6000) {
    f <- colSums((Y - a) * L) / (sum(L^2) + s2) + rnorm(n) * sqrt(s2 / (sum(L^2) + s2))
    L <- as.vector((Y - a) %*% f) / (sum(f^2) + s2) + rnorm(m) * sqrt(s2 / (sum(f^2) + s2))
    a <- rowMeans(Y - outer(L, f)) + rnorm(m) * sqrt(s2 / n)
    gibbs[, i] <- tcrossprod(L)[lower.tri(diag(m), diag = TRUE)]
  }
  order.fit <- match(rownames(fit$loadings), levels(d$sp))
  expect_identical(order.fit, 1:m)
  probs <- c(0.05, 0.5, 0.95)
  size <- sqrt(mean(gibbs^2))
  expect_lt(max(abs(apply(chain$cov, 1, quantile, probs) - apply(gibbs, 1, quantile, probs))) / size, 0.15)
  expect_true(all(chain$a > 0.05 & chain$accepted > 0.2))

  a <- pglmm_associations(fit, conf.int = TRUE, nsim = 200)
  expect_named(a, c("cov", "cor", "cov.mean", "cor.mean", "cov.lower", "cov.upper", "cor.lower", "cor.upper"))
  expect_true(isSymmetric(a$cov.mean) && all(a$cov.lower <= a$cov.mean & a$cov.mean <= a$cov.upper))
  flat <- qpglmm(y ~ 1 + (1 | sp), data = d, latent = pglmm_latent(~ sp | site, k = 1, prior.sd = Inf))
  expect_error(suppressMessages(pglmm_associations(flat, conf.int = TRUE)), "need a prior")
})

test_that("intervals of phylogenetic loadings: with an identity matrix, those of independent loadings", {
  b <- latent_data(3, m = 8, n = 30)
  identity.cov <- diag(8)
  dimnames(identity.cov) <- list(levels(b$d$sp), levels(b$d$sp))
  fit <- function(latent) {
    qpglmm(y ~ x + (1 | sp) + (1 | sp__@site), data = b$d, family = "poisson", cov_ranef = list(sp = identity.cov), add.obs.re = FALSE, latent = latent)
  }
  chains <- lapply(list(pglmm_latent(~ sp | site, k = 1), pglmm_latent(~ sp__ | site, k = 1, signal = 0.5)),
                   function(latent) pglmm_fixed_seed(pglmm_latent_mcmc(fit(latent), 2500)))
  quantiles <- lapply(chains, function(chain) as.vector(apply(chain$cov, 1, quantile, c(0.05, 0.5, 0.95))))
  expect_equal(unname(coef(lm(quantiles[[2]] ~ 0 + quantiles[[1]]))), 1, tolerance = 0.1)
  expect_gt(cor(quantiles[[1]], quantiles[[2]]), 0.99)
})

test_that("standard errors of the fixed effects: from the whole Hessian", {
  seen <- NULL
  covariance <- pglmm_latent_bcov
  testthat::local_mocked_bindings(pglmm_latent_bcov = function(fit, lower) {
    seen <<- list(fit = fit, lower = lower, V = covariance(fit, lower))
    seen$V
  })
  for (case in list(list("poisson", 1), list("binomial", 2))) {
    b <- latent_data(2, family = case[[1]], k = case[[2]])
    m <- qpglmm(y ~ x + (1 | sp), data = b$d, family = case[[1]], add.obs.re = FALSE,
                latent = pglmm_latent(~ sp | site, k = case[[2]], prior.sd = 0.8, n.start = 1))
    objective <- seen$fit$objective
    hessian <- function(par, which) {
      H <- vapply(which, function(i) {
        e <- replace(numeric(length(par)), i, 1e-4)
        (objective$gr(par + e) - objective$gr(par - e))[which] / 2e-4
      }, numeric(length(which)))
      (H + t(H)) / 2
    }
    beta <- objective$part$beta
    mode <- seen$fit$par
    decomposition <- eigen(hessian(mode, which(mode > seen$lower + 1e-3)), symmetric = TRUE)
    # (without the rotation of two factors, whose eigenvalue is zero)
    keep <- decomposition$values > 1e-3
    expect_equal(sum(!keep), case[[2]] - 1)
    inverse <- decomposition$vectors[, keep] %*% (t(decomposition$vectors[, keep]) / decomposition$values[keep])
    expected <- solve(hessian(seen$fit$rescaled$par, beta)) + inverse[beta, beta] - solve(hessian(mode, beta))
    expect_equal(seen$V, expected, tolerance = 1e-5)
    scaling <- pglmm_x_cond(m$base$X)$A
    expect_equal(vcov(m), scaling %*% expected %*% t(scaling), tolerance = 1e-5, ignore_attr = TRUE)
  }
})

test_that("equal loadings: standard errors as with a random intercept of the sites", {
  # (nearly the same model when the loadings are nearly known: many sites, one factor)
  set.seed(5)
  d <- expand.grid(sp = paste0("sp", 1:6), site = paste0("s", 1:150))
  d$x <- rnorm(150)[d$site]
  d$y <- 0.3 * d$x + rnorm(150)[d$site] + rnorm(900, 0, 0.5)
  with.site <- qpglmm(y ~ x + (1 | sp) + (1 | site), data = d)
  m <- qpglmm(y ~ x + (1 | sp), data = d, latent = pglmm_latent(~ sp | site, k = 1))
  expect_equal(fixef(m)["x", "Std.Error"], fixef(with.site)["x", "Std.Error"], tolerance = 0.05)
})

test_that("methods: consistent with the estimates and predictions", {
  for (family in c("gaussian", "poisson", "binomial")) {
    b <- latent_data(3, family = if (family == "gaussian") "poisson" else family, k = 1)
    d <- b$d[-(1:7), ]
    if (family == "gaussian") d$y <- log(d$y + 1)
    m <- qpglmm(y ~ x + (1 | sp) + (1 | sp__@site), data = d, family = family, cov_ranef = list(sp = b$phy),
                add.obs.re = family == "poisson", latent = pglmm_latent(~ sp | site, k = 2, prior.sd = 0.5, n.start = 1))
    expect_equal(unname(fitted(m)), predict(m, type = "response"), tolerance = 1e-8)
    expect_equal(names(residuals(m)), rownames(d))
    expect_equal(unname(residuals(m, type = "response")), d$y - unname(fitted(m)), tolerance = 1e-8)
    a <- augment(m)
    expect_equal(a$.fitted, m$eta, tolerance = 1e-8)
    expect_equal(a$.fixed, as.vector(model.matrix(m) %*% coef(m)), tolerance = 1e-8)
    # the linear predictor from the random effects and scores of ranef()
    r <- ranef(m)
    of.obs <- r[["1|sp"]]$estimate[match(d$sp, r[["1|sp"]]$sp)]
    nested <- r[["1|sp__@site"]]
    of.obs <- of.obs + nested$estimate[match(paste(d$sp, d$site), paste(nested$sp, nested$site))]
    for (j in 1:2) {
      scores <- r[[paste0("factor", j, "|site")]]
      of.obs <- of.obs + m$loadings[as.character(d$sp), j] * scores$estimate[match(d$site, scores$site)]
    }
    if (family == "poisson") of.obs <- of.obs + r[["1|obs"]]$estimate
    expect_equal(a$.fixed + of.obs, m$eta, tolerance = 1e-6, ignore_attr = TRUE)

    expect_equal(VarCorr(m)$Variance, unname(c(m$s2, m$s2resid)))
    expect_equal(fixef(m)$Std.Error, unname(sqrt(diag(vcov(m)))))
    expect_equal(confint(m)["x", ], coef(m)[["x"]] + c(-1, 1) * qnorm(0.975) * sqrt(vcov(m)["x", "x"]), ignore_attr = TRUE)
    td <- tidy(m, conf.int = TRUE)
    expect_equal(td$term[1:2], c("(Intercept)", "x"))
    expect_true(!anyNA(td$conf.low[1:2]) && all(is.na(td$conf.low[-(1:2)])))
    expect_equal(glance(m)$AIC, AIC(m))
    expect_equal(c(nobs(m), df.residual(m), deviance(m)), c(nrow(d), nrow(d) - m$df, -2 * m$logLik))
    expect_equal(family(m)$family, family)
    expect_output(print(summary(m)), "2 latent factors.*Std.Error")
  }
  expect_error(confint(m, parm = "1|sp"), "fixed effects")
  expect_error(ranef(m, condVar = TRUE), "standard errors")
  expect_error(predict(m, se.fit = TRUE), "se.fit")
  expect_error(anova(m, m), "not available")
})

test_that("simulate() and update() with latent factors", {
  set.seed(4)
  d <- expand.grid(sp = paste0("sp", 1:6), site = paste0("s", 1:50))
  d$x <- rnorm(50)[d$site]
  d$y <- 0.3 * d$x + rnorm(6)[d$sp] * rnorm(50)[d$site] + rnorm(300, 0, 0.5)
  d$y[3] <- NA
  fit <- function() {
    local.data <- d
    k.used <- 1
    qpglmm(y ~ x + (1 | sp), data = local.data, latent = pglmm_latent(~ sp | site, k = k.used), na.action = na.exclude)
  }
  m <- fit()
  expect_equal(which(is.na(residuals(m))), 3, ignore_attr = TRUE)
  expect_equal(which(is.na(predict(m))), 3)
  # given the scores: around the fitted values. New scores: the covariance matrix of the species
  given <- as.matrix(simulate(m, nsim = 2000, seed = 1))
  expect_equal(dim(given), c(300, 2000))
  expect_lt(max(abs(rowMeans(given) - fitted(m)), na.rm = TRUE), 5 * sqrt(m$s2resid / 2000))
  new <- as.matrix(simulate(m, nsim = 4000, seed = 1, re.form = NA))
  expect_identical(new, as.matrix(simulate(m, nsim = 4000, seed = 1, re.form = NA)))
  expected <- tcrossprod(m$loadings) + diag(m$s2[["1|sp"]] + m$s2resid[[1]], 6)
  size <- sqrt(outer(diag(expected), diag(expected)))
  expect_lt(max(abs(cov(t(new[7:12, ])) - expected) / size), 0.1)
  # (independent scores of two sites)
  expect_lt(max(abs(cov(t(new[7:12, ]), t(new[13:18, ])) - diag(m$s2[["1|sp"]], 6)) / size), 0.1)
  expect_error(simulate(m, re.form = ~ (1 | sp)), "NULL or NA")
  # (the data are in the function where the model was fitted)
  smaller <- suppressMessages(update(m, . ~ . - x))
  expect_s3_class(smaller, "pglmm_latent")
  expect_equal(rownames(smaller$B), "(Intercept)")
  expect_s3_class(suppressMessages(update(m, latent = NULL)), "communityPGLMM")
})

test_that("density and gradient of the observations: the C++ code of the sampler", {
  for (family in c("poisson", "binomial", "gaussian")) {
    b <- latent_data(2, family = if (family == "gaussian") "poisson" else family)
    m <- qpglmm(y ~ x + (1 | sp), data = b$d, family = family, add.obs.re = FALSE,
                latent = pglmm_latent(~ sp | site, k = 1, prior.sd = 0.6, n.start = 1))
    at.fit <- m$objective$at(m$par)
    lap <- at.fit$lap
    set.seed(1)
    eta <- c(rnorm(lap$n - 2, 0, 3), -40, 40)
    if (family == "poisson") eta[lap$n] <- 20
    phi <- if (family == "gaussian") -0.3 else numeric(0)
    now <- pglmm_latent_rows(lap)(eta, phi)
    expect_equal(now$l, as.vector(pglmm_latent_row_logp(lap)(eta, phi)) * rep(1, lap$n), tolerance = 1e-12)
    expect_equal(now$g, as.vector(lap$fam(eta, if (length(phi)) phi else 0)$g), tolerance = 1e-12)
  }
})

test_that("large nested terms are updated by site in the sampler", {
  b <- latent_data(3, m = 10, n = 40)
  m <- qpglmm(y ~ x + (1 | sp) + (1 | sp__@site), data = b$d, family = "poisson", cov_ranef = list(sp = b$phy),
              add.obs.re = FALSE, latent = pglmm_latent(~ sp | site, k = 1, prior.sd = 0.6, n.start = 1))
  split <- pglmm_latent_split
  seen <- NULL
  chain <- function(by.site) {
    testthat::local_mocked_bindings(pglmm_latent_split = function(Z, Q, term.of.col, ...) {
      out <- split(Z, Q, term.of.col, ...)
      if (by.site) seen <<- list(split = out, term.of.col = term.of.col, Z = Z)
      if (by.site) out else 0L * out
    })
    pglmm_fixed_seed(pglmm_latent_mcmc(m, 2500))
  }
  chains <- list(chain(TRUE), chain(FALSE))
  # groups for the nested term, each within a site (the two clades of the root are independent too), none for (1 | sp)
  expect_equal(max(seen$split), 80)
  expect_true(all((seen$split > 0) == (seen$term.of.col == 2)))
  nested <- which(seen$split > 0)
  entries <- as(seen$Z[, nested], "TsparseMatrix")
  expect_equal(nrow(unique(cbind(seen$split[nested][entries@j + 1], as.integer(factor(b$d$site))[entries@i + 1]))), 80)
  expect_named(chains[[1]]$a, c("x", "groups", "scores", "loadings"))
  # the same distribution
  limits <- lapply(chains, function(x) apply(x$cov, 1, quantile, c(0.05, 0.5, 0.95)))
  width <- rep(limits[[2]][3, ] - limits[[2]][1, ], each = 3)
  expect_lt(mean(abs(limits[[1]] - limits[[2]]) / width), 0.05)
})
