# bayes = TRUE: the response and covariates given to INLA centred and scaled
# (R/pglmm-bayes-scaling.R), and marginal likelihoods

scaling_data <- function(seed = 1, n.sp = 20, n.site = 8) {
  set.seed(seed)
  d <- expand.grid(sp = paste0("t", seq_len(n.sp)), site = paste0("s", seq_len(n.site)))
  n <- nrow(d)
  d$x <- rnorm(n)
  d$f <- factor(rep(c("a", "b", "c"), length.out = n))
  eta <- 0.2 + 0.5 * d$x + rnorm(n.sp, 0, 0.7)[d$sp] + rnorm(n.site, 0, 0.5)[d$site]
  d$y <- eta + rnorm(n)
  d$count <- rpois(n, exp(eta))
  d$pa <- rbinom(n, 1, plogis(eta))
  d$zip <- d$count * rbinom(n, 1, 0.7)
  d
}

bfit <- function(f, d, family = "gaussian", ..., options = NULL) {
  qpglmm(f, d, family = family, add.obs.re = FALSE, bayes = TRUE,
         bayes_options = c(list(num.threads = "1:1"), options), ...)
}

# what should not change when x * k + x0 and y + y0 are given (in the units of x and y)
scaling_summary <- function(m, d, k = 1, y0 = 0) {
  new <- d[c(1, 30, 77), ]
  with_seed <- function(expr) {
    set.seed(1)
    expr
  }
  fixed <- with_seed(predict(m, new, re.form = NA, se.fit = TRUE))
  random <- with_seed(predict(m, new, se.fit = TRUE))
  inside <- with_seed(predict(m, se.fit = TRUE))
  draws <- with_seed(pglmm_posterior_draws(m, 1000))
  list(slope = c(m$B[["x"]], m$B.se[["x"]]) * k, variances = VarCorr(m)$Variance,
       ci = as.vector(confint(m, "x", level = 0.9)) * k, ci95 = as.vector(confint(m, "x")) * k,
       fitted = unname(fitted(m)) - y0, fixed = unname(fixed$fit[, 1]) - y0, random = unname(random$fit[, 1]) - y0,
       inside = unname(inside$fit[, 1]) - y0, se = unname(c(fixed$se.fit, random$se.fit, inside$se.fit[1:20])),
       draws = c(sd(draws$x) * k, mean(draws[["(Intercept)"]] + draws$x * new$x[1]) - y0, sd(draws[["(Intercept)"]] + draws$x * new$x[1])),
       logLik = m$logLik)
}

expect_same_fit <- function(a, b, tolerance = 0.01) {
  for (k in setdiff(names(a), c("se", "draws", "logLik"))) {
    testthat::expect_equal(b[[k]], a[[k]], tolerance = tolerance, info = k)
  }
  # (from random draws)
  testthat::expect_equal(b$se, a$se, tolerance = 0.06)
  testthat::expect_equal(b$draws, a$draws, tolerance = 0.06)
  testthat::expect_lt(abs(a$logLik - b$logLik), 0.1)
}

test_that("bayes = TRUE, gaussian: the same fit for a response and covariates far from zero", {
  skip_if_no_inla()
  skip_long_on_cran()
  d <- scaling_data()
  f <- y ~ x + f + (1 | sp) + (1 | site)
  ref <- scaling_summary(bfit(f, d), d)
  ml <- qpglmm(f, d, REML = TRUE)
  expect_equal(ref$slope, c(ml$B["x", ], ml$B.se["x", ]), tolerance = 0.03, ignore_attr = TRUE)
  # (the standard error of the slope was 0.0006 instead of 0.07)
  far <- transform(d, y = y + 1e4)
  m <- bfit(f, far)
  expect_same_fit(ref, scaling_summary(m, far, y0 = 1e4))
  expect_equal(sum(residuals(m)^2), sum(residuals(bfit(f, d))^2), tolerance = 0.01)
  both <- transform(d, y = y + 1e4, x = x / 1000 + 20)
  expect_same_fit(ref, scaling_summary(bfit(f, both), both, k = 1 / 1000, y0 = 1e4))
  # the other representations of the random terms
  for (args in list(list(sparse = FALSE), list(sparse_method = "flow"))) {
    m <- do.call(bfit, c(list(f, far), args))
    expect_same_fit(ref, scaling_summary(m, far, y0 = 1e4), tolerance = 0.03)
  }
  # without an intercept, the columns of the factor make a constant
  a <- bfit(y ~ 0 + f + x + (1 | sp), d)
  b <- bfit(y ~ 0 + f + x + (1 | sp), both)
  expect_equal(b$B.se[["x"]] / 1000, a$B.se[["x"]], tolerance = 0.01)
  expect_equal(unname(fitted(b)) - 1e4, unname(fitted(a)), tolerance = 0.01)
  # an offset far from zero, and prior weights
  d$w <- rep(1:2, length.out = nrow(d))
  d$o <- 1e4 + d$x
  a <- bfit(y ~ x + (1 | sp), d, weights = w)
  b <- bfit(y ~ x + offset(o) + (1 | sp), transform(d, y = y + o + 1e4), weights = w)
  expect_equal(b$B.se[["x"]], a$B.se[["x"]], tolerance = 0.01)
  expect_equal(b$B[["x"]], a$B[["x"]], tolerance = 0.01)
})

test_that("bayes = TRUE, other families: the same fit for any units and origin of the covariates", {
  skip_if_no_inla()
  skip_long_on_cran()
  d <- scaling_data()
  cases <- list(list(count ~ x + f + (1 | sp) + (1 | site), "poisson"), list(pa ~ x + f + (1 | sp) + (1 | site), "binomial"),
                list(zip ~ x + f + (1 | sp) + (1 | site), "zeroinflated.poisson"))
  for (case in cases) {
    ref <- scaling_summary(bfit(case[[1]], d, case[[2]]), d)
    units <- transform(d, x = 100 * x)
    expect_same_fit(ref, scaling_summary(bfit(case[[1]], units, case[[2]]), units, k = 100))
    # (the slope was 0.0002 instead of 0.5)
    far <- transform(d, x = x + 1e5)
    expect_same_fit(ref, scaling_summary(bfit(case[[1]], far, case[[2]]), far))
  }
})

test_that("bayes = TRUE: the results of INLA are those of the variables as given", {
  skip_if_no_inla()
  d <- scaling_data(2)
  d$x <- d$x * 3 + 10
  d$y <- d$y + 20
  for (sparse_method in c("precision", "flow")) {
    m <- bfit(y ~ x + (1 | sp) + (1 | site), d, sparse_method = sparse_method)
    fit <- m$inla.model
    V <- as.matrix(vcov(m))
    expect_equal(unname(sqrt(diag(V))), fit$summary.fixed$sd, tolerance = 1e-8)
    expect_true(all(fit$summary.fixed[["0.025quant"]] < fit$summary.fixed$mean & fit$summary.fixed$mean < fit$summary.fixed[["0.975quant"]]))
    # the marginals
    for (j in 1:2) {
      e <- INLA::inla.emarginal(function(x) cbind(x, (x - m$B[[j]])^2), fit$marginals.fixed[[j]])
      expect_equal(e, c(m$B[[j]], m$B.se[[j]]^2), tolerance = 0.02, ignore_attr = TRUE)
      expect_equal(INLA::inla.qmarginal(0.025, fit$marginals.fixed[[j]]), m$B.ci[j, 1], tolerance = 0.01)
    }
    # the configurations: our draws and those of INLA
    n <- nrow(d)
    lp <- fit$summary.linear.predictor$mean[seq_len(n)]
    draws <- pglmm_bayes_posterior_draws(fit, 2000, fit$names.fixed)$latent
    expect_equal(unname(rowMeans(draws)), unname(m$B), tolerance = 0.03)
    expect_equal(unname(apply(draws, 1, sd)), unname(m$B.se), tolerance = 0.08)
    s <- INLA::inla.posterior.sample(300, fit, num.threads = "1:1", seed = 1)
    latent <- vapply(s, function(z) z$latent[, 1], s[[1]]$latent[, 1])
    expect_equal(unname(rowMeans(latent[match(paste0(fit$names.fixed, ":1"), rownames(latent)), ])), unname(m$B), tolerance = 0.05)
    expect_lt(max(abs(rowMeans(latent[seq_len(n), ]) - lp)), 0.2)
    expect_false("summary.lincomb.derived" %in% names(Filter(nrow, fit["summary.lincomb.derived"])))
  }
})

test_that("bayes = TRUE: priors of the fixed effects in bayes_options, in the units given", {
  skip_if_no_inla()
  skip_long_on_cran()
  d <- scaling_data(3)
  d$x <- d$x * 10 + 30
  # an informative prior of the slope: the same as with x / 10
  prior <- function(k) list(control.fixed = list(mean = list(x = 0.2 / k), prec = list(x = 400 * k^2)))
  a <- bfit(y ~ x + (1 | sp), d, options = prior(10))
  b <- bfit(y ~ x + (1 | sp), transform(d, x = x / 10), options = prior(1))
  expect_equal(a$B[["x"]] * 10, b$B[["x"]], tolerance = 0.01)
  expect_equal(a$B[[1]], b$B[[1]], tolerance = 0.01)
  # (and it is used: the estimate is between that of the data and the prior mean)
  free <- bfit(y ~ x + (1 | sp), d)
  expect_lt(abs(a$B[["x"]] - 0.02), abs(free$B[["x"]] - 0.02))
  expect_lt(a$B.se[["x"]], free$B.se[["x"]])
  # a prior of the intercept is for x = 0: nothing is centred
  cf <- list(mean.intercept = 2, prec.intercept = 50)
  m <- bfit(y ~ x + (1 | sp), d, prior = "inla.default", options = list(control.fixed = cf))
  expect_true(all(m$inla.model$x.scaling$A[1, ] == c(1, 0)))
  ref <- INLA::inla(y ~ x + f(sp, model = "iid"), data = d, num.threads = "1:1",
                    control.fixed = c(cf, prec = pglmm_bayes_fixed_prec(m$X, d$y, "gaussian")[["x"]]))
  expect_equal(unname(m$B), ref$summary.fixed$mean, tolerance = 0.01)
  expect_equal(unname(m$B.se), ref$summary.fixed$sd, tolerance = 0.02)
})

test_that("bayes = TRUE: a warning for variables far from zero that cannot be centred", {
  X <- cbind("(Intercept)" = 1, x = rnorm(50))
  Xf <- X
  Xf[, 2] <- Xf[, 2] + 1e5
  y <- rnorm(50)
  lc <- list(lincomb = 1)
  expect_silent(expect_null(pglmm_bayes_x_scaling(X, y, "gaussian", 0, lc)))
  expect_warning(pglmm_bayes_x_scaling(Xf, y, "poisson", 0, lc), "x far from zero.*lincomb")
  expect_warning(pglmm_bayes_x_scaling(X, y + 1e4, "gaussian", 0, lc), "the response far from zero")
  expect_silent(pglmm_bayes_x_scaling(X, y + 1e4, "gaussian", 1e4, lc))
  prior <- list(control.fixed = list(prec.intercept = 1))
  expect_warning(s <- pglmm_bayes_x_scaling(Xf, y, "gaussian", 0, prior), "a prior of the intercept")
  expect_identical(s$center, 0)
  expect_equal(s$A[1, 2], 0)
  # (centred otherwise, also with a flat prior given)
  for (o in list(NULL, list(control.fixed = list(prec.intercept = 0)))) {
    expect_silent(s <- pglmm_bayes_x_scaling(Xf, y + 1e4, "gaussian", 0, o))
    expect_equal(s$center, mean(y + 1e4))
    expect_equal(colMeans(Xf %*% s$A), c(1, 0), tolerance = 1e-8)
  }
})

test_that("bayes = TRUE: the marginal log-likelihood is close to its exact value", {
  skip_if_no_inla()
  set.seed(21)
  g <- rep(1:12, each = 6)
  n <- 72
  d <- data.frame(g = factor(g), y = 5 + rnorm(12, 0, 0.6)[g] + rnorm(n))
  # gaussian, one random term: the integral over the two variances on a grid (a flat prior of the
  # intercept, pc prior of the sd of g, log-gamma(1, 5e-5) of the precision)
  rate <- -log(0.01) / 3
  log_post <- function(a, b) {
    L <- chol(outer(g, g, "==") * exp(2 * a) + diag(n) * exp(-b))
    z <- backsolve(L, cbind(1, d$y), transpose = TRUE)
    q <- sum(z[, 1]^2)
    -(n - 1) / 2 * log(2 * pi) - sum(log(diag(L))) - log(q) / 2 - (sum(z[, 2]^2) - sum(z[, 1] * z[, 2])^2 / q) / 2 +
      log(rate) - rate * exp(a) + a + log(5e-5) + b - 5e-5 * exp(b)
  }
  a <- seq(-8, 2, length.out = 70)
  b <- seq(-1.3, 1.3, length.out = 40)
  L <- outer(a, b, Vectorize(log_post))
  exact <- max(L) + log(sum(exp(L - max(L))) * diff(a[1:2]) * diff(b[1:2]))
  m <- bfit(y ~ 1 + (1 | g), d, prior = "pc.prior", prior_mu = 3, prior_alpha = 0.01)
  # (the other estimate of INLA has an error of 0.5)
  expect_lt(abs(m$logLik - exact), 0.3)
  expect_lt(abs(bfit(y ~ 1 + (1 | g), d, prior = "pc.prior", prior_mu = 3, prior_alpha = 0.01, sparse = FALSE)$logLik - exact), 0.3)

  # poisson: the random effects by quadrature
  d$k <- rpois(n, exp(1 + rnorm(12, 0, 0.6)[g]))
  S <- rowsum(d$k, g)[, 1]
  z <- seq(-7, 7, length.out = 121)
  w <- dnorm(z) * diff(z[1:2])
  rate <- -log(0.1)
  log_post <- function(b, a) {
    eta <- b + exp(a) * z
    l <- outer(S, eta) - rep(6 * exp(eta), each = 12)
    top <- apply(l, 1, max)
    sum(top + log(exp(l - top) %*% w)) - sum(lgamma(d$k + 1)) + log(rate) - rate * exp(a) + a
  }
  b <- seq(-0.5, 2.5, length.out = 60)
  a <- seq(-6, 1.2, length.out = 60)
  L <- outer(b, a, Vectorize(log_post))
  exact <- max(L) + log(sum(exp(L - max(L))) * diff(a[1:2]) * diff(b[1:2]))
  expect_lt(abs(bfit(k ~ 1 + (1 | g), d, "poisson")$logLik - exact), 0.2)
})

test_that("bayes = TRUE: Bayes factors do not depend on the origin of the response", {
  skip_if_no_inla()
  skip_long_on_cran()
  d <- scaling_data(4)
  log_bf <- function(y0) {
    e <- transform(d, y = y + y0)
    bfit(y ~ x + (1 | sp), e)$logLik - bfit(y ~ 1 + (1 | sp), e)$logLik
  }
  ref <- log_bf(0)
  # (a change of 4 with 100)
  for (y0 in c(100, 1e4)) expect_lt(abs(log_bf(y0) - ref), 0.1)
  X <- cbind(1, d$x)
  expect_equal(pglmm_bayes_fixed_prec(X, d$y + 100, "gaussian"), pglmm_bayes_fixed_prec(X, d$y, "gaussian"))
  # (and with the offset)
  expect_equal(pglmm_bayes_fixed_prec(X, d$y + 50 * d$x, "gaussian", 50 * d$x), pglmm_bayes_fixed_prec(X, d$y, "gaussian"))
})

test_that("bayes = TRUE: credible intervals of the random effects at any level", {
  skip_if_no_inla()
  d <- scaling_data(5)
  for (args in list(list(), list(sparse = FALSE))) {
    m <- do.call(bfit, c(list(count ~ x + (1 | sp) + (1 | site), d, "poisson"), args))
    vals <- lapply(c(0.9, 0.95, 0.99), function(l) tidy(m, effects = "ran_vals", conf.int = TRUE, conf.level = l))
    r <- as.data.frame(ranef(m))
    expect_equal(vals[[2]]$conf.low, r$lower)
    marg <- m$inla.model$marginals.random[[1]]
    expect_equal(vals[[3]]$conf.low[1:3], unname(vapply(marg[1:3], function(z) INLA::inla.qmarginal(0.005, z), 0)), tolerance = 1e-6)
    expect_true(all(vals[[3]]$conf.low < vals[[2]]$conf.low & vals[[2]]$conf.low < vals[[1]]$conf.low))
    expect_true(all(vals[[3]]$conf.high > vals[[2]]$conf.high & vals[[2]]$conf.high > vals[[1]]$conf.high))
  }
})

test_that("bayes = TRUE: predictions of a constant zero inflation, and simulate(newdata = )", {
  skip_if_no_inla()
  d <- scaling_data(6)
  m <- bfit(zip ~ x + (1 | sp) + (1 | site), d, "zeroinflated.poisson")
  p <- predict(m, d[1:3, ], type = "zprob", se.fit = TRUE, interval = "credible")
  expect_equal(unname(p$fit[, 1]), rep(m$zi, 3))
  expect_equal(unname(p$fit[1, 2:3]), unname(unlist(m$zi.ci)), tolerance = 0.01)
  expect_equal(unname(p$se.fit[1]), m$inla.model$summary.hyperpar$sd[1], tolerance = 0.02)
  expect_equal(unname(predict(m, type = "zlink")[, 1]), rep(qlogis(m$zi), nrow(d)))

  new <- d[1:40, ]
  # conditional on the random effects: the mean over the posterior of exp(eta) (log-normal), which
  # is above exp() of the posterior means, the predictions
  s <- as.matrix(simulate(m, 2000, seed = 1, newdata = new))
  expect_equal(dim(s), c(40L, 2000L))
  link <- predict(m, new, se.fit = TRUE)
  expect_equal(mean(s), (1 - m$zi) * mean(exp(link$fit[, 1] + link$se.fit^2 / 2)), tolerance = 0.03)
  # new values of the random effects: as without newdata
  a <- as.matrix(simulate(m, 1000, seed = 1, newdata = d, re.form = NA))
  b <- as.matrix(simulate(m, 1000, seed = 2, re.form = NA))
  expect_equal(mean(a), mean(b), tolerance = 0.15)
  expect_equal(mean(a == 0), mean(b == 0), tolerance = 0.05)
  # gaussian: the spread of new observations, also of a new level
  g <- bfit(y ~ x + (1 | sp) + (1 | site), d)
  new <- data.frame(sp = c("t1", "new"), site = "s1", x = 0)
  expect_error(simulate(g, 2, newdata = new), "new")
  s <- as.matrix(simulate(g, 4000, seed = 1, newdata = new, allow.new.levels = TRUE))
  p <- predict(g, new, se.fit = TRUE, allow.new.levels = TRUE, nsamp = 4000)
  expect_equal(unname(apply(s, 1, sd)), unname(sqrt(p$se.fit^2 + as.numeric(g$s2resid))), tolerance = 0.06)
  expect_error(simulate(g, 2, newdata = new[1, ], re.form = ~ (1 | sp)), "NULL or NA")
})

test_that("marginaleffects: a warning for estimates with the random effects of ML fits", {
  skip_if_not_installed("marginaleffects")
  old <- options(marginaleffects_model_classes = "communityPGLMM")
  on.exit(options(old))
  d <- scaling_data(7)
  m <- qpglmm(y ~ x + (1 | sp) + (1 | site), d)
  # (and its own warning about re.form, which it does not know for this class)
  expect_warning <- function(...) suppressWarnings(testthat::expect_warning(...))
  expect_no_warning <- function(object, message) {
    seen <- character()
    withCallingHandlers(object, warning = function(w) {
      seen <<- c(seen, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
    testthat::expect_false(any(grepl(message, seen)))
  }
  msg <- "uncertainty of the fixed effects only"
  expect_warning(marginaleffects::predictions(m, newdata = d[1:3, ]), msg)
  expect_warning(marginaleffects::avg_slopes(m, variables = "x"), msg)
  expect_no_warning(marginaleffects::predictions(m, newdata = d[1:3, ], re.form = NA), message = msg)
  expect_no_warning(marginaleffects::avg_slopes(m, variables = "x", re.form = NA), message = msg)
  expect_no_warning(marginaleffects::predictions(m, newdata = d[1:3, ], vcov = FALSE), message = msg)
  expect_no_warning(marginaleffects::hypotheses(m), message = msg)
  options(marginaleffects_safe = FALSE)
  on.exit(options(marginaleffects_safe = NULL), add = TRUE)
  expect_no_warning(marginaleffects::predictions(m, newdata = d[1:3, ]), message = msg)
})
