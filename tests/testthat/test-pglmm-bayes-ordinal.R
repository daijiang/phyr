# The families "ordinal", "tweedie" and "hurdle.Gamma" with bayes = TRUE, against bayes = FALSE

new_family_data <- function(nsp = 20, nsite = 15, seed = 5) {
  s <- sim_pglmm_data(nsp = nsp, nsite = nsite, seed = seed, sd_sp = 0.5, sd_phy = 0.7)
  n <- nrow(s$d)
  eta <- 0.3 + 0.5 * s$d$x + rnorm(nsp, sd = 0.7)[match(s$d$sp, unique(s$d$sp))]
  s$d$z <- rnorm(n)
  s$d$w <- rep(1:2, length.out = n)
  s$d$ordinal <- 1 + findInterval(eta + rlogis(n), c(0, 1, 2.2))
  s$d$two <- 1 + (s$d$ordinal > 2)
  s$d$many <- 1 + findInterval(eta + rlogis(n), c(-2.5, -1.8, -1.1, -0.5, 0, 0.5, 0.9, 1.3, 1.8, 2.3, 3))
  s$d$tweedie <- pglmm_family_tweedie()$simulate(exp(eta), c(1.4, 1.6), 1)
  s$d$hurdle.Gamma <- rgamma(n, 2, 2 / exp(eta)) * rbinom(n, 1, plogis(0.6 - 0.8 * s$d$z))
  s
}

# the estimates of bayes = TRUE are within a part of the standard errors of those of maximum likelihood
expect_close_fits <- function(b, ml, info) {
  expect_lt(max(abs(as.vector(b$B) - as.vector(ml$B)) / as.vector(ml$B.se)), 0.25, label = info)
  expect_equal(as.vector(b$B.se), as.vector(ml$B.se), tolerance = 0.2, info = info)
  for (name in c("phi", "power", "shape", "zi.coef", "cutpoints")) {
    if (!is.null(ml[[name]])) expect_equal(b[[name]], ml[[name]], tolerance = 0.05, ignore_attr = TRUE, info = paste(info, name))
  }
  expect_gt(cor(fitted(b), fitted(ml)), 0.995)
  expect_equal(df.residual(b), df.residual(ml), info = info)
}

test_that("ordinal models with bayes = TRUE: 2, 4 and 12 categories", {
  skip_long_on_cran()
  skip_if_no_inla()
  s <- new_family_data()
  for (y in c("two", "ordinal", "many")) {
    fm <- as.formula(paste(y, "~ x + (1 | sp)"))
    ml <- qpglmm(fm, s$d, "ordinal")
    b <- fit_bayes(fm, s, family = "ordinal", calc.WAIC = TRUE)
    expect_close_fits(b, ml, y)
    expect_equal(length(b$cutpoints), length(unique(s$d[[y]])) - 1)
    expect_true(is.finite(b$WAIC) && is.finite(b$DIC))
  }
  # (the WAIC of two categories is that of the binomial model)
  b <- fit_bayes(two ~ x + (1 | sp), s, family = "ordinal", calc.WAIC = TRUE)
  b2 <- fit_bayes(I(two - 1) ~ x + (1 | sp), s, family = "binomial", calc.WAIC = TRUE)
  expect_equal(c(b$WAIC, b$DIC, b$logLik), c(b2$WAIC, b2$DIC, b2$logLik), tolerance = 1e-4)
})

test_that("ordinal models with bayes = TRUE: what is computed from the fit", {
  skip_long_on_cran()
  skip_if_no_inla()
  s <- new_family_data()
  d <- s$d
  fm <- ordinal ~ x + (1 | sp__) + (1 | site)
  ml <- qpglmm(fm, d, "ordinal", cov_ranef = list(sp = s$phy))
  b <- fit_bayes(fm, s, family = "ordinal")
  expect_equal(unname(b$cutpoints), unname(ml$cutpoints), tolerance = 0.03)
  se <- unname(sqrt(diag(ml$cut.cov)))
  expect_equal((b$cutpoints.ci[-1, 2] - b$cutpoints.ci[-1, 1]) / 3.92, se, tolerance = 0.1)
  expect_output(print(b), "Cutpoints.*lower.CI.*2\\|3")
  set.seed(1)
  draws <- pglmm_posterior_draws(b, 4000)
  expect_named(draws, c("(Intercept)", "x", "1|sp", "1|sp__", "1|site", "2|3", "3|4"))
  expect_equal(c(mean(draws$`2|3`), mean(draws$`3|4`)), unname(b$cutpoints[-1]), tolerance = 0.03)
  expect_true(all(draws$`2|3` < draws$`3|4`))

  P <- predict(b, type = "prob")
  expect_equal(unname(rowSums(P)), rep(1, nrow(d)))
  expect_equal(as.vector(P %*% 1:4), unname(fitted(b)), tolerance = 1e-8)
  expect_lt(max(abs(P - predict(ml, type = "prob"))), 0.1)
  nd <- data.frame(x = c(-1, 0, 1))
  pb <- predict(b, nd, re.form = NA, type = "prob", se.fit = TRUE, interval = "confidence")
  pm <- predict(ml, nd, re.form = NA, type = "prob", se.fit = TRUE)
  expect_equal(pb$fit, pm$fit, tolerance = 0.06)
  expect_true(all(pb$lower < pb$fit & pb$fit < pb$upper))
  for (full in c(FALSE, TRUE)) {
    y <- as.matrix(simulate(b, 100, seed = 1, full = full))
    expect_equal(tabulate(y, 4) / length(y), tabulate(d$ordinal, 4) / nrow(d), tolerance = 0.06)
  }
  expect_true(all(is.finite(residuals(b))))

  # the cutpoints do not depend on the types of random terms and on the code
  dense <- fit_bayes(fm, s, family = "ordinal", sparse = FALSE)
  expect_equal(c(dense$B, dense$cutpoints), c(b$B, b$cutpoints), tolerance = 0.03, ignore_attr = TRUE)
  flow <- fit_bayes(fm, s, family = "ordinal", sparse_method = "flow")
  expect_equal(c(flow$B, flow$cutpoints), c(b$B, b$cutpoints), tolerance = 0.03, ignore_attr = TRUE)
  skip_if_no_rgeneric()
  correlated <- fit_bayes(ordinal ~ x + (1 + x | sp), s, family = "ordinal")
  ml <- qpglmm(ordinal ~ x + (1 + x | sp), d, "ordinal")
  expect_equal(unname(correlated$cutpoints), unname(ml$cutpoints), tolerance = 0.03)
})

test_that("Tweedie and hurdle Gamma models with bayes = TRUE", {
  skip_long_on_cran()
  skip_if_no_inla()
  s <- new_family_data()
  d <- s$d
  for (family in c("tweedie", "hurdle.Gamma", "ziformula")) {
    name <- if (family == "ziformula") "hurdle.Gamma" else family
    fm <- as.formula(paste(name, "~ x + (1 | sp)"))
    zi <- if (family == "ziformula") ~z
    ml <- qpglmm(fm, d, name, ziformula = zi)
    b <- fit_bayes(fm, s, family = name, ziformula = zi, calc.WAIC = TRUE)
    expect_close_fits(b, ml, family)
    expect_true(is.finite(b$WAIC) && is.finite(b$DIC) && is.finite(b$logLik))
    draws <- pglmm_posterior_draws(b, 2000)
    expect_true(all(c("(Intercept)", "x", "1|sp", switch(family, tweedie = c("phi", "power"), hurdle.Gamma = c("shape", "zi"),
                                                       ziformula = c("shape", "zi~(Intercept)", "zi~z"))) %in% names(draws)))
    nd <- data.frame(x = 0:1, z = 1)
    pb <- predict(b, nd, re.form = NA, type = "response", se.fit = TRUE, interval = "confidence")
    pm <- predict(ml, nd, re.form = NA, type = "response", se.fit = TRUE)
    expect_equal(pb$fit[, 1], pm$fit[, 1], tolerance = 0.08, ignore_attr = TRUE)
    expect_true(all(pb$fit[, 2] < pb$fit[, 1] & pb$fit[, 1] < pb$fit[, 3]))
    y <- as.matrix(simulate(b, 100, seed = 1))
    expect_equal(mean(y == 0), mean(d[[name]] == 0), tolerance = 0.1, info = family)
    # prior weights
    mlw <- qpglmm(fm, d, name, ziformula = zi, weights = w)
    bw <- fit_bayes(fm, s, family = name, ziformula = zi, weights = w)
    expect_close_fits(bw, mlw, paste(family, "weights"))
  }
  # credible intervals of the probability of zero, and of the coefficients of its covariates
  b0 <- fit_bayes(hurdle.Gamma ~ x + (1 | sp), s, family = "hurdle.Gamma")
  expect_true(b0$zi.ci[1, 1] < b0$zi && b0$zi < b0$zi.ci[1, 2])
  ci <- confint(b, parm = "zi", level = 0.8)
  expect_true(all(ci[, 1] < b$zi.coef & b$zi.coef < ci[, 2]))
  # the dispersion of a Tweedie model with a large phi: INLA's priors are not used
  d$large <- pglmm_family_tweedie()$simulate(50 * exp(0.5 * d$x), c(20, 1.6), 1)
  ml <- qpglmm(large ~ x + (1 | sp), d, "tweedie")
  b <- fit_bayes(large ~ x + (1 | sp), list(d = d, phy = s$phy), family = "tweedie")
  expect_equal(c(b$phi, b$power), c(ml$phi, ml$power), tolerance = 0.05, ignore_attr = TRUE)
  # a prior given in bayes_options is used
  tight <- fit_bayes(tweedie ~ x + (1 | sp), s, family = "tweedie", bayes_options = list(
    num.threads = "1:1", control.family = list(hyper = list(p = list(prior = "normal", param = c(0, 1e5))))))
  expect_equal(tight$power, 1.5, tolerance = 0.01, ignore_attr = TRUE)
  for (hyper in list(list(p = list(prior = "loggamma", param = c(1, 1))), list(other = list(fixed = TRUE)))) {
    expect_error(fit_bayes(tweedie ~ x + (1 | sp), s, family = "tweedie", bayes_options = list(control.family = list(hyper = hyper))),
                 "only be normal|Unknown hyperparameter")
  }
})

test_that("Tweedie models with bayes = TRUE: the intervals of the variances and of phi and the power", {
  skip_long_on_cran()
  skip_if_no_inla()
  # (with phi and the power free in INLA, the standard deviation of the log precision was 0.065, and with
  # many groups, the estimate far from the mode)
  set.seed(1)
  n <- 15000
  d <- data.frame(g = factor(rep(1:30, n / 30)), x = rnorm(n))
  d$y <- pglmm_family_tweedie()$simulate(exp(0.2 + 0.4 * d$x + rnorm(30, 0, 0.4)[d$g]), c(1.5, 1.5), 1)
  b <- quiet(pglmm(y ~ x + (1 | g), d, "tweedie", bayes = TRUE, posterior.sample = FALSE, bayes_options = list(num.threads = "1:1")))
  ml <- qpglmm(y ~ x + (1 | g), d, "tweedie")
  expect_equal(b$inla.model$internal.summary.hyperpar$sd, sqrt(2 / 29), tolerance = 0.1)
  expect_equal(b$B.se[1:2], ml$B.se[1:2], tolerance = 0.1, ignore_attr = TRUE)
  # with the parameters of correlated, temporal and spatial terms too
  s <- new_family_data()
  s$d$year <- as.integer(sub("s", "", s$d$site))
  temporal <- quiet(pglmm(tweedie ~ x + (1 | sp) + (1 | year__), s$d, "tweedie", cov_ranef = list(year = pglmm_ar1()),
                          bayes = TRUE, bayes_options = list(num.threads = "1:1")))
  expect_true(all(c("phi", "power") %in% names(pglmm_posterior_draws(temporal, 10))))
  expect_gt(temporal$power, 1)
  # as the intervals of glmmTMB (log(phi) and logit(power - 1))
  skip_if_not_installed("glmmTMB")
  g <- glmmTMB::glmmTMB(y ~ x + (1 | g), d, family = glmmTMB::tweedie())
  ci <- confint(g, parm = "sigma", full = TRUE)
  expect_equal(unname(unlist(b$phi.ci)), unname(ci[1, 1:2]), tolerance = 1e-3)
  power <- 1 + plogis(qlogis(b$power - 1) + c(-1.96, 1.96) * sqrt(vcov(g, full = TRUE)["Tweedie power", "Tweedie power"]))
  expect_equal(unname(unlist(b$power.ci)), unname(power), tolerance = 1e-3)
})

test_that("ordinal models with bayes = TRUE: the same intervals with sparse = FALSE and TRUE", {
  skip_if_no_inla()
  set.seed(56)
  n <- 300
  d <- data.frame(g = factor(rep(1:30, each = 10)), x = rnorm(n))
  u <- rnorm(30)[d$g]
  d$o <- rnorm(n, sd = 2)
  d$y <- 1 + findInterval(d$x + u + d$o + rlogis(n), c(-1, 0, 2))
  for (k in c(4, 2)) {
    d$y <- pmin(d$y, k)
    fits <- lapply(c(dense = FALSE, sparse = TRUE), function(sparse) {
      quiet(pglmm(y ~ x + offset(o) + (1 | g), d, "ordinal", sparse = sparse, bayes = TRUE, calc.WAIC = k == 4, calc.DIC = FALSE,
                  bayes_options = list(num.threads = "1:1")))
    })
    expect_equal(fits$dense$cutpoints.ci, fits$sparse$cutpoints.ci, tolerance = 1e-3)
    expect_equal(fits$dense$WAIC, fits$sparse$WAIC, tolerance = 1e-3)
    intervals <- lapply(fits, function(m) {
      set.seed(1)
      predict(m, type = "prob", interval = "confidence", se.fit = TRUE, nsamp = 500)
    })
    # (the cutpoints had the wrong draws with sparse = FALSE, and the bounds differed by up to 0.33)
    for (what in names(intervals$dense)) expect_lt(max(abs(intervals$dense[[what]] - intervals$sparse[[what]])), 0.01)
    expect_lt(mean(intervals$dense$fit < intervals$dense$lower | intervals$dense$fit > intervals$dense$upper), 0.01)
    expect_equal(ranef(fits$dense)[[1]]$estimate, ranef(fits$sparse)[[1]]$estimate, tolerance = 1e-3)
    new <- lapply(fits, predict, newdata = d[1:5, ], type = "prob")
    expect_equal(new$dense, new$sparse, tolerance = 1e-3)
  }
})

test_that("ordinal models with bayes = TRUE: the cutpoints of a rare category, DIC and WAIC", {
  skip_if_no_inla()
  set.seed(2)
  n <- 300
  d <- data.frame(g = factor(rep(1:30, each = 10)), x = rnorm(n))
  d$y <- 1 + findInterval(d$x + rnorm(30)[d$g] + rlogis(n), c(-1, 1, 2))
  d$y[d$y == 2] <- 3
  d$y[1] <- 2
  b <- quiet(pglmm(y ~ x + (1 | g), d, "ordinal", bayes = TRUE, bayes_options = list(num.threads = "1:1")))
  draws <- pglmm_posterior_draws(b, 20000)
  # (the lower limit of the second one was negative)
  expect_true(all(b$cutpoints.ci[-1, 1] > 0))
  for (k in 2:3) {
    x <- draws[[names(b$cutpoints)[k]]]
    expect_equal(unname(unlist(b$cutpoints.ci[k, ])), unname(quantile(x, c(0.025, 0.975))), tolerance = 0.07)
    expect_equal(unname(b$cutpoints[k]), mean(x), tolerance = 0.03)
  }
  # the log densities, and the DIC and the WAIC from draws in batches
  cuts <- cbind(c(0, 0.3, 2), c(0, 1e-9, 1))
  eta <- cbind(rnorm(n), rnorm(n))
  p <- sapply(1:2, function(j) log(pglmm_ordinal_prob(eta[, j], cuts[, j])[cbind(1:n, d$y)]))
  expect_equal(pglmm_ordinal_log_density(d$y, eta, cuts), p, tolerance = 1e-6, ignore_attr = TRUE)
  ic <- lapply(c(Inf, 5e5), function(size) pglmm_bayes_ordinal_ic(b$inla.model, b$cut.setup, d$y, NULL, max.size = size))
  expect_equal(ic[[1]]$WAIC, b$WAIC)
  expect_equal(ic[[2]], ic[[1]], tolerance = 2e-3)
  expect_equal(ic[[1]]$DIC, b$DIC, tolerance = 5e-3)
})

test_that("Tweedie models with bayes = TRUE: DIC and WAIC", {
  skip_if_no_inla()
  set.seed(15)
  n <- 160
  d <- data.frame(g = factor(rep(1:20, each = 8)), x = rnorm(n))
  mu <- exp(0.4 * d$x + 0.5 * rnorm(20)[d$g])
  d$y <- rgamma(n, rpois(n, 2 * sqrt(mu)), scale = sqrt(mu) / 2)
  fit <- function(hyper) {
    quiet(pglmm(y ~ x + (1 | g), d, "tweedie", bayes = TRUE, bayes_options = c(list(num.threads = "1:1"), if (!is.null(hyper)) {
      list(control.family = list(hyper = list(p = hyper, dispersion = hyper)))
    })))
  }
  fixed <- fit(list(fixed = TRUE, initial = 0))
  tight <- fit(list(prior = "normal", param = c(0, 1e12)))
  # (they differed by 4)
  expect_equal(c(tight$DIC, tight$WAIC), c(fixed$DIC, fixed$WAIC), tolerance = 2e-4)
  # from draws of all the parameters
  b <- fit(NULL)
  set.seed(1)
  k <- 3000
  eta <- pglmm_bayes_posterior_draws(b$inla.model, k, if (pglmm_bayes_has_A(b)) "APredictor" else "Predictor")$latent[1:n, ]
  disp <- pglmm_bayes_tweedie_draws(b$inla.model, k)
  logp <- vapply(seq_len(k), function(j) {
    p <- disp$power[j]
    mean <- exp(eta[, j])
    saturated <- ifelse(d$y > 0, 0, NA)
    saturated[d$y > 0] <- tweedie_saturated_cpp(d$y[d$y > 0], log(disp$phi[j]), qlogis(p - 1))[, 1]
    ifelse(d$y > 0, saturated - mean^(2 - p) * pglmm_tweedie_half_dev(log(d$y / mean), p - 1, 2 - p) / disp$phi[j],
           -mean^(2 - p) / (disp$phi[j] * (2 - p)))
  }, numeric(n))
  waic <- -2 * sum(log(rowMeans(exp(logp))) - apply(logp, 1, var))
  # (1.1; 0.3 for 600 observations)
  expect_lt(abs(b$WAIC - waic), 1.5)
  # at a limit of the power
  set.seed(1)
  d <- data.frame(g = factor(rep(1:20, length.out = 200)), x = rnorm(200))
  mu <- exp(0.3 + 0.4 * d$x + rnorm(20, sd = 0.5)[d$g])
  d$y <- rgamma(200, 3, rate = 3 / mu)
  expect_error(fit(NULL), "at 2, the limit of its range")
})

test_that("the sums of the DIC and WAIC of ordinal models are those of the log densities", {
  set.seed(1)
  n <- 30
  k <- 50
  y <- rep(1:4, length.out = n)
  latent <- rbind(matrix(rnorm(n * k, 0, 3), n), 0) # (other values can follow those of the observations)
  latent[1:4, ] <- latent[1:4, ] * 300
  cuts <- rbind(0, 1 + runif(k), 3 + runif(k))
  w <- rep(1:2, length.out = n)
  sums <- cbind(rep(-Inf, n), 0, 0, 0)
  for (at in list(1:20, 21:k)) {
    sums <- ordinal_density_sums_cpp(sums, at[1] - 1, latent[, at, drop = FALSE], cuts[, at, drop = FALSE], y, w)
  }
  logp <- pglmm_ordinal_log_density(y, latent[1:n, ], cuts) * w
  largest <- apply(logp, 1, max)
  expect_equal(sums, unname(cbind(largest, rowSums(exp(logp - largest)), rowMeans(logp), rowSums((logp - rowMeans(logp))^2))))
  expect_error(ordinal_density_sums_cpp(sums, 0, latent, cuts, rep(5L, n), w), "out of range")
})
