# family = "ordbeta" (ordered beta regression) with bayes = TRUE

ordbeta_bayes_data <- function(c0 = -1.2, c1 = 1.8, seed = 3) {
  s <- sim_bayes_data(nsp = 30, nsite = 12, seed = seed)
  set.seed(seed)
  eta <- 0.2 + 0.5 * s$d$x + rnorm(30, sd = 0.7)[match(s$d$sp, s$phy$tip.label)]
  s$d$y <- phyr:::pglmm_family_ordbeta(is.finite(c(c0, c1)))$simulate(plogis(eta), c(5, c0, c1), 1)
  s
}

test_that("the likelihood obeta of INLA is that of ordbeta, with cutpoints loc - width and loc + width", {
  skip_if_no_inla()
  y <- c(0, 0, 1, 0.3, 0.6, 0.95)
  eta <- c(-1, 0.5, 1, 0, 0.3, 2)
  spec <- pglmm_family_ordbeta()
  fixed <- function(x) list(initial = x, fixed = TRUE)
  for (p in list(c(-1, 3), c(0.5, 0.7))) {
    fit <- INLA::inla(y ~ -1 + offset(eta) + z, data = list(y = y, eta = eta, z = rep(1, 6)), family = "obeta",
                      control.fixed = list(mean = 0, prec = 1e10), num.threads = "1:1",
                      control.family = list(hyper = list(phi = fixed(log(5)), loc = fixed(p[1]), width = fixed(log(p[2])))))
    par <- spec$disp$phi(c(5, p[1] - p[2], p[1] + p[2]))
    expect_equal(fit$mlik[[1]], sum(spec$laplace(y, NULL)$fam(eta, par)$logp), tolerance = 1e-5)
  }
})

test_that("ordbeta with bayes = TRUE: the estimates of bayes = FALSE, and what is computed from the fit", {
  skip_if_no_inla()
  s <- ordbeta_bayes_data()
  d <- s$d
  fm <- y ~ x + (1 | sp__)
  ml <- qpglmm(fm, d, "ordbeta", cov_ranef = list(sp = s$phy))
  b <- fit_bayes(fm, s, family = "ordbeta")
  expect_identical(b$family, "ordbeta")
  expect_lt(max(abs(b$B - ml$B[, 1]) / ml$B.se), 0.25)
  expect_equal(b$phi, ml$phi, tolerance = 0.05)
  se <- sqrt(diag(ml$cut.cov))
  for (j in 1:2) {
    nm <- c("cutzero", "cutone")[j]
    ci <- b[[paste0(nm, ".ci")]]
    expect_lt(abs(b[[nm]] - ml[[nm]]) / se[j], 0.25, label = nm)
    expect_equal((ci[1, 2] - ci[1, 1]) / 3.92, se[[j]], tolerance = 0.1)
  }
  expect_equal(df.residual(b), df.residual(ml))
  expect_output(print(b), "cutzero.*lower.CI.*cutone.*lower.CI")

  # credible intervals of the other parameters, and draws of all of them
  expect_equal(unname(confint(b, level = 0.95)["1|sp__", ]), unname(unlist(b$s2r.ci[2, ])), tolerance = 0.01)
  set.seed(1)
  draws <- pglmm_posterior_draws(b, 4000)
  expect_named(draws, c("(Intercept)", "x", "1|sp", "1|sp__", "phi", "cutzero", "cutone"))
  expect_true(all(draws$cutzero < draws$cutone))
  expect_equal(median(draws$cutzero), b$cutzero, tolerance = 0.02)
  expect_equal(median(draws$cutone), b$cutone, tolerance = 0.02)
  expect_equal(sd(draws$cutone), se[[2]], tolerance = 0.15)

  # means of the response, with the values of 0 and 1
  expect_lt(max(abs(fitted(b) - fitted(ml))), 0.03)
  expect_equal(unname(fitted(b)), unname(predict(b, type = "response")[, 1]), tolerance = 1e-6)
  nd <- data.frame(x = c(-1, 0, 1))
  pb <- predict(b, nd, re.form = NA, type = "response", se.fit = TRUE, interval = "confidence")
  pm <- predict(ml, nd, re.form = NA, type = "response", se.fit = TRUE)
  expect_equal(as.vector(as.matrix(pb$fit)[, 1]), as.vector(as.matrix(pm$fit)[, 1]), tolerance = 0.05)
  expect_true(all(pb$fit[, 2] < pb$fit[, 1] & pb$fit[, 1] < pb$fit[, 3]))
  expect_true(all(is.finite(predict(b, d[1:3, ], type = "response", se.fit = TRUE)$se.fit)))
  for (full in c(FALSE, TRUE)) {
    y <- as.matrix(simulate(b, 100, seed = 1, full = full))
    expect_equal(mean(y == 0), mean(d$y == 0), tolerance = 0.15)
    expect_equal(mean(y == 1), mean(d$y == 1), tolerance = 0.2)
  }
  expect_true(all(is.finite(residuals(b))))

  # the dense code, starting values from maximum likelihood, and weights
  dense <- fit_bayes(fm, s, family = "ordbeta", sparse = FALSE, ML.init = TRUE)
  expect_equal(dense$B, b$B, tolerance = 0.05)
  expect_equal(c(dense$phi, dense$cutzero, dense$cutone), c(b$phi, b$cutzero, b$cutone), tolerance = 0.05)
  w <- rep(1:2, length.out = nrow(d))
  mlw <- qpglmm(fm, d, "ordbeta", cov_ranef = list(sp = s$phy), weights = w)
  bw <- fit_bayes(fm, s, family = "ordbeta", weights = w)
  expect_equal(c(bw$phi, bw$cutzero, bw$cutone), c(mlw$phi, mlw$cutzero, mlw$cutone), tolerance = 0.05)
  # a prior given in bayes_options is used
  tight <- fit_bayes(fm, s, family = "ordbeta", bayes_options = list(
    num.threads = "1:1", control.family = list(hyper = list(loc = list(prior = "normal", param = c(3, 1e4))))))
  expect_equal((tight$cutzero + tight$cutone) / 2, 3, tolerance = 0.05)
})

test_that("ordbeta with bayes = TRUE, without any 0, any 1, or both", {
  skip_if_no_inla()
  for (cut in list(c(-Inf, 1.5), c(-1.5, Inf), c(-Inf, Inf))) {
    s <- ordbeta_bayes_data(cut[1], cut[2])
    expect_message(b <- fit_bayes(y ~ x + (1 | sp), s, family = "ordbeta"), "has no value of")
    ml <- qpglmm(y ~ x + (1 | sp), s$d, "ordbeta")
    value <- function(m) c(m$cutzero, m$cutone)
    expect_identical(is.finite(value(b)), is.finite(cut))
    k <- is.finite(cut)
    if (any(k)) expect_lt(abs(value(b)[k] - value(ml)[k]) / sqrt(ml$cut.cov[[1]]), 0.3)
    expect_lt(max(abs(b$B - ml$B[, 1]) / ml$B.se), 0.3)
    expect_equal(b$phi, ml$phi, tolerance = 0.05)
    expect_equal(df.residual(b), df.residual(ml))
    expect_named(pglmm_posterior_draws(b, 10), c("(Intercept)", "x", "1|sp", "phi", c("cutzero", "cutone")[k]))
    y <- as.matrix(simulate(b, 20, seed = 1))
    expect_identical(c(any(y == 0), any(y == 1)), k)
    p <- predict(b, data.frame(x = 0:1), re.form = NA, type = "response", se.fit = TRUE)
    expect_true(all(is.finite(p$se.fit)))
  }
  s$d$y[3] <- 1.2
  expect_error(suppressMessages(fit_bayes(y ~ x + (1 | sp), s, family = "ordbeta")), "between 0 and 1|\\[0, 1\\]")
})

test_that("ordbeta with bayes = TRUE: marginaleffects gives about the results of bayes = FALSE", {
  skip_if_no_inla()
  skip_if_not_installed("marginaleffects")
  skip_if_not_installed("collapse")
  old.options <- options(marginaleffects_model_classes = "communityPGLMM")
  on.exit(options(old.options))
  s <- ordbeta_bayes_data()
  b <- fit_bayes(y ~ x + (1 | sp), s, family = "ordbeta")
  ml <- qpglmm(y ~ x + (1 | sp), s$d, "ordbeta")
  # (marginaleffects warns that it does not know re.form)
  slope <- function(m) suppressWarnings(as.data.frame(marginaleffects::avg_slopes(m, variables = "x", re.form = NA)))
  sb <- slope(b)
  sm <- slope(ml)
  se <- (sm$conf.high - sm$conf.low) / 3.92
  expect_lt(abs(sb$estimate - sm$estimate) / se, 0.4)
  expect_equal(sb$conf.high - sb$conf.low, sm$conf.high - sm$conf.low, tolerance = 0.2)
  # the mean of the response, with its values of 0 and 1
  nd <- data.frame(x = c(-1, 1), sp = s$d$sp[1])
  pr <- suppressWarnings(as.data.frame(marginaleffects::predictions(b, newdata = nd, re.form = NA)))
  expect_equal(pr$estimate, unname(predict(b, nd, re.form = NA, type = "response")[, 1]), tolerance = 0.03)
})

test_that("ordbeta with bayes = TRUE starts from the maximum likelihood fit, with the same results", {
  skip_if_no_inla()
  s <- ordbeta_bayes_data()
  fits <- list(default = fit_bayes(y ~ x + (1 | sp), s, family = "ordbeta"),
               no.init = fit_bayes(y ~ x + (1 | sp), s, family = "ordbeta", ML.init = FALSE))
  par <- lapply(fits, function(m) c(m$B, m$phi, m$cutzero, m$cutone, m$ss))
  expect_equal(par$default, par$no.init, tolerance = 0.02)
  expect_equal(fits$default$logLik, fits$no.init$logLik, tolerance = 1e-3)
  evaluations <- vapply(fits, function(m) as.numeric(m$inla.model$misc$nfunc), 0)
  expect_lt(evaluations[["default"]], evaluations[["no.init"]])

  # few data, with a variance of about 0 by maximum likelihood: INLA started from it gave
  # standard deviations of 2 to 5
  set.seed(5001)
  phy <- ape::rcoal(12)
  d <- expand.grid(sp = 1:12, site = 1:8)
  d$x <- rnorm(96)
  eta <- 0.2 + 0.4 * d$x + rnorm(12, 0, 0.5)[d$sp] + rnorm(8, 0, 0.4)[d$site]
  d$y <- phyr:::pglmm_family_ordbeta()$simulate(plogis(eta), c(6, -4, -2), 1)
  d$sp <- paste0("sp", d$sp)
  d$site <- paste0("s", d$site)
  few <- quiet(pglmm(y ~ x + (1 | sp) + (1 | site), d, "ordbeta", bayes = TRUE,
                     bayes_options = list(num.threads = "1:1")))
  expect_true(all(few$ss < 1.5))
})
