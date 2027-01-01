# family = "ordbeta": ordered beta regression, for proportions that can be 0 or 1

ordbeta_response <- function(eta, phi, c0, c1) {
  phyr:::pglmm_family_ordbeta(is.finite(c(c0, c1)))$simulate(plogis(eta), c(phi, c0, c1), 1)
}
ordbeta_data <- function(seed = 2, nsp = 20, nsite = 15, phi = 5, c0 = -1.2, c1 = 1.8) {
  s <- sim_pglmm_data(nsp = nsp, nsite = nsite, seed = seed, sd_sp = 0.5)
  d <- s$d
  id <- function(x) match(x, unique(x))
  d$eta <- 0.2 + 0.5 * d$x + rnorm(nsp, sd = 0.6)[id(d$sp)] + rnorm(nsite, sd = 0.4)[id(d$site)]
  d$y <- ordbeta_response(d$eta, phi, c0, c1)
  list(d = d, phy = s$phy)
}

test_that("ordered beta: the density adds up to one, with the mean and variance used for the predictions", {
  for (cut in list(c(-1, 2), c(-Inf, 1), c(0.3, Inf), c(-Inf, Inf))) {
    phi <- 4
    value <- c(phi, cut)
    spec <- pglmm_family_ordbeta(is.finite(cut))
    par <- spec$disp$phi(value)
    expect_equal(spec$disp$value(par), value)
    for (eta in c(-2, 0.4, 3)) {
      dens <- Vectorize(function(y) exp(spec$laplace(y, NULL)$fam(eta, par)$logp))
      p0 <- if (is.finite(cut[1])) dens(0) else 0
      p1 <- if (is.finite(cut[2])) dens(1) else 0
      expect_equal(p0, if (is.finite(cut[1])) 1 - plogis(eta - cut[1]) else 0)
      expect_equal(p1, if (is.finite(cut[2])) plogis(eta - cut[2]) else 0)
      moment <- function(k) integrate(function(y) y^k * dens(y), 0, 1, rel.tol = 1e-8)$value + p1
      expect_equal(moment(0) + p0, 1, tolerance = 1e-5)
      at <- pglmm_ordbeta_mean(eta, value)
      expect_equal(at$mean, moment(1), tolerance = 1e-5)
      expect_equal(at$complement, 1 - at$mean, tolerance = 1e-12)
      expect_equal(pglmm_ordbeta_family(value)$variance(plogis(eta)), moment(2) - moment(1)^2, tolerance = 1e-5)
      h <- 1e-5
      mean_at <- function(e, k = c(0, 0)) pglmm_ordbeta_mean(e, value + c(0, k))$mean
      expect_equal(at$d.eta, (mean_at(eta + h) - mean_at(eta - h)) / (2 * h), tolerance = 1e-6)
      expect_equal(at$d.cut[1, 1], (mean_at(eta, c(h, 0)) - mean_at(eta, c(-h, 0))) / (2 * h), tolerance = 1e-6)
      expect_equal(at$d.cut[1, 2], (mean_at(eta, c(0, h)) - mean_at(eta, c(0, -h))) / (2 * h), tolerance = 1e-6)
    }
    # (extreme linear predictors)
    at <- pglmm_ordbeta_mean(c(-800, 800), value)
    expect_equal(at$mean, c(0, 1))
    expect_true(all(is.finite(unlist(at))))
  }
  set.seed(1)
  y <- ordbeta_response(rep(0.4, 1e5), 4, -1, 2)
  expect_equal(c(mean(y == 0), mean(y == 1), mean(y), var(y)),
               c(plogis(-1.4), plogis(-1.6), pglmm_ordbeta_mean(0.4, c(4, -1, 2))$mean,
                 pglmm_ordbeta_family(c(4, -1, 2))$variance(plogis(0.4))), tolerance = 0.02)
})

test_that("ordered beta models: methods of the fits", {
  s <- ordbeta_data()
  d <- s$d
  m <- qpglmm(y ~ x + (1 | sp__) + (1 | site), d, "ordbeta", cov_ranef = list(sp = s$phy))
  expect_equal(m$convcode, 0)
  expect_lt(m$cutzero, m$cutone)
  expect_output(print(m), "cutzero, logit scale")
  # (2 fixed effects, 3 variances, phi and 2 cutpoints)
  expect_equal(attr(logLik(m), "df"), 8)
  expect_equal(sigma(m), m$phi)
  expect_equal(family(m)$family, "ordbeta")
  value <- c(m$phi, m$cutzero, m$cutone)
  eta <- predict(m)[, 1]
  expect_equal(unname(fitted(m)), pglmm_ordbeta_mean(unname(eta), value)$mean)
  expect_equal(unname(fitted(m)), unname(predict(m, type = "response")[, 1]))
  expect_equal(unname(predict(m, type = "conditional")[, 1]), unname(plogis(eta)))
  expect_equal(unname(residuals(m, "response")), d$y - unname(fitted(m)))
  expect_equal(mean(residuals(m, "pearson")^2), 1, tolerance = 0.2)
  # the deviance residuals: the largest log density over eta, by a grid
  r <- residuals(m)
  spec <- pglmm_family_ordbeta()
  par <- spec$disp$phi(value)
  grid <- seq(-12, 12, 0.01)
  for (i in c(which(d$y == 0)[1], which(d$y == 1)[1], which(d$y > 0 & d$y < 1)[1:6])) {
    ll <- function(e) spec$laplace(d$y[i], NULL)$fam(e, par)$logp
    best <- if (d$y[i] %in% 0:1) 0 else max(vapply(grid, ll, 0))
    expect_equal(unname(r[i])^2, 2 * (best - ll(unname(eta[i]))), tolerance = 1e-3)
  }
  expect_error(residuals(m, "working"), "ordered beta")
  y.sim <- simulate(m, nsim = 200, seed = 1)
  expect_true(all(y.sim >= 0 & y.sim <= 1))
  expect_equal(unname(rowMeans(y.sim)), unname(fitted(m)), tolerance = 0.1)
  expect_equal(mean(as.matrix(y.sim) == 0), mean(d$y == 0), tolerance = 0.15)
  # weights: repeated rows
  d$k <- rep(1:2, length.out = nrow(d))
  mw <- qpglmm(y ~ x + (1 | sp) + (1 | site), d, "ordbeta", weights = k)
  mr <- qpglmm(y ~ x + (1 | sp) + (1 | site), d[rep(seq_len(nrow(d)), d$k), ], "ordbeta")
  expect_equal(mw$logLik, mr$logLik, tolerance = 1e-7)
  expect_equal(c(mw$phi, mw$cutzero, mw$cutone), c(mr$phi, mr$cutzero, mr$cutone), tolerance = 1e-4)
  # tests
  m1 <- qpglmm(y ~ x + (1 | sp) + (1 | site), d, "ordbeta")
  m0 <- qpglmm(y ~ 1 + (1 | sp) + (1 | site), d, "ordbeta")
  expect_lt(anova(m0, m1)$Pr[2], 1e-3)
  b <- pglmm_boot_LRT(m1, m0, nsim = 5, seed = 1)
  expect_equal(b$n.failed, 0)
  ci <- confint(m1)
  expect_true(all(is.finite(ci[c("(Intercept)", "x"), ])))
  # one row per species
  one <- data.frame(sp = s$phy$tip.label, x = rnorm(20))
  set.seed(5)
  one$y <- ordbeta_response(one$x, 6, -1, 1.5)
  mc <- quiet(pglmm_compare(y ~ x, data = transform(one, row.names = sp), family = "ordbeta", phy = s$phy))
  expect_true(is.finite(mc$logLik) && is.finite(mc$cutzero))
})

test_that("ordered beta models without 0, without 1, or without both", {
  s <- ordbeta_data()
  d <- s$d
  d$no1 <- ordbeta_response(d$eta, 5, -1.2, Inf)
  d$no0 <- ordbeta_response(d$eta, 5, -Inf, 1.8)
  d$inside <- ordbeta_response(d$eta, 5, -Inf, Inf)
  expect_message(m <- pglmm(no1 ~ x + (1 | sp) + (1 | site), d, "ordbeta"), "no value of 1.*cutone = Inf")
  expect_identical(m$cutone, Inf)
  expect_equal(attr(logLik(m), "df"), 6)
  expect_true(all(simulate(m, 20, seed = 1) < 1))
  p <- predict(m, type = "response", se.fit = TRUE, re.form = NA)
  expect_true(all(is.finite(p$se.fit)))
  # the mirror image of the data without 0
  d$mirror <- 1 - d$no0
  a <- qpglmm(no0 ~ x + (1 | sp) + (1 | site), d, "ordbeta")
  b <- qpglmm(mirror ~ x + (1 | sp) + (1 | site), d, "ordbeta")
  expect_equal(a$logLik, b$logLik, tolerance = 1e-8)
  expect_equal(a$cutone, -b$cutzero, tolerance = 1e-4)
  expect_equal(as.vector(a$B), -as.vector(b$B), tolerance = 1e-4)
  # neither: the beta family
  expect_message(m <- pglmm(inside ~ x + (1 | sp) + (1 | site), d, "ordbeta"), "0 or 1.*\"beta\"")
  mb <- qpglmm(inside ~ x + (1 | sp) + (1 | site), d, "beta")
  expect_equal(m$logLik, mb$logLik, tolerance = 1e-10)
  expect_equal(m$B.se, mb$B.se, tolerance = 1e-8)
  expect_equal(AIC(m), AIC(mb))
  expect_equal(fitted(m), fitted(mb), tolerance = 1e-8)
  expect_equal(residuals(m), residuals(mb), tolerance = 1e-6)

  expect_error(pglmm(I(100 * y) ~ x + (1 | sp), d, "ordbeta"), "divide percentages")
  expect_error(pglmm(I(round(y)) ~ x + (1 | sp), d, "ordbeta"), "binomial")
  expect_error(pglmm(y ~ x + (1 | sp), d, "beta"), "ordbeta")
  d$f <- ifelse(d$y == 0 & seq_len(nrow(d)) < 100, "a", "b")
  expect_error(pglmm(y ~ f + (1 | sp), d, "ordbeta"), "f = a \\(all 0\\)")
})

test_that("ordered beta models: as glmmTMB(family = ordbeta())", {
  skip_on_cran() # (compares with another package)
  skip_if_not_installed("glmmTMB")
  old <- options(marginaleffects_model_classes = "communityPGLMM")
  on.exit(options(old))
  s <- ordbeta_data(seed = 4)
  d <- s$d
  expect_identical(pglmm_family_name(glmmTMB::ordbeta()), "ordbeta")
  d$no1 <- ordbeta_response(d$eta, 5, -1.2, Inf)
  for (reml in c(FALSE, TRUE)) {
    m <- qpglmm(y ~ x + (1 | sp) + (1 | site), d, glmmTMB::ordbeta(), REML = reml)
    g <- glmmTMB::glmmTMB(y ~ x + (1 | sp) + (1 | site), d, family = glmmTMB::ordbeta(), REML = reml)
    expect_equal(m$logLik, as.numeric(logLik(g)), tolerance = 1e-7)
    expect_equal(as.vector(m$B), unname(glmmTMB::fixef(g)$cond), tolerance = 1e-4)
    expect_equal(as.vector(m$B.se), unname(sqrt(diag(vcov(g)$cond))), tolerance = 1e-3)
    expect_equal(AIC(m), AIC(g), tolerance = 1e-7)
    expect_equal(c(m$phi, plogis(c(m$cutzero, m$cutone))), unname(c(sigma(g), glmmTMB::family_params(g))), tolerance = 1e-4)
    if (reml) next
    # the standard errors of the mean, with those of the cutpoints: by the delta method from
    # the joint covariance matrix of glmmTMB
    V <- g$sdr$cov.fixed
    keep <- which(rownames(V) %in% c("beta", "psi"))
    est <- g$sdr$par.fixed[keep]
    mean_at <- function(p, x) pglmm_ordbeta_mean(p[1] + p[2] * x, c(1, p[3], p[4]))$mean
    nd <- data.frame(x = c(-2, 0, 1.5))
    p <- predict(m, nd, re.form = NA, type = "response", se.fit = TRUE, interval = "confidence")
    se <- vapply(nd$x, function(x) {
      grad <- vapply(1:4, function(k) {
        h <- replace(numeric(4), k, 1e-5)
        (mean_at(est + h, x) - mean_at(est - h, x)) / 2e-5
      }, 0)
      sqrt(drop(grad %*% V[keep, keep] %*% grad))
    }, 0)
    expect_equal(unname(p$se.fit), se, tolerance = 1e-3)
    expect_true(all(p$fit[, "lower"] < p$fit[, "Y_hat"] & p$fit[, "upper"] > p$fit[, "Y_hat"]))
    skip_if_not_installed("marginaleffects")
    e <- as.data.frame(marginaleffects::predictions(m, newdata = transform(d[1:3, ], x = nd$x), re.form = NA))
    expect_equal(e$estimate, unname(p$fit[, "Y_hat"]), tolerance = 1e-6)
    expect_equal(e$std.error, se, tolerance = 1e-3)
  }
  # (glmmTMB counts the infinite cutpoint as a parameter)
  m <- qpglmm(no1 ~ x + (1 | sp) + (1 | site), d, "ordbeta")
  g <- glmmTMB::glmmTMB(no1 ~ x + (1 | sp) + (1 | site), d, family = glmmTMB::ordbeta())
  expect_equal(m$logLik, as.numeric(logLik(g)), tolerance = 1e-6)
  # with a phylogeny
  C <- ape::vcv(s$phy, corr = TRUE)
  d$spf <- factor(d$sp, levels = s$phy$tip.label)
  d$g <- factor(1)
  m <- qpglmm(y ~ x + (1 | sp__) + (1 | site), d, "ordbeta", cov_ranef = list(sp = s$phy))
  g <- glmmTMB::glmmTMB(y ~ x + (1 | spf) + propto(0 + spf | g, C) + (1 | site), d, family = glmmTMB::ordbeta())
  expect_equal(m$logLik, as.numeric(logLik(g)), tolerance = 1e-6)
})

test_that("beta and ordered beta: a warning when the values between 0 and 1 are fitted exactly", {
  set.seed(1)
  d <- data.frame(g = rep(letters[1:4], each = 10), y = rep(0:1, 20))
  d$y[c(3, 14, 25, 36)] <- c(0.2, 0.35, 0.5, 0.7)
  w <- character()
  m <- withCallingHandlers(suppressMessages(pglmm(y ~ g + (1 | obs), transform(d, obs = seq_len(40)), "ordbeta")),
                           warning = function(e) {
                             w <<- c(w, conditionMessage(e))
                             invokeRestart("muffleWarning")
                           })
  expect_true(any(grepl("fits the 4 values between 0 and 1 almost exactly", w)))
  expect_gt(m$phi, 1e6)
})

test_that("the mean of ordered beta models and its intervals far from zero", {
  value <- c(8, -2, 2)
  eta <- c(-3, 0, 1, 4)
  a <- pglmm_ordbeta_mean(eta, value)
  b <- pglmm_ordbeta_logit_mean(eta, value)
  expect_equal(b$logit, log(a$mean) - log(a$complement))
  expect_equal(b$d.eta, a$d.eta / (a$mean * a$complement))
  expect_equal(b$d.cut, a$d.cut / (a$mean * a$complement), ignore_attr = TRUE)
  d <- ordbeta_data()$d
  m <- qpglmm(y ~ x + (1 | sp) + (1 | site), d, family = "ordbeta")
  nd <- data.frame(x = c(-2000, -100, -80, 0, 80, 100, 2000))
  p <- predict(m, nd, re.form = NA, type = "response", se.fit = TRUE, interval = "confidence")
  p$fit <- as.data.frame(p$fit)
  expect_true(all(is.finite(unlist(p$fit))))
  expect_true(all(p$fit$lower <= p$fit$Y_hat & p$fit$Y_hat <= p$fit$upper))
  expect_true(all(diff(p$fit$Y_hat) >= 0))
  expect_lt(p$fit$Y_hat[2], p$fit$Y_hat[3])
  expect_equal(as.vector(predict(m, nd, re.form = NA, type = "response")[, 1]), p$fit$Y_hat)
  # one infinite cutpoint, or both (the beta distribution)
  for (cuts in list(c(-Inf, 2), c(-2, Inf), c(-Inf, Inf))) {
    a <- pglmm_ordbeta_mean(eta, c(8, cuts))
    b <- pglmm_ordbeta_logit_mean(eta, c(8, cuts))
    expect_equal(b$logit, log(a$mean) - log(a$complement))
    expect_equal(b$d.eta, a$d.eta / (a$mean * a$complement))
    expect_true(all(is.finite(pglmm_ordbeta_logit_mean(c(-2000, 2000), c(8, cuts))$logit)))
  }
})

test_that("deviance residuals of ordered beta models: positive if a larger eta has a larger density", {
  value <- c(4, -1, 1.5)
  fam <- pglmm_family_ordbeta()$glm.family(value)
  y <- c(0, 1, 0.05, 0.3, 0.6, 0.95)
  spec <- pglmm_family_ordbeta()
  par <- spec$disp$phi(value)
  for (eta in c(-2, -0.5, 0.4, 2)) {
    mu <- rep(plogis(eta), length(y))
    mean.y <- rep(pglmm_ordbeta_mean(eta, value)$mean, length(y))
    score <- spec$laplace(y, NULL)$fam(rep(eta, length(y)), par)$g
    expect_equal(pglmm_dev_above(fam, y, mu, FALSE, mean.y), as.vector(score > 0))
  }
})
