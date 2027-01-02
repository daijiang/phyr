# family = "tweedie" and family = "hurdle.Gamma": zeros and positive continuous values

biomass_data <- function(seed = 2, nsp = 20, nsite = 15) {
  s <- sim_pglmm_data(nsp = nsp, nsite = nsite, seed = seed, sd_sp = 0.5)
  d <- s$d
  n <- nrow(d)
  id <- function(x) match(x, unique(x))
  mu <- exp(0.4 + 0.5 * d$x + rnorm(nsp, sd = 0.6)[id(d$sp)] + rnorm(nsite, sd = 0.4)[id(d$site)])
  d$z <- rnorm(n)
  d$tw <- pglmm_family_tweedie()$simulate(mu, c(1.4, 1.6), 1)
  d$hg <- rgamma(n, 2, 2 / mu) * rbinom(n, 1, plogis(0.6 - 0.8 * d$z))
  d$w <- rep(1:2, length.out = n)
  list(d = d, phy = s$phy)
}

test_that("Tweedie: the density adds up to one, with the mean, the variance and the probability of zero", {
  for (value in list(c(0.5, 1.2), c(1.5, 1.5), c(3, 1.8))) {
    spec <- pglmm_family_tweedie()
    phi <- spec$disp$phi(value)
    expect_equal(unlist(spec$disp$value(phi)), value, tolerance = 1e-12)
    mu <- 1.7
    dens <- Vectorize(function(y) exp(spec$laplace(y, NULL)$fam(log(mu), phi)$logp + spec$laplace(y, NULL)$const))
    p0 <- dens(0)
    expect_equal(p0, exp(-mu^(2 - value[2]) / (value[1] * (2 - value[2]))), tolerance = 1e-10)
    moment <- function(k) integrate(function(y) y^k * dens(y), 0, 1, rel.tol = 1e-8)$value +
      integrate(function(y) y^k * dens(y), 1, Inf, rel.tol = 1e-8)$value
    expect_equal(c(moment(0) + p0, moment(1), moment(2) - moment(1)^2), c(1, mu, value[1] * mu^value[2]), tolerance = 1e-5)
  }
  set.seed(1)
  y <- spec$simulate(rep(mu, 2e5), c(1.5, 1.5), 1)
  expect_equal(c(mean(y == 0), mean(y), var(y)), c(exp(-mu^0.5 / (1.5 * 0.5)), mu, 1.5 * mu^1.5), tolerance = 0.02)
})

test_that("Tweedie and hurdle Gamma models: methods of the fits", {
  s <- biomass_data()
  d <- s$d
  for (family in c("tweedie", "hurdle.Gamma", "ziformula")) {
    d$y <- if (family == "tweedie") d$tw else d$hg
    fit <- function(formula, data = d, ...) {
      if (family == "ziformula") return(qpglmm(formula, data, "Gamma", ziformula = ~z, ...))
      qpglmm(formula, data, family, ...)
    }
    fm <- y ~ x + (1 | sp) + (1 | site)
    m <- fit(fm)
    expect_equal(m$convcode, 0, info = family)
    expect_identical(m$family, if (family == "ziformula") "hurdle.Gamma" else family)
    expect_equal(attr(logLik(m), "df"), if (family == "ziformula") 7 else 6, info = family)
    expect_output(print(m), if (family == "tweedie") "Power of the Tweedie" else "Probability of zero")
    mu <- exp(unname(predict(m)[, 1]))
    zi <- if (family == "tweedie") 0 else unname(m$zi)
    expect_equal(unname(fitted(m)), (1 - zi) * mu, tolerance = 1e-10, info = family)
    expect_equal(unname(predict(m, type = "response")[, 1]), unname(fitted(m)), tolerance = 1e-10)
    expect_equal(unname(predict(m, type = "conditional")[, 1]), mu, tolerance = 1e-10)
    expect_equal(mean(residuals(m, "pearson")^2), 1, tolerance = 0.3, info = family)
    expect_true(all(is.finite(residuals(m))))
    y <- as.matrix(simulate(m, 200, seed = 1))
    expect_equal(mean(y == 0), mean(d$y == 0), tolerance = 0.1, info = family)
    expect_equal(unname(rowMeans(y)), unname(fitted(m)), tolerance = 0.2, info = family)
    p <- predict(m, transform(d[1:3, ], sp = "new"), type = "response", se.fit = TRUE, interval = "confidence", re.form = NA)
    expect_true(all(p$fit[, 2] < p$fit[, 1] & p$fit[, 1] < p$fit[, 3]))
    # weights: repeated rows
    a <- fit(fm, weights = w)
    b <- fit(fm, d[rep(seq_len(nrow(d)), d$w), ])
    expect_equal(a$logLik, b$logLik, tolerance = 1e-7, info = family)
    expect_equal(as.vector(a$B), as.vector(b$B), tolerance = 1e-4, info = family)
    # units of the response
    u <- fit(I(1000 * y) ~ x + (1 | sp) + (1 | site))
    expect_equal(u$B[, 1] - m$B[, 1], c(log(1000), 0), tolerance = 1e-3, ignore_attr = TRUE)
    expect_equal(u$logLik, m$logLik - sum(d$y > 0) * log(1000), tolerance = 1e-7, info = family)
    m0 <- fit(y ~ 1 + (1 | sp) + (1 | site))
    expect_lt(anova(m0, m)$Pr[2], 1e-3)
    expect_equal(pglmm_boot_LRT(m, m0, nsim = 4, seed = 1)$n.failed, 0)
  }
})

test_that("hurdle Gamma models are a Gamma model of the positive values and a binomial one of the zeros", {
  s <- biomass_data()
  d <- s$d
  cr <- list(sp = s$phy)
  m <- qpglmm(hg ~ x + (1 | sp__) + (1 | site), d, "hurdle.Gamma", ziformula = ~z, cov_ranef = cr)
  pos <- qpglmm(hg ~ x + (1 | sp__) + (1 | site), d[d$hg > 0, ], "Gamma", cov_ranef = cr)
  zero <- glm(hg == 0 ~ z, binomial, d)
  expect_equal(m$logLik, pos$logLik + as.numeric(logLik(zero)), tolerance = 1e-7)
  expect_equal(as.vector(m$B), as.vector(pos$B), tolerance = 1e-4)
  expect_equal(as.vector(m$B.se), as.vector(pos$B.se), tolerance = 1e-3)
  expect_equal(m$shape, pos$shape, tolerance = 1e-4, ignore_attr = TRUE)
  expect_equal(m$zi.coef, coef(zero), tolerance = 1e-4)
  expect_equal(unname(m$zi.se), unname(sqrt(diag(vcov(zero)))), tolerance = 1e-3)
  constant <- qpglmm(hg ~ x + (1 | sp), d, "hurdle.Gamma")
  expect_equal(constant$zi, mean(d$hg == 0), tolerance = 1e-5, ignore_attr = TRUE)
})

test_that("Tweedie and hurdle Gamma models: errors of the response, and the names of the families", {
  d <- biomass_data()$d
  d$neg <- d$tw - 1
  d$none <- 0
  for (family in c("tweedie", "hurdle.Gamma")) {
    expect_error(quiet(pglmm(neg ~ x + (1 | sp), d, family)), "zeros and positive|positive")
    expect_error(quiet(pglmm(none ~ x + (1 | sp), d, family)), "0 for all")
  }
  expect_error(quiet(pglmm(I(hg + 1) ~ x + (1 | sp), d, "hurdle.Gamma")), "no zeros")
  expect_error(quiet(pglmm(I(hg > 0) ~ x + (1 | sp), d, "hurdle.Gamma")), "binomial")
  expect_error(quiet(pglmm(hg ~ x + (1 | sp), d, "Gamma")), "hurdle.Gamma.*tweedie|tweedie.*hurdle.Gamma")
  expect_identical(pglmm_family_name("ziGamma"), "hurdle.Gamma")
  expect_identical(pglmm_family_name("cumulative"), "ordinal")
})

test_that("Tweedie and hurdle Gamma models: as glmmTMB()", {
  skip_on_cran() # (compares with another package)
  skip_if_not_installed("glmmTMB")
  s <- biomass_data(seed = 4)
  d <- s$d
  expect_identical(pglmm_family_name(glmmTMB::tweedie()), "tweedie")
  fm <- function(y) as.formula(paste(y, "~ x + (1 | sp) + (1 | site)"))
  for (reml in c(FALSE, TRUE)) {
    m <- qpglmm(fm("tw"), d, "tweedie", REML = reml, weights = w)
    g <- glmmTMB::glmmTMB(fm("tw"), d, family = glmmTMB::tweedie(), REML = reml, weights = w)
    expect_equal(m$logLik, as.numeric(logLik(g)), tolerance = 1e-7)
    expect_equal(as.vector(m$B), unname(glmmTMB::fixef(g)$cond), tolerance = 1e-3)
    expect_equal(as.vector(m$B.se), unname(sqrt(diag(vcov(g)$cond))), tolerance = 1e-3)
    expect_equal(unname(c(m$phi, m$power)), unname(c(sigma(g), glmmTMB::family_params(g))), tolerance = 1e-3)
    m <- qpglmm(fm("hg"), d, "hurdle.Gamma", ziformula = ~z, REML = reml)
    g <- glmmTMB::glmmTMB(fm("hg"), d, family = glmmTMB::ziGamma(link = "log"), ziformula = ~z, REML = reml)
    expect_equal(m$logLik, as.numeric(logLik(g)), tolerance = 1e-7)
    expect_equal(as.vector(m$B), unname(glmmTMB::fixef(g)$cond), tolerance = 1e-3)
    expect_equal(as.vector(m$B.se), unname(sqrt(diag(vcov(g)$cond))), tolerance = 1e-3)
    expect_equal(unname(m$zi.coef), unname(glmmTMB::fixef(g)$zi), tolerance = 1e-3)
    expect_equal(unname(1 / sqrt(m$shape)), sigma(g), tolerance = 1e-3)
  }
  # with a phylogeny
  C <- ape::vcv(s$phy, corr = TRUE)
  d$spf <- factor(d$sp, levels = s$phy$tip.label)
  d$g <- factor(1)
  m <- qpglmm(tw ~ x + (1 | sp__) + (1 | site), d, "tweedie", cov_ranef = list(sp = s$phy))
  g <- glmmTMB::glmmTMB(tw ~ x + (1 | spf) + propto(0 + spf | g, C) + (1 | site), d, family = glmmTMB::tweedie())
  expect_equal(m$logLik, as.numeric(logLik(g)), tolerance = 1e-6)
})

test_that("tweedie: the density near the limits of the power, 1 and 2", {
  y <- c(0.02, 0.7, 1, 3, 250)
  eta <- c(-3, 0.2, 0, 1.5, 5)
  logp <- function(t, lphi = log(0.4)) {
    vapply(seq_along(y), function(i) pglmm_family_tweedie()$laplace(y[i], NULL)$fam(eta[i], c(lphi, t))$logp, 1)
  }
  # (at a power of 2: the Gamma distribution with the shape 1 / phi)
  gamma <- dgamma(y, 1 / 0.4, rate = 1 / (0.4 * exp(eta)), log = TRUE)
  expect_equal(logp(15), gamma, tolerance = 1e-5)
  for (t in c(20, 26, 30, 100)) expect_equal(logp(t), gamma, tolerance = 1e-7)
  # the values do not jump (they were 1e6 too large from t = 26, and from t = -20 at the lower limit), and the density
  # integrates to one with the probability of zero
  for (t in c(-20, -5, 0, 5, 20)) {
    for (lphi in c(-3, 1)) {
      f <- function(x) vapply(x, function(z) exp(pglmm_family_tweedie()$laplace(z, NULL)$fam(0.3, c(lphi, t))$logp), 1)
      if (t > -20) {
        zero <- f(0)
        expect_equal(zero + integrate(function(u) f(exp(u)) * exp(u), -60, 6, subdivisions = 5000, rel.tol = 1e-7)$value, 1,
                     tolerance = 1e-5)
      }
      # the gradient, by differences
      laplace <- pglmm_family_tweedie()$laplace(c(y, 0), NULL, 1:6)
      value <- function(phi) laplace$fam(c(eta, 0.3), phi)$logp
      h <- 1e-5
      numerical <- c(value(c(lphi + h, t)) - value(c(lphi - h, t)), value(c(lphi, t + h)) - value(c(lphi, t - h))) / (2 * h)
      expect_lt(max(abs(laplace$dphi(c(eta, 0.3), c(lphi, t))$lphi - numerical) / (1 + abs(numerical))), 1e-3)
    }
  }
})

test_that("tweedie: responses without zeros, for which the power is 2", {
  set.seed(1)
  g <- factor(rep(1:20, length.out = 200))
  x <- rnorm(200)
  mu <- exp(0.3 + 0.4 * x + rnorm(20, sd = 0.5)[g])
  d <- data.frame(x, g, y = rgamma(200, 3, rate = 3 / mu))
  gamma <- qpglmm(y ~ x + (1 | g), d, "Gamma")
  # (the log-likelihood was 2.8e13 in the units of s = 1000, and the standard error 28 times too small)
  for (s in c(1e-3, 1, 1000)) {
    d$y.s <- d$y * s
    expect_warning(m <- pglmm(y.s ~ x + (1 | g), d, "tweedie"), "upper limit, 2")
    expect_equal(m$logLik + 200 * log(s), gamma$logLik, tolerance = 1e-5)
    expect_equal(c(m$B[2], m$B.se[2]), c(gamma$B[2], gamma$B.se[2]), tolerance = 0.01)
    expect_true(all(is.finite(residuals(m, "deviance"))))
  }
  # with one zero, the power is inside its range
  d$y[1] <- 0
  one <- lapply(c(1, 1000), function(s) qpglmm(y ~ x + (1 | g), transform(d, y = y * s), "tweedie"))
  expect_equal(one[[2]]$logLik + 199 * log(1000), one[[1]]$logLik, tolerance = 1e-6)
  expect_equal(one[[2]]$B.se[2], one[[1]]$B.se[2], tolerance = 1e-3)
  expect_equal(one[[2]]$power, one[[1]]$power, tolerance = 1e-3)
})

test_that("hurdle.Gamma: complete separation in ziformula", {
  set.seed(23)
  n <- 300
  d <- data.frame(g = factor(rep(1:30, each = 10)), x = rnorm(n), z = rnorm(n))
  u <- rnorm(30)[d$g]
  positive <- rgamma(n, 3, rate = 3 / exp(0.2 * d$x + u))
  d$y <- ifelse(d$z > 0, positive, 0)
  amount <- qpglmm(y ~ x + (1 | g), subset(d, y > 0), "Gamma")
  d$habitat <- factor(ifelse(d$z > 1, "c", ifelse(d$z > 0, "b", "a")))
  for (ziformula in list(~ z, ~ I(z > 0), ~ habitat)) {
    expect_warning(m <- pglmm(y ~ x + (1 | g), d, "hurdle.Gamma", ziformula = ziformula), "complete separation")
    expect_true(anyNA(m$zi.se))
    expect_equal(m$B, amount$B, tolerance = 1e-4, ignore_attr = TRUE)
    expect_output(print(summary(m)))
  }
  # one level without zeros, the others with some: only its coefficient
  d$y <- ifelse(d$habitat == "c" | runif(n) < 0.5, positive, 0)
  expect_warning(m <- pglmm(y ~ x + (1 | g), d, "hurdle.Gamma", ziformula = ~ habitat), "habitatc of ziformula")
  expect_identical(unname(is.na(m$zi.se)), c(FALSE, FALSE, TRUE))
  # no separation, with an offset, a covariate far from zero and a steep slope: as glm()
  d$y <- ifelse(runif(n) < plogis(4 * d$z + 0.5 * d$x), 0, positive)
  d$z <- d$z + 2000
  m <- expect_no_warning(suppressMessages(pglmm(y ~ x + (1 | g), d, "hurdle.Gamma", ziformula = ~ z + offset(0.5 * x))))
  logistic <- glm(y == 0 ~ z + offset(0.5 * x), binomial, d)
  expect_equal(m$zi.coef, coef(logistic), tolerance = 1e-3, ignore_attr = TRUE)
  expect_equal(m$zi.se[2], sqrt(diag(vcov(logistic)))[2], tolerance = 1e-2, ignore_attr = TRUE)
})

test_that("hurdle.Gamma: with separation in some groups, the intervals of the others are those of a fit to them", {
  set.seed(1)
  d <- data.frame(g = factor(rep(1:20, each = 20)), x = rnorm(400), z = rep(0:1, 200))
  d$y <- ifelse(d$z == 1 | runif(400) < 0.45, 0, rgamma(400, 100, 100 / exp(0.3 * d$x + rnorm(20, sd = 0.05)[d$g])))
  d$h <- factor(ifelse(d$z == 1, "a", ifelse(d$x > 0, "b", "c"))) # (only zeros in the reference level)
  d$w <- rep(1:2, each = 2)
  at <- data.frame(x = c(0, 0.5), z = 0, h = c("c", "b"))
  get <- function(m, type, newdata = at, ...) predict(m, newdata, type = type, re.form = NA, se.fit = TRUE, interval = "confidence", ...)
  for (zi in list(~ z, ~ I(1 - z), ~ h)) {
    m <- qpglmm(y ~ x + (1 | g), d, "hurdle.Gamma", ziformula = zi)
    part <- qpglmm(y ~ x + (1 | g), subset(d, z == 0), "hurdle.Gamma", ziformula = if (identical(zi, ~ h)) ~ h else ~ 1)
    for (type in c("response", "zprob", "zlink", "conditional")) {
      expect_equal(expect_no_warning(get(m, type)), get(part, type), tolerance = 1e-4, info = paste(deparse(zi), type))
    }
    # both groups at once: NA for the one without an estimate, with a warning
    both <- rbind(at, data.frame(x = 0, z = 1, h = "a"))
    for (type in c("response", "zprob", "zlink")) {
      expect_warning(r <- get(m, type, both), "1 of the 3 predictions")
      expect_equal(r$se.fit[1:2], get(m, type)$se.fit)
      expect_identical(unname(is.na(r$se.fit)), c(FALSE, FALSE, TRUE))
      expect_identical(unname(is.na(r$fit[3, ])), c(FALSE, TRUE, TRUE))
    }
    expect_false(anyNA(unlist(expect_no_warning(get(m, "conditional", both)))))
    expect_no_warning(predict(m, both, type = "zprob", re.form = NA))
  }
  # (the random effects, and prior weights)
  m <- qpglmm(y ~ x + (1 | g), d, "hurdle.Gamma", ziformula = ~ z, weights = w)
  part <- qpglmm(y ~ x + (1 | g), subset(d, z == 0), "hurdle.Gamma", weights = w)
  at$g <- c("1", "7")
  for (re in list(NA, NULL)) {
    expect_equal(predict(m, at, type = "response", re.form = re, se.fit = TRUE)$se.fit,
                 predict(part, at, type = "response", re.form = re, se.fit = TRUE)$se.fit, tolerance = 1e-3)
  }
  skip_if_not_installed("marginaleffects")
  old <- options(marginaleffects_model_classes = "communityPGLMM")
  on.exit(options(old))
  se_of <- function(m, newdata, f = marginaleffects::predictions, ...) suppressWarnings(f(m, newdata = newdata, re.form = NA, ...))$std.error
  expect_equal(se_of(m, at), se_of(part, at), tolerance = 1e-3)
  # (no standard errors where the data do not determine the prediction, also for averages and contrasts,
  # for any origin of the covariate)
  for (k in c(0, 1000)) {
    m <- qpglmm(y ~ x + (1 | g), transform(d, z = z + k), "hurdle.Gamma", ziformula = ~ z)
    both <- data.frame(x = 0, z = k + c(0, 0.1, 1), g = "1")
    expect_identical(is.na(se_of(m, both)), c(FALSE, TRUE, TRUE))
    expect_equal(se_of(m, both)[1], 0.03549, tolerance = 1e-3)
    expect_true(is.na(se_of(m, both, marginaleffects::avg_predictions)))
    expect_true(all(is.na(se_of(m, both[1, ], marginaleffects::comparisons, variables = list(z = k + 0:1)))))
    expect_false(anyNA(se_of(m, both, type = "conditional")))
    expect_false(anyNA(se_of(m, both[1, ], marginaleffects::comparisons, variables = "x")))
    estimates <- suppressWarnings(marginaleffects::predictions(m, newdata = both, re.form = NA, vcov = FALSE))$estimate
    expect_equal(estimates, as.numeric(predict(m, both, type = "response", re.form = NA)))
  }
})

test_that("hurdle.Gamma: separation does not depend on the offset of ziformula", {
  set.seed(3)
  d <- data.frame(g = factor(rep(1:20, each = 10)), x = rnorm(200))
  positive <- rgamma(200, 3, 3 / exp(0.3 * d$x + rnorm(20, sd = 0.5)[d$g]))
  d$overlap <- ifelse(runif(200) < 0.45, 0, positive)
  d$separated <- ifelse(d$x > 0.3, 0, positive)
  # (quasi-complete: both at the limit, x = 0)
  d$x0 <- round(d$x)
  d$quasi <- ifelse(d$x0 > 0 | d$x0 == 0 & runif(200) < 0.5, 0, positive)
  Z <- cbind(1, d$x)
  Z0 <- cbind(1, d$x0)
  expect_null(phyr:::pglmm_hurdle_separation(d$overlap == 0, Z))
  expect_true(all(phyr:::pglmm_hurdle_separation(d$separated == 0, Z)))
  expect_identical(phyr:::pglmm_hurdle_separation(d$quasi == 0, Z0), d$x0 != 0)
  logistic <- glm(overlap == 0 ~ x, binomial, d)
  for (k in c(0, 20, -20)) {
    d$o <- k
    m <- expect_no_warning(suppressMessages(pglmm(overlap ~ x + (1 | g), d, "hurdle.Gamma", ziformula = ~ x + offset(o))))
    expect_equal(m$zi.coef + c(k, 0), coef(logistic), tolerance = 1e-4, ignore_attr = TRUE)
    expect_equal(m$zi.se, sqrt(diag(vcov(logistic))), tolerance = 1e-4, ignore_attr = TRUE)
    expect_warning(pglmm(separated ~ x + (1 | g), d, "hurdle.Gamma", ziformula = ~ x + offset(o)), "complete separation")
  }
  # (quasi-complete: the probability at the limit has an estimate)
  m <- qpglmm(quasi ~ x + (1 | g), d, "hurdle.Gamma", ziformula = ~ x0)
  at.limit <- glm(quasi == 0 ~ 1, binomial, subset(d, x0 == 0))
  expect_equal(predict(m, data.frame(x = 0, x0 = 0), type = "zlink", re.form = NA, se.fit = TRUE)$se.fit, sqrt(vcov(at.limit)[1]),
               tolerance = 1e-3, ignore_attr = TRUE)
})

test_that("tweedie, bayes = TRUE: the dispersion and the power both fixed, also if their estimates are at a limit", {
  skip_if_no_inla()
  set.seed(1)
  g <- factor(rep(1:20, length.out = 200))
  x <- rnorm(200)
  mu <- exp(0.3 + 0.4 * x + rnorm(20, sd = 0.5)[g])
  d <- data.frame(x, g, y = rgamma(200, 3, rate = 3 / mu))
  fixed <- function(value) list(fixed = TRUE, initial = value)
  get <- function(...) qpglmm(y ~ x + (1 | g), d, "tweedie", bayes = TRUE, bayes_options = list(control.family = list(hyper = list(...))))
  b <- get(p = fixed(0), dispersion = fixed(log(0.5)))
  expect_equal(c(b$power, b$phi), c(1.5, 0.5))
  expect_equal(unlist(c(b$power.ci, b$phi.ci)), c(1.5, 1.5, 0.5, 0.5), ignore_attr = TRUE)
  expect_equal(c(b$DIC, b$WAIC), c(b$inla.model$dic$dic, b$inla.model$waic$waic))
  expect_error(get(), "power of the Tweedie distribution is at 2")
  # (one fixed: the other is estimated given its value)
  expect_equal(get(p = fixed(0))$power, 1.5)
  expect_equal(get(dispersion = fixed(0))$phi, 1)
  expect_error(get(p = list(fixed = TRUE), dispersion = fixed(0)), "needs its value")
  expect_error(get(p = fixed(Inf), dispersion = fixed(0)), "needs its value")
})

test_that("hurdle.Gamma with separation: predictions for rows with missing predictors of ziformula", {
  set.seed(1)
  d <- data.frame(g = factor(rep(1:20, each = 20)), x = rnorm(400), z = rep(0:1, 200))
  d$y <- ifelse(d$z == 1 | runif(400) < 0.45, 0, rgamma(400, 100, 100 / exp(0.3 * d$x + rnorm(20, sd = 0.05)[d$g])))
  m <- qpglmm(y ~ x + (1 | g), d, "hurdle.Gamma", ziformula = ~ z)
  new <- data.frame(x = 0, z = c(0, NA))
  for (type in c("response", "zprob", "zlink")) {
    get <- function(new, ...) predict(m, new, type = type, re.form = NA, se.fit = TRUE, ...)
    one <- get(new[1, ])
    both <- expect_no_warning(get(new, na.action = na.pass))
    expect_equal(both$se.fit, c(one$se.fit, NA), ignore_attr = TRUE)
    expect_equal(get(new, na.action = na.omit)$se.fit, one$se.fit, ignore_attr = TRUE)
    expect_error(get(new, na.action = na.fail), "missing values")
  }
})

test_that("hurdle.Gamma: nearly complete separation is not separation", {
  set.seed(4)
  d <- data.frame(g = factor(rep(1:20, each = 20)), x = rnorm(400), z = rep(c(-1, 1), 200))
  d$y <- ifelse(d$z > 0, 0, rgamma(400, 4, 4 / exp(0.3 * d$x + rnorm(20)[d$g])))
  zero <- d$y == 0
  for (shift in c(0, 1000)) {
    for (e in c(1e-2, 1e-6, 1e-8, 1e-10)) {
      # (the two middle rows overlap)
      z <- replace(d$z, 1:2, c(e, -e)) + shift
      expect_null(phyr:::pglmm_hurdle_separation(zero, cbind(1, z)))
      # (and the other way round, they are separated)
      z <- replace(d$z, 1:2, c(-e, e)) + shift
      expect_true(all(phyr:::pglmm_hurdle_separation(zero, cbind(1, z))[-(1:2)]))
    }
    z <- replace(d$z, 1:2, 0) + shift
    expect_identical(phyr:::pglmm_hurdle_separation(zero, cbind(1, z)), rep(c(FALSE, TRUE), c(2, 398)))
  }
  d$z[1:2] <- c(1e-8, -1e-8)
  expect_warning(m <- pglmm(y ~ x + (1 | g), d, "hurdle.Gamma", ziformula = ~ z), "nearly complete separation")
  expect_null(m$zi.estimable)
  expect_gt(m$zi.se[["z"]], 1000)
  expect_equal(m$zi.se[["(Intercept)"]], sqrt(2), tolerance = 1e-3)
  expect_identical(pglmm_diagnose(m)$terms[pglmm_diagnose(m)$check == "zero inflation"], "z")
  d$z[1:2] <- 0
  expect_warning(m <- pglmm(y ~ x + (1 | g), d, "hurdle.Gamma", ziformula = ~ z), "quasi-complete separation")
  expect_identical(unname(is.na(m$zi.se)), c(FALSE, TRUE))
})

test_that("tweedie, bayes = TRUE: one parameter fixed, and priors, in any units of the response", {
  skip_if_no_inla()
  skip_long_on_cran()
  set.seed(15)
  n <- 160
  g <- factor(rep(1:20, each = 8))
  x <- rnorm(n)
  mu <- exp(0.4 * x + 0.5 * rnorm(20)[g])
  d <- data.frame(g, x, y = rgamma(n, rpois(n, 2 * sqrt(mu)), scale = sqrt(mu) / 2))
  fixed <- function(value) list(fixed = TRUE, initial = value)
  prior <- function(mean, sd) list(prior = "normal", param = c(mean, 1 / sd^2))
  get <- function(h, k = 1, ...) {
    qpglmm(y ~ x + (1 | g), transform(d, y = k * y), "tweedie", bayes = TRUE, bayes_options = list(control.family = list(hyper = h)), ...)
  }
  # the power fixed at 1.8 (phi has the units of y^0.2)
  summary_of <- function(k, ...) {
    a <- 0.2 * log(k)
    m <- get(list(p = fixed(qlogis(0.8)), dispersion = prior(a, 10)), k, ...)
    c(m$phi / exp(a), m$B[2], m$B.se[2], m$s2r, m$WAIC - 2 * sum(d$y > 0) * log(k), m$DIC - 2 * sum(d$y > 0) * log(k))
  }
  ref <- summary_of(1)
  for (k in c(1e-3, 1e3)) expect_equal(summary_of(k), ref, tolerance = 1e-3)
  expect_equal(summary_of(1, sparse = FALSE), ref, tolerance = 0.02)
  # the mode of the other parameter is that of the Laplace approximation with it
  fit <- qpglmm(y ~ x + (1 | g), d, "tweedie")
  prep <- phyr:::pglmm_laplace_prep_fit(fit, phyr:::pglmm_likelihood_setup(fit))
  state <- phyr:::pglmm_laplace_state(prep$B, prep$lap)
  mode_of <- function(loss, start) nlminb(c(prep$B, fit$ss, start), loss, control = list(rel.tol = 1e-12))$par[[4]]
  for (p in c(1.2, 1.9)) {
    t <- qlogis(p - 1)
    loss <- function(v) -phyr:::pglmm_laplace_ll(c(v, t), prep$lap, state) + v[4]^2 / 200
    m <- get(list(p = fixed(t)))
    expect_equal(m$inla.model$tweedie$mean, c(mode_of(loss, log(fit$phi)), t), tolerance = 1e-3)
    expect_equal(m$power, p)
  }
  for (phi in c(0.7, 2)) {
    loss <- function(v) -phyr:::pglmm_laplace_ll(c(v[1:3], log(phi), v[4]), prep$lap, state) + v[4]^2 / (2 * 1.5^2)
    m <- get(list(dispersion = fixed(log(phi))))
    expect_equal(m$inla.model$tweedie$mean, c(log(phi), mode_of(loss, qlogis(fit$power - 1))), tolerance = 1e-3)
    expect_equal(m$phi, phi)
  }
  # a narrow prior is like a fixed value
  narrow <- get(list(p = prior(qlogis(0.9), 1e-3)))
  at.value <- get(list(p = fixed(qlogis(0.9))))
  expect_equal(c(narrow$phi, narrow$power, narrow$B, narrow$s2r, narrow$WAIC), c(at.value$phi, at.value$power, at.value$B, at.value$s2r, at.value$WAIC),
               tolerance = 2e-3)
  # the default priors given are the default
  same <- get(list(p = prior(0, 1.5), dispersion = prior(0, 10)))
  default <- get(NULL)
  expect_equal(c(same$phi, same$power, same$B, same$WAIC), c(default$phi, default$power, default$B, default$WAIC), tolerance = 0.01)
})

test_that("hurdle.Gamma: the same fit as the Gamma model of the positive values and the logistic regression of the zeros", {
  d <- biomass_data()$d
  d$off <- 0.3 * d$z
  d$year <- rep(1:10, length.out = nrow(d))
  pos <- droplevels(d[d$hg > 0, ])
  re <- list(year = pglmm_ar1(1:10, rho = 0.5))
  for (REML in c(FALSE, TRUE)) {
    both <- suppressMessages(pglmm(hg ~ x + (1 | sp) + (1 | year__), d, family = "hurdle.Gamma", ziformula = ~ z + offset(off),
                                   cov_ranef = re, weights = w, REML = REML))
    positive <- suppressMessages(pglmm(hg ~ x + (1 | sp) + (1 | year__), pos, family = "Gamma", cov_ranef = re, weights = w, REML = REML))
    zeros <- glm(hg == 0 ~ z + offset(off), binomial, d, weights = w, epsilon = 1e-14)
    expect_equal(both$B, positive$B, tolerance = 1e-5)
    expect_equal(both$B.se, positive$B.se, tolerance = 1e-5)
    expect_equal(unname(both$ss), unname(positive$ss), tolerance = 1e-4)
    expect_equal(unname(both$zi.coef), unname(coef(zeros)), tolerance = 1e-8)
    expect_equal(unname(both$zi.cov), unname(vcov(zeros)), tolerance = 1e-5)
    expect_equal(both$logLik, positive$logLik + as.numeric(logLik(zeros)), tolerance = 1e-7)
  }
  # one probability of zero: the proportion of zeros
  one <- suppressMessages(pglmm(hg ~ x + (1 | sp), d, family = "hurdle.Gamma"))
  p <- mean(d$hg == 0)
  expect_equal(unname(one$zi), p, tolerance = 1e-10)
  expect_equal(as.numeric(one$zi.logit.var), 1 / (nrow(d) * p * (1 - p)), tolerance = 1e-8)
})
