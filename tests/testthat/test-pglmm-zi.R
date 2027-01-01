# Zero-inflated families and ziformula

test_that("zero-inflated poisson and negative binomial models with bayes = FALSE", {
  skip_on_cran() # (compares with another package)
  Y <- c(0, 0, 1, 3, 0, 7, 2, 0)
  wt <- c(1, 2, 1, 0.5, 1, 1, 3, 1)
  e <- c(-1, 0.5, 0, 1.2, 2, 1.8, 0.3, -2)
  h <- 1e-5
  for (cnt in c("poisson", "nbinomial")) {
    lp <- phyr:::pglmm_family_spec(paste0("zeroinflated.", cnt))$laplace(Y, NULL, wt)
    ph <- if (cnt == "poisson") 0.4 else c(0.3, 0.4)
    k <- lp$fam(e, ph)
    zi <- 0.4 / 1.4
    mu <- exp(e)
    pc <- function(y) if (cnt == "poisson") dpois(y, mu) else dnbinom(y, mu = mu, size = 1 / 0.3)
    expect_equal(k$logp + sum(wt * -lgamma(Y + 1)),
                 sum(wt * log(ifelse(Y == 0, zi + (1 - zi) * pc(0), (1 - zi) * pc(Y)))), tolerance = 1e-12)
    expect_equal(k$w, -(lp$fam(e + h, ph)$g - lp$fam(e - h, ph)$g) / (2 * h), tolerance = 1e-6)
    expect_equal(k$dw, (lp$fam(e + h, ph)$w - lp$fam(e - h, ph)$w) / (2 * h), tolerance = 1e-6)
    d <- lp$dphi(e, ph)
    for (j in seq_along(ph)) {
      pp <- pm <- ph
      pp[j] <- pp[j] + 1e-7
      pm[j] <- pm[j] - 1e-7
      expect_equal(d$lphi[j], (lp$fam(e, pp)$logp - lp$fam(e, pm)$logp) / 2e-7, tolerance = 1e-5)
      expect_equal(as.matrix(d$wphi)[, j], (lp$fam(e, pp)$w - lp$fam(e, pm)$w) / 2e-7, tolerance = 1e-5)
    }
  }
  set.seed(10)
  nsp <- 40
  phy <- ape::rcoal(nsp, tip.label = paste0("sp", 1:nsp))
  d <- expand.grid(sp = phy$tip.label, site = paste0("s", 1:6), stringsAsFactors = FALSE)
  d$x <- rnorm(nrow(d))
  u <- as.numeric(t(chol(ape::vcv(phy))) %*% rnorm(nsp, sd = 0.5))
  mu <- exp(0.8 + 0.4 * d$x + u[match(d$sp, phy$tip.label)])
  d$y <- rnbinom(nrow(d), mu = mu, size = 3) * (runif(nrow(d)) > 0.3)
  mz <- qpglmm(y ~ x + (1 | sp__) + (1 | site), d, "zeroinflated.nbinomial", cov_ranef = list(sp = phy),
               REML = FALSE)
  expect_true(mz$zi > 0.1 && mz$zi < 0.5)
  expect_output(print(mz), "Zero-inflation probability")
  # the mean of the response: (1 - zi) mu
  expect_equal(fitted(mz), (1 - mz$zi) * as.vector(mz$mu), tolerance = 1e-10, ignore_attr = TRUE)
  expect_equal(as.vector(predict(mz, type = "response")), fitted(mz), tolerance = 1e-8, ignore_attr = TRUE)
  nd <- d[1:3, ]
  expect_equal(as.vector(predict(mz, newdata = nd, type = "response", re.form = NA)),
               (1 - mz$zi) * exp(as.vector(cbind(1, nd$x) %*% mz$B)), tolerance = 1e-8)
  s <- simulate(mz, nsim = 20)
  expect_gt(mean(s == 0), 0.2)
  expect_true(all(is.finite(residuals(mz))))
  # weights multiply the log density: integer weights are repeated rows
  d$k <- sample(1:2, nrow(d), replace = TRUE)
  mk <- qpglmm(y ~ x + (1 | sp__) + (1 | site), d, "zeroinflated.poisson", cov_ranef = list(sp = phy),
               REML = FALSE, weights = k)
  md <- qpglmm(y ~ x + (1 | sp__) + (1 | site), d[rep(seq_len(nrow(d)), d$k), ], "zeroinflated.poisson",
               cov_ranef = list(sp = phy), REML = FALSE)
  expect_equal(mk$logLik, md$logLik, tolerance = 1e-6)
  expect_equal(mk$zi, md$zi, tolerance = 1e-4)
  skip_if_not_installed("glmmTMB")
  C <- ape::vcv(phy)
  C <- C / mean(diag(C)) # standardized as by pglmm()
  d$spf <- factor(d$sp, levels = phy$tip.label)
  d$g <- factor(1)
  for (cnt in c("poisson", "nbinomial")) {
    m <- qpglmm(y ~ x + (1 | sp__) + (1 | site), d, paste0("zeroinflated.", cnt), cov_ranef = list(sp = phy),
                REML = FALSE, add.obs.re = FALSE)
    g <- glmmTMB::glmmTMB(y ~ x + (1 | spf) + propto(0 + spf | g, C) + (1 | site), data = d, ziformula = ~1,
                          family = if (cnt == "poisson") poisson else glmmTMB::nbinom2)
    expect_equal(m$logLik, as.numeric(logLik(g)), tolerance = 1e-6)
    expect_equal(unname(m$B[, 1]), unname(glmmTMB::fixef(g)$cond), tolerance = 1e-4)
    expect_equal(m$zi, plogis(glmmTMB::fixef(g)$zi[[1]]), tolerance = 1e-4)
    se.g <- sqrt(diag(vcov(g)$cond))
    if (all(is.finite(se.g))) expect_equal(unname(m$B.se[, 1]), unname(se.g), tolerance = 1e-3)
    if (cnt == "nbinomial") expect_equal(m$theta, sigma(g), tolerance = 1e-3)
  }
})

test_that("zero-inflated binomial models give the estimates of glmmTMB(family = binomial, ziformula = ~1)", {
  set.seed(8)
  nsp <- 30
  phy <- ape::rcoal(nsp)
  phy$tip.label <- paste0("sp", seq_len(nsp))
  d <- expand.grid(sp = phy$tip.label, site = paste0("s", 1:6), stringsAsFactors = FALSE)
  V <- ape::vcv(phy)
  V <- V / mean(diag(V))
  i <- match(d$sp, phy$tip.label)
  d$x <- rnorm(nrow(d))
  p <- plogis(-0.3 + 0.6 * d$x + as.vector(t(chol(V)) %*% rnorm(nsp, 0, 0.7))[i])
  d$n <- sample(3:12, nrow(d), replace = TRUE)
  d$s <- rbinom(nrow(d), d$n, p) * (runif(nrow(d)) >= 0.25)
  d$f <- d$n - d$s
  d$p <- d$s / d$n
  m <- qpglmm(cbind(s, f) ~ x + (1 | sp__), d, "zeroinflated.binomial", cov_ranef = list(sp = phy),
              REML = FALSE, add.obs.re = FALSE)
  # (it was only available with bayes = TRUE)
  expect_equal(m$family, "zeroinflated.binomial")
  expect_gt(m$zi, 0.1)
  # proportions with the numbers of trials as weights: the same model
  mw <- qpglmm(p ~ x + (1 | sp__), d, "zeroinflated.binomial", cov_ranef = list(sp = phy),
               REML = FALSE, weights = n, add.obs.re = FALSE)
  expect_equal(mw$logLik, m$logLik, tolerance = 1e-8)
  expect_equal(mw$zi, m$zi, tolerance = 1e-6)
  # methods: the mean proportion is (1 - zi) p
  expect_equal(as.vector(fitted(m)), (1 - m$zi) * as.vector(m$mu), tolerance = 1e-8)
  expect_equal(dim(simulate(m, nsim = 2)), c(nrow(d), 2L))
  expect_equal(df.residual(m), nrow(d) - 2 - 2 - 1)
  expect_output(print(m), "Zero-inflation probability")
  skip_if_not_installed("glmmTMB")
  d$spf <- factor(d$sp, levels = phy$tip.label)
  d$g <- factor(1)
  g <- glmmTMB::glmmTMB(cbind(s, f) ~ x + (1 | spf) + propto(0 + spf | g, V), data = d, ziformula = ~1,
                        family = binomial)
  expect_equal(m$logLik, as.numeric(logLik(g)), tolerance = 1e-6)
  expect_equal(unname(m$B[, 1]), unname(glmmTMB::fixef(g)$cond), tolerance = 1e-4)
  expect_equal(m$zi, plogis(glmmTMB::fixef(g)$zi[[1]]), tolerance = 1e-4)
})

## zero inflation with covariates (ziformula) ----
test_that("the Laplace code of ziformula has the derivatives of its log density", {
  Y <- c(0, 0, 1, 3, 0, 7, 2, 0)
  size <- rep(8, 8)
  wt <- c(1, 2, 1, 0.5, 1, 1, 3, 1)
  e <- c(-1, 0.5, 0, 1.2, 2, 1.8, 0.3, -2)
  Zz <- cbind(1, c(-1, 0.3, 2, -0.5, 0, 1.1, -2, 0.7))
  h <- 1e-5
  for (cnt in c("poisson", "nbinomial", "binomial")) {
    bin <- cnt == "binomial"
    lp <- phyr:::pglmm_family_spec(paste0("zeroinflated.", cnt))$laplace(
      Y, if (bin) size, if (!bin) wt, Zz = Zz)
    ph <- c(if (cnt == "nbinomial") 0.3, -0.4, 0.8)
    k <- lp$fam(e, ph)
    zi <- plogis(as.vector(Zz %*% ph[length(ph) - 1:0]))
    pc <- function(y) {
      switch(cnt, poisson = dpois(y, exp(e)), nbinomial = dnbinom(y, mu = exp(e), size = 1 / 0.3),
             binomial = dbinom(y, size, plogis(e)))
    }
    w0 <- if (bin) 1 else wt
    const <- if (bin) sum(lchoose(size, Y)) else sum(wt * -lgamma(Y + 1))
    expect_equal(k$logp + const, sum(w0 * log(ifelse(Y == 0, zi + (1 - zi) * pc(0), (1 - zi) * pc(Y)))),
                 tolerance = 1e-12)
    expect_equal(k$w, -(lp$fam(e + h, ph)$g - lp$fam(e - h, ph)$g) / (2 * h), tolerance = 1e-6)
    expect_equal(k$dw, (lp$fam(e + h, ph)$w - lp$fam(e - h, ph)$w) / (2 * h), tolerance = 1e-6)
    d <- lp$dphi(e, ph)
    for (j in seq_along(ph)) {
      pp <- pm <- ph
      pp[j] <- pp[j] + 1e-7
      pm[j] <- pm[j] - 1e-7
      expect_equal(d$lphi[j], (lp$fam(e, pp)$logp - lp$fam(e, pm)$logp) / 2e-7, tolerance = 1e-5)
      expect_equal(as.matrix(d$gphi)[, j], (lp$fam(e, pp)$g - lp$fam(e, pm)$g) / 2e-7, tolerance = 1e-5)
      expect_equal(as.matrix(d$wphi)[, j], (lp$fam(e, pp)$w - lp$fam(e, pm)$w) / 2e-7, tolerance = 1e-5)
    }
  }
})

zi_data <- function(seed = 11, nsp = 30, nsite = 8) {
  set.seed(seed)
  phy <- ape::rcoal(nsp, tip.label = paste0("sp", 1:nsp))
  C <- ape::vcv(phy, corr = TRUE)
  d <- expand.grid(sp = phy$tip.label, site = paste0("s", 1:nsite), stringsAsFactors = FALSE)
  n <- nrow(d)
  d$x <- rnorm(n)
  d$z <- rnorm(n)
  d$hab <- factor(sample(c("a", "b"), n, TRUE))
  i <- match(d$sp, phy$tip.label)
  eta <- 0.6 + 0.4 * d$x + as.vector(t(chol(C)) %*% rnorm(nsp, sd = 0.6))[i]
  zi <- runif(n) < plogis(-0.8 + 1.2 * d$z)
  d$yp <- rpois(n, exp(eta)) * !zi
  d$yn <- rnbinom(n, mu = exp(eta), size = 3) * !zi
  d$s <- rbinom(n, 6, plogis(eta - 0.6)) * !zi
  d$f <- 6 - d$s
  d$spf <- factor(d$sp, levels = phy$tip.label)
  d$g <- factor(1)
  list(d = d, phy = phy, C = C)
}

test_that("ziformula gives the estimates of glmmTMB(ziformula = )", {
  skip_on_cran() # (compares with another package)
  skip_if_not_installed("glmmTMB")
  zd <- zi_data()
  d <- zd$d
  C <- zd$C
  cases <- list(
    list(f = yp ~ x + (1 | sp__), fam = "poisson", tf = yp ~ x + propto(0 + spf | g, C), tfam = poisson()),
    list(f = yn ~ x + (1 | sp__), fam = "nbinomial", tf = yn ~ x + propto(0 + spf | g, C),
         tfam = glmmTMB::nbinom2()),
    list(f = cbind(s, f) ~ x + (1 | sp__), fam = "binomial", tf = cbind(s, f) ~ x + propto(0 + spf | g, C),
         tfam = binomial())
  )
  for (cs in cases) {
    m <- qpglmm(cs$f, d, cs$fam, cov_ranef = list(sp = zd$phy), REML = FALSE, ziformula = ~ z + hab,
                add.obs.re = FALSE)
    expect_equal(m$family, paste0("zeroinflated.", cs$fam))
    tm <- glmmTMB::glmmTMB(update(cs$tf, . ~ . + (1 | spf)), data = d, family = cs$tfam,
                           ziformula = ~ z + hab)
    expect_equal(as.numeric(logLik(m)), as.numeric(logLik(tm)), tolerance = 1e-6)
    expect_equal(attr(logLik(m), "df"), attr(logLik(tm), "df"))
    expect_equal(unname(m$B[, 1]), unname(glmmTMB::fixef(tm)$cond), tolerance = 1e-3)
    expect_equal(unname(m$zi.coef), unname(glmmTMB::fixef(tm)$zi), tolerance = 1e-3)
    expect_named(m$zi.coef, c("(Intercept)", "z", "habb"))
    expect_equal(unname(m$zi.se), unname(sqrt(diag(vcov(tm)$zi))), tolerance = 1e-3)
    expect_equal(unname(m$B.se[, 1]), unname(sqrt(diag(vcov(tm)$cond))), tolerance = 1e-3)
    expect_length(m$zi, nrow(d))
    if (cs$fam == "nbinomial") expect_equal(m$theta, sigma(tm), tolerance = 1e-3)
  }
  # REML: the coefficients of the zero inflation are estimated with the
  # variances
  m <- qpglmm(yp ~ x + (1 | sp__), d, "poisson", cov_ranef = list(sp = zd$phy), REML = TRUE,
              ziformula = ~ z, add.obs.re = FALSE)
  tm <- glmmTMB::glmmTMB(yp ~ x + propto(0 + spf | g, C) + (1 | spf), data = d, family = poisson(),
                         ziformula = ~ z, REML = TRUE)
  expect_equal(as.numeric(logLik(m)), as.numeric(logLik(tm)), tolerance = 1e-6)
  expect_equal(unname(m$zi.coef), unname(glmmTMB::fixef(tm)$zi), tolerance = 1e-3)
  expect_equal(unname(m$zi.se), unname(sqrt(diag(vcov(tm)$zi))), tolerance = 1e-3)
  # the standard errors of b include the uncertainty of the variances and of
  # the zero inflation, as glmmTMB (they were conditional on them: 3% smaller)
  expect_equal(unname(m$B.se[, 1]), unname(sqrt(diag(vcov(tm)$cond))), tolerance = 1e-3)
  m1 <- qpglmm(yp ~ x + (1 | sp__), d, "zeroinflated.poisson", cov_ranef = list(sp = zd$phy),
               REML = TRUE, add.obs.re = FALSE)
  t1 <- glmmTMB::glmmTMB(yp ~ x + propto(0 + spf | g, C) + (1 | spf), data = d, family = poisson(),
                         ziformula = ~1, REML = TRUE)
  expect_equal(unname(m1$B.se[, 1]), unname(sqrt(diag(vcov(t1)$cond))), tolerance = 1e-3)
  # a covariate with a large mean: the coefficients are estimated for the
  # centred and scaled model matrix (their standard errors were twice too large)
  # (the same model as ~ z, with yr = 2000 + 10 z: g_yr = T g_z)
  d$yr <- 2000 + 10 * d$z
  my <- qpglmm(yp ~ x + (1 | sp__), d, "poisson", cov_ranef = list(sp = zd$phy), REML = FALSE,
               ziformula = ~ yr, add.obs.re = FALSE)
  mz <- qpglmm(yp ~ x + (1 | sp__), d, "poisson", cov_ranef = list(sp = zd$phy), REML = FALSE,
               ziformula = ~ z, add.obs.re = FALSE)
  Tm <- rbind(c(1, -200), c(0, 0.1))
  expect_equal(as.numeric(logLik(my)), as.numeric(logLik(mz)), tolerance = 1e-8)
  expect_equal(unname(my$zi.coef), as.vector(Tm %*% mz$zi.coef), tolerance = 1e-5)
  expect_equal(unname(my$zi.cov), unname(Tm %*% mz$zi.cov %*% t(Tm)), tolerance = 1e-3)
})

test_that("ziformula: ~1, ~0, the methods and the errors", {
  zd <- zi_data(nsp = 20, nsite = 6)
  d <- zd$d
  cr <- list(sp = zd$phy)
  f <- yp ~ x + (1 | sp__)
  m1 <- qpglmm(f, d, "zeroinflated.poisson", cov_ranef = cr, REML = FALSE)
  # ~1: the zero-inflated family; ~0: no zero inflation
  expect_equal(logLik(qpglmm(f, d, "poisson", cov_ranef = cr, REML = FALSE, ziformula = ~1)), logLik(m1))
  expect_equal(qpglmm(f, d, "zeroinflated.poisson", cov_ranef = cr, ziformula = ~0)$family, "poisson")
  m <- qpglmm(f, d, "poisson", cov_ranef = cr, REML = FALSE, ziformula = ~ z + hab)
  expect_lt(as.numeric(logLik(m1)), as.numeric(logLik(m)))
  expect_equal(anova(m1, m)$Df[2], 2)
  expect_equal(df.residual(m), nrow(d) - attr(logLik(m), "df"))
  expect_output(print(summary(m)), "Zero-inflation model (logit link): ~z + hab", fixed = TRUE)
  # the probability of zero inflation of newdata
  nd <- d[1:4, ]
  nd$z <- c(-2, 0, 2, 0)
  nd$hab <- factor(c("a", "b", "a", "b"), levels = c("a", "b"))
  zi <- plogis(as.vector(model.matrix(~ z + hab, nd) %*% m$zi.coef))
  mu <- exp(as.vector(model.matrix(~x, nd) %*% m$B))
  p <- predict(m, newdata = nd, type = "response", re.form = NA)
  expect_equal(as.vector(p), (1 - zi) * mu, tolerance = 1e-10)
  pi <- predict(m, newdata = nd, type = "response", re.form = NA, interval = "confidence")
  expect_true(all(pi[, "lower"] < p & p < pi[, "upper"]))
  # in sample: as fitted()
  expect_equal(as.vector(predict(m, type = "response")), as.vector(fitted(m)))
  expect_equal(as.vector(fitted(m)), (1 - m$zi) * as.vector(m$mu))
  # simulate() of newdata, given the random effects: P(y = 0) = zi + (1 - zi) exp(-mu)
  set.seed(1)
  sm <- simulate(m, nsim = 4000, newdata = nd, re.form = NULL)
  mc <- exp(as.vector(predict(m, newdata = nd, type = "link")))
  expect_lt(max(abs(rowMeans(sm == 0) - (zi + (1 - zi) * exp(-mc)))), 0.03)
  expect_true(all(is.finite(residuals(m))))
  expect_true(all(is.finite(residuals(m, type = "pearson"))))
  ci <- confint(m)
  expect_true(all(ci[1:2, 1] < m$B & m$B < ci[1:2, 2]))
  # contrasts of the factors of the ziformula: the same model
  mc <- qpglmm(f, d, "poisson", cov_ranef = cr, REML = FALSE, ziformula = ~ z + hab,
               contrasts = list(hab = "contr.sum"))
  expect_named(mc$zi.coef, c("(Intercept)", "z", "hab1"))
  expect_equal(as.numeric(logLik(mc)), as.numeric(logLik(m)), tolerance = 1e-8)
  expect_equal(unname(mc$zi.coef[["hab1"]]), -unname(m$zi.coef[["habb"]]) / 2, tolerance = 1e-4)
  # rows with missing values in the variables of the ziformula are not used
  d2 <- d
  d2$z[c(2, 5)] <- NA
  expect_message(m2 <- pglmm(f, data = d2, family = "poisson", cov_ranef = cr, ziformula = ~ z),
                 "2 rows of the data with missing values (in z)", fixed = TRUE)
  expect_length(m2$zi, nrow(d) - 2)
  # a ziformula given as a string: its variables from the environment of the
  # call (here, of a function)
  g <- function(string) {
    zloc <- d$z
    if (string) {
      quiet(pglmm(f, d, "poisson", cov_ranef = cr, REML = FALSE, ziformula = "~ zloc"))
    } else {
      quiet(pglmm(f, d, "poisson", cov_ranef = cr, REML = FALSE, ziformula = ~ zloc))
    }
  }
  expect_equal(g(TRUE)$logLik, g(FALSE)$logLik)
  # errors
  expect_error(qpglmm(f, d, "Gamma", cov_ranef = cr, ziformula = ~z), "poisson, nbinomial and binomial")
  expect_error(qpglmm(f, d, binomial(link = "probit"), cov_ranef = cr, ziformula = ~z), "logit link")
  expect_error(qpglmm(f, d, "poisson", cov_ranef = cr, ziformula = ~ z + (1 | sp)), "random terms")
  expect_error(qpglmm(f, d, "poisson", cov_ranef = cr, ziformula = y ~ z), "one-sided")
  expect_error(qpglmm(f, d, "poisson", cov_ranef = cr, ziformula = ~ zz), "zz of ziformula")
  # (bayes = TRUE without INLA: the error that it is not installed)
  skip_if_not_installed("INLA")
  expect_error(qpglmm(yn ~ x + (1 | sp__), d, "nbinomial", cov_ranef = cr, ziformula = ~ z, bayes = TRUE),
               "poisson and binomial families")
  expect_error(qpglmm(f, d, "poisson", cov_ranef = cr, ziformula = ~ poly(z, 5) + poly(x, 6), bayes = TRUE),
               "10 coefficients at most")
})

test_that("bayes = TRUE: ziformula with covariates agrees with maximum likelihood", {
  skip_if_no_inla()
  zd <- zi_data(nsp = 30, nsite = 15)
  d <- zd$d
  d$yr <- 2000 + 10 * d$z
  d$o <- 0.5 * d$z
  cases <- list(poisson = yp ~ x + (1 | sp__), binomial = cbind(s, f) ~ x + (1 | sp__))
  for (fam in names(cases)) {
    fit <- function(ziformula, ...) {
      quiet(pglmm(cases[[fam]], d, fam, cov_ranef = list(sp = zd$phy), ziformula = ziformula, add.obs.re = FALSE, ...))
    }
    bayes <- function(ziformula) fit(ziformula, bayes = TRUE, bayes_options = list(num.threads = "1:1"))
    m <- fit(~ z + hab)
    b <- bayes(~ z + hab)
    expect_equal(b$family, m$family)
    expect_named(b$zi.coef, c("(Intercept)", "z", "habb"))
    # (relative to their standard errors)
    expect_lt(max(abs(b$zi.coef - m$zi.coef) / m$zi.se), 0.15)
    expect_equal(b$zi.se, m$zi.se, tolerance = 0.05)
    expect_lt(max(abs(b$zi - m$zi)), 0.02)
    expect_lt(max(abs(as.vector(b$B) - as.vector(m$B)) / as.vector(m$B.se)), 0.2)
    expect_equal(as.vector(fitted(b)), (1 - b$zi) * as.vector(b$mu[, 1]))
    expect_output(print(b), "Zero-inflation model (logit link): ~z + hab", fixed = TRUE)
    zi.rows <- c("zi~(Intercept)", "zi~z", "zi~habb")
    expect_equal(confint(b)[zi.rows, ], confint(m)[zi.rows, ], tolerance = 0.1)
    expect_true(all(diff(t(confint(b, "zi", level = 0.5))) < diff(t(confint(b, "zi")))))
    expect_equal(sum(tidy(b)$component == "zi", na.rm = TRUE), 3)
    nd <- d[1:3, ]
    for (type in c("zprob", "zlink", "response")) {
      pb <- predict(b, nd, type = type, re.form = NA, se.fit = TRUE)
      pm <- predict(m, nd, type = type, re.form = NA, se.fit = TRUE)
      expect_equal(as.vector(pb$fit), as.vector(pm$fit), tolerance = 0.1)
      if (type != "response") expect_equal(unname(pb$se.fit), unname(pm$se.fit), tolerance = 0.15)
    }
    s <- quiet(simulate(b, 300, seed = 1))
    expect_equal(mean(s == 0), mean(model.response(model.frame(if (fam == "poisson") yp ~ 1 else s ~ 1, d)) == 0),
                 tolerance = 0.06)
    # the units of a covariate far from zero, and an offset: the same model
    z <- bayes(~ z)
    yr <- bayes(~ yr)
    expect_equal(unname(yr$zi.coef), unname(c(z$zi.coef[1] - 200 * z$zi.coef[2], z$zi.coef[2] / 10)), tolerance = 0.01)
    expect_equal(as.numeric(yr$logLik), as.numeric(z$logLik), tolerance = 1e-3)
    expect_equal(unname(bayes(~ z + offset(o))$zi.coef), unname(z$zi.coef - c(0, 0.5)), tolerance = 0.03)
  }
})

test_that("zero-inflated models: predictions of the mean with the uncertainty of zi, zprob, zlink, conditional (as glmmTMB)", {
  skip_on_cran() # (compares with another package)
  skip_if_not_installed("glmmTMB")
  S <- local({
    e <- new.env()
    utils::data("Salamanders", package = "glmmTMB", envir = e)
    e$Salamanders
  })
  nd <- S[c(1, 100, 500, 640), ]
  for (zf in list(~mined, ~1)) {
    p <- qpglmm(count ~ spp + mined + (1 | site), S, family = "zeroinflated.poisson", ziformula = zf,
                REML = FALSE, add.obs.re = FALSE)
    g <- glmmTMB::glmmTMB(count ~ spp + mined + (1 | site), S, family = poisson, ziformula = zf)
    # (the standard errors of the mean (1 - zi) mu left out the uncertainty of
    # zi: up to 30% too small)
    a <- predict(p, newdata = nd, re.form = NA, type = "response", se.fit = TRUE)
    b <- predict(g, newdata = nd, re.form = NA, type = "response", se.fit = TRUE)
    expect_equal(unname(a$fit[, 1]), unname(b$fit), tolerance = 1e-4)
    expect_equal(unname(a$se.fit), unname(b$se.fit), tolerance = 1e-4)
    ci <- predict(p, newdata = nd, re.form = NA, type = "response", interval = "confidence")
    expect_true(all(ci[, "lower"] > 0 & ci[, "lower"] < ci[, 1] & ci[, "upper"] > ci[, 1]))
    for (tp in c("zprob", "zlink", "conditional")) {
      a <- predict(p, newdata = nd, re.form = NA, type = tp, se.fit = TRUE)
      b <- predict(g, newdata = nd, re.form = NA, type = tp, se.fit = TRUE)
      expect_equal(unname(a$fit[, 1]), unname(b$fit), tolerance = 1e-4)
      expect_equal(unname(a$se.fit), unname(b$se.fit), tolerance = 1e-4)
    }
    expect_equal(nrow(predict(p, type = "zprob")), nrow(S))
    # Wald intervals and tidy() rows of the coefficients of zero inflation
    cg <- confint(g, method = "wald")
    zr <- grep("^zi", rownames(cg))
    expect_equal(unname(confint(p, parm = "zi")), unname(cg[zr, 1:2, drop = FALSE]), tolerance = 1e-4)
    td <- tidy(p)
    expect_equal(td$estimate[td$component == "zi"], unname(glmmTMB::fixef(g)$zi), tolerance = 1e-4)
  }
  # REML: the delta method with the covariances of b and zi (J V)
  p <- qpglmm(count ~ spp + mined + (1 | site), S, family = "zeroinflated.poisson", ziformula = ~mined, REML = TRUE,
              add.obs.re = FALSE)
  g <- glmmTMB::glmmTMB(count ~ spp + mined + (1 | site), S, family = poisson, ziformula = ~mined,
                        REML = TRUE)
  V <- vcov(g, full = TRUE)
  k <- ncol(p$X)
  expect_equal(unname(p$zi.Bcov), unname(V[1:k, k + 1:2]), tolerance = 1e-3)
  # (predict() of glmmTMB's REML fits does not use their estimates: by hand)
  X <- model.matrix(~ spp + mined, nd)
  Z <- model.matrix(~mined, nd)
  mu <- exp(as.vector(X %*% p$B))
  zi <- plogis(as.vector(Z %*% p$zi.coef))
  a <- (1 - zi) * mu
  b <- -mu * zi * (1 - zi)
  se <- sqrt(a^2 * rowSums((X %*% p$B.cov) * X) + b^2 * rowSums((Z %*% p$zi.cov) * Z) +
               2 * a * b * rowSums((X %*% p$zi.Bcov) * Z))
  expect_equal(unname(predict(p, newdata = nd, re.form = NA, type = "response", se.fit = TRUE)$se.fit),
               unname(se), tolerance = 1e-8)
})

test_that("ziformula: offsets, and variables missing from newdata", {
  skip_on_cran() # (compares with another package)
  skip_if_not_installed("glmmTMB")
  S <- local({
    e <- new.env()
    utils::data("Salamanders", package = "glmmTMB", envir = e)
    e$Salamanders
  })
  set.seed(3)
  S$o <- runif(nrow(S), -1, 1)
  for (zf in list(~ mined + offset(o), ~ 1 + offset(o))) {
    p <- qpglmm(count ~ mined + (1 | site), S, family = "zeroinflated.poisson", ziformula = zf,
                REML = FALSE, add.obs.re = FALSE)
    g <- glmmTMB::glmmTMB(count ~ mined + (1 | site), S, family = poisson, ziformula = zf)
    expect_equal(p$logLik, as.numeric(logLik(g)), tolerance = 1e-6)
    expect_equal(unname(p$zi.coef), unname(glmmTMB::fixef(g)$zi), tolerance = 1e-4)
    expect_equal(unname(predict(p, newdata = S[1:5, ], type = "zprob")[, 1]),
                 unname(predict(g, newdata = S[1:5, ], type = "zprob")), tolerance = 1e-4)
  }
  expect_error(pglmm(count ~ mined + (1 | site), S, family = "zeroinflated.poisson",
                     ziformula = ~ 0 + offset(o)), "needs coefficients")
  # a variable of the ziformula missing from newdata was taken from the global
  # environment (a variable of the same name there): an error
  S$w <- rnorm(nrow(S))
  p <- qpglmm(count ~ mined + (1 | site), S, family = "zeroinflated.poisson", ziformula = ~w)
  nd <- S[1:3, c("mined", "site")]
  w <- 5
  expect_error(predict(p, newdata = nd, type = "response"), "variable of the ziformula: w")
})

test_that("degenerate solutions of the Laplace approximation give a warning", {
  X <- cbind(`(Intercept)` = 1, x = rep(c(-1, 1), 50))
  # (with known random effects and weights of one: 0.1)
  expect_warning(pglmm_laplace_warn_degenerate(X, c(0.2, 3e-5), rep(1, 100)), "degenerate solution")
  expect_no_warning(pglmm_laplace_warn_degenerate(X, c(0.2, 0.1), rep(1, 100)))
  expect_no_warning(pglmm_laplace_warn_degenerate(X, c(NA, NA), rep(1, 100)))
})

test_that("groups with only zeros where the Laplace approximation breaks down give a warning", {
  sim <- function(seed) {
    set.seed(seed)
    d <- data.frame(g = rep(1:40, each = 4), x = rnorm(160))
    eta <- 0.5 + 0.4 * d$x + rnorm(40, 0, 1.2)[d$g]
    d$y <- rbinom(160, 1, 0.65) * rbinom(160, 8, plogis(eta))
    d
  }
  fit <- function(d) suppressMessages(pglmm(cbind(y, 8 - y) ~ x + (1 | g), d, family = "zeroinflated.binomial", add.obs.re = FALSE))
  # (log-likelihood 7 units higher than that by quadrature)
  expect_warning(fit(sim(29)), "The Laplace approximation breaks down.*groups with only zeros")
  expect_no_warning(fit(sim(2)))
})

test_that("1|obs of zero-inflated models: the integrated log densities and their derivatives", {
  set.seed(1)
  n <- 24
  eta <- rnorm(n, 0, 1.5)
  Zz <- cbind(1, rnorm(n))
  y <- list(poisson = c(rep(0, 10), rpois(n - 11, 3), 400), binomial = c(rep(0, 10), rbinom(n - 10, 8, 0.5)))
  difference <- function(f, h = 1e-4) (f(h) - f(-h)) / (2 * h)
  for (fam in names(y)) for (s2 in c(0.01, 0.5, 4)) {
    Y <- y[[fam]]
    phi <- c(-1, 0.3, s2)
    zi <- plogis(as.vector(Zz %*% phi[1:2]))
    lap <- phyr:::pglmm_family_spec(paste0("zeroinflated.", fam))$laplace(Y, rep(8, n), NULL, Zz, obs = TRUE)
    exact <- vapply(seq_len(n), function(i) {
      lf <- function(o) if (fam == "poisson") dpois(Y[i], exp(eta[i] + o), log = TRUE) else dbinom(Y[i], 8, plogis(eta[i] + o), log = TRUE)
      # (a fine grid around the mode)
      mode <- optimize(function(o) lf(o) - o^2 / (2 * s2), c(-30, 30), maximum = TRUE, tol = 1e-8)$maximum
      o <- mode + seq(-12, 12, length.out = 4001) * min(sqrt(s2), if (Y[i] > 100) 0.05 else Inf)
      l <- lf(o) + dnorm(o, 0, sqrt(s2), log = TRUE)
      log.density <- max(l) + log(sum(exp(l - max(l))) * (o[2] - o[1]))
      if (Y[i] == 0) log(zi[i] + (1 - zi[i]) * exp(log.density)) else log1p(-zi[i]) + log.density
    }, 1)
    # (the errors of the quadrature increase with s2, but are far smaller than those of the estimates)
    tol <- if (s2 > 1) 1e-2 else 1e-4
    f <- lap$fam(eta, phi)
    expect_equal(f$logp + lap$const, sum(exact), tolerance = 1e-7)
    at <- function(e = 0, k = 1, h = 0) lap$fam(eta + e, replace(phi, k, phi[k] + h))
    expect_equal(sum(f$g), difference(function(h) at(h)$logp), tolerance = 1e-5)
    expect_equal(f$w, -difference(function(h) at(h)$g), tolerance = 1e-5)
    expect_equal(f$dw, difference(function(h) at(h)$w), tolerance = tol)
    d <- lap$dphi(eta, phi)
    for (k in 1:3) {
      step <- if (k == 3) 1e-3 * s2 else 1e-4
      expect_equal(d$lphi[k], difference(function(h) at(0, k, h)$logp, step), tolerance = 1e-4)
      expect_equal(unname(d$gphi[, k]), difference(function(h) at(0, k, h)$g, step), tolerance = tol)
      expect_equal(unname(d$wphi[, k]), difference(function(h) at(0, k, h)$w, step), tolerance = tol)
    }
    # without the term: the zero-inflated density
    plain <- phyr:::pglmm_family_spec(paste0("zeroinflated.", fam))$laplace(Y, rep(8, n), NULL, Zz)$fam(eta, phi[1:2])
    zero <- lap$fam(eta, c(phi[1:2], 0))
    expect_equal(zero[c("g", "w", "dw", "logp")], plain[c("g", "w", "dw", "logp")], tolerance = 1e-10)
  }
})

test_that("1|obs is added to zero-inflated poisson and binomial models (#48)", {
  overdispersed <- function(seed, count) {
    set.seed(seed)
    d <- expand.grid(sp = paste0("p", 1:20), site = paste0("s", 1:15))
    n <- nrow(d)
    d$x <- rnorm(n)
    eta <- 0.4 * d$x + rnorm(20, 0, 0.5)[d$sp] + rnorm(15, 0, 0.4)[d$site] + rnorm(n, 0, 0.8)
    present <- rbinom(n, 1, 0.75)
    d$y <- present * (if (count == "poisson") rpois(n, exp(0.7 + eta)) else rbinom(n, 8, plogis(eta)))
    d$f <- 8 - d$y
    d
  }
  f <- list(poisson = y ~ x + (1 | sp) + (1 | site), binomial = cbind(y, f) ~ x + (1 | sp) + (1 | site))
  for (count in names(f)) {
    # (seed 2002: the Laplace approximation of the term, as (1 | sp@site), fails for the binomial data)
    d <- overdispersed(2002, count)
    fam <- paste0("zeroinflated.", count)
    expect_message(m <- pglmm(f[[count]], d, fam), "1\\|obs")
    without <- qpglmm(f[[count]], d, fam, add.obs.re = FALSE)
    expect_equal(m$convcode, 0)
    expect_gt(m$logLik, without$logLik + 5)
    expect_lt(m$zi, without$zi)
    expect_equal(sqrt(m$s2n[["1|obs"]]), 0.8, tolerance = 0.25)
    expect_equal(attr(logLik(m), "df"), attr(logLik(without), "df") + 1)
    expect_output(print(m), "added by add.obs.re = TRUE")
    # the same with REML, and other starting values
    expect_equal(qpglmm(f[[count]], d, fam, s2.init = 1)$logLik, m$logLik, tolerance = 1e-7)
    reml <- qpglmm(f[[count]], d, fam, REML = TRUE)
    expect_equal(reml$B[, 1], m$B[, 1], tolerance = 0.1)
    expect_true(all(is.finite(c(m$B.se, reml$B.se))))
    # the effects of the observations: s2 times the score of the observation
    re <- ranef(m, condVar = TRUE)[["1|obs"]]
    expect_equal(nrow(re), nrow(d))
    expect_true(all(re$se > 0))
    expect_equal(as.vector(predict(m, type = "link")), log(m$mu[, 1]) - (if (count == "binomial") log1p(-m$mu[, 1]) else 0),
                 tolerance = 1e-8, ignore_attr = TRUE)
    # the profile of its variance has its maximum at the estimate
    ci <- confint(m, parm = "1|obs")
    expect_true(ci[1] < m$s2n[["1|obs"]] && ci[2] > m$s2n[["1|obs"]])
    # with covariates of the zero inflation: the constant one is a special case
    mz <- qpglmm(f[[count]], d, count, ziformula = ~x)
    expect_gte(mz$logLik, m$logLik - 1e-6)
    expect_true("1|obs" %in% names(mz$s2n))
  }
  # not for binary data; with the term in the formula, a message
  d$b <- as.integer(d$y > 0)
  expect_false("1|obs" %in% names(qpglmm(b ~ x + (1 | sp), d, "zeroinflated.binomial")$s2n))
  expect_message(try(pglmm(y ~ x + (1 | sp) + (1 | sp@site), overdispersed(1, "poisson"), "zeroinflated.poisson"), silent = TRUE),
                 "leave this term out")
})

test_that("weights of zero-inflated poisson models with 1|obs: the fit of repeated rows", {
  # (the effects of 1|obs were those of the sums over the copies of a row: fitted values up
  # to 17 times too large with a weight of 3)
  set.seed(47)
  n <- 300
  d <- data.frame(g = factor(rep(1:30, each = 10)), x = rnorm(n), o = rnorm(n, 0, 0.3), w = rep(1:3, 100))
  d$y <- rpois(n, exp(1 + d$o + 0.3 * d$x + rnorm(30, 0, 0.6)[d$g] + rnorm(n, 0, 0.8))) * rbinom(n, 1, 0.8)
  rows <- rep(seq_len(n), d$w)
  first <- match(seq_len(n), rows)
  fit <- function(data) {
    qpglmm(y ~ x + offset(o) + (1 | g), data, family = "zeroinflated.poisson", ziformula = ~ x, weights = "w")
  }
  m <- fit(d)
  r <- fit(transform(d[rows, ], w = 1))
  expect_equal(m$logLik, r$logLik, tolerance = 1e-7)
  expect_equal(unname(fitted(m)), unname(fitted(r))[first], tolerance = 1e-3)
  for (type in c("link", "response")) {
    a <- predict(m, type = type, se.fit = TRUE)
    b <- predict(r, type = type, se.fit = TRUE)
    expect_equal(as.vector(a$fit), as.vector(b$fit)[first], tolerance = 1e-3)
    expect_equal(unname(a$se.fit), unname(b$se.fit)[first], tolerance = 1e-3)
  }
  for (condVar in list("given", TRUE)) {
    a <- ranef(m, condVar = condVar)
    b <- ranef(r, condVar = condVar)
    expect_equal(a[["1|g"]][c("estimate", "se")], b[["1|g"]][c("estimate", "se")], tolerance = 1e-3)
    expect_equal(a[["1|obs"]][c("estimate", "se")], b[["1|obs"]][first, c("estimate", "se")], tolerance = 1e-3,
                 ignore_attr = TRUE)
  }
  # weights that are not integers: the posterior means of 1|obs by integration of one row
  d$w <- runif(n, 0.2, 2.5)
  m <- qpglmm(y ~ x + (1 | g), d, family = "zeroinflated.poisson", weights = "w")
  o <- ranef(m)[["1|obs"]]$estimate
  eta <- unname(predict(m, type = "link")) - o
  s <- m$ss[["1|obs"]]
  for (k in c(1:5, which(d$y == 0)[1:5])) {
    moment <- function(p) {
      f <- function(z) z^p * ((d$y[k] == 0) * m$zi + (1 - m$zi) * dpois(d$y[k], exp(eta[k] + z))) * dnorm(z, 0, s)
      sum(vapply(c(-1, 0), function(side) integrate(f, o[k] + 6 * s * side, o[k] + 6 * s * (side + 1), rel.tol = 1e-9)$value, 1))
    }
    expect_equal(o[k], moment(1) / moment(0), tolerance = 1e-5)
  }
})

test_that("the integral over 1|obs in zero-inflated models is accurate", {
  # (against steps 5 times smaller, and against integrate(); large counts, many
  # trials and means far from the data included)
  for (kind in c(0L, 2L)) {
    values <- if (kind == 0) {
      cbind(expand.grid(eta = seq(-6, 6, 1.5), y = c(0, 1, 5, 200)), size = 1)
    } else {
      subset(expand.grid(eta = seq(-6, 6, 1.5), y = c(0, 1, 10, 50), size = c(1, 10, 50)), y <= size)
    }
    zi <- 0.25
    evaluate <- function(sd, fineness, rows = seq_len(nrow(values))) {
      family_zi_obs_cpp(kind, values$eta[rows], values$y[rows], values$size[rows], log(zi), log(1 - zi),
                        log(zi * (1 - zi)), 1, sd^2, fineness)
    }
    for (sd in c(0.05, 0.6, 2, 5)) {
      now <- evaluate(sd, 1)
      fine <- evaluate(sd, 0.2)
      for (name in c("g", "w", "dw", "lz", "gz", "wz", "gs", "ws")) {
        expect_lt(max(abs(now[[name]] - fine[[name]]) / (1 + abs(fine[[name]]))), 1e-4)
      }
      expect_equal(now$logp, fine$logp, tolerance = 1e-9)
      expect_lt(abs(now$ls - fine$ls), 1e-5) # (a sum of large terms of both signs)
    }
    rows <- which(values$eta == 0 & values$y == 0 & values$size == values$size[1])
    count.density <- function(o) if (kind == 0) exp(-exp(o)) else stats::plogis(-o)
    marginal <- stats::integrate(function(o) count.density(o) * stats::dnorm(o, 0, 2), -30, 30, rel.tol = 1e-10,
                                 subdivisions = 1000)$value
    expect_equal(evaluate(2, 1, rows)$logp, log(zi + (1 - zi) * marginal), tolerance = 1e-8)
  }
})

test_that("the integral over 1|obs in zero-inflated models at extreme linear predictors", {
  # Newton steps to the mode went from one end of its bracket to the other
  # (binomial), or did not reach it (poisson with large means): NaN or Inf
  log_density <- function(kind, eta, y, size, s) {
    lp <- function(z) {
      (if (kind == 2L) {
        y * plogis(z + eta, log.p = TRUE) + (size - y) * plogis(-z - eta, log.p = TRUE)
      } else {
        y * (eta + z) - exp(eta + z)
      }) + dnorm(z, sd = s, log = TRUE)
    }
    slope <- function(z) y - (if (kind == 2L) size * plogis(eta + z) else exp(eta + z)) - z / s^2
    mode <- uniroot(slope, c(-200, 200), tol = 1e-12)$root
    f <- function(z) exp(lp(z) - lp(mode))
    I <- integrate(f, mode - 10 * s, mode, rel.tol = 1e-10)$value + integrate(f, mode, mode + 10 * s, rel.tol = 1e-10)$value
    L <- lp(mode) + log(I)
    if (y == 0) log(0.3 + 0.7 * exp(L)) else log(0.7) + L
  }
  cases <- rbind(data.frame(kind = 2L, eta = c(4, -4, 6, -8), y = c(0, 200, 0, 500), size = c(200, 200, 500, 500), s = 1),
                 data.frame(kind = 0L, eta = c(20, 40, 120, 30), y = c(0, 3, 0, 500), size = 1, s = c(1, 2, 5, 0.5)))
  for (i in seq_len(nrow(cases))) {
    z <- cases[i, ]
    f <- function(eta) family_zi_obs_cpp(z$kind, eta, z$y, z$size, log(0.3), log(0.7), log(0.21), 1, z$s^2)
    r <- f(z$eta)
    expect_true(all(is.finite(unlist(r))))
    expect_equal(r$logp, log_density(z$kind, z$eta, z$y, z$size, z$s), tolerance = 1e-8)
    expect_equal(r$g, (f(z$eta + 1e-4)$logp - f(z$eta - 1e-4)$logp) / 2e-4, tolerance = 1e-4)
  }
  # a fit that failed (NA/NaN gradient evaluation)
  set.seed(11)
  d <- data.frame(g = rep(1:20, each = 10), x = rnorm(200), o = rep(c(5, 0), 100))
  d$y <- rbinom(200, 500, plogis(d$o + 0.4 * d$x + rnorm(20, sd = 0.4)[d$g] + rnorm(200, sd = 0.6))) * rbinom(200, 1, 0.7)
  m <- qpglmm(cbind(y, 500 - y) ~ x + offset(o) + (1 | g), d, family = "zeroinflated.binomial")
  expect_equal(m$convcode, 0)
  expect_equal(as.numeric(m$logLik), -694.5928, tolerance = 1e-5)
})

test_that("the mean of the response is accurate when zi is close to one", {
  set.seed(120)
  d <- data.frame(g = factor(rep(1:30, each = 10)), x = rnorm(300), z = rnorm(300))
  d$y <- rpois(300, exp(0.6 + 0.3 * d$x + rnorm(30, sd = 0.6)[d$g])) * rbinom(300, 1, plogis(0.6 - d$z))
  m <- qpglmm(y ~ x + (1 | g), d, "poisson", ziformula = ~z, add.obs.re = FALSE)
  nd <- data.frame(x = 0, z = c(0, 60, 300))
  p <- predict(m, nd, re.form = NA, type = "response", interval = "confidence", se.fit = TRUE)
  mean.log <- m$B[1] + plogis(-(m$zi.coef[1] + m$zi.coef[2] * nd$z), log.p = TRUE)
  expect_equal(unname(log(p$fit[, 1])), unname(mean.log), tolerance = 1e-10)
  expect_true(all(is.finite(p$fit)) && all(p$fit[, "lower"] < p$fit[, 1] & p$fit[, 1] < p$fit[, "upper"]))
  # the delta method with the joint covariance matrix
  V <- rbind(cbind(m$B.cov, m$zi.Bcov), cbind(t(m$zi.Bcov), m$zi.cov))
  zi <- plogis(m$zi.coef[1] + m$zi.coef[2] * nd$z)
  D <- p$fit[, 1] * cbind(1, nd$x, -zi, -zi * nd$z)
  expect_equal(unname(p$se.fit), unname(sqrt(diag(D %*% V %*% t(D)))), tolerance = 1e-6)
})

test_that("marginaleffects has the uncertainty of zero inflation", {
  skip_if_not_installed("marginaleffects")
  old <- options(marginaleffects_model_classes = "communityPGLMM")
  on.exit(options(old))
  set.seed(121)
  d <- data.frame(g = factor(rep(1:30, each = 10)), x = rnorm(300), z = rnorm(300))
  d$y <- rpois(300, exp(0.6 + 0.3 * d$x + rnorm(30, sd = 0.6)[d$g])) * rbinom(300, 1, plogis(0.6 - d$z))
  nd <- data.frame(x = c(0, 1), z = c(-1, 2), g = d$g[1])
  for (zf in list(~z, ~1)) {
    m <- qpglmm(y ~ x + (1 | g), d, "zeroinflated.poisson", ziformula = zf, add.obs.re = FALSE)
    for (type in c("response", "link", "zprob", "conditional")) {
      p <- predict(m, newdata = nd, re.form = NA, type = type, se.fit = TRUE)
      a <- as.data.frame(quiet(marginaleffects::predictions(m, newdata = nd, re.form = NA, type = type)))
      expect_equal(a$estimate, unname(p$fit[, 1]), tolerance = 1e-8)
      expect_equal(a$std.error, unname(p$se.fit), tolerance = 1e-4)
    }
  }
})

test_that("deviance residuals of zero-inflated models have the sign of y - mu", {
  set.seed(4)
  d <- data.frame(g = gl(20, 10), x = rnorm(200))
  d$y <- rpois(200, exp(1 + 0.3 * d$x + rnorm(20, 0, 0.4)[d$g])) * rbinom(200, 1, 0.6)
  m <- qpglmm(y ~ x + (1 | g), data = d, family = "poisson", ziformula = ~1)
  mu <- as.vector(m$mu)
  r <- unname(residuals(m))
  # (some between the mean (1 - zi) mu of y and mu, where the sign was wrong)
  expect_true(any(d$y > 0 & d$y < mu & d$y > unname(fitted(m))))
  expect_equal(r > 0, d$y > mu)
  # the density of y > 0 is the largest at mu = y: the residuals increase with y
  fam <- pglmm_family_spec("zeroinflated.poisson")$glm.family(m$zi)
  expect_equal(r^2, fam$dev.resids(d$y, mu, 1))
})
