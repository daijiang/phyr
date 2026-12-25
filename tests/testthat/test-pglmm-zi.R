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
                REML = FALSE)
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
              REML = FALSE)
  # (it was only available with bayes = TRUE)
  expect_equal(m$family, "zeroinflated.binomial")
  expect_gt(m$zi, 0.1)
  # proportions with the numbers of trials as weights: the same model
  mw <- qpglmm(p ~ x + (1 | sp__), d, "zeroinflated.binomial", cov_ranef = list(sp = phy),
               REML = FALSE, weights = n)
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
               REML = TRUE)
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
                REML = FALSE)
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
  p <- qpglmm(count ~ spp + mined + (1 | site), S, family = "zeroinflated.poisson", ziformula = ~mined, REML = TRUE)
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
                REML = FALSE)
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
