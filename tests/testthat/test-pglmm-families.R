# Families with a dispersion parameter, fitted with the Laplace approximation
# (bayes = FALSE) or INLA: negative binomial (family = "nbinomial") and Gamma
# (family = "Gamma", log link)

## negative binomial ----
nb_data <- function(seed, nsp = 30, nsite = 8, n = 200) {
  set.seed(seed)
  phy <- ape::rcoal(nsp, tip.label = paste0("sp", 1:nsp))
  # covariance matrix of the tips with a determinant of one, to simulate the
  # data (Cs), and standardized as by pglmm() (mean diagonal of one; the
  # correlation matrix of the tree), for glmmTMB (C)
  Cs <- ape::vcv(phy)
  Cs <- Cs / max(diag(Cs))
  Cs <- Cs * exp(-as.numeric(determinant(Cs)$modulus) / nsp)
  C <- ape::vcv(phy, corr = TRUE)
  d <- expand.grid(sp = phy$tip.label, site = paste0("site", 1:nsite), stringsAsFactors = FALSE)
  d <- d[sample(nrow(d), n), ]
  rownames(d) <- NULL
  d$x <- rnorm(nrow(d))
  i <- match(d$sp, phy$tip.label)
  eta <- 1 + 0.4 * d$x + 0.5 * as.vector(t(chol(Cs)) %*% rnorm(nsp))[i] +
    rnorm(nsp, sd = 0.5)[i] + rnorm(nsite, sd = 0.5)[match(d$site, unique(d$site))]
  d$y <- rnbinom(nrow(d), mu = exp(eta), size = 2)
  d$spf <- factor(d$sp, levels = phy$tip.label)
  d$g <- factor(1)
  list(d = d, phy = phy, C = C, Cs = Cs, eta = eta)
}

nb <- nb_data(3) # no variance estimate on the boundary

dn <- nb$d

test_that("negative binomial pglmm agrees with glmmTMB", {
  skip_on_cran()
  skip_if_not_installed("glmmTMB")
  C <- nb$C
  nlev <- c(nlevels(dn$spf), nlevels(dn$spf), length(unique(dn$site)))
  for (reml in c(TRUE, FALSE)) {
    tm <- glmmTMB::glmmTMB(y ~ x + (1 | spf) + propto(0 + spf | g, C) + (1 | site), data = dn,
                           family = glmmTMB::nbinom2, REML = reml)
    th <- tm$fit$par[names(tm$fit$par) == "theta"]
    s2 <- c(exp(2 * th[1]), exp(th[2]), exp(2 * th[3])) # propto(): log of the variance
    expect_true(all(s2 > 0.1))
    for (sparse in c(FALSE, TRUE)) {
      m <- pglmm(y ~ x + (1 | sp__) + (1 | site), data = dn, family = "nbinomial",
                 cov_ranef = list(sp = nb$phy), REML = reml, sparse = sparse)
      expect_identical(m$method, "Laplace")
      expect_lt(abs(m$logLik - as.numeric(logLik(tm))), 1e-4)
      expect_lt(max(abs(m$B - glmmTMB::fixef(tm)$cond)), 1e-3)
      expect_lt(abs(m$theta / sigma(tm) - 1), 1e-3)
      expect_equal(sigma(m), m$theta)
      expect_lt(max(abs(m$s2r[c("1|sp", "1|sp__", "1|site")] / s2 - 1)), 1e-3)
      expect_equal(m$AIC, -2 * m$logLik + 2 * 6) # 2 fixed effects, 3 variances, theta
    }
    if (reml) next
    # ML: standard errors of the fixed effects (with theta in the Hessian)
    expect_lt(max(abs(m$B.se / sqrt(diag(vcov(tm)$cond)) - 1)), 1e-4)
    expect_equal(m$AIC, AIC(tm), tolerance = 1e-6)
    # conditional modes and their standard deviations given the parameters
    # (from the Hessian of TMB; glmmTMB's own condsd includes the uncertainty
    # of the parameters)
    env <- tm$obj$env
    ib <- which(names(env$par)[env$random] == "b")
    b <- env$last.par.best[env$random][ib]
    se <- sqrt(diag(solve(as.matrix(env$spHess(env$last.par.best, random = TRUE))[ib, ib])))
    blk <- split(seq_along(b), rep(1:3, nlev))
    lev <- list(levels(dn$spf), levels(dn$spf), levels(factor(dn$site)))
    r <- ranef(m, condVar = "given")
    expect_named(r, c("1|sp", "1|sp__", "1|site"))
    for (k in 1:3) {
      e <- r[[k]]
      j <- blk[[k]][match(as.character(e[[if (k < 3) "sp" else "site"]]), lev[[k]])]
      expect_false(anyNA(j))
      expect_lt(max(abs(e$estimate - b[j])), 1e-3)
      expect_lt(max(abs(e$se / se[j] - 1)), 1e-3)
    }
  }

  # pglmm_compare(): one observation per species
  set.seed(8)
  phy <- nb$phy
  dc <- data.frame(x = rnorm(length(phy$tip.label)), row.names = phy$tip.label)
  dc$y <- rnbinom(nrow(dc), mu = exp(1.5 + 0.5 * dc$x + as.vector(t(chol(nb$Cs)) %*% rnorm(nrow(dc)))),
                  size = 3)
  dc$spf <- factor(rownames(dc), levels = phy$tip.label)
  dc$g <- factor(1)
  z <- pglmm_compare(y ~ x, family = "nbinomial", data = dc, phy = phy, REML = TRUE)
  tm <- glmmTMB::glmmTMB(y ~ x + propto(0 + spf | g, C), data = dc, family = glmmTMB::nbinom2,
                         REML = TRUE)
  expect_gt(z$s2n[[1]], 0.1)
  expect_lt(abs(z$logLik - as.numeric(logLik(tm))), 1e-4)
  expect_lt(max(abs(z$B - glmmTMB::fixef(tm)$cond)), 1e-3)
  expect_lt(abs(z$theta / sigma(tm) - 1), 1e-3)
  expect_lt(abs(z$s2n[[1]] / exp(tm$fit$par[["theta"]]) - 1), 1e-3)
})

test_that("negative binomial models of very large counts have the derivative in the dispersion", {
  # (counts above 1e6 use dnbinom(); without the derivative in phi, the
  # standard errors came from second differences of log L, 13% too small)
  Y <- c(0, 3, 2e6, 5e7, 120, 4e6)
  lp <- phyr:::pglmm_family_spec("nbinomial")$laplace(Y, NULL)
  e <- log(c(1, 4, 3e6, 2e7, 100, 5e6))
  for (q in c(1e-3, 0.3, 2)) {
    d <- lp$dphi(e, q)
    expect_false(is.null(d))
    # (log p is about 1e8: larger steps for its differences)
    hq <- 1e-3 * q
    expect_equal(d$lphi, (lp$fam(e, q + hq)$logp - lp$fam(e, q - hq)$logp) / (2 * hq), tolerance = 1e-3)
  }
  # the same values as the sums of the small counts
  Ys <- c(0, 3, 17, 250)
  es <- log(c(1, 4, 10, 200))
  big <- phyr:::pglmm_family_spec("nbinomial")$laplace(c(Ys, 2e6), NULL)$dphi(c(es, log(2e6)), 0.4)
  small <- phyr:::pglmm_family_spec("nbinomial")$laplace(Ys, NULL)$dphi(es, 0.4)
  one <- phyr:::pglmm_family_spec("nbinomial")$laplace(2e6, NULL)$dphi(log(2e6), 0.4)
  expect_equal(big$lphi, small$lphi + one$lphi, tolerance = 1e-7)
})

test_that("negative binomial pglmm is close to glmer.nb", {
  skip_on_cran() # (compares with another package)
  skip_if_not_installed("lme4")
  # glmer.nb() maximizes a slightly different Laplace approximation (lme4's
  # approximation for the non-canonical log link of the negative binomial):
  # the estimates are close, but not the same as those of pglmm() and
  # glmmTMB(); the largest difference is in the intercept (about 0.1 of its
  # standard error)
  m <- pglmm(y ~ x + (1 | sp) + (1 | site), data = dn, family = "nbinomial", REML = FALSE)
  gn <- quiet(lme4::glmer.nb(y ~ x + (1 | sp) + (1 | site), data = dn))
  vc <- as.data.frame(lme4::VarCorr(gn))
  expect_lt(abs(m$theta / lme4::getME(gn, "glmer.nb.theta") - 1), 0.01)
  expect_lt(max(abs(m$s2r[c("1|sp", "1|site")] / vc$vcov[match(c("sp", "site"), vc$grp)] - 1)), 0.03)
  expect_lt(abs(m$B[2] - lme4::fixef(gn)[2]), 0.01)
  expect_lt(abs(m$B[1] - lme4::fixef(gn)[1]), 0.2 * m$B.se[1])
})

test_that("negative binomial models of data without overdispersion are poisson models", {
  set.seed(4)
  du <- dn
  du$y <- rbinom(nrow(du), 10, plogis(nb$eta - 2)) # underdispersed counts: theta = Inf
  for (reml in c(TRUE, FALSE)) {
    m <- pglmm(y ~ x + (1 | sp__) + (1 | site), data = du, family = "nbinomial",
               cov_ranef = list(sp = nb$phy), REML = reml)
    mp <- quiet(pglmm(y ~ x + (1 | sp__) + (1 | site), data = du, family = "poisson",
                      cov_ranef = list(sp = nb$phy), REML = reml, method = "Laplace",
                      add.obs.re = FALSE))
    expect_identical(m$theta, Inf)
    expect_lt(abs(m$logLik - mp$logLik), 1e-6)
    expect_lt(max(abs(m$B - mp$B)), 1e-4)
    expect_equal(m$AIC, mp$AIC + 2)
    expect_identical(family(m)$family, "poisson")
    expect_true(all(is.finite(residuals(m))))
  }
})

test_that("methods of negative binomial models", {
  expect_error(pglmm(y ~ x + (1 | sp) + (1 | site), data = dn, family = "nbinomial", method = "PQL"),
               "only available with method")
  m <- pglmm(y ~ x + (1 | sp__) + (1 | site), data = dn, family = "nbinomial",
             cov_ranef = list(sp = nb$phy))
  expect_named(m$ss, c("1|sp", "1|sp__", "1|site")) # no observation-level term
  expect_true(is.finite(m$theta) && m$theta > 0)
  expect_output(print(m), "negative binomial data fit by Laplace approximation")
  expect_output(print(m), "Dispersion parameter of the negative binomial distribution")
  expect_s3_class(logLik(m), "logLik")
  expect_identical(attr(logLik(m), "df"), 6)

  mu <- fitted(m)
  expect_equal(mu, exp(pglmm_predicted_values(m)$Y_hat), ignore_attr = TRUE)
  expect_equal(unname(predict(m, newdata = dn[1:5, ], type = "response")[, 1]), mu[1:5], ignore_attr = TRUE)
  expect_equal(residuals(m, type = "response"), dn$y - mu)
  dev <- MASS::negative.binomial(m$theta)$dev.resids(dn$y, mu, rep(1, nrow(dn)))
  expect_equal(residuals(m), sign(dn$y - mu) * sqrt(dev))
  expect_match(family(m)$family, "Negative Binomial")

  for (re.form in list(NULL, NA)) {
    sim <- simulate(m, nsim = 3, seed = 1, re.form = re.form)
    expect_equal(dim(sim), c(nrow(dn), 3))
    expect_true(all(sim >= 0 & sim == round(sim)))
  }
  # simulated counts have the variance mu + mu^2 / theta
  sim <- as.matrix(simulate(m, nsim = 2000, seed = 1))
  i <- which.max(mu)
  expect_lt(abs(var(sim[i, ]) / (mu[i] + mu[i]^2 / m$theta) - 1), 0.15)

  lrt <- pglmm_profile_LRT(m, re.number = 2)
  expect_gt(lrt$LR, 0)
  r <- ranef(m, condVar = TRUE)
  expect_true(all(sapply(r, function(e) all(is.finite(e$se) & e$se > 0))))
})

test_that("negative binomial models with bayes = TRUE", {
  skip_on_cran()
  skip_if_no_inla()
  m <- pglmm(y ~ x + (1 | sp__) + (1 | site), data = dn, family = "nbinomial",
             cov_ranef = list(sp = nb$phy), REML = FALSE)
  b <- quiet(pglmm(y ~ x + (1 | sp__) + (1 | site), data = dn, family = "nbinomial",
                   cov_ranef = list(sp = nb$phy), bayes = TRUE))
  expect_lt(abs(log(b$theta / m$theta)), 0.2)
  expect_true(b$theta.ci[1, 1] < b$theta && b$theta < b$theta.ci[1, 2])
  expect_named(b$s2r, c("1|sp", "1|sp__", "1|site"))
  expect_output(print(b), "negative binomial data fit by Bayesian INLA")
  expect_output(print(b), "Dispersion parameter")
  sim <- simulate(b, nsim = 2, seed = 1)
  expect_true(all(sim >= 0 & sim == round(sim)))

  bz <- quiet(pglmm(y ~ x + (1 | sp__) + (1 | site), data = dn, family = "zeroinflated.nbinomial",
                    cov_ranef = list(sp = nb$phy), bayes = TRUE))
  expect_lt(bz$zi, 0.1) # no zero inflation in the data
  expect_lt(abs(log(bz$theta / m$theta)), 0.2)
  expect_named(bz$s2r, c("1|sp", "1|sp__", "1|site"))
  expect_output(print(bz), "for zero-inflated negative binomial data fit by Bayesian INLA")

  # methods of zero-inflated models fitted with bayes = TRUE: the mean of y is
  # (1 - zi) times the fitted values of INLA
  dz <- dn
  dz$y[sample(nrow(dz), 60)] <- 0
  bzp <- quiet(pglmm(y ~ x + (1 | sp) + (1 | site), data = dz, family = "zeroinflated.nbinomial",
                     bayes = TRUE))
  expect_gt(bzp$zi, 0.1)
  expect_equal(fitted(bzp), (1 - bzp$zi) * bzp$mu[, 1], ignore_attr = TRUE)
  mz <- qpglmm(y ~ x + (1 | sp) + (1 | site), data = dz, family = "zeroinflated.nbinomial")
  expect_gt(cor(log(fitted(bzp)), log(fitted(mz))), 0.95)
  expect_equal(bzp$zi, mz$zi, tolerance = 0.2)
  expect_identical(family(bzp)$family, "zeroinflated.nbinomial")
  expect_equal(residuals(bzp, type = "response"), dz$y - fitted(bzp))
  expect_true(all(is.finite(residuals(bzp))))
  sim <- simulate(bzp, nsim = 200, seed = 1)
  expect_true(all(sim == round(sim)))
  expect_equal(mean(sim == 0), mean(dz$y == 0), tolerance = 0.15)
  expect_s3_class(plot_bayes(b), "ggplot")
  expect_s3_class(plot_bayes(bzp), "ggplot")
})

## Gamma ----

make_gamma_data <- function(seed = 21, nsp = 30, nsite = 8, shape = 3) {
  set.seed(seed)
  phy <- ape::rcoal(nsp, tip.label = paste0("sp", seq_len(nsp)))
  d <- expand.grid(sp = phy$tip.label, site = paste0("s", seq_len(nsite)), stringsAsFactors = FALSE)
  d$x <- rnorm(nrow(d))
  d$area <- runif(nrow(d), 0.5, 2)
  C1 <- ape::vcv(phy)
  C1 <- C1 / max(C1)
  i <- match(d$sp, phy$tip.label)
  eta <- 0.5 + 0.4 * d$x + 0.6 * as.vector(t(chol(C1)) %*% rnorm(nsp))[i] + rnorm(nsp, sd = 0.4)[i] +
    rnorm(nsite, sd = 0.3)[match(d$site, unique(d$site))]
  d$bm <- rgamma(nrow(d), shape = shape, rate = shape / exp(eta))
  d$bm.area <- rgamma(nrow(d), shape = shape, rate = shape / (d$area * exp(eta)))
  d$spf <- factor(d$sp, levels = phy$tip.label)
  d$g <- factor(1)
  C <- C1 / mean(diag(C1)) # standardized as by pglmm()
  list(d = d, phy = phy, C = C)
}

gd <- make_gamma_data()

test_that("Gamma pglmm gives the same fits as glmmTMB", {
  skip_on_cran() # (compares with another package)
  skip_if_not_installed("glmmTMB")
  d <- gd$d
  C <- gd$C
  for (reml in c(FALSE, TRUE)) {
    m <- qpglmm(bm ~ x + (1 | sp__) + (1 | site), data = d, family = "Gamma",
                cov_ranef = list(sp = gd$phy), REML = reml)
    tm <- glmmTMB::glmmTMB(bm ~ x + (1 | spf) + propto(0 + spf | g, C) + (1 | site), data = d,
                           family = Gamma(link = "log"), REML = reml)
    expect_equal(m$method, "Laplace")
    expect_equal(m$logLik, as.numeric(logLik(tm)), tolerance = 1e-7)
    expect_equal(as.vector(m$B), unname(glmmTMB::fixef(tm)$cond), tolerance = 1e-4)
    expect_equal(m$shape, 1 / sigma(tm)^2, tolerance = 1e-4)
    th <- tm$fit$par[names(tm$fit$par) == "theta"] # (1|spf), propto (log variance), (1|site)
    expect_equal(unname(m$s2r[c("1|sp", "1|sp__", "1|site")]),
                 unname(c(exp(2 * th[1]), exp(th[2]), exp(2 * th[3]))), tolerance = 1e-3)
    if (!reml) {
      expect_equal(as.vector(m$B.se), unname(sqrt(diag(vcov(tm)$cond))), tolerance = 1e-3)
    }
  }
  # with an offset
  mo <- qpglmm(bm.area ~ x + offset(log(area)) + (1 | sp__) + (1 | site), data = d, family = "Gamma",
               cov_ranef = list(sp = gd$phy), REML = FALSE)
  to <- glmmTMB::glmmTMB(bm.area ~ x + offset(log(area)) + (1 | spf) + propto(0 + spf | g, C) + (1 | site),
                         data = d, family = Gamma(link = "log"))
  expect_equal(mo$logLik, as.numeric(logLik(to)), tolerance = 1e-7)
})

test_that("pglmm_compare fits Gamma models", {
  skip_if_not_installed("glmmTMB")
  skip_on_cran()
  set.seed(5)
  n <- 60
  phy <- ape::rcoal(n, tip.label = paste0("t", seq_len(n)))
  C1 <- ape::vcv(phy)
  C1 <- C1 / max(C1)
  x <- rnorm(n)
  y <- rgamma(n, shape = 4, rate = 4 / exp(1 + 0.5 * x + as.vector(t(chol(C1)) %*% rnorm(n))))
  d <- data.frame(x = x, y = y, row.names = phy$tip.label)
  z <- suppressMessages(pglmm_compare(y ~ x, family = "Gamma", data = d, phy = phy, REML = TRUE))
  C <- C1 / mean(diag(C1))
  d$spf <- factor(rownames(d), levels = phy$tip.label)
  d$g <- factor(1)
  tm <- glmmTMB::glmmTMB(y ~ x + propto(0 + spf | g, C), data = d, family = Gamma(link = "log"),
                         REML = TRUE)
  expect_equal(z$logLik, as.numeric(logLik(tm)), tolerance = 1e-6)
  expect_equal(as.vector(z$B), unname(glmmTMB::fixef(tm)$cond), tolerance = 1e-3)
  expect_equal(z$shape, 1 / sigma(tm)^2, tolerance = 1e-3)
})

test_that("methods work with Gamma models", {
  d <- gd$d
  m <- qpglmm(bm ~ x + (1 | sp__) + (1 | site), data = d, family = "gamma",
              cov_ranef = list(sp = gd$phy), REML = FALSE)
  expect_equal(m$family, "Gamma") # "gamma" is the same family
  expect_true(m$shape > 0)
  expect_equal(fitted(m), unname(exp(predict(m)[, 1])), ignore_attr = TRUE)
  r <- residuals(m)
  expect_equal(r^2, Gamma()$dev.resids(d$bm, fitted(m), rep(1, nrow(d))))
  expect_equal(sign(r), sign(d$bm - fitted(m)))
  expect_equal(residuals(m, type = "response"), d$bm - fitted(m))
  expect_equal(family(m)$family, "Gamma")
  expect_equal(family(m)$link, "log")
  # parameters: 2 fixed effects, 3 variances and the shape
  expect_equal(attr(logLik(m), "df"), 6)
  expect_equal(m$AIC, -2 * m$logLik + 2 * 6)
  s <- simulate(m, nsim = 3, seed = 1)
  expect_equal(dim(s), c(nrow(d), 3L))
  expect_true(all(s > 0))
  s0 <- simulate(m, nsim = 2, seed = 1, re.form = NA)
  expect_true(all(s0 > 0))
  r <- ranef(m, condVar = TRUE)
  expect_true(all(c("1|sp", "1|sp__", "1|site") %in% names(r)))
  expect_output(print(m), "Shape parameter of the Gamma distribution")
  expect_output(print(m), "Gamma data fit by Laplace approximation")
  lrt <- pglmm_profile_LRT(m, re.number = 3)
  expect_true(lrt$LR >= 0)
  nd <- d[1:4, ]
  expect_equal(unname(predict(m, newdata = nd, type = "response")[, 1]), fitted(m)[1:4],
               tolerance = 1e-8, ignore_attr = TRUE)
})

test_that("Gamma models give errors when not supported", {
  d <- gd$d
  expect_error(qpglmm(bm ~ x + (1 | sp__), data = d, family = "Gamma", cov_ranef = list(sp = gd$phy),
                      method = "PQL"), "only available with method = \"Laplace\"")
  d$bm[1] <- 0
  expect_error(qpglmm(bm ~ x + (1 | sp__), data = d, family = "Gamma", cov_ranef = list(sp = gd$phy)),
               "larger than zero")
  # (Gamma models are also fitted with bayes = TRUE: the same check of the response)
  skip_if_no_inla()
  expect_error(qpglmm(bm ~ x + (1 | sp__), data = d, family = "Gamma", cov_ranef = list(sp = gd$phy),
                      bayes = TRUE), "larger than zero")
})

test_that("binomial models with the probit and cloglog links", {
  skip_on_cran() # (compares with another package)
  # derivatives of the log density in eta (finite differences)
  for (lk in c("logit", "probit", "cloglog")) {
    f <- phyr:::pglmm_family_spec(structure("binomial", link = lk))$laplace(c(0, 1, 3, 2), c(1, 1, 5, 4))$fam
    for (eta in c(-4, -0.5, 1, 3)) {
      e <- rep(eta, 4)
      h <- 1e-5
      k <- f(e)
      expect_equal(k$w, -(f(e + h)$g - f(e - h)$g) / (2 * h), tolerance = 1e-6)
      expect_equal(k$dw, (f(e + h)$w - f(e - h)$w) / (2 * h), tolerance = 1e-5)
      expect_true(all(k$w > 0))
    }
  }
  set.seed(3)
  nsp <- 40
  phy <- ape::rcoal(nsp, tip.label = paste0("sp", 1:nsp))
  d <- expand.grid(sp = phy$tip.label, site = paste0("s", 1:6), stringsAsFactors = FALSE)
  d$x <- rnorm(nrow(d))
  d$area <- runif(nrow(d), 0.5, 2)
  u <- as.numeric(t(chol(ape::vcv(phy))) %*% rnorm(nsp, sd = 0.5))
  eta <- -0.5 + 0.4 * d$x + log(d$area) + u[match(d$sp, phy$tip.label)]
  d$pa <- rbinom(nrow(d), 1, 1 - exp(-exp(eta)))
  m <- qpglmm(pa ~ x + offset(log(area)) + (1 | sp__) + (1 | site), d, binomial(link = "cloglog"),
              cov_ranef = list(sp = phy), REML = FALSE, add.obs.re = FALSE)
  expect_identical(m$method, "Laplace")
  expect_identical(family(m)$link, "cloglog")
  expect_output(print(m), "binomial \\(cloglog link\\)")
  expect_equal(as.vector(fitted(m)), as.vector(1 - exp(-exp(predict(m)[, 1]))), tolerance = 1e-8)
  nd <- d[1:4, ]
  expect_equal(as.vector(predict(m, newdata = nd, type = "response", re.form = NA)),
               1 - exp(-exp(as.vector(cbind(1, nd$x) %*% m$B) + log(nd$area))), tolerance = 1e-8)
  expect_equal(dim(simulate(m, nsim = 2)), c(nrow(d), 2))
  if (requireNamespace("glmmTMB", quietly = TRUE)) {
    C <- ape::vcv(phy)
    C <- C / mean(diag(C)) # standardized as by pglmm()
    d$spf <- factor(d$sp, levels = phy$tip.label)
    d$g <- factor(1)
    for (lk in c("cloglog", "probit")) {
      f <- if (lk == "cloglog") pa ~ x + offset(log(area)) else pa ~ x
      p <- qpglmm(update(f, . ~ . + (1 | sp__) + (1 | site)), d, binomial(link = lk),
                  cov_ranef = list(sp = phy), REML = FALSE, add.obs.re = FALSE)
      g <- glmmTMB::glmmTMB(update(f, . ~ . + (1 | spf) + propto(0 + spf | g, C) + (1 | site)), data = d,
                            family = binomial(link = lk))
      expect_equal(p$logLik, as.numeric(logLik(g)), tolerance = 1e-6)
      expect_equal(unname(p$B[, 1]), unname(glmmTMB::fixef(g)$cond), tolerance = 1e-4)
      expect_equal(unname(p$B.se[, 1]), unname(sqrt(diag(vcov(g)$cond))), tolerance = 1e-3)
    }
  }
  expect_error(pglmm(pa ~ x + (1 | sp__), d, binomial(link = "cauchit"), cov_ranef = list(sp = phy)),
               "not available for family")
  expect_error(pglmm(pa ~ x + (1 | sp__), d, binomial(link = "cloglog"), cov_ranef = list(sp = phy),
                     method = "PQL"), "only available with method")
})

test_that("beta-binomial models: as glmmTMB(family = betabinomial())", {
  skip_on_cran() # (compares with another package)
  # log density and derivatives (finite differences), with the sums over the counts
  Y <- c(0, 1, 3, 5, 2, 0, 7)
  size <- c(1, 4, 5, 5, 4, 3, 10)
  lp <- phyr:::pglmm_family_spec("betabinomial")$laplace(Y, size)
  e <- c(-2, -0.5, 0, 1, 3, 0.2, 1.5)
  h <- 1e-5
  for (q in c(0.05, 0.5, 2)) {
    k <- lp$fam(e, q)
    p <- plogis(e)
    expect_equal(k$logp, sum(lbeta(Y + p / q, size - Y + (1 - p) / q) - lbeta(p / q, (1 - p) / q)),
                 tolerance = 1e-12)
    expect_equal(k$w, -(lp$fam(e + h, q)$g - lp$fam(e - h, q)$g) / (2 * h), tolerance = 1e-6)
    expect_equal(k$dw, (lp$fam(e + h, q)$w - lp$fam(e - h, q)$w) / (2 * h), tolerance = 1e-6)
    d <- lp$dphi(e, q)
    hq <- 1e-6 * q
    expect_equal(d$lphi, (lp$fam(e, q + hq)$logp - lp$fam(e, q - hq)$logp) / (2 * hq), tolerance = 1e-5)
    expect_equal(d$wphi, (lp$fam(e, q + hq)$w - lp$fam(e, q - hq)$w) / (2 * hq), tolerance = 1e-5)
  }
  set.seed(8)
  nsp <- 40
  phy <- ape::rcoal(nsp, tip.label = paste0("sp", 1:nsp))
  d <- expand.grid(sp = phy$tip.label, site = paste0("s", 1:6), stringsAsFactors = FALSE)
  d$x <- rnorm(nrow(d))
  u <- as.numeric(t(chol(ape::vcv(phy))) %*% rnorm(nsp, sd = 0.5))
  p <- plogis(-0.3 + 0.4 * d$x + u[match(d$sp, phy$tip.label)])
  d$n <- sample(2:8, nrow(d), replace = TRUE)
  d$succ <- rbinom(nrow(d), d$n, rbeta(nrow(d), p * 3, (1 - p) * 3))
  d$fail <- d$n - d$succ
  m <- qpglmm(cbind(succ, fail) ~ x + (1 | sp__) + (1 | site), d, "betabinomial",
              cov_ranef = list(sp = phy), REML = FALSE)
  expect_identical(m$method, "Laplace")
  expect_true(m$phi > 0 && m$phi < 100)
  expect_output(print(m), "beta-binomial")
  expect_output(print(m), "Precision parameter")
  # proportions with the numbers of trials as weights: the same model
  d$prop <- d$succ / d$n
  mw <- qpglmm(prop ~ x + (1 | sp__) + (1 | site), d, "betabinomial", cov_ranef = list(sp = phy),
               REML = FALSE, weights = n)
  expect_equal(mw$logLik, m$logLik, tolerance = 1e-8)
  # methods: probabilities, residuals, simulations of successes
  expect_true(all(fitted(m) > 0 & fitted(m) < 1))
  expect_length(residuals(m), nrow(d))
  expect_true(all(is.finite(residuals(m))))
  s <- simulate(m, nsim = 2)
  expect_true(all(s >= 0 & s <= d$n))
  expect_error(pglmm(pa ~ x + (1 | sp__), transform(d, pa = as.numeric(succ > 0)), "betabinomial",
                     cov_ranef = list(sp = phy)), "numbers of trials larger than one")
  skip_if_not_installed("glmmTMB")
  C <- ape::vcv(phy)
  C <- C / mean(diag(C)) # standardized as by pglmm()
  d$spf <- factor(d$sp, levels = phy$tip.label)
  d$g <- factor(1)
  g <- glmmTMB::glmmTMB(cbind(succ, fail) ~ x + (1 | spf) + propto(0 + spf | g, C) + (1 | site), data = d,
                        family = glmmTMB::betabinomial())
  if (is.finite(as.numeric(logLik(g)))) expect_equal(m$logLik, as.numeric(logLik(g)), tolerance = 1e-6)
  expect_equal(unname(m$B[, 1]), unname(glmmTMB::fixef(g)$cond), tolerance = 1e-4)
  expect_equal(unname(m$B.se[, 1]), unname(sqrt(diag(vcov(g)$cond))), tolerance = 1e-3)
  expect_equal(m$phi, sigma(g), tolerance = 1e-3)
  expect_equal(sigma(m), sigma(g), tolerance = 1e-3)
})

test_that("deviance residuals of beta and beta-binomial models are from the maximum of the log density", {
  # the saturated log density is the maximum over the mean, which is not at
  # mu = y: at mu = y, it could be below that at the fitted mean, so that the
  # residuals were 0 for many observations
  phi <- 4
  y <- c(0.994, 0.5, 0.02, 0.3, 1e-6)
  mu <- c(0.873, 0.4, 0.1, 0.3, 0.2)
  llb <- function(y, m) dbeta(y, m * phi, (1 - m) * phi, log = TRUE)
  sat <- vapply(y, function(yi) optimize(function(m) llb(yi, m), c(1e-12, 1 - 1e-12), maximum = TRUE,
                                         tol = 1e-12)$objective, 0)
  dr <- phyr:::pglmm_beta_family(phi)$dev.resids(y, mu, 2)
  expect_equal(dr, 2 * 2 * (sat - llb(y, mu)), tolerance = 1e-8)
  expect_true(all(dr > 0))
  expect_gt(2 * (llb(0.994, 0.873) - llb(0.994, 0.994)), 0) # (above the density at mu = y)
  n <- c(7, 7, 10, 3, 5)
  k <- c(0, 3, 10, 1, 4)
  llbb <- function(k, n, p) lbeta(k + p * phi, n - k + (1 - p) * phi) - lbeta(p * phi, (1 - p) * phi)
  satb <- vapply(seq_along(k), function(i) {
    if (k[i] %in% c(0, n[i])) return(0)
    optimize(function(p) llbb(k[i], n[i], p), c(1e-12, 1 - 1e-12), maximum = TRUE, tol = 1e-12)$objective
  }, 0)
  expect_equal(phyr:::pglmm_betabinomial_family(phi)$dev.resids(k / n, mu, n),
               2 * (satb - llbb(k, n, mu)), tolerance = 1e-8)
  # fitted models: no residual is 0
  set.seed(9)
  d <- expand.grid(sp = paste0("sp", 1:20), site = paste0("s", 1:10), stringsAsFactors = FALSE)
  d$x <- rnorm(nrow(d))
  m0 <- plogis(0.5 + 0.4 * d$x + rnorm(20, sd = 0.5)[as.integer(factor(d$sp))])
  d$yb <- rbeta(nrow(d), m0 * 4, (1 - m0) * 4)
  m <- pglmm(yb ~ x + (1 | sp) + (1 | site), d, "beta")
  expect_true(all(residuals(m) != 0))
  d$n <- 7
  d$k <- rbinom(nrow(d), 7, rbeta(nrow(d), m0 * 4, (1 - m0) * 4))
  mb <- pglmm(cbind(k, n - k) ~ x + (1 | sp) + (1 | site), d, "betabinomial")
  expect_true(all(residuals(mb) != 0))
})

test_that("beta models: as glmmTMB(family = beta_family())", {
  skip_on_cran() # (compares with another package)
  Y <- c(0.1, 0.5, 0.93, 0.02, 0.7, 0.33)
  wt <- c(1, 2, 0.5, 1, 1, 3)
  lp <- phyr:::pglmm_family_spec("beta")$laplace(Y, NULL, wt)
  e <- c(-2, 0, 2.5, -3, 0.8, -0.4)
  h <- 1e-5
  for (q in c(0.05, 0.2, 1)) {
    k <- lp$fam(e, q)
    mu <- plogis(e)
    expect_equal(k$logp, sum(wt * dbeta(Y, mu / q, (1 - mu) / q, log = TRUE)), tolerance = 1e-12)
    expect_equal(k$w, -(lp$fam(e + h, q)$g - lp$fam(e - h, q)$g) / (2 * h), tolerance = 1e-6)
    expect_equal(k$dw, (lp$fam(e + h, q)$w - lp$fam(e - h, q)$w) / (2 * h), tolerance = 1e-6)
    d <- lp$dphi(e, q)
    hq <- 1e-6 * q
    expect_equal(d$lphi, (lp$fam(e, q + hq)$logp - lp$fam(e, q - hq)$logp) / (2 * hq), tolerance = 1e-5)
    expect_equal(d$gphi, (lp$fam(e, q + hq)$g - lp$fam(e, q - hq)$g) / (2 * hq), tolerance = 1e-5)
  }
  set.seed(9)
  nsp <- 40
  phy <- ape::rcoal(nsp, tip.label = paste0("sp", 1:nsp))
  d <- expand.grid(sp = phy$tip.label, site = paste0("s", 1:6), stringsAsFactors = FALSE)
  d$x <- rnorm(nrow(d))
  u <- as.numeric(t(chol(ape::vcv(phy))) %*% rnorm(nsp, sd = 0.5))
  mu <- plogis(-0.3 + 0.4 * d$x + u[match(d$sp, phy$tip.label)])
  d$yb <- rbeta(nrow(d), mu * 6, (1 - mu) * 6)
  m <- qpglmm(yb ~ x + (1 | sp__) + (1 | site), d, "beta", cov_ranef = list(sp = phy), REML = FALSE)
  expect_output(print(m), "Precision parameter of the beta")
  expect_true(all(fitted(m) > 0 & fitted(m) < 1))
  expect_true(all(is.finite(residuals(m))))
  s <- simulate(m, nsim = 2)
  expect_true(all(s > 0 & s < 1))
  # prior weights multiply the log density: integer weights are repeated rows
  d$k <- sample(1:2, nrow(d), replace = TRUE)
  mk <- qpglmm(yb ~ x + (1 | sp__) + (1 | site), d, "beta", cov_ranef = list(sp = phy), REML = FALSE,
               weights = k)
  dd <- d[rep(seq_len(nrow(d)), d$k), ]
  md <- qpglmm(yb ~ x + (1 | sp__) + (1 | site), dd, "beta", cov_ranef = list(sp = phy), REML = FALSE)
  expect_equal(mk$logLik, md$logLik, tolerance = 1e-6)
  expect_equal(mk$phi, md$phi, tolerance = 1e-4)
  d$y01 <- d$yb
  d$y01[1] <- 0
  expect_error(pglmm(y01 ~ x + (1 | sp__), d, "beta", cov_ranef = list(sp = phy)), "strictly between 0 and 1")
  skip_if_not_installed("glmmTMB")
  C <- ape::vcv(phy)
  C <- C / mean(diag(C)) # standardized as by pglmm()
  d$spf <- factor(d$sp, levels = phy$tip.label)
  d$g <- factor(1)
  g <- glmmTMB::glmmTMB(yb ~ x + (1 | spf) + propto(0 + spf | g, C) + (1 | site), data = d,
                        family = glmmTMB::beta_family())
  if (is.finite(as.numeric(logLik(g)))) expect_equal(m$logLik, as.numeric(logLik(g)), tolerance = 1e-6)
  expect_equal(unname(m$B[, 1]), unname(glmmTMB::fixef(g)$cond), tolerance = 1e-4)
  se.g <- sqrt(diag(vcov(g)$cond))
  if (all(is.finite(se.g))) expect_equal(unname(m$B.se[, 1]), unname(se.g), tolerance = 1e-3)
  expect_true(all(is.finite(m$B.se)))
  expect_equal(m$phi, sigma(g), tolerance = 1e-3)
  expect_equal(sigma(m), sigma(g), tolerance = 1e-3)
})

test_that("families of glmmTMB and MASS: the same models as the names of pglmm()", {
  skip_if_not_installed("glmmTMB")
  # the names of the families, from their objects (glmmTMB is not needed: they
  # are matched by their $family and $link)
  expect_identical(pglmm_family_name(glmmTMB::nbinom2()), "nbinomial")
  expect_identical(pglmm_family_name(glmmTMB::nbinom2), "nbinomial")
  expect_identical(pglmm_family_name("nbinom2"), "nbinomial")
  expect_identical(pglmm_family_name(glmmTMB::beta_family()), "beta")
  expect_identical(pglmm_family_name("beta_family"), "beta")
  expect_identical(pglmm_family_name(glmmTMB::betabinomial()), "betabinomial")
  expect_identical(pglmm_family_name(Gamma(link = "log")), "Gamma")
  expect_identical(pglmm_family_name(structure(list(family = "nbinom2", link = "log"), class = "family")),
                   "nbinomial")
  # other links, and families of other variances, are errors
  expect_error(pglmm_family_name(Gamma()), "link \"inverse\" is not available for family = \"Gamma\"")
  expect_error(pglmm_family_name(glmmTMB::nbinom2(link = "sqrt")),
               "link \"sqrt\" is not available for family = \"nbinomial\"")
  expect_error(pglmm_family_name(glmmTMB::beta_family(link = "probit")),
               "link \"probit\" is not available for family = \"beta\"")
  expect_error(pglmm_family_name(glmmTMB::nbinom1()), "nbinom1.*family = \"nbinomial\"")
  expect_error(pglmm_family_name(MASS::negative.binomial(2)), "theta fixed \\(2\\).*\"nbinomial\"")
  expect_error(qpglmm(y ~ x + (1 | site), data = dn, family = glmmTMB::t_family()),
               "family = \"t\" is not available")

  m <- qpglmm(y ~ x + (1 | sp__) + (1 | site), data = dn, family = "nbinomial",
              cov_ranef = list(sp = nb$phy))
  for (f in list(glmmTMB::nbinom2(), glmmTMB::nbinom2, "nbinom2")) {
    m2 <- qpglmm(y ~ x + (1 | sp__) + (1 | site), data = dn, family = f, cov_ranef = list(sp = nb$phy))
    expect_identical(m2$family, "nbinomial")
    expect_equal(m2$logLik, m$logLik)
    expect_equal(m2$B, m$B)
  }
  mg <- qpglmm(bm ~ x + (1 | sp__), data = gd$d, family = "Gamma", cov_ranef = list(sp = gd$phy))
  mg2 <- qpglmm(bm ~ x + (1 | sp__), data = gd$d, family = Gamma(link = "log"), cov_ranef = list(sp = gd$phy))
  expect_equal(mg2$logLik, mg$logLik)
  # beta and beta-binomial
  set.seed(4)
  db <- data.frame(x = rnorm(60), g = rep(letters[1:6], 10))
  db$p <- plogis(0.3 * db$x + rnorm(6, sd = 0.5)[match(db$g, letters)] + rnorm(60, sd = 0.3))
  db$n <- 10
  db$s <- rbinom(60, db$n, db$p)
  mb <- qpglmm(p ~ x + (1 | g), data = db, family = "beta")
  mb2 <- qpglmm(p ~ x + (1 | g), data = db, family = glmmTMB::beta_family())
  expect_identical(mb2$family, "beta")
  expect_equal(mb2$logLik, mb$logLik)
  mbb <- qpglmm(cbind(s, n - s) ~ x + (1 | g), data = db, family = "betabinomial")
  mbb2 <- qpglmm(cbind(s, n - s) ~ x + (1 | g), data = db, family = glmmTMB::betabinomial())
  expect_equal(mbb2$logLik, mbb$logLik)
  # pglmm_compare()
  dc <- data.frame(x = rnorm(30), row.names = nb$phy$tip.label)
  dc$y <- rnbinom(30, mu = exp(1 + 0.5 * dc$x), size = 3)
  z <- quiet(pglmm_compare(y ~ x, family = glmmTMB::nbinom2(), data = dc, phy = nb$phy))
  expect_identical(z$family, "nbinomial")
  expect_equal(z$logLik, quiet(pglmm_compare(y ~ x, family = "nbinomial", data = dc, phy = nb$phy))$logLik)
  # bayes = TRUE (the names are normalized before the code paths)
  skip_on_cran()
  skip_if_no_inla()
  zb <- qpglmm(y ~ x + (1 | site), data = dn, family = glmmTMB::nbinom2(), bayes = TRUE)
  expect_identical(zb$family, "nbinomial")
  expect_true(is.finite(zb$theta))
})

test_that("the C++ code of the families: gamma functions, and derivatives of the log densities", {
  x <- c(10^seq(-6, 6, 0.25), seq(0.5, 12, 0.23))
  at <- gammas_cpp(x)
  expect_equal(at[, 1], lgamma(x), tolerance = 1e-13)
  for (k in 0:2) expect_lt(max(abs(at[, k + 2] - psigamma(x, k)) / pmax(1, abs(psigamma(x, k)))), 1e-13)
  expect_true(all(is.nan(gammas_cpp(c(0, -1, NaN)))))

  set.seed(1)
  n <- 40
  eta <- rnorm(n, 0, 1.5)
  size <- rep(c(3, 9), n / 2)
  Zz <- cbind(1, rnorm(n))
  cases <- list(
    list("nbinomial", rnbinom(n, mu = 3, size = 1), 0.4),
    list("beta", rbeta(n, 2, 2), 0.3),
    list("ordbeta", replace(rbeta(n, 2, 2), 1:20, rep(0:1, c(12, 8))), c(0.3, -1, 0.7)),
    list("betabinomial", rbinom(n, size, 0.4), 0.3),
    list("betabinomial", rbinom(n, 100 * size, 0.4), 0.3, 100 * size), # (no sums over k < y)
    list("zeroinflated.poisson", rpois(n, 1), 0.5),
    list("zeroinflated.nbinomial", rnbinom(n, mu = 1, size = 1), c(0.4, 0.5)),
    list("zeroinflated.binomial", rbinom(n, size, 0.2), 0.5),
    list("zeroinflated.poisson", rpois(n, 1), c(-0.5, 0.3), size, Zz),
    list("zeroinflated.nbinomial", rnbinom(n, mu = 1, size = 1), c(0.4, -0.5, 0.3), size, Zz),
    list("zeroinflated.binomial", rbinom(n, size, 0.2), c(-0.5, 0.3), size, Zz),
    list("tweedie", replace(rgamma(n, 2), 1:12, 0), c(0.3, 0.2)),
    list("hurdle.Gamma", replace(rgamma(n, 2), 1:12, 0), c(0.5, 0.4)),
    list("hurdle.Gamma", replace(rgamma(n, 2), 1:12, 0), c(0.5, -0.5, 0.3), size, Zz)
  )
  for (case in cases) {
    args <- list(case[[2]], if (length(case) > 3) case[[4]] else size, NULL)
    if (length(case) > 4) args <- c(args, list(case[[5]]))
    lap <- do.call(pglmm_family_spec(case[[1]])$laplace, args)
    phi <- case[[3]]
    h <- 1e-5
    at <- lap$fam(eta, phi)
    up <- lap$fam(eta + h, phi)
    down <- lap$fam(eta - h, phi)
    expect_equal((up$logp - down$logp) / (2 * h), sum(at$g), tolerance = 1e-6, info = case[[1]])
    expect_equal(-(up$g - down$g) / (2 * h), at$w, tolerance = 1e-6, info = case[[1]])
    expect_equal((up$w - down$w) / (2 * h), at$dw, tolerance = 1e-6, info = case[[1]])
    d.phi <- lap$dphi(eta, phi)
    for (k in seq_along(phi)) {
      up <- lap$fam(eta, replace(phi, k, phi[k] + h))
      down <- lap$fam(eta, replace(phi, k, phi[k] - h))
      expect_equal((up$logp - down$logp) / (2 * h), d.phi$lphi[k], tolerance = 1e-6, info = case[[1]])
      expect_equal((up$g - down$g) / (2 * h), as.matrix(d.phi$gphi)[, k], tolerance = 1e-6, info = case[[1]])
      expect_equal((up$w - down$w) / (2 * h), as.matrix(d.phi$wphi)[, k], tolerance = 1e-6, info = case[[1]])
    }
  }
})

test_that("numbers of trials with rounding errors are those of the integers, and others are an error", {
  set.seed(5)
  d <- data.frame(g = gl(20, 6), x = rnorm(120))
  cover <- sample(5:60, 120, TRUE) / 100
  d$n <- round(cover * 100)
  d$n.computed <- cover * 100
  expect_true(any(floor(d$n.computed) != d$n)) # (e.g. 0.29 * 100)
  p <- plogis(rnorm(20, 0, 0.6)[d$g] + 0.5 * d$x)
  d$k <- rbinom(120, d$n, rbeta(120, 5 * p, 5 * (1 - p)))
  d$fail <- d$n.computed - d$k
  for (family in c("betabinomial", "binomial", "zeroinflated.binomial")) {
    ref <- qpglmm(k / n ~ x + (1 | g), data = d, weights = n, family = family)
    fit <- qpglmm(k / n ~ x + (1 | g), data = d, weights = n.computed, family = family)
    expect_equal(as.numeric(logLik(fit)), as.numeric(logLik(ref)), tolerance = 1e-8)
    fit <- qpglmm(cbind(k, fail) ~ x + (1 | g), data = d, family = family)
    expect_equal(as.numeric(logLik(fit)), as.numeric(logLik(ref)), tolerance = 1e-8)
    d$n.half <- d$n + 0.5
    expect_error(qpglmm(cbind(k, n.half - k) ~ x + (1 | g), data = d, family = family), "integers")
  }
})

test_that("a factor response of zero-inflated binomial models is that of 0 and 1", {
  set.seed(6)
  d <- data.frame(g = gl(20, 10), x = rnorm(200))
  d$y <- rbinom(200, 1, 0.7 * plogis(1 + d$x + rnorm(20)[d$g]))
  d$f <- factor(ifelse(d$y == 1, "present", "absent"))
  ref <- qpglmm(y ~ x + (1 | g), data = d, family = "binomial", ziformula = ~1)
  expect_equal(logLik(qpglmm(f ~ x + (1 | g), data = d, family = "binomial", ziformula = ~1)), logLik(ref))
  expect_equal(logLik(qpglmm(f ~ x + (1 | g), data = d, family = "zeroinflated.binomial")), logLik(ref), tolerance = 1e-6)
})

test_that("simulate() of beta-binomial models without overdispersion is that of the binomial model", {
  set.seed(1)
  d <- expand.grid(sp = paste0("t", 1:20), site = paste0("s", 1:12))
  d$x <- rnorm(240)
  d$k <- rbinom(240, 8, plogis(0.3 + 0.5 * d$x + rnorm(20, 0, 0.5)[d$sp]))
  m <- qpglmm(cbind(k, 8 - k) ~ x + (1 | sp), d, "betabinomial")
  expect_equal(m$phi, Inf)
  b <- qpglmm(cbind(k, 8 - k) ~ x + (1 | sp), d, "binomial", add.obs.re = FALSE)
  expect_equal(unname(as.matrix(simulate(m, nsim = 5, seed = 1))), unname(as.matrix(simulate(b, nsim = 5, seed = 1))))
})
