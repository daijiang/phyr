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
    r <- ranef(m, condVar = TRUE)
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
  z <- pglmm_compare(y ~ x, family = "nbinomial", data = dc, phy = phy)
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
  z <- suppressMessages(pglmm_compare(y ~ x, family = "Gamma", data = d, phy = phy))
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
  for (lk in c("probit", "cloglog")) {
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

test_that("REML beta models do not stop at the starting values (a bad warm start of the mode)", {
  # a trial point with the variance near zero left a mode with large v, a bad
  # start at the next point: the fit stopped at the starting variance (0.25)
  # with a log-likelihood of about -2e5, and no warning
  set.seed(6)
  d <- data.frame(site = factor(rep(1:12, each = 25)), x = rnorm(300))
  mu <- plogis(-0.2 + 0.4 * d$x + rnorm(12, 0, 0.3)[d$site])
  d$b <- rbeta(300, mu * 10, (1 - mu) * 10)
  m <- suppressWarnings(pglmm(b ~ x + (1 | site), d, family = "beta"))
  expect_gt(m$logLik, 100)
  expect_false(isTRUE(all.equal(m$s2r, 0.25)))
  skip_on_cran()
  skip_if_not_installed("glmmTMB")
  g <- glmmTMB::glmmTMB(b ~ x + (1 | site), d, family = glmmTMB::beta_family(), REML = TRUE)
  expect_equal(m$logLik, as.numeric(logLik(g)), tolerance = 1e-6)
  expect_equal(unname(m$s2r), unname(glmmTMB::VarCorr(g)$cond$site[1]), tolerance = 1e-4)
})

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

test_that("Gamma and beta models with a variance at zero give no warnings", {
  # (the factorization of a matrix that is not positive definite, at a bad
  # start of the mode, and digamma(0) in the line search, gave warnings)
  set.seed(2)
  nsp <- 30
  phy <- ape::rcoal(nsp)
  phy$tip.label <- paste0("sp", seq_len(nsp))
  d <- expand.grid(sp = phy$tip.label, site = paste0("s", 1:6), stringsAsFactors = FALSE)
  d$x <- rnorm(nrow(d))
  # no species effects: the variances are estimated at (or near) zero
  d$yg <- rgamma(nrow(d), 3, 3 / exp(0.3 + 0.5 * d$x))
  d$yb <- rbeta(nrow(d), 4 * plogis(d$x), 4 * (1 - plogis(d$x)))
  for (r in c(TRUE, FALSE)) {
    g <- expect_no_warning(suppressMessages(pglmm(yg ~ x + (1 | sp__), data = d, family = "Gamma",
                                                  cov_ranef = list(sp = phy), REML = r)))
    b <- expect_no_warning(suppressMessages(pglmm(yb ~ x + (1 | sp__), data = d, family = "beta",
                                                  cov_ranef = list(sp = phy), REML = r)))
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
  expect_error(qpglmm(f, d, "poisson", cov_ranef = cr, ziformula = ~ z, bayes = TRUE),
               "only available with bayes = FALSE")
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
  expect_error(qpglmm(y ~ x + (1 | site), data = dn, family = glmmTMB::tweedie()),
               "family = \"tweedie\" is not available")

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
  p <- qpglmm(count ~ spp + mined + (1 | site), S, family = "zeroinflated.poisson", ziformula = ~mined)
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
    list("betabinomial", rbinom(n, size, 0.4), 0.3),
    list("betabinomial", rbinom(n, 100 * size, 0.4), 0.3, 100 * size), # (no sums over k < y)
    list("zeroinflated.poisson", rpois(n, 1), 0.5),
    list("zeroinflated.nbinomial", rnbinom(n, mu = 1, size = 1), c(0.4, 0.5)),
    list("zeroinflated.binomial", rbinom(n, size, 0.2), 0.5),
    list("zeroinflated.poisson", rpois(n, 1), c(-0.5, 0.3), size, Zz),
    list("zeroinflated.nbinomial", rnbinom(n, mu = 1, size = 1), c(0.4, -0.5, 0.3), size, Zz),
    list("zeroinflated.binomial", rbinom(n, size, 0.2), c(-0.5, 0.3), size, Zz)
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
