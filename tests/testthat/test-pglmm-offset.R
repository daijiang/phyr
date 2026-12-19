# offset() terms with method = "Laplace"

make_offset_data <- function(seed = 4, nsp = 30, nsite = 8) {
  set.seed(seed)
  phy <- ape::rcoal(nsp, tip.label = paste0("sp", seq_len(nsp)))
  d <- expand.grid(sp = phy$tip.label, site = paste0("s", seq_len(nsite)), stringsAsFactors = FALSE)
  d$x <- rnorm(nrow(d))
  d$effort <- runif(nrow(d), 0.5, 5)
  C1 <- ape::vcv(phy)
  C1 <- C1 / max(C1)
  b <- as.vector(t(chol(C1)) %*% rnorm(nsp))[match(d$sp, phy$tip.label)]
  eta <- 0.2 + 0.4 * d$x + 0.6 * b + rnorm(nsite, sd = 0.4)[match(d$site, unique(d$site))]
  d$cnt <- rpois(nrow(d), d$effort * exp(eta + rnorm(nrow(d), sd = 0.2)))
  d$nb <- rnbinom(nrow(d), mu = d$effort * exp(eta), size = 3)
  d$pa <- rbinom(nrow(d), 1, plogis(2 * eta - 1 + 0.5 * log(d$effort) +
                                      rnorm(nsp)[match(d$sp, phy$tip.label)]))
  d$spf <- factor(d$sp, levels = phy$tip.label)
  d$g <- factor(1)
  d$obsid <- factor(seq_len(nrow(d)))
  # covariance matrix of the phylogenetic term, standardized as by pglmm()
  C <- C1 * exp(-as.numeric(determinant(C1)$modulus) / nsp)
  list(d = d, phy = phy, C = C)
}
od <- make_offset_data()

test_that("offsets give the same fits as glmmTMB", {
  skip_on_cran() # (compares with another package)
  skip_if_not_installed("glmmTMB")
  d <- od$d
  C <- od$C
  m <- qpglmm(cnt ~ x + offset(log(effort)) + (1 | sp__) + (1 | site), data = d, family = "poisson",
                cov_ranef = list(sp = od$phy), method = "Laplace", REML = FALSE)
  tm <- glmmTMB::glmmTMB(cnt ~ x + offset(log(effort)) + (1 | spf) + propto(0 + spf | g, C) +
                           (1 | site) + (1 | obsid), data = d, family = poisson)
  expect_equal(m$logLik, as.numeric(logLik(tm)), tolerance = 1e-7)
  expect_equal(as.vector(m$B), unname(glmmTMB::fixef(tm)$cond), tolerance = 1e-4)
  expect_equal(unname(predict(m, re.form = NA)[, 1]), unname(predict(tm, re.form = NA)), tolerance = 1e-4)

  # binomial, offset on the logit scale
  mb <- qpglmm(pa ~ x + offset(0.5 * log(effort)) + (1 | sp__) + (1 | site), data = d,
                 family = "binomial", cov_ranef = list(sp = od$phy), method = "Laplace", REML = FALSE)
  tb <- glmmTMB::glmmTMB(pa ~ x + offset(0.5 * log(effort)) + (1 | spf) + propto(0 + spf | g, C) +
                           (1 | site), data = d, family = binomial)
  expect_equal(mb$logLik, as.numeric(logLik(tb)), tolerance = 1e-7)
  expect_equal(as.vector(mb$B), unname(glmmTMB::fixef(tb)$cond), tolerance = 1e-3)

  skip_on_cran()
  mn <- qpglmm(nb ~ x + offset(log(effort)) + (1 | sp__) + (1 | site), data = d, family = "nbinomial",
                 cov_ranef = list(sp = od$phy), REML = FALSE)
  tn <- glmmTMB::glmmTMB(nb ~ x + offset(log(effort)) + (1 | spf) + propto(0 + spf | g, C) + (1 | site),
                         data = d, family = glmmTMB::nbinom2)
  expect_equal(mn$logLik, as.numeric(logLik(tn)), tolerance = 1e-7)
  expect_equal(as.vector(mn$B), unname(glmmTMB::fixef(tn)$cond), tolerance = 1e-3)
  expect_equal(mn$theta, sigma(tn), tolerance = 1e-3)
  # REML
  mr <- qpglmm(cnt ~ x + offset(log(effort)) + (1 | sp__) + (1 | site), data = d, family = "poisson",
                 cov_ranef = list(sp = od$phy), method = "Laplace", REML = TRUE)
  tr <- glmmTMB::glmmTMB(cnt ~ x + offset(log(effort)) + (1 | spf) + propto(0 + spf | g, C) +
                           (1 | site) + (1 | obsid), data = d, family = poisson, REML = TRUE)
  expect_equal(mr$logLik, as.numeric(logLik(tr)), tolerance = 1e-7)
})

test_that("predictions and simulations include the offset", {
  d <- od$d
  m <- qpglmm(cnt ~ x + offset(log(effort)) + (1 | sp__) + (1 | site), data = d, family = "poisson",
                cov_ranef = list(sp = od$phy), method = "Laplace")
  expect_equal(m$offset, log(d$effort))
  xb <- as.vector(model.matrix(~x, d) %*% m$B)
  expect_equal(unname(predict(m, re.form = NA)[, 1]), xb + log(d$effort))
  expect_equal(unname(predict(m, newdata = d, re.form = NA)[, 1]), xb + log(d$effort))
  expect_equal(unname(predict(m)[, 1]), log(fitted(m)), ignore_attr = TRUE)
  # with newdata, the offset is calculated from it
  nd <- d[1:3, ]
  nd$effort <- c(1, 2, 4)
  p <- predict(m, newdata = nd, re.form = NA)[, 1]
  expect_equal(unname(diff(p - as.vector(model.matrix(~x, nd) %*% m$B))), diff(log(c(1, 2, 4))))
  expect_error(predict(m, newdata = nd[, c("x", "sp", "site")], re.form = NA), "effort")
  # without random effects, the simulations are around Xb + offset
  s <- simulate(m, nsim = 2, seed = 1, re.form = NA)
  expect_equal(dim(s), c(nrow(d), 2L))
  expect_true(all(s >= 0))
  # the profile likelihood ratio test uses the offset
  lrt <- pglmm_profile_LRT(m, re.number = 2)
  expect_true(lrt$LR >= 0)
  # the offset changes the fit
  m0 <- qpglmm(cnt ~ x + (1 | sp__) + (1 | site), data = d, family = "poisson",
                 cov_ranef = list(sp = od$phy), method = "Laplace")
  expect_false(isTRUE(all.equal(m$B, m0$B)))
})

test_that("pglmm_compare() supports offsets", {
  skip_if_not_installed("glmmTMB")
  skip_on_cran()
  set.seed(8)
  n <- 50
  phy <- ape::rcoal(n, tip.label = paste0("t", seq_len(n)))
  C1 <- ape::vcv(phy)
  C1 <- C1 / max(C1)
  d <- data.frame(x = rnorm(n), area = runif(n, 0.5, 3), row.names = phy$tip.label)
  d$y <- rnbinom(n, mu = d$area * exp(1 + 0.5 * d$x + 0.7 * as.vector(t(chol(C1)) %*% rnorm(n))), size = 3)
  z <- suppressMessages(pglmm_compare(y ~ x + offset(log(area)), family = "nbinomial", data = d, phy = phy,
                                      REML = FALSE))
  C <- C1 * exp(-as.numeric(determinant(C1)$modulus) / n)
  d$spf <- factor(rownames(d), levels = phy$tip.label)
  d$g <- factor(1)
  tm <- glmmTMB::glmmTMB(y ~ x + offset(log(area)) + propto(0 + spf | g, C), data = d,
                         family = glmmTMB::nbinom2)
  expect_equal(z$logLik, as.numeric(logLik(tm)), tolerance = 1e-7)
  expect_equal(as.vector(z$B), unname(glmmTMB::fixef(tm)$cond), tolerance = 1e-3)
  expect_equal(unname(z$theta), sigma(tm), tolerance = 1e-3)
})

test_that("offsets are not supported with PQL", {
  d <- od$d
  expect_error(qpglmm(cnt ~ x + offset(log(effort)) + (1 | sp__), data = d, family = "poisson",
                        cov_ranef = list(sp = od$phy), method = "PQL"), "Laplace")
})

test_that("gaussian models with an offset: fitted to y - offset, which is added to the predictions", {
  set.seed(1)
  d <- data.frame(sp = factor(rep(letters[1:10], each = 6)), site = factor(rep(1:6, 10)))
  d$x <- rnorm(60)
  d$o <- runif(60, 0, 5)
  d$y <- d$x + d$o + rnorm(10)[d$sp] + rnorm(60)
  d$y2 <- d$y - d$o
  for (sp in c(TRUE, FALSE)) {
    m <- suppressMessages(pglmm(y ~ x + offset(o) + (1 | sp) + (1 | site), d, sparse = sp))
    m2 <- suppressMessages(pglmm(y2 ~ x + (1 | sp) + (1 | site), d, sparse = sp))
    expect_equal(m$B, m2$B, tolerance = 1e-6)
    expect_equal(m$logLik, m2$logLik, tolerance = 1e-8)
    expect_equal(fitted(m), fitted(m2) + d$o, tolerance = 1e-6)
    expect_equal(residuals(m), residuals(m2), tolerance = 1e-6)
    nd <- d[1:4, ]
    expect_equal(predict(m, newdata = nd)[, 1], predict(m2, newdata = nd)[, 1] + nd$o,
                 tolerance = 1e-6, ignore_attr = TRUE)
    expect_equal(rowMeans(simulate(m, nsim = 2000, seed = 1, re.form = NA)) - d$o,
                 rowMeans(simulate(m2, nsim = 2000, seed = 1, re.form = NA)), tolerance = 1e-6)
  }
  skip_on_cran() # (compares with another package)
  skip_if_not_installed("lme4")
  l <- lme4::lmer(y ~ x + offset(o) + (1 | sp) + (1 | site), d, REML = FALSE)
  m <- suppressMessages(pglmm(y ~ x + offset(o) + (1 | sp) + (1 | site), d, REML = FALSE))
  expect_equal(m$logLik, as.numeric(logLik(l)), tolerance = 1e-6)
  expect_equal(unname(fitted(m)), unname(fitted(l)), tolerance = 1e-5)
})

test_that("the offset argument is an offset() term of the formula, as in glm() and lme4", {
  set.seed(4)
  d <- data.frame(g = factor(rep(1:12, each = 6)), x = rnorm(72), a = runif(72, 1, 5))
  d$n <- rpois(72, d$a * exp(0.3 * d$x + rnorm(12, sd = 0.5)[d$g]))
  q <- function(...) suppressMessages(pglmm(..., family = "poisson", add.obs.re = FALSE, REML = FALSE))
  m <- q(n ~ x + offset(log(a)) + (1 | g), d)
  m1 <- q(n ~ x + (1 | g), d, offset = log(a))
  expect_equal(m1$logLik, m$logLik)
  expect_equal(m1$B, m$B)
  expect_equal(formula(m1), n ~ x + (1 | g) + offset(log(a)), ignore_attr = TRUE)
  expect_equal(predict(m1, newdata = d[1:3, ]), predict(m, newdata = d[1:3, ]))
  # a vector, also with subset (kept with the rows of the data)
  lo <- log(d$a)
  expect_equal(q(n ~ x + (1 | g), d, offset = lo)$logLik, m$logLik)
  ms <- q(n ~ x + (1 | g), d, offset = lo, subset = x > -1)
  expect_equal(ms$logLik, q(n ~ x + offset(log(a)) + (1 | g), d, subset = x > -1)$logLik)
  expect_error(predict(q(n ~ x + (1 | g), d, offset = lo), newdata = d[1:3, ]), "given as a vector")
  # refits: the offset is not added twice
  expect_equal(update(m1, REML = TRUE)$logLik, update(m, REML = TRUE)$logLik)
  expect_equal(anova(update(m1, . ~ . - x), m1)$Chisq, anova(update(m, . ~ . - x), m)$Chisq)
  expect_error(q(n ~ x + (1 | g), d, offset = lo[-1]), "one value per row")
  # pglmm_compare()
  phy <- ape::rcoal(20)
  dc <- data.frame(x = rnorm(20), a = runif(20, 1, 5), row.names = phy$tip.label)
  dc$n <- rpois(20, dc$a)
  expect_equal(suppressMessages(pglmm_compare(n ~ x, "poisson", dc, phy, offset = log(a)))$logLik,
               suppressMessages(pglmm_compare(n ~ x + offset(log(a)), "poisson", dc, phy))$logLik)
  skip_on_cran() # (compares with another package)
  skip_if_not_installed("lme4")
  l <- lme4::glmer(n ~ x + (1 | g), d, poisson, offset = log(a))
  expect_equal(m1$logLik, as.numeric(logLik(l)), tolerance = 1e-6)
})
