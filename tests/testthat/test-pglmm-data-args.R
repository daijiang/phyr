# Arguments that add data to the model: offset() terms, prior weights and
# known sampling variances

# ---- offset ----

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

# ---- weights ----

# Prior weights (weights of pglmm()): checked against lme4 (gaussian and
# binomial/poisson), against duplicated rows (families whose weights multiply
# the log-likelihood), and against cbind() (binomial trials)

weights_data <- function(seed = 1, nsp = 40, nsite = 8) {
  set.seed(seed)
  phy <- ape::rcoal(nsp, tip.label = paste0("sp", 1:nsp))
  d <- expand.grid(sp = phy$tip.label, site = paste0("s", 1:nsite), stringsAsFactors = FALSE)
  i <- match(d$sp, phy$tip.label)
  d$x <- rnorm(nrow(d))
  eta <- 0.3 * d$x + rnorm(nsp, sd = 0.5)[i] + rnorm(nsite, sd = 0.4)[as.integer(factor(d$site))]
  d$w <- runif(nrow(d), 0.2, 3)
  d$y <- eta + rnorm(nrow(d), sd = 1 / sqrt(d$w))
  d$k <- sample(1:3, nrow(d), replace = TRUE) # integer weights
  d$n <- sample(1:6, nrow(d), replace = TRUE) # binomial trials
  d$succ <- rbinom(nrow(d), d$n, plogis(eta))
  d$prop <- d$succ / d$n
  d$count <- rpois(nrow(d), exp(eta))
  d$nb <- rnbinom(nrow(d), mu = exp(eta), size = 2)
  d$gam <- rgamma(nrow(d), shape = 3, rate = 3 / exp(eta))
  list(d = d, phy = phy)
}

test_that("gaussian weights divide the residual variance, as lmer()", {
  skip_on_cran() # (compares with another package)
  skip_if_not_installed("lme4")
  d <- weights_data()$d
  for (reml in c(FALSE, TRUE)) {
    p <- qpglmm(y ~ x + (1 | sp) + (1 | site), data = d, weights = w, REML = reml)
    l <- lme4::lmer(y ~ x + (1 | sp) + (1 | site), data = d, weights = w, REML = reml)
    expect_equal(p$logLik, as.numeric(logLik(l)), tolerance = 1e-6)
    expect_equal(unname(p$B[, 1]), unname(lme4::fixef(l)), tolerance = 1e-5)
    expect_equal(unname(p$B.se[, 1]), unname(sqrt(diag(as.matrix(vcov(l))))), tolerance = 1e-4)
    expect_equal(as.numeric(p$s2resid), stats::sigma(l)^2, tolerance = 1e-5)
    expect_equal(fitted(p), unname(fitted(l)), tolerance = 1e-4, ignore_attr = TRUE)
  }
})

test_that("weights can be a column name, a string or a vector; weights of 1 change nothing", {
  b <- weights_data()
  d <- b$d
  f <- y ~ x + (1 | sp__) + (1 | site)
  m1 <- qpglmm(f, data = d, cov_ranef = list(sp = b$phy), weights = w)
  m2 <- qpglmm(f, data = d, cov_ranef = list(sp = b$phy), weights = "w")
  m3 <- qpglmm(f, data = d, cov_ranef = list(sp = b$phy), weights = d$w)
  expect_equal(m2$logLik, m1$logLik)
  expect_equal(m3$logLik, m1$logLik)
  expect_equal(m1$prior.weights, d$w)
  # update() evaluates the weights again (in data)
  m1u <- quiet(update(m1, REML = FALSE))
  expect_equal(m1u$prior.weights, d$w)
  expect_equal(m1u$logLik, qpglmm(f, data = d, cov_ranef = list(sp = b$phy), weights = w, REML = FALSE)$logLik)
  m0 <- qpglmm(f, data = d, cov_ranef = list(sp = b$phy))
  m4 <- qpglmm(f, data = d, cov_ranef = list(sp = b$phy), weights = rep(1, nrow(d)))
  expect_equal(m4$logLik, m0$logLik)
  expect_equal(m4$B, m0$B)
  # rows with missing values are dropped with their weights
  d2 <- d
  d2$y[1:5] <- NA
  m5 <- qpglmm(f, data = d2, cov_ranef = list(sp = b$phy), weights = w)
  m6 <- qpglmm(f, data = d[-(1:5), ], cov_ranef = list(sp = b$phy), weights = w)
  expect_equal(m5$logLik, m6$logLik)
  # scaled residuals and simulations use the residual variance s2resid / w
  r <- residuals(m1, scaled = TRUE)
  expect_equal(r, residuals(m1) * sqrt(d$w / as.numeric(m1$s2resid)))
  sim <- simulate(m1, nsim = 2000, seed = 1)
  big <- which.max(1 / d$w)
  expect_equal(sd(sim[big, ]), sqrt(as.numeric(m1$s2resid) / d$w[big]), tolerance = 0.1)
})

test_that("binomial weights are numbers of trials, as glm() and glmer()", {
  skip_on_cran() # (compares with another package)
  b <- weights_data()
  d <- b$d
  m1 <- qpglmm(prop ~ x + (1 | sp__) + (1 | site), data = d, family = "binomial",
               cov_ranef = list(sp = b$phy), weights = n)
  m2 <- qpglmm(cbind(succ, n - succ) ~ x + (1 | sp__) + (1 | site), data = d, family = "binomial",
               cov_ranef = list(sp = b$phy))
  expect_equal(m1$logLik, m2$logLik, tolerance = 1e-8)
  expect_equal(m1$B, m2$B, tolerance = 1e-6)
  expect_equal(names(m1$ss), names(m2$ss)) # both with 1|obs
  expect_equal(residuals(m1), residuals(m2), tolerance = 1e-6)
  skip_if_not_installed("lme4")
  p <- qpglmm(prop ~ x + (1 | sp) + (1 | site), data = d, family = "binomial", weights = n,
              REML = FALSE, add.obs.re = FALSE)
  g <- suppressWarnings(lme4::glmer(prop ~ x + (1 | sp) + (1 | site), data = d, family = binomial,
                                    weights = n))
  expect_equal(p$logLik, as.numeric(logLik(g)), tolerance = 1e-5)
  expect_equal(unname(p$B[, 1]), unname(lme4::fixef(g)), tolerance = 1e-3)
})

test_that("binary (0/1) responses with weights (case weights) get no 1|obs", {
  # (any weight other than 1 was taken as numbers of trials, and 1|obs, whose
  # variance cannot be estimated with all-or-nothing outcomes, was added: the
  # variances were absurd)
  b <- weights_data()
  d <- b$d
  d$y01 <- as.numeric(d$succ > 0)
  m <- suppressMessages(pglmm(y01 ~ x + (1 | sp) + (1 | site), data = d, family = "binomial",
                              weights = k))
  expect_equal(names(m$ss), c("1|sp", "1|site"))
  expect_silent(m2 <- pglmm(d$y01 > 0 ~ x + (1 | sp) + (1 | site), data = d, family = "binomial",
                            weights = k))
  expect_equal(m2$logLik, m$logLik, tolerance = 1e-8)
  # (the message of an observation-level term is not shown for them)
  expect_message(pglmm(y01 ~ x + (1 | sp) + (1 | site), data = d, family = "binomial", weights = k,
                       add.obs.re = FALSE), NA)
  # proportions with weights are numbers of trials: they get 1|obs
  expect_message(mp <- pglmm(prop ~ x + (1 | sp) + (1 | site), data = d, family = "binomial",
                             weights = n), "1\\|obs")
  expect_true("1|obs" %in% names(mp$ss))
  skip_on_cran() # (compares with another package)
  skip_if_not_installed("lme4")
  p <- suppressMessages(pglmm(y01 ~ x + (1 | sp) + (1 | site), data = d, family = "binomial",
                              weights = k, REML = FALSE))
  g <- suppressWarnings(lme4::glmer(y01 ~ x + (1 | sp) + (1 | site), data = d, family = binomial,
                                    weights = k))
  expect_equal(p$logLik, as.numeric(logLik(g)), tolerance = 1e-5)
  expect_equal(unname(p$B[, 1]), unname(lme4::fixef(g)), tolerance = 1e-3)
})

test_that("poisson, nbinomial and Gamma weights multiply the log-likelihood", {
  skip_on_cran() # (compares with another package)
  d <- weights_data()$d
  # integer weights are the same as repeated rows (with the same random effects)
  dd <- d[rep(seq_len(nrow(d)), d$k), ]
  for (cs in list(list("count", "poisson"), list("nb", "nbinomial"), list("gam", "Gamma"))) {
    f <- as.formula(paste(cs[[1]], "~ x + (1 | sp) + (1 | site)"))
    m1 <- qpglmm(f, data = d, family = cs[[2]], weights = k, REML = FALSE, add.obs.re = FALSE)
    m2 <- qpglmm(f, data = dd, family = cs[[2]], REML = FALSE, add.obs.re = FALSE)
    expect_equal(m1$logLik, m2$logLik, tolerance = 1e-6, label = cs[[2]])
    expect_equal(m1$B, m2$B, tolerance = 1e-4, label = cs[[2]])
    expect_equal(m1$s2r, m2$s2r, tolerance = 1e-3, label = cs[[2]])
  }
  skip_if_not_installed("lme4")
  p <- qpglmm(count ~ x + (1 | sp) + (1 | site), data = d, family = "poisson", weights = k,
              REML = FALSE, add.obs.re = FALSE)
  g <- lme4::glmer(count ~ x + (1 | sp) + (1 | site), data = d, family = poisson, weights = k)
  expect_equal(p$logLik, as.numeric(logLik(g)), tolerance = 1e-6)
  expect_warning(simulate(p, nsim = 1), "ignoring prior weights")
})

test_that("weights that are not available give errors", {
  b <- weights_data()
  d <- b$d
  expect_error(pglmm(y ~ x + (1 | sp), data = d, weights = -w), "zero or positive")
  expect_error(pglmm(y ~ x + (1 | sp), data = d, weights = w[1:3]), "one value per row")
  expect_error(pglmm(y ~ x + (1 | sp), data = d, weights = "ww"), "not found")
  expect_error(pglmm(y ~ x + (1 | sp), data = d, weights = w, sparse = FALSE), "sparse code")
  expect_error(pglmm(count ~ x + (1 | sp), data = d, family = "poisson", weights = k, method = "PQL"),
               "Laplace")
  expect_error(pglmm(cbind(succ, n - succ) ~ x + (1 | sp), data = d, family = "binomial", weights = n),
               "not both")
})

test_that("pglmm_compare() takes weights", {
  b <- weights_data()
  dd <- data.frame(y = rnorm(40), w = runif(40, 0.5, 2), row.names = b$phy$tip.label)
  m <- quiet(pglmm_compare(y ~ 1, data = dd, phy = b$phy, weights = w))
  expect_equal(m$prior.weights, dd$w)
  m1 <- quiet(pglmm_compare(y ~ 1, data = dd, phy = b$phy))
  expect_false(isTRUE(all.equal(m$logLik, m1$logLik)))
})

test_that("weights with bayes = TRUE: as cbind() (binomial), duplicated rows (poisson) and lmer (gaussian)", {
  skip_slow()
  skip_on_cran()
  skip_if_no_inla()
  b <- weights_data(nsp = 25, nsite = 5)
  d <- b$d
  cr <- list(sp = b$phy)
  f <- ~ x + (1 | sp__) + (1 | site)
  B <- function(m) as.vector(as.matrix(m$B))
  # binomial: proportions with the numbers of trials as weights, as cbind()
  d$fail <- d$n - d$succ
  mw <- qpglmm(update(f, prop ~ .), d, "binomial", cov_ranef = cr, bayes = TRUE, weights = n)
  mc <- qpglmm(update(f, cbind(succ, fail) ~ .), d, "binomial", cov_ranef = cr, bayes = TRUE)
  expect_equal(B(mw), B(mc), tolerance = 1e-3)
  expect_equal(c(mw$s2r, mw$s2n), c(mc$s2r, mc$s2n), tolerance = 1e-3)
  expect_equal(as.vector(mw$Y), d$succ)
  # poisson: integer weights, as duplicated rows (weights of INLA)
  dd <- d[rep(seq_len(nrow(d)), d$k), ]
  pw <- qpglmm(update(f, count ~ .), d, "poisson", cov_ranef = cr, bayes = TRUE, weights = k,
               add.obs.re = FALSE)
  pd <- qpglmm(update(f, count ~ .), dd, "poisson", cov_ranef = cr, bayes = TRUE, add.obs.re = FALSE)
  expect_equal(B(pw), B(pd), tolerance = 0.01)
  d$nb <- rnbinom(nrow(d), mu = exp(0.3 * d$x), size = 2)
  dd <- d[rep(seq_len(nrow(d)), d$k), ]
  nw <- qpglmm(update(f, nb ~ .), d, "nbinomial", cov_ranef = cr, bayes = TRUE, weights = k)
  nd <- qpglmm(update(f, nb ~ .), dd, "nbinomial", cov_ranef = cr, bayes = TRUE)
  expect_equal(B(nw), B(nd), tolerance = 0.01)
  # gaussian: the residual variance divided by the weights, as lmer(): about the
  # REML estimate with weights, and weights of 1 change nothing
  gw <- qpglmm(update(f, y ~ .), d, cov_ranef = cr, bayes = TRUE, weights = w)
  gr <- qpglmm(update(f, y ~ .), d, cov_ranef = cr, weights = w)
  expect_equal(as.numeric(gw$s2resid), as.numeric(gr$s2resid), tolerance = 0.05)
  expect_equal(gw$prior.weights, d$w)
  g0 <- qpglmm(update(f, y ~ .), d, cov_ranef = cr, bayes = TRUE)
  g1 <- qpglmm(update(f, y ~ .), d, cov_ranef = cr, bayes = TRUE, weights = rep(1, nrow(d)))
  expect_equal(B(g1), B(g0), tolerance = 1e-3)
  # the dense INLA model takes them too
  gd <- qpglmm(update(f, y ~ .), d, cov_ranef = cr, bayes = TRUE, weights = w, sparse = FALSE)
  expect_equal(B(gd), B(gw), tolerance = 0.01)
  # zero-inflated families (they were an error): the weights of the log-likelihood
  zw <- qpglmm(update(f, count ~ .), d, "zeroinflated.poisson", cov_ranef = cr, bayes = TRUE,
               weights = k)
  expect_equal(zw$prior.weights, as.numeric(d$k))
})

test_that("rows with weights of 0 are not used, as in lm(), lme4 and glmmTMB", {
  set.seed(3)
  d <- data.frame(g = factor(rep(1:10, each = 8)), x = rnorm(80))
  d$y <- d$x + rnorm(10)[d$g] + rnorm(80)
  d$n <- rpois(80, 3)
  d$w <- runif(80, 0.5, 2)
  d$w[c(3, 17, 40)] <- 0
  # (an error before)
  expect_message(m <- pglmm(y ~ x + (1 | g), d, weights = w, REML = FALSE),
                 "3 rows of the data with weights of 0 were not used")
  m0 <- suppressMessages(pglmm(y ~ x + (1 | g), d[d$w > 0, ], weights = w, REML = FALSE))
  expect_equal(m$logLik, m0$logLik)
  expect_equal(m$B, m0$B)
  expect_equal(unclass(m$na.action), c(`3` = 3L, `17` = 17L, `40` = 40L))
  me <- suppressMessages(pglmm(y ~ x + (1 | g), d, weights = w, REML = FALSE, na.action = na.exclude))
  expect_length(fitted(me), 80)
  expect_true(all(is.na(fitted(me)[c(3, 17, 40)])))
  # (not an error with na.fail: no missing values)
  mf <- suppressMessages(pglmm(y ~ x + (1 | g), d, weights = w, REML = FALSE, na.action = na.fail))
  expect_equal(mf$logLik, m$logLik)
  skip_on_cran() # (compares with another package)
  skip_if_not_installed("glmmTMB")
  mp <- suppressMessages(pglmm(n ~ x + (1 | g), d, weights = w, family = "poisson", REML = FALSE,
                               add.obs.re = FALSE))
  gp <- glmmTMB::glmmTMB(n ~ x + (1 | g), d, weights = w, family = poisson)
  expect_equal(mp$logLik, as.numeric(logLik(gp)), tolerance = 1e-6)
})

test_that("binomial rows with zero trials, cbind(0, 0), are not used, as rows with weights of 0", {
  # (PQL, sparse and dense, failed with "Estimation of B failed": the working
  # response is 0 / 0 there)
  set.seed(8)
  d <- data.frame(g = factor(rep(1:8, each = 6)), x = rnorm(48))
  d$n <- sample(1:6, 48, replace = TRUE)
  d$s <- rbinom(48, d$n, plogis(-0.3 + d$x + rnorm(8, sd = 0.5)[d$g]))
  d$n[c(2, 30)] <- d$s[c(2, 30)] <- 0
  d$f <- d$n - d$s
  for (args in list(list(), list(method = "PQL"), list(method = "PQL", sparse = FALSE),
                    list(family = "betabinomial"))) {
    a <- c(list(cbind(s, f) ~ x + (1 | g), family = "binomial"), args)
    a <- a[!duplicated(names(a), fromLast = TRUE)]
    expect_message(m <- suppressWarnings(do.call(pglmm, c(a, list(data = d)))),
                   "2 rows of the data with zero trials \\(cbind\\(0, 0\\)\\) were not used")
    m0 <- quiet(do.call(pglmm, c(a, list(data = d[d$n > 0, ]))))
    expect_equal(m$logLik, m0$logLik)
    expect_equal(m$B, m0$B)
    expect_equal(unclass(m$na.action), c(`2` = 2L, `30` = 30L))
  }
})

# ---- samp_var ----

# Known sampling variances (samp_var of pglmm()): phylogenetic meta-analysis,
# checked against metafor::rma.mv() with the phylogenetic correlation matrix

samp_var_data <- function(seed = 1, nsp = 60, multi = FALSE) {
  set.seed(seed)
  phy <- ape::rcoal(nsp, tip.label = paste0("sp", 1:nsp))
  C <- ape::vcv(phy, corr = TRUE)
  ns <- if (multi) sample(1:4, nsp, replace = TRUE) else rep(1, nsp)
  d <- data.frame(sp = rep(phy$tip.label, ns), stringsAsFactors = FALSE)
  n <- nrow(d)
  d$obs <- factor(seq_len(n))
  d$sp2 <- d$sp
  d$x <- rnorm(n)
  up <- setNames(as.vector(t(chol(C)) %*% rnorm(nsp)) * sqrt(0.4), phy$tip.label)
  us <- setNames(rnorm(nsp, 0, sqrt(0.15)), phy$tip.label)
  d$vi <- runif(n, 0.02, 0.6)
  d$yi <- -0.3 + 0.4 * d$x + up[d$sp] + (if (multi) us[d$sp] else 0) +
    rnorm(n, 0, sqrt(0.08)) + rnorm(n, 0, sqrt(d$vi))
  list(d = d, phy = phy, C = C)
}

expect_rma <- function(p, r, tol.var = 1e-4) {
  expect_equal(p$logLik, as.numeric(logLik(r)), tolerance = 1e-7)
  expect_equal(unname(p$B[, 1]), unname(coef(r)), tolerance = 1e-5)
  expect_equal(unname(p$B.se[, 1]), unname(r$se), tolerance = 1e-4)
  v <- c(p$s2r, p$s2n, if (p$samp_var.resid) p$s2resid)
  expect_equal(sort(unname(v)), sort(r$sigma2), tolerance = tol.var)
}

test_that("one effect size per species: as rma.mv() with ~1|sp (phylogeny) and ~1|obs", {
  skip_on_cran() # (compares with another package)
  skip_if_not_installed("metafor")
  b <- samp_var_data()
  for (reml in c(FALSE, TRUE)) {
    r <- metafor::rma.mv(yi, vi, mods = ~x, random = list(~ 1 | sp, ~ 1 | obs), R = list(sp = b$C),
                         data = b$d, method = if (reml) "REML" else "ML",
                         control = list(REMLf = FALSE))
    # (1 | sp) is the observation-level term with one row per species: no
    # residual (add.obs.re = FALSE), as rma.mv()
    p <- qpglmm(yi ~ x + (1 | sp__), data = b$d, cov_ranef = list(sp = b$phy), samp_var = vi,
                REML = reml, add.obs.re = FALSE)
    expect_rma(p, r)
    # with the residual and the observation-level term given explicitly
    p2 <- qpglmm(yi ~ x + (1 | sp__) + (1 | obs), data = b$d, cov_ranef = list(sp = b$phy),
                 samp_var = vi, REML = reml, add.obs.re = FALSE)
    expect_equal(p2$logLik, p$logLik, tolerance = 1e-7)
    # without any variance beyond the phylogeny (phylo_only, as pglmm_compare())
    r0 <- metafor::rma.mv(yi, vi, mods = ~x, random = ~ 1 | sp, R = list(sp = b$C), data = b$d,
                          method = if (reml) "REML" else "ML", control = list(REMLf = FALSE))
    d0 <- b$d
    d0$.pglmm_samp_var <- d0$vi
    p0 <- quiet(pglmm_fit(yi ~ x + (1 | sp__), data = d0, cov_ranef = list(sp = b$phy),
                          REML = reml, add.obs.re = FALSE, phylo_only = TRUE))
    expect_rma(p0, r0)
  }
})

test_that("pglmm_compare() with samp_var: as rma.mv() with ~1|sp (phylogeny) (and ~1|obs)", {
  skip_on_cran() # (compares with another package)
  skip_if_not_installed("metafor")
  b <- samp_var_data(4)
  d <- b$d
  rownames(d) <- d$sp
  for (reml in c(FALSE, TRUE)) {
    meth <- if (reml) "REML" else "ML"
    r <- metafor::rma.mv(yi, vi, mods = ~x, random = list(~ 1 | sp, ~ 1 | obs), R = list(sp = b$C),
                         data = d, method = meth, control = list(REMLf = FALSE))
    p <- quiet(pglmm_compare(yi ~ x, data = d, phy = b$phy, samp_var = vi, REML = reml))
    expect_rma(p, r)
    r0 <- metafor::rma.mv(yi, vi, mods = ~x, random = ~ 1 | sp, R = list(sp = b$C), data = d,
                          method = meth, control = list(REMLf = FALSE))
    p0 <- quiet(pglmm_compare(yi ~ x, data = d, phy = b$phy, samp_var = vi, REML = reml,
                              add.obs.re = FALSE))
    expect_rma(p0, r0)
  }
})

test_that("several effect sizes per species: (1|sp__) and the residual, as rma.mv()", {
  skip_on_cran() # (compares with another package)
  skip_if_not_installed("metafor")
  b <- samp_var_data(2, multi = TRUE)
  for (reml in c(FALSE, TRUE)) {
    r <- metafor::rma.mv(yi, vi, mods = ~x, random = list(~ 1 | sp, ~ 1 | sp2, ~ 1 | obs),
                         R = list(sp2 = b$C), data = b$d, method = if (reml) "REML" else "ML",
                         control = list(REMLf = FALSE))
    p <- qpglmm(yi ~ x + (1 | sp__), data = b$d, cov_ranef = list(sp = b$phy), samp_var = vi,
                REML = reml)
    expect_rma(p, r)
    # the conditional modes (BLUPs)
    re <- ranef(p)
    br <- metafor::ranef(r)
    expect_equal(re[["1|sp__"]]$estimate[match(rownames(br$sp2), re[["1|sp__"]]$sp)],
                 br$sp2$intrcpt, tolerance = 1e-5)
    expect_equal(re[["1|sp"]]$estimate[match(rownames(br$sp), re[["1|sp"]]$sp)],
                 br$sp$intrcpt, tolerance = 1e-5)
    # fitted values: X b + Z u
    expect_equal(unname(fitted(p)),
                 unname(fitted(r) + br$sp[b$d$sp, 1] + br$sp2[b$d$sp, 1]), tolerance = 1e-5)
  }
  # profile likelihood intervals of the variances, as confint() of rma.mv()
  ci <- quiet(confint(p))
  rc <- quiet(confint(r))
  expect_equal(unname(ci[c("1|sp", "1|sp__", "residual"), ]),
               unname(rbind(rc[[1]]$random[1, 2:3], rc[[2]]$random[1, 2:3], rc[[3]]$random[1, 2:3])),
               tolerance = 1e-3)
})

test_that("samp_var: a column name, a string or a vector; scale of the response; methods", {
  b <- samp_var_data(3, nsp = 40, multi = TRUE)
  d <- b$d
  p1 <- qpglmm(yi ~ x + (1 | sp__), data = d, cov_ranef = list(sp = b$phy), samp_var = vi)
  p2 <- qpglmm(yi ~ x + (1 | sp__), data = d, cov_ranef = list(sp = b$phy), samp_var = "vi")
  vv <- d$vi
  p3 <- qpglmm(yi ~ x + (1 | sp__), data = d, cov_ranef = list(sp = b$phy), samp_var = vv)
  expect_equal(p2$logLik, p1$logLik)
  expect_equal(p3$logLik, p1$logLik)
  # the response in other units: the variances scale with it
  d$y1000 <- d$yi * 1000
  d$v1000 <- d$vi * 1e6
  p4 <- qpglmm(y1000 ~ x + (1 | sp__), data = d, cov_ranef = list(sp = b$phy), samp_var = v1000)
  expect_equal(p4$logLik, p1$logLik - (nrow(d) - 2) * log(1000), tolerance = 1e-7)
  expect_equal(unname(p4$B[, 1]), 1000 * unname(p1$B[, 1]), tolerance = 1e-6)
  expect_equal(unname(c(p4$s2r, p4$s2resid)), 1e6 * unname(c(p1$s2r, p1$s2resid)), tolerance = 1e-5)
  # rows with missing sampling variances are dropped
  d$vna <- d$vi
  d$vna[1:3] <- NA
  p5 <- qpglmm(yi ~ x + (1 | sp__), data = d, cov_ranef = list(sp = b$phy), samp_var = vna)
  p6 <- qpglmm(yi ~ x + (1 | sp__), data = d[-(1:3), ], cov_ranef = list(sp = b$phy), samp_var = vi)
  expect_equal(p5$logLik, p6$logLik)
  # the profile likelihood at the estimates, and refits to the response
  expect_equal(pglmm_profile_fun(p1)$ll0, p1$logLik, tolerance = 1e-8)
  expect_equal(pglmm_refitter(p1)(d$yi), p1$logLik, tolerance = 1e-8)
  # residuals divided by their standard deviations (v + s2_e)
  expect_equal(residuals(p1, scaled = TRUE),
               residuals(p1) / sqrt(d$vi + as.numeric(p1$s2resid)))
  expect_equal(dim(simulate(p1, nsim = 2)), c(nrow(d), 2L))
  # errors
  expect_error(qpglmm(yi ~ x + (1 | sp__), data = d, cov_ranef = list(sp = b$phy), samp_var = vi,
                      sparse = FALSE), "sparse")
  expect_error(qpglmm(yi ~ x + (1 | sp__), data = d, cov_ranef = list(sp = b$phy), samp_var = vi,
                      weights = vi), "not both")
  expect_error(qpglmm(yi ~ x + (1 | sp__), data = d, cov_ranef = list(sp = b$phy), samp_var = -vi),
               "positive")
  expect_error(qpglmm(round(yi > 0) ~ x + (1 | sp__), data = d, family = "binomial",
                      cov_ranef = list(sp = b$phy), samp_var = vi), "gaussian")
})

test_that("samp_var without residual (add.obs.re = FALSE): no residual variance in the output", {
  b <- samp_var_data(5, nsp = 40, multi = TRUE)
  p <- qpglmm(yi ~ x + (1 | sp__), data = b$d, cov_ranef = list(sp = b$phy), samp_var = vi,
              add.obs.re = FALSE)
  expect_null(p$s2resid)
  expect_equal(rownames(VarCorr(p)), c("1|sp", "1|sp__"))
  expect_output(print(p), "1|sp__")
  expect_equal(p$df, 4)
  expect_equal(residuals(p, scaled = TRUE), residuals(p) / sqrt(b$d$vi))
  expect_equal(pglmm_profile_fun(p)$ll0, p$logLik, tolerance = 1e-8)
  expect_equal(pglmm_refitter(p)(b$d$yi), p$logLik, tolerance = 1e-8)
})

test_that("pglmm_heterogeneity(): I2, typical sampling variance and QE as metafor", {
  skip_on_cran() # (compares with another package)
  skip_if_not_installed("metafor")
  b <- samp_var_data(seed = 3, multi = TRUE)
  r <- metafor::rma.mv(yi, vi, mods = ~x, random = list(~ 1 | sp, ~ 1 | sp2, ~ 1 | obs),
                       R = list(sp = b$C), data = b$d, control = list(REMLf = FALSE))
  p <- qpglmm(yi ~ x + (1 | sp__), data = b$d, cov_ranef = list(sp = b$phy), samp_var = vi)
  h <- pglmm_heterogeneity(p)
  expect_s3_class(h, "pglmm_heterogeneity")
  expect_equal(rownames(h$table), c("1|sp", "1|sp__", "residual", "total"))
  # the formula of the metafor FAQ for rma.mv()
  W <- diag(1 / r$vi)
  X <- model.matrix(r)
  P <- W - W %*% X %*% solve(t(X) %*% W %*% X) %*% t(X) %*% W
  vt <- (r$k - r$p) / sum(diag(P))
  expect_equal(h$typical.samp_var, vt, tolerance = 1e-10)
  expect_equal(h$QE, r$QE, tolerance = 1e-8)
  expect_equal(h$QE.df, r$k - r$p)
  expect_equal(h$QE.pvalue, r$QEp, tolerance = 1e-6)
  # (rma.mv: sp is the phylogenetic term, sp2 the other one)
  i2 <- r$sigma2[c(2, 1, 3)] / (sum(r$sigma2) + vt)
  expect_equal(unname(h$table$I2), c(i2, sum(i2)), tolerance = 1e-4)
  expect_equal(sum(h$table$share[1:3]), 1)
  expect_equal(h$table$share[2], h$table$Variance[2] / h$table$Variance[4])
  # with an intercept only: the typical sampling variance of Higgins and Thompson
  p0 <- qpglmm(yi ~ 1 + (1 | sp__), data = b$d, cov_ranef = list(sp = b$phy), samp_var = vi)
  w <- 1 / b$d$vi
  expect_equal(pglmm_heterogeneity(p0)$typical.samp_var,
               (length(w) - 1) * sum(w) / (sum(w)^2 - sum(w^2)), tolerance = 1e-10)
  # summary() has them and prints them
  s <- summary(p)
  expect_equal(s$heterogeneity, h)
  out <- capture.output(print(s))
  expect_true(any(grepl("^Heterogeneity", out)))
  expect_true(any(grepl("QE\\(df = ", out)))
  # models without sampling variances: none
  q <- qpglmm(yi ~ x + (1 | sp__), data = b$d, cov_ranef = list(sp = b$phy))
  expect_null(summary(q)$heterogeneity)
  expect_false(any(grepl("^Heterogeneity", capture.output(summary(q)))))
  expect_error(pglmm_heterogeneity(q), "samp_var")
})

test_that("pglmm_heterogeneity(): terms with covariance matrices not standardized, slopes, no residual", {
  b <- samp_var_data(seed = 4, multi = TRUE)
  b$d$x2 <- 2 * b$d$x
  # standardize_cov = "none": the variance of a term times the mean diagonal of its matrix
  phy <- b$phy
  phy$edge.length <- 3 * phy$edge.length
  p <- qpglmm(yi ~ x + (1 | sp__), data = b$d, cov_ranef = list(sp = phy), samp_var = vi,
              standardize_cov = "none")
  h <- pglmm_heterogeneity(p)
  sf <- p$scale_factors
  expect_equal(unname(h$table[c("1|sp", "1|sp__"), "Variance"]),
               unname(c(p$s2r["1|sp"] * sf["1|sp"], p$s2r["1|sp__"] * sf["1|sp__"])))
  # slopes: the variance times the mean square of the covariate
  p2 <- qpglmm(yi ~ x + (1 | sp) + (x2 | sp), data = b$d, samp_var = vi)
  h2 <- pglmm_heterogeneity(p2)
  expect_equal(h2$table["x2|sp", "Variance"], unname(p2$s2r["x2|sp"]) * mean(b$d$x2^2))
  # no residual (add.obs.re = FALSE): only the terms
  p3 <- qpglmm(yi ~ x + (1 | sp__), data = b$d, cov_ranef = list(sp = b$phy), samp_var = vi,
               add.obs.re = FALSE)
  expect_equal(rownames(pglmm_heterogeneity(p3)$table), c("1|sp", "1|sp__", "total"))
})
