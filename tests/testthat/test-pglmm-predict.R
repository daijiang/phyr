# predicted values, fitted values, residuals and simulations of pglmm

set.seed(2)
nsp <- 15
nsite <- 10
phy <- ape::rcoal(nsp, tip.label = paste0("s", 1:nsp))
d <- expand.grid(
  sp = paste0("s", 1:nsp), site = paste0("site", 1:nsite),
  stringsAsFactors = FALSE
)
d <- d[sample(nrow(d), 120), ]
d$x <- rnorm(nrow(d))
b_sp <- setNames(rnorm(nsp), paste0("s", 1:nsp))
b_site <- setNames(rnorm(nsite, sd = 0.7), paste0("site", 1:nsite))
eta <- 0.3 + 0.5 * d$x + b_sp[d$sp] + b_site[d$site]
d$y <- eta + rnorm(nrow(d), sd = 0.6)
d$size <- sample(5:15, nrow(d), replace = TRUE)
d$succ <- rbinom(nrow(d), d$size, plogis(eta))
d$fail <- d$size - d$succ
d$cnt <- rpois(nrow(d), exp(0.5 * eta))
rownames(d) <- NULL

test_that("fitted values and residuals of gaussian models agree with lme4", {
  skip_on_cran() # (compares with another package)
  skip_if_not_installed("lme4")
  m <- pglmm(y ~ x + (1 | sp) + (1 | site), data = d, REML = TRUE)
  l <- lme4::lmer(y ~ x + (1 | sp) + (1 | site), data = d)
  expect_lt(max(abs(fitted(m) - fitted(l))), 1e-3)
  expect_lt(max(abs(predict(m)[, 1] - predict(l))), 1e-3)
  expect_lt(max(abs(predict(m, re.form = NA)[, 1] - predict(l, re.form = NA))), 1e-3)
  expect_lt(max(abs(predict(m, re.form = ~0)[, 1] - predict(l, re.form = NA))), 1e-3)
  expect_lt(max(abs(residuals(m) - residuals(l))), 1e-3)
  expect_lt(max(abs(residuals(m, scaled = TRUE) - residuals(l, scaled = TRUE))), 1e-3)
  expect_equal(residuals(m, scaled = TRUE), residuals(m) / sqrt(as.numeric(m$s2resid)))
  # (deviance residuals of gaussian models are the response residuals, as lme4)
  expect_equal(residuals(m, type = "deviance"), residuals(m))
  expect_equal(names(fitted(m)), rownames(m$data))

  # fitted values are the fixed part plus the estimates of random effects
  r <- ranef(m)
  u <- r[["1|sp"]]$estimate[match(d$sp, r[["1|sp"]]$sp)] +
    r[["1|site"]]$estimate[match(d$site, r[["1|site"]]$site)]
  expect_equal(fitted(m), as.vector(m$X %*% m$B) + u, tolerance = 1e-8, ignore_attr = TRUE)
})

test_that("leave-one-out predictions of gaussian models include fixed effects", {
  m <- pglmm(y ~ x + (1 | sp__) + (1 | site), data = d, cov_ranef = list(sp = phy))
  V <- solve(pglmm_iV(m))
  XB <- as.vector(m$X %*% m$B)
  loo <- sapply(seq_along(m$Y), function(i) {
    XB[i] + V[i, -i] %*% solve(V[-i, -i], m$H[-i])
  })
  expect_equal(pglmm_predicted_values(m, gaussian.pred = "tip_rm")$Y_hat, loo, tolerance = 1e-8)
  expect_equal(pglmm_predicted_values(m, gaussian.pred = "tip_rm")$Y_hat, loo,
    tolerance = 1e-8
  )
  expect_equal(fitted(m, gaussian.pred = "tip_rm"), loo, tolerance = 1e-8, ignore_attr = TRUE)
})

test_that("simulate() without conditioning on random effects works", {
  m <- pglmm(y ~ x + (1 | sp__) + (1 | site) + (1 | sp__@site), data = d, cov_ranef = list(sp = phy))
  V <- solve(pglmm_iV(m))
  XB <- as.vector(m$X %*% m$B)
  set.seed(1)
  s <- simulate(m, nsim = 4000, re.form = NA)
  expect_equal(dim(s), c(nrow(d), 4000L))
  expect_lt(max(abs(rowMeans(s) - XB)), 0.15)
  expect_equal(mean(apply(s, 1, var)) / mean(diag(V)), 1, tolerance = 0.05)
  expect_gt(cor(as.vector(cov(t(s))), as.vector(V)), 0.98)
  expect_equal(dim(simulate(m, nsim = 3, re.form = ~0)), c(nrow(d), 3L))
  expect_error(simulate(m, re.form = ~ (1 | foo)), "not in the model")

  # conditional on random effects: around fitted values, with residual variance
  s <- simulate(m, nsim = 4000, seed = 1)
  expect_lt(max(abs(rowMeans(s) - fitted(m))), 0.15)
  expect_equal(mean(apply(s, 1, var)) / as.numeric(m$s2resid), 1, tolerance = 0.05)

  mb <- quiet(pglmm(cbind(succ, fail) ~ x + (1 | sp) + (1 | site), data = d, family = "binomial"))
  sb <- as.matrix(simulate(mb, nsim = 200, re.form = NA, seed = 1))
  expect_equal(dim(sb), c(nrow(d), 200L))
  expect_true(all(sb >= 0 & sb <= d$size))
  expect_gt(max(sb), 1)
  expect_equal(mean(sb / d$size), mean(d$succ / d$size), tolerance = 0.15)

  mp <- quiet(pglmm(cnt ~ x + (1 | sp) + (1 | site), data = d, family = "poisson"))
  sp <- as.matrix(simulate(mp, nsim = 200, re.form = NA, seed = 1))
  expect_equal(dim(sp), c(nrow(d), 200L))
  expect_true(all(sp >= 0 & sp == round(sp)))
  expect_equal(mean(sp), mean(d$cnt), tolerance = 0.25)
})

test_that("predicted values and residuals of binomial and poisson models", {
  skip_on_cran() # (compares with another package)
  skip_if_not_installed("lme4")
  mb <- quiet(pglmm(cbind(succ, fail) ~ x + (1 | sp) + (1 | site), data = d, family = "binomial"))
  mu <- unname(mb$mu[, 1])
  expect_equal(pglmm_predicted_values(mb)$Y_hat, qlogis(mu))
  expect_equal(pglmm_predicted_values(mb, type = "response")$Y_hat, mu)
  expect_equal(predict(mb, type = "response", re.form = NA)[, 1], plogis(as.vector(mb$X %*% mb$B)), ignore_attr = TRUE)
  expect_equal(fitted(mb), mu, ignore_attr = TRUE)
  # residuals of binomial models with more than one trial use proportions
  expect_equal(residuals(mb, type = "response"), unname(d$succ / d$size - mu), ignore_attr = TRUE)
  dev <- sqrt(binomial()$dev.resids(d$succ / d$size, mu, d$size))
  expect_equal(residuals(mb), unname(ifelse(d$succ / d$size > mu, dev, -dev)), ignore_attr = TRUE)
  g <- lme4::glmer(cbind(succ, fail) ~ x + (1 | sp) + (1 | site), data = d, family = binomial)
  expect_gt(cor(residuals(mb), residuals(g)), 0.99)

  mp <- quiet(pglmm(cnt ~ x + (1 | sp) + (1 | site), data = d, family = "poisson"))
  expect_equal(pglmm_predicted_values(mp)$Y_hat, unname(log(mp$mu[, 1])))
  expect_equal(pglmm_predicted_values(mp, type = "response")$Y_hat, unname(mp$mu[, 1]))
  expect_equal(residuals(mp, type = "response"), unname(d$cnt - mp$mu[, 1]), ignore_attr = TRUE)
})

test_that("nested terms work without cov_ranef", {
  # (binomial data with trials: with 0/1 data, 1|sp@site with one observation per
  # species and site cannot be estimated, and is dropped)
  m <- quiet(pglmm(cbind(succ, size - succ) ~ x + (1 | sp) + (1 | sp@site), data = d, family = "binomial"))
  expect_s3_class(m, "communityPGLMM")
  expect_named(ranef(m), c("1|sp", "1|sp@site"))
  expect_identical(ranef(m)[["1|sp@site"]][c("sp", "site")], d[c("sp", "site")], ignore_attr = TRUE)
})

test_that("predicted values, residuals and simulations of bayesian models", {
  skip_slow()
  skip_on_cran()
  skip_if_no_inla()
  bb <- quiet(pglmm(cbind(succ, fail) ~ x + (1 | sp) + (1 | site),
    data = d, family = "binomial", bayes = TRUE
  ))
  expect_equal(as.numeric(bb$size), as.numeric(d$size))
  mu <- bb$mu[, 1]
  # on the scale of the linear predictor by default, as models with bayes = FALSE
  expect_lt(max(abs(plogis(predict(bb)[, 1]) - mu)), 0.05)
  expect_equal(predict(bb, type = "response")[, 1], mu, ignore_attr = TRUE)
  expect_equal(fitted(bb), mu, ignore_attr = TRUE)
  expect_equal(predict(bb, re.form = NA)[, 1], as.vector(bb$X %*% bb$B), ignore_attr = TRUE)
  expect_equal(predict(bb, re.form = NA, type = "response")[, 1], plogis(as.vector(bb$X %*% bb$B)), ignore_attr = TRUE)
  expect_equal(residuals(bb, type = "response"), d$succ / d$size - mu, ignore_attr = TRUE)
  mb <- quiet(pglmm(cbind(succ, fail) ~ x + (1 | sp) + (1 | site), data = d, family = "binomial"))
  expect_gt(cor(residuals(bb), residuals(mb)), 0.99)
  s <- as.matrix(simulate(bb, nsim = 100, seed = 1))
  expect_equal(dim(s), c(nrow(d), 100L))
  expect_true(all(s <= d$size))
  expect_equal(mean(s), mean(d$succ), tolerance = 0.15)
  expect_error(pglmm_profile_LRT(bb, 1))

  bg <- quiet(pglmm(y ~ x + (1 | sp) + (1 | site), data = d, bayes = TRUE))
  mg <- pglmm(y ~ x + (1 | sp) + (1 | site), data = d)
  expect_lt(max(abs(fitted(bg) - fitted(mg))), 0.2)
  expect_equal(residuals(bg, scaled = TRUE), residuals(bg) / sqrt(as.numeric(bg$s2resid)))
  # simulations of gaussian models have residual errors; with re.form = NA,
  # new values of the random effects (and the means of the fixed part)
  s <- as.matrix(simulate(bg, nsim = 300, seed = 1))
  expect_gt(mean(apply(s, 1, var)), 0.8 * as.numeric(bg$s2resid))
  for (full in c(FALSE, TRUE)) {
    s <- as.matrix(simulate(bg, nsim = 200, seed = 1, re.form = NA, full = full))
    expect_gt(mean(apply(s, 1, var)), 0.8 * sum(bg$ss^2))
    expect_equal(mean(s), mean(d$y), tolerance = 0.3)
  }
  # the inverse link is applied once (full = TRUE), and offsets are included
  bp <- quiet(pglmm(cnt ~ x + offset(log(size)) + (1 | sp) + (1 | site), data = d, family = "poisson",
                    bayes = TRUE))
  for (full in c(FALSE, TRUE)) {
    s <- as.matrix(simulate(bp, nsim = 1000, seed = 1, re.form = NA, full = full))
    expect_equal(mean(s), mean(d$cnt), tolerance = 0.3)
  }

  # pglmm_compare keeps the INLA model
  dc <- data.frame(y = d$y[1:nsp], x = d$x[1:nsp], row.names = phy$tip.label)
  bc <- quiet(pglmm_compare(y ~ x, data = dc, phy = phy, bayes = TRUE))
  expect_s3_class(bc$inla.model, "inla")
  expect_false(is.null(bc$mu))
})

test_that("predict() with newdata agrees with lme4", {
  skip_on_cran() # (compares with another package)
  skip_if_not_installed("lme4")
  d2 <- d
  d2$g <- rep(c("a", "b", "c"), length.out = nrow(d2))
  d2$y <- d2$y + 0.4 * (d2$g == "b")
  m <- pglmm(y ~ poly(x, 2) + g + (1 | sp) + (x | sp) + (1 | site), data = d2, REML = TRUE)
  l <- lme4::lmer(y ~ poly(x, 2) + g + (1 | sp) + (0 + x | sp) + (1 | site), data = d2)

  # the data used to fit the model
  expect_equal(predict(m, newdata = d2), predict(m), tolerance = 1e-8, ignore_attr = TRUE)
  expect_lt(max(abs(predict(m, newdata = d2)[, 1] - predict(l, newdata = d2))), 1e-3)
  # the response is not needed, and the order of rows and columns does not matter
  i <- sample(nrow(d2))
  expect_equal(predict(m, newdata = d2[i, c("site", "g", "x", "sp")])[, 1], predict(m)[i, 1],
    tolerance = 1e-8, ignore_attr = TRUE
  )

  # new data, with new levels and missing values
  nd <- data.frame(
    sp = c("s1", "s3", "new_sp", "s7"), site = c("site2", "new_site", "site4", "site9"),
    x = c(-1, 0, 1, NA), g = c("c", "a", "b", "b"), stringsAsFactors = FALSE
  )
  p <- predict(m, newdata = nd, allow.new.levels = TRUE)
  expect_equal(dim(p), c(4L, 1L))
  expect_identical(colnames(p), "Y_hat")
  ref <- predict(l, newdata = nd, allow.new.levels = TRUE)
  expect_true(is.na(p[4, 1]) && is.na(ref[4]))
  expect_lt(max(abs(p[1:3, 1] - ref[1:3])), 1e-3)
  ref.fixed <- predict(l, newdata = nd, re.form = NA)
  expect_lt(max(abs(predict(m, newdata = nd, re.form = NA)[1:3, 1] - ref.fixed[1:3])), 1e-3)
  expect_lt(max(abs(predict(m, newdata = nd, re.form = ~0)[1:3, 1] - ref.fixed[1:3])), 1e-3)
  # grouping variables are not needed without random effects
  expect_equal(predict(m, newdata = nd[c("x", "g")], re.form = NA), predict(m, newdata = nd, re.form = NA))

  expect_error(predict(m, newdata = nd), "new_sp.*allow.new.levels = TRUE")
  expect_error(predict(m, newdata = nd[c("sp", "x", "g")], allow.new.levels = TRUE), "random terms: site")
  expect_error(predict(m, newdata = nd[c("sp", "site", "g")]), "predictor\\(s\\): x")
  # re.form with some of the terms
  expect_error(predict(m, newdata = nd, re.form = ~ (1 | sp)), "new_sp.*allow.new.levels = TRUE")
  expect_lt(max(abs(predict(m, newdata = nd[1:2, ], re.form = ~ (1 | sp))[, 1] -
                      predict(l, newdata = nd[1:2, ], re.form = ~ (1 | sp)))), 1e-3)
})

test_that("predict() with newdata works with phylogenetic and nested terms", {
  resp <- c(gaussian = "y", binomial = "succ > 5", poisson = "cnt")
  for (fam in names(resp)) {
    f <- as.formula(paste(resp[[fam]], "~ x + (1 | sp__) + (1 | site) + (1 | sp__@site)"))
    m <- quiet(pglmm(f, data = d, family = fam, cov_ranef = list(sp = phy)))
    p <- predict(m, newdata = d)[, 1]
    # the observation-level random term of poisson models is not used for new data
    r <- ranef(m)
    obs <- if ("1|obs" %in% names(r)) r[["1|obs"]]$estimate else 0
    expect_equal(fam == "poisson", "1|obs" %in% names(r))
    expect_equal(unname(p + obs), predict(m)[, 1], tolerance = 1e-8, ignore_attr = TRUE)
    expect_equal(
      unname(predict(m, newdata = d, type = "response")[, 1]),
      unname(family(m)$linkinv(p))
    )
    # a combination of species and site that was not observed
    all.comb <- expand.grid(sp = unique(d$sp), site = unique(d$site), stringsAsFactors = FALSE)
    unobs <- all.comb[!paste(all.comb$sp, all.comb$site) %in% paste(d$sp, d$site), ][1, ]
    unobs$x <- 0
    # (predicted from the phylogeny and the other species of the site)
    p.unobs <- predict(m, newdata = unobs)[1, 1]
    expect_identical(p.unobs, predict(m, newdata = unobs, allow.new.levels = TRUE)[1, 1])
    r.site <- r[["1|sp__@site"]]
    r.site <- r.site[r.site$site == unobs$site, ]
    V <- ape::vcv(phy)
    nested <- sum(solve(V[r.site$sp, r.site$sp], V[r.site$sp, unobs$sp]) * r.site$estimate)
    expected <- m$B[1, 1] +
      r[["1|sp"]]$estimate[r[["1|sp"]]$sp == unobs$sp] +
      r[["1|sp__"]]$estimate[r[["1|sp__"]]$sp == unobs$sp] +
      r[["1|site"]]$estimate[r[["1|site"]]$site == unobs$site] + nested
    expect_equal(unname(p.unobs), unname(expected), tolerance = 1e-8)
  }

  # response with two columns is not needed in newdata
  mb <- quiet(pglmm(cbind(succ, fail) ~ x + (1 | sp) + (1 | site), data = d, family = "binomial"))
  p <- predict(mb, newdata = d[c("sp", "site", "x")], type = "response")
  expect_true(all(p > 0 & p < 1))

  # random terms specified as lists: only predictions without random effects
  mu <- quiet(pglmm(y ~ x,
    data = d,
    random.effects = list(list(1, sp = factor(d$sp), covar = diag(nsp)))
  ))
  expect_error(predict(mu, newdata = d), "specified in the formula")
  expect_equal(predict(mu, newdata = d, re.form = NA)[, 1], as.vector(mu$X %*% mu$B), ignore_attr = TRUE)
})

test_that("predict() with newdata works with bayesian models", {
  skip_on_cran()
  skip_if_no_inla()
  b <- quiet(pglmm(y ~ x + (1 | sp__) + (x | sp) + (1 | site) + (1 | sp__@site),
    data = d, cov_ranef = list(sp = phy), bayes = TRUE, sparse = FALSE
  ))
  expect_lt(max(abs(predict(b, newdata = d) - predict(b))), 0.05)
  expect_equal(predict(b, newdata = d, re.form = NA)[, 1], as.vector(b$X %*% b$B), ignore_attr = TRUE)
  nd <- data.frame(sp = c("s1", "new_sp"), site = c("site2", "site4"), x = c(-1, 1))
  expect_error(predict(b, newdata = nd), "allow.new.levels = TRUE")
  expect_false(anyNA(predict(b, newdata = nd, allow.new.levels = TRUE)))
})


test_that("predict(se.fit, interval) of bayesian models: posterior standard deviations and credible intervals", {
  skip_slow()
  skip_on_cran()
  skip_if_no_inla()
  # (empirical Bayes: one configuration of the hyperparameters, so that the
  # samples of the joint posterior are fast)
  bo <- list(num.threads = "1:1", control.inla = list(int.strategy = "eb"))
  nd <- data.frame(sp = c("s1", "s2", "s3"), site = c("site1", "site2", "new"), x = c(0.5, -1, 2))
  Xn <- cbind(1, nd$x)
  bg <- quiet(pglmm(y ~ x + (1 | sp__) + (1 | site), data = d, cov_ranef = list(sp = phy), bayes = TRUE,
                    bayes_options = bo))
  # without random effects: the standard deviations of X beta with the
  # posterior covariance matrix of the fixed effects
  set.seed(1)
  p0 <- predict(bg, newdata = nd, re.form = NA, se.fit = TRUE, interval = "credible", nsamp = 5000)
  expect_equal(colnames(p0$fit), c("Y_hat", "lower", "upper"))
  expect_equal(p0$fit[, "Y_hat"], predict(bg, newdata = nd, re.form = NA)[, 1])
  expect_equal(unname(p0$se.fit), sqrt(rowSums((Xn %*% vcov(bg)) * Xn)), tolerance = 0.05)
  expect_true(all(p0$fit[, "lower"] < p0$fit[, "Y_hat"] & p0$fit[, "Y_hat"] < p0$fit[, "upper"]))
  # "credible" is "confidence"; a smaller level gives narrower intervals
  set.seed(1)
  expect_equal(predict(bg, newdata = nd, re.form = NA, interval = "confidence", nsamp = 5000), p0$fit)
  p50 <- predict(bg, newdata = nd, re.form = NA, interval = "credible", level = 0.5)
  expect_true(all(p50[, "upper"] - p50[, "lower"] < p0$fit[, "upper"] - p0$fit[, "lower"]))
  # as the confidence intervals of bayes = FALSE (within 0.15 standard
  # errors), for a model whose variances are well estimated (the variance of
  # 1|sp__ is 0 with bayes = FALSE)
  bi <- quiet(pglmm(y ~ x + (1 | sp) + (1 | site), data = d, bayes = TRUE, bayes_options = bo))
  mi <- pglmm(y ~ x + (1 | sp) + (1 | site), data = d)
  set.seed(1)
  b0 <- predict(bi, newdata = nd, re.form = NA, se.fit = TRUE, interval = "credible", nsamp = 5000)
  a0 <- predict(mi, newdata = nd, re.form = NA, se.fit = TRUE, interval = "confidence")
  expect_lt(max(abs(b0$fit - a0$fit) / a0$se.fit), 0.15)
  # with the random effects: the samples of the linear predictor of the fit
  # have the posterior standard deviations of INLA
  set.seed(2)
  p1 <- predict(bg, se.fit = TRUE, interval = "confidence")
  expect_equal(p1$fit[, "Y_hat"], predict(bg)[, 1], ignore_attr = TRUE)
  sdl <- bg$inla.model$summary.linear.predictor$sd[seq_len(nrow(d))]
  expect_equal(mean(p1$se.fit / sdl), 1, tolerance = 0.05)
  # and so do the samples of the fixed and random effects for newdata (the
  # data of the fit), with the dense code and sparse_method = "flow" too
  for (args in list(list(), list(sparse = FALSE), list(sparse_method = "flow"))) {
    b <- if (length(args)) quiet(do.call(pglmm, c(list(y ~ x + (1 | sp__) + (1 | site), data = d,
                                                      cov_ranef = list(sp = phy), bayes = TRUE,
                                                      bayes_options = bo), args))) else bg
    pn <- predict(b, newdata = d, se.fit = TRUE)
    sdl <- b$inla.model$summary.linear.predictor$sd[seq_len(nrow(d))]
    expect_equal(mean(pn$se.fit / sdl), 1, tolerance = 0.05)
  }
  # a new site: drawn with the variance of the term (as bayes = FALSE, which
  # is conditional on the estimated variances)
  set.seed(3)
  pn <- predict(bi, newdata = nd, se.fit = TRUE, interval = "credible", allow.new.levels = TRUE)
  an <- predict(mi, newdata = nd, se.fit = TRUE, interval = "confidence", allow.new.levels = TRUE)
  expect_equal(unname(pn$se.fit), unname(an$se.fit), tolerance = 0.2)
  expect_lt(max(abs(pn$fit - an$fit) / an$se.fit), 0.3)
  expect_gt(pn$se.fit[[3]], max(pn$se.fit[1:2]))
  # a new species of the phylogenetic term without cov_ranef: NA (as bayes = FALSE)
  nd2 <- data.frame(sp = c("s1", "zz"), site = "site1", x = 0)
  expect_equal(is.na(predict(bg, newdata = nd2, se.fit = TRUE, allow.new.levels = TRUE)$se.fit),
               c(`1` = FALSE, `2` = TRUE))
  expect_error(predict(bg, re.form = ~ (1 | site), se.fit = TRUE), "re.form = NULL")
  expect_error(predict(mi, interval = "credible"), "bayes = TRUE")

  # binomial models: intervals on the scale of the response are those of the
  # transformed samples
  bb <- quiet(pglmm(cbind(succ, fail) ~ x + (1 | sp__) + (1 | site), data = d, family = "binomial",
                    cov_ranef = list(sp = phy), bayes = TRUE, bayes_options = bo))
  for (rf in list(NA, NULL)) {
    set.seed(4)
    pl <- predict(bb, newdata = nd[1:2, ], re.form = rf, interval = "credible")
    set.seed(4)
    pr <- predict(bb, newdata = nd[1:2, ], re.form = rf, interval = "credible", type = "response")
    expect_equal(pr, plogis(pl), tolerance = 1e-3)
  }
  set.seed(5)
  pr <- predict(bb, type = "response", interval = "credible")
  expect_equal(pr[, "Y_hat"], fitted(bb), ignore_attr = TRUE)
  expect_true(mean(pr[, "lower"] < fitted(bb) & fitted(bb) < pr[, "upper"]) > 0.95)

  # without the posterior samples: only without random effects
  bn <- quiet(pglmm(y ~ x + (1 | sp__) + (1 | site), data = d, cov_ranef = list(sp = phy), bayes = TRUE,
                    bayes_options = bo, posterior.sample = FALSE))
  set.seed(6)
  expect_equal(unname(predict(bn, newdata = nd, re.form = NA, se.fit = TRUE, nsamp = 5000)$se.fit),
               sqrt(rowSums((Xn %*% vcov(bn)) * Xn)), tolerance = 0.05)
  expect_error(predict(bn, se.fit = TRUE), "posterior.sample = TRUE")
})

test_that("predict(type = \"response\", interval) of zero-inflated bayesian models uses zi of each sample", {
  skip_on_cran()
  skip_if_no_inla()
  bo <- list(num.threads = "1:1", control.inla = list(int.strategy = "eb"))
  set.seed(7)
  d$zc <- ifelse(runif(nrow(d)) < 0.3, 0, d$cnt)
  bz <- quiet(pglmm(zc ~ x + (1 | sp__), data = d, cov_ranef = list(sp = phy), bayes = TRUE,
                    family = "zeroinflated.poisson", bayes_options = bo))
  nd <- data.frame(sp = c("s1", "s2"), x = c(0, 1))
  set.seed(8)
  pr <- predict(bz, newdata = nd, re.form = NA, type = "response", se.fit = TRUE, interval = "credible")
  expect_equal(pr$fit[, "Y_hat"], predict(bz, newdata = nd, re.form = NA, type = "response")[, 1])
  expect_true(all(pr$fit[, "lower"] < pr$fit[, "Y_hat"] & pr$fit[, "Y_hat"] < pr$fit[, "upper"]))
  # the mean (1 - zi) mu: below the interval of mu
  pm <- predict(bz, newdata = nd, re.form = NA, interval = "credible")
  expect_true(all(pr$fit[, "upper"] < exp(pm[, "upper"])))
  set.seed(9)
  pi <- predict(bz, type = "response", interval = "credible")
  expect_equal(pi[, "Y_hat"], fitted(bz), ignore_attr = TRUE)
  expect_true(all(pi[, "lower"] < fitted(bz) & fitted(bz) < pi[, "upper"]))
})

test_that("predict(se.fit = TRUE) gives the prediction errors of the mixed model equations", {
  set.seed(4)
  nsp <- 15
  phy <- ape::rcoal(nsp, tip.label = paste0("sp", 1:nsp))
  d <- expand.grid(sp = phy$tip.label, site = paste0("s", 1:5), stringsAsFactors = FALSE)
  d <- d[sample(nrow(d), 60), ]
  u <- as.numeric(t(chol(ape::vcv(phy))) %*% rnorm(nsp))
  d$x <- rnorm(nrow(d))
  d$y <- 0.3 * d$x + u[match(d$sp, phy$tip.label)] + rnorm(5, sd = 0.7)[match(d$site, paste0("s", 1:5))] +
    rnorm(nrow(d))
  m <- qpglmm(y ~ x + (1 | sp__) + (1 | site), d, cov_ranef = list(sp = phy), REML = FALSE)
  # dense mixed model equations with the covariance matrix of the tips
  V <- ape::vcv(phy)
  V <- V / mean(diag(V)) # standardized as by pglmm()
  sts <- sort(unique(d$site))
  zrow <- function(sp, site) {
    Zsp <- outer(sp, phy$tip.label, "==") * 1
    cbind(Zsp, Zsp, outer(site, sts, "==") * 1)
  }
  X <- cbind(1, d$x)
  Z <- zrow(d$sp, d$site)
  v <- VarCorr(m)
  s2 <- v["residual", "Variance"]
  G <- as.matrix(Matrix::bdiag(v["1|sp", "Variance"] * diag(nsp), v["1|sp__", "Variance"] * V,
                               v["1|site", "Variance"] * diag(length(sts))))
  Cm <- rbind(cbind(crossprod(X), crossprod(X, Z)), cbind(crossprod(Z, X), crossprod(Z) + s2 * MASS::ginv(G)))
  pev <- function(W) s2 * rowSums((W %*% MASS::ginv(Cm)) * W)
  # (given the variances)
  p <- predict(given_par(m), se.fit = TRUE)
  expect_equal(unname(p$se.fit), sqrt(pev(cbind(X, Z))), tolerance = 1e-8)
  expect_equal(as.vector(p$fit), as.vector(fitted(m)), tolerance = 1e-8)
  # new combinations of levels, and a new site (its variance is added)
  nd <- data.frame(sp = c("sp1", "sp2", "sp3"), site = c("s1", "s2", "new"), x = c(0.5, -1, 0))
  pn <- predict(given_par(m), newdata = nd, se.fit = TRUE, allow.new.levels = TRUE)
  Wn <- cbind(1, nd$x, zrow(nd$sp, nd$site))
  expect_equal(unname(pn$se.fit), sqrt(pev(Wn) + c(0, 0, v["1|site", "Variance"])), tolerance = 1e-8)
  expect_error(predict(m, newdata = nd, se.fit = TRUE), "allow.new.levels")
  # without random effects: x' vcov x; intervals
  p0 <- predict(m, newdata = nd, re.form = NA, se.fit = TRUE)
  Xn <- cbind(1, nd$x)
  expect_equal(unname(p0$se.fit), sqrt(rowSums((Xn %*% vcov(m)) * Xn)), tolerance = 1e-10)
  ci <- predict(given_par(m), newdata = nd[1:2, ], interval = "confidence", level = 0.9)
  expect_equal(colnames(ci), c("Y_hat", "lower", "upper"))
  expect_equal(ci[, "upper"] - ci[, "Y_hat"], qnorm(0.95) * pn$se.fit[1:2], tolerance = 1e-8,
               ignore_attr = TRUE)
  # the dense code: only without random effects
  md <- qpglmm(y ~ x + (1 | sp__) + (1 | site), d, cov_ranef = list(sp = phy), REML = FALSE, sparse = FALSE)
  expect_error(predict(md, newdata = nd[1:2, ], se.fit = TRUE), "re.form = NA")
  expect_equal(predict(md, newdata = nd[1:2, ], se.fit = TRUE, re.form = NA)$se.fit,
               sqrt(rowSums((Xn[1:2, ] %*% vcov(md)) * Xn[1:2, ])), tolerance = 1e-8, ignore_attr = TRUE)
})

test_that("predict(se.fit = TRUE) of binomial models: as glmmTMB without random effects", {
  skip_on_cran() # (compares with another package)
  skip_if_not_installed("glmmTMB")
  set.seed(5)
  d <- expand.grid(sp = paste0("sp", 1:30), site = paste0("s", 1:6), stringsAsFactors = FALSE)
  d$x <- rnorm(nrow(d))
  d$pa <- rbinom(nrow(d), 1, plogis(0.5 * d$x + rnorm(30)[match(d$sp, paste0("sp", 1:30))] +
                                     rnorm(6, sd = 0.6)[match(d$site, paste0("s", 1:6))]))
  m <- qpglmm(pa ~ x + (1 | sp) + (1 | site), d, "binomial", REML = FALSE)
  expect_false(pglmm_is_singular(m))
  g <- glmmTMB::glmmTMB(pa ~ x + (1 | sp) + (1 | site), d, family = binomial)
  nd <- d[1:6, ]
  a <- predict(m, newdata = nd, re.form = NA, se.fit = TRUE, type = "response")
  b <- predict(g, newdata = nd, re.form = NA, se.fit = TRUE, type = "response")
  expect_equal(as.vector(a$fit), as.vector(b$fit), tolerance = 1e-5)
  expect_equal(unname(a$se.fit), unname(b$se.fit), tolerance = 1e-3)
  # with the random effects: conditional on the variances (glmmTMB also
  # includes their uncertainty, so its standard errors are slightly larger)
  a1 <- predict(m, newdata = nd, se.fit = TRUE)
  b1 <- predict(g, newdata = nd, se.fit = TRUE)
  expect_true(all(a1$se.fit <= b1$se.fit * 1.001 & a1$se.fit > 0.8 * b1$se.fit))
})

test_that("predict() with newdata uses the contrasts of the fit", {
  set.seed(4)
  d <- data.frame(sp = rep(paste0("sp", 1:10), 6), site = rep(paste0("s", 1:6), each = 10))
  d$g <- factor(sample(c("a", "b", "c"), nrow(d), TRUE))
  d$y <- rnorm(nrow(d)) + as.integer(d$g)
  nd <- data.frame(g = c("a", "b", "c"))
  op <- options(contrasts = c("contr.sum", "contr.poly"))
  on.exit(options(op))
  m <- qpglmm(y ~ g + (1 | sp) + (1 | site), d)
  p1 <- predict(m, newdata = nd, re.form = NA)
  options(contrasts = c("contr.helmert", "contr.poly"))
  expect_equal(predict(m, newdata = nd, re.form = NA), p1)
  options(op)
  expect_equal(predict(m, newdata = nd, re.form = NA), p1)
  expect_equal(as.vector(p1), as.vector(tapply(fitted(m), d$g, mean)), tolerance = 0.3)
})

test_that("simulate() gives proportions for binomial proportions with weights", {
  set.seed(5)
  d <- data.frame(sp = rep(paste0("sp", 1:10), 6), site = rep(paste0("s", 1:6), each = 10))
  d$tr <- sample(2:6, nrow(d), TRUE)
  d$suc <- rbinom(nrow(d), d$tr, 0.4)
  m <- qpglmm(I(suc / tr) ~ 1 + (1 | sp) + (1 | site), d, family = "binomial", weights = tr)
  s <- simulate(m, nsim = 3, seed = 1)
  expect_true(all(s >= 0 & s <= 1))
  expect_equal(s * d$tr, round(s * d$tr))
  mc <- qpglmm(cbind(suc, tr - suc) ~ 1 + (1 | sp) + (1 | site), d, family = "binomial")
  expect_equal(s, simulate(mc, nsim = 3, seed = 1) / d$tr, ignore_attr = TRUE)
})

test_that("Pearson and working residuals agree with glmmTMB and lme4", {
  skip_on_cran()
  skip_if_not_installed("glmmTMB")
  skip_if_not_installed("lme4")
  f <- ~ x + (1 | sp) + (1 | site)
  dd <- d
  dd$prop <- dd$succ / dd$size
  set.seed(5)
  dd$nb <- rnbinom(nrow(dd), mu = exp(0.5 * eta), size = 2)
  dd$pr <- rbeta(nrow(dd), plogis(eta) * 10, (1 - plogis(eta)) * 10)
  dd$g <- rgamma(nrow(dd), shape = 3, rate = 3 / exp(0.5 * eta))
  dd$zip <- dd$cnt * (runif(nrow(dd)) > 0.2)
  both <- function(resp, fam, tfam, ...) {
    fo <- stats::update(f, stats::as.formula(paste(resp, "~ .")))
    list(m = qpglmm(fo, dd, family = fam, REML = FALSE, ...),
         t = suppressWarnings(glmmTMB::glmmTMB(fo, dd, family = tfam, ...)))
  }
  near <- function(a, b) expect_lt(max(abs(a - b)), 1e-4)
  for (z in list(both("cnt", "poisson", stats::poisson),
                 both("nb", "nbinomial", glmmTMB::nbinom2),
                 both("prop", "binomial", stats::binomial, weights = dd$size),
                 both("pr", "beta", glmmTMB::beta_family()),
                 both("g", "Gamma", stats::Gamma(link = "log")))) {
    for (ty in c("pearson", "working")) near(residuals(z$m, type = ty), residuals(z$t, type = ty))
  }
  # zero-inflated poisson: the variance (1 - zi) mu (1 + zi mu)
  mz <- qpglmm(zip ~ x + (1 | sp) + (1 | site), dd, family = "zeroinflated.poisson", REML = FALSE)
  tz <- glmmTMB::glmmTMB(zip ~ x + (1 | sp) + (1 | site), dd, family = stats::poisson, ziformula = ~1)
  near(residuals(mz, type = "pearson"), residuals(tz, type = "pearson"))
  expect_error(residuals(mz, type = "working"), "zero-inflated")
  # beta-binomial: with the overdispersion (glmmTMB uses the binomial variance)
  dd$bb <- rbinom(nrow(dd), dd$size, rbeta(nrow(dd), plogis(eta) * 4, (1 - plogis(eta)) * 4)) / dd$size
  mb <- qpglmm(bb ~ x + (1 | sp) + (1 | site), dd, family = "betabinomial", weights = dd$size, REML = FALSE)
  mu <- fitted(mb)
  v <- mu * (1 - mu) / dd$size * (1 + (dd$size - 1) / (mb$phi + 1))
  expect_equal(residuals(mb, type = "pearson"), (dd$bb - mu) / sqrt(v))
  # gaussian: as lme4 (Pearson residuals are not scaled)
  dd$w <- runif(nrow(dd), 0.5, 2)
  m <- pglmm(y ~ x + (1 | sp) + (1 | site), data = dd, weights = w, REML = TRUE)
  l <- lme4::lmer(y ~ x + (1 | sp) + (1 | site), data = dd, weights = w)
  near(residuals(m, type = "pearson"), residuals(l, type = "pearson"))
  near(residuals(m, type = "working"), residuals(l, type = "working"))
  expect_equal(residuals(m, type = "pearson", scaled = TRUE), residuals(m, scaled = TRUE))
})

test_that("predict() without newdata gives the same fit with se.fit and interval (1|obs)", {
  set.seed(1)
  d <- data.frame(sp = factor(rep(letters[1:10], each = 6)), site = factor(rep(1:6, 10)))
  d$x <- rnorm(60)
  d$cnt <- rpois(60, exp(0.5 + d$x + rnorm(10)[d$sp] + rnorm(60, sd = 0.5)))
  for (meth in c("Laplace", "PQL")) {
    m <- suppressMessages(pglmm(cnt ~ x + (1 | sp), d, family = "poisson", method = meth))
    expect_true("1|obs" %in% names(m$ss))
    p0 <- predict(m)
    p1 <- predict(m, se.fit = TRUE)
    p2 <- predict(m, interval = "confidence", type = "response")
    expect_equal(unname(p1$fit[, 1]), unname(p0[, 1]))
    expect_equal(unname(p2[, "Y_hat"]), unname(fitted(m)))
    expect_true(all(p2[, "lower"] < p2[, "Y_hat"] & p2[, "Y_hat"] < p2[, "upper"]))
  }
})

pred_phy_data <- function() {
  set.seed(1)
  phy <- ape::rcoal(12, tip.label = paste0("t", 1:12))
  V <- ape::vcv(phy)
  u <- as.vector(t(chol(V)) %*% rnorm(12)) * 2
  names(u) <- phy$tip.label
  d <- expand.grid(sp = paste0("t", 1:10), site = paste0("s", 1:5), stringsAsFactors = FALSE)
  d$x <- rnorm(50)
  d$y <- d$x + 3 * u[d$sp] + rnorm(5)[as.integer(factor(d$site))] + rnorm(50, sd = 0.5)
  # t13: a sister species of t1, with a branch of (almost) zero length
  phy2 <- ape::bind.tree(phy, ape::read.tree(text = "(t13:1e-9);"), where = which(phy$tip.label == "t1"),
                         position = 1e-9)
  list(d = d, phy = phy, phy2 = phy2, V = V)
}

test_that("predict(newdata, cov_ranef): new species of phylogenetic terms from the phylogeny", {
  p <- pred_phy_data()
  m <- suppressWarnings(suppressMessages(pglmm(y ~ x + (1 | sp__) + (1 | site), p$d,
                                                cov_ranef = list(sp = p$phy))))
  nd <- data.frame(sp = c("t11", "t1", "t13"), site = "s1", x = 0)
  # without cov_ranef: zero for the new species
  p0 <- predict(m, newdata = nd, allow.new.levels = TRUE)
  expect_equal(p0[1, 1], unname(m$B[1] + ranef(m)[["1|site"]]$estimate[1]))
  pr <- predict(m, newdata = nd, allow.new.levels = TRUE, se.fit = TRUE, cov_ranef = list(sp = p$phy2))
  # the best linear unbiased prediction from the species of the data
  r <- ranef(m)[["1|sp__"]]
  w <- solve(p$V[r$sp, r$sp], p$V[r$sp, "t11"])
  expect_equal(pr$fit[1, 1], unname(m$B[1] + sum(w * r$estimate) + ranef(m)[["1|site"]]$estimate[1]),
               tolerance = 1e-8)
  # a sister species with a branch of length zero: the phylogenetic effect of t1
  # (and zero for the new level of the non-phylogenetic 1|sp)
  r1 <- ranef(m)[["1|sp"]]
  expect_equal(pr$fit[3, 1], pr$fit[2, 1] - r1$estimate[r1$sp == "t1"], tolerance = 1e-6)
  expect_true(is.finite(pr$se.fit[[3]]))
  # a new species is less certain than an observed one
  expect_gt(pr$se.fit[[1]], pr$se.fit[[2]])
  # nested terms: a species at a site where it was not observed
  d <- p$d[-1, ] # (t1 at s1)
  mn <- suppressWarnings(suppressMessages(pglmm(y ~ x + (1 | sp__) + (1 | site) + (1 | sp__@site), d,
                                                 cov_ranef = list(sp = p$phy))))
  nd1 <- data.frame(sp = "t1", site = "s1", x = 0)
  rn <- ranef(mn)[["1|sp__@site"]]
  rn <- rn[rn$site == "s1", ]
  w <- solve(p$V[rn$sp, rn$sp], p$V[rn$sp, "t1"])
  pn <- predict(mn, newdata = nd1, cov_ranef = list(sp = p$phy), se.fit = TRUE)
  expect_equal(pn$fit[1, 1], predict(mn, newdata = nd1, re.form = ~ (1 | sp) + (1 | sp__) + (1 | site))[1, 1] +
                 sum(w * rn$estimate), tolerance = 1e-8)
  expect_true(is.finite(pn$se.fit))
})

test_that("predict() with re.form giving some of the random terms", {
  p <- pred_phy_data()
  m <- suppressWarnings(suppressMessages(pglmm(y ~ x + (1 | sp__) + (1 | site), p$d,
                                                cov_ranef = list(sp = p$phy))))
  r <- ranef(m)
  fx <- as.vector(m$X %*% m$B)
  ps <- predict(m, re.form = ~ (1 | site))[, 1]
  expect_equal(unname(ps), fx + r[["1|site"]]$estimate[match(p$d$site, r[["1|site"]]$site)])
  pall <- predict(m, re.form = ~ (1 | sp) + (1 | sp__) + (1 | site))[, 1]
  expect_equal(unname(pall), unname(predict(m)[, 1]), tolerance = 1e-6)
  expect_equal(predict(m, newdata = p$d[1:3, ], re.form = ~ (1 | site))[, 1], ps[1:3], ignore_attr = TRUE)
  expect_error(predict(m, re.form = ~ (1 | foo)), "not in the model")
  expect_error(predict(m, re.form = ~ (1 | site), se.fit = TRUE), "re.form = NULL")
})

test_that("simulate(newdata): conditional, or with new values of the random effects", {
  p <- pred_phy_data()
  m <- suppressWarnings(suppressMessages(pglmm(y ~ x + (1 | sp__) + (1 | site), p$d,
                                                cov_ranef = list(sp = p$phy))))
  s1 <- as.matrix(simulate(m, nsim = 4000, seed = 1, newdata = p$d[1:4, ]))
  expect_equal(dim(s1), c(4, 4000))
  expect_equal(rowMeans(s1), unname(predict(m, newdata = p$d[1:4, ])[, 1]), tolerance = 0.05, ignore_attr = TRUE)
  # new values of the random effects: the covariances of simulate(re.form = NA)
  a <- simulate(m, nsim = 20000, seed = 1, re.form = NA)[1:4, ]
  b <- simulate(m, nsim = 20000, seed = 2, re.form = NA, newdata = p$d[1:4, ])
  expect_equal(cov(t(b)), cov(t(a)), tolerance = 0.06, ignore_attr = TRUE)
  # new species need the phylogeny
  nd <- data.frame(sp = c("t11", "t1"), site = "s1", x = 0)
  expect_error(simulate(m, newdata = nd, re.form = NA), "give it in cov_ranef")
  expect_equal(dim(simulate(m, nsim = 2, newdata = nd, re.form = NA, cov_ranef = list(sp = p$phy))), c(2, 2))
  # poisson: 1|obs drawn for each row
  p$d$cnt <- rpois(50, exp(0.3 * p$d$y))
  mp <- suppressWarnings(suppressMessages(pglmm(cnt ~ x + (1 | sp__) + (1 | site), p$d, family = "poisson",
                                                 cov_ranef = list(sp = p$phy))))
  a <- simulate(mp, nsim = 20000, seed = 1, re.form = NA)[1:3, ]
  b <- simulate(mp, nsim = 20000, seed = 2, re.form = NA, newdata = p$d[1:3, ])
  expect_equal(rowMeans(b), rowMeans(a), tolerance = 0.05)
  expect_error(simulate(m, newdata = p$d[1:2, ], re.form = NA, nsim = 1)[1, ], NA)
  # re.form with some terms, without newdata: conditional on 1|site, new values of the others
  s <- simulate(m, nsim = 20000, seed = 3, re.form = ~ (1 | site))
  expect_equal(dim(s), c(50L, 20000L))
  expect_equal(unname(rowMeans(s)), unname(predict(m, re.form = ~ (1 | site))[, 1]), tolerance = 0.03)
  v <- m$s2resid + m$s2r[["1|sp"]] * m$scale_factors[["1|sp"]] + m$s2r[["1|sp__"]] * m$scale_factors[["1|sp__"]]
  expect_equal(mean(apply(s, 1, var)), unname(v), tolerance = 0.03)
  expect_error(simulate(m, re.form = ~ (1 | site), full = TRUE), "re.form = NULL or NA")
})

test_that("simulate(re.form = <formula>) of the data of the fit uses the prior weights and trials", {
  dw <- d
  dw$w <- rep(c(0.2, 5), length.out = nrow(dw))
  m <- pglmm(y ~ x + (1 | sp) + (1 | site), data = dw, weights = w)
  set.seed(1)
  s <- simulate(m, 4000, re.form = ~ (1 | site))
  # the variance of the simulations given the site effects: that of 1|sp plus
  # s2resid / w (the weights were ignored: the same for both)
  v <- apply(s, 1, var)
  v.exp <- m$s2r[["1|sp"]] + as.numeric(m$s2resid) / dw$w
  expect_lt(max(abs(v / v.exp - 1)), 0.15)
  # binomial proportions with the numbers of trials as weights (an error
  # asking for the numbers of trials in newdata)
  dw$prop <- dw$succ / dw$size
  mb <- suppressMessages(pglmm(prop ~ x + (1 | sp) + (1 | site), data = dw, family = "binomial",
                               weights = size))
  sb <- simulate(mb, 3, re.form = ~ (1 | site))
  expect_true(all(sb >= 0 & sb <= 1))
  expect_true(all(abs(sb * dw$size - round(sb * dw$size)) < 1e-8))
  # other prior weights: ignored, with a warning (as with re.form = NULL or NA)
  mp <- suppressMessages(pglmm(cnt ~ x + (1 | sp) + (1 | site), data = dw, family = "poisson", weights = w))
  expect_warning(simulate(mp, 2, re.form = ~ (1 | site)), "ignoring prior weights")
})

test_that("pglmm_predicted_values() with re.form of some random terms, as predict()", {
  m <- pglmm(y ~ x + (1 | sp) + (1 | site), data = d)
  p <- pglmm_predicted_values(m, re.form = ~ (1 | site))$Y_hat
  # (it was taken as re.form = NA)
  expect_equal(p, unname(predict(m, re.form = ~ (1 | site))[, 1]))
  expect_false(isTRUE(all.equal(p, pglmm_predicted_values(m, re.form = NA)$Y_hat)))
  expect_error(pglmm_predicted_values(m, re.form = "bogus"), "re.form should be NULL, NA or a formula")
})

test_that("simulate() of pglmm_compare fits with newdata takes the species from the row names", {
  set.seed(3)
  tr <- ape::rcoal(25)
  dc <- data.frame(x = rnorm(25), row.names = tr$tip.label)
  dc$y <- dc$x + rnorm(25)
  mc <- pglmm_compare(y ~ x, data = dc, phy = tr)
  nd <- dc[1:3, ]
  # ("newdata does not have the variables of the random term '1|sp__'")
  s <- simulate(mc, 2, newdata = nd, re.form = NA)
  expect_equal(dim(s), c(3, 2))
  expect_equal(rownames(s), rownames(nd))
  s2 <- simulate(mc, 2, newdata = nd)
  expect_equal(rownames(s2), rownames(nd))
})

test_that("simulate() returns a data frame with a seed attribute, and restores the random number generator", {
  set.seed(1)
  d <- data.frame(sp = rep(letters[1:10], 8), site = rep(paste0("s", 1:8), each = 10), x = rnorm(80))
  d$y <- rnorm(80)
  d$n <- sample(2:6, 80, TRUE)
  d$p <- rbinom(80, d$n, 0.4) / d$n
  d$vi <- runif(80, 0.1, 0.3)
  rownames(d) <- paste0("r", 1:80)
  m <- quiet(pglmm(y ~ x + (1 | sp) + (1 | site), d))
  set.seed(5)
  a <- runif(1)
  set.seed(5)
  s <- simulate(m, nsim = 2, seed = 9)
  expect_equal(runif(1), a) # (the state before simulate() is restored)
  expect_s3_class(s, "data.frame")
  expect_equal(names(s), c("sim_1", "sim_2"))
  expect_equal(rownames(s), rownames(d))
  expect_equal(attr(s, "seed"), 9, ignore_attr = TRUE)
  expect_identical(simulate(m, nsim = 2, seed = 9), s)
  expect_length(simulate(m, seed = 1)[[1]], 80) # (the lme4 idiom)
  # samp_var models without a residual: newdata with their sampling variances
  sv <- quiet(pglmm(y ~ x + (1 | sp), d, samp_var = vi, add.obs.re = FALSE))
  s1 <- simulate(sv, nsim = 2000, newdata = d[1:3, ], seed = 2)
  expect_equal(unname(apply(s1, 1, var)), d$vi[1:3], tolerance = 0.15)
  expect_warning(simulate(sv, nsim = 2, newdata = d[1:3, c("x", "sp")]), "sampling variances")
  # binomial proportions with weights: the trials of newdata from the weights
  bp <- quiet(pglmm(p ~ x + (1 | sp), d, family = "binomial", weights = n))
  s2 <- as.matrix(simulate(bp, nsim = 3, newdata = d[1:3, ], seed = 3))
  expect_true(all(abs(s2 * d$n[1:3] - round(s2 * d$n[1:3])) < 1e-8))
})

test_that("simulate(newdata) of a term with repulsion draws from the inverse of the phylogenetic covariance", {
  m <- quiet(pglmm(y ~ x + (1 | sp__@site), data = d, cov_ranef = list(sp = phy), repulsion = TRUE))
  m$s2n[] <- 5
  m$s2resid <- 1e-8
  C <- ape::vcv(phy)
  S <- solve(C[sort(unique(d$sp)), sort(unique(d$sp))])
  pr <- which(C == max(C[upper.tri(C)]), arr.ind = TRUE)[1, ]
  sps <- rownames(C)[pr]
  nd <- data.frame(x = 0, sp = sort(unique(d$sp)), site = "site1")
  set.seed(1)
  s <- as.matrix(simulate(m, 4000, newdata = nd, re.form = NA))
  i <- match(sps, nd$sp)
  # (the closest species are negatively correlated, as in the fit)
  expect_lt(abs(cor(s[i[1], ], s[i[2], ]) - cov2cor(S)[sps[1], sps[2]]), 0.05)
  # new species of a term with repulsion: an error, not the phylogenetic covariance
  m2 <- quiet(pglmm(y ~ x + (1 | sp__@site), data = d[d$sp != sps[1], ],
                    cov_ranef = list(sp = phy), repulsion = TRUE))
  nd2 <- data.frame(x = 0, sp = sps[1], site = "site1")
  expect_error(simulate(m2, 2, newdata = nd2, re.form = NA, cov_ranef = list(sp = phy)),
               "with repulsion")
  expect_error(predict(m2, newdata = nd2, cov_ranef = list(sp = phy)), "with repulsion")
  expect_error(predict(m2, newdata = nd2, cov_ranef = list(sp = phy), se.fit = TRUE), "with repulsion")
  expect_equal(predict(m2, newdata = nd2, cov_ranef = list(sp = phy), allow.new.levels = TRUE)[, 1],
               predict(m2, newdata = nd2, re.form = NA)[, 1], ignore_attr = TRUE)
})

test_that("predict() and simulate() of the data of the fit name the rows as fitted()", {
  dn <- d
  rownames(dn) <- paste0("r", seq_len(nrow(dn)))
  m <- quiet(pglmm(y ~ x + (1 | sp__) + (1 | site), data = dn, cov_ranef = list(sp = phy)))
  rn <- names(fitted(m))
  expect_equal(rn, rownames(dn))
  expect_equal(rownames(predict(m)), rn)
  expect_equal(rownames(predict(m, re.form = NA, type = "response")), rn)
  expect_equal(rownames(predict(m, se.fit = TRUE)$fit), rn)
  expect_equal(rownames(simulate(m, 2, seed = 1)), rn)
  expect_equal(rownames(simulate(m, 2, seed = 1, re.form = ~ (1 | site))), rn)
})

test_that("new combinations of nested terms are predicted from the phylogeny of the fit", {
  p <- sim_pglmm_data(nsp = 25, nsite = 8, seed = 31)
  d <- p$d
  set.seed(31)
  C <- ape::vcv(p$phy, corr = TRUE)
  d$y <- d$y + as.vector(t(chol(C)) %*% matrix(rnorm(25 * 8), 25))
  obs <- sort(sample(nrow(d), 90))
  nd <- d[-obs, ]
  nd <- nd[nd$sp %in% d$sp[obs] & nd$site %in% d$site[obs], ]
  fit <- function(...) qpglmm(y ~ x + (1 | sp__) + (1 | sp__@site), data = d[obs, ], cov_ranef = list(sp = p$phy), ...)
  m <- fit()
  a <- predict(m, newdata = nd, se.fit = TRUE)
  # the conditional means and standard errors, given the estimates (variances
  # and fixed effects), of the joint normal distribution
  o <- d[obs, ]
  s2 <- c(m$s2r, m$s2n)
  V <- function(a, b) {
    same.site <- outer(as.character(a$site), as.character(b$site), "==")
    Ck <- C[as.character(a$sp), as.character(b$sp)]
    s2[["1|sp"]] * outer(as.character(a$sp), as.character(b$sp), "==") +
      s2[["1|sp__"]] * Ck +
      s2[["1|sp__@site"]] * Ck * same.site
  }
  Voo <- V(o, o) + diag(as.numeric(m$s2resid), nrow(o))
  ref <- cbind(1, nd$x) %*% m$B + V(nd, o) %*% solve(Voo, o$y - m$X %*% m$B)
  expect_equal(unname(a$fit[, 1]), as.vector(ref), tolerance = 1e-6)
  expect_false(anyNA(a$se.fit))
  # as with the phylogeny given again, with and without allow.new.levels
  given <- predict(m, newdata = nd, se.fit = TRUE, cov_ranef = list(sp = p$phy))
  expect_equal(a, given)
  expect_equal(predict(m, newdata = nd, allow.new.levels = TRUE), a$fit)
  # the default code, and a cov_ranef without the variable
  expect_equal(predict(fit(sparse = FALSE), newdata = nd), a$fit, tolerance = 1e-3)
  expect_equal(predict(m, newdata = nd, cov_ranef = list(other = p$phy)), a$fit)
  # new sites still need allow.new.levels = TRUE
  nd$site <- "new"
  expect_error(predict(m, newdata = nd), "allow.new.levels = TRUE")
})

test_that("simulate(newdata) of nested terms: the variance of the fit with unequal replication", {
  sp <- letters[1:10]
  V <- diag(rep(c(1, 9), each = 5))
  dimnames(V) <- list(sp, sp)
  set.seed(6)
  d <- expand.grid(sp = sp, site = 1:12)
  d$u <- rnorm(120, sd = sqrt(diag(V)[d$sp]))
  d <- d[rep(1:120, ifelse(d$sp %in% sp[1:5], 10, 1)), ]
  d$y <- d$u + rnorm(nrow(d), sd = 0.2)
  d$y[3] <- NA # (not in the fit)
  for (sparse in c(TRUE, FALSE)) {
    m <- qpglmm(y ~ 1 + (1 | sp__@site), d, cov_ranef = list(sp = V), sparse = sparse)
    s <- as.matrix(simulate(m, 5000, re.form = NA, seed = 1, newdata = d[c(1, 55), ]))
    # (the covariance matrix of the fit: V divided by its mean variance over species)
    expect_equal(unname(apply(s, 1, var)), unname(m$s2resid + as.numeric(m$s2n) * c(1, 9) / 5), tolerance = 0.06)
  }
})

test_that("a grouping variable called obs is a random term as others", {
  set.seed(9)
  d <- data.frame(obs = rep(1:20, each = 10), x = rnorm(200))
  d$g <- d$obs
  d$y <- rnorm(20, sd = 3)[d$obs] + d$x + rnorm(200)
  d$b <- rbinom(200, 1, plogis(d$y))
  for (family in c("gaussian", "binomial")) {
    d$z <- if (family == "gaussian") d$y else d$b
    m1 <- qpglmm(z ~ x + (1 | obs), d, family = family)
    m2 <- qpglmm(z ~ x + (1 | g), d, family = family)
    expect_equal(predict(m1, newdata = d), predict(m2, newdata = d))
    for (re.form in list(NULL, NA)) {
      expect_equal(simulate(m1, 5, newdata = d, seed = 5, re.form = re.form),
                   simulate(m2, 5, newdata = d, seed = 5, re.form = re.form))
    }
    expect_false(pglmm_added_obs(m1))
    expect_false(any(grepl("add.obs.re", capture.output(summary(m1)))))
  }
  # (the term that pglmm() adds)
  d$n <- rpois(200, exp(0.3 * d$y))
  expect_true(pglmm_has_obs_term(qpglmm(n ~ x + (1 | g), d, family = "poisson")))
})

test_that("predict(): the linear predictor of the fit, not from rounded means", {
  set.seed(17)
  d <- data.frame(g = rep(1:25, each = 10), x = rnorm(250), o = c(60, -60, rep(0, 248)))
  u <- rnorm(25)
  for (link in c("logit", "cloglog", "probit")) {
    d$y <- rbinom(250, 1, make.link(link)$linkinv(d$x + d$o + u[d$g]))
    m <- qpglmm(y ~ x + offset(o) + (1 | g), d, binomial(link))
    expect_equal(predict(m), predict(m, newdata = d), tolerance = 1e-6, ignore_attr = TRUE)
    # (fits of earlier versions: from the means, bounded for large values)
    m$eta <- NULL
    expect_equal(predict(m)[3:12, ], predict(m, newdata = d)[3:12, ], tolerance = 1e-6, ignore_attr = TRUE)
    expect_lt(predict(m)[1, ], 40)
  }
})

test_that("predict(re.form = NA, se.fit = TRUE) does not depend on the origin of the predictors", {
  set.seed(9)
  d <- data.frame(g = rep(1:20, each = 10), x = rnorm(200))
  d$y <- rnorm(20)[d$g] + d$x + rnorm(200)
  d$b <- rbinom(200, 1, plogis(d$y))
  d$n <- rpois(200, exp(0.3 * d$y)) * rbinom(200, 1, 0.7)
  # (models of the other families cannot be fitted with 1e8 or more)
  d$far <- d$x + 1e6
  d$very.far <- d$x + 1e9
  fits <- function(x) {
    f <- function(y) reformulate(c(if (x == "far" && y == "y") "very.far" else x, "(1 | g)"), y)
    list(qpglmm(f("y"), d), qpglmm(f("y"), d, sparse = FALSE), qpglmm(f("b"), d, family = "binomial"),
         qpglmm(f("b"), d, family = "binomial", method = "PQL"),
         qpglmm(f("n"), d, family = "zeroinflated.poisson", add.obs.re = FALSE))
  }
  a <- fits("x")
  b <- fits("far")
  for (k in seq_along(a)) {
    for (type in c("link", "response")) {
      se <- function(m) unname(predict(m, re.form = NA, se.fit = TRUE, type = type)$se.fit)
      expect_equal(se(b[[k]]), se(a[[k]]), tolerance = if (k <= 2) 1e-5 else 1e-6)
    }
    # (as from vcov(), used for fits of earlier versions)
    X <- a[[k]]$X
    expect_equal(pglmm_fixed_var(a[[k]], X), rowSums((X %*% vcov(a[[k]])) * X), ignore_attr = TRUE)
  }
})

test_that("the predictions of new species at several sites are those of each site alone", {
  set.seed(5)
  tree <- ape::rtree(16, tip.label = paste0("sp", 1:16))
  C <- ape::vcv(tree)
  lev <- expand.grid(sp = paste0("sp", 1:12), site = paste0("s", 1:6), stringsAsFactors = FALSE)
  # (sites 1 to 4 with all the species, in other orders; the others without some)
  lev <- lev[sample(nrow(lev)), ]
  lev <- lev[!(lev$site == "s5" & lev$sp %in% c("sp1", "sp7")) & !(lev$site == "s6" & lev$sp != "sp3"), ]
  new <- expand.grid(sp = c("sp13", "sp16", "sp14", "unknown", "sp15"), site = c(paste0("s", 6:1), "s7"),
                     stringsAsFactors = FALSE)
  new <- new[sample(nrow(new), 28), ]
  u <- rnorm(nrow(lev))
  est <- pglmm_blup_estimate(pglmm_blup_weights(lev, c("sp", "site"), c(TRUE, FALSE), new, C), u, nrow(new))
  w <- pglmm_blup_rows(pglmm_blup_weights(lev, c("sp", "site"), c(TRUE, FALSE), new, C), nrow(new))
  for (i in seq_len(nrow(new))) {
    S <- which(lev$site == new$site[i])
    if (new$sp[i] == "unknown" || !length(S)) {
      expect_true(is.na(est[i]))
      expect_null(w[[i]])
      next
    }
    A <- solve(C[lev$sp[S], lev$sp[S]], C[lev$sp[S], new$sp[i]])
    expect_equal(est[i], sum(A * u[S]), tolerance = 1e-10)
    expect_equal(sum(w[[i]]$w * u[w[[i]]$idx]), est[i], tolerance = 1e-10)
    expect_equal(w[[i]]$condvar, C[new$sp[i], new$sp[i]] - sum(A * C[lev$sp[S], new$sp[i]]), tolerance = 1e-10)
  }
})

test_that("fits keep what predict() needs from their data", {
  s <- sim_pglmm_data(seed = 3)
  d <- s$d
  d$f <- factor(rep(c("a", "b", "c"), length.out = nrow(d)))
  old <- options(contrasts = c("contr.sum", "contr.poly"))
  m <- qpglmm(y ~ poly(x, 2) * f + offset(n / 10) + (1 | site), d)
  options(old)
  expect_false(is.null(m$fixed.info))
  before <- m
  before$fixed.info <- NULL # (as fits of earlier versions)
  p <- predict(m, d[4:8, ], re.form = NA, se.fit = TRUE)
  expect_identical(p, predict(before, d[4:8, ], re.form = NA, se.fit = TRUE))
  expect_equal(unname(p$fit[, 1]), as.vector(m$X[4:8, ] %*% m$B) + d$n[4:8] / 10)
  expect_equal(predict(unserialize(serialize(m, NULL)), d[4:8, ], re.form = NA, se.fit = TRUE), p)
})

test_that("simulate(newdata) uses the numbers of trials of newdata after a fit to single trials", {
  s <- sim_pglmm_data(seed = 4)
  d <- s$d
  d$tr <- 1
  nd <- d[1:4, ]
  nd$tr <- 25
  counts <- qpglmm(cbind(pa, tr - pa) ~ x + (1 | site), d, "binomial", add.obs.re = FALSE)
  props <- qpglmm(pa ~ x + (1 | site), d, "binomial", weights = tr, add.obs.re = FALSE)
  binary <- qpglmm(pa ~ x + (1 | site), d, "binomial", add.obs.re = FALSE)
  p <- predict(counts, nd, type = "response")[, 1]
  a <- as.matrix(simulate(counts, newdata = nd, nsim = 2000, seed = 1))
  expect_equal(rowMeans(a), 25 * p, tolerance = 0.03, ignore_attr = TRUE)
  b <- as.matrix(simulate(props, newdata = nd, nsim = 2000, seed = 1))
  expect_equal(b, a / 25)
  # without numbers of trials: one
  expect_true(all(as.matrix(simulate(binary, newdata = nd, nsim = 5, seed = 1)) %in% 0:1))
  expect_true(all(as.matrix(simulate(props, newdata = nd[c("x", "site")], nsim = 5, seed = 1)) %in% 0:1))
})

test_that("simulate(newdata) stops for weights that are not valid", {
  d <- sim_pglmm_data()$d
  d$w <- 10
  m <- qpglmm(y ~ x + (1 | sp), d, weights = w)
  nd <- d[1:4, ]
  for (bad in c(0, -1, NA, Inf)) {
    nd$w <- c(100, 100, bad, 100)
    expect_error(simulate(m, 2, newdata = nd), "rows 3")
  }
  nd$w <- NULL
  expect_warning(simulate(m, 2, newdata = nd), "does not have the prior weights")
  d$prop <- rbinom(nrow(d), 10, 0.5) / 10
  b <- qpglmm(prop ~ x + (1 | sp), d, family = "binomial", weights = w)
  nd <- d[1:4, ]
  for (n in list(0, 1.5, NA)) expect_error(simulate(b, n), "positive integer")
  nd$w <- c(10, 2.5, 10, 10)
  expect_error(simulate(b, 2, newdata = nd), "integers")
})

test_that("the draws of nested terms by blocks are those of the whole covariance matrix", {
  set.seed(1)
  C <- ape::vcv(ape::rcoal(8))
  d <- expand.grid(sp = rownames(C), site = 1:5, stringsAsFactors = FALSE)
  same_draws <- function(d, C, tolerance = 1e-10) {
    force(d)
    set.seed(2)
    a <- rmvnorm_blocks(C, d$sp, d$site, 3)
    set.seed(2)
    expect_equal(a, unname(rmvnorm_cov(C[d$sp, d$sp] * outer(d$site, d$site, "=="), 3)), tolerance = tolerance)
  }
  same_draws(d, C)
  same_draws(d[sample(40, 25), ], C) # (incomplete and shuffled)
  same_draws(d[c(1, 9, 17), ], C)
  C[2, ] <- C[1, ] # (a singular matrix)
  C[, 2] <- C[, 1]
  same_draws(d, C, tolerance = 1e-6)
})

test_that("predictions of new data: the same with and without standard errors, for rows in any order", {
  # (the rows of newdata are prepared once, for the predictions, their standard errors and the
  # derivatives of these)
  s <- sim_cor_data(nsp = 25, nsite = 10)
  fitted.sp <- s$phy$tip.label[-(1:4)]
  d <- s$d[s$d$sp %in% fitted.sp, ]
  # species that were not in the data, a new site, repeated and shuffled rows, and a missing group
  new <- rbind(s$d[s$d$sp %in% s$phy$tip.label[1:4], c("sp", "site", "x")], d[1:15, c("sp", "site", "x")])
  new$site[2] <- "elsewhere"
  new$site[nrow(new)] <- NA
  set.seed(1)
  shuffled <- sample(rep(seq_len(nrow(new)), 2))
  cov <- list(sp = s$phy)
  for (f in list(y ~ x + (1 | sp__) + (1 | site), y ~ x + (1 + x | sp__) + (1 | site),
                 y ~ x + (1 | sp__) + (1 | sp__@site), count ~ x + (1 | sp__) + (1 | site))) {
    m <- qpglmm(f, d, if (identical(f[[2]], quote(count))) "poisson" else "gaussian", cov_ranef = cov)
    predict_new <- function(newdata, ...) {
      suppressWarnings(predict(m, newdata, type = "link", allow.new.levels = TRUE, cov_ranef = cov, ...))
    }
    fit <- predict_new(new)
    with.se <- predict_new(new, se.fit = TRUE)
    expect_identical(with.se$fit, fit)
    again <- predict_new(new[shuffled, ], se.fit = TRUE)
    expect_equal(as.vector(again$fit), fit[shuffled], tolerance = 1e-10)
    expect_equal(as.vector(again$se.fit), unname(with.se$se.fit)[shuffled], tolerance = 1e-8)
  }
})

test_that("the weights of new species are the same for estimates in another order", {
  set.seed(5)
  tree <- ape::rcoal(12)
  C <- ape::vcv(tree)
  lev <- expand.grid(sp = tree$tip.label[1:8], site = c("a", "b", "c"), stringsAsFactors = FALSE)[-c(2, 11), ]
  new <- data.frame(sp = tree$tip.label[c(9, 10, 9, 12, 11, 2, 9)], site = c("a", "b", "a", "c", "z", "a", NA))
  new <- new[c(5, 1:4, 6, 7, 1), ]
  g <- c("sp", "site")
  phy <- c(TRUE, FALSE)
  prepared <- phyr:::pglmm_prepare_newdata(list(), new)
  use <- rep(TRUE, nrow(new))
  once <- function(lev, rows = use) phyr:::pglmm_blup_once(prepared, "sp__@site", lev, g, phy, new, rows, C)
  rows <- function(sets, n = nrow(new)) phyr:::pglmm_blup_rows(sets, n)
  direct <- function(lev, rows = use) phyr:::pglmm_blup_weights(lev, g, phy, new[rows, ], C)
  expect_equal(once(lev), direct(lev))
  other <- lev[sample(nrow(lev)), ]
  expect_equal(rows(once(other)), rows(direct(other)))
  # other rows, or other levels, are calculated again
  some <- replace(use, 2, FALSE)
  expect_equal(rows(once(lev, some), sum(some)), rows(direct(lev, some), sum(some)))
  expect_equal(rows(once(lev[-1, ])), rows(direct(lev[-1, ])))
})

test_that("standard errors: none for leave-one-out predictions, and for missing levels of grouping variables", {
  s <- sim_pglmm_data(nsp = 10, nsite = 6)
  m <- qpglmm(y ~ x + (1 | sp) + (1 | site), data = s$d)
  expect_error(predict(m, gaussian.pred = "tip_rm", se.fit = TRUE), "leave-one-out")
  expect_error(predict(m, gaussian.pred = "tip_rm", interval = "confidence"), "leave-one-out")
  expect_equal(nrow(predict(m, gaussian.pred = "tip_rm")), 60)
  nd <- data.frame(x = 0.3, sp = c(NA, "another", "sp1"), site = "s1")
  p <- predict(m, newdata = nd, allow.new.levels = TRUE, se.fit = TRUE)
  # (a missing level is a new level, as lme4)
  expect_equal(p$fit[1, ], p$fit[2, ], ignore_attr = TRUE)
  expect_equal(unname(p$se.fit[1]), unname(p$se.fit[2]))
  expect_gt(p$se.fit[1], p$se.fit[3])
  expect_true(is.na(predict(m, newdata = nd[c(1, 3), ], se.fit = TRUE)$se.fit[1]))
})
