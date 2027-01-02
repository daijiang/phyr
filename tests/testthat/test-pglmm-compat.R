# Methods for emmeans, marginaleffects and effects: checked against the same
# packages with lme4 models (a model without phylogeny, so that the fits are
# the same), and with phylogenetic models

compat_data <- function(seed = 2, nsp = 30, nsite = 6) {
  set.seed(seed)
  phy <- ape::rcoal(nsp, tip.label = paste0("sp", 1:nsp))
  d <- expand.grid(sp = phy$tip.label, site = paste0("s", 1:nsite), stringsAsFactors = FALSE)
  i <- match(d$sp, phy$tip.label)
  d$x <- rnorm(nrow(d))
  d$trt <- factor(sample(c("a", "b", "c"), nrow(d), replace = TRUE))
  eta <- 0.4 * d$x + c(a = 0, b = 0.5, c = -0.3)[as.character(d$trt)] +
    rnorm(nsp, sd = 0.5)[i] + rnorm(nsite, sd = 0.4)[as.integer(factor(d$site))]
  d$y <- eta + rnorm(nrow(d))
  d$pa <- rbinom(nrow(d), 1, plogis(eta))
  list(d = d, phy = phy)
}

test_that("terms() and model.matrix() give the fixed effects", {
  b <- compat_data()
  m <- qpglmm(y ~ x + trt + (1 | sp__) + (1 | site), data = b$d, cov_ranef = list(sp = b$phy))
  tt <- terms(m)
  expect_s3_class(tt, "terms")
  expect_equal(attr(tt, "term.labels"), c("x", "trt"))
  expect_identical(model.matrix(m), m$X)
  expect_equal(colnames(model.matrix(m)), rownames(m$B))
  expect_error(terms(m, fixed.only = FALSE), "fixed effects")
})

# The fit with the covariance matrix of the fixed effects given the variances, as lmer()
given_variances <- function(m) {
  m$B.cov <- m$B.cov.given
  m$B.se[] <- sqrt(diag(m$B.cov))
  m$B.cov.scaled <- NULL
  m
}

test_that("emmeans gives the same estimated marginal means as with lmer() and glmer()", {
  skip_on_cran() # (compares with another package)
  skip_if_not_installed("emmeans")
  skip_if_not_installed("estimability")
  skip_if_not_installed("lme4")
  d <- compat_data()$d
  p <- qpglmm(y ~ x + trt + (1 | sp) + (1 | site), data = d, REML = FALSE)
  p <- given_variances(p)
  l <- lme4::lmer(y ~ x + trt + (1 | sp) + (1 | site), data = d, REML = FALSE)
  ep <- as.data.frame(emmeans::emmeans(p, ~ trt))
  el <- as.data.frame(emmeans::emmeans(l, ~ trt, lmer.df = "asymptotic"))
  expect_equal(ep$emmean, el$emmean, tolerance = 1e-5)
  expect_equal(ep$SE, el$SE, tolerance = 1e-4)
  cp <- as.data.frame(pairs(emmeans::emmeans(p, ~ trt)))
  cl <- as.data.frame(pairs(emmeans::emmeans(l, ~ trt, lmer.df = "asymptotic")))
  expect_equal(cp$estimate, cl$estimate, tolerance = 1e-5)
  expect_equal(cp$p.value, cl$p.value, tolerance = 1e-4)
  # slopes of a numeric predictor
  expect_equal(as.data.frame(emmeans::emtrends(p, ~ 1, var = "x"))$x.trend,
               unname(p$B["x", 1]), tolerance = 1e-6)

  # binomial: on the response scale (probabilities)
  pb <- qpglmm(pa ~ x + trt + (1 | sp) + (1 | site), data = d, family = "binomial", REML = FALSE)
  lb <- lme4::glmer(pa ~ x + trt + (1 | sp) + (1 | site), data = d, family = binomial)
  ebp <- as.data.frame(emmeans::emmeans(pb, ~ trt, type = "response"))
  ebl <- as.data.frame(emmeans::emmeans(lb, ~ trt, type = "response"))
  expect_true("prob" %in% names(ebp))
  expect_equal(ebp$prob, ebl$prob, tolerance = 1e-3)
  expect_equal(ebp$SE, ebl$SE, tolerance = 1e-2)
})

test_that("emmeans works with phylogenetic models", {
  skip_if_not_installed("emmeans")
  skip_if_not_installed("estimability")
  b <- compat_data()
  m <- qpglmm(y ~ x + trt + (1 | sp__) + (1 | site), data = b$d, cov_ranef = list(sp = b$phy))
  e <- as.data.frame(emmeans::emmeans(m, ~ trt))
  # the means of the levels at the mean of x, from the fixed effects
  B <- m$B[, 1]
  mx <- mean(b$d$x)
  expect_equal(e$emmean, unname(B[1] + B["x"] * mx + c(0, B["trtb"], B["trtc"])), tolerance = 1e-8)
  X <- cbind(1, mx, c(0, 1, 0), c(0, 0, 1))
  expect_equal(e$SE, sqrt(diag(X %*% vcov(m) %*% t(X))), tolerance = 1e-8)
})

test_that("emmeans, marginaleffects and effects work with bayes = TRUE", {
  skip_on_cran()
  skip_if_no_inla()
  b <- compat_data()
  d <- b$d
  m <- qpglmm(pa ~ x + trt + (1 | sp) + (1 | site), data = d, family = "binomial", bayes = TRUE,
              bayes_options = list(num.threads = "1:1"))
  grid <- data.frame(x = mean(d$x), trt = c("a", "b", "c"))
  p <- predict(m, newdata = grid, re.form = NA, interval = "credible", nsamp = 4000)
  test_that("emmeans: medians and HPD intervals, the same ones each time", {
    skip_if_not_installed("emmeans")
    skip_if_not_installed("estimability")
    skip_if_not_installed("coda")
    set.seed(3)
    before <- .Random.seed
    e <- emmeans::emmeans(m, ~ trt)
    expect_identical(.Random.seed, before)
    s <- as.data.frame(e)
    expect_true(all(c("lower.HPD", "upper.HPD") %in% names(s)))
    expect_equal(s$emmean, unname(p[, "Y_hat"]), tolerance = 0.05)
    expect_equal(s$lower.HPD, unname(p[, "lower"]), tolerance = 0.15)
    expect_equal(s$upper.HPD, unname(p[, "upper"]), tolerance = 0.15)
    expect_identical(as.data.frame(emmeans::emmeans(m, ~ trt)), s)
    expect_false("p.value" %in% names(as.data.frame(pairs(e))))
  })
  test_that("effects: posterior means and covariance matrix", {
    skip_if_not_installed("effects")
    e <- effects::Effect("trt", m)
    X <- cbind(1, mean(d$x), c(0, 1, 0), c(0, 0, 1))
    expect_equal(as.vector(e$fit), as.vector(X %*% as.vector(m$B)), tolerance = 1e-6)
    expect_equal(as.vector(e$se), sqrt(diag(X %*% vcov(m) %*% t(X))), tolerance = 1e-6)
  })
  test_that("marginaleffects: posterior draws", {
    skip_if_not_installed("marginaleffects")
    skip_if_not_installed("collapse")
    old.options <- options(marginaleffects_model_classes = "communityPGLMM")
    on.exit(options(old.options))
    q <- function(x) suppressWarnings(x)
    pr <- as.data.frame(q(marginaleffects::predictions(m, newdata = grid, re.form = NA)))
    expect_equal(pr$estimate, plogis(unname(p[, "Y_hat"])), tolerance = 0.05)
    expect_equal(pr$conf.low, plogis(unname(p[, "lower"])), tolerance = 0.1)
    # the slope on the scale of the link: that of the linear predictor
    sl <- as.data.frame(q(marginaleffects::avg_slopes(m, variables = "x", type = "link", re.form = NA)))
    expect_equal(sl$estimate, m$B[[2]], tolerance = 0.05)
    expect_equal(c(sl$conf.low, sl$conf.high), unname(confint(m)["x", ]), tolerance = 0.1)
    expect_false("p.value" %in% names(sl))
    # conditional on the random effects
    r <- q(marginaleffects::avg_slopes(m, variables = "x"))
    expect_true(r$conf.low < r$estimate && r$estimate < r$conf.high)
    # no tests of the coefficients
    expect_true(all(is.na(as.data.frame(marginaleffects::hypotheses(m))$p.value)))
  })
})

test_that("parameters::model_parameters() has the values of the summary", {
  skip_on_cran()
  skip_if_not_installed("parameters")
  b <- compat_data()
  d <- b$d
  set.seed(4)
  d$cnt <- ifelse(runif(nrow(d)) < 0.3, 0, rpois(nrow(d), exp(0.3 + 0.4 * d$x)))
  m <- qpglmm(cnt ~ x + (1 | sp__) + (1 | site), data = d, family = "poisson", ziformula = ~ x,
              cov_ranef = list(sp = b$phy), add.obs.re = FALSE)
  p <- parameters::model_parameters(m)
  expect_s3_class(p, "parameters_model")
  expect_output(print(p), "Zero-Inflation")
  p <- as.data.frame(p)
  zi <- p$Component == "zero_inflated"
  random <- p$Effects == "random"
  expect_equal(p$Coefficient[!zi & !random], unname(m$B[, 1]))
  expect_equal(p$p[!zi & !random], unname(m$B.pvalue[, 1]))
  expect_equal(p$Coefficient[zi], unname(m$zi.coef))
  expect_equal(p$Coefficient[random], sqrt(VarCorr(m)$Variance))
  expect_equal(p$Group[random], c("sp", "sp__", "site"))
  e <- as.data.frame(parameters::model_parameters(m, effects = "fixed", component = "conditional",
                                                  exponentiate = TRUE, ci = 0.9))
  expect_equal(e$Coefficient, unname(exp(m$B[, 1])))
  expect_equal(e$CI_low, unname(exp(confint(m, parm = "fixed", level = 0.9)[, 1])))
})

test_that("performance::r2() stops", {
  skip_if_not_installed("performance")
  b <- compat_data()
  m <- qpglmm(y ~ x + (1 | sp) + (1 | site), data = b$d)
  expect_error(performance::r2(m), "rr2")
})

test_that("marginaleffects gives the same slopes and predictions as with lmer() and glmer()", {
  skip_on_cran() # (compares with another package)
  skip_if_not_installed("marginaleffects")
  skip_if_not_installed("lme4")
  op <- options(marginaleffects_model_classes = "communityPGLMM")
  on.exit(options(op), add = TRUE)
  d <- compat_data()$d
  p <- qpglmm(y ~ x * trt + (1 | sp) + (1 | site), data = d, REML = FALSE)
  p <- given_variances(p)
  l <- lme4::lmer(y ~ x * trt + (1 | sp) + (1 | site), data = d, REML = FALSE)
  sp <- quiet(marginaleffects::avg_slopes(p, variables = "x"))
  sl <- quiet(marginaleffects::avg_slopes(l, variables = "x"))
  expect_equal(sp$estimate, sl$estimate, tolerance = 1e-5)
  expect_equal(sp$std.error, sl$std.error, tolerance = 1e-3)
  cp <- quiet(marginaleffects::avg_comparisons(p, variables = "trt"))
  cl <- quiet(marginaleffects::avg_comparisons(l, variables = "trt"))
  expect_equal(cp$estimate, cl$estimate, tolerance = 1e-5)
  expect_equal(cp$std.error, cl$std.error, tolerance = 1e-3)
  # predictions without the random effects (re.form = NA) and with them
  nd <- data.frame(x = c(-1, 0, 1), trt = factor(c("a", "b", "c")), sp = "sp1", site = "s1")
  pp <- quiet(marginaleffects::predictions(p, newdata = nd, re.form = NA))
  pl <- quiet(marginaleffects::predictions(l, newdata = nd, re.form = NA))
  expect_equal(pp$estimate, pl$estimate, tolerance = 1e-5)
  expect_equal(pp$std.error, pl$std.error, tolerance = 1e-3)
  expect_equal(pp$estimate, as.numeric(predict(p, newdata = nd, re.form = NA)), tolerance = 1e-8)
  pc <- quiet(marginaleffects::predictions(p, newdata = nd))
  expect_equal(pc$estimate, as.numeric(predict(p, newdata = nd)), tolerance = 1e-8)

  # binomial: slopes on the probability scale
  pb <- qpglmm(pa ~ x + trt + (1 | sp) + (1 | site), data = d, family = "binomial", REML = FALSE)
  lb <- lme4::glmer(pa ~ x + trt + (1 | sp) + (1 | site), data = d, family = binomial)
  sbp <- quiet(marginaleffects::avg_slopes(pb, variables = "x", re.form = NA))
  sbl <- quiet(marginaleffects::avg_slopes(lb, variables = "x", re.form = NA))
  expect_equal(sbp$estimate, sbl$estimate, tolerance = 1e-3)
})

test_that("effects gives the effects of the fixed effects", {
  skip_on_cran() # (compares with another package)
  skip_if_not_installed("effects")
  d <- compat_data()$d
  # (effects cannot find the data of lmer() models fitted inside test_that(),
  # so the effects are computed here from the fixed effects)
  p <- qpglmm(y ~ x + trt + (1 | sp) + (1 | site), data = d, REML = FALSE)
  B <- p$B[, 1]
  V <- vcov(p)
  # trt, at the mean of x
  ep <- as.data.frame(effects::Effect("trt", p))
  X <- cbind(1, mean(d$x), c(0, 1, 0), c(0, 0, 1))
  expect_equal(ep$fit, as.numeric(X %*% B), tolerance = 1e-8)
  expect_equal(ep$se, sqrt(diag(X %*% V %*% t(X))), tolerance = 1e-8)
  ap <- effects::allEffects(p)
  expect_equal(names(ap), c("x", "trt"))
  # x, with trt at its proportions in the data
  ex <- as.data.frame(ap$x)
  pr <- colMeans(model.matrix(p))[c("trtb", "trtc")]
  expect_equal(ex$fit, as.numeric(B[1] + B["x"] * ex$x + sum(B[c("trtb", "trtc")] * pr)), tolerance = 1e-8)

  # binomial: probabilities, from the link scale
  pb <- qpglmm(pa ~ x + trt + (1 | sp) + (1 | site), data = d, family = "binomial", REML = FALSE)
  ebp <- as.data.frame(effects::Effect("trt", pb))
  expect_equal(ebp$fit, plogis(as.numeric(X %*% pb$B[, 1])), tolerance = 1e-8)
  expect_true(all(ebp$lower < ebp$fit & ebp$fit < ebp$upper & ebp$upper < 1))
})

test_that("effects works with phylogenetic models fitted inside a function", {
  skip_if_not_installed("effects")
  b <- compat_data()
  fit <- function(dd, phy) qpglmm(y ~ x + trt + (1 | sp__) + (1 | site), data = dd, cov_ranef = list(sp = phy))
  m <- fit(b$d, b$phy)
  e <- as.data.frame(effects::Effect("trt", m))
  B <- m$B[, 1]
  expect_equal(e$fit, unname(B[1] + B["x"] * mean(b$d$x) + c(0, B["trtb"], B["trtc"])), tolerance = 1e-6)
})

test_that("car, multcomp, lmtest and MuMIn work with pglmm() models", {
  b <- compat_data()
  d <- b$d
  d$z <- rnorm(nrow(d))
  m <- qpglmm(y ~ x + z + trt + (1 | sp__) + (1 | site), data = d, cov_ranef = list(sp = b$phy),
              REML = FALSE)
  B <- m$B[, 1]
  V <- vcov(m)
  # summary() returns the table of the fixed effects
  expect_s3_class(summary(m), "summary.communityPGLMM")
  expect_equal(summary(m)$coefficients, fixef(m))
  expect_output(print(summary(m)), "Fixed effects")
  if (requireNamespace("car", quietly = TRUE)) {
    a <- car::Anova(m)
    # Wald chi-square tests of the terms
    expect_equal(a["x", "Chisq"], unname(B["x"]^2 / V["x", "x"]), tolerance = 1e-8)
    i <- c("trtb", "trtc")
    expect_equal(a["trt", "Chisq"], as.numeric(t(B[i]) %*% solve(V[i, i]) %*% B[i]), tolerance = 1e-8)
    lh <- car::linearHypothesis(m, "x = 1")
    expect_equal(lh$Chisq[2], unname((B["x"] - 1)^2 / V["x", "x"]), tolerance = 1e-8)
  }
  if (requireNamespace("multcomp", quietly = TRUE)) {
    g <- summary(multcomp::glht(m, linfct = multcomp::mcp(trt = "Tukey")))
    expect_equal(unname(g$test$coefficients[1]), unname(B["trtb"]), tolerance = 1e-8)
    expect_equal(unname(g$test$sigma[1]), sqrt(V["trtb", "trtb"]), tolerance = 1e-8)
  }
  m0 <- qpglmm(y ~ x + trt + (1 | sp__) + (1 | site), data = d, cov_ranef = list(sp = b$phy),
               REML = FALSE)
  if (requireNamespace("lmtest", quietly = TRUE)) {
    expect_equal(lmtest::lrtest(m, m0)$Chisq[2], anova(m0, m)$Chisq[2], tolerance = 1e-8)
  }
  if (requireNamespace("MuMIn", quietly = TRUE)) {
    op <- options(na.action = "na.fail")
    on.exit(options(op), add = TRUE)
    dd <- suppressMessages(MuMIn::dredge(m))
    expect_equal(nrow(dd), 8)
    # every submodel keeps the random terms of the global model
    expect_equal(max(dd$logLik), max(m$logLik, m0$logLik, dd$logLik))
    expect_equal(dd$logLik[which(!is.na(dd$z) & !is.na(dd$x) & !is.na(dd$trt))], m$logLik,
                 tolerance = 1e-6)
    ms <- MuMIn::model.sel(m, m0)
    expect_equal(sort(ms$logLik), sort(c(m$logLik, m0$logLik)), tolerance = 1e-8)
  }
})

test_that("ggeffects::ggpredict() gives the predictions of lmer(), glmer() and glmmTMB() models", {
  skip_long_on_cran()
  skip_if_not_installed("ggeffects")
  skip_if_not_installed("lme4")
  skip_if_not_installed("glmmTMB")
  b <- compat_data()
  d <- b$d
  q <- function(...) suppressMessages(suppressWarnings(ggeffects::ggpredict(...)))
  # (it failed with "replacement has 180 rows, data has 3": ggeffects did not
  # know that these are mixed models, and predict() without re.form = NA
  # needs the grouping variables)
  m <- qpglmm(y ~ x + trt + (1 | sp) + (1 | site), data = d, REML = TRUE)
  l <- lme4::lmer(y ~ x + trt + (1 | sp) + (1 | site), data = d)
  g <- glmmTMB::glmmTMB(y ~ x + trt + (1 | sp) + (1 | site), data = d, REML = TRUE)
  p <- q(m, "x [-1, 0, 1]")
  expect_equal(p$predicted, q(l, "x [-1, 0, 1]")$predicted, tolerance = 1e-4)
  expect_equal(q(m, "trt")$predicted, q(l, "trt")$predicted, tolerance = 1e-4)
  # the intervals of glmmTMB() models (z: lmer() models get t quantiles), by
  # maximum likelihood (ggeffects warns that those of glmmTMB() with REML
  # differ from predict())
  p1 <- q(qpglmm(y ~ x + trt + (1 | sp) + (1 | site), data = d, REML = FALSE), "x [-1, 0, 1]")
  pg <- q(glmmTMB::glmmTMB(y ~ x + trt + (1 | sp) + (1 | site), data = d), "x [-1, 0, 1]")
  expect_equal(p1$predicted, pg$predicted, tolerance = 1e-4)
  expect_equal(p1$conf.low, pg$conf.low, tolerance = 5e-3)
  expect_equal(p1$conf.high, pg$conf.high, tolerance = 5e-3)
  # binomial (maximum likelihood): on the scale of the response, the inverse
  # link of the interval of the linear predictor, as for glmmTMB() models
  mb <- qpglmm(pa ~ x + (1 | sp) + (1 | site), data = d, family = "binomial", REML = FALSE)
  lb <- lme4::glmer(pa ~ x + (1 | sp) + (1 | site), data = d, family = binomial)
  gb <- glmmTMB::glmmTMB(pa ~ x + (1 | sp) + (1 | site), data = d, family = binomial)
  expect_equal(q(mb, "x [-2, 0, 2]")$predicted, q(lb, "x [-2, 0, 2]")$predicted, tolerance = 1e-3)
  expect_equal(q(mb, "x [-2, 0, 2]")$conf.low, q(gb, "x [-2, 0, 2]")$conf.low, tolerance = 1e-3)
  expect_equal(q(mb, "x [-2, 0, 2]")$conf.high, q(gb, "x [-2, 0, 2]")$conf.high, tolerance = 1e-3)
  # type = "random": conditional on the levels in terms, as glmmTMB()
  tr <- c("x [-1, 1]", "sp [sp1, sp2]", "site [s1]")
  pr <- q(m, tr, type = "random")
  pg <- q(g, tr, type = "random")
  expect_equal(pr$predicted, pg$predicted, tolerance = 1e-3)
  expect_equal(pr$conf.low, pg$conf.low, tolerance = 1e-2)
  # prediction intervals of gaussian models: with the residual variance
  pp <- q(m, "x [-1, 1]", interval = "prediction")
  expect_equal(pp$predicted, p$predicted[c(1, 3)])
  expect_true(all(pp$conf.high - pp$conf.low > p$conf.high[c(1, 3)] - p$conf.low[c(1, 3)] + 2))
  expect_error(q(m, "x", type = "zero_inflated"), "for zero-inflated models")
})

test_that("ggeffects::ggpredict() works with phylogenetic, zero-inflated and pglmm_compare() models", {
  skip_if_not_installed("ggeffects")
  b <- compat_data()
  d <- b$d
  q <- function(...) suppressMessages(suppressWarnings(ggeffects::ggpredict(...)))
  m <- qpglmm(y ~ x + trt + (1 | sp__) + (1 | site), data = d, cov_ranef = list(sp = b$phy))
  expect_equal(insight::find_random(m)$random, c("sp", "site"))
  expect_true(insight::model_info(m)$is_mixed)
  p <- q(m, "x [-1, 0, 1]")
  nd <- data.frame(x = c(-1, 0, 1), trt = factor("a", levels = levels(d$trt)))
  pr <- predict(m, newdata = nd, re.form = NA, interval = "confidence")
  expect_equal(p$predicted, unname(pr[, "Y_hat"]))
  expect_equal(p$conf.low, unname(pr[, "lower"]))
  # random: the levels given (sp1) and the typical level of site
  pr <- q(m, c("x [-1, 1]", "sp [sp1]", "site [s2]"), type = "random")
  nd <- data.frame(x = c(-1, 1), trt = factor("a", levels = levels(d$trt)), sp = "sp1", site = "s2")
  expect_equal(pr$predicted, unname(predict(m, newdata = nd)[, 1]))
  # zero-inflated models: the conditional mean, and times 1 - zi
  set.seed(4)
  d$cnt <- ifelse(runif(nrow(d)) < 0.3, 0, rpois(nrow(d), exp(0.3 + 0.4 * d$x)))
  mz <- qpglmm(cnt ~ x + (1 | sp__) + (1 | site), data = d, family = "zeroinflated.poisson",
               cov_ranef = list(sp = b$phy))
  expect_true(insight::model_info(mz)$is_zero_inflated)
  pz <- q(mz, "x [-1, 1]")
  pz2 <- q(mz, "x [-1, 1]", type = "zero_inflated")
  expect_equal(pz2$predicted, pz$predicted * (1 - mz$zi))
  expect_equal(pz2$predicted,
               unname(predict(mz, newdata = data.frame(x = c(-1, 1)), re.form = NA, type = "response")[, 1]))
  # pglmm_compare(): the fixed effects
  dc <- data.frame(x = rnorm(30), row.names = b$phy$tip.label)
  dc$y <- dc$x + rnorm(30)
  mc <- suppressWarnings(pglmm_compare(y ~ x, data = dc, phy = b$phy))
  expect_equal(q(mc, "x [-1, 1]")$predicted, unname(mc$B[1] + c(-1, 1) * mc$B[2]))
  expect_error(q(mc, "x [-1, 1]", type = "random"), "fixed effects only")
})

test_that("ggeffects::ggpredict() gives the credible intervals of predict() for bayesian models", {
  skip_on_cran()
  skip_if_not_installed("ggeffects")
  skip_if_no_inla()
  b <- compat_data()
  q <- function(...) suppressMessages(suppressWarnings(ggeffects::ggpredict(...)))
  m <- qpglmm(pa ~ x + (1 | sp) + (1 | site), data = b$d, family = "binomial", bayes = TRUE,
              bayes_options = list(num.threads = "1:1", control.inla = list(int.strategy = "eb")))
  nd <- data.frame(x = c(-1, 1))
  set.seed(1)
  p <- q(m, "x [-1, 1]")
  set.seed(1)
  pr <- predict(m, newdata = nd, re.form = NA, interval = "credible")
  expect_equal(p$predicted, plogis(unname(pr[, "Y_hat"])))
  expect_equal(p$conf.low, plogis(unname(pr[, "lower"])))
  expect_equal(p$conf.high, plogis(unname(pr[, "upper"])))
  # random: conditional on the levels of the grid, from the joint posterior
  set.seed(2)
  p <- q(m, c("x [-1, 1]", "sp [sp1]", "site [s2]"), type = "random")
  set.seed(2)
  pr <- predict(m, newdata = data.frame(x = c(-1, 1), sp = "sp1", site = "s2"), interval = "credible")
  expect_equal(p$conf.low, plogis(unname(pr[, "lower"])))
  expect_true(all(p$conf.low < p$predicted & p$predicted < p$conf.high))
})

test_that("emmeans component = \"zi\" and ggeffects zero-inflated predictions of zero-inflated models", {
  skip_on_cran() # (compares with another package)
  skip_if_not_installed("glmmTMB")
  skip_if_not_installed("emmeans")
  S <- local({
    e <- new.env()
    utils::data("Salamanders", package = "glmmTMB", envir = e)
    e$Salamanders
  })
  p <- qpglmm(count ~ spp + mined + (1 | site), S, family = "zeroinflated.poisson", ziformula = ~mined,
              REML = FALSE, add.obs.re = FALSE)
  g <- glmmTMB::glmmTMB(count ~ spp + mined + (1 | site), S, family = poisson, ziformula = ~mined)
  # (component was ignored: the means of the conditional model)
  e1 <- as.data.frame(emmeans::emmeans(p, ~mined, component = "zi"))
  e2 <- as.data.frame(emmeans::emmeans(g, ~mined, component = "zi"))
  expect_equal(e1$emmean, e2$emmean, tolerance = 1e-4)
  expect_equal(e1$SE, e2$SE, tolerance = 1e-4)
  expect_error(suppressMessages(emmeans::emmeans(p, ~mined, component = "response")))
  p1 <- qpglmm(count ~ spp + mined + (1 | site), S, family = "zeroinflated.poisson", REML = FALSE,
               add.obs.re = FALSE)
  g1 <- glmmTMB::glmmTMB(count ~ spp + mined + (1 | site), S, family = poisson, ziformula = ~1)
  e <- as.data.frame(emmeans::emmeans(p1, ~1, component = "zi"))
  expect_equal(e$emmean, unname(glmmTMB::fixef(g1)$zi), tolerance = 1e-4)
  expect_equal(e$SE, unname(sqrt(diag(vcov(g1)$zi))), tolerance = 1e-4)
  skip_if_not_installed("ggeffects")
  # (the ziformula is found, and its variables are in the grid)
  expect_equal(insight::find_formula(p)$zero_inflated, ~mined, ignore_attr = TRUE)
  expect_true("mined" %in% names(insight::get_data(p)))
  a <- as.data.frame(suppressMessages(ggeffects::ggpredict(p, "spp", type = "zero_inflated")))
  b <- as.data.frame(suppressMessages(ggeffects::ggpredict(g, "spp", type = "zero_inflated")))
  expect_equal(a$predicted, b$predicted, tolerance = 1e-4)
  r <- predict(p, newdata = transform(a[, "x", drop = FALSE], spp = x, mined = factor("yes", levels(S$mined))),
               re.form = NA, type = "response", interval = "confidence")
  expect_equal(a$conf.low, unname(r[, "lower"]), tolerance = 1e-6)
})

test_that("insight::get_data() gives the variables of the model, as for glmmTMB models", {
  skip_if_not_installed("insight")
  b <- compat_data()
  d <- b$d
  d$o <- runif(nrow(d), 1, 3)
  d$cnt <- rpois(nrow(d), 2 * d$o)
  d$x[3] <- NA
  m <- suppressMessages(qpglmm(cnt ~ log(x + 5) + offset(log(o)) + (1 | sp__) + (1 | site), data = d,
                               family = "poisson", cov_ranef = list(sp = b$phy)))
  g <- insight::get_data(m)
  # (the raw columns, not those of the model frame such as log(x + 5); the rows used)
  expect_named(g, c("cnt", "x", "o", "sp", "site"), ignore.order = TRUE)
  expect_equal(nrow(g), nrow(d) - 1)
  expect_equal(g$x, d$x[-3])
})

test_that("emmeans counts the offset once when it was given with the offset argument", {
  skip_if_not_installed("emmeans")
  b <- compat_data()
  d <- b$d
  d$o <- runif(nrow(d), 1, 3)
  d$cnt <- rpois(nrow(d), 2 * d$o)
  m1 <- suppressMessages(qpglmm(cnt ~ x + offset(log(o)) + (1 | sp__) + (1 | site), data = d,
                                family = "poisson", cov_ranef = list(sp = b$phy)))
  m2 <- suppressMessages(qpglmm(cnt ~ x + (1 | sp__) + (1 | site), data = d, family = "poisson",
                                cov_ranef = list(sp = b$phy), offset = log(o)))
  e1 <- as.data.frame(emmeans::emmeans(m1, ~ 1))$emmean
  e2 <- as.data.frame(emmeans::emmeans(m2, ~ 1))$emmean
  expect_equal(e2, e1, tolerance = 1e-6)
  # (the offset at the mean of o, as emmeans does for offset() terms)
  b1 <- fixef(m1)[, 1]
  expect_equal(e1, unname(b1[1] + b1[2] * mean(d$x) + log(mean(d$o))), tolerance = 1e-6)
})

test_that("emmeans and ggeffects use the covariance matrix given by the user", {
  b <- compat_data()
  m <- qpglmm(y ~ x + (1 | site), data = b$d)
  V <- 4 * vcov(m)
  fun <- function(object, ...) 4 * vcov(object)
  test_that("emmeans", {
    skip_if_not_installed("emmeans")
    se <- function(...) as.data.frame(emmeans::emmeans(m, ~x, at = list(x = -1:1), ...))$SE
    expect_equal(se(vcov. = V), 2 * se())
    expect_equal(se(vcov. = V[2:1, 2:1]), 2 * se())
    expect_equal(se(vcov. = fun), 2 * se())
    expect_error(se(vcov. = V[1, 1, drop = FALSE]), "2 coefficients")
  })
  test_that("ggeffects", {
    skip_if_not_installed("ggeffects")
    half <- function(...) {
      p <- as.data.frame(quiet(ggeffects::ggpredict(m, "x [-1,0,1]", ...)))
      p$conf.high - p$predicted
    }
    expect_equal(half(vcov = V), 2 * half())
    expect_equal(half(vcov = fun), 2 * half())
  })
  test_that("marginaleffects", {
    skip_if_not_installed("marginaleffects")
    old <- options(marginaleffects_model_classes = "communityPGLMM")
    on.exit(options(old))
    se <- function(...) quiet(marginaleffects::avg_slopes(m, variables = "x", re.form = NA, ...))$std.error
    expect_equal(se(vcov = V), 2 * se())
    expect_equal(se(vcov = fun), 2 * se())
    expect_error(se(vcov = "HC3"), "covariance matrix")
    z <- qpglmm(cnt ~ x + (1 | site), data = transform(b$d, cnt = rpois(nrow(b$d), 3) * rep(0:1, length.out = nrow(b$d))),
                family = "zeroinflated.poisson",
                add.obs.re = FALSE)
    expect_error(quiet(marginaleffects::avg_slopes(z, vcov = vcov(z), re.form = NA)), "3 coefficients")
  })
  expect_error(pglmm_vcov_arg(m, unname(V) + c(0, 0, 1, 0)), "symmetric")
  expect_error(pglmm_vcov_arg(m, "HC3"), "covariance matrix")
  expect_error(get_predictions.communityPGLMM(m, vcov = V, type = "random"), "type = \"fixed\"")
  expect_error(model_parameters.communityPGLMM(m, vcov = V), "no vcov argument")
})

test_that("DHARMa works with na.action = na.exclude", {
  skip_if_not_installed("DHARMa")
  s <- sim_pglmm_data(seed = 5)
  s$d$cnt[c(1, 7)] <- NA
  fit <- function(a) qpglmm(cnt ~ x + (1 | site), s$d, "poisson", add.obs.re = FALSE, na.action = a)
  m <- fit(na.exclude)
  r <- lapply(list(m, fit(na.omit)), function(m) quiet(DHARMa::simulateResiduals(m, n = 50))$scaledResiduals)
  expect_length(r[[1]], nobs(m))
  expect_equal(r[[1]], r[[2]])
  expect_equal(nrow(simulate(m)), nrow(s$d))
})

test_that("DHARMa: simulateREs is conditional on the random effects or not", {
  skip_if_not_installed("DHARMa", "0.5.0")
  s <- sim_pglmm_data(seed = 5)
  s$d$y <- s$d$x + rep(c(-3, 3), length.out = nlevels(factor(s$d$site)))[factor(s$d$site)] + rnorm(nrow(s$d))
  s$d$y[3] <- NA
  m <- qpglmm(y ~ x + (1 | site), s$d, na.action = na.exclude)
  sims <- function(...) quiet(DHARMa::simulateResiduals(m, n = 20, seed = 1, ...))$simulatedResponse
  by_hand <- function(...) unname(as.matrix(simulate(pglmm_na_strip(m), nsim = 20, seed = 1, ...)))
  expect_equal(unname(sims()), by_hand())
  expect_equal(unname(sims(simulateREs = "unconditional")), by_hand(re.form = NA))
  expect_equal(unname(sims(simulateREs = "user-specified", re.form = NA)), by_hand(re.form = NA))
  expect_gt(mean(apply(by_hand(re.form = NA), 1, sd)), 1.5 * mean(apply(by_hand(), 1, sd)))
})

test_that("DHARMa: refits to the observed response give the same model, for all forms of the response", {
  skip_if_not_installed("DHARMa")
  s <- sim_pglmm_data(seed = 5)
  d <- s$d
  set.seed(1)
  d$n <- rep(3:6, length.out = nrow(d))
  d$k <- rbinom(nrow(d), d$n, 0.4)
  d$p <- d$k / d$n
  d$y <- d$x + rnorm(nrow(d))
  d$o <- rnorm(nrow(d))
  d$y[4] <- NA
  same <- function(m, response) {
    r <- quiet(DHARMa::getRefit(m, response, re.form = NA))
    expect_equal(as.numeric(logLik(r)), as.numeric(logLik(m)), tolerance = 1e-6)
    expect_equal(coef(r), coef(m), tolerance = 1e-4)
  }
  same(qpglmm(y ~ x + (1 | site), d, offset = o, weights = n, na.action = na.exclude), d$y[-4])
  same(qpglmm(cbind(k, n - k) ~ x + (1 | site), d, "binomial", add.obs.re = FALSE), d$k)
  same(qpglmm(p ~ x + (1 | site), d, "binomial", weights = n, add.obs.re = FALSE), d$p)
  same(qpglmm(cnt ~ x + (1 | sp__), d, "poisson", cov_ranef = list(sp = s$phy), add.obs.re = FALSE), d$cnt)
  # pglmm_compare(): the rows of the data are not in the order of the tips
  phy <- ape::rcoal(20)
  one <- data.frame(x = rnorm(20), row.names = sample(phy$tip.label))
  one$y <- one$x + rnorm(20)
  same(quiet(pglmm_compare(y ~ x, data = one, phy = phy)), one$y)
  expect_error(DHARMa::getRefit(qpglmm(cnt ~ x + (1 | site), d, "poisson"), 1:3), "one value for each row")
})

test_that("DHARMa::simulateResiduals(refit = TRUE)", {
  skip_if_not_installed("DHARMa")
  s <- sim_pglmm_data(seed = 5)
  m <- qpglmm(cnt ~ x + (1 | site), s$d, "poisson", add.obs.re = FALSE)
  r <- quiet(DHARMa::simulateResiduals(m, n = 5, refit = TRUE, seed = 1))
  expect_false(anyNA(r$refittedResiduals))
  expect_equal(dim(r$refittedFixedEffects), c(2, 5))
  # (different data sets)
  expect_equal(anyDuplicated(r$refittedFixedEffects[2, ]), 0)
})

test_that("marginaleffects, augment() and insight with pglmm_compare() and a column sp in the data", {
  set.seed(3)
  phy <- ape::rcoal(25)
  d <- data.frame(x = rnorm(25), row.names = phy$tip.label)
  d$y <- 0.5 * d$x + rnorm(25)
  ref <- quiet(pglmm_compare(y ~ x, data = d, phy = phy))
  d$sp <- rep(1:5, 5)
  m <- quiet(pglmm_compare(y ~ x, data = d, phy = phy))
  expect_equal(pglmm_insight_groups(m), "species")
  skip_if_not_installed("insight")
  expect_setequal(names(insight::get_data(m)), c("y", "x", "species"))
  skip_if_not_installed("marginaleffects")
  old.options <- options(marginaleffects_model_classes = c("communityPGLMM", "pglmm_compare"))
  on.exit(options(old.options))
  a <- quiet(marginaleffects::avg_slopes(m, variables = "x", re.form = NA))
  b <- quiet(marginaleffects::avg_slopes(ref, variables = "x", re.form = NA))
  expect_equal(c(a$estimate, a$std.error), c(b$estimate, b$std.error), tolerance = 1e-6)
})

test_that("ggpredict() converts the predictions of transformed responses, as with glmmTMB", {
  skip_if_not_installed("ggeffects")
  skip_if_not_installed("glmmTMB")
  set.seed(3)
  d <- data.frame(g = gl(12, 8), x = rnorm(96))
  d$y <- exp(d$x + rnorm(12)[d$g] + rnorm(96, 2))
  for (response in c("log(y)", "log1p(y)")) {
    f <- stats::reformulate("x + (1 | g)", response = str2lang(response))
    fits <- list(qpglmm(f, data = d), glmmTMB::glmmTMB(f, data = d))
    p <- lapply(fits, function(m) quiet(ggeffects::ggpredict(m, "x [1]", verbose = FALSE)))
    expect_equal(p[[1]]$predicted, p[[2]]$predicted, tolerance = 1e-3)
    expect_equal(p[[1]]$conf.low, p[[2]]$conf.low, tolerance = 0.02)
  }
})

test_that("MuMIn::dredge() of models with the offset argument fits each model once", {
  skip_if_not_installed("MuMIn")
  op <- options(na.action = "na.fail")
  on.exit(options(op))
  set.seed(3)
  d <- data.frame(g = gl(12, 8), x = rnorm(96), z = rnorm(96), o = rnorm(96))
  d$y <- 0.2 * d$x + d$o + rnorm(96) + rnorm(12)[d$g]
  d$y.o <- d$y - d$o
  a <- quiet(MuMIn::dredge(pglmm(y ~ x + z + (1 | g), data = d, offset = o)))
  b <- quiet(MuMIn::dredge(pglmm(y.o ~ x + z + (1 | g), data = d)))
  expect_equal(nrow(a), 4)
  expect_equal(a$logLik, b$logLik, tolerance = 1e-6)
  expect_equal(a$weight, b$weight, tolerance = 1e-5, ignore_attr = TRUE)
  # an offset in the formula is still a term to include or not
  expect_equal(nrow(quiet(MuMIn::dredge(pglmm(y ~ x + z + offset(o) + (1 | g), data = d)))), 8)
})
