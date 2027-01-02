# family = "ordinal": the cumulative logit model for ordered categories

ordinal_data <- function(seed = 2, nsp = 20, nsite = 15, cuts = c(0, 1, 2.2)) {
  s <- sim_pglmm_data(nsp = nsp, nsite = nsite, seed = seed, sd_sp = 0.5)
  d <- s$d
  id <- function(x) match(x, unique(x))
  d$eta <- 0.4 + 0.5 * d$x + rnorm(nsp, sd = 0.6)[id(d$sp)] + rnorm(nsite, sd = 0.4)[id(d$site)]
  d$k <- 1 + findInterval(d$eta + rlogis(nrow(d)), cuts)
  d$class <- factor(d$k, levels = seq_len(length(cuts) + 1), labels = c("none", "low", "mid", "high", letters)[seq_len(length(cuts) + 1)],
                    ordered = TRUE)
  list(d = d, phy = s$phy)
}

test_that("ordinal: the probabilities of the categories, their mean and variance, and the derivatives", {
  cuts <- c(0, 0.7, 2)
  spec <- pglmm_family_ordinal(4)
  phi <- spec$disp$phi(cuts)
  expect_equal(spec$disp$value(phi)[[1]], cuts)
  eta <- c(-2, 0.4, 3)
  P <- pglmm_ordinal_prob(eta, cuts)
  expect_equal(P, t(vapply(eta, function(e) diff(c(0, plogis(cuts - e), 1)), numeric(4))))
  for (k in 1:4) {
    lap <- spec$laplace(rep(k, 3), NULL)
    logp <- vapply(1:3, function(i) spec$laplace(k, NULL)$fam(eta[i], phi)$logp, 1)
    expect_equal(logp, log(P[, k]), tolerance = 1e-12)
    h <- 1e-5
    at <- lap$fam(eta, phi)
    up <- lap$fam(eta + h, phi)
    down <- lap$fam(eta - h, phi)
    expect_equal(-(up$g - down$g) / (2 * h), at$w, tolerance = 1e-6)
    expect_equal((up$w - down$w) / (2 * h), at$dw, tolerance = 1e-6)
    d.phi <- lap$dphi(eta, phi)
    for (j in 1:2) {
      up <- lap$fam(eta, replace(phi, j, phi[j] + h))
      down <- lap$fam(eta, replace(phi, j, phi[j] - h))
      expect_equal((up$logp - down$logp) / (2 * h), d.phi$lphi[j], tolerance = 1e-6)
      expect_equal((up$g - down$g) / (2 * h), d.phi$gphi[, j], tolerance = 1e-6)
      expect_equal((up$w - down$w) / (2 * h), d.phi$wphi[, j], tolerance = 1e-6)
    }
  }
  at <- pglmm_ordinal_mean(eta, cuts)
  expect_equal(at$mean, as.vector(P %*% 1:4))
  expect_equal(pglmm_ordinal_family(cuts)$variance(plogis(eta)), as.vector(P %*% (1:4)^2 - (P %*% 1:4)^2), tolerance = 1e-10)
  # (extreme linear predictors, and categories that are almost never observed)
  expect_equal(pglmm_ordinal_prob(c(-800, 800), cuts), rbind(c(1, 0, 0, 0), c(0, 0, 0, 1)))
  expect_true(all(is.finite(unlist(spec$laplace(1:4, NULL)$fam(c(700, -700, 700, -700), c(-30, 5))))))
})

test_that("ordinal models: the response, and the methods of the fits", {
  s <- ordinal_data()
  d <- s$d
  m <- qpglmm(class ~ x + (1 | sp__) + (1 | site), d, "ordinal", cov_ranef = list(sp = s$phy))
  expect_equal(m$convcode, 0)
  expect_identical(m$categories, c("none", "low", "mid", "high"))
  expect_named(m$cutpoints, c("none|low", "low|mid", "mid|high"))
  expect_identical(m$cutpoints[[1]], 0)
  expect_false(is.unsorted(m$cutpoints))
  expect_output(print(m), "Cutpoints between the categories.*low\\|mid")
  # (2 fixed effects, 3 variances and 2 cutpoints)
  expect_equal(attr(logLik(m), "df"), 7)
  # whole numbers, a factor, and levels without observations
  m.numbers <- qpglmm(I(10 * k) ~ x + (1 | sp__) + (1 | site), d, "ordinal", cov_ranef = list(sp = s$phy))
  expect_equal(m.numbers$logLik, m$logLik)
  expect_identical(m.numbers$categories, c("10", "20", "30", "40"))
  d$more <- factor(as.character(d$class), levels = c("none", "trace", "low", "mid", "high"), ordered = TRUE)
  m.factor <- suppressMessages(qpglmm(more ~ x + (1 | sp__) + (1 | site), d, "ordinal", cov_ranef = list(sp = s$phy)))
  expect_equal(m.factor$logLik, m$logLik)
  expect_identical(m.factor$categories, m$categories)
  # the order of the categories: the mirror image
  d$reversed <- factor(d$class, levels = rev(levels(d$class)), ordered = TRUE)
  m.rev <- qpglmm(reversed ~ x + (1 | sp__) + (1 | site), d, "ordinal", cov_ranef = list(sp = s$phy))
  expect_equal(m.rev$logLik, m$logLik, tolerance = 1e-7)
  expect_equal(m.rev$B["x", 1], -m$B["x", 1], tolerance = 1e-4)

  # predictions
  eta <- unname(predict(m)[, 1])
  P <- predict(m, type = "prob")
  expect_identical(colnames(P), m$categories)
  expect_equal(unname(P), pglmm_ordinal_prob(eta, m$cutpoints), tolerance = 1e-10)
  expect_equal(unname(fitted(m)), as.vector(P %*% 1:4), tolerance = 1e-10)
  expect_equal(unname(predict(m, type = "response")[, 1]), unname(fitted(m)))
  expect_equal(unname(residuals(m, "response")), d$k - unname(fitted(m)))
  nd <- data.frame(x = c(-1, 2), sp = c("sp1", "new"), site = "s1")
  p <- predict(m, nd, type = "prob", re.form = NA, se.fit = TRUE, interval = "confidence")
  expect_equal(dim(p$fit), c(2, 4))
  expect_true(all(p$lower < p$fit & p$fit < p$upper & p$lower > 0 & p$upper < 1))
  # (the standard errors: the delta method, with the covariances of the cutpoints)
  V <- rbind(cbind(vcov(m), m$cut.Bcov), cbind(t(m$cut.Bcov), m$cut.cov))
  est <- c(m$B[, 1], m$cutpoints[-1])
  prob_at <- function(b) pglmm_ordinal_prob(b[1] + 2 * b[2], c(0, b[3:4]))[1, ]
  J <- vapply(1:4, function(j) (prob_at(est + 1e-5 * (1:4 == j)) - prob_at(est - 1e-5 * (1:4 == j))) / 2e-5, numeric(4))
  expect_equal(unname(p$se.fit[2, ]), sqrt(diag(J %*% V %*% t(J))), tolerance = 1e-5)
  m.binomial <- qpglmm(pa ~ x + (1 | sp), d, "binomial")
  expect_error(predict(m.binomial, type = "prob"), "ordinal")

  # simulations: category numbers with the probabilities of the model
  y <- as.matrix(simulate(m, 400, seed = 1))
  expect_true(all(y %in% 1:4))
  expect_equal(unname(rowMeans(y == 2)), unname(P[, 2]), tolerance = 0.15)
  expect_error(residuals(m, "working"), "ordinal")
  expect_equal(mean(residuals(m, "pearson")^2), 1, tolerance = 0.2)
  # deviance residuals: the largest log density over eta (1 for the first and the last category)
  r <- residuals(m)
  for (i in match(1:4, d$k)) {
    best <- max(log(pglmm_ordinal_prob(seq(-40, 40, 0.01), m$cutpoints)[, d$k[i]]))
    expect_equal(unname(r[i])^2, 2 * (best - log(P[i, d$k[i]])), tolerance = 1e-3, ignore_attr = TRUE)
  }
  # missing values
  d$class[3] <- NA
  m.na <- quiet(pglmm(class ~ x + (1 | sp), d, "ordinal", na.action = na.exclude))
  p.na <- predict(m.na, type = "prob")
  expect_identical(which(is.na(p.na[, 1])), c("3" = 3L))
  expect_equal(nrow(p.na), nrow(d))
})

test_that("ordinal models: weights are repeated rows, two categories are the binomial model, and tests", {
  s <- ordinal_data()
  d <- s$d
  d$w <- rep(1:2, length.out = nrow(d))
  fm <- class ~ x + (1 | sp) + (1 | site)
  a <- qpglmm(fm, d, "ordinal", weights = w)
  b <- qpglmm(fm, d[rep(seq_len(nrow(d)), d$w), ], "ordinal")
  expect_equal(a$logLik, b$logLik, tolerance = 1e-7)
  expect_equal(a$cutpoints, b$cutpoints, tolerance = 1e-4)
  d$two <- d$k > 2
  a <- qpglmm(I(1 + two) ~ x + (1 | sp) + (1 | site), d, "ordinal")
  b <- qpglmm(two ~ x + (1 | sp) + (1 | site), d, "binomial")
  expect_equal(a$logLik, b$logLik, tolerance = 1e-8)
  expect_equal(as.vector(a$B), as.vector(b$B), tolerance = 1e-4)
  expect_equal(as.vector(a$B.se), as.vector(b$B.se), tolerance = 1e-4)
  expect_equal(AIC(a), AIC(b))

  m1 <- qpglmm(fm, d, "ordinal")
  m0 <- qpglmm(class ~ 1 + (1 | sp) + (1 | site), d, "ordinal")
  expect_lt(anova(m0, m1)$Pr[2], 1e-3)
  expect_equal(pglmm_boot_LRT(m1, m0, nsim = 5, seed = 1)$n.failed, 0)
  expect_true(all(is.finite(confint(m1))))
  # a covariate far from zero: the same model, with another intercept
  d$year <- 2000 + 5 * d$x
  far <- qpglmm(class ~ year + (1 | sp) + (1 | site), d, "ordinal")
  expect_equal(far$logLik, m1$logLik, tolerance = 1e-7)
  expect_equal(far$B[2, 1], m1$B[2, 1] / 5, tolerance = 1e-4, ignore_attr = TRUE)
  expect_equal(far$cutpoints, m1$cutpoints, tolerance = 1e-4)
  # one row per species
  one <- d[d$site == "s1", ]
  rownames(one) <- one$sp
  mc <- quiet(pglmm_compare(k ~ x, data = one, family = "ordinal", phy = s$phy))
  expect_true(is.finite(mc$logLik) && length(mc$cutpoints) == length(unique(one$k)) - 1)
})

test_that("ordinal models: errors of the response", {
  d <- ordinal_data()$d
  expect_error(quiet(pglmm(I(k + 0.5) ~ x + (1 | sp), d, "ordinal")), "whole|ordered")
  expect_error(quiet(pglmm(as.character(class) ~ x + (1 | sp), d, "ordinal")), "ordered")
  d$one <- 3
  expect_error(quiet(pglmm(one ~ x + (1 | sp), d, "ordinal")), "3 for all observations")
  expect_error(quiet(pglmm(class ~ x + (1 | sp), d, "ordinal", ziformula = ~1)), "zi")
})

test_that("ordinal models: as ordinal::clmm()", {
  skip_on_cran() # (compares with another package)
  skip_if_not_installed("ordinal")
  d <- ordinal_data(seed = 4)$d
  d[c("sp", "site")] <- lapply(d[c("sp", "site")], factor)
  d$w <- rep(1:2, length.out = nrow(d))
  for (weighted in c(FALSE, TRUE)) {
    d$wt <- if (weighted) d$w else 1
    m <- qpglmm(class ~ x + (1 | sp) + (1 | site), d, "ordinal", weights = wt)
    g <- ordinal::clmm(class ~ x + (1 | sp) + (1 | site), data = d, weights = wt)
    expect_equal(m$logLik, as.numeric(logLik(g)), tolerance = 1e-7)
    expect_equal(AIC(m), AIC(g), tolerance = 1e-7)
    expect_equal(unname(m$cutpoints - m$B[1, 1]), unname(g$alpha), tolerance = 1e-3)
    expect_equal(m$B[2, 1], unname(g$beta), tolerance = 1e-3, ignore_attr = TRUE)
    V <- vcov(g)
    expect_equal(c(m$B.se[2], m$B.se[1]), unname(sqrt(diag(V)[c("x", "none|low")])), tolerance = 1e-2)
    expect_equal(sort(m$s2r), sort(vapply(ordinal::VarCorr(g), as.numeric, 1)), tolerance = 1e-2, ignore_attr = TRUE)
  }
})

test_that("ordinal models: other packages", {
  skip_long_on_cran()
  s <- ordinal_data()
  m <- qpglmm(class ~ x + (1 | sp) + (1 | site), s$d, "ordinal")
  if (requireNamespace("emmeans", quietly = TRUE)) {
    e <- as.data.frame(emmeans::emmeans(m, ~x, at = list(x = 0:1)))
    expect_equal(e$emmean, as.vector(cbind(1, 0:1) %*% m$B), tolerance = 1e-8)
  }
  if (requireNamespace("effects", quietly = TRUE)) {
    e <- as.data.frame(effects::Effect("x", m, xlevels = list(x = 0:1)))
    expect_equal(e$fit, as.vector(cbind(1, 0:1) %*% m$B), tolerance = 1e-6)
  }
  skip_if_not_installed("marginaleffects")
  skip_if_not_installed("collapse")
  old <- options(marginaleffects_model_classes = "communityPGLMM")
  on.exit(options(old))
  nd <- s$d[1:3, ]
  e <- as.data.frame(quiet(marginaleffects::predictions(m, newdata = nd, type = "prob", re.form = NA)))
  p <- predict(m, nd, type = "prob", re.form = NA, se.fit = TRUE)
  for (k in m$categories) {
    expect_equal(e$estimate[e$group == k], unname(p$fit[, k]), tolerance = 1e-6)
    expect_equal(e$std.error[e$group == k], unname(p$se.fit[, k]), tolerance = 1e-3)
  }
  e <- as.data.frame(quiet(marginaleffects::avg_slopes(m, variables = "x", type = "prob", re.form = NA)))
  expect_equal(sum(e$estimate), 0, tolerance = 1e-8)
})

test_that("ordinal: type = \"conditional\" is the response", {
  set.seed(4)
  d <- data.frame(g = factor(rep(1:20, each = 10)), x = rnorm(200))
  latent <- d$x + rnorm(20)[d$g] + rlogis(200)
  for (cuts in list(0, c(-1, 0.5, 2))) {
    d$y <- 1 + findInterval(latent, cuts)
    m <- qpglmm(y ~ x + (1 | g), d, "ordinal")
    for (new in list(NULL, d[1:5, ])) {
      expect_equal(predict(m, new, type = "conditional"), predict(m, new, type = "response"))
      expect_equal(predict(m, new, type = "conditional", re.form = NA, se.fit = TRUE, interval = "confidence"),
                   predict(m, new, type = "response", re.form = NA, se.fit = TRUE, interval = "confidence"))
    }
  }
})
