# Inference on fitted models: confidence intervals and the
# parametric bootstrap likelihood ratio test

# ---- confint() ----

# confint(): Wald intervals of the fixed effects, profile likelihood intervals
# of the variances

ci_data <- function(seed = 2, nsp = 40, nsite = 10) {
  sim_pglmm_data(nsp, nsite, seed, b = 0.3, sd_phy = 0.5, sd_sp = 0.4)
}

test_that("profile intervals of gaussian ML fits are those of lme4", {
  skip_on_cran() # (compares with another package)
  skip_if_not_installed("lme4")
  dd <- ci_data()
  m <- qpglmm(y ~ x + (1 | sp) + (1 | site), dd$d, REML = FALSE, sparse = TRUE)
  ci <- confint(m)
  l <- lme4::lmer(y ~ x + (1 | sp) + (1 | site), dd$d, REML = FALSE)
  cl <- quiet(confint(l, method = "profile"))
  # lme4: standard deviations, in the order of its terms
  sds <- cl[c(".sig01", ".sig02", ".sigma"), ]
  expect_equal(unname(ci[c("1|sp", "1|site", "residual"), ]), unname(sds^2), tolerance = 1e-4)
  # Wald intervals of the fixed effects
  z <- qnorm(0.975)
  expect_equal(unname(ci[1:2, ]), unname(cbind(m$B - z * m$B.se, m$B + z * m$B.se)))
})

test_that("profile intervals of Laplace fits are those of glmer", {
  skip_on_cran()
  skip_if_not_installed("lme4")
  dd <- ci_data()
  m <- qpglmm(pa ~ x + (1 | sp) + (1 | site), dd$d, family = "binomial", REML = FALSE,
              add.obs.re = FALSE)
  ci <- confint(m, parm = "random")
  l <- lme4::glmer(pa ~ x + (1 | sp) + (1 | site), dd$d, family = binomial)
  cl <- quiet(confint(l, method = "profile", parm = "theta_"))
  expect_equal(unname(ci), unname(cl^2), tolerance = 1e-3)
})

test_that("the profile log-likelihood drops by qchisq(level, 1) / 2 at the limits", {
  dd <- ci_data()
  fits <- list(
    gaussian_REML = qpglmm(y ~ x + (1 | sp__) + (1 | site), dd$d, cov_ranef = list(sp = dd$phy), REML = TRUE),
    poisson_REML = qpglmm(cnt ~ x + (1 | sp__) + (1 | site), dd$d, family = "poisson",
                          cov_ranef = list(sp = dd$phy), REML = TRUE)
  )
  for (m in fits) {
    expect_true(m$REML)
    ci <- confint(m, parm = "random", level = 0.9)
    expect_equal(colnames(ci), c("5 %", "95 %"))
    pf <- pglmm_profile_fun(m)
    expect_equal(pf$ll0, m$logLik, tolerance = 1e-6)
    for (k in rownames(ci)) {
      v <- pf$v[[k]]
      expect_true(ci[k, 1] <= v && v <= ci[k, 2])
      for (side in 1:2) {
        lim <- ci[k, side]
        if (lim == 0) {
          # the profile at zero is above the cut
          expect_lte(2 * (pf$ll0 - pf$prof(k, pglmm_var_lb)), qchisq(0.9, 1) + 1e-6)
        } else {
          expect_equal(2 * (pf$ll0 - pf$prof(k, lim)), qchisq(0.9, 1), tolerance = 1e-2)
        }
      }
    }
  }
})

test_that("confint() handles parm, and gives NA for the variances it cannot profile", {
  dd <- ci_data(nsp = 20, nsite = 8)
  m <- qpglmm(y ~ x + (1 | sp__) + (1 | site), dd$d, cov_ranef = list(sp = dd$phy))
  expect_equal(rownames(confint(m)), c("(Intercept)", "x", "1|sp", "1|sp__", "1|site", "residual"))
  expect_equal(rownames(confint(m, parm = "fixed")), c("(Intercept)", "x"))
  expect_equal(rownames(confint(m, parm = c(2, 6))), c("x", "residual"))
  expect_equal(confint(m, parm = "x"), confint(m)["x", , drop = FALSE])
  expect_error(confint(m, parm = "foo"), "Unknown parameters: foo")
  expect_error(confint(m, level = 2), "level")

  dense <- qpglmm(y ~ x + (1 | sp__) + (1 | site), dd$d, cov_ranef = list(sp = dd$phy),
                  sparse = FALSE)
  expect_message(ci <- confint(dense), "only available")
  expect_true(all(is.finite(ci[1:2, ])))
  expect_true(all(is.na(ci[-(1:2), ])))
  pql <- qpglmm(pa ~ x + (1 | sp__) + (1 | site), dd$d, family = "binomial",
                cov_ranef = list(sp = dd$phy), method = "PQL")
  expect_true(all(is.na(quiet(confint(pql, parm = "random")))))
})

test_that("confint() gives the same intervals with several cores", {
  skip_on_cran()
  # (the R sessions of macOS and Windows load the installed phyr)
  skip_if(!phyr_can_fork() && exists(".__DEVTOOLS__", envir = asNamespace("phyr"), inherits = FALSE))
  dd <- ci_data(nsp = 20, nsite = 8)
  m <- qpglmm(y ~ x + (1 | sp__) + (1 | site), dd$d, cov_ranef = list(sp = dd$phy))
  expect_equal(confint(m, ncores = 2), confint(m, ncores = 1), tolerance = 1e-12)
})

test_that("profile intervals of variances when all are estimated at zero", {
  # (the first step was a tenth of the typical standard deviation of the
  # terms, zero here: the intervals were [0, 0])
  set.seed(11)
  phy <- ape::rcoal(20, tip.label = paste0("sp", 1:20))
  d <- expand.grid(sp = phy$tip.label, site = paste0("s", 1:8), stringsAsFactors = FALSE)
  d$x <- rnorm(nrow(d))
  set.seed(1)
  d$c0 <- rpois(nrow(d), exp(0.7 + 0.3 * d$x))
  m <- quiet(pglmm(c0 ~ x + (1 | sp) + (1 | site), data = d, family = "poisson", add.obs.re = FALSE,
                   REML = FALSE))
  expect_true(all(m$s2r == 0))
  ci <- confint(m, parm = "random")
  expect_equal(unname(ci[, 1]), c(0, 0))
  # (the variances of the intervals of lme4: 0.02685, 0.02784)
  expect_equal(unname(ci[, 2]), c(0.026855, 0.027840), tolerance = 1e-3)
  pf <- phyr:::pglmm_profile_fun(m)
  expect_equal(pf$ll0 - pf$prof("1|sp", ci[1, 2]), qchisq(0.95, 1) / 2, tolerance = 1e-3)
})

# ---- parametric bootstrap ----

# Parametric bootstrap likelihood ratio test: pglmm_boot_LRT()

boot_data <- function(seed = 1, nsp = 20, nsite = 5) {
  sim_pglmm_data(nsp, nsite, seed, b = 0, sd_site = 0)
}

test_that("pglmm_boot_LRT() gives the statistic of anova() and a bootstrap p-value", {
  skip_long_on_cran()
  b <- boot_data()
  d <- b$d
  phy <- b$phy
  g1 <- qpglmm(y ~ x + (1 | sp__) + (1 | site), data = d, cov_ranef = list(sp = phy), REML = FALSE)
  g0 <- qpglmm(y ~ 1 + (1 | sp__) + (1 | site), data = d, cov_ranef = list(sp = phy), REML = FALSE)
  t1 <- pglmm_boot_LRT(g1, g0, nsim = 19, seed = 1)
  expect_s3_class(t1, "pglmm_boot_LRT")
  a <- anova(g0, g1)
  expect_equal(t1$stat, a$Chisq[2])
  expect_equal(t1$p.chisq, a[["Pr(>Chisq)"]][2])
  expect_length(t1$stat.sim, 19)
  expect_true(t1$p.boot > 0 && t1$p.boot <= 1)
  expect_equal(t1$p.boot, (1 + sum(t1$stat.sim >= t1$stat)) / 20)
  # the same with the models in the other order, and reproducible with the seed
  t2 <- pglmm_boot_LRT(g0, g1, nsim = 19, seed = 1)
  expect_equal(t2$stat.sim, t1$stat.sim)
  expect_output(print(t1), "Bootstrap")
  # REML fits with different fixed effects are refitted by ML
  r1 <- qpglmm(y ~ x + (1 | sp__) + (1 | site), data = d, cov_ranef = list(sp = phy), REML = TRUE)
  r0 <- qpglmm(y ~ 1 + (1 | sp__) + (1 | site), data = d, cov_ranef = list(sp = phy), REML = TRUE)
  expect_true(r1$REML && r0$REML)
  expect_equal(pglmm_boot_LRT(r1, r0, nsim = 5, seed = 1)$stat, t1$stat, tolerance = 1e-6)
  # a variance: REML fits with the same fixed effects
  v0 <- qpglmm(y ~ x + (1 | sp) + (1 | site), data = d, cov_ranef = list(sp = phy), REML = TRUE)
  tv <- pglmm_boot_LRT(r1, v0, nsim = 9, seed = 2)
  expect_equal(tv$stat, anova(v0, r1)$Chisq[2])
  expect_error(pglmm_boot_LRT(g1, g1, nsim = 5), "nested")
})

test_that("pglmm_boot_LRT() simulates binomial responses with trials, and rows with NA", {
  skip_long_on_cran()
  b <- boot_data(2)
  d <- b$d
  phy <- b$phy
  d$x[3] <- NA # a row dropped from the fits
  m1 <- qpglmm(cbind(succ, n - succ) ~ x + (1 | sp__), data = d, family = "binomial",
               cov_ranef = list(sp = phy), REML = FALSE)
  m0 <- qpglmm(cbind(succ, n - succ) ~ 1 + (1 | sp__), data = d[-3, ], family = "binomial",
               cov_ranef = list(sp = phy), REML = FALSE)
  t1 <- suppressWarnings(pglmm_boot_LRT(m1, m0, nsim = 9, seed = 3))
  expect_equal(t1$n.failed, 0)
  expect_true(all(t1$stat.sim >= 0))
  # proportions with weights (the numbers of trials)
  d$prop <- d$succ / d$n
  w1 <- qpglmm(prop ~ x + (1 | sp__), data = d, family = "binomial", cov_ranef = list(sp = phy),
               weights = n, REML = FALSE)
  w0 <- qpglmm(prop ~ 1 + (1 | sp__), data = d[-3, ], family = "binomial",
               cov_ranef = list(sp = phy), weights = n, REML = FALSE)
  tw <- suppressWarnings(pglmm_boot_LRT(w1, w0, nsim = 9, seed = 3))
  expect_equal(tw$stat, t1$stat, tolerance = 1e-6)
  expect_equal(tw$n.failed, 0)
})

test_that("pglmm_refitter() reproduces the fits, and the bootstrap matches refits from the calls", {
  skip_long_on_cran()
  b <- boot_data(4, nsp = 25, nsite = 6)
  d <- b$d
  phy <- b$phy
  d$cnt <- rpois(nrow(d), exp(0.3 + 0.5 * d$x))
  fits <- list(
    gaussian.ML = qpglmm(y ~ x + (1 | sp__) + (1 | site), data = d, cov_ranef = list(sp = phy),
                         REML = FALSE),
    gaussian.REML = qpglmm(y ~ x + (1 | sp__) + (1 | site), data = d, cov_ranef = list(sp = phy), REML = TRUE),
    gaussian.weights = qpglmm(y ~ x + (1 | sp__), data = d, cov_ranef = list(sp = phy),
                              weights = n),
    binomial.ML = qpglmm(cbind(succ, n - succ) ~ x + (1 | sp__), data = d, family = "binomial",
                         cov_ranef = list(sp = phy), REML = FALSE),
    poisson.REML = qpglmm(cnt ~ x + (1 | sp__), data = d, family = "poisson",
                          cov_ranef = list(sp = phy), REML = TRUE)
  )
  for (nm in names(fits)) {
    m <- fits[[nm]]
    rf <- pglmm_refitter(m)
    expect_true(is.function(rf), info = nm)
    # refitted to its own response: the same maximum
    expect_equal(rf(m$Y), m$logLik, tolerance = 1e-6, info = nm)
    expect_equal(pglmm_refitter(m, start = "fit")(m$Y), m$logLik, tolerance = 1e-6, info = nm)
  }
  # not supported: PQL and dense fits (refitted from their calls)
  pql <- qpglmm(pa ~ x + (1 | sp__), data = d, family = "binomial", cov_ranef = list(sp = phy),
                method = "PQL")
  expect_null(pglmm_refitter(pql))
  dense <- qpglmm(y ~ x + (1 | sp__), data = d, cov_ranef = list(sp = phy), sparse = FALSE)
  expect_null(pglmm_refitter(dense))

  # the same bootstrap statistics with and without the refits
  boot2 <- function(m1, m0, fast) {
    old <- options(phyr.fast_refit = fast)
    on.exit(options(old))
    suppressWarnings(pglmm_boot_LRT(m1, m0, nsim = 9, seed = 5))
  }
  g0 <- qpglmm(y ~ x + (1 | sp) + (1 | site), data = d, cov_ranef = list(sp = phy))
  expect_equal(boot2(fits$gaussian.REML, g0, TRUE)$stat.sim,
               boot2(fits$gaussian.REML, g0, FALSE)$stat.sim, tolerance = 1e-5)
  b0 <- qpglmm(cbind(succ, n - succ) ~ 1 + (1 | sp__), data = d, family = "binomial",
               cov_ranef = list(sp = phy), REML = FALSE)
  expect_equal(boot2(fits$binomial.ML, b0, TRUE)$stat.sim,
               boot2(fits$binomial.ML, b0, FALSE)$stat.sim, tolerance = 1e-5)
})

test_that("pglmm_boot_LRT(): a statistic of 0 gives a p-value of 1", {
  set.seed(1)
  d <- data.frame(sp = factor(rep(letters[1:10], each = 6)), site = factor(rep(1:6, 10)))
  d$y <- rnorm(10)[d$sp] + rnorm(60)
  m1 <- qpglmm(y ~ 1 + (1 | sp) + (1 | site), d, REML = FALSE) # the variance of site is 0
  m0 <- qpglmm(y ~ 1 + (1 | sp), d, REML = FALSE)
  t0 <- pglmm_boot_LRT(m1, m0, nsim = 9, seed = 1)
  expect_identical(t0$stat, 0)
  expect_equal(t0$p.boot, 1)
  expect_true(all(t0$stat.sim == 0 | t0$stat.sim >= 1e-6))
})

test_that("pglmm_boot_LRT() gives the first error of the refits that failed", {
  b <- boot_data()
  d <- b$d
  g1 <- qpglmm(y ~ x + (1 | sp) + (1 | site), data = d, REML = FALSE)
  g0 <- qpglmm(y ~ 1 + (1 | sp) + (1 | site), data = d, REML = FALSE)
  # ("The models could not be fitted to any simulated data set.", without the cause)
  local_mocked_bindings(pglmm_refitter = function(...) function(y) stop("the refit failed for a reason"))
  expect_error(pglmm_boot_LRT(g1, g0, nsim = 3, seed = 1),
               "any simulated data set. The first error: the refit failed for a reason")
  n <- 0
  local_mocked_bindings(pglmm_refitter = function(...) function(y) {
    n <<- n + 1
    if (n == 1) stop("only the first one fails") else list(logLik = 0, convcode = 0)
  })
  expect_warning(t1 <- pglmm_boot_LRT(g1, g0, nsim = 9, seed = 1),
                 "1 of the 9 simulated data sets.*The first error: only the first one fails")
  expect_equal(sum(is.na(t1$stat.sim)), 1)
})

test_that("confint(): the profile likelihood at the limits is cut below the maximum", {
  set.seed(4)
  tree <- ape::rcoal(20, tip.label = paste0("sp", 1:20))
  d <- expand.grid(sp = tree$tip.label, site = paste0("s", 1:15), stringsAsFactors = FALSE)
  is <- match(d$sp, tree$tip.label)
  it <- match(d$site, paste0("s", 1:15))
  d$x <- rnorm(300)
  eta <- 0.4 * d$x + (t(chol(ape::vcv(tree, corr = TRUE))) %*% rnorm(20))[is] + rnorm(15, 0, 0.7)[it]
  d$y <- eta + rnorm(300)
  d$count <- rpois(300, exp(eta))
  d <- d[runif(300) < 0.7, ]
  for (args in list(list(y ~ x + (1 | sp__) + (1 | site), REML = FALSE), list(y ~ x + (1 | sp__) + (1 | sp__@site)),
                    list(count ~ x + (1 | sp__) + (1 | site), family = "poisson", REML = FALSE))) {
    m <- suppressWarnings(suppressMessages(do.call(pglmm, c(args, list(data = d, cov_ranef = list(sp = tree))))))
    ci <- suppressWarnings(suppressMessages(confint(m)))
    prof <- pglmm_profile_fun(m) # (without the Hessian: the quasi-Newton updates of nlminb())
    for (k in names(prof$v)) for (j in 1:2) {
      prof$reset()
      drop <- prof$ll0 - prof$prof(k, max(ci[k, j], pglmm_var_lb))
      if (ci[k, j] == 0) expect_lt(drop, qchisq(0.95, 1) / 2) else expect_equal(drop, qchisq(0.95, 1) / 2, tolerance = 2e-3)
    }
    # the profile with the Hessian: the same values, with less evaluations
    k <- names(which.max(prof$v))
    count_evals <- function(prof) {
      n <- 0
      optim_fun <- pglmm_laplace_optim
      local_mocked_bindings(pglmm_laplace_optim = function(f, ...) optim_fun(function(x) {
        n <<- n + 1
        f(x)
      }, ...))
      prof$reset()
      list(value = vapply(c(1.2, 1.5, 2) * prof$v[[k]], function(v) prof$prof(k, v), 1), n = n)
    }
    without <- count_evals(prof)
    prof$curvature()
    with.hessian <- count_evals(prof)
    expect_equal(with.hessian$value, without$value, tolerance = 1e-7)
    expect_lt(with.hessian$n, without$n)
  }
})

test_that("confint(): the upper limits with several optima of the parameters of a temporal term", {
  set.seed(57)
  tree <- ape::rcoal(15, tip.label = paste0("sp", 1:15))
  k <- "1|year__"
  for (seed in c(3, 10)) {
    set.seed(seed)
    d <- expand.grid(sp = tree$tip.label, year = 1:12, stringsAsFactors = FALSE)
    d$y <- rnorm(180) + as.vector(stats::filter(rnorm(12), 0.6, "recursive"))[d$year]
    m <- suppressWarnings(suppressMessages(pglmm(y ~ 1 + (1 | sp__) + (1 | year__), data = d, REML = FALSE,
                                                 cov_ranef = list(sp = tree, year = pglmm_ar1()))))
    upper <- suppressWarnings(suppressMessages(confint(m, k)))[1, 2]
    # no higher optimum at the limit, from the estimate or from larger values
    # (the search from the estimate stopped at 2.01 and 3.73, on lower optima)
    prof <- pglmm_profile_fun(m)
    best <- max(vapply(c(prof$v[[k]], 9 * upper), function(from) {
      prof$reset()
      for (s in seq(sqrt(from), sqrt(upper), length.out = 12)[-1]) ll <- prof$prof(k, s^2)
      ll
    }, 1))
    expect_gt(prof$ll0 - best, qchisq(0.95, 1) / 2 - 0.01)
  }
})

test_that("simulate() with newdata uses the prior weights of gaussian fits", {
  set.seed(2)
  d <- data.frame(sp = rep(paste0("sp", 1:10), each = 10), x = rnorm(100), w = rep(c(1, 100), 50))
  d$y <- d$x + rnorm(10)[rep(1:10, each = 10)] + rnorm(100) / sqrt(d$w)
  m <- pglmm(y ~ x + (1 | sp), data = d, weights = w)
  s <- apply(simulate(m, nsim = 500, newdata = d[1:2, ], seed = 1, re.form = NULL), 1, sd)
  expect_equal(unname(s[1] / s[2]), 10, tolerance = 0.15)
  expect_warning(simulate(m, nsim = 2, newdata = d[1:2, c("sp", "x")], re.form = NULL), "prior weights")
})

test_that("pglmm_profile_LRT(): offsets of dense fits, and the check of re.number", {
  set.seed(134)
  d <- data.frame(g = factor(rep(1:20, each = 6)), x = rnorm(120), o = rnorm(120, sd = 4))
  d$y <- rnorm(20)[d$g] + 0.4 * d$x + rnorm(120)
  d$z <- d$y + d$o
  for (REML in c(FALSE, TRUE)) {
    a <- qpglmm(y ~ x + (1 | g), d, sparse = FALSE, REML = REML)
    b <- qpglmm(z ~ x + offset(o) + (1 | g), d, sparse = FALSE, REML = REML)
    # (it was 0 with the offset)
    ref <- 2 * (a$logLik - as.numeric(logLik(lm(y ~ x, d), REML = REML)))
    expect_equal(pglmm_profile_LRT(a, 1)$LR, ref, tolerance = 1e-6)
    expect_equal(pglmm_profile_LRT(b, 1)$LR, ref, tolerance = 1e-6)
  }
  for (k in list(c(1, 1), "1", TRUE, 1.5, Inf, NA, 2)) expect_error(pglmm_profile_LRT(a, k), "different positions")
})

test_that("anova() and pglmm_boot_LRT() stop for models of different data", {
  set.seed(3)
  d <- data.frame(g = factor(rep(1:15, each = 8)), x = rnorm(120), n1 = 8, n2 = 16, w = runif(120))
  d$k <- rbinom(120, 8, plogis(rnorm(15)[d$g]))
  d$p <- d$k / 8
  d$y <- rnorm(15)[d$g] + rnorm(120)
  d$b <- as.integer(d$k > 4)
  b0 <- qpglmm(cbind(k, n1 - k) ~ 1 + (1 | g), d, family = "binomial")
  # the numbers of trials (it was accepted, with p < 1e-13)
  b2 <- qpglmm(cbind(k, n2 - k) ~ x + (1 | g), d, family = "binomial")
  expect_error(anova(b0, b2), "numbers of trials")
  expect_error(pglmm_boot_LRT(b0, b2, nsim = 2), "numbers of trials")
  # the same data as proportions with weights
  b1 <- qpglmm(p ~ x + (1 | g), d, family = "binomial", weights = n1)
  bc <- qpglmm(cbind(k, n1 - k) ~ x + (1 | g), d, family = "binomial")
  expect_equal(anova(b0, b1)$Chisq, anova(b0, bc)$Chisq, tolerance = 1e-6)
  # one success more
  d2 <- d
  d2$k[1] <- d2$k[1] - 1
  expect_error(anova(b0, qpglmm(cbind(k, n1 - k) ~ x + (1 | g), d2, family = "binomial")), "response")
  # links, weights, sampling variances
  l0 <- qpglmm(b ~ 1 + (1 | g), d, family = "binomial")
  expect_error(anova(l0, qpglmm(b ~ x + (1 | g), d, family = binomial("probit"))), "same link")
  g0 <- qpglmm(y ~ 1 + (1 | g), d)
  expect_error(anova(g0, qpglmm(y ~ x + (1 | g), d, weights = w)), "weights")
  expect_s3_class(anova(g0, qpglmm(y ~ x + (1 | g), d, weights = rep(1, 120))), "anova")
  expect_error(anova(g0, qpglmm(y ~ x + (1 | g), d, samp_var = w)), "sampling variances")
  # the same numbers of rows and responses, but other rows left out
  d$b[1:4] <- 1L
  d$x1 <- d$x2 <- d$x
  d$x1[2] <- NA
  d$x2[3] <- NA
  expect_error(anova(qpglmm(b ~ x1 + (1 | g), d, family = "binomial"), qpglmm(b ~ x2 + (1 | g), d, family = "binomial")),
               "other rows have missing values")
})

test_that("pglmm_boot_LRT() stops for fixed effects that are not nested", {
  set.seed(5)
  d <- data.frame(g = factor(rep(1:10, each = 5)), x = rnorm(50), z = rnorm(50))
  d$y <- rnorm(10)[d$g] + rnorm(50)
  m2 <- qpglmm(y ~ x + z + (1 | g), d)
  expect_error(pglmm_boot_LRT(m2, qpglmm(y ~ I(x^2) + (1 | g), d), nsim = 2), "not nested")
  # a combination of the covariates, and a slope fixed to 1 by an offset, are
  expect_s3_class(pglmm_boot_LRT(m2, qpglmm(y ~ I(x + z) + (1 | g), d), nsim = 2, seed = 1), "pglmm_boot_LRT")
  expect_s3_class(pglmm_boot_LRT(m2, qpglmm(y ~ z + offset(x) + (1 | g), d), nsim = 2, seed = 1), "pglmm_boot_LRT")
})

test_that("pglmm_boot_LRT(): refits that do not converge are fitted again, or count as failed", {
  st <- function(ll, code) function(k) list(logLik = ll, convcode = code, message = "limit")
  refit <- function(first, second) function(retry) if (retry) second else first
  bad <- function(...) stop("no second fit")
  check <- pglmm_refit_checked
  expect_equal(check(refit(st(-5, 0), bad), 1)$logLik, -5)
  # not converged: the second fit
  expect_equal(check(refit(st(-9, 1), st(-5, 0)), 1)$logLik, -5)
  expect_error(check(refit(st(-9, 1), st(-5, 1)), 1), "did not converge \\(limit\\)")
  expect_error(check(refit(st(-9, 1), bad), 1), "did not converge")
  # the same maximum from two starting values
  expect_equal(check(refit(st(-5, 1), st(-5 + 1e-6, 1)), 1)$logLik, -5, tolerance = 1e-5)
  # a log-likelihood lower than that of the smaller model: the best of two fits
  expect_equal(check(refit(st(-9, 0), st(-5, 0)), 1, at.least = -6)$logLik, -5)
  # (an error if it is still lower)
  expect_error(check(refit(st(-9, 0), bad), 1, at.least = -6), "local optimum")
  expect_error(check(refit(st(-9, 0), st(Inf, 1)), 1, at.least = -6), "local optimum")
  expect_equal(pglmm_refit_status(Inf, 0)$convcode, 1)

  # the fits of the two paths, with one iteration at first: the same statistics
  # as those of converged fits
  b <- boot_data()
  fit <- function(f, ...) qpglmm(f, data = b$d, REML = FALSE, ...)
  f1 <- y ~ x + (1 | sp) + (1 | site)
  f0 <- y ~ 1 + (1 | sp) + (1 | site)
  ref <- pglmm_boot_LRT(fit(f1), fit(f0), nsim = 5, seed = 1)
  m1 <- fit(f1, maxit = 1)
  m0 <- fit(f0, maxit = 1)
  expect_true(m1$convcode != 0)
  old <- options(phyr.fast_refit = TRUE)
  on.exit(options(old))
  for (fast in c(TRUE, FALSE)) {
    options(phyr.fast_refit = fast)
    b1 <- pglmm_boot_LRT(m1, m0, nsim = 5, seed = 1)
    expect_equal(b1$n.failed, 0)
    expect_true(all(is.finite(b1$stat.sim)))
  }
})

test_that("pglmm_boot_LRT() refits models with the binomial data in different forms", {
  set.seed(10)
  d <- data.frame(x = rnorm(100), g = factor(rep(1:10, each = 10)), n = sample(5:10, 100, TRUE))
  d$k <- rbinom(100, d$n, plogis(0.23 * d$x + rnorm(10)[d$g]))
  d$p <- d$k / d$n
  counts <- lapply(c(cbind(k, n - k) ~ 1 + (1 | g), cbind(k, n - k) ~ x + (1 | g)), qpglmm, d, "binomial",
                   add.obs.re = FALSE)
  props <- lapply(c(p ~ 1 + (1 | g), p ~ x + (1 | g)), function(f) {
    qpglmm(f, d, "binomial", weights = n, add.obs.re = FALSE)
  })
  old <- options(phyr.fast_refit = FALSE)
  on.exit(options(old))
  r <- lapply(list(counts, props, list(counts[[1]], props[[2]]), list(props[[1]], counts[[2]])), function(m) {
    pglmm_boot_LRT(m[[2]], m[[1]], nsim = 4, seed = 2)
  })
  for (z in r) {
    expect_equal(z$n.failed, 0)
    expect_equal(z$stat.sim, r[[1]]$stat.sim, tolerance = 1e-5)
  }
})

test_that("pglmm_boot_LRT() checks that the models of the zero inflation are nested", {
  skip_on_cran()
  d <- sim_pglmm_data(20, 10)$d
  set.seed(5)
  d$z <- rnorm(nrow(d))
  d$w <- rnorm(nrow(d))
  d$cnt[runif(nrow(d)) < plogis(-1 + d$z)] <- 0
  fit <- function(zi) {
    qpglmm(cnt ~ x + (1 | sp), d, family = "zeroinflated.poisson", add.obs.re = FALSE, ziformula = zi)
  }
  m.w <- fit(~ w)
  m.zx <- fit(~ z + x)
  m.z <- fit(~ z)
  m.1 <- fit(~ 1)
  expect_error(pglmm_boot_LRT(m.zx, m.w, nsim = 2), "zero inflation")
  expect_no_error(pglmm_check_nested_fixed(m.z, m.zx))
  expect_no_error(pglmm_check_nested_fixed(m.1, m.z))
  expect_error(pglmm_check_nested_fixed(m.z, m.w), "zero inflation")
  # (the table of anova() shows the models of the zero inflation)
  expect_match(paste(attr(anova(m.1, m.z), "heading"), collapse = " "), "zi ~z", fixed = TRUE)
})

test_that("a refit of the larger model that stays below the smaller one is an error", {
  refit <- function(first, second) function(again) function(k) pglmm_refit_status(if (again) second else first, 0)
  expect_error(pglmm_refit_checked(refit(-25, -24), 1, at.least = -20), "local optimum")
  expect_equal(pglmm_refit_checked(refit(-25, -19), 1, at.least = -20)$logLik, -19)
  expect_equal(pglmm_refit_checked(refit(-19, -30), 1, at.least = -20)$logLik, -19)
})

test_that("covariates far from zero: the test and the profile intervals of the parameters at x = 0", {
  # (from about 1e5, the likelihood at x = 0 was not accurate: LR = 67.5, or 0, instead of 53.6)
  d <- sim_cor_data(phylo = FALSE)$d
  for (family in c("gaussian", "poisson")) {
    response <- if (family == "poisson") "count" else "y"
    fit <- function(terms, x) quiet(pglmm(reformulate(terms, response), transform(d, x = x), family, add.obs.re = FALSE))
    for (shift in c(2000, -1e5, 1e6)) {
      m <- fit(c("x", "(1 + x | sp)", "(1 | site)"), d$x + shift)
      # without the intercepts at x = 0: slopes only, of x / shift
      null <- fit(c("x", "(x | sp)", "(1 | site)"), d$x / shift + 1)
      expect_no_warning(test <- pglmm_profile_LRT(m, re.number = 1))
      expect_equal(test$LR, 2 * (m$logLik - null$logLik), tolerance = 1e-3)
    }
  }
})

test_that("covariates far from zero: the profile intervals of the variance of the intercepts and the correlation", {
  skip_long_on_cran()
  d <- sim_cor_data(phylo = FALSE)$d
  parm <- c("1|sp", "x|sp", "1+x|sp:cor")
  limits <- function(shift) {
    m <- quiet(pglmm(y ~ x + (1 + x | sp) + (1 | site), transform(d, x = x + shift)))
    expect_no_warning(ci <- suppressMessages(confint(m, parm = parm)))
    ci
  }
  # near: the likelihood for the covariate as given
  given <- limits(5)
  # (the same shift, from the centered covariate)
  m <- quiet(pglmm(y ~ x + (1 + x | sp) + (1 | site), transform(d, x = x + 12)))
  expect_false(is.null(m$sparse$cor.first))
  direct <- m
  direct$sparse$cor.first <- NULL
  expect_equal(suppressMessages(confint(m, parm = parm)), quiet(confint(direct, parm = parm)), tolerance = 1e-3)
  # very far: the values at zero are those of the slopes times the shift
  for (shift in c(-1e5, 1e6)) {
    far <- limits(shift)
    expect_equal(far["x|sp", ], given["x|sp", ], tolerance = 1e-3)
    expect_equal(far["1|sp", ] / shift^2, far["x|sp", ], tolerance = 1e-3)
    expect_true(all(sign(far["1+x|sp:cor", ]) == -sign(shift)))
    expect_true(all(abs(far["1+x|sp:cor", ]) > 1 - 1e-6))
  }
})

test_that("a likelihood that cannot be calculated again accurately gives missing tests and intervals", {
  d <- sim_cor_data(phylo = FALSE)$d
  m <- quiet(pglmm(y ~ x + (1 | sp) + (1 | site), d))
  m$logLik <- m$logLik + 5
  expect_warning(test <- pglmm_profile_LRT(m, re.number = 1), "not available")
  expect_true(is.na(test$LR) && is.na(test$Pr))
  expect_warning(ci <- suppressMessages(confint(m, parm = "1|sp")), "not available")
  expect_true(all(is.na(ci)))
})

test_that("the tests and profile intervals of slopes do not depend on the units of the covariate", {
  # (the variance of zero was the lower bound of the optimizer, not small in large units: P = 0.59 instead of
  # 1e-12 with x in units of 2e-6, and P = 5e-6 for a slope without variance)
  d <- sim_cor_data(phylo = FALSE)$d
  set.seed(98)
  d$flat <- rnorm(nrow(d)) + rnorm(40)[as.integer(factor(d$sp))] + rnorm(15)[as.integer(factor(d$site))]
  d$V <- runif(nrow(d), 0.5, 1.5)
  in_units <- function(k, response, terms, family = "gaussian", null = c("x", "(1 | sp)", "(1 | site)"), test = "x|sp", ...) {
    a <- transform(d, x = x * k)
    fit <- function(terms) quiet(pglmm(reformulate(terms, response), a, family, add.obs.re = FALSE, ...))
    m <- fit(terms)
    out <- list(LR = pglmm_profile_LRT(m, re.number = match(test, names(m$ss)))$LR,
                ci = suppressMessages(confint(m, parm = "x|sp"))[1, ] * k^2)
    # (the model without the terms)
    expect_equal(out$LR, 2 * (m$logLik - fit(null)$logLik), tolerance = 1e-4)
    out
  }
  correlated <- c("x", "(1 + x | sp)", "(1 | site)")
  independent <- c("x", "(1 | sp)", "(x | sp)", "(1 | site)")
  cases <- list(
    list("y", correlated), list("count", correlated, "poisson"), list("count", independent, "poisson"),
    list("flat", independent), list("y", independent, samp_var = d$V), list("y", correlated, REML = TRUE),
    list("y", correlated, null = c("x", "(1 | site)"), test = c("1|sp", "x|sp"))
  )
  for (case in cases) {
    near <- do.call(in_units, c(1, case))
    for (k in c(1e-5, 5e5)) expect_equal(do.call(in_units, c(k, case)), near, tolerance = 1e-3)
  }
})

test_that("gaussian models with prior weights have the profile intervals and tests of lme4", {
  skip_if_not_installed("lme4")
  set.seed(3)
  d <- expand.grid(sp = paste0("s", 1:15), site = paste0("p", 1:8), stringsAsFactors = FALSE)
  d$x <- rnorm(nrow(d))
  d$w <- runif(nrow(d), 0.3, 5)
  d$y <- rnorm(15)[match(d$sp, unique(d$sp))] + 0.3 * d$x + rnorm(8, 0, 0.7)[match(d$site, unique(d$site))] +
    rnorm(nrow(d)) / sqrt(d$w)
  d$y[c(4, 50)] <- NA
  fit <- qpglmm(y ~ x + (1 | sp) + (1 | site), data = d, weights = w)
  ref <- lme4::lmer(y ~ x + (1 | sp) + (1 | site), data = d, weights = w, REML = FALSE)
  ref0 <- lme4::lmer(y ~ x + (1 | sp), data = d, weights = w, REML = FALSE)
  ci <- confint(fit)
  ci.ref <- quiet(confint(ref, parm = "theta_", quiet = TRUE))^2
  expect_equal(unname(ci[c("1|sp", "1|site", "residual"), ]), unname(ci.ref), tolerance = 1e-3)
  expect_equal(pglmm_profile_LRT(fit, 2)$LR, as.numeric(2 * (logLik(ref) - logLik(ref0))), tolerance = 1e-5)
  # the profile at the estimates is the log-likelihood of the fit
  for (REML in c(FALSE, TRUE)) {
    fit <- qpglmm(y ~ x + (1 | sp) + (1 | site), data = d, weights = w, REML = REML)
    expect_equal(pglmm_profile_fun(fit)$ll0, as.numeric(logLik(fit)), tolerance = 1e-9)
    expect_false(anyNA(confint(fit)))
  }
  # pglmm_compare()
  phy <- ape::rcoal(40)
  d <- data.frame(x = rnorm(40), w = runif(40, 0.5, 4), row.names = phy$tip.label)
  d$y <- as.vector(t(chol(ape::vcv(phy))) %*% rnorm(40)) + rnorm(40, 0, 0.2)
  expect_false(anyNA(quiet(pglmm_compare(y ~ x, data = d, phy = phy, weights = w))$LRT$LR))
})

test_that("confint() with a covariate that has the name of a variance", {
  set.seed(7)
  d <- data.frame(g = gl(15, 6), x = rnorm(90))
  d$y <- d$x + rnorm(15)[d$g] + rnorm(90)
  d$residual <- d$x
  ref <- qpglmm(y ~ x + (1 | g), data = d)
  m <- qpglmm(y ~ residual + (1 | g), data = d)
  expect_equal(unname(confint(m)), unname(confint(ref)), tolerance = 1e-5)
  expect_equal(rownames(confint(m)), c("(Intercept)", "residual", "1|g", "residual"))
  expect_equal(unname(confint(m, parm = "residual")), unname(confint(ref)[c("x", "residual"), ]), tolerance = 1e-5)
  expect_equal(unname(confint(m, parm = "fixed")), unname(confint(ref, parm = "fixed")), tolerance = 1e-5)
  # repeated numbers
  expect_equal(confint(ref, parm = c(3, 1, 3)), confint(ref)[c(3, 1), ], tolerance = 1e-8)
})
