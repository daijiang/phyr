# Inference on fitted models: boundary fits, confidence intervals and the
# parametric bootstrap likelihood ratio test

# ---- boundary (singular) fits ----

# Boundary (singular) fits: pglmm_is_singular() and the message of pglmm()

boundary_data <- function(sp_sd = 0, seed = 2) {
  set.seed(seed)
  nsp <- 40
  phy <- ape::rcoal(nsp, tip.label = paste0("sp", 1:nsp))
  d <- expand.grid(sp = phy$tip.label, site = paste0("s", 1:15), stringsAsFactors = FALSE)
  d$x <- rnorm(nrow(d))
  u_sp <- rnorm(nsp, sd = sp_sd)
  d$y <- 0.3 * d$x + rnorm(15, sd = 0.6)[match(d$site, paste0("s", 1:15))] +
    u_sp[match(d$sp, phy$tip.label)] + rnorm(nrow(d))
  d$pa <- rbinom(nrow(d), 1, plogis(d$y))
  list(d = d, phy = phy)
}

test_that("fits with a variance at zero are singular, with a message", {
  old0 <- options(phyr.boundary.message = TRUE)
  on.exit(options(old0), add = TRUE)
  b <- boundary_data(sp_sd = 0)
  expect_message(m <- pglmm(y ~ x + (1 | sp__) + (1 | site), data = b$d, cov_ranef = list(sp = b$phy)),
                 "boundary \\(singular\\) fit: the variances of 1\\|sp, 1\\|sp__ are")
  s <- pglmm_is_singular(m)
  expect_true(s)
  expect_equal(attr(s, "terms"), c("1|sp", "1|sp__"))
  # binomial (Laplace): standard deviations on the link scale
  m2 <- suppressMessages(pglmm(pa ~ x + (1 | sp__) + (1 | site), data = b$d, family = "binomial",
                               cov_ranef = list(sp = b$phy)))
  expect_true("1|sp__" %in% attr(pglmm_is_singular(m2), "terms"))
  # the option turns the message off
  options(phyr.boundary.message = FALSE)
  expect_no_message(pglmm(y ~ x + (1 | sp__) + (1 | site), data = b$d, cov_ranef = list(sp = b$phy)))
  # pglmm_compare(): no phylogenetic signal in a trait
  dd <- data.frame(y = rnorm(40), row.names = b$phy$tip.label)
  options(phyr.boundary.message = TRUE)
  mc <- suppressMessages(suppressWarnings(pglmm_compare(y ~ 1, data = dd, phy = b$phy)))
  if (pglmm_is_singular(mc)) {
    expect_message(suppressWarnings(pglmm_compare(y ~ 1, data = dd, phy = b$phy)),
                   class = "phyr_message_boundary")
  }
})

test_that("fits away from the boundary are not singular, without a message", {
  old <- options(phyr.boundary.message = TRUE)
  on.exit(options(old))
  b <- boundary_data(sp_sd = 1)
  expect_no_message(m <- pglmm(y ~ x + (1 | sp) + (1 | site), data = b$d))
  expect_false(pglmm_is_singular(m))
  expect_length(attr(pglmm_is_singular(m), "terms"), 0)
  # a larger tolerance flags the term with the smallest standard deviation
  expect_true(pglmm_is_singular(m, tol = 10))
})

test_that("the boundary check does not depend on the scale of a gaussian response", {
  set.seed(1)
  phy <- ape::rcoal(30, tip.label = paste0("sp", 1:30))
  d <- expand.grid(sp = phy$tip.label, site = paste0("s", 1:10))
  d$y <- rnorm(30, sd = 0.7)[as.integer(d$sp)] + rnorm(10)[as.integer(d$site)] + rnorm(nrow(d))
  m1 <- qpglmm(y ~ 1 + (1 | sp) + (1 | site), data = d)
  d$y <- d$y * 1e4
  m2 <- qpglmm(y ~ 1 + (1 | sp) + (1 | site), data = d)
  expect_false(pglmm_is_singular(m1))
  expect_false(pglmm_is_singular(m2))
})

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
    gaussian_REML = qpglmm(y ~ x + (1 | sp__) + (1 | site), dd$d, cov_ranef = list(sp = dd$phy)),
    poisson_REML = qpglmm(cnt ~ x + (1 | sp__) + (1 | site), dd$d, family = "poisson",
                          cov_ranef = list(sp = dd$phy))
  )
  for (m in fits) {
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
  r1 <- qpglmm(y ~ x + (1 | sp__) + (1 | site), data = d, cov_ranef = list(sp = phy))
  r0 <- qpglmm(y ~ 1 + (1 | sp__) + (1 | site), data = d, cov_ranef = list(sp = phy))
  expect_equal(pglmm_boot_LRT(r1, r0, nsim = 5, seed = 1)$stat, t1$stat, tolerance = 1e-6)
  # a variance: REML fits with the same fixed effects
  v0 <- qpglmm(y ~ x + (1 | sp) + (1 | site), data = d, cov_ranef = list(sp = phy))
  tv <- pglmm_boot_LRT(r1, v0, nsim = 9, seed = 2)
  expect_equal(tv$stat, anova(v0, r1)$Chisq[2])
  expect_error(pglmm_boot_LRT(g1, g1, nsim = 5), "nested")
})

test_that("pglmm_boot_LRT() simulates binomial responses with trials, and rows with NA", {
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
  b <- boot_data(4, nsp = 25, nsite = 6)
  d <- b$d
  phy <- b$phy
  d$cnt <- rpois(nrow(d), exp(0.3 + 0.5 * d$x))
  fits <- list(
    gaussian.ML = qpglmm(y ~ x + (1 | sp__) + (1 | site), data = d, cov_ranef = list(sp = phy),
                         REML = FALSE),
    gaussian.REML = qpglmm(y ~ x + (1 | sp__) + (1 | site), data = d, cov_ranef = list(sp = phy)),
    gaussian.weights = qpglmm(y ~ x + (1 | sp__), data = d, cov_ranef = list(sp = phy),
                              weights = n),
    binomial.ML = qpglmm(cbind(succ, n - succ) ~ x + (1 | sp__), data = d, family = "binomial",
                         cov_ranef = list(sp = phy), REML = FALSE),
    poisson.REML = qpglmm(cnt ~ x + (1 | sp__), data = d, family = "poisson",
                          cov_ranef = list(sp = phy))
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
    if (n == 1) stop("only the first one fails") else 0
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

test_that("profiles, standard errors and fits do not depend on the units of the data", {
  set.seed(1)
  tree <- ape::rcoal(20, tip.label = paste0("sp", 1:20))
  d <- expand.grid(sp = tree$tip.label, site = paste0("s", 1:8), stringsAsFactors = FALSE)
  d$x <- rnorm(160)
  eta <- 0.5 * d$x + as.vector(t(chol(ape::vcv(tree, corr = TRUE))) %*% rnorm(20))[match(d$sp, tree$tip.label)]
  d$y <- eta + rnorm(8)[match(d$site, unique(d$site))] + rnorm(160)
  d$sv <- runif(160, 0.1, 0.4)
  cr <- list(sp = tree)
  fit <- function(formula, ...) suppressWarnings(suppressMessages(pglmm(formula, data = d, cov_ranef = cr, ...)))
  # the units of the response: the likelihood ratios were 318 instead of 58,
  # and the intervals had no width or missing limits
  for (samp.var in c(FALSE, TRUE)) {
    stats.of <- function(s) {
      d$z <<- d$y * s
      d$v <<- d$sv * s^2
      m <- if (samp.var) fit(z ~ x + (1 | sp__) + (1 | site), samp_var = v) else fit(z ~ x + (1 | sp__) + (1 | site))
      list(LR = c(pglmm_profile_LRT(m, 2)$LR, pglmm_profile_LRT(m, 3)$LR), ci = confint(m)[-(1:2), ] / s^2)
    }
    expected <- stats.of(1)
    for (s in c(1e-5, 1e4)) expect_equal(stats.of(s), expected, tolerance = 1e-3)
  }
  # covariates that are far from zero: predict() stopped (singular system),
  # and the limits of confint() were missing for REML fits
  d$n <- rpois(160, exp(eta))
  d$year <- sample(1950:2020, 160, TRUE)
  d$centred <- d$year - 1985
  for (family in c("gaussian", "poisson")) {
    r <- lapply(list(n ~ year + I(year^2) + (1 | sp__), n ~ centred + I(centred^2) + (1 | sp__)), function(f) {
      m <- fit(f, family = family)
      list(logLik(m)[1], predict(m, se.fit = TRUE)$se.fit, pglmm_profile_LRT(m, 2)$LR, unname(confint(m)[4:5, ]))
    })
    expect_equal(r[[1]], r[[2]], tolerance = 1e-4)
  }
  # the same without an intercept, but with a factor
  d$g <- factor(rep(1:4, 40))
  d$far <- d$x + 5e6
  near <- fit(y ~ 0 + g + x + (1 | sp))
  far <- fit(y ~ 0 + g + far + (1 | sp))
  expect_equal(logLik(far)[1], logLik(near)[1], tolerance = 1e-7)
  expect_equal(c(far$B[5], far$B.se[5]), c(near$B[5], near$B.se[5]), tolerance = 1e-5)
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

test_that("a residual variance of (nearly) zero: the fit is at the optimum, and confint() has its limits", {
  # (one observation per species and site, all the variation in the random terms)
  small_residual_data <- function(seed) {
    set.seed(seed)
    phy <- ape::rtree(10, tip.label = paste0("s", 1:10))
    d <- expand.grid(sp = phy$tip.label, site = paste0("p", 1:8), stringsAsFactors = FALSE)
    d$g <- sample(letters[1:3], 80, TRUE)
    d$y <- as.vector(t(chol(ape::vcv(phy))) %*% matrix(rnorm(80), 10)) + rnorm(30)[as.integer(factor(paste(d$sp, d$g)))]
    list(d = d, phy = phy)
  }
  form <- y ~ 1 + (1 | sp__@site) + (1 | sp@g)
  # the optimizer stopped 0.8 log-likelihood units too low
  z <- small_residual_data(18)
  m <- qpglmm(form, z$d, cov_ranef = list(sp = z$phy))
  expect_lt(m$s2resid, 1e-4)
  expect_equal(m$logLik, -121.3527, tolerance = 1e-5) # (optim() with the dense likelihood)
  # the profiles went to ratios of the variances where the likelihood is
  # lost in rounding errors: missing limits, and "a larger log-likelihood"
  z <- small_residual_data(4)
  m <- qpglmm(form, z$d, cov_ranef = list(sp = z$phy))
  expect_lt(m$s2resid, 1e-4)
  expect_no_warning(ci <- confint(m))
  expect_true(all(is.finite(ci)))
  v <- m$s2n
  expect_true(all(ci[names(v), 1] < v & v < ci[names(v), 2]))
})
