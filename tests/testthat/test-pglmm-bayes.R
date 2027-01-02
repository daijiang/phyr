# pglmm(bayes = TRUE): the model given to INLA, its priors, and the methods of its fits

pglmm <- pglmm_no_prior_warning

test_that("the priors of the fixed effects do not shrink them, whatever the units of the covariates", {
  skip_if_no_inla()
  s <- sim_bayes_data()
  # a slope of 500000 per unit (covariate in small units), uncentered year
  set.seed(4)
  s$d$xs <- s$d$x / 1000
  s$d$yr <- 2000 + round(rnorm(nrow(s$d), 0, 10))
  s$d$y <- s$d$y + 500 * s$d$x + 0.1 * (s$d$yr - 2000)
  ml <- pglmm(y ~ xs + yr + (1 | sp__), data = s$d, cov_ranef = list(sp = s$phy))
  for (meth in c("precision", "flow")) {
    for (sparse in if (meth == "flow") TRUE else c(TRUE, FALSE)) {
      m <- fit_bayes(y ~ xs + yr + (1 | sp__), s, sparse = sparse, sparse_method = meth)
      expect_equal(unname(m$B), unname(ml$B[, 1]), tolerance = 0.02)
      expect_equal(m$inla.model$summary.fixed$sd, as.vector(ml$B.se), tolerance = 0.1)
    }
  }
  # the precisions: 0 for the intercept, scaled by sd(x) otherwise
  pr <- phyr:::pglmm_bayes_fixed_prec(cbind(`(Intercept)` = 1, x = c(-1, 1) * 1e-3), c(3, 4), "gaussian")
  expect_equal(pr, c(`(Intercept)` = 0, x = (sqrt(2) * 1e-3 / (100 * 0.5))^2))
  # (without an intercept, the root mean square of the response)
  pr <- phyr:::pglmm_bayes_fixed_prec(cbind(x = c(-1, 1) * 1e-3), c(3, 4), "gaussian")
  expect_equal(pr, c(x = (sqrt(2) * 1e-3 / (100 * sqrt(12.5)))^2))
  # priors given in bayes_options are kept
  m <- fit_bayes(y ~ xs + yr + (1 | sp__), s,
                 bayes_options = list(num.threads = "1:1", control.fixed = list(prec = 0.001)))
  # (not the intercept, as in INLA)
  # (INLA gets them for the scaled covariates)
  prec <- unlist(m$inla.model$.args$control.fixed$prec) / diag(m$inla.model$x.scaling$A)^2
  expect_equal(unname(prec), ifelse(names(coef(m)) == "(Intercept)", 0, 0.001))
  expect_lt(abs(m$B[2]), 1000)
})

test_that("columns of the data named as objects of the INLA model do not change the fit", {
  skip_slow()
  skip_if_no_inla()
  s <- sim_bayes_data()
  s2 <- s
  set.seed(5)
  for (nm in c("diagonal", "pcprior", "inla_effects", "inla_Cmat", "inla_weights", "inla_values",
               "inla_reps", "s2.init", "phyr_inla")) {
    s2$d[[nm]] <- rnorm(nrow(s2$d))
  }
  for (sparse in c(TRUE, FALSE)) {
    for (meth in if (sparse) c("precision", "flow") else "precision") {
      ref <- fit_bayes(y ~ x + (1 | sp__) + (x | sp), s, sparse = sparse, sparse_method = meth)
      m <- fit_bayes(y ~ x + (1 | sp__) + (x | sp), s2, sparse = sparse, sparse_method = meth)
      # (INLA's results differ slightly between runs on some platforms)
      expect_equal(m$s2r, ref$s2r, tolerance = 5e-2)
      expect_equal(m$B, ref$B, tolerance = 5e-3)
    }
  }
  # (INLA gets only the columns of X, under its own names: covariates named
  # as its objects are fitted as others)
  m <- fit_bayes(y ~ inla_effects + phyr_inla + (1 | sp__), s2)
  expect_named(m$B.se, c("(Intercept)", "inla_effects", "phyr_inla"))
})

test_that("bayes = TRUE: the priors of the fixed effects are used for all the columns of X", {
  skip_slow()
  skip_if_no_inla()
  s <- sim_bayes_data()
  set.seed(15)
  # a slope of 100 with a residual sd of 300: INLA's default prior (sd 31.6)
  # shrank the coefficients of poly() (columns named "1", "2" by INLA)
  s$d$y3 <- 100 * s$d$x + rnorm(nrow(s$d), 0, 300)
  s$d$`my x` <- s$d$x
  ml <- pglmm(y3 ~ poly(x, 2) + (1 | sp__), data = s$d, cov_ranef = list(sp = s$phy))
  for (sparse in c(TRUE, FALSE)) {
    m <- fit_bayes(y3 ~ poly(x, 2) + (1 | sp__), s, sparse = sparse)
    # (within a fifth of a standard error; the slope was shrunk to about 16)
    expect_true(all(abs(m$B - ml$B[, 1]) < 0.2 * ml$B.se[, 1]))
    expect_gt(m$B[2], 600)
    expect_equal(rownames(m$B.ci), colnames(ml$X))
    expect_equal(rownames(m$inla.model$summary.fixed), colnames(ml$X))
  }
  # non-syntactic names and pkg::fun() terms (INLA could not evaluate them)
  m1 <- fit_bayes(y3 ~ `my x` + (1 | sp__), s)
  m2 <- fit_bayes(y3 ~ x + (1 | sp__), s)
  # (the same model; on the CI runners, INLA gives estimates that differ by ~0.005
  # posterior sd between the two fits, even with one thread, so not compared exactly)
  expect_true(all(abs(c(m1$B) - c(m2$B)) < 0.02 * c(m2$B.se)))
  expect_named(m1$B.se, c("(Intercept)", "`my x`"))
  m3 <- fit_bayes(y3 ~ splines::ns(x, 2) + (1 | sp__), s)
  expect_length(m3$B, 3)
  # an offset, and simulate(full = TRUE) with the names of INLA
  s$d$off <- log(2)
  mo <- fit_bayes(y3 ~ x + offset(off) + (1 | sp__), s)
  expect_equal(unname(mo$B[1]), unname(m2$B[1]) - log(2), tolerance = 0.02)
  sim <- simulate(m2, nsim = 2, re.form = NA, full = TRUE, seed = 1)
  expect_equal(dim(sim), c(nrow(s$d), 2))
})

test_that("ML.init with sparse = FALSE gives the ML variances to their terms", {
  skip_if_no_inla()
  s <- sim_bayes_data(nsite = 6)
  set.seed(6)
  s$d$y <- s$d$y + rnorm(6, 0, 2)[as.integer(factor(s$d$site))]
  f <- y ~ x + (1 | sp__) + (1 | sp__@site) + (1 | site)
  ml <- pglmm(f, data = s$d, cov_ranef = list(sp = s$phy), sparse = FALSE, REML = TRUE)
  m <- fit_bayes(f, s, sparse = FALSE, ML.init = TRUE, REML = TRUE)
  ml.s2 <- c(ml$s2r, ml$s2n)[names(m$random.effects)]
  expect_false(anyNA(ml.s2))
  # (s2.init: the log precisions given to INLA, without the residual)
  expect_equal(unname(exp(-m$s2.init)), unname(pmax(ml.s2, 1e-4)), tolerance = 1e-6)
})

test_that("B.se and B.cov are the posterior standard deviations and covariance matrix", {
  skip_if_no_inla()
  s <- sim_bayes_data()
  for (meth in c("precision", "flow")) {
    m <- fit_bayes(y ~ x + (1 | sp__), s, sparse_method = meth)
    nm <- c("(Intercept)", "x")
    expect_equal(names(m$B.se), nm)
    expect_equal(unname(m$B.se), m$inla.model$summary.fixed$sd)
    V <- vcov(m)
    expect_equal(dimnames(V), list(nm, nm))
    expect_equal(sqrt(diag(V)), m$B.se)
    # the correlations of INLA
    expect_equal(unname(cov2cor(V)), unname(m$inla.model$misc$lincomb.derived.correlation.matrix),
                 tolerance = 1e-8)
    expect_equal(tidy(m)$std.error[1:2], unname(m$B.se))
  }
})

test_that("prior, marginal.summ and s2.init are checked before INLA runs", {
  skip_if_no_inla()
  s <- sim_bayes_data()
  # (errors before the fit: INLA is not called)
  expect_error(fit_bayes(y ~ x + (1 | sp__), s, prior = "pc.prior.aut"), "prior should be one of")
  expect_error(fit_bayes(y ~ x + (1 | sp__), s, marginal.summ = "medain"), "marginal.summ should be one of")
  for (sparse in c(TRUE, FALSE)) {
    # 1|sp, 1|sp__ and the residual
    expect_error(fit_bayes(y ~ x + (1 | sp__), s, s2.init = c(1, 1), sparse = sparse),
                 "one per random term \\(3: 1\\|sp, 1\\|sp__, residual\\); it has 2")
    m1 <- fit_bayes(y ~ x + (1 | sp__), s, s2.init = 0.5, sparse = sparse)
    m3 <- fit_bayes(y ~ x + (1 | sp__), s, s2.init = c(0.5, 0.5, 0.5), sparse = sparse)
    expect_equal(m1$s2.init, m3$s2.init)
    expect_equal(m1$s2r, m3$s2r, tolerance = 1e-2)
  }
  m <- fit_bayes(y ~ x + (1 | sp__), s, marginal.summ = "median")
  expect_equal(m$marginal.summ, "0.5quant")
})

test_that("the samples of the joint posterior follow the seed of R", {
  skip_slow()
  skip_if_no_inla()
  s <- sim_bayes_data()
  m <- fit_bayes(count ~ x + (1 | sp__), s, family = "poisson", sparse_method = "flow")
  for (rf in list(NULL, NA)) {
    y1 <- simulate(m, nsim = 3, full = TRUE, re.form = rf, seed = 11)
    y2 <- simulate(m, nsim = 3, full = TRUE, re.form = rf, seed = 11)
    expect_equal(y1, y2)
  }
  # ranef() of flow terms: their summaries other than the means come from samples
  set.seed(12)
  r1 <- ranef(m)
  set.seed(12)
  r2 <- ranef(m)
  expect_equal(r1, r2)
})

test_that("the credible intervals of the variances are labelled, and the summary prints zi once", {
  skip_if_no_inla()
  s <- sim_bayes_data()
  m <- fit_bayes(count ~ x + (1 | sp__), s, family = "zeroinflated.poisson")
  expect_equal(dimnames(m$s2r.ci), list(c("1|sp", "1|sp__"), c("0.025quant", "0.975quant")))
  expect_true(all(m$s2r.ci[, 1] < m$s2r.ci[, 2]))
  expect_true(m$zi.ci[1, 1] < m$zi.ci[1, 2])
  # (it was "zero-probability parameter for zero-inflated poisson_1")
  expect_identical(rownames(m$zi.ci), "zi")
  out <- capture.output(print(m))
  expect_equal(sum(grepl("^zi ", out)), 1)
  f <- fixef(m)
  expect_equal(names(f), c("Value", "Std.Error", "lower.CI", "upper.CI"))
  expect_equal(f$Std.Error, unname(m$B.se))
  m <- fit_bayes(y ~ x + (1 | sp__), s)
  expect_equal(dimnames(m$s2resid.ci), list("residual", c("0.025quant", "0.975quant")))
  expect_true(m$s2resid.ci[1, 1] < m$s2resid.ci[1, 2])
})

test_that("confint() of bayesian fits: credible intervals at any level", {
  skip_if_no_inla()
  s <- sim_bayes_data()
  for (fam in c("gaussian", "poisson")) {
    f <- if (fam == "gaussian") y ~ x + (1 | sp__) else count ~ x + (1 | sp__)
    m <- fit_bayes(f, s, family = fam)
    ci95 <- confint(m)
    # the same intervals from the marginals
    q95 <- phyr:::pglmm_bayes_ci(m, rownames(ci95)[1:2], rownames(ci95)[-(1:2)], 0.025)
    expect_equal(unname(q95), unname(ci95), tolerance = 1e-2)
    ci50 <- confint(m, level = 0.5)
    expect_equal(colnames(ci50), c("25 %", "75 %"))
    expect_true(all(ci50[, 1] > ci95[, 1] & ci50[, 2] < ci95[, 2]))
    expect_equal(rownames(ci50), rownames(ci95))
  }
})

test_that("the default prior of random slopes does not depend on the units of the covariate", {
  skip_if_no_inla()
  s <- sim_bayes_data()
  s$d$xs <- s$d$x / 1000
  for (sp in list(NULL, FALSE)) {
    m1 <- fit_bayes(y ~ x + (1 | sp) + (x | sp__), s, sparse = sp)
    m2 <- fit_bayes(y ~ xs + (1 | sp) + (xs | sp__), s, sparse = sp)
    # the bound of the prior of the slope is divided by the root mean square of x
    p1 <- vapply(m1$inla.model$all.hyper$random, function(z) z$hyper$theta$param[1], 1)
    p2 <- vapply(m2$inla.model$all.hyper$random, function(z) z$hyper$theta$param[1], 1)
    # (terms 1|sp, x|sp, x|sp__)
    expect_equal(p1[1], p2[1])
    expect_equal(p2[2:3], p1[2:3] * sqrt(mean(s$d$x^2)) / sqrt(mean(s$d$xs^2)))
    # the same fit: the variances of the slopes of xs are 1e6 times larger (with
    # the same prior as intercepts, they were shrunk onto zero); INLA's estimates of
    # such small variances differ by up to 2% on some computers
    expect_equal(unname(m2$s2r[2:3]) / 1e6, unname(m1$s2r[2:3]), tolerance = 5e-2)
    expect_equal(unname(m2$s2r[1]), unname(m1$s2r[1]), tolerance = 1e-2)
    expect_equal(unname(m2$B[2]) / 1000, unname(m1$B[2]), tolerance = 1e-3)
  }
})

test_that("simulate(re.form = NA) draws the fixed effects with their posterior correlations", {
  skip_slow()
  skip_if_no_inla()
  s <- sim_bayes_data()
  s$d$x10 <- s$d$x + 10 # (an uncentred covariate: correlation of -0.85 with the intercept)
  m <- fit_bayes(y ~ x10 + (1 | sp__), s)
  set.seed(2)
  B <- pglmm_bayes_draw_fixed(m, 20000)
  expect_equal(cov(t(B)), unname(m$B.cov), tolerance = 0.05)
  expect_equal(rowMeans(B), unname(m$B), tolerance = 0.01)
  # the variances of the simulated responses are those of the draws of the
  # joint posterior (they were twice as large)
  set.seed(1)
  a <- simulate(m, 2000, re.form = NA)
  b <- simulate(m, 2000, re.form = NA, full = TRUE)
  expect_equal(mean(apply(a, 1, var)), mean(apply(b, 1, var)), tolerance = 0.1)
})

test_that("bayes = TRUE: nested terms of slopes use the dense code by default", {
  skip_if_no_inla()
  s <- sim_bayes_data()
  # ("Nested random term for slope is not allowed yet" from the sparse code)
  m <- fit_bayes(y ~ x + (1 | sp__) + (x | sp__@site), s)
  expect_null(m$bayes_sparse)
  m0 <- fit_bayes(y ~ x + (1 | sp__) + (x | sp__@site), s, sparse = FALSE)
  expect_equal(m$B, m0$B, tolerance = 1e-3)
})

test_that("bayes = TRUE: B.init gives a warning, as INLA does not use it", {
  skip_if_no_inla()
  s <- sim_bayes_data()
  # (it was ignored without a word)
  expect_warning(fit_bayes(count ~ x + (1 | sp__), s, family = "poisson", B.init = c(0, 1)),
                 "B.init is not used with bayes = TRUE")
  # with ML.init = TRUE, it starts the fit by maximum likelihood
  expect_no_warning(fit_bayes(count ~ x + (1 | sp__), s, family = "poisson", B.init = c(0, 1),
                              ML.init = TRUE))
})

test_that("nested terms given to INLA as lists: their grouping variables are labeled as in the term", {
  skip_if_no_inla()
  # (1|sp@site__ had its sp and site labels swapped in ranef(), and
  # predict(newdata) did not find the levels)
  s <- sim_bayes_data(nsp = 10, nsite = 5)
  set.seed(16)
  sphy <- ape::rcoal(5, tip.label = paste0("s", 1:5))
  s$d$y2 <- s$d$y + rnorm(nrow(s$d))
  a <- quiet(pglmm(y2 ~ x + (1 | sp) + (1 | site__) + (1 | sp@site__), s$d,
                   cov_ranef = list(site = sphy), bayes = TRUE, sparse = FALSE,
                   bayes_nested_matrix_as_list = TRUE, bayes_options = list(num.threads = "1:1")))
  r <- ranef(a)[["1|sp@site__"]]
  expect_equal(names(r)[1:2], c("sp", "site"))
  expect_true(all(r$sp %in% s$d$sp) && all(r$site %in% s$d$site))
  nd <- s$d[1:4, ]
  expect_equal(unname(predict(a, newdata = nd)[, 1]), unname(fitted(a)[1:4]), tolerance = 0.02)
})

test_that("bayes = TRUE, sparse = FALSE: random slopes given as lists of 4 use their covariate", {
  # (the covariate x of list(x, sp, Vsp, site) was not given to INLA: an
  # intercept term, with a residual variance of 5.09 instead of 2.36)
  skip_if_no_inla()
  set.seed(3)
  nsp <- 8; nsite <- 6
  phy <- ape::rcoal(nsp, tip.label = paste0("s", 1:nsp))
  Vsp <- ape::vcv(phy); Vsp <- Vsp / max(Vsp)
  d <- expand.grid(sp = factor(paste0("s", 1:nsp)), site = factor(paste0("site", 1:nsite)))
  d$x <- rnorm(nrow(d), 0, 3)
  d$Y <- d$x * rnorm(nrow(d)) + rnorm(nrow(d), 0, 0.3)
  re <- list(slope = list(d$x, d$sp, Vsp, d$site))
  fd <- qpglmm(Y ~ 1, data = d, random.effects = re, bayes = TRUE, sparse = FALSE,
               calc.WAIC = FALSE, calc.DIC = FALSE)
  fs <- qpglmm(Y ~ 1, data = d, random.effects = re, bayes = TRUE, sparse = TRUE,
               calc.WAIC = FALSE, calc.DIC = FALSE)
  expect_equal(fd$s2resid, fs$s2resid, tolerance = 0.01)
  expect_equal(fd$s2n, fs$s2n, tolerance = 0.01)
  expect_match(deparse1(fd$inla.model$.args$formula), "phyr_inla$weights[[1]]", fixed = TRUE)
})

test_that("bayes = TRUE with a partly named random.effects list", {
  # (INLA failed: "invalid type (NULL) for variable 'inla_effects[[\"\"]]'")
  skip_if_no_inla()
  set.seed(1)
  phy <- ape::rcoal(6, tip.label = paste0("s", 1:6))
  d <- expand.grid(sp = factor(paste0("s", 1:6)), site = factor(paste0("site", 1:5)))
  d$Y <- rnorm(nrow(d))
  re <- list(a = list(1, d$sp, ape::vcv(phy)), list(1, d$site, diag(5)))
  for (sp in c(FALSE, TRUE)) {
    f <- qpglmm(Y ~ 1, data = d, random.effects = re, bayes = TRUE, sparse = sp,
                calc.WAIC = FALSE, calc.DIC = FALSE)
    expect_named(f$s2r, c("a", "2"))
  }
})

test_that("the bayesian variances summarise the posteriors of 1 / precision", {
  skip_slow()
  testthat::skip_on_cran()
  skip_if_no_inla()
  s <- sim_bayes_sparse_data()
  f <- y ~ x + (1 | sp__) + (1 | site)
  for (ms in c("mean", "mode", "median")) {
    m <- suppressWarnings(pglmm(f, s$d, cov_ranef = list(sp = s$phy), bayes = TRUE, sparse = TRUE,
                                prior = "pc.prior.auto", marginal.summ = ms))
    mg <- m$inla.model$marginals.hyperpar
    v <- vapply(mg, function(z) {
      switch(ms, mean = INLA::inla.emarginal(function(x) 1 / x, z),
             mode = INLA::inla.mmarginal(INLA::inla.tmarginal(function(x) 1 / x, z)),
             median = 1 / INLA::inla.qmarginal(0.5, z))
    }, 1)
    # (the residual variance is the first hyperparameter)
    expect_equal(unname(c(m$s2resid, m$s2r)), unname(v), tolerance = 0.02)
  }
  # the default prior of INLA: the variances it sets are named
  sb <- s
  sb$d$yb <- rbinom(nrow(sb$d), 1, 0.5)
  expect_warning(phyr::pglmm(yb ~ x + (1 | sp) + (1 | site), sb$d, family = "binomial", bayes = TRUE,
                       add.obs.re = FALSE, prior = "inla.default"),
                 "The posterior of the variance of .*1\\|sp.* is about its prior")
  # the default prior (pc.prior.auto): no such warning, and the variance is not
  # set near 1e-4 by the prior
  m <- phyr::pglmm(yb ~ x + (1 | sp) + (1 | site), sb$d, family = "binomial", bayes = TRUE,
                   add.obs.re = FALSE)
  expect_gt(m$s2r[["1|sp"]], 1e-3)
})

test_that("results of gaussian models do not depend on the units of the response", {
  skip_slow()
  skip_if_no_inla()
  s <- sim_bayes_data()
  s$d$off <- rnorm(nrow(s$d), sd = 0.2)
  fit <- function(k, ...) {
    dk <- s
    dk$d$y <- s$d$y * k
    dk$d$off <- s$d$off * k
    fit_bayes(y ~ x + offset(off) + (1 | sp__), dk, calc.DIC = TRUE, calc.WAIC = TRUE, ...)
  }
  n <- nrow(s$d)
  ref <- fit(1)
  draws <- function(m, ...) as.matrix(simulate(m, 100, seed = 1, ...))
  # (small units: the prior of INLA of the residual precision; large: its numerics)
  for (k in c(1e-4, 1e5)) {
    m <- fit(k)
    expect_equal(m$B / k, ref$B, tolerance = 5e-3)
    expect_equal(m$B.se / k, ref$B.se, tolerance = 5e-3)
    expect_equal(m$s2r / k^2, ref$s2r, tolerance = 2e-2)
    expect_equal(m$s2resid / k^2, ref$s2resid, tolerance = 5e-3)
    expect_equal(fitted(m) / k, fitted(ref), tolerance = 5e-3)
    expect_equal(ranef(m)[["1|sp__"]]$sd / k, ranef(ref)[["1|sp__"]]$sd, tolerance = 1e-2)
    # (the intercept has a flat prior)
    expect_equal(m$logLik + (n - 1) * log(k), ref$logLik, tolerance = 1e-3)
    expect_equal(m$DIC - 2 * n * log(k), ref$DIC, tolerance = 1e-3)
    expect_equal(m$WAIC - 2 * n * log(k), ref$WAIC, tolerance = 1e-3)
    ci <- as.matrix(confint(m, level = 0.9)) / c(k, k, k^2, k^2, k^2)
    expect_equal(ci, as.matrix(confint(ref, level = 0.9)), tolerance = 2e-2)
    # the draws of the joint posterior (the configurations of INLA)
    for (full in c(TRUE, FALSE)) expect_equal(sd(draws(m, full = full)) / k, sd(draws(ref, full = full)), tolerance = 2e-2)
    expect_equal(sd(draws(m, re.form = NA)) / k, sd(draws(ref, re.form = NA)), tolerance = 2e-2)
  }
  # priors given in the units of the response
  m1 <- fit(1, prior = "pc.prior", prior_mu = 0.5, prior_alpha = 0.05)
  m2 <- fit(1e4, prior = "pc.prior", prior_mu = 0.5e4, prior_alpha = 0.05)
  expect_equal(m2$s2r / 1e8, m1$s2r, tolerance = 2e-2)
  # (with the priors of bayes_options, INLA gets the response in its units)
  s$d$y <- s$d$y * 100
  expect_message(m3 <- fit_bayes(y ~ x + (1 | sp), s, bayes_options = list(
    num.threads = "1:1", control.fixed = list(prec = 1e-8, prec.intercept = 0))), "INLA in its units")
  expect_equal(m3$inla.model$.args$data$.pglmm_response, s$d$y - mean(s$d$y))
})

test_that("marginal.summ = \"median\" and \"mode\": all the estimates are those of INLA", {
  skip_if_no_inla()
  s <- sim_bayes_data()
  for (ms in c("median", "mode")) {
    column <- c(median = "0.5quant", mode = "mode")[[ms]]
    fit <- fit_bayes(y ~ x + (1 | sp) + (1 | site), s, marginal.summ = ms)
    expect_equal(as.vector(fit$B), fit$inla.model$summary.fixed[[column]], info = ms)
    estimates <- ranef(fit)[["1|sp"]]$estimate
    expect_length(estimates, 20)
    expect_equal(sort(estimates), sort(fit$inla.model$summary.random[[1]][[column]]), info = ms)
    # predictions of new data are sums of these estimates
    p <- predict(fit, newdata = s$d, type = "link", re.form = NA)
    expect_equal(as.vector(p), as.vector(fit$X %*% as.vector(fit$B)), info = ms)
    expect_output(print(summary(fit)), "x")
  }
})

test_that("df.residual() of bayes = TRUE counts the correlations, ranges and rho", {
  skip_if_no_rgeneric()
  skip_long_on_cran()
  set.seed(1)
  d <- data.frame(g = gl(15, 10), x = rnorm(150), year = rep(1:10, 15))
  d$y <- rnorm(15)[d$g] + rnorm(15, 0, 0.5)[d$g] * d$x + as.vector(arima.sim(list(ar = 0.7), 10))[d$year] + rnorm(150)
  f <- y ~ x + (1 + x | g) + (1 | year__)
  cr <- list(year = pglmm_ar1())
  ml <- qpglmm(f, d, cov_ranef = cr)
  m <- qpglmm(f, d, cov_ranef = cr, bayes = TRUE, bayes_options = list(num.threads = "1:1"))
  # (2 fixed effects, the variances of VarCorr(), a correlation and rho)
  expect_equal(df.residual(ml), 150 - 2 - nrow(VarCorr(ml)) - 2)
  expect_equal(df.residual(m), df.residual(ml))
})

test_that("bayes = TRUE: nested slopes have one value per combination with repeated observations", {
  skip_if_no_inla()
  skip_long_on_cran()
  set.seed(8)
  d <- expand.grid(sp = paste0("s", 1:8), site = paste0("p", 1:6), year = 1:3)
  d$x <- rnorm(144)
  d$both <- paste(d$sp, d$site)
  u <- rnorm(48, 0, 0.7)
  d$y <- u[match(d$both, unique(d$both))] * d$x + rnorm(144)
  fit <- function(f, ...) qpglmm(f, d, bayes = TRUE, ..., bayes_options = list(num.threads = "1:1"))
  ref <- fit(y ~ x + (x | both), sparse = FALSE)
  m <- fit(y ~ x + (x | sp@site))
  expect_equal(unname(m$s2n), unname(ref$s2r), tolerance = 1e-3)
  expect_equal(m$logLik, ref$logLik, tolerance = 1e-4)
  expect_equal(nrow(ranef(m)[[1]]), 48)
  # phylogenies without covariances: the same model (these stopped)
  star <- function(x) ape::compute.brlen(ape::stree(length(unique(x)), tip.label = as.character(unique(x))), 1)
  cr <- list(sp = star(d$sp), site = star(d$site))
  for (f in list(y ~ x + (x | sp__@site), y ~ x + (x | sp__:site), y ~ x + (x | sp@site__), y ~ x + (x | sp__@site__))) {
    m <- fit(f, cov_ranef = cr)
    expect_equal(unname(m$s2n), unname(ref$s2r), tolerance = 1e-3)
    expect_equal(m$logLik, ref$logLik, tolerance = 1e-4)
    r <- ranef(m)[[1]]
    i <- match(paste(r$sp, r$site), ranef(ref)[[1]]$both)
    expect_equal(r$estimate, ranef(ref)[[1]]$estimate[i], tolerance = 1e-2)
    expect_equal(unname(predict(m, newdata = d[1:10, ])[, 1]), unname(predict(ref, newdata = d[1:10, ])[, 1]), tolerance = 1e-2)
  }
  m <- fit(y ~ x + (1 | sp__@site__), cov_ranef = cr, sparse = FALSE)
  expect_equal(unname(m$s2n), unname(fit(y ~ x + (1 | both), sparse = FALSE)$s2r), tolerance = 1e-2)
})

test_that("bayes_options$control.fixed: the priors of the fixed effects by name, as INLA", {
  X <- cbind(`(Intercept)` = 1, x = rnorm(5), `poly(z, 2)1` = rnorm(5))
  prior <- function(...) {
    cf <- pglmm_bayes_control_fixed(list(...), X, c(0, 0.1, 0.2))
    expect_identical(names(cf$prec), paste0("inla_X", 1:3))
    list(mean = unlist(cf$mean, use.names = FALSE), prec = unlist(cf$prec, use.names = FALSE))
  }
  expect_equal(prior(), list(mean = 0, prec = c(0, 0.1, 0.2)))
  # one value: all but the intercept
  expect_equal(prior(prec = 2, mean = 1), list(mean = c(0, 1, 1), prec = c(0, 2, 2)))
  expect_equal(prior(prec.intercept = 3, mean.intercept = 4), list(mean = c(4, 0, 0), prec = c(3, 0.1, 0.2)))
  expect_equal(prior(prec = list(x = 5))$prec, c(0, 5, 0.2))
  expect_equal(prior(prec = list(`poly(z, 2)1` = 5, default = 7))$prec, c(0, 7, 5))
  expect_equal(prior(prec = list(inla_X2 = 5))$prec, c(0, 5, 0.2))
  expect_error(prior(prec = list(w = 5)), "not w")
  expect_error(prior(prec = 1:3), "one number")

  skip_if_no_inla()
  set.seed(9)
  d <- data.frame(g = gl(20, 6), x = rnorm(120), z = rnorm(120))
  d$y <- 3 + d$x + rnorm(20)[d$g] + rnorm(120)
  cf <- list(mean = list(x = 2, default = 0), prec = list(x = 100, default = 20), mean.intercept = 2, prec.intercept = 50)
  m <- qpglmm(y ~ x + z + (1 | g), d, bayes = TRUE, prior = "inla.default",
              bayes_options = list(control.fixed = cf, num.threads = "1:1"))
  ref <- INLA::inla(y ~ x + z + f(g, model = "iid"), data = d, control.fixed = cf, num.threads = "1:1")
  expect_equal(unname(coef(m)), ref$summary.fixed$mean, tolerance = 0.01)
  expect_equal(as.vector(m$B.se), ref$summary.fixed$sd, tolerance = 0.02)
})

test_that("bayes = TRUE: differences of marginal likelihoods do not depend on the units of the response", {
  skip_if_no_inla()
  skip_long_on_cran()
  set.seed(10)
  d <- data.frame(g = gl(20, 6), x = rnorm(120))
  d$y0 <- 0.35 * d$x + rnorm(20, 0, 0.3)[d$g] + rnorm(120)
  # (the residual sd of the two models on both sides of a limit between two scales of the response given to INLA)
  limit <- sqrt(10) / sqrt(sigma(lm(y0 ~ x, d)) * sigma(lm(y0 ~ 1, d)))
  logLik.of <- function(f, k, ..., options = NULL) {
    d$y <- d$y0 * k
    qpglmm(f, d, bayes = TRUE, bayes_options = c(list(num.threads = "1:1"), options), ...)$logLik
  }
  for (prior in c("pc.prior.auto", "inla.default")) {
    ll <- vapply(c(1, limit), function(k) c(logLik.of(y ~ x + (1 | g), k, prior = prior), logLik.of(y ~ 1 + (1 | g), k, prior = prior)), c(0, 0))
    expect_lt(abs(diff(ll[1, ] - ll[2, ])), 0.1)
    # (and the log-likelihood follows the units, here by a power of ten; flat prior of the intercept)
    expect_lt(abs(logLik.of(y ~ x + (1 | g), 1000, prior = prior) + 119 * log(1000) - ll[1, 1]), 0.1)
  }
  # (nor on giving the default priors of the fixed effects, whose models are given to INLA in the units of the response)
  y <- d$y0 * 50
  prec <- unname(pglmm_bayes_fixed_prec(cbind("(Intercept)" = 1, x = d$x), y, "gaussian")[2])
  expect_lt(abs(logLik.of(y ~ x + (1 | g), 50, options = list(control.fixed = list(prec = prec))) -
                  logLik.of(y ~ x + (1 | g), 50)), 0.1)
})

test_that("bayes_options$diagonal hardly changes the fit", {
  skip_if_no_inla()
  skip_long_on_cran()
  set.seed(11)
  phy <- ape::rcoal(40)
  # (short branches, the precisions of the rates of sparse_method = "flow")
  d <- expand.grid(sp = phy$tip.label, r = 1:4)
  C <- ape::vcv(phy) / mean(diag(ape::vcv(phy)))
  d$y <- drop(t(chol(C)) %*% rnorm(40))[match(d$sp, rownames(C))] + rnorm(160)
  fit <- function(diagonal, ...) {
    qpglmm(y ~ 1 + (1 | sp__), d, cov_ranef = list(sp = phy), bayes = TRUE,
           bayes_options = c(list(num.threads = "1:1"), if (diagonal > 0) list(diagonal = diagonal)), ...)
  }
  for (args in list(list(sparse_method = "flow"), list(sparse_method = "precision"), list(sparse = FALSE))) {
    a <- do.call(fit, c(0, args))
    b <- do.call(fit, c(1e-4, args))
    # (the integration of INLA has one of two results, 0.024 apart, which depends on the computer: the errors
    # with "flow" were 0.4, and 10% of the variance)
    expect_lt(abs(b$logLik - a$logLik), 0.1)
    expect_equal(b$s2r, a$s2r, tolerance = 0.03)
  }
})
