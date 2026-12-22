# pglmm(bayes = TRUE): the model given to INLA, and the methods of its fits

sim_bayes_data <- function(nsp = 20, nsite = 4, seed = 3) {
  set.seed(seed)
  phy <- ape::rcoal(nsp)
  phy$tip.label <- paste0("sp", seq_len(nsp))
  d <- expand.grid(sp = phy$tip.label, site = paste0("s", seq_len(nsite)), stringsAsFactors = FALSE)
  V <- ape::vcv(phy)
  V <- V / max(V)
  i.sp <- match(d$sp, phy$tip.label)
  d$x <- rnorm(nrow(d))
  eta <- -0.3 + 0.6 * d$x + as.vector(t(chol(V)) %*% rnorm(nsp))[i.sp] + rnorm(nsp, 0, 0.5)[i.sp]
  d$n <- 6
  d$succ <- rbinom(nrow(d), d$n, plogis(eta))
  d$fail <- d$n - d$succ
  d$yb <- rbinom(nrow(d), 1, plogis(eta))
  d$y <- eta + rnorm(nrow(d))
  d$count <- rpois(nrow(d), exp(0.5 + 0.5 * eta))
  list(d = d, phy = phy)
}

# fits with one thread (fits of the same model can still differ by about 1e-3
# between runs, depending on the load of the machine)
fit_bayes <- function(formula, s, ..., bayes_options = list(num.threads = "1:1")) {
  pglmm(formula, data = s$d, cov_ranef = list(sp = s$phy), bayes = TRUE,
        bayes_options = bayes_options, ...)
}

test_that("binomial responses given as expressions, factors or logicals are those of glm()", {
  skip_slow()
  skip_if_no_inla()
  s <- sim_bayes_data()
  ref <- fit_bayes(cbind(succ, fail) ~ x + (1 | sp__), s, family = "binomial")
  # the numbers of successes are the evaluated first column of cbind()
  m <- fit_bayes(cbind(n - fail, fail) ~ x + (1 | sp__), s, family = "binomial")
  expect_equal(m$B, ref$B, tolerance = 1e-3)
  expect_equal(m$s2r, ref$s2r, tolerance = 1e-2)
  expect_equal(as.vector(m$Y), s$d$succ)
  expect_equal(unname(m$size), s$d$n)
  # the fitted model keeps its data as given
  expect_false(".pglmm_response" %in% names(m$data))

  ref <- fit_bayes(yb ~ x + (1 | sp__), s, family = "binomial")
  s$d$yf <- factor(ifelse(s$d$yb == 1, "present", "absent"))
  s$d$yl <- s$d$yb == 1
  for (sparse in c(TRUE, FALSE)) {
    mf <- fit_bayes(yf ~ x + (1 | sp__), s, family = "binomial", sparse = sparse)
    ml <- fit_bayes(yl ~ x + (1 | sp__), s, family = "binomial", sparse = sparse)
    expect_equal(as.vector(mf$Y), s$d$yb)
    expect_equal(mf$B, ref$B, tolerance = 1e-3)
    expect_equal(ml$B, mf$B, tolerance = 1e-3)
  }
  # transformed gaussian responses
  s$d$ey <- exp(s$d$y)
  ref <- fit_bayes(y ~ x + (1 | sp__), s)
  m <- fit_bayes(log(ey) ~ x + (1 | sp__), s)
  expect_equal(m$B, ref$B, tolerance = 1e-3)
})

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
  expect_equal(pr, c(`(Intercept)` = 0, x = (sqrt(2) * 1e-3 / (100 * sqrt(12.5)))^2))
  # priors given in bayes_options are kept
  m <- fit_bayes(y ~ xs + yr + (1 | sp__), s,
                 bayes_options = list(num.threads = "1:1", control.fixed = list(prec = 0.001)))
  expect_equal(m$inla.model$.args$control.fixed$prec, 0.001)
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
      expect_equal(m$s2r, ref$s2r, tolerance = 1e-2)
      expect_equal(m$B, ref$B, tolerance = 1e-3)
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
  ml <- pglmm(f, data = s$d, cov_ranef = list(sp = s$phy), sparse = FALSE, reltol = 1e-6)
  m <- fit_bayes(f, s, sparse = FALSE, ML.init = TRUE)
  ml.s2 <- c(ml$s2r, ml$s2n)[names(m$random.effects)]
  expect_false(anyNA(ml.s2))
  # (s2.init: the log precisions given to INLA, without the residual)
  expect_equal(unname(exp(-m$s2.init)), unname(pmax(ml.s2, 1e-4)), tolerance = 1e-6)
})

test_that("the variational Bayes correction of INLA is the same for the dense and sparse terms", {
  skip_if_no_inla()
  # 20 species (terms with at most 30 levels, whose means INLA corrects) and
  # 40 (not corrected), binary data
  for (nsp in c(20, 40)) {
    s <- sim_bayes_data(nsp = nsp, nsite = 5, seed = 8)
    f <- yb ~ x + (1 | sp__) + (1 | site)
    d <- fit_bayes(f, s, family = "binomial", sparse = FALSE)
    m <- fit_bayes(f, s, family = "binomial")
    expect_equal(m$B, d$B, tolerance = 1e-3)
    expect_equal(m$mu, d$mu, tolerance = 1e-3)
    rd <- ranef(d)
    rm <- ranef(m)
    # within 0.01 posterior standard deviations: the INLA of oldrel gives
    # differences of up to 4e-4 (2e-3 relative to the means)
    for (nm in names(rd)) {
      expect_true(all(abs(rm[[nm]]$estimate - rd[[nm]]$estimate) < 0.01 * rd[[nm]]$sd))
    }
    expect_true(any(grepl("vb.correct = phyr_inla$vb", deparse(m$inla.model$.args$formula), fixed = TRUE)))
  }
  expect_equal(phyr:::pglmm_inla_vb_limit(list(control.inla = list(control.vb = list(f.enable.limit = c(5, 1, 2, 3))))), 5)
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

test_that("simulate() works for unnamed random.effects, fits without marginals and flow fits", {
  skip_slow()
  skip_if_no_inla()
  s <- sim_bayes_data()
  n <- nrow(s$d)
  # random.effects without names, dense code
  V <- ape::vcv(s$phy)
  V <- V / mean(diag(V))
  sp <- factor(s$d$sp, levels = rownames(V))
  re <- list(list(1, sp, diag(nlevels(sp))), list(1, sp, V))
  m <- pglmm(y ~ x, data = s$d, random.effects = re, bayes = TRUE, sparse = FALSE,
             bayes_options = list(num.threads = "1:1"))
  set.seed(1)
  y <- simulate(m, nsim = 2000, re.form = NA)
  expect_equal(dim(y), c(n, 2000))
  # the variance of the simulations: the variances of the terms, the residual
  # one and that of the fixed effects
  vt <- sum(m$s2r) + m$s2resid + mean(rowSums((m$X %*% m$B.cov) * m$X))
  expect_equal(mean(apply(y, 1, var)), unname(vt), tolerance = 0.1)

  # without the marginals of the fitted values: from the joint posterior
  m <- fit_bayes(count ~ x + (1 | sp__), s, family = "poisson", return.fitted.marginals = FALSE)
  set.seed(2)
  expect_equal(dim(simulate(m, nsim = 3)), c(n, 3))
  m <- fit_bayes(count ~ x + (1 | sp__), s, family = "poisson", return.fitted.marginals = FALSE,
                 posterior.sample = FALSE)
  expect_error(simulate(m, nsim = 3), "needs the marginals of the fitted values")
  expect_error(simulate(m, nsim = 3, re.form = NA, full = TRUE), "needs the posterior samples")

  # flow: the same simulations as with the precision matrices
  mp <- fit_bayes(count ~ x + (1 | sp__), s, family = "poisson")
  mf <- fit_bayes(count ~ x + (1 | sp__), s, family = "poisson", sparse_method = "flow")
  for (full in c(FALSE, TRUE)) {
    for (rf in list(NULL, NA)) {
      set.seed(3)
      yp <- simulate(mp, nsim = 500, re.form = rf, full = full)
      set.seed(3)
      yf <- simulate(mf, nsim = 500, re.form = rf, full = full)
      expect_equal(dim(yf), c(n, 500))
      expect_equal(rowMeans(yf), rowMeans(yp), tolerance = 0.15)
    }
  }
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

test_that("predict(newdata) of flow fits uses the posterior means, without samples", {
  skip_slow()
  skip_if_no_inla()
  s <- sim_bayes_data()
  f <- y ~ x + (1 | sp__) + (1 | sp__@site)
  mf <- fit_bayes(f, s, sparse_method = "flow")
  mp <- fit_bayes(f, s)
  nd <- s$d[1:10, ]
  expect_equal(predict(mf, newdata = nd), predict(mp, newdata = nd), tolerance = 1e-2)
  re <- phyr:::pglmm_ranef_bayes_sparse(mf, estimates.only = TRUE)
  r <- ranef(mf)
  for (k in names(r)) {
    expect_equal(re[[k]]$estimate, r[[k]]$estimate)
  }
  expect_true(all(is.na(re[["1|sp__"]]$sd)))
  expect_false(anyNA(r[["1|sp__"]]$sd))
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

test_that("H, the prior of weighted gaussian models, and simulate() with weights", {
  skip_if_no_inla()
  s <- sim_bayes_data()
  # H: the response minus the fitted values, as proportions for binomial data
  m <- fit_bayes(cbind(succ, fail) ~ x + (1 | sp__), s, family = "binomial")
  expect_equal(as.vector(m$H), s$d$succ / s$d$n - as.vector(m$mu[, 1]))
  # pc.prior.auto of weighted gaussian models: from the weighted linear model
  set.seed(9)
  s$d$w <- runif(nrow(s$d), 0.5, 2)
  m <- fit_bayes(y ~ x + (1 | sp__), s, weights = s$d$w)
  param <- m$inla.model$all.hyper$random[[1]]$hyper$theta$param
  expect_equal(as.vector(param[1]), 3 * stats::sigma(lm(y ~ x, data = s$d, weights = w)))
  # weights of poisson models: not used by simulate(), as with bayes = FALSE
  m <- fit_bayes(count ~ x + (1 | sp__), s, family = "poisson", weights = s$d$w)
  expect_warning(simulate(m, nsim = 2), "ignoring prior weights")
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
    # the same prior as intercepts, they were shrunk onto zero)
    expect_equal(unname(m2$s2r[2:3]) / 1e6, unname(m1$s2r[2:3]), tolerance = 2e-2)
    expect_equal(unname(m2$s2r[1]), unname(m1$s2r[1]), tolerance = 1e-2)
    expect_equal(unname(m2$B[2]) / 1000, unname(m1$B[2]), tolerance = 1e-3)
  }
})

test_that("H of zero-inflated models is the response minus the fitted values", {
  skip_if_no_inla()
  s <- sim_bayes_data()
  set.seed(1)
  s$d$zi <- ifelse(runif(nrow(s$d)) < 0.4, 0, s$d$count)
  m <- fit_bayes(zi ~ x + (1 | sp__), s, family = "zeroinflated.poisson")
  expect_equal(as.vector(m$H), s$d$zi - as.vector(fitted(m)))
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

test_that("plot_bayes() works when a random term has the name of a fixed effect", {
  skip_if_no_inla()
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("ggridges")
  skip_if_not_installed("dplyr")
  skip_if_not_installed("tidyr")
  s <- sim_bayes_data()
  V <- ape::vcv(s$phy)
  V <- V / max(V)
  sp <- factor(s$d$sp, levels = s$phy$tip.label)
  re <- list(sp = list(1, sp = sp, covar = V), x = list(s$d$x, sp = sp, covar = diag(20)))
  m <- pglmm(y ~ x, data = s$d, random.effects = re, bayes = TRUE,
             bayes_options = list(num.threads = "1:1"))
  for (so in c(TRUE, FALSE)) {
    # (it failed with sort = TRUE, and gave twice the samples of x with sort = FALSE)
    p <- expect_silent(plot_bayes(m, sort = so, n_samp = 500))
    expect_true(all(table(p$data$key) == 500))
    b <- ggplot2::ggplot_build(p)
    labs <- lapply(b$layout$panel_params, function(pp) as.vector(pp$y$get_labels()))
    expect_setequal(labs[[1]], c("sp", "x", "residual"))
    expect_setequal(labs[[2]], c("(Intercept)", "x"))
  }
})

test_that("df.residual() counts the dispersion of negative binomial and zero-inflated models", {
  skip_if_no_inla()
  s <- sim_bayes_data()
  set.seed(1)
  s$d$zi <- ifelse(runif(nrow(s$d)) < 0.4, 0, s$d$count)
  for (f in list(c("count", "nbinomial"), c("zi", "zeroinflated.nbinomial"))) {
    fm <- as.formula(paste(f[1], "~ x + (1 | sp__)"))
    b <- fit_bayes(fm, s, family = f[2])
    ml <- suppressWarnings(pglmm(fm, data = s$d, cov_ranef = list(sp = s$phy), family = f[2]))
    # (as with bayes = FALSE: they were left out)
    expect_equal(df.residual(b), df.residual(ml))
    expect_equal(df.residual(b), nrow(s$d) - 2 - 2 - (f[2] == "zeroinflated.nbinomial") - 1)
  }
})

test_that("zero-inflated fits store the family given, and unnamed random.effects lists are labelled", {
  skip_if_no_inla()
  s <- sim_bayes_data()
  set.seed(1)
  s$d$zi <- ifelse(runif(nrow(s$d)) < 0.4, 0, s$d$count)
  # the name of the family, as with bayes = FALSE (it was INLA's, zeroinflatedpoisson1)
  m <- fit_bayes(zi ~ x + (1 | sp__), s, family = "zeroinflated.poisson")
  expect_identical(m$family, "zeroinflated.poisson")
  expect_identical(family(m)$family, "zeroinflated.poisson")
  # (the title said "zero-inflated poisson data with zero inflation")
  expect_identical(pglmm_bayes_title(m),
                   "Generalized linear mixed model for zero-inflated poisson data fit by Bayesian INLA")
  m <- fit_bayes(cbind(succ, fail) ~ x + (1 | sp__), s, family = "zeroinflated.binomial")
  expect_identical(m$family, "zeroinflated.binomial")
  expect_equal(as.vector(m$H), s$d$succ / s$d$n - as.vector(fitted(m)))
  expect_equal(dim(simulate(m, nsim = 2)), c(nrow(s$d), 2L))
  # unnamed random.effects lists: the terms are named as by VarCorr() (they
  # had no names, and plot_bayes() labelled them 1, 2)
  V <- ape::vcv(s$phy)
  V <- V / max(V)
  sp <- factor(s$d$sp, levels = s$phy$tip.label)
  re <- list(list(1, sp = sp, covar = V), list(1, sp = sp, covar = diag(20)))
  m <- pglmm(y ~ x, data = s$d, random.effects = re, bayes = TRUE, sparse = FALSE,
             bayes_options = list(num.threads = "1:1"))
  expect_identical(names(m$ss), c("non-nested 1", "non-nested 2", "residual"))
  expect_identical(names(m$ss), rownames(VarCorr(m)))
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("ggridges")
  skip_if_not_installed("dplyr")
  skip_if_not_installed("tidyr")
  expect_setequal(unique(plot_bayes(m, n_samp = 100)$data$var),
                  c("non-nested 1", "non-nested 2", "residual", "(Intercept)", "x"))
})

test_that("Gamma, beta and beta-binomial models give the estimates of bayes = FALSE", {
  skip_slow()
  skip_if_no_inla()
  set.seed(5)
  nsp <- 30
  phy <- ape::rcoal(nsp)
  phy$tip.label <- paste0("sp", seq_len(nsp))
  d <- expand.grid(sp = phy$tip.label, site = paste0("s", 1:6), stringsAsFactors = FALSE)
  V <- ape::vcv(phy)
  V <- V / max(V)
  i <- match(d$sp, phy$tip.label)
  d$x <- rnorm(nrow(d))
  eta <- 0.2 + 0.5 * d$x + as.vector(t(chol(V)) %*% rnorm(nsp, 0, 0.7))[i]
  d$yg <- rgamma(nrow(d), shape = 3, rate = 3 / exp(eta))
  mu <- plogis(eta)
  d$yb <- rbeta(nrow(d), mu * 8, (1 - mu) * 8)
  d$n <- sample(5:15, nrow(d), replace = TRUE)
  d$s <- rbinom(nrow(d), d$n, rbeta(nrow(d), mu * 4, (1 - mu) * 4))
  d$f <- d$n - d$s
  d$w <- runif(nrow(d), 0.5, 2)
  fm <- list(Gamma = yg ~ x + (1 | sp__), beta = yb ~ x + (1 | sp__),
             betabinomial = cbind(s, f) ~ x + (1 | sp__))
  for (fam in names(fm)) {
    ml <- suppressMessages(pglmm(fm[[fam]], data = d, cov_ranef = list(sp = phy), family = fam, REML = FALSE))
    b <- fit_bayes(fm[[fam]], list(d = d, phy = phy), family = fam)
    dn <- pglmm_family_spec(fam)$disp$name
    expect_identical(b$family, fam)
    expect_equal(unname(b$B), unname(ml$B[, 1]), tolerance = 0.05)
    expect_equal(b[[dn]], ml[[dn]], tolerance = 0.05)
    ci <- b[[paste0(dn, ".ci")]]
    expect_true(ci[1, 1] < b[[dn]] && b[[dn]] < ci[1, 2])
    expect_equal(df.residual(b), df.residual(ml))
    expect_equal(dim(simulate(b, nsim = 2)), c(nrow(d), 2L))
    expect_output(print(b), pglmm_family_spec(fam)$disp$label, fixed = TRUE)
    # weights: as with bayes = FALSE (numbers of trials of the proportions of
    # beta-binomial models, weights of the log-likelihood of the others)
    if (fam == "betabinomial") {
      d$p <- d$s / d$n
      bw <- fit_bayes(p ~ x + (1 | sp__), list(d = d, phy = phy), family = fam, weights = d$n)
      expect_equal(bw$B, b$B, tolerance = 1e-3)
      expect_equal(bw$phi, b$phi, tolerance = 1e-2)
    } else {
      mlw <- suppressMessages(pglmm(fm[[fam]], data = d, cov_ranef = list(sp = phy), family = fam,
                                    REML = FALSE, weights = w))
      bw <- fit_bayes(fm[[fam]], list(d = d, phy = phy), family = fam, weights = d$w)
      expect_equal(unname(bw$B), unname(mlw$B[, 1]), tolerance = 0.05)
      expect_equal(bw[[dn]], mlw[[dn]], tolerance = 0.05)
      expect_false(isTRUE(all.equal(bw$B, b$B, tolerance = 1e-3)))
    }
  }
})

test_that("binomial models with the probit and cloglog links", {
  skip_if_no_inla()
  s <- sim_bayes_data(nsp = 30, nsite = 6)
  for (lk in c("probit", "cloglog")) {
    b <- fit_bayes(yb ~ x + (1 | sp__), s, family = binomial(link = lk))
    ml <- suppressMessages(pglmm(yb ~ x + (1 | sp__), data = s$d, cov_ranef = list(sp = s$phy),
                                 family = binomial(link = lk), REML = FALSE))
    # (they were an error)
    expect_identical(attr(b$family, "link"), lk)
    expect_identical(family(b)$link, lk)
    # INLA fitted the model with the link: the medians of its fitted values are
    # the inverse link of those of its linear predictor
    lp <- b$inla.model$summary.linear.predictor[["0.5quant"]][seq_len(nrow(s$d))]
    expect_equal(b$inla.model$summary.fitted.values[["0.5quant"]][seq_len(nrow(s$d))],
                 binomial(link = lk)$linkinv(lp), tolerance = 1e-3)
    expect_equal(unname(b$B), unname(ml$B[, 1]), tolerance = 0.15)
    expect_output(print(b), paste0("binomial (", lk, " link) data"), fixed = TRUE)
    expect_equal(dim(simulate(b, nsim = 2)), c(nrow(s$d), 2L))
  }
})

test_that("ML.init and weights for the families other than gaussian, binomial and poisson", {
  skip_slow()
  skip_if_no_inla()
  s <- sim_bayes_data(nsp = 30, nsite = 6)
  set.seed(2)
  s$d$zi <- ifelse(runif(nrow(s$d)) < 0.3, 0, s$d$count)
  s$d$w <- runif(nrow(s$d), 0.5, 2)
  for (sp in list(NULL, FALSE)) {
    b0 <- fit_bayes(cbind(succ, fail) ~ x + (1 | sp__), s, family = "betabinomial", sparse = sp)
    # (it was not available: a warning, and the default initial values)
    b1 <- expect_silent(fit_bayes(cbind(succ, fail) ~ x + (1 | sp__), s, family = "betabinomial",
                                  sparse = sp, ML.init = TRUE))
    ml <- suppressMessages(pglmm(cbind(succ, fail) ~ x + (1 | sp__), data = s$d, family = "betabinomial",
                                 cov_ranef = list(sp = s$phy)))
    # the initial values are the variances of the maximum likelihood fit
    expect_equal(exp(-b1$s2.init), unname(pmax(ml$s2r, 1e-4)), tolerance = 1e-6)
    expect_equal(b1$B, b0$B, tolerance = 1e-2)
  }
  # (zero-inflated binomial models also have a maximum likelihood fit)
  zb <- expect_silent(fit_bayes(cbind(succ, fail) ~ x + (1 | sp__), s, family = "zeroinflated.binomial",
                                ML.init = TRUE))
  mlz <- suppressMessages(pglmm(cbind(succ, fail) ~ x + (1 | sp__), data = s$d, cov_ranef = list(sp = s$phy),
                                family = "zeroinflated.binomial"))
  expect_equal(exp(-zb$s2.init), unname(pmax(mlz$s2r, 1e-4)), tolerance = 1e-6)
  # weights of zero-inflated models (they were an error): as with bayes = FALSE
  ml <- suppressMessages(pglmm(zi ~ x + (1 | sp__), data = s$d, cov_ranef = list(sp = s$phy),
                               family = "zeroinflated.poisson", REML = FALSE, weights = w))
  bw <- fit_bayes(zi ~ x + (1 | sp__), s, family = "zeroinflated.poisson", weights = s$d$w)
  expect_equal(unname(bw$B), unname(ml$B[, 1]), tolerance = 0.15)
  expect_equal(bw$zi, ml$zi, tolerance = 0.1)
  s$d$p <- s$d$succ / s$d$n
  z1 <- fit_bayes(cbind(succ, fail) ~ x + (1 | sp__), s, family = "zeroinflated.binomial")
  z2 <- fit_bayes(p ~ x + (1 | sp__), s, family = "zeroinflated.binomial", weights = s$d$n)
  expect_equal(z2$B, z1$B, tolerance = 1e-3)
  expect_equal(z2$zi, z1$zi, tolerance = 1e-2)
})

test_that("bayes = TRUE: likelihood hyperparameters fixed in bayes_options, non-integer counts, names of B", {
  skip_if_no_inla()
  s <- sim_bayes_data()
  # (the hyperparameters were read by position: VarCorr() was all NA, and the
  # zero inflation of a zero-inflated model a precision of a random term)
  fix <- list(num.threads = "1:1",
              control.family = list(hyper = list(prec = list(initial = log(2), fixed = TRUE))))
  expect_error(fit_bayes(y ~ x + (1 | sp__), s, bayes_options = fix), "do not fix them")
  fixz <- list(num.threads = "1:1",
               control.family = list(hyper = list(prob = list(initial = -1, fixed = TRUE))))
  expect_error(fit_bayes(count ~ x + (1 | sp__), s, family = "zeroinflated.poisson", bayes_options = fixz),
               "do not fix them")
  # non-integer counts (INLA crashed)
  s$d$cnt2 <- s$d$count + 0.5
  expect_error(fit_bayes(cnt2 ~ x + (1 | sp__), s, family = "poisson"), "needs counts")
  # the fixed effects are named, as with bayes = FALSE
  m <- fit_bayes(y ~ x + (1 | sp__), s)
  expect_named(m$B, c("(Intercept)", "x"))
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

# ---- sparse precision and phylogenetic flow ----

# pglmm(bayes = TRUE, sparse = TRUE): sparse precision and phylogenetic flow

# The fits of this file use the default priors of INLA, with which several
# variances of the small simulated data sets are set by the prior: pglmm()
# without that warning (it is tested at the end of the file, with phyr::pglmm())
pglmm <- function(...) {
  withCallingHandlers(phyr::pglmm(...), warning = function(w) {
    if (grepl("is about its prior", conditionMessage(w))) invokeRestart("muffleWarning")
  })
}

sim_bayes_sparse_data <- function(nsp = 25, nsite = 6) {
  set.seed(7)
  phy <- ape::rcoal(nsp)
  phy$tip.label <- paste0("sp", seq_len(nsp))
  phy_site <- ape::rcoal(nsite)
  phy_site$tip.label <- paste0("s", seq_len(nsite))
  d <- expand.grid(sp = phy$tip.label, site = phy_site$tip.label, stringsAsFactors = FALSE)
  V <- ape::vcv(phy)
  V <- V / max(V)
  d$x <- rnorm(nrow(d))
  i.sp <- match(d$sp, phy$tip.label)
  d$y <- 1 + 0.5 * d$x + as.vector(t(chol(V)) %*% rnorm(nsp))[i.sp] * 1.5 +
    rnorm(nsp, 0, 0.7)[i.sp] + rnorm(nsite)[match(d$site, phy_site$tip.label)] + rnorm(nrow(d))
  d$yb <- rbinom(nrow(d), 1, plogis(d$y - 1))
  list(d = d[sample(nrow(d), round(0.8 * nrow(d))), ], phy = phy, phy_site = phy_site)
}

test_that("phylogenetic flow with rate variances 1 / branch length gives the standardized vcv", {
  set.seed(1)
  trees <- list(ape::rtree(30), ape::rcoal(25), ape::di2multi(ape::rtree(40), tol = 0.3))
  for (tr in trees) {
    for (std in c("diag", "det", "none")) {
      pp <- phyr:::phylo_precision(tr, standardize = std)
      Fm <- phyr:::phylo_flow(pp)
      n <- ape::Ntip(tr)
      # F diag(1 / l) F' is the covariance matrix of the tips of Q
      S <- as.matrix(Fm %*% Matrix::Diagonal(x = 1 / pp$edge.len) %*% Matrix::t(Fm))
      Vq <- solve(as.matrix(pp$Q))[seq_len(n), seq_len(n)]
      expect_equal(unname(S), unname(Vq), tolerance = 1e-8)
      # the rows of F hold the branch lengths, on the scale of the tree times len.scale
      depth <- ape::node.depth.edgelength(tr)[seq_len(n)]
      expect_equal(unname(Matrix::rowSums(Fm)), depth * pp$len.scale, tolerance = 1e-8)
    }
  }
})

test_that("row_kronecker() gives the rows of kronecker(F2, F1)", {
  A1 <- Matrix::Matrix(matrix(c(1, 0, 2, 3, 0, 1), 2), sparse = TRUE)
  A2 <- Matrix::Matrix(matrix(c(0, 1, 4, 0), 2), sparse = TRUE)
  K <- phyr:::row_kronecker(A1, A2)
  for (i in 1:2) {
    expect_equal(as.vector(K[i, ]), as.vector(kronecker(as.vector(A2[i, ]), as.vector(A1[i, ]))))
  }
})

test_that("sparse_method = \"flow\" is checked", {
  s <- sim_bayes_sparse_data(10, 3)
  expect_error(
    pglmm(y ~ x + (1 | sp__), s$d, cov_ranef = list(sp = s$phy), sparse = TRUE, sparse_method = "flow"),
    "only available with bayes = TRUE"
  )
})

test_that("the precision matrices of repulsion for INLA give the covariance matrices of the dense code", {
  set.seed(4)
  tr <- ape::rtree(15)
  tr$tip.label <- paste0("sp", 1:15)
  ts <- ape::di2multi(ape::rcoal(6), tol = 0.2) # with a polytomy
  ts$tip.label <- paste0("s", 1:6)
  d <- expand.grid(sp = tr$tip.label, site = ts$tip.label, stringsAsFactors = FALSE)
  d$y <- rnorm(nrow(d))
  for (std in c("diag", "det")) {
    vt <- function(t) {
      pp <- phyr:::phylo_precision(t, standardize = std)
      n <- ape::Ntip(t)
      solve(as.matrix(pp$Q))[1:n, 1:n]
    }
    Vsp <- vt(tr)
    Vs <- vt(ts)
    # covariance matrix with repulsion: the inverse, standardized again with "diag"
    rc <- function(V) {
      Vi <- solve(V)
      if (std == "diag") Vi / mean(diag(Vi)) else Vi
    }
    cases <- list(
      list(f = y ~ (1 | sp__@site), r = TRUE, C = kronecker(diag(6), rc(Vsp))),
      list(f = y ~ (1 | sp__@site__), r = c(TRUE, FALSE), C = kronecker(Vs, rc(Vsp))),
      list(f = y ~ (1 | sp__@site__), r = c(FALSE, TRUE), C = kronecker(rc(Vs), Vsp)),
      list(f = y ~ (1 | sp__@site__), r = c(TRUE, TRUE), C = kronecker(rc(Vs), rc(Vsp)))
    )
    for (cs in cases) {
      tm <- phyr:::pglmm_sparse_terms(cs$f, d, list(sp = tr, site = ts), standardize_cov = std,
                                      repulsion = cs$r, kirchhoff = TRUE)
      z <- tm$terms[[1]]
      expect_length(z$aux, 0)
      col <- as.vector(z$Z %*% seq_len(ncol(z$Z)))
      Qd <- as.matrix(z$Q)
      expect_equal(solve(Qd)[col, col], cs$C, tolerance = 1e-5, ignore_attr = TRUE)
      expect_equal(z$logdetQ, as.numeric(determinant(Qd)$modulus), tolerance = 1e-8)
    }
  }
})

test_that("dense, sparse precision and flow bayesian fits agree", {
  skip_slow()
  testthat::skip_on_cran()
  skip_if_no_inla()
  testthat::skip_if_not_installed("sn")
  s <- sim_bayes_sparse_data()
  cases <- list(
    list(f = y ~ x + (1 | sp__) + (1 | site), family = "gaussian", cov = list(sp = s$phy)),
    list(f = y ~ x + (1 | sp__) + (1 | site) + (1 | sp__@site), family = "gaussian",
         cov = list(sp = s$phy)),
    list(f = y ~ x + (1 | sp__) + (1 | site__) + (1 | sp__@site__), family = "gaussian",
         cov = list(sp = s$phy, site = s$phy_site)),
    list(f = yb ~ x + (1 | sp__) + (1 | site), family = "binomial", cov = list(sp = s$phy))
  )
  for (cs in cases) {
    m0 <- pglmm(cs$f, s$d, family = cs$family, cov_ranef = cs$cov, bayes = TRUE)
    m1 <- pglmm(cs$f, s$d, family = cs$family, cov_ranef = cs$cov, bayes = TRUE, sparse = TRUE)
    m2 <- pglmm(cs$f, s$d, family = cs$family, cov_ranef = cs$cov, bayes = TRUE, sparse = TRUE,
                sparse_method = "flow")
    for (m in list(m1, m2)) {
      expect_equal(m$B, m0$B, tolerance = 0.02)
      expect_equal(c(m$s2r, m$s2n), c(m0$s2r, m0$s2n), tolerance = 0.1)
      expect_equal(as.vector(m$mu), as.vector(m0$mu), tolerance = 0.01)
      expect_equal(as.vector(fitted(m)), as.vector(fitted(m0)), tolerance = 0.01)
      expect_equal(m$scale_factors, m0$scale_factors[names(m$scale_factors)], tolerance = 1e-8)
    }
    # all report the marginal likelihood, including log|C| / 2 of 'generic0'
    # terms (also dense, nested terms included); with the matrix A of "flow",
    # INLA's value differs by about one unit
    expect_lt(abs(m0$logLik - m1$logLik), 0.5)
    expect_lt(abs(m1$logLik - m2$logLik), 3)
    expect_equal(m1$bayes_sparse$method, "precision")
    expect_equal(m2$bayes_sparse$method, "flow")
    expect_equal(names(ranef(m2)), names(ranef(m1)))
  }
})

test_that("flow rates give the phylogenetic effects of the tips", {
  testthat::skip_on_cran()
  skip_if_no_inla()
  testthat::skip_if_not_installed("sn")
  s <- sim_bayes_sparse_data()
  f <- y ~ x + (1 | sp__) + (1 | site)
  m <- pglmm(f, s$d, cov_ranef = list(sp = s$phy), bayes = TRUE, sparse = TRUE, sparse_method = "flow")
  m1 <- pglmm(f, s$d, cov_ranef = list(sp = s$phy), bayes = TRUE, sparse = TRUE)
  r <- m$bayes_sparse$latent[["1|sp__"]]
  pp <- phyr:::phylo_precision(m$cov_ranef$sp)
  expect_equal(r$branch, pp$node.label)
  # rates are per unit of branch length of the tree in cov_ranef: the change
  # along each branch is (original length) * rate, i.e. edge.len * rate / len.scale;
  # summed from the root, they give the values of the tips of "precision"
  u <- as.vector(phyr:::phylo_flow(pp) %*% (r$mean / pp$len.scale))
  nodes <- m1$bayes_sparse$latent[["1|sp__"]]
  expect_equal(u, nodes$mean[match(pp$tip.label, nodes$node)], tolerance = 0.02)
  expect_equal(dim(simulate(m, nsim = 2)), c(nrow(s$d), 2L))
})

test_that("branch lengths and parents of phylo_precision() match the tree", {
  set.seed(3)
  tr <- ape::rtree(15)
  pp <- phyr:::phylo_precision(tr, standardize = FALSE)
  expect_equal(pp$len.scale, 1)
  nt <- ape::Ntip(tr)
  root <- nt + 1
  idx <- function(node) node - (node > root)
  # the branch leading to each row of Q, and its parent row (0: the root)
  expect_equal(pp$edge.len[idx(tr$edge[, 2])], tr$edge.length)
  expect_equal(pp$parent[idx(tr$edge[, 2])], ifelse(tr$edge[, 1] == root, 0, idx(tr$edge[, 1])))
  # standardized: the same tree with all branches times len.scale
  ps <- phyr:::phylo_precision(tr)
  expect_equal(ps$edge.len, pp$edge.len * ps$len.scale)
})

test_that("phylo_flow() handles internal branches of length zero", {
  set.seed(4)
  tr <- ape::rcoal(12)
  int <- which(tr$edge[, 2] > ape::Ntip(tr))
  tr$edge.length[int[2]] <- 0
  pp <- phyr:::phylo_precision(tr, standardize = FALSE)
  expect_true(all(pp$edge.len > 0)) # collapsed to a polytomy
  Fm <- phyr:::phylo_flow(pp)
  S <- as.matrix(Fm %*% Matrix::Diagonal(x = 1 / pp$edge.len) %*% Matrix::t(Fm))
  V <- ape::vcv(tr)[pp$tip.label, pp$tip.label]
  expect_equal(unname(S), unname(V), tolerance = 1e-8)
})

test_that("pglmm_bayes_sparse_terms() builds the INLA terms", {
  s <- sim_bayes_sparse_data(12, 4)
  f <- y ~ x + (1 | sp__) + (x | sp__) + (1 | sp__@site)
  n <- nrow(s$d)
  tm <- phyr:::pglmm_sparse_terms(f, s$d, list(sp = s$phy), flow = TRUE)
  pp <- phyr:::phylo_precision(tm$cov_ranef_updated$sp)
  nn <- nrow(pp$Q)
  bp <- phyr:::pglmm_bayes_sparse_terms(tm, n, "precision", has.obs = TRUE)
  expect_equal(names(bp), c("1|sp", "1|sp__", "x|sp", "x|sp__", "1|sp__@site", "1|obs"))
  expect_true(all(vapply(bp, function(z) z$type, "") == "generic0"))
  # x|sp__: one node per observation (its tip), weighted by x
  expect_equal(bp[["x|sp__"]]$idx, match(s$d$sp, pp$tip.label))
  expect_equal(bp[["x|sp__"]]$w, s$d$x)
  expect_null(bp[["1|sp__"]]$w)
  bf <- phyr:::pglmm_bayes_sparse_terms(tm, n, "flow")
  expect_equal(vapply(bf, function(z) z$type, ""),
               c(`1|sp` = "generic0", `1|sp__` = "flow", `x|sp` = "generic0", `x|sp__` = "flow",
                 `1|sp__@site` = "flow"))
  expect_equal(dim(bf[["1|sp__"]]$D), c(n, nn))
  expect_equal(Matrix::diag(bf[["1|sp__"]]$C), pp$edge.len)
  expect_equal(bf[["1|sp__"]]$logdetC, sum(log(pp$edge.len)))
  # slopes: rows of the flow matrix times the covariate
  Fm <- phyr:::phylo_flow(pp)[match(s$d$sp, pp$tip.label), ]
  expect_equal(as.matrix(bf[["x|sp__"]]$D), as.matrix(Matrix::Diagonal(x = s$d$x) %*% Fm),
               ignore_attr = TRUE)
  # nested with a site identity: pairs (branch, site), precision the branch length
  ns <- length(unique(s$d$site))
  expect_equal(dim(bf[["1|sp__@site"]]$D), c(n, nn * ns))
  expect_equal(Matrix::diag(bf[["1|sp__@site"]]$C), rep(pp$edge.len, ns))
  expect_equal(names(bf[["1|sp__@site"]]$labels), c("sp", "site"))
  # covariance of the nested flow term: V_sp times 1 for the same site
  Dn <- bf[["1|sp__@site"]]$D
  S <- as.matrix(Dn %*% Matrix::solve(bf[["1|sp__@site"]]$C) %*% Matrix::t(Dn))
  Vsp <- solve(as.matrix(pp$Q))[seq_along(pp$tip.label), seq_along(pp$tip.label)]
  i <- match(s$d$sp, pp$tip.label)
  expect_equal(S, Vsp[i, i] * outer(s$d$site, s$d$site, "=="), ignore_attr = TRUE, tolerance = 1e-8)
})

test_that("bayes = TRUE: covariance matrices, random.effects lists and ML.init with the sparse code", {
  skip_slow()
  testthat::skip_on_cran()
  skip_if_no_inla()
  testthat::skip_if_not_installed("sn")
  s <- sim_bayes_sparse_data(15, 4)
  q <- function(...) suppressWarnings(suppressMessages(pglmm(...)))
  d <- s$d
  d$sp <- factor(d$sp, s$phy$tip.label)
  d$site <- factor(d$site)
  V <- ape::vcv(s$phy)
  f <- y ~ x + (1 | sp__) + (1 | site)
  m0 <- q(f, d, cov_ranef = list(sp = s$phy), bayes = TRUE)
  same <- function(m) {
    expect_false(is.null(m$bayes_sparse))
    expect_equal(m$B, m0$B, tolerance = 0.02)
    expect_equal(c(m$s2r, m$s2n), c(m0$s2r, m0$s2n), tolerance = 0.1)
  }
  # covariance matrices, also with sparse_method = "flow" (their precision matrix)
  same(q(f, d, cov_ranef = list(sp = V), bayes = TRUE))
  same(q(f, d, cov_ranef = list(sp = V), bayes = TRUE, sparse_method = "flow"))
  # random.effects lists
  Vp <- V[levels(d$sp), levels(d$sp)]
  Vp <- Vp / mean(diag(Vp)) # standardized as pglmm() does
  re <- list(`1|sp` = list(1, sp = d$sp, covar = diag(nlevels(d$sp))),
             `1|sp__` = list(1, sp = d$sp, covar = Vp),
             `1|site` = list(1, site = d$site, covar = diag(nlevels(d$site))))
  mr <- q(y ~ x, d, random.effects = re, bayes = TRUE)
  same(mr)
  expect_identical(mr$random.effects, re)
  # ML.init: initial values from the fit by maximum likelihood
  same(q(f, d, cov_ranef = list(sp = s$phy), bayes = TRUE, ML.init = TRUE))
  # repulsion: also the sparse code
  expect_true(phyr:::pglmm_sparse_default(y ~ x + (1 | sp__@site), NULL, bayes = TRUE))
})

test_that("bayesian sparse fits with repulsion agree with the dense INLA model", {
  skip_slow()
  testthat::skip_on_cran()
  skip_if_no_inla()
  testthat::skip_if_not_installed("sn")
  # data with repulsion: the effects of the species in each site have the covariance
  # matrix V^-1 (standardized); one thread, as INLA is then deterministic
  set.seed(2)
  nsp <- 30
  nsite <- 10
  tr <- ape::rcoal(nsp)
  tr$tip.label <- paste0("sp", seq_len(nsp))
  ts <- ape::rcoal(nsite)
  ts$tip.label <- paste0("s", seq_len(nsite))
  d <- expand.grid(sp = tr$tip.label, site = ts$tip.label, stringsAsFactors = FALSE)
  d$x <- rnorm(nrow(d))
  V <- ape::vcv(tr)
  V <- V / mean(diag(V))
  Rv <- chol(V)
  Vi <- chol2inv(Rv)
  i.sp <- match(d$sp, tr$tip.label)
  i.site <- match(d$site, ts$tip.label)
  w <- crossprod(chol(Vi / mean(diag(Vi))), matrix(rnorm(nsp * nsite), nsp))
  eta <- 0.3 * d$x + as.vector(crossprod(Rv, rnorm(nsp)))[i.sp] + rnorm(nsite)[i.site] +
    0.8 * w[cbind(i.sp, i.site)]
  d$y <- eta + rnorm(nrow(d))
  bo <- list(num.threads = "1:1")
  fit <- function(...) {
    pglmm(..., data = d, cov_ranef = list(sp = tr, site = ts), bayes = TRUE, bayes_options = bo)
  }
  # (with "flow", the marginal log-likelihood of INLA with the matrix A can
  # differ by about one unit, see sparse_method in ?pglmm)
  agree <- function(a, b, tol = 0.02, ll.tol = 0.2) {
    expect_false(is.null(a$bayes_sparse))
    expect_null(b$bayes_sparse)
    expect_equal(a$B, b$B, tolerance = 0.01)
    expect_equal(c(a$s2r, a$s2n, a$s2resid), c(b$s2r, b$s2n, b$s2resid), tolerance = tol)
    expect_equal(a$logLik, b$logLik, tolerance = ll.tol / abs(b$logLik))
  }
  f <- y ~ x + (1 | sp__) + (1 | site) + (1 | sp__@site)
  m <- fit(f, repulsion = TRUE) # sparse = NULL: the sparse code
  agree(m, fit(f, repulsion = TRUE, sparse = FALSE))
  # flow: the term with repulsion is given with its precision matrix
  mf <- fit(f, repulsion = TRUE, sparse_method = "flow")
  agree(mf, fit(f, repulsion = TRUE, sparse = FALSE), tol = 0.05, ll.tol = 2)
  expect_equal(mf$bayes_sparse$method, "flow")
  # ML.init: the maximum likelihood fit with repulsion
  agree(fit(f, repulsion = TRUE, ML.init = TRUE), fit(f, repulsion = TRUE, sparse = FALSE))
  # site phylogeny, repulsion for species and sites
  f2 <- y ~ x + (1 | sp__) + (1 | sp__@site__)
  agree(fit(f2, repulsion = c(TRUE, TRUE)), fit(f2, repulsion = c(TRUE, TRUE), sparse = FALSE))
  # ranef() and simulate(), also with new random effects (re.form = NA)
  r <- ranef(m)
  expect_equal(nrow(r[["1|sp__@site"]]), nrow(d))
  expect_equal(dim(simulate(m, nsim = 2, seed = 1)), c(nrow(d), 2L))
  # new random effects drawn with repulsion, as from the covariance matrices of the dense fit
  vsim <- function(object) {
    sim <- simulate(object, nsim = 1000, seed = 1, re.form = NA)
    c(mean(apply(sim, 2, var)), mean(apply(sim, 2, function(y) cor(y[-1], y[-length(y)]))))
  }
  expect_equal(vsim(m), vsim(fit(f, repulsion = TRUE, sparse = FALSE)), tolerance = 0.05)
})

test_that("zero-inflated models with repulsion start from the ML fit, with cmin = 0", {
  skip_slow()
  testthat::skip_on_cran()
  skip_if_no_inla()
  set.seed(31)
  nsp <- 30
  nsite <- 8
  tr <- ape::rcoal(nsp, tip.label = paste0("sp", seq_len(nsp)))
  d <- expand.grid(sp = tr$tip.label, site = paste0("s", seq_len(nsite)), stringsAsFactors = FALSE)
  d$x <- rnorm(nrow(d))
  V <- ape::vcv(tr)
  V <- V / mean(diag(V))
  Vi <- chol2inv(chol(V))
  i.sp <- match(d$sp, tr$tip.label)
  # (d has the species within each site)
  w <- as.vector(crossprod(chol(Vi / mean(diag(Vi))), matrix(rnorm(nsp * nsite, 0, 0.5), nsp)))
  eta <- 0.8 + 0.5 * d$x + as.vector(crossprod(chol(V), rnorm(nsp, 0, 0.7)))[i.sp] +
    rnorm(nsite, 0, 0.4)[match(d$site, unique(d$site))] + w
  d$y <- rpois(nrow(d), exp(eta)) * (runif(nrow(d)) > 0.3)
  f <- y ~ x + (1 | sp__) + (1 | site) + (1 | sp__@site)
  bo <- list(num.threads = "1:1")
  fit <- function(...) {
    suppressMessages(pglmm(f, data = d, family = "zeroinflated.poisson", cov_ranef = list(sp = tr),
                           repulsion = TRUE, ...))
  }
  ml <- fit()
  m <- fit(bayes = TRUE, bayes_options = bo)
  # ML.init = TRUE: INLA starts from the variances of the ML fit (s2.init: log precisions)
  v <- VarCorr(ml)
  expect_equal(unname(exp(-m$s2.init)), unname(pmax(v[c("1|sp", "1|sp__", "1|site", "1|sp__@site"), "Variance"], 1e-4)),
               tolerance = 1e-6)
  expect_identical(m$inla.model$.args$control.inla$cmin, 0)
  # close to the fit by maximum likelihood
  expect_equal(as.vector(m$B), as.vector(ml$B), tolerance = 0.1)
  expect_equal(m$zi, ml$zi, tolerance = 0.15)
  # values given are kept
  m0 <- fit(bayes = TRUE, ML.init = FALSE,
            bayes_options = c(bo, list(control.inla = list(cmin = -Inf))))
  expect_false(isTRUE(all.equal(m0$s2.init, m$s2.init)))
  expect_identical(m0$inla.model$.args$control.inla$cmin, -Inf)
  # not without repulsion, nor for the other families (INLA's default: -Inf)
  mr <- suppressMessages(pglmm(f, data = d, family = "zeroinflated.poisson", cov_ranef = list(sp = tr),
                               bayes = TRUE, bayes_options = bo))
  expect_identical(mr$inla.model$.args$control.inla$cmin, -Inf)
  mp <- suppressMessages(pglmm(f, data = d, family = "poisson", cov_ranef = list(sp = tr),
                               repulsion = TRUE, bayes = TRUE, bayes_options = bo))
  expect_identical(mp$inla.model$.args$control.inla$cmin, -Inf)
})

test_that("bayesian sparse fits agree for site phylogenies and poisson models", {
  skip_slow()
  testthat::skip_on_cran()
  skip_if_no_inla()
  testthat::skip_if_not_installed("sn")
  s <- sim_bayes_sparse_data()
  # a signal strong enough that the posterior of the species variance is away from zero:
  # with exp(0.3 * y), INLA put it on the boundary and the sparse fits could find another
  # mode depending on the platform (failed on windows)
  s$d$count <- rpois(nrow(s$d), exp(0.7 * s$d$y))
  cases <- list(
    list(f = y ~ x + (1 | sp) + (1 | site__) + (1 | sp@site__), family = "gaussian",
         cov = list(site = s$phy_site)),
    list(f = count ~ x + (1 | sp__) + (1 | site), family = "poisson", cov = list(sp = s$phy))
  )
  for (cs in cases) {
    m0 <- suppressMessages(pglmm(cs$f, s$d, family = cs$family, cov_ranef = cs$cov, bayes = TRUE))
    for (meth in c("precision", "flow")) {
      m <- suppressMessages(pglmm(cs$f, s$d, family = cs$family, cov_ranef = cs$cov, bayes = TRUE,
                                  sparse = TRUE, sparse_method = meth))
      expect_equal(names(m$random.effects), names(m0$random.effects))
      expect_equal(c(m$s2r, m$s2n), c(m0$s2r, m0$s2n), tolerance = 0.1)
      if (meth == "precision") {
        expect_equal(m$B, m0$B, tolerance = 0.02)
        expect_equal(as.vector(fitted(m)), as.vector(fitted(m0)), tolerance = 0.01)
      } else {
        # with the matrix A, INLA approximates the posteriors of the fixed effects a
        # little differently: with a phylogenetic variance of the poisson model away
        # from zero, the intercept (confounded with the value at the root) differed
        # by about 0.1 of its posterior standard deviation
        sd.B <- m0$inla.model$summary.fixed$sd
        expect_true(all(abs(as.vector(m$B) - as.vector(m0$B)) < 0.25 * sd.B))
        expect_equal(as.vector(fitted(m)), as.vector(fitted(m0)), tolerance = 0.15)
      }
    }
  }
})

test_that("rows with a missing response are dropped, and the latent estimates are labelled", {
  skip_slow()
  testthat::skip_on_cran()
  skip_if_no_inla()
  testthat::skip_if_not_installed("sn")
  s <- sim_bayes_sparse_data(15, 4)
  d_na <- s$d
  d_na$y[c(2, 7)] <- NA
  f <- y ~ x + (1 | sp__) + (1 | sp__@site)
  for (meth in c("precision", "flow")) {
    m1 <- pglmm(f, d_na, cov_ranef = list(sp = s$phy), bayes = TRUE, sparse = TRUE, sparse_method = meth)
    m2 <- pglmm(f, d_na[!is.na(d_na$y), ], cov_ranef = list(sp = s$phy), bayes = TRUE, sparse = TRUE,
                sparse_method = meth)
    expect_equal(m1$B, m2$B, tolerance = 1e-3)
    expect_equal(nrow(m1$X), sum(!is.na(d_na$y)))
    expect_equal(length(predict(m1)), nrow(m1$X))
  }
  pp <- phyr:::phylo_precision(m1$cov_ranef$sp)
  lat <- m1$bayes_sparse$latent # flow
  expect_equal(names(lat), c("1|sp__", "1|sp__@site"))
  expect_equal(nrow(lat[["1|sp__"]]), nrow(pp$Q))
  expect_equal(nrow(lat[["1|sp__@site"]]), nrow(pp$Q) * length(unique(s$d$site)))
  expect_true(all(c("sp", "site", "mean", "sd", "0.025quant", "0.975quant") %in% names(lat[["1|sp__@site"]])))
  mp <- pglmm(f, d_na, cov_ranef = list(sp = s$phy), bayes = TRUE, sparse = TRUE)
  expect_equal(mp$bayes_sparse$latent[["1|sp__"]]$node, pp$node.label)
})

test_that("ranef(), predict(newdata) and simulate(re.form = NA) of sparse fits match the dense INLA model", {
  skip_slow()
  testthat::skip_on_cran()
  skip_if_no_inla()
  testthat::skip_if_not_installed("sn")
  s <- sim_bayes_sparse_data(15, 4)
  q <- function(...) suppressWarnings(suppressMessages(pglmm(...)))
  f <- y ~ x + (1 | sp__) + (1 | site) + (x | sp) + (1 | sp__@site)
  md <- q(f, s$d, cov_ranef = list(sp = s$phy), bayes = TRUE, sparse = FALSE)
  rd <- ranef(md)
  for (meth in c("precision", "flow")) {
    m <- q(f, s$d, cov_ranef = list(sp = s$phy), bayes = TRUE, sparse_method = meth)
    r <- ranef(m)
    expect_named(r, names(rd))
    for (k in names(rd)) {
      lab <- setdiff(names(rd[[k]]), c("estimate", "sd", "lower", "upper"))
      expect_named(r[[k]], names(rd[[k]]))
      key <- function(z) do.call(paste, z[lab])
      i <- match(key(rd[[k]]), key(r[[k]]))
      expect_false(anyNA(i))
      # (INLA's fits vary slightly between runs; flow: summaries from samples
      # of the posterior)
      expect_equal(r[[k]]$estimate[i], rd[[k]]$estimate, tolerance = 0.05)
      expect_equal(r[[k]]$sd[i], rd[[k]]$sd, tolerance = 0.1)
    }
    nd <- s$d[1:5, ]
    expect_equal(predict(m, newdata = nd), predict(md, newdata = nd), tolerance = 0.02)
    nd$sp[1] <- "new_sp"
    expect_error(predict(m, newdata = nd), "allow.new.levels")
    expect_false(anyNA(predict(m, newdata = nd, allow.new.levels = TRUE)))
  }
  ms <- q(f, s$d, cov_ranef = list(sp = s$phy), bayes = TRUE)
  expect_equal(dim(simulate(ms, nsim = 3, re.form = NA)), c(nrow(s$d), 3))
  # dense fits: no message of pglmm() ("The covariance matrix in
  # random.effects[[2]] is that of a phylogeny ... give it instead", shown
  # once per session)
  old <- options(phyr.matrix.hint = TRUE)
  on.exit(options(old), add = TRUE)
  assign("matrix.tree.hint.shown", FALSE, envir = phyr:::.phyr_state)
  assign("matrix.dense.hint.shown", FALSE, envir = phyr:::.phyr_state)
  expect_no_message(sd <- simulate(md, nsim = 3, re.form = NA))
  expect_equal(dim(sd), c(nrow(s$d), 3))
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

test_that("bayesian sparse fits with 1|obs: predict(newdata), pglmm_plot_ranef() and s2.init = 0", {
  testthat::skip_on_cran()
  skip_if_no_inla()
  testthat::skip_if_not_installed("gridExtra")
  set.seed(1)
  phy <- ape::rcoal(10, tip.label = letters[1:10])
  d <- data.frame(sp = factor(rep(letters[1:10], each = 6)), site = factor(rep(paste0("s", 1:6), 10)))
  d$x <- rnorm(60)
  d$cnt <- rpois(60, exp(0.5 + d$x + rnorm(10)[d$sp]))
  f <- cnt ~ x + (1 | sp__) + (1 | site)
  q <- function(...) suppressWarnings(suppressMessages(pglmm(...)))
  m1 <- q(f, d, family = "poisson", cov_ranef = list(sp = phy), bayes = TRUE, sparse = TRUE)
  m0 <- q(f, d, family = "poisson", cov_ranef = list(sp = phy), bayes = TRUE, sparse = FALSE)
  expect_true("1|obs" %in% names(m1$random.effects))
  expect_equal(predict(m1, newdata = d[1:5, ]), predict(m0, newdata = d[1:5, ]), tolerance = 0.01)
  p <- pglmm_plot_ranef(m1, show.image = FALSE)
  expect_equal(names(p$vcv), names(pglmm_plot_ranef(x = m0, show.image = FALSE)$vcv))
  # a starting variance of 0 (log(1 / 0) as INLA's initial log-precision)
  ms <- q(f, d, family = "poisson", cov_ranef = list(sp = phy), bayes = TRUE, s2.init = 0)
  expect_true(all(is.finite(ms$s2r)))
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
  expect_equal(m3$inla.model$.args$data$.pglmm_response, s$d$y)
})
