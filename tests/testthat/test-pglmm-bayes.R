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
