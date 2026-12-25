# bayes = TRUE: the families, their links and dispersions, zero inflation, weights

pglmm <- pglmm_no_prior_warning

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

test_that("H of zero-inflated models is the response minus the fitted values", {
  skip_if_no_inla()
  s <- sim_bayes_data()
  set.seed(1)
  s$d$zi <- ifelse(runif(nrow(s$d)) < 0.4, 0, s$d$count)
  m <- fit_bayes(zi ~ x + (1 | sp__), s, family = "zeroinflated.poisson")
  expect_equal(as.vector(m$H), s$d$zi - as.vector(fitted(m)))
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
  expect_no_warning(suppressMessages(
    zb <- fit_bayes(cbind(succ, fail) ~ x + (1 | sp__), s, family = "zeroinflated.binomial",
                    ML.init = TRUE, add.obs.re = FALSE)))
  mlz <- suppressMessages(pglmm(cbind(succ, fail) ~ x + (1 | sp__), data = s$d, cov_ranef = list(sp = s$phy),
                                family = "zeroinflated.binomial", add.obs.re = FALSE))
  expect_equal(exp(-zb$s2.init), unname(pmax(mlz$s2r, 1e-4)), tolerance = 1e-6)
  # weights of zero-inflated models (they were an error): as with bayes = FALSE
  ml <- suppressMessages(pglmm(zi ~ x + (1 | sp__), data = s$d, cov_ranef = list(sp = s$phy),
                               family = "zeroinflated.poisson", REML = FALSE, weights = w,
                               add.obs.re = FALSE))
  # (1|obs is not added with weights, for which INLA is not reliable)
  expect_message(pglmm(zi ~ x + (1 | sp__), data = s$d, cov_ranef = list(sp = s$phy), bayes = TRUE,
                       family = "zeroinflated.poisson", weights = w), "1\\|obs is not added")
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
                           repulsion = TRUE, add.obs.re = FALSE, ...))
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

test_that("quantiles in bayes_options do not replace those of the results", {
  skip_if_no_inla()
  s <- sim_bayes_data()
  m <- fit_bayes(y ~ x + (1 | sp__), s, bayes_options = list(num.threads = "1:1", quantiles = c(0.05, 0.5, 0.95)))
  expect_equal(names(m$B.ci), c("0.025quant", "0.975quant"))
  expect_true(all(c("0.05quant", "0.95quant") %in% names(m$inla.model$summary.fixed)))
})

test_that("ziformula with bayes = TRUE: warning for credible intervals narrower than possible, plot_bayes()", {
  # (the check, for the se of a logistic regression with known zero inflation)
  set.seed(1)
  Z <- cbind(1, rnorm(300))
  zi <- plogis(-0.7 + Z[, 2])
  known <- sqrt(diag(solve(crossprod(Z * sqrt(zi * (1 - zi))))))
  expect_equal(phyr:::pglmm_zi_se_impossible(Z, zi, known * c(1.05, 0.3)), c(FALSE, TRUE))
  # (a narrow prior explains a small se)
  expect_equal(phyr:::pglmm_zi_se_impossible(Z, zi, known * c(1.05, 0.3), prior.prec = c(0, 1e4)), c(FALSE, FALSE))

  skip_if_no_inla()
  skip_if_not_installed("ggridges")
  s <- sim_bayes_data(nsp = 25, nsite = 8)
  s$d$z <- rnorm(200)
  s$d$count[rbinom(200, 1, plogis(-0.7 + s$d$z)) == 1] <- 0
  expect_no_warning(m <- fit_bayes(count ~ x + (1 | sp__), s, family = "poisson", ziformula = ~z))
  p <- plot_bayes(m, n_samp = 200)
  expect_setequal(unique(p$data$var[p$data$effect_type == "Zero Inflation"]), c("(Intercept)", "z"))
})

test_that("bayes = TRUE: standard errors of the predictions at new times are those of bayes = FALSE", {
  skip_if_no_inla()
  s <- sim_bayes_data(nsp = 25, nsite = 12)
  s$d$year <- as.integer(factor(s$d$site, levels = paste0("s", 1:12)))
  s$d$y <- s$d$y + as.vector(stats::arima.sim(list(ar = 0.7), 12))[s$d$year]
  train <- s$d[!s$d$year %in% c(6, 10), ]
  new <- s$d[s$d$year == 6, ][1:3, ]
  cov_ranef <- list(sp = s$phy, year = pglmm_ar1())
  fit <- function(...) suppressWarnings(phyr::pglmm(y ~ x + (1 | sp__@year__), train, cov_ranef = cov_ranef, ...))
  b <- fit(bayes = TRUE, bayes_options = list(num.threads = "1:1"))
  m <- fit()
  set.seed(1)
  se <- lapply(list(b, m), function(z) predict(z, new, allow.new.levels = TRUE, se.fit = TRUE)$se.fit)
  expect_true(all(is.finite(unlist(se[[1]]))))
  expect_equal(unname(unlist(se[[1]])), unname(unlist(se[[2]])), tolerance = 0.25)
})
