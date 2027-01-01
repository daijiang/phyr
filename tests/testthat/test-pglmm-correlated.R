# Correlated random intercepts and slopes, (1 + x | sp) and (1 + x | sp__)

# the covariance matrix of the random effects of rows a (x, sp, site) of a fit
# with (1 + x | sp__) + (1 | site), for the covariance matrix V of the species
cor_dense_cov <- function(fit, a, V) {
  Z <- outer(a$sp, rownames(V), "==") + 0
  Z <- cbind(Z, a$x * Z)
  v <- fit$s2r
  S <- function(g) {
    s <- v[paste0(c("1|", "x|"), g)]
    off <- fit$spatial$cor[[paste0("1+x|", g)]] * sqrt(prod(s))
    matrix(c(s[1], off, off, s[2]), 2)
  }
  G <- kronecker(S("sp"), diag(nrow(V))) + kronecker(S("sp__"), V)
  Z %*% G %*% t(Z) + v[["1|site"]] * outer(a$site, a$site, "==")
}

test_that("(1 + x | sp) has the fit of lme4", {
  skip_if_not_installed("lme4")
  s <- sim_cor_data(phylo = FALSE)
  for (REML in c(TRUE, FALSE)) {
    a <- qpglmm(y ~ x + (1 + x | sp) + (1 | site), s$d, REML = REML)
    b <- lme4::lmer(y ~ x + (1 + x | sp) + (1 | site), s$d, REML = REML)
    v <- as.data.frame(lme4::VarCorr(b))
    if (!REML) expect_equal(a$logLik, as.numeric(logLik(b)), tolerance = 1e-7)
    expect_equal(unname(a$s2r[c("1|sp", "x|sp", "1|site")]), v$vcov[c(1, 2, 4)], tolerance = 1e-3)
    expect_equal(a$spatial$cor[["1+x|sp"]], v$sdcor[3], tolerance = 1e-3)
    expect_equal(as.vector(a$B), unname(lme4::fixef(b)), tolerance = 1e-4)
  }
  # the intercept is added last, and the terms already in the pair are dropped
  expect_equal(qpglmm(y ~ x + (x + 1 | sp) + (1 | site), s$d, REML = FALSE)$logLik, a$logLik)
  expect_message(m <- pglmm(y ~ x + (1 | sp) + (1 + x | sp) + (1 | site), s$d, REML = FALSE), "is dropped")
  expect_equal(m$logLik, a$logLik)
  # where x is zero does not matter
  s$d$x5 <- s$d$x + 5
  expect_equal(qpglmm(y ~ x5 + (1 + x5 | sp) + (1 | site), s$d, REML = FALSE)$logLik, a$logLik, tolerance = 1e-6)
})

test_that("(1 + x | sp) of poisson models has the fit of glmer", {
  skip_if_not_installed("lme4")
  s <- sim_cor_data(phylo = FALSE)
  a <- qpglmm(count ~ x + (1 + x | sp) + (1 | site), s$d, family = "poisson", REML = FALSE, add.obs.re = FALSE)
  b <- quiet(lme4::glmer(count ~ x + (1 + x | sp) + (1 | site), s$d, family = poisson))
  expect_equal(a$logLik, as.numeric(logLik(b)), tolerance = 1e-5)
  expect_equal(a$spatial$cor[["1+x|sp"]], as.data.frame(lme4::VarCorr(b))$sdcor[3], tolerance = 1e-2)
})

test_that("(1 + x | sp__) has the exact likelihood, and predictions of new species", {
  s <- sim_cor_data()
  phy.fit <- ape::keep.tip(s$phy, s$phy$tip.label[1:36])
  d <- s$d[s$d$sp %in% phy.fit$tip.label, ]
  fit <- qpglmm(y ~ x + (1 + x | sp__) + (1 | site), d, cov_ranef = list(sp = phy.fit), REML = FALSE)
  expect_named(fit$s2r, c("1|sp", "x|sp", "1|sp__", "x|sp__", "1|site"))
  new <- rbind(s$d[!s$d$sp %in% phy.fit$tip.label, ][1:5, ], d[1:3, ])
  V <- ape::vcv(s$phy)
  V <- V / mean(diag(V[phy.fit$tip.label, phy.fit$tip.label]))
  K <- cor_dense_cov(fit, rbind(d, new), V)
  i <- seq_len(nrow(d))
  S <- K[i, i] + fit$s2resid * diag(nrow(d))
  X <- cbind(1, c(d$x, new$x))
  W <- solve(S, X[i, ])
  XX <- solve(crossprod(X[i, ], W))
  B <- XX %*% crossprod(W, d$y)
  r <- d$y - X[i, ] %*% B
  ll <- -0.5 * (nrow(d) * log(2 * pi) + as.numeric(determinant(S)$modulus) + sum(r * solve(S, r)))
  expect_equal(fit$logLik, ll, tolerance = 1e-8)
  expect_equal(as.vector(fit$B), as.vector(B), tolerance = 1e-6)
  p <- predict(given_par(fit), newdata = new, cov_ranef = list(sp = s$phy), se.fit = TRUE, allow.new.levels = TRUE)
  expect_equal(as.vector(p$fit), as.vector(X[-i, ] %*% B + K[-i, i] %*% solve(S, r)), tolerance = 1e-6)
  A <- X[-i, ] - K[-i, i] %*% W
  se <- sqrt(diag(K[-i, -i] - K[-i, i] %*% solve(S, K[i, -i]) + A %*% XX %*% t(A)))
  expect_equal(as.vector(p$se.fit), unname(se), tolerance = 0.02)
})

test_that("the methods include the correlations", {
  s <- sim_cor_data()
  cov <- list(sp = s$phy)
  fit <- qpglmm(y ~ x + (1 + x | sp__) + (1 | site), s$d, cov_ranef = cov)
  v <- VarCorr(fit)
  expect_named(v, c("Variance", "Std.Dev", "Corr"))
  expect_true(is.na(v["1|sp__", "Corr"]))
  expect_equal(v["x|sp__", "Corr"], fit$spatial$cor[["1+x|sp__"]])
  expect_output(print(fit), "Correlation of the random intercepts and slopes")
  ind <- qpglmm(y ~ x + (1 | sp__) + (x | sp__) + (1 | site), s$d, cov_ranef = cov)
  expect_named(VarCorr(ind), c("Variance", "Std.Dev"))
  a <- anova(ind, fit)
  expect_equal(a$Df[2], 2)
  expect_gte(fit$logLik, ind$logLik - 1e-6)
  td <- tidy(fit, labels = "broom.mixed")
  expect_true("cor__(Intercept).x" %in% td$term)

  # simulated data have the covariance matrix of the model
  new <- data.frame(sp = rep(s$phy$tip.label[1:2], each = 2), site = "s1", x = c(0, 1, 0, 1))
  sim <- as.matrix(simulate(fit, 20000, seed = 1, newdata = new, re.form = NA))
  K <- cor_dense_cov(fit, new, ape::vcv(s$phy, corr = TRUE))
  expect_equal(unname(cov(t(sim))), unname(K + fit$s2resid * diag(4)), tolerance = 0.05)
  # (large values of x: the variance of the slopes and their covariance with the intercepts)
  new$x <- 1000 * new$x
  sim <- as.matrix(simulate(fit, 20000, seed = 1, newdata = new, re.form = NA))
  K <- cor_dense_cov(fit, new, ape::vcv(s$phy, corr = TRUE))
  expect_equal(var(sim[2, ]), K[2, 2], tolerance = 0.03)
  expect_equal(cov(sim[1, ], sim[2, ]), K[1, 2], tolerance = 0.1)
  expect_error(simulate(fit, 1, re.form = ~ (1 | sp__)), "are correlated; give both")
  expect_equal(dim(simulate(fit, 2, re.form = ~ (1 + x | sp__))), c(nrow(s$d), 2))
})

test_that("confint() and the likelihood ratio test of correlated terms are those of lme4", {
  skip_long_on_cran()
  skip_if_not_installed("lme4")
  s <- sim_cor_data(phylo = FALSE)
  fit <- qpglmm(y ~ x + (1 + x | sp) + (1 | site), s$d, REML = FALSE)
  b <- lme4::lmer(y ~ x + (1 + x | sp) + (1 | site), s$d, REML = FALSE)
  ci <- quiet(confint(b, parm = 1:3, signames = FALSE))
  ci <- ci[c(grep("^sd_[(]Int.*sp$", rownames(ci)), grep("^cor_", rownames(ci)), grep("^sd_x", rownames(ci))), ]
  mine <- confint(fit, parm = c("1|sp", "1+x|sp:cor", "x|sp"))[c("1|sp", "1+x|sp:cor", "x|sp"), ]
  expect_equal(unname(mine[2, ]), unname(ci[2, ]), tolerance = 1e-3)
  expect_equal(unname(sqrt(mine[c(1, 3), ])), unname(ci[c(1, 3), ]), tolerance = 1e-3)
  lrt <- pglmm_profile_LRT(fit, which(names(fit$ss) == "x|sp"))
  b0 <- lme4::lmer(y ~ x + (1 | sp) + (1 | site), s$d, REML = FALSE)
  LR <- 2 * as.numeric(logLik(b) - logLik(b0))
  expect_equal(lrt$LR, LR, tolerance = 1e-4)
  expect_equal(lrt$df, 2)
  expect_equal(lrt$Pr, mean(pchisq(LR, 1:2, lower.tail = FALSE)), tolerance = 1e-3)
})

test_that("a correlation is not defined with a variance of zero, and at the boundary at 1 or -1", {
  s <- sim_cor_data(phylo = FALSE)
  d <- s$d
  set.seed(1)
  b <- stats::setNames(rnorm(40), s$phy$tip.label)
  # (residuals without any variation of the intercepts and slopes of the species)
  noise <- unname(stats::residuals(stats::lm(rnorm(nrow(d)) ~ sp * x, d)))
  # slopes proportional to the intercepts
  d$y <- b[d$sp] * (1 + d$x) + noise
  fit <- qpglmm(y ~ x + (1 + x | sp), d)
  expect_gt(fit$spatial$cor[["1+x|sp"]], 0.999)
  expect_true("1+x|sp:cor" %in% attr(pglmm_is_singular(fit), "terms"))
  # the message points to bayes = TRUE (not for variances at zero)
  old <- options(phyr.boundary.message = TRUE)
  on.exit(options(old))
  expect_message(phyr:::pglmm_boundary_message(fit), "correlation of 1\\+x\\|sp is \\(close to\\) 1 or -1.*bayes = TRUE")
  # no differences among species (with intercepts only, the variance of the slopes
  # is not zero: slopes proportional to the intercepts fit slightly better)
  d$y <- noise
  fit <- qpglmm(y ~ x + (1 + x | sp), d)
  expect_equal(as.vector(attr(pglmm_is_singular(fit), "terms")), c("1|sp", "x|sp"))
  expect_true(is.na(VarCorr(fit)["x|sp", "Corr"]))
  expect_message(phyr:::pglmm_boundary_message(fit), "variances of 1\\|sp, x\\|sp are \\(close to\\) zero; see")
})

test_that("models without correlated terms give clear errors", {
  s <- sim_cor_data(nsp = 10, nsite = 5, keep = 1)
  s$d$x2 <- rnorm(nrow(s$d))
  s$d$v <- 0.1
  cov <- list(sp = s$phy)
  expect_error(qpglmm(y ~ x + (1 + x + x2 | sp), s$d), "several covariates")
  expect_error(qpglmm(y ~ x + (x + x2 | sp), s$d), "several covariates")
  expect_error(qpglmm(y ~ x + (1 + x | sp@site), s$d), "nested terms")
  expect_error(qpglmm(y ~ x + (1 + x | sp) + (1 + x2 | sp), s$d), "one slope only")
  expect_error(qpglmm(y ~ x + (1 + x | sp), s$d, sparse = FALSE), "sparse = TRUE")
  expect_error(qpglmm(count ~ x + (1 + x | sp), s$d, family = "poisson", method = "PQL"), "Laplace")
  expect_error(qpglmm(y ~ x + (1 + x | sp), s$d, samp_var = v), "samp_var")
  s$d$year <- as.integer(factor(s$d$site))
  expect_error(qpglmm(y ~ x + (1 + x | year__), s$d, cov_ranef = list(year = pglmm_ar1())), "spatial or temporal")
})

test_that("a message suggests to center the covariates of random slopes, once per session", {
  s <- sim_cor_data(nsp = 10, nsite = 6, keep = 1)
  d <- transform(s$d, x5 = x + 5, treatment = as.numeric(x > -1), year = 2000 + as.integer(factor(site)))
  old <- options(phyr.center.hint = NULL)
  state <- phyr:::.phyr_state
  old.shown <- state$center.hint.shown
  on.exit({
    options(old)
    state$center.hint.shown <- old.shown
  })
  # the hint shown by a new session, NULL if none
  hint <- function(...) {
    state$center.hint.shown <- NULL
    out <- NULL
    withCallingHandlers(suppressWarnings(pglmm(...)), message = function(m) {
      if (grepl("consider centering", conditionMessage(m))) out <<- conditionMessage(m)
      invokeRestart("muffleMessage")
    })
    out
  }
  cov <- list(sp = s$phy)
  expect_match(hint(y ~ x5 + (1 | sp) + (x5 | sp), d), "mean of x5.*x5 - mean\\(x5\\).*\\(1 \\+ x5 \\| sp\\)")
  # (shown once)
  expect_no_message(suppressWarnings(pglmm(y ~ x5 + (1 | sp) + (x5 | sp), d)), message = "centering")
  expect_match(hint(y ~ x5 + (x5 || sp), d), "centering x5")
  expect_match(hint(y ~ x5 + (1 | sp__) + (x5 | sp__), d, cov_ranef = cov), "\\(1 \\+ x5 \\| sp__\\)")
  # PQL has no correlated terms: centering only
  pql <- hint(count ~ x5 + (1 | sp) + (x5 | sp), d, family = "poisson", method = "PQL")
  expect_match(pql, "centering x5")
  expect_no_match(pql, "correlated terms")
  # correlated: the fit is the same, not the variance of the intercepts
  correlated <- hint(y ~ x5 + (1 + x5 | sp__), d, cov_ranef = cov)
  expect_match(correlated, "intercepts of \\(1 \\+ x5 \\| sp__\\).*centering x5.*predictions are the same")
  expect_null(hint(y ~ x + (1 + x | sp), d))
  # centered or without intercept, and covariates with two values
  expect_null(hint(y ~ x + (1 | sp) + (x | sp), d))
  expect_null(hint(y ~ x5 + (x5 | sp), d))
  expect_null(hint(y ~ treatment + (1 | sp) + (treatment | sp), d))
  options(phyr.center.hint = FALSE)
  expect_null(hint(y ~ x5 + (1 | sp) + (x5 | sp), d))
})

test_that("(1 + x | sp) with a covariate far from zero (e.g. raw years) is the fit of the centered one", {
  skip_long_on_cran()
  # (the correlation at x = 0 was beyond the bound of the optimizer, and the log-likelihood up to 30
  # units too low)
  for (phylo in c(FALSE, TRUE)) {
    s <- sim_cor_data(phylo = phylo, seed = 3)
    d <- s$d
    d$x <- d$x - mean(d$x)
    cov <- if (phylo) list(sp = s$phy)
    bars <- if (phylo) "sp__" else "sp"
    for (family in c("gaussian", "poisson")) {
      response <- if (family == "poisson") "count" else "y"
      form <- function(v) as.formula(paste0(response, " ~ ", v, " + (1 + ", v, " | ", bars, ") + (1 | site)"))
      centered <- qpglmm(form("x"), d, family, cov_ranef = cov)
      for (shift in c(4, 350)) {
        d$z <- d$x + shift
        # (without warnings, e.g. of a large variance of the intercepts at z = 0)
        expect_no_warning(raw <- suppressMessages(pglmm(form("z"), d, family, cov_ranef = cov)))
        # (slightly better for a correlation at 1 or -1, whose bound is wider)
        expect_lt(abs(raw$logLik - centered$logLik), 0.02)
        expect_equal(raw$B[2], centered$B[2], tolerance = 1e-2)
        expect_equal(raw$B.se[2], centered$B.se[2], tolerance = 1e-4)
        expect_equal(unname(fitted(raw)), unname(fitted(centered)), tolerance = 0.01)
        expect_equal(raw$s2r[["z|sp"]], centered$s2r[["x|sp"]], tolerance = 0.02)
        expect_equal(c(pglmm_is_singular(raw)), c(pglmm_is_singular(centered)), ignore_attr = TRUE)
      }
    }
  }
})

test_that("the variance of the intercept and the correlation at x = 0 are those of the shifted covariate", {
  V <- matrix(c(2, 0.4, 0.4, 0.5), 2)
  A <- matrix(c(1, 0, -7, 1), 2) # b0 = c0 - 7 c1
  W <- A %*% V %*% t(A)
  z <- atanh(V[1, 2] / sqrt(V[1, 1] * V[2, 2]))
  at <- phyr:::pglmm_cor_map(V[1, 1], V[2, 2], z, A)
  expect_equal(at$v, diag(W))
  expect_equal(tanh(at$z), W[1, 2] / sqrt(W[1, 1] * W[2, 2]))
  # and back
  back <- phyr:::pglmm_cor_map(at$v[1], at$v[2], at$z, solve(A))
  expect_equal(c(back$v, back$z), c(diag(V), z))
})

test_that("(1 + x | sp) with a covariate 1000 standard deviations from zero is the fit of the centered one", {
  # (the variance of the intercepts at x = 0 was cut at 100^2: log-likelihood 1.4 units too low)
  s <- sim_cor_data(phylo = FALSE)
  for (family in c("gaussian", "poisson")) {
    f <- if (family == "poisson") count ~ x + (1 + x | sp) + (1 | site) else y ~ x + (1 + x | sp) + (1 | site)
    fit <- function(shift) {
      m <- pglmm(f, transform(s$d, x = x + shift), family, add.obs.re = FALSE)
      list(m = m, link = predict(m, type = "link", se.fit = TRUE), slopes = ranef(m, condVar = TRUE)[["x|sp"]])
    }
    centered <- fit(0)
    for (shift in c(1000, -2000)) {
      expect_no_warning(raw <- fit(shift))
      expect_equal(raw$m$logLik, centered$m$logLik, tolerance = 1e-7)
      expect_identical(as.integer(raw$m$convcode), 0L)
      expect_equal(raw$link, centered$link, tolerance = 1e-4)
      expect_equal(raw$slopes, centered$slopes, tolerance = 1e-4)
    }
  }
  # (too far for the likelihood at x = 0, which is not used)
  s <- sim_cor_data()
  f <- count ~ x + (1 + x | sp__) + (1 | site)
  fit <- function(shift) pglmm(f, transform(s$d, x = x + shift), "poisson", cov_ranef = list(sp = s$phy), add.obs.re = FALSE)
  centered <- quiet(fit(0))
  expect_no_warning(far <- suppressMessages(fit(1e6)))
  expect_equal(far$logLik, centered$logLik, tolerance = 1e-6)
  expect_equal(unname(fitted(far)), unname(fitted(centered)), tolerance = 1e-3)
})

test_that("covariates far from zero: profiles, refits and predictions are those of the centered covariate", {
  # (they were computed at x = 0, where the likelihood is not accurate: profile intervals of the
  # variance of the slopes with a limit missing or wrong, and refits of the parametric bootstrap that
  # stopped too early)
  s <- sim_cor_data(seed = 5)
  cov <- list(sp = s$phy)
  known <- s$phy$tip.label[-(1:3)]
  new <- rbind(s$d[s$d$sp %in% s$phy$tip.label[1:3], ], s$d[1:10, ])
  for (family in c("gaussian", "poisson")) {
    f <- if (family == "poisson") count ~ x + (1 + x | sp__) + (1 | site) else y ~ x + (1 + x | sp__) + (1 | site)
    results <- function(shift) {
      d <- transform(s$d, x = x + shift)
      m <- quiet(pglmm(f, d[d$sp %in% known, ], family, cov_ranef = cov, add.obs.re = FALSE))
      refit <- phyr:::pglmm_refitter(m)
      set.seed(1)
      y <- if (family == "poisson") rpois(nrow(m$X), 2) else rnorm(nrow(m$X))
      list(logLik = m$logLik, refit = refit(y),
           ci = quiet(confint(m, parm = c("x|sp__", "1|site"))), lrt = quiet(pglmm_profile_LRT(m, which(names(m$ss) == "x|sp__")))$LR,
           new = quiet(predict(m, transform(new, x = x + shift), type = "link", se.fit = TRUE, allow.new.levels = TRUE, cov_ranef = cov)))
    }
    centered <- results(0)
    for (shift in c(300, -5000)) expect_equal(results(shift), centered, tolerance = 1e-3)
  }
})

test_that("covariates far from zero: standard errors with temporal terms before the correlated pair", {
  # (the position of the correlation counted a shared parameter once for each term: that of
  # another term, or none, was transformed)
  d <- sim_cor_data(phylo = FALSE)$d
  d$year <- as.integer(factor(d$site))
  d$temp <- sin(seq_len(nrow(d)))
  d$month <- rep(1:10, length.out = nrow(d))
  set.seed(1)
  d$y <- d$y + as.vector(arima.sim(list(ar = 0.6), 10))[d$month]
  estimates <- function(f, d, ar1) {
    m <- quiet(pglmm(f, d, cov_ranef = list(year = ar1, month = pglmm_ar1())))
    expect_no_warning({
      link <- predict(m, type = "link", se.fit = TRUE)
      slopes <- ranef(m, condVar = TRUE)[["x|sp"]]
    })
    list(logLik = m$logLik, link = link, slopes = slopes[c("estimate", "se")])
  }
  first <- y ~ x + (1 | year__) + (temp | year__) + (1 + x | sp) + (1 | month__)
  last <- y ~ x + (1 + x | sp) + (1 | year__) + (temp | year__) + (1 | month__)
  for (ar1 in list(pglmm_ar1(), pglmm_ar1(rho = 0.5))) {
    near <- estimates(first, d, ar1)
    for (shift in c(1000, -300)) {
      far <- transform(d, x = x + shift)
      expect_equal(estimates(first, far, ar1), near, tolerance = 1e-4)
      expect_equal(estimates(last, far, ar1), near, tolerance = 1e-4)
    }
  }
})

test_that("covariates far from zero: V, simulations and standard errors of the random effects", {
  # (from the fit at x = 0, whose correlation is bounded, the standard deviations of the simulated
  # responses were 2% off at 1e4 standard deviations, and more than 70% at 1e6)
  s <- sim_cor_data(seed = 41, nsp = 20, nsite = 8)
  results <- function(shift) {
    d <- transform(s$d, x = x + shift)
    m <- quiet(pglmm(y ~ x + (1 + x | sp__) + (1 | site), d, cov_ranef = list(sp = s$phy)))
    sd_of <- function(...) apply(quiet(simulate(m, 20, seed = 1, re.form = NA, ...)), 1, sd)
    r <- ranef(m, condVar = "given")
    # the intercepts at the zero of s$d$x
    list(V = pglmm_iV(m), sim = sd_of(), new = sd_of(newdata = d[1:20, ]), slopes = r[["x|sp__"]]$se,
         m = m, intercepts = r[["1|sp__"]])
  }
  near <- results(0)
  far <- results(-1e6)
  for (what in c("V", "sim", "new", "slopes")) expect_equal(far[[what]], near[[what]], tolerance = 1e-4)
  # (the intercepts so far from the data: only the uncertainty of the slopes)
  expect_equal(far$intercepts$se, 1e6 * far$slopes, tolerance = 1e-3)
  # the standard errors of the intercepts at x = 0 are those of the fit with x as given
  at.zero <- results(30)$m
  direct <- at.zero
  direct$sparse$cor.first <- NULL
  expect_equal(ranef(at.zero, condVar = "given"), ranef(direct, condVar = "given"), tolerance = 1e-5)
})

test_that("a fit with a covariate far from zero moves between the covariate and the centered one", {
  s <- sim_cor_data(phylo = FALSE)
  d <- transform(s$d, x = x + 50)
  for (family in c("gaussian", "poisson")) {
    f <- if (family == "poisson") count ~ x + (1 + x | sp) + (1 | site) else y ~ x + (1 + x | sp) + (1 | site)
    m <- quiet(pglmm(f, d, family, add.obs.re = FALSE))
    m.c <- phyr:::pglmm_cor_centered(m)
    # the same linear predictor, likelihood and covariance matrix of the pair
    expect_equal(as.vector(m.c$sparse$pre$Z %*% m.c$sparse$u), as.vector(m$sparse$pre$Z %*% m$sparse$u))
    slopes <- m$sparse$pre$cols[[2]]
    expect_equal(Matrix::rowSums(m$sparse$pre$Z[, slopes]), d$x, ignore_attr = TRUE)
    expect_equal(Matrix::rowSums(m.c$sparse$pre$Z[, slopes]), d$x - mean(d$x), ignore_attr = TRUE)
    cov_of <- function(m) {
      sds <- sqrt(m$s2r[c("1|sp", "x|sp")])
      outer(sds, sds) * matrix(c(1, m$spatial$cor, m$spatial$cor, 1), 2)
    }
    A <- matrix(c(1, 0, -mean(d$x), 1), 2)
    expect_equal(unname(cov_of(m)), A %*% unname(cov_of(m.c)) %*% t(A), tolerance = 1e-6)
    # (the parts of the setup are those of the correlation)
    expect_equal(phyr:::pglmm_fit_setup(m)$logdetQ, phyr:::pglmm_fit_setup(m.c)$logdetQ -
                   2 * nlevels(factor(d$sp)) * (log(cosh(m.c$spatial$par[[1]])) - log(cosh(m$spatial$par[[1]]))))
    back <- phyr:::pglmm_cor_transform(m.c, list(`1+x|sp` = A))
    expect_equal(back$ss, m$ss)
    expect_equal(back$sparse$u, m$sparse$u)
    # other fits are not changed
    near <- quiet(pglmm(f, s$d, family, add.obs.re = FALSE))
    expect_identical(phyr:::pglmm_cor_centered(near), near)
  }
})

test_that("covariates far from zero: the standard errors are those of the optimum of the estimates", {
  # (the likelihood has two maxima, 0.13 apart)
  d <- sim_cor_data(phylo = FALSE)$d
  set.seed(3)
  d$year <- as.integer(factor(d$site))
  d$temp <- sin(seq_len(nrow(d)))
  d$z <- rnorm(nrow(d))
  d$g <- gl(12, 1, nrow(d))
  u <- matrix(rnorm(24), 12)
  d$y <- d$y + u[d$g, 1] + (0.5 * u[d$g, 1] + u[d$g, 2]) * d$z
  d$x <- d$x + 1000
  m <- quiet(pglmm(y ~ x + z + (1 | year__) + (temp | year__) + (1 + x | sp) + (1 + z | g), d,
                   cov_ranef = list(year = pglmm_ar1())))
  # the standard deviations of the terms without the intercepts of the pairs, whose psi are at the
  # means of x and z
  k <- setdiff(names(m$sparse$theta), c("1|sp", "1|g"))
  at <- match(k, names(m$sparse$theta))
  expect_equal(unname(m$par.cov$psi[at]), unname(m$sparse$theta[k]), tolerance = 1e-3)
  shifted <- phyr:::pglmm_fit_shifter(m)(m$par.cov$psi)
  expect_equal(as.vector(predict(shifted)), as.vector(fitted(m)), tolerance = 1e-3)
})

test_that("bayes = TRUE: a covariate far from zero is an error with correlated terms", {
  s <- sim_cor_data(phylo = FALSE)
  s$d$year <- 2010 + s$d$x
  expect_error(phyr:::pglmm_cor_check_shift(list(c("1|sp", "year|sp")), s$d), "year - mean(year)", fixed = TRUE)
  expect_true(phyr:::pglmm_cor_check_shift(list(c("1|sp", "x|sp")), s$d))
  skip_if_no_inla()
  expect_error(pglmm(y ~ year + (1 + year | sp), s$d, bayes = TRUE), "standard deviations from zero")
})

test_that("covariates with two values far from zero are centered, but not 0/1 or -1/1", {
  shift_of <- function(x) unlist(phyr:::pglmm_cor_shift(list(c("1|sp", "x|sp")), data.frame(x = x)))
  for (x in list(0:1, c(-1, 1), c(0, 5), c(3, 3), 7)) expect_equal(unname(shift_of(x)), c(0, 0))
  expect_equal(unname(shift_of(c(2000, 2001, 2001))), c(6002 / 3, 6002 / 3 / sd(c(0, 1, 1))))
  s <- sim_cor_data(phylo = FALSE)
  d <- s$d[-(1:7), ] # (species with other numbers of rows)
  d$x <- as.numeric(d$x > 0.3)
  for (family in c("gaussian", "poisson")) {
    f <- if (family == "poisson") count ~ x + (1 + x | sp) + (1 | site) else y ~ x + (1 + x | sp) + (1 | site)
    results <- function(shift) {
      far <- transform(d, x = x + shift)
      m <- quiet(pglmm(f, far, family, add.obs.re = FALSE))
      list(logLik = m$logLik, slope = c(m$B[2], m$B.se[2], m$s2r[["x|sp"]]), singular = c(pglmm_is_singular(m)),
           link = predict(m, newdata = far[1:30, ], type = "link", se.fit = TRUE))
    }
    near <- results(0)
    for (shift in c(2000, -2001)) expect_equal(results(shift), near, tolerance = 1e-4, ignore_attr = TRUE)
  }
})

test_that("covariates far from zero: a pair that is singular at the mean of the covariate", {
  s <- sim_cor_data(phylo = FALSE)
  d <- s$d
  singular <- function(d, shift) {
    m <- quiet(pglmm(y ~ x + (1 + x | sp) + (1 | site), transform(d, x = x + shift)))
    list(singular = c(pglmm_is_singular(m)), terms = phyr:::pglmm_boundary_terms(m), m = m)
  }
  x.c <- d$x - mean(d$x)
  # species without intercepts (at the mean), or without slopes
  no.intercepts <- transform(d, y = y - ave(y, sp))
  slopes <- vapply(split(data.frame(y = d$y, x = d$x), d$sp), function(z) coef(lm(y ~ x, z))[[2]], 0)
  no.slopes <- transform(d, y = y - slopes[as.character(sp)] * x.c)
  for (shift in c(0, 2000, -2000)) {
    expect_true(singular(no.intercepts, shift)$singular)
    expect_true(singular(no.slopes, shift)$singular)
    expect_false(singular(d, shift)$singular)
  }
  # the variance of the intercepts at x = 0 is not reported as zero
  far <- singular(no.intercepts, 2000)
  expect_identical(far$terms, "1+x|sp:cor")
  expect_gt(far$m$s2r[["1|sp"]], 1)
  withr_options <- options(phyr.boundary.message = TRUE)
  on.exit(options(withr_options))
  expect_message(phyr:::pglmm_boundary_message(far$m), "far from zero: center it")
})

test_that("covariates far from zero: fits saved and read again", {
  s <- sim_cor_data(phylo = FALSE)
  d <- transform(s$d, x = x + 1000)
  for (family in c("gaussian", "poisson")) {
    f <- if (family == "poisson") count ~ x + (1 + x | sp) + (1 | site) else y ~ x + (1 + x | sp) + (1 | site)
    m <- quiet(pglmm(f, d, family, add.obs.re = FALSE))
    results <- function(m) {
      list(predict(m, d[1:20, ], type = "link", se.fit = TRUE), ranef(m, condVar = TRUE), c(pglmm_is_singular(m)))
    }
    expected <- results(m)
    file <- tempfile(fileext = ".rds")
    saveRDS(m, file)
    expect_equal(results(readRDS(file)), expected)
    unlink(file)
  }
})

test_that("covariates far from zero in other units, e.g. dates in seconds", {
  # (solve() stopped for the matrix of the change of origin)
  d <- sim_cor_data(phylo = FALSE)$d
  results <- function(k) {
    a <- transform(d, x = (x + 2000) * k)
    m <- quiet(pglmm(y ~ x + (1 + x | sp) + (1 | site), a))
    list(m$logLik, m$B.se[2] * k, predict(m, a[1:20, ], type = "link", se.fit = TRUE), ranef(m, condVar = TRUE)[["x|sp"]]$se * k)
  }
  days <- results(1)
  for (k in c(86400, 1e-6)) expect_equal(results(k), days, tolerance = 1e-4)
})

test_that("covariates far from zero: the correlation reported is not limited", {
  # (at the limit of the likelihood, 1 - 1e-10, it was outside of its interval)
  d <- sim_cor_data(phylo = FALSE)$d
  fit <- function(shift) quiet(pglmm(y ~ x + (1 + x | sp) + (1 | site), transform(d, x = x + shift)))
  intercept <- fit(0)$s2r[["1|sp"]]
  for (shift in c(2000, 1e6, -1e6)) {
    m <- fit(shift)
    r <- m$spatial$cor[[1]]
    ci <- suppressMessages(confint(m, parm = "1+x|sp:cor"))
    expect_true(ci[1] < r && r < ci[2])
    # the variance of the values at x = shift, the zero of d$x
    v <- m$s2r[c("1|sp", "x|sp")]
    expect_equal(v[[1]] + shift^2 * v[[2]] + 2 * shift * r * sqrt(prod(v)), intercept, tolerance = 1e-3)
  }
})

test_that("the profile limits of correlations are where the likelihood is cut below its maximum", {
  skip_if_not_installed("lme4")
  # (the search of the lower limit started at a correlation of -1, where the other parameters stayed at a
  # variance of zero, and its tolerance was relative to the estimate: limits too close to the estimate)
  for (seed in c(503, 512, 515, 528)) {
    set.seed(seed)
    d <- data.frame(g = gl(20, 8), x = rnorm(160))
    r <- runif(1, -0.5, 0.7)
    a <- rnorm(20)
    b <- r * a + sqrt(1 - r^2) * rnorm(20)
    d$y <- 0.7 * a[d$g] + 0.5 * b[d$g] * d$x + rnorm(160)
    fit <- qpglmm(y ~ x + (1 + x | g), data = d)
    limit <- quiet(confint(fit, parm = "1+x|g:cor"))[[1]]
    expect_gt(limit, -0.99)
    # deviance with the correlation at the limit, from that of lme4 (theta: Cholesky factor of the
    # covariance matrix relative to the residual variance)
    dev <- lme4::lmer(y ~ x + (1 + x | g), data = d, REML = FALSE, devFunOnly = TRUE)
    at.limit <- function(p) dev(c(exp(p[1]), limit * exp(p[2]), sqrt(1 - limit^2) * exp(p[2])))
    lowest <- min(vapply(list(c(-0.3, -0.7), c(-1.5, -0.7), c(-0.3, -2), c(-4, -0.7)), function(start) {
      optim(start, at.limit, control = list(reltol = 1e-12, maxit = 2000))$value
    }, 1))
    expect_equal(lowest + 2 * as.numeric(logLik(fit)), qchisq(0.95, 1), tolerance = 0.01)
  }
})
