# vcov(), coef(), df.residual(), formula(), update(), anova(), tidy(), glance(),
# and pglmm_profile_LRT() as a likelihood ratio test

methods_data <- function(seed = 3, nsp = 30, nsite = 10) {
  sim_pglmm_data(nsp, nsite, seed, sd_phy = 0, sd_sp = 0.5)
}

test_that("vcov(), coef(), df.residual() and formula() of pglmm fits", {
  dd <- methods_data()
  m <- qpglmm(y ~ x + (1 | sp__) + (1 | site), dd$d, cov_ranef = list(sp = dd$phy))
  expect_equal(coef(m), setNames(as.vector(m$B), c("(Intercept)", "x")))
  expect_equal(unname(sqrt(diag(vcov(m)))), as.vector(m$B.se))
  expect_equal(dimnames(vcov(m)), list(c("(Intercept)", "x"), c("(Intercept)", "x")))
  expect_equal(df.residual(m), nrow(dd$d) - attr(logLik(m), "df"))
  expect_equal(formula(m), y ~ x + (1 | sp__) + (1 | site), ignore_attr = TRUE)
  expect_equal(formula(m, fixed.only = TRUE), y ~ x, ignore_attr = TRUE)
})

test_that("the BIC of the fit is that of stats::BIC() for all code paths", {
  dd <- methods_data()
  cr <- list(sp = dd$phy)
  fits <- list(
    qpglmm(y ~ x + (1 | sp__) + (1 | site), dd$d, cov_ranef = cr),
    qpglmm(y ~ x + (1 | sp__) + (1 | site), dd$d, cov_ranef = cr, sparse = FALSE),
    qpglmm(pa ~ x + (1 | sp__) + (1 | site), dd$d, cov_ranef = cr, family = "binomial", REML = FALSE),
    qpglmm(pa ~ x + (1 | sp__) + (1 | site), dd$d, cov_ranef = cr, family = "binomial", method = "PQL"),
    qpglmm(pa ~ x + (1 | sp__) + (1 | site), dd$d, cov_ranef = cr, family = "binomial", method = "PQL",
           sparse = FALSE)
  )
  for (m in fits) {
    # (PQL fits: the warning of logLik())
    expect_equal(m$BIC, suppressWarnings(BIC(m)))
    expect_equal(m$BIC, -2 * m$logLik + attr(suppressWarnings(logLik(m)), "df") * log(nrow(dd$d)))
  }
})

test_that("update() refits from the call, with the random terms", {
  dd <- methods_data()
  d <- dd$d
  phy <- dd$phy
  m <- qpglmm(y ~ x + (1 | sp__) + (1 | site), d, cov_ranef = list(sp = phy))
  m0 <- quiet(update(m, . ~ . - x))
  expect_equal(formula(m0), y ~ (1 | sp__) + (1 | site), ignore_attr = TRUE)
  expect_equal(names(m0$ss), names(m$ss))
  m1 <- quiet(update(m, REML = FALSE))
  expect_false(m1$REML)
  dc <- data.frame(y = rnorm(30), x = rnorm(30), row.names = phy$tip.label)
  pc <- quiet(pglmm_compare(y ~ x, data = dc, phy = phy))
  expect_equal(formula(quiet(update(pc, . ~ 1))), y ~ 1, ignore_attr = TRUE)
  expect_true(is.call(update(m, REML = FALSE, evaluate = FALSE)))
})

test_that("update() of models fitted inside functions uses their data, as lme4", {
  dd <- methods_data()
  fit <- function(dat) pglmm(y ~ x + (1 | sp) + (1 | site), data = dat)
  m <- quiet(fit(dd$d[dd$d$site != "s1", ]))
  # (update.default() evaluated the call where update() was called: an error,
  # or with a variable of that name there, another data set)
  expect_equal(nobs(quiet(update(m, REML = FALSE))), nobs(m))
  dat <- dd$d
  m1 <- quiet(update(m, REML = FALSE))
  expect_equal(nobs(m1), nobs(m))
  skip_on_cran() # (compares with another package)
  skip_if_not_installed("lme4")
  l <- lme4::lmer(y ~ x + (1 | sp) + (1 | site), dd$d[dd$d$site != "s1", ], REML = FALSE)
  expect_equal(m1$logLik, as.numeric(logLik(l)), tolerance = 1e-6)
})

test_that("anova() and pglmm_boot_LRT() refit with the data of the fits, not with data changed since", {
  dd <- methods_data()
  d <- dd$d
  phy <- dd$phy
  d$w <- runif(nrow(d), 0.5, 2)
  d$x[3] <- NA
  ext <- rnorm(nrow(d)) # a variable of the formula outside the data
  m1 <- qpglmm(y ~ x + ext + (1 | sp__) + (1 | site), d, cov_ranef = list(sp = phy), weights = w,
               subset = site != "s1", na.action = na.exclude, REML = TRUE)
  m0 <- qpglmm(y ~ ext + (1 | sp__) + (1 | site), d, cov_ranef = list(sp = phy), weights = w,
               subset = site != "s1" & !is.na(x), REML = TRUE)
  a <- suppressMessages(anova(m1, m0))
  ml <- qpglmm(y ~ x + ext + (1 | sp__) + (1 | site), d, cov_ranef = list(sp = phy), weights = w,
               subset = site != "s1", REML = FALSE)
  expect_equal(a$logLik[2], ml$logLik, tolerance = 1e-6)
  d$y <- d$y * 10 + 3
  d <- d[1:100, ]
  ext <- ext * 5
  expect_equal(suppressMessages(anova(m1, m0)), a)
  # the refits of the bootstrap from the calls: as those that reuse the setup
  old <- options(phyr.fast_refit = FALSE)
  on.exit(options(old))
  b1 <- pglmm_boot_LRT(m1, m0, nsim = 3, seed = 1)
  options(phyr.fast_refit = TRUE)
  b2 <- pglmm_boot_LRT(m1, m0, nsim = 3, seed = 1)
  expect_equal(b1$stat.sim, b2$stat.sim, tolerance = 1e-5)
  # random.effects lists are refitted from the data of the call: an error if
  # it has changed
  d <- dd$d
  re <- list(sp = list(1, sp = factor(d$sp), covar = diag(30)),
             site = list(1, site = factor(d$site), covar = diag(10)))
  # (pglmm() called directly: qpglmm() passes the data through ..., and its
  # call keeps their values)
  r1 <- quiet(pglmm(y ~ x, d, random.effects = re, REML = TRUE))
  r0 <- quiet(pglmm(y ~ 1, d, random.effects = re, REML = TRUE))
  expect_true(is.finite(suppressMessages(anova(r1, r0))$Chisq[2]))
  d$y <- d$y + 1
  expect_error(suppressMessages(anova(r1, r0)), "changed since it was fitted")
})

test_that("anova() gives likelihood ratio tests, refitting REML fits when needed", {
  dd <- methods_data()
  d <- dd$d
  phy <- dd$phy
  m <- qpglmm(y ~ x + (1 | sp__) + (1 | site), d, cov_ranef = list(sp = phy), REML = TRUE)
  m1 <- qpglmm(y ~ x + (1 | sp) + (1 | site), d, REML = TRUE)
  a <- anova(m1, m)
  expect_s3_class(a, "anova")
  expect_identical(rownames(a), c("m1", "m"))
  # models given as objects (do.call()) are named MODEL1, ... (the row names
  # were the deparsed fits)
  expect_identical(rownames(do.call(anova, list(m1, m))), c("MODEL1", "MODEL2"))
  expect_equal(a$npar, c(5, 6))
  expect_equal(a$logLik, c(m1$logLik, m$logLik))
  expect_equal(a$Chisq[2], 2 * (m$logLik - m1$logLik))
  # the same as the profile likelihood ratio test of 1|sp__
  lrt <- pglmm_profile_LRT(m, re.number = which(names(m$ss) == "1|sp__"))
  expect_equal(lrt$LR, max(a$Chisq[2], 0), tolerance = 1e-5)
  # different fixed effects: refitted by ML
  m0 <- qpglmm(y ~ 1 + (1 | sp__) + (1 | site), d, cov_ranef = list(sp = phy), REML = TRUE)
  expect_message(a <- anova(m0, m), "refitting")
  ml <- qpglmm(y ~ x + (1 | sp__) + (1 | site), d, cov_ranef = list(sp = phy), REML = FALSE)
  expect_equal(a$logLik[2], ml$logLik, tolerance = 1e-6)
  expect_warning(anova(m0, m, refit = FALSE), "not comparable")
  expect_error(anova(m), "two or more")
  pql <- qpglmm(pa ~ x + (1 | sp__) + (1 | site), d, family = "binomial",
                cov_ranef = list(sp = phy), method = "PQL", REML = TRUE)
  lap <- qpglmm(pa ~ x + (1 | sp__) + (1 | site), d, family = "binomial", cov_ranef = list(sp = phy), REML = TRUE)
  expect_error(anova(pql, lap), "Laplace")
  expect_error(anova(lap, m), "same data")
})

test_that("pglmm_profile_LRT() of Laplace fits re-estimates the other parameters", {
  dd <- methods_data()
  d <- dd$d
  phy <- dd$phy
  m <- qpglmm(pa ~ x + (1 | sp__) + (1 | site), d, family = "binomial",
              cov_ranef = list(sp = phy), REML = FALSE, add.obs.re = FALSE)
  m0 <- qpglmm(pa ~ x + (1 | sp__), d, family = "binomial",
               cov_ranef = list(sp = phy), REML = FALSE, add.obs.re = FALSE)
  lrt <- pglmm_profile_LRT(m, re.number = which(names(m$ss) == "1|site"))
  expect_equal(lrt$LR, 2 * (m$logLik - m0$logLik), tolerance = 1e-4)
  expect_equal(lrt$Pr, pchisq(lrt$LR, 1, lower.tail = FALSE) / 2)
  expect_equal(lrt$method, "profile")
})

test_that("tidy() and glance()", {
  dd <- methods_data()
  m <- qpglmm(y ~ x + (1 | sp__) + (1 | site), dd$d, cov_ranef = list(sp = dd$phy))
  td <- tidy(m)
  expect_equal(td$effect, c("fixed", "fixed", rep("ran_pars", 4)))
  expect_equal(td$term[1:2], c("(Intercept)", "x"))
  expect_equal(td$group[3:6], rownames(VarCorr(m)))
  expect_equal(td$estimate, c(as.vector(m$B), VarCorr(m)$Variance))
  expect_equal(td$std.error[1:2], as.vector(m$B.se))
  expect_equal(nrow(tidy(m, effects = "fixed")), 2)
  tc <- tidy(m, effects = "fixed", conf.int = TRUE)
  expect_equal(unname(as.matrix(tc[, c("conf.low", "conf.high")])),
               unname(confint(m, parm = "fixed")))
  gl <- glance(m)
  expect_equal(gl$nobs, nrow(dd$d))
  expect_equal(gl$logLik, m$logLik)
  expect_equal(gl$sigma, sqrt(m$s2resid[[1]]))
  expect_equal(gl$df.residual, df.residual(m))
})

test_that("mice::pool() combines fits with several trees", {
  skip_on_cran()
  skip_if_not_installed("mice")
  dd <- methods_data(nsite = 5)
  trees <- c(list(dd$phy), replicate(2, ape::rcoal(30, tip.label = dd$phy$tip.label), simplify = FALSE))
  fits <- lapply(trees, function(tr) {
    qpglmm(y ~ x + (1 | sp__) + (1 | site), dd$d, cov_ranef = list(sp = tr))
  })
  s <- summary(mice::pool(mice::as.mira(fits)))
  expect_equal(as.character(s$term), c("(Intercept)", "x"))
  expect_equal(s$estimate, unname(rowMeans(sapply(fits, coef))))
})

test_that("anova() refits REML fits when the other models are fitted by ML", {
  dd <- methods_data()
  cr <- list(sp = dd$phy)
  m1 <- qpglmm(y ~ x + (1 | sp__) + (1 | site), dd$d, cov_ranef = cr, REML = TRUE)
  m0 <- qpglmm(y ~ x + (1 | site), dd$d, REML = FALSE)
  m1ml <- qpglmm(y ~ x + (1 | sp__) + (1 | site), dd$d, cov_ranef = cr, REML = FALSE)
  a <- suppressMessages(anova(m1, m0))
  expect_equal(a$logLik, c(logLik(m0), logLik(m1ml)), ignore_attr = TRUE)
  expect_message(anova(m1, m0), "refitting")
  expect_warning(anova(m1, m0, refit = FALSE), "not comparable")
})

test_that("the number of parameters is stored in the fit, and nobs() counts the rows used", {
  set.seed(8)
  d <- data.frame(sp = rep(paste0("sp", 1:10), 6), site = rep(paste0("s", 1:6), each = 10))
  d$x <- rnorm(60)
  d$y <- rnorm(60)
  d$cnt <- rpois(60, 2)
  d$x[1:3] <- NA
  for (m in list(qpglmm(y ~ x + (1 | sp) + (1 | site), d),
                 qpglmm(y ~ x + (1 | sp) + (1 | site), d, sparse = FALSE),
                 qpglmm(cnt ~ x + (1 | sp) + (1 | site), d, family = "poisson"),
                 qpglmm(cnt ~ x + (1 | sp) + (1 | site), d, family = "poisson", method = "PQL"))) {
    ll <- suppressWarnings(logLik(m))
    expect_equal(attr(ll, "df"), m$df)
    expect_equal(stats::AIC(ll), m$AIC)
    expect_equal(nobs(m), 57)
    expect_equal(attr(ll, "nobs"), 57)
    expect_equal(df.residual(m), 57 - m$df)
  }
  # fits of older versions of phyr, without df: from AIC
  m$df <- NULL
  expect_equal(attr(suppressWarnings(logLik(m)), "df"), round((m$AIC + 2 * m$logLik) / 2))
})

test_that("tidy(labels = \"broom.mixed\") labels the random terms as broom.mixed", {
  set.seed(1)
  d <- data.frame(sp = factor(rep(letters[1:10], each = 6)), site = factor(rep(1:6, 10)))
  d$x <- rnorm(60)
  d$y <- d$x + rnorm(10)[d$sp] + rnorm(60)
  m <- suppressMessages(pglmm(y ~ x + (1 | sp) + (0 + x | sp) + (1 | site), d, REML = FALSE))
  tb <- tidy(m, labels = "broom.mixed")
  r <- tb[tb$effect == "ran_pars", ]
  expect_equal(r$group, c("sp", "sp", "site", "Residual"))
  expect_equal(r$term, c("sd__(Intercept)", "sd__x", "sd__(Intercept)", "sd__Observation"))
  expect_equal(r$estimate, sqrt(tidy(m, effects = "ran_pars")$estimate))
  skip_on_cran() # (compares with another package)
  skip_if_not_installed("broom.mixed")
  skip_if_not_installed("lme4")
  bm <- broom.mixed::tidy(lme4::lmer(y ~ x + (1 | sp) + (0 + x | sp) + (1 | site), d, REML = FALSE))
  bm <- bm[bm$effect == "ran_pars", ]
  expect_equal(r$term, bm$term)
  expect_equal(r$estimate, bm$estimate, tolerance = 1e-3)
})

test_that("AIC() and BIC() warn about REML fits that cannot be compared", {
  d <- methods_data()$d
  d$x2 <- rnorm(nrow(d))
  fit <- function(form, ...) qpglmm(form, d, ...)
  small <- fit(y ~ x + (1 | sp), REML = TRUE)
  large <- fit(y ~ x + x2 + (1 | sp), REML = TRUE)
  other.re <- fit(y ~ x + (1 | sp) + (1 | site), REML = TRUE)
  small.ml <- fit(y ~ x + (1 | sp))
  large.ml <- fit(y ~ x + x2 + (1 | sp))
  for (criterion in list(AIC, BIC)) {
    # (no warning before)
    expect_warning(criterion(small, large), "different fixed effects are not comparable")
    expect_warning(criterion(small, small.ml), "log-likelihoods (REML = FALSE) are not comparable", fixed = TRUE)
    expect_silent(criterion(small, other.re))
    expect_silent(criterion(small.ml, large.ml))
    expect_silent(criterion(small))
    expect_silent(criterion(small.ml, lm(y ~ x, d)))
  }
  expect_warning(AIC(small, large), "nor are their AIC")
  # the values and the names of the models, as stats::AIC()
  tab <- AIC(small.ml, large.ml)
  expect_equal(tab, data.frame(df = c(small.ml$df, large.ml$df), AIC = c(small.ml$AIC, large.ml$AIC),
                               row.names = c("small.ml", "large.ml")))
  expect_equal(rownames(BIC(small.ml, large.ml)), c("small.ml", "large.ml"))
  expect_equal(BIC(small.ml, large.ml)$BIC, c(small.ml$BIC, large.ml$BIC))
  expect_equal(AIC(small.ml, k = 3), small.ml$AIC + small.ml$df)
  expect_equal(AIC(small.ml, large.ml, k = 3)$AIC, tab$AIC + tab$df)
  expect_equal(AIC(small), small$AIC)
})

test_that("weights() gives the prior weights, and extractAIC() lets drop1() and step() compare fixed effects", {
  dd <- methods_data()
  d <- dd$d
  d$x2 <- rnorm(nrow(d))
  w <- runif(nrow(d), 0.5, 2)
  m <- qpglmm(y ~ x + x2 + (1 | sp) + (1 | site), d, weights = w, REML = FALSE)
  # (weights() was NULL)
  expect_equal(weights(m), w)
  expect_equal(weights(qpglmm(y ~ x + (1 | sp) + (1 | site), d, REML = TRUE)), rep(1, nrow(d)))
  # binomial proportions: the numbers of trials
  d$n <- rep(1:3, length.out = nrow(d))
  d$prop <- rbinom(nrow(d), d$n, 0.4) / d$n
  mb <- qpglmm(prop ~ x + (1 | sp) + (1 | site), d, "binomial", weights = n, REML = TRUE)
  expect_equal(weights(mb), d$n)
  # (no applicable method for 'extractAIC')
  expect_equal(extractAIC(m), c(6, AIC(m)))
  expect_equal(extractAIC(m, k = log(nobs(m)))[2], BIC(m))
  dr <- drop1(m, test = "Chisq")
  m1 <- qpglmm(y ~ x + (1 | sp) + (1 | site), d, weights = w, REML = FALSE)
  expect_equal(dr["x2", "AIC"], AIC(m1))
  expect_equal(dr["x2", "LRT"], 2 * (m$logLik - m1$logLik))
  expect_identical(attr(terms(formula(step(m, trace = 0))), "term.labels")[1], "x")
  mr <- qpglmm(y ~ x + (1 | sp) + (1 | site), d, REML = TRUE)
  expect_error(extractAIC(mr), "The model was fitted by REML.*update\\(fit, REML = FALSE\\)")
  expect_error(drop1(mr), "The model was fitted by REML")
  # the refit that the message suggests
  expect_equal(extractAIC(update(mr, REML = FALSE))[2],
               AIC(qpglmm(y ~ x + (1 | sp) + (1 | site), d, REML = FALSE)))
  expect_error(extractAIC(qpglmm(pa ~ x + (1 | sp) + (1 | site), d, "binomial", method = "PQL", REML = FALSE)),
               "Laplace")
})

test_that("logLik(), AIC(), glance() and print() of PQL fits say that the log-likelihood cannot compare models", {
  dd <- methods_data()
  pql <- qpglmm(pa ~ x + (1 | sp) + (1 | site), dd$d, family = "binomial", method = "PQL")
  expect_output(print(pql), "PQL: the log-likelihood of the gaussian model of the working response")
  expect_warning(gl <- glance(pql), "cannot be used to compare models")
  expect_equal(gl$logLik, pql$logLik)
  expect_warning(logLik(pql), "cannot be used to compare models")
  expect_warning(AIC(pql), "cannot be used to compare models")
  expect_no_warning(df.residual(pql))
  lap <- qpglmm(pa ~ x + (1 | sp) + (1 | site), dd$d, family = "binomial")
  expect_no_warning(glance(lap))
  expect_no_warning(logLik(lap))
  expect_false(any(grepl("PQL:", capture.output(print(lap)))))
})

test_that("na.action = na.exclude pads the values of the data with NA, as lm()", {
  dd <- methods_data(nsp = 12, nsite = 6)
  d <- dd$d
  rownames(d) <- paste0("r", seq_len(nrow(d)))
  d$x[c(3, 17)] <- NA
  d$y[40] <- NA
  d$pa[40] <- NA
  miss <- c(3L, 17L, 40L)
  cr <- list(sp = dd$phy)
  # lm(): the reference behaviour
  l <- lm(y ~ x, d, na.action = na.exclude)
  expect_identical(unclass(l$na.action), setNames(miss, paste0("r", miss)))
  fits <- list(
    list(y ~ x + (1 | sp__) + (1 | site)),
    list(y ~ x + (1 | sp__) + (1 | site), sparse = FALSE),
    list(pa ~ x + (1 | sp__) + (1 | site), family = "binomial"),
    list(pa ~ x + (1 | sp__) + (1 | site), family = "binomial", method = "PQL"),
    list(pa ~ x + (1 | sp__) + (1 | site), family = "binomial", method = "PQL", sparse = FALSE)
  )
  for (a in fits) {
    m0 <- do.call(qpglmm, c(a, list(data = d, cov_ranef = cr)))
    m <- do.call(qpglmm, c(a, list(data = d, cov_ranef = cr, na.action = na.exclude)))
    expect_s3_class(m0$na.action, "omit")
    expect_identical(unclass(m0$na.action), unclass(l$na.action))
    expect_s3_class(m$na.action, "exclude")
    expect_equal(m$B, m0$B)
    expect_equal(m$logLik, m0$logLik)
    for (v in list(residuals(m), fitted(m), as.vector(predict(m)), as.vector(predict(m, type = "response")))) {
      expect_length(v, nrow(d))
      expect_true(all(is.na(v[miss])))
      expect_false(anyNA(v[-miss]))
    }
    expect_equal(residuals(m)[-miss], residuals(m0))
    expect_equal(fitted(m)[-miss], fitted(m0))
    expect_equal(predict(m)[-miss, , drop = FALSE], predict(m0), ignore_attr = TRUE)
    set.seed(1)
    s0 <- simulate(m0, nsim = 2)
    set.seed(1)
    s <- simulate(m, nsim = 2)
    expect_equal(nrow(s), nrow(d))
    expect_true(all(is.na(as.matrix(s)[miss, ])))
    expect_equal(as.matrix(s)[-miss, ], as.matrix(s0), ignore_attr = TRUE)
    # (with newdata: the rows of newdata)
    expect_length(predict(m, newdata = d[1:5, ]), 5)
  }
  # with se.fit, the fit and its standard errors
  p <- predict(m, se.fit = TRUE, re.form = NA)
  expect_equal(nrow(p$fit), nrow(d))
  expect_length(p$se.fit, nrow(d))
  expect_true(all(is.na(p$se.fit[miss])))
  # the rows of the predictions are named as the rows of data
  expect_identical(rownames(predict(m, re.form = NA, se.fit = TRUE)$fit), rownames(d))

  # na.fail: an error before the fit; no error without missing values
  expect_error(pglmm(y ~ x + (1 | sp__), data = d, cov_ranef = cr, na.action = na.fail),
               "na.action = na.fail: 3 rows of the data have missing values \\(in y, x\\)")
  expect_error(pglmm(y ~ x + (1 | sp__), data = d, cov_ranef = cr, na.action = "na.fail"), "na.fail")
  m <- qpglmm(y ~ x + (1 | sp__), data = dd$d, cov_ranef = cr, na.action = na.fail)
  expect_null(m$na.action)
  expect_error(pglmm(y ~ x + (1 | sp__), data = d, cov_ranef = cr, na.action = na.pass),
               "na.action should be na.omit")
  # the name of the function, and update()
  m <- qpglmm(y ~ x + (1 | sp__), data = d, cov_ranef = cr, na.action = "na.exclude")
  expect_s3_class(m$na.action, "exclude")
  expect_s3_class(quiet(update(m, . ~ . + (1 | site)))$na.action, "exclude")
  expect_s3_class(quiet(update(m, na.action = na.omit))$na.action, "omit")

  # random.effects lists
  sp <- factor(d$sp)
  re <- list(list(1, sp = sp, covar = diag(nlevels(sp))))
  m <- quiet(pglmm(y ~ x, data = d, random.effects = re, na.action = na.exclude))
  expect_length(residuals(m), nrow(d))
  expect_true(all(is.na(residuals(m)[miss])))
  expect_error(quiet(pglmm(y ~ x, data = d, random.effects = re, na.action = na.fail)), "na.fail")

  # bootstrap test of a model with na.exclude (simulations of the rows of the fit)
  mb <- qpglmm(y ~ x + (1 | sp__) + (1 | site), data = d, cov_ranef = cr, na.action = na.exclude,
               REML = FALSE)
  mr <- qpglmm(y ~ x + (1 | sp__), data = d, cov_ranef = cr, na.action = na.exclude, REML = FALSE)
  b <- quiet(pglmm_boot_LRT(mb, mr, nsim = 3, seed = 1))
  expect_identical(b$n.failed, 0L)
})

test_that("na.action of pglmm_compare(): species in the order of the rows of the data", {
  set.seed(5)
  phy <- ape::rcoal(25, tip.label = paste0("t", 1:25))
  d <- data.frame(x = rnorm(25), row.names = sample(phy$tip.label))
  d$y <- d$x + rnorm(25)
  d$x[c(2, 9)] <- NA
  z0 <- quiet(pglmm_compare(y ~ x, data = d, phy = phy))
  z <- quiet(pglmm_compare(y ~ x, data = d, phy = phy, na.action = na.exclude))
  expect_identical(unclass(z0$na.action), setNames(c(2L, 9L), rownames(d)[c(2, 9)]))
  expect_s3_class(z$na.action, "exclude")
  r <- residuals(z)
  expect_identical(names(r), rownames(d))
  expect_true(all(is.na(r[c(2, 9)])))
  expect_equal(r[-c(2, 9)], residuals(z0))
  expect_identical(names(fitted(z)), rownames(d))
  expect_identical(rownames(predict(z)), rownames(d))
  expect_equal(nrow(simulate(z, 2)), 25)
  expect_error(quiet(pglmm_compare(y ~ x, data = d, phy = phy, na.action = na.fail)), "na.fail")
})

test_that("na.action = na.exclude with bayes = TRUE", {
  skip_on_cran()
  skip_if_no_inla()
  dd <- methods_data(nsp = 10, nsite = 5)
  d <- dd$d
  d$y[c(4, 20)] <- NA
  for (sparse in c(TRUE, FALSE)) {
    m <- qpglmm(y ~ x + (1 | sp__) + (1 | site), data = d, cov_ranef = list(sp = dd$phy), bayes = TRUE,
                sparse = sparse, na.action = na.exclude)
    expect_identical(unclass(m$na.action), setNames(c(4L, 20L), c("4", "20")))
    for (v in list(residuals(m), fitted(m), as.vector(predict(m)), simulate(m, 2)[, 1])) {
      expect_length(v, nrow(d))
      expect_true(all(is.na(v[c(4, 20)])))
      expect_false(anyNA(v[-c(4, 20)]))
    }
  }
})

test_that("lme4 conventions: names, weights(), predict(na.action), missing levels, vcov(full)", {
  set.seed(1)
  d <- data.frame(sp = rep(letters[1:10], 8), site = rep(paste0("s", 1:8), each = 10), x = rnorm(80))
  d$y <- rnorm(80)
  d$n <- sample(2:6, 80, TRUE)
  d$k <- rbinom(80, d$n, 0.4)
  rownames(d) <- paste0("r", 1:80)
  d$x[3] <- NA
  m <- quiet(pglmm(y ~ x + (1 | sp) + (1 | site), d, na.action = na.exclude, REML = TRUE))
  # fitted values and residuals named by the rows of the data, padded
  expect_equal(names(fitted(m)), rownames(d))
  expect_equal(names(residuals(m)), rownames(d))
  expect_length(weights(m), 80)
  expect_true(is.na(weights(m)[3]))
  # binomial models: the numbers of trials (also of cbind())
  b <- quiet(pglmm(cbind(k, n - k) ~ 1 + (1 | sp), d, family = "binomial", REML = TRUE))
  expect_equal(unname(weights(b)), d$n)
  # predict(newdata): na.action, and missing levels with allow.new.levels
  nd <- d[1:6, ]
  nd$site[2] <- NA
  expect_equal(rownames(predict(m, newdata = nd, na.action = na.omit)), c("r1", "r4", "r5", "r6"))
  expect_error(predict(m, newdata = nd, na.action = na.fail), "missing values")
  p <- predict(m, newdata = nd, allow.new.levels = TRUE)
  expect_true(is.finite(p["r2", 1]) && is.na(p["r3", 1]))
  expect_equal(p["r2", 1], predict(m, newdata = nd[2, ], re.form = ~ (1 | sp))[, 1])
  expect_error(model.matrix(m, type = "random"), "fixed effects only")
  expect_warning(confint(m, parm = "fixed", method = "Wald"), "method is not used")
  expect_warning(vcov(m, full = TRUE), "only the covariance matrix")
  expect_equal(nobs(quiet(pglmm(y ~ x + (1 | sp) + (1 | site), d, subset = TRUE, REML = TRUE))), 79)
  # (logical variables with contrasts: no warning in predict())
  d$lg <- !is.na(d$x) & d$x > 0
  mc <- quiet(pglmm(y ~ lg + (1 | sp) + (1 | site), d, contrasts = list(lg = "contr.sum"), REML = TRUE))
  expect_silent(predict(mc, newdata = d[4:6, ], re.form = NA))
  skip_on_cran() # (compares with another package)
  skip_if_not_installed("lme4")
  l <- lme4::lmer(y ~ x + (1 | sp) + (1 | site), d, na.action = na.exclude)
  expect_equal(predict(m, newdata = nd, allow.new.levels = TRUE)[, 1],
               predict(l, newdata = nd, allow.new.levels = TRUE), tolerance = 1e-4)
})

test_that("vcov(full = TRUE) of zero-inflated models: with the coefficients of zero inflation", {
  skip_on_cran() # (compares with another package)
  skip_if_not_installed("glmmTMB")
  S <- local({
    e <- new.env()
    utils::data("Salamanders", package = "glmmTMB", envir = e)
    e$Salamanders
  })
  p <- qpglmm(count ~ mined + (1 | site), S, family = "zeroinflated.poisson", ziformula = ~mined,
              REML = FALSE, add.obs.re = FALSE)
  g <- glmmTMB::glmmTMB(count ~ mined + (1 | site), S, family = poisson, ziformula = ~mined)
  V <- vcov(p, full = TRUE)
  expect_equal(rownames(V), c("(Intercept)", "minedno", "zi~(Intercept)", "zi~minedno"))
  expect_equal(unname(V), unname(vcov(g, full = TRUE)[1:4, 1:4]), tolerance = 1e-3)
})

test_that("update() evaluates the call once, where its data are found, and shows the error of the fit", {
  dd <- methods_data(nsp = 10, nsite = 5)
  f <- function(d, phy) {
    dloc <- d
    ploc <- phy
    quiet(pglmm(y ~ x + (1 | sp__) + (1 | site), data = dloc, cov_ranef = list(sp = ploc)))
  }
  m <- f(dd$d, dd$phy)
  expect_identical(m$call$data, quote(dloc))
  # (the error of the fit, not that of the data not found elsewhere)
  expect_error(update(m, family = "nonsense"), "nonsense")
  # data of the caller
  g <- function(m) {
    d2 <- dd$d[1:30, ]
    ploc <- dd$phy
    quiet(update(m, data = d2))
  }
  expect_equal(nrow(g(m)$data), 30)
  expect_equal(nrow(quiet(update(m, REML = FALSE))$data), nrow(dd$d))
})

test_that("summary(digits) and print(digits) apply to the table of the fixed effects", {
  dd <- methods_data(nsp = 10, nsite = 5)
  m <- qpglmm(y ~ x + (1 | sp__) + (1 | site), dd$d, cov_ranef = list(sp = dd$phy))
  fixed_lines <- function(out) out[(grep("^Fixed effects", out) + 2):length(out)]
  est <- format(fixef(m)[2, 1], digits = 7)
  expect_true(any(grepl(est, fixed_lines(capture.output(summary(m, digits = 7))), fixed = TRUE)))
  expect_false(any(grepl(est, fixed_lines(capture.output(summary(m, digits = 2))), fixed = TRUE)))
  expect_false(any(grepl(est, fixed_lines(capture.output(print(m, digits = 2))), fixed = TRUE)))
  dc <- data.frame(y = rnorm(10), x = rnorm(10), row.names = dd$phy$tip.label)
  pc <- quiet(pglmm_compare(y ~ x, data = dc, phy = dd$phy))
  est <- format(fixef(pc)[2, 1], digits = 7)
  expect_true(any(grepl(est, fixed_lines(capture.output(summary(pc, digits = 7))), fixed = TRUE)))
  expect_false(any(grepl(est, fixed_lines(capture.output(summary(pc, digits = 2))), fixed = TRUE)))
})

test_that("sigma() and deviance()", {
  skip_on_cran() # (compares with another package)
  set.seed(3)
  d <- data.frame(sp = rep(paste0("sp", 1:10), 6), site = rep(paste0("s", 1:6), each = 10))
  d$y <- rnorm(60, sd = 2)
  d$cnt <- rpois(60, 3)
  m <- qpglmm(y ~ 1 + (1 | sp) + (1 | site), d, REML = FALSE)
  expect_equal(sigma(m), sqrt(as.numeric(m$s2resid)))
  expect_equal(deviance(m), -2 * as.numeric(logLik(m)))
  expect_equal(glance(m)$sigma, sigma(m))
  mp <- qpglmm(cnt ~ 1 + (1 | sp) + (1 | site), d, family = "poisson")
  expect_equal(sigma(mp), 1)
  if (requireNamespace("lme4", quietly = TRUE)) {
    ml <- lme4::lmer(y ~ 1 + (1 | sp) + (1 | site), d, REML = FALSE)
    expect_equal(sigma(m), sigma(ml), tolerance = 1e-5)
    expect_equal(deviance(m), deviance(ml), tolerance = 1e-6)
  }
})

test_that("the results have the same form for all the code paths", {
  set.seed(2)
  d <- data.frame(sp = rep(paste0("sp", 1:8), 5), site = rep(paste0("s", 1:5), each = 8))
  d$x <- rnorm(40)
  d$y <- d$x + rnorm(40)
  for (sp in c(TRUE, FALSE)) {
    m <- qpglmm(y ~ x + (1 | sp) + (1 | site), d, sparse = sp, optimizer = "bobyqa")
    expect_identical(m$convcode, 0)
    expect_identical(m$s2n, numeric(0))
    expect_identical(rownames(m$B.se), c("(Intercept)", "x"))
    expect_identical(dimnames(m$B.cov), list(c("(Intercept)", "x"), c("(Intercept)", "x")))
  }
})

test_that("anova() warns when a model has a lower likelihood than one with less terms", {
  set.seed(1)
  d <- data.frame(g = rep(letters[1:8], each = 6), h = rep(LETTERS[1:6], 8), x = rnorm(48))
  d$y <- d$x + rnorm(8)[rep(1:8, each = 6)] + rnorm(48)
  m1 <- pglmm(y ~ x + (1 | g), data = d, REML = FALSE)
  m2 <- suppressMessages(pglmm(y ~ x + (1 | g) + (1 | h), data = d, REML = FALSE))
  expect_no_warning(anova(m1, m2))
  m2$logLik <- m1$logLik - 0.5
  expect_warning(anova(m1, m2), "local optimum")
})

test_that("tidy(exponentiate = TRUE) and tidy(effects = \"ran_vals\") give the values of broom.mixed", {
  skip_on_cran()
  skip_if_not_installed("lme4")
  skip_if_not_installed("broom.mixed")
  set.seed(5)
  d <- expand.grid(sp = paste0("t", 1:20), site = paste0("s", 1:8), stringsAsFactors = FALSE)
  d$x <- rnorm(nrow(d))
  d$n <- rpois(nrow(d), exp(0.5 + 0.3 * d$x + rnorm(20, 0, 0.5)[match(d$sp, unique(d$sp))] +
                              rnorm(8, 0, 0.4)[match(d$site, unique(d$site))]))
  m <- qpglmm(n ~ x + (1 | sp) + (1 | site), data = d, family = "poisson", REML = FALSE, add.obs.re = FALSE)
  l <- lme4::glmer(n ~ x + (1 | sp) + (1 | site), data = d, family = poisson)
  cols <- c("estimate", "std.error", "statistic", "p.value", "conf.low", "conf.high")
  tm <- tidy(m, effects = "fixed", conf.int = TRUE, exponentiate = TRUE)
  tl <- as.data.frame(broom.mixed::tidy(l, effects = "fixed", conf.int = TRUE, exponentiate = TRUE))
  expect_equal(tm[cols], tl[cols], tolerance = 1e-3)
  # the random terms are not exponentiated
  expect_equal(tidy(m, exponentiate = TRUE)$estimate[3:4], VarCorr(m)$Variance[1:2])

  rm <- tidy(m, effects = "ran_vals", conf.int = TRUE, labels = "broom.mixed")
  rl <- as.data.frame(broom.mixed::tidy(l, effects = "ran_vals", conf.int = TRUE))
  i <- match(paste(rl$group, rl$level), paste(rm$group, rm$level))
  expect_false(anyNA(i))
  expect_equal(rm$estimate[i], rl$estimate, tolerance = 1e-3)
  # (the standard deviations of lme4 leave out the uncertainty of the fixed effects)
  expect_true(all(rm$std.error[i] > 0.95 * rl$std.error))
  expect_equal(rm$conf.low, rm$estimate - qnorm(0.975) * rm$std.error)
  expect_equal(rm$conf.high, rm$estimate + qnorm(0.975) * rm$std.error)
  expect_equal(nrow(tidy(m, effects = c("fixed", "ran_vals"))), 2 + 28)

  a <- augment(m)
  al <- as.data.frame(suppressWarnings(broom.mixed::augment(l)))
  expect_equal(a$.fitted, al$.fitted, tolerance = 1e-3)
  expect_equal(a$.resid, al$.resid, tolerance = 1e-3)
  expect_equal(a$.fixed, al$.fixed, tolerance = 1e-3)
})

test_that("augment() with missing values, other data and new data", {
  d <- data.frame(sp = rep(paste0("t", 1:10), 4), site = rep(paste0("s", 1:4), each = 10))
  set.seed(6)
  d$x <- rnorm(40)
  d$other <- seq_len(40)
  d$y <- d$x + rnorm(10)[match(d$sp, unique(d$sp))] + rnorm(40)
  d$y[3] <- NA
  for (na in c("na.omit", "na.exclude")) {
    m <- qpglmm(y ~ x + (1 | sp), data = d, na.action = na)
    a <- augment(m, se_fit = TRUE)
    expect_equal(a$y, d$y[-3])
    expect_equal(a$.fitted + a$.resid, d$y[-3])
    expect_true(all(a$.se.fit > 0))
  }
  expect_equal(augment(m, data = d[-3, ])$other, d$other[-3])
  expect_error(augment(m, data = d), "newdata")
  nd <- data.frame(sp = "t1", x = 0:1)
  expect_equal(augment(m, newdata = nd)$.fitted, unname(predict(m, newdata = nd)[, 1]))
})

test_that("augment(newdata) with rows left out by na.action", {
  d <- sim_pglmm_data()$d
  m <- qpglmm(y ~ x + (1 | sp), d)
  for (x in list(c(1, NA, 3, NA), c(1, 2, NA, 4), 1:4)) {
    nd <- d[1:4, ]
    nd$x <- x
    a <- augment(m, newdata = nd, na.action = na.omit, se_fit = TRUE)
    p <- predict(m, newdata = nd[!is.na(x), ], se.fit = TRUE)
    expect_equal(a$x, x[!is.na(x)])
    expect_equal(a$.fitted, as.vector(p$fit[, 1]))
    expect_equal(a$.se.fit, as.vector(p$se.fit))
    b <- augment(m, newdata = nd, na.action = na.pass)
    expect_equal(is.na(b$.fitted), is.na(x))
  }
})

test_that("update() replaces and removes the argument offset", {
  s <- sim_pglmm_data()
  d <- s$d
  set.seed(1)
  d$o <- rnorm(nrow(d))
  d$p <- rnorm(nrow(d))
  v <- d$p
  m <- qpglmm(y ~ x + (1 | sp), d, offset = o)
  same <- function(a, b) expect_equal(logLik(a), logLik(b), tolerance = 1e-8)
  m.p <- qpglmm(y ~ x + (1 | sp), d, offset = p)
  m.0 <- qpglmm(y ~ x + (1 | sp), d)
  same(quiet(update(m)), m)
  same(quiet(update(m, offset = p)), m.p)
  same(quiet(update(m, offset = v)), m.p)
  same(quiet(update(m, offset = NULL)), m.0)
  same(quiet(update(quiet(update(m, offset = p)), offset = NULL)), m.0)
  same(quiet(update(m, . ~ . - x)), qpglmm(y ~ 1 + (1 | sp), d, offset = o))
  expect_equal(update(m, offset = p, evaluate = FALSE)$formula, y ~ x + (1 | sp), ignore_attr = TRUE)
  # an offset() term of the formula is kept
  f <- qpglmm(y ~ x + offset(o) + (1 | sp), d)
  same(quiet(update(f, offset = NULL)), f)
  same(quiet(update(f, offset = p)), qpglmm(y ~ x + offset(o + p) + (1 | sp), d))
  # pglmm_compare()
  phy <- ape::rcoal(20)
  e <- data.frame(x = rnorm(20), y = rnorm(20), o = rnorm(20), p = rnorm(20), row.names = phy$tip.label)
  k <- quiet(pglmm_compare(y ~ x, data = e, phy = phy, offset = o))
  same(quiet(update(k, offset = p)), quiet(pglmm_compare(y ~ x, data = e, phy = phy, offset = p)))
  same(quiet(update(k, offset = NULL)), quiet(pglmm_compare(y ~ x, data = e, phy = phy)))
})

test_that("the summaries of ML fits have a note about variances with few levels", {
  set.seed(4)
  phy <- ape::rcoal(20, tip.label = paste0("sp", 1:20))
  d <- expand.grid(sp = phy$tip.label, site = paste0("site", 1:12))
  d$block <- rep(letters[1:6], each = 40)
  d$x <- rnorm(240)
  d$y <- rnorm(20)[d$sp] + rnorm(12)[d$site] + rnorm(240)
  few <- function(form, ...) pglmm_few_levels(qpglmm(form, d, ...))
  phylo <- list(sp = phy)
  expect_length(few(y ~ x + (1 | sp) + (1 | site)), 0)
  expect_equal(few(y ~ x + (1 | sp) + (1 | block)), c(block = 6))
  # (phylogenetic terms: less than 30 species)
  expect_equal(few(y ~ x + (1 | sp__) + (1 | block), cov_ranef = phylo), c(sp = 20, block = 6))
  expect_length(few(y ~ x + (1 | sp) + (1 | sp__@site), cov_ranef = phylo), 0)
  # (autocorrelated terms: as independent terms)
  d$year <- rep(2001:2012, each = 20)
  expect_length(few(y ~ x + (1 | year__), cov_ranef = list(year = pglmm_ar1())), 0)
  ml <- qpglmm(y ~ x + (1 | sp) + (1 | block), d)
  expect_output(print(ml), "few levels (block, 6):\n use REML = TRUE", fixed = TRUE)
  expect_output(print(summary(ml)), "few levels (block, 6)", fixed = TRUE)
  expect_no_match(capture.output(print(update(ml, REML = TRUE))), "few levels")
  # pglmm_compare(): the number of species
  one <- d[1:20, ]
  rownames(one) <- one$sp
  compare <- quiet(pglmm_compare(y ~ x, data = one, phy = phy))
  expect_output(print(compare), "few levels (species, 20)", fixed = TRUE)
  expect_length(pglmm_few_levels(quiet(pglmm_compare(y ~ x, data = one, phy = phy, REML = TRUE))), 0)
})
