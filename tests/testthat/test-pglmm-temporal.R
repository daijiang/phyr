# Temporal terms (pglmm_ar1(), AR1 processes over time)

# 10 species over 30 years with an AR1 effect of the years; drop: years
# without data
temporal_data <- function(nt = 30, nsp = 10, rho = 0.7, seed = 1, drop = NULL) {
  set.seed(seed)
  d <- expand.grid(sp = paste0("sp", 1:nsp), year = 2000 + seq_len(nt))
  u <- as.vector(stats::arima.sim(list(ar = rho), n = nt, sd = sqrt(1 - rho^2)))
  sp.eff <- rnorm(nsp)
  d$x <- rnorm(nrow(d))
  d$y <- 0.5 * d$x + u[d$year - 2000] + sp.eff[as.integer(d$sp)] + rnorm(nrow(d))
  d$z <- rpois(nrow(d), exp(-0.5 + 0.3 * d$x + u[d$year - 2000] + 0.5 * sp.eff[as.integer(d$sp)]))
  d$yf <- factor(d$year)
  d$one <- factor(1)
  d[!(d$year %in% drop), ]
}

test_that("the AR1 field is the precision matrix of rho^|t - t'|, with its derivatives", {
  for (times in list(c(1, 2, 3, 5, 6, 10), c(0, 0.4, 1.7, 2, 3.25))) {
    f <- pglmm_field_ar1(times)
    for (rho in c(0.3, 0.8, if (!f$lower.is.null) -0.4)) {
      # (the parameter: atanh of the correlation over the smallest step)
      par <- f$unnatural(rho)
      expect_equal(f$natural(par), rho)
      Q <- as.matrix(pglmm_field_Q(f, par))
      expect_equal(solve(Q), rho^abs(outer(times, times, "-")), tolerance = 1e-10)
      expect_equal(f$logdet(f$factor(par)), as.numeric(determinant(Q)$modulus), tolerance = 1e-10)
      h <- 1e-6
      expect_equal(as.vector(f$dvalues(par)), (f$values(par + h) - f$values(par - h)) / (2 * h), tolerance = 1e-6)
      expect_equal(f$dlogdet(par, f$factor(par)),
                   (f$logdet(f$factor(par + h)) - f$logdet(f$factor(par - h))) / (2 * h), tolerance = 1e-6)
    }
  }
  set.seed(1)
  f <- pglmm_field_ar1(c(1, 2, 4, 5))
  draws <- f$sample(atanh(0.6), 20000)
  expect_equal(cor(t(draws)), 0.6^abs(outer(c(1, 2, 4, 5), c(1, 2, 4, 5), "-")), tolerance = 0.03)
})

test_that("an AR1 term with a fixed rho is the model with its covariance matrix", {
  d <- temporal_data(drop = c(2010, 2011))
  years <- sort(unique(d$year))
  V <- 0.6^abs(outer(years, years, "-"))
  dimnames(V) <- list(years, years)
  for (args in list(list(formula = y ~ x + (1 | sp) + (1 | year__), REML = TRUE),
                    list(formula = z ~ x + (1 | sp) + (1 | year__), family = "poisson", REML = FALSE))) {
    fit <- quiet(do.call(pglmm, c(args, list(data = d, cov_ranef = list(year = pglmm_ar1(rho = 0.6))))))
    ref <- quiet(do.call(pglmm, c(args, list(data = d, cov_ranef = list(year = V)))))
    expect_equal(fit$logLik, ref$logLik, tolerance = 1e-6)
    expect_equal(fit$B, ref$B, tolerance = 1e-5)
    expect_equal(fit$spatial$rho, c("1|year__" = 0.6))
    re <- ranef(fit)[["1|year__"]]
    re.ref <- ranef(ref)[["1|year__"]]
    expect_equal(re$estimate, re.ref$estimate[match(re$year, re.ref$year)], tolerance = 1e-4)
  }
  # times that are not whole numbers
  d$time <- c(0, 0.4, 1.7, 2, 3.25, 4, 5.5, 6, 7.1, 8)[as.integer(factor(d$year)) %% 10 + 1] +
    10 * ((as.integer(factor(d$year)) - 1) %/% 10)
  times <- tapply(d$time, as.character(d$year), unique)
  V <- 0.5^abs(outer(times, times, "-"))
  fit <- pglmm(y ~ x + (1 | sp) + (1 | year__), data = d,
               cov_ranef = list(year = pglmm_ar1(~ time, data = d, group = "year", rho = 0.5)))
  ref <- quiet(pglmm(y ~ x + (1 | sp) + (1 | year__), data = d, cov_ranef = list(year = V)))
  expect_equal(fit$logLik, ref$logLik, tolerance = 1e-6)
})

test_that("estimated AR1 terms are those of glmmTMB's ar1()", {
  skip_if_not_installed("glmmTMB")
  d <- temporal_data()
  for (REML in c(FALSE, TRUE)) {
    fit <- pglmm(y ~ x + (1 | sp) + (1 | year__), data = d, cov_ranef = list(year = pglmm_ar1()), REML = REML)
    g <- glmmTMB::glmmTMB(y ~ x + (1 | sp) + (1 | year) + ar1(yf + 0 | one), data = d, REML = REML)
    expect_equal(fit$logLik, as.numeric(logLik(g)), tolerance = 1e-6)
    # (with the uncertainty of the variances and rho)
    expect_equal(as.vector(fit$B.se), unname(sqrt(diag(vcov(g)$cond))), tolerance = 1e-4)
    expect_equal(fit$spatial$rho[["1|year__"]], attr(glmmTMB::VarCorr(g)$cond$one, "correlation")[1, 2],
                 tolerance = 1e-4)
    expect_equal(as.vector(fit$B), unname(glmmTMB::fixef(g)$cond), tolerance = 1e-5)
  }
  fit <- quiet(pglmm(z ~ x + (1 | sp) + (1 | year__), data = d, family = "poisson",
                     cov_ranef = list(year = pglmm_ar1()), REML = FALSE, add.obs.re = FALSE))
  g <- glmmTMB::glmmTMB(z ~ x + (1 | sp) + (1 | year) + ar1(yf + 0 | one), data = d, family = poisson)
  expect_equal(fit$logLik, as.numeric(logLik(g)), tolerance = 1e-6)
  expect_equal(fit$spatial$rho[["1|year__"]], attr(glmmTMB::VarCorr(g)$cond$one, "correlation")[1, 2],
               tolerance = 1e-4)
  # (standard errors with the uncertainty of rho, as those of glmmTMB)
  expect_equal(as.vector(fit$B.se), unname(sqrt(diag(stats::vcov(g)$cond))), tolerance = 1e-4)
})

test_that("AR1 terms: summary, confint, ranef, predictions and simulations at other times", {
  d <- temporal_data(drop = c(2010, 2011))
  ar <- pglmm_ar1(times = stats::setNames(2001:2035, 2001:2035))
  fit <- pglmm(y ~ x + (1 | sp) + (1 | year__), data = d, cov_ranef = list(year = ar))
  expect_output(print(summary(fit)), "Correlation of the AR1 terms \\(rho\\) \\(estimated\\)")
  ci <- confint(fit, parm = "1|year__:rho")
  expect_true(ci[1] < fit$spatial$rho && fit$spatial$rho < ci[2])
  # (the profile at the limits is the cut)
  prof <- pglmm_profile_fun(fit)
  expect_equal(ci[2], 0.999, tolerance = 1e-6) # (the profile stays above the cut up to rho = 1)
  for (lim in ci[1]) {
    s <- (1 + lim) / (1 - lim)
    expect_equal(prof$ll0 - prof$prof("1|year__:rho", s^2), qchisq(0.95, 1) / 2, tolerance = 1e-3)
  }
  # predictions: in a gap and after the data, from the times of pglmm_ar1()
  nd <- data.frame(sp = "sp1", year = c(2005, 2010, 2035), x = 0)
  p <- predict(fit, newdata = nd, re.form = ~ (1 | year__))
  u <- ranef(fit)[["1|year__"]]
  expect_equal(p[1], fit$B[[1]] + u$estimate[u$year == "2005"], tolerance = 1e-8)
  rho <- fit$spatial$rho[[1]]
  expect_equal(p[3], fit$B[[1]] + rho^5 * u$estimate[u$year == "2030"], tolerance = 1e-6)
  expect_true(abs(p[2] - fit$B[[1]]) > 1e-3)
  expect_error(predict(fit, newdata = data.frame(sp = "sp1", year = 2050, x = 0), re.form = ~ (1 | year__)),
               "times of its pglmm_ar1")
  set.seed(1)
  expect_equal(dim(simulate(fit, nsim = 3, newdata = nd, re.form = NA)), c(3L, 3L))
})

test_that("AR1 terms give clear errors for what is not available", {
  d <- temporal_data(nt = 10)
  d$yr <- paste0("y", d$year)
  expect_error(pglmm(y ~ x + (1 | yr__), data = d, cov_ranef = list(yr = pglmm_ar1())), "are not numbers")
  expect_error(pglmm(y ~ x + (1 | sp@year__), data = d, cov_ranef = list(year = pglmm_ar1())), "nested terms")
  expect_error(pglmm_ar1(rho = 1), "between -1 and 1")
})

test_that("bayes = TRUE: an AR1 term is INLA's ar1 model", {
  skip_if_no_inla()
  d <- temporal_data(drop = c(2010, 2011))
  ci <- list(int.strategy = "eb", tolerance = 1e-8)
  fit <- quiet(pglmm(y ~ x + (1 | sp) + (1 | year__), data = d, cov_ranef = list(year = pglmm_ar1()),
                     bayes = TRUE, bayes_options = list(control.inla = ci)))
  n <- nrow(d)
  sdres <- sd(residuals(lm(y ~ x, d)))
  pc <- list(prec = list(prior = "pc.prec", param = c(3 * sdres, 0.01)))
  dat <- list(y = d$y, inla_X1 = rep(1, n), inla_X2 = d$x, sp = as.integer(factor(d$sp)),
              yr = as.integer(factor(d$year)), t = d$year - 2000)
  hand <- quiet(INLA::inla(y ~ -1 + inla_X1 + inla_X2 + f(sp, model = "iid", hyper = pc) +
                             f(yr, model = "iid", hyper = pc) + f(t, model = "ar1", values = 1:30, hyper = pc),
                           data = dat, control.fixed = fit$inla.model$.args$control.fixed, control.inla = ci,
                           control.mode = list(theta = fit$inla.model$mode$theta, fixed = TRUE),
                           num.threads = "1:1"))
  expect_equal(fit$inla.model$summary.fixed$mean, hand$summary.fixed$mean, tolerance = 1e-8)
  expect_equal(fit$inla.model$summary.random[[3]]$mean, hand$summary.random$t$mean, tolerance = 1e-8)
  hyper <- fit$inla.model$marginals.hyperpar
  expect_equal(fit$spatial$rho[["1|year__"]], INLA::inla.emarginal(identity, hyper[[grep("^Rho", names(hyper))]]),
               tolerance = 1e-8)
  ci95 <- confint(fit)
  ci90 <- confint(fit, level = 0.9)
  expect_true(ci90["1|year__:rho", 1] > ci95["1|year__:rho", 1] && ci90["1|year__:rho", 2] < ci95["1|year__:rho", 2])
  re <- ranef(fit)[["1|year__"]]
  expect_equal(re$estimate, hand$summary.random$t$mean[as.integer(re$year) - 2000], tolerance = 1e-6)
  # (each year is one latent value: the summaries of INLA, without posterior
  # samples)
  expect_equal(re$sd, hand$summary.random$t$sd[as.integer(re$year) - 2000], tolerance = 1e-5)
  fit.nosample <- quiet(pglmm(y ~ x + (1 | sp) + (1 | year__), data = d, cov_ranef = list(year = pglmm_ar1()),
                              bayes = TRUE, bayes_options = list(control.inla = ci), posterior.sample = FALSE))
  # (another run of INLA, without its configurations: close)
  expect_equal(ranef(fit.nosample)[["1|year__"]]$estimate, re$estimate, tolerance = 1e-2)
  expect_error(quiet(pglmm(y ~ x + (1 | year__), data = d,
                           cov_ranef = list(year = pglmm_ar1(stats::setNames(d$year[!duplicated(d$year)] / 2,
                                                                              d$year[!duplicated(d$year)]))),
                           bayes = TRUE)), "not whole numbers")
})

test_that("spatial and temporal terms in one model, with bayes = TRUE and FALSE", {
  skip_if_not_installed("fmesher")
  d <- temporal_data()
  set.seed(2)
  sites <- data.frame(sp = paste0("sp", 1:10), X = runif(10, 0, 10), Y = runif(10, 0, 10))
  mesh <- pglmm_mesh(~ X + Y, data = sites, group = "sp")
  cr <- list(sp = mesh, year = pglmm_ar1())
  fit <- pglmm(y ~ x + (1 | sp__) + (1 | year__), data = d, cov_ranef = cr)
  expect_named(fit$spatial$range, "1|sp__")
  expect_named(fit$spatial$rho, "1|year__")
  expect_output(print(summary(fit)), "Correlation of the AR1 terms")
  skip_if_no_inla()
  fit.b <- expect_no_warning(quiet(pglmm(y ~ x + (1 | sp__) + (1 | year__), data = d, cov_ranef = cr, bayes = TRUE)))
  expect_named(fit.b$spatial$par, c("1|sp__:log.range", "1|year__:atanh.rho"))
  expect_equal(fit.b$spatial$par[["1|year__:atanh.rho"]], atanh(fit.b$spatial$rho[["1|year__"]]))
  expect_equal(rownames(fit.b$spatial$ci), c("1|sp__:range", "1|year__:rho"))
})

test_that("AR1 terms: rho does not depend on the units of the times", {
  set.seed(2)
  nt <- 25
  u <- as.vector(arima.sim(list(ar = 0.8), nt)) * sqrt(1 - 0.64)
  d <- data.frame(year = rep(2001:(2000 + nt), each = 5), x = rnorm(5 * nt))
  d$y <- 0.3 * d$x + u[d$year - 2000] + rnorm(nrow(d))
  d$yr <- as.character(d$year)
  fit.years <- pglmm(y ~ x + (1 | year__), data = d, cov_ranef = list(year = pglmm_ar1()), REML = FALSE)
  # the same times in tenths of a year: the same fit, with rho per tenth
  d$t10 <- 10 * d$year
  fit.tenths <- pglmm(y ~ x + (1 | yr__), data = d, cov_ranef = list(yr = pglmm_ar1(~ t10, data = d, group = "yr")),
                      REML = FALSE)
  expect_equal(fit.tenths$logLik, fit.years$logLik, tolerance = 1e-6)
  expect_equal(fit.tenths$spatial$rho[[1]]^10, fit.years$spatial$rho[[1]], tolerance = 1e-4)
  ci.years <- confint(fit.years, parm = "1|year__:rho")
  ci.tenths <- confint(fit.tenths, parm = "1|yr__:rho")
  expect_equal(as.vector(ci.tenths)^10, as.vector(ci.years), tolerance = 1e-3)
  # dates in days (steps of 365 and 366): about the same fit
  d$date <- as.numeric(as.Date(paste0(d$year, "-06-01")))
  fit.days <- pglmm(y ~ x + (1 | yr__), data = d, cov_ranef = list(yr = pglmm_ar1(~ date, data = d, group = "yr")),
                    REML = FALSE)
  expect_equal(fit.days$logLik, fit.years$logLik, tolerance = 1e-3)
  expect_equal(fit.days$spatial$rho[[1]]^365.25, fit.years$spatial$rho[[1]], tolerance = 1e-3)
  # a negative rho: only for times one unit apart (and whole numbers of units)
  expect_error(pglmm(y ~ x + (1 | yr__), data = d, cov_ranef = list(yr = pglmm_ar1(~ t10, data = d, group = "yr",
                                                                                     rho = -0.3))),
               "smallest step is 10")
  expect_error(pglmm_field_ar1(c(0, 0.5, 1.7), rho = -0.5), "negative rho")
})
