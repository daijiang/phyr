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
  fit <- pglmm(y ~ x + (1 | sp) + (1 | year__), data = d, cov_ranef = list(year = ar), REML = TRUE)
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
  expect_error(pglmm_ar1(share_rho = NA), "TRUE or FALSE")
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
  # (INLA gets the response and the covariate centred, and the covariate scaled)
  x0 <- mean(d$x)
  x.sd <- sqrt(mean((d$x - x0)^2))
  to_fixed <- function(m) c(mean(d$y) + m[1] - m[2] * x0 / x.sd, m[2] / x.sd)
  dat <- list(y = d$y - mean(d$y), inla_X1 = rep(1, n), inla_X2 = (d$x - x0) / x.sd, sp = as.integer(factor(d$sp)),
              yr = as.integer(factor(d$year)), t = d$year - 2000)
  hand <- quiet(INLA::inla(y ~ -1 + inla_X1 + inla_X2 + f(sp, model = "iid", hyper = pc) +
                             f(yr, model = "iid", hyper = pc) + f(t, model = "ar1", values = 1:30, hyper = pc),
                           data = dat, control.fixed = fit$inla.model$.args$control.fixed, control.inla = ci,
                           control.mode = list(theta = fit$inla.model$mode$theta, fixed = TRUE),
                           num.threads = "1:1"))
  expect_equal(fit$inla.model$summary.fixed$mean, to_fixed(hand$summary.fixed$mean), tolerance = 1e-8)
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
  expect_equal(ranef(fit.nosample)[["1|year__"]]$estimate, re$estimate, tolerance = 3e-2)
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

# Nested terms (sp@year__, sp__@year__) ----

# 12 species, 8 years, 4 sites, 40% of the rows
nested_temporal_data <- function(seed = 1, rho = 0.7) {
  set.seed(seed)
  tree <- ape::rcoal(12, tip.label = paste0("sp", 1:12))
  d <- expand.grid(sp = tree$tip.label, year = 2001:2008, site = paste0("s", 1:4), stringsAsFactors = FALSE)
  R <- chol(rho^abs(outer(1:8, 1:8, "-")))
  U <- 0.8 * t(chol(ape::vcv(tree, corr = TRUE))) %*% matrix(rnorm(96), 12) %*% R
  d$x <- rnorm(nrow(d))
  eta <- 0.2 + 0.3 * d$x + U[cbind(match(d$sp, tree$tip.label), d$year - 2000)] + rnorm(4, 0, 0.4)[match(d$site, unique(d$site))]
  d$y <- eta + rnorm(nrow(d), 0, 0.7)
  d$z <- rpois(nrow(d), exp(eta))
  d <- d[runif(nrow(d)) < 0.4, ]
  d$yf <- factor(d$year)
  list(d = d, tree = tree)
}

test_that("nested temporal terms have the likelihood of their dense covariance matrix, at its maximum", {
  s <- nested_temporal_data()
  d <- s$d
  same <- function(a) outer(a, a, "==") + 0
  V.sp <- ape::vcv(s$tree, corr = TRUE)[d$sp, d$sp]
  AR <- function(rho) rho^abs(outer(d$year, d$year, "-"))
  X <- cbind(1, d$x)
  dense <- function(par, covs, REML) {
    v <- exp(par[-1])
    V <- diag(v[1], nrow(d))
    for (k in seq_along(covs)) V <- V + v[k + 1] * covs[[k]] * AR(tanh(par[1]))
    L <- chol(V)
    qrX <- qr(backsolve(L, X, transpose = TRUE))
    r <- qr.resid(qrX, backsolve(L, d$y, transpose = TRUE))
    p <- if (REML) ncol(X) else 0
    -0.5 * ((nrow(d) - p) * log(2 * pi) + 2 * sum(log(diag(L))) + sum(r^2)) -
      (if (REML) sum(log(abs(diag(qr.R(qrX))))) else 0)
  }
  for (REML in c(TRUE, FALSE)) {
    for (case in list(list(y ~ x + (1 | sp@year__), list(same(d$sp))), list(y ~ x + (1 | sp__@year__), list(V.sp)),
                      list(y ~ x + (1 | year__@sp__), list(V.sp)),
                      list(y ~ x + (1 | sp__@year__) + (1 | site@year__), list(V.sp, same(d$site))))) {
      fit <- quiet(pglmm(case[[1]], data = d, cov_ranef = list(sp = s$tree, year = pglmm_ar1()), REML = REML))
      # (one rho for all the terms)
      expect_length(unique(fit$spatial$rho), 1)
      par <- c(atanh(fit$spatial$rho[[1]]), log(c(fit$s2resid, fit$s2n)))
      expect_equal(fit$logLik, dense(par, case[[2]], REML), tolerance = 1e-7)
      best <- stats::nlminb(par, function(p) -dense(p, case[[2]], REML))
      expect_equal(fit$logLik, -best$objective, tolerance = 1e-6)
    }
  }
})

test_that("1|sp@year__ is ar1(year + 0 | sp) of glmmTMB", {
  skip_if_not_installed("glmmTMB")
  d <- nested_temporal_data(2)$d
  for (args in list(list(y ~ x + (1 | site) + (1 | sp@year__)),
                    list(z ~ x + (1 | site) + (1 | sp@year__), family = "poisson", add.obs.re = FALSE))) {
    fit <- quiet(do.call(pglmm, c(args, list(data = d, cov_ranef = list(year = pglmm_ar1()), REML = FALSE))))
    d$resp <- if (is.null(args$family)) d$y else d$z
    g <- quiet(glmmTMB::glmmTMB(resp ~ x + (1 | site) + ar1(yf + 0 | sp), data = d,
                                family = if (is.null(args$family)) "gaussian" else args$family))
    expect_equal(fit$logLik, as.numeric(logLik(g)), tolerance = 1e-6)
    expect_equal(as.vector(fit$B), unname(glmmTMB::fixef(g)$cond), tolerance = 1e-4)
    expect_equal(as.vector(fit$B.se), unname(sqrt(diag(vcov(g)$cond))), tolerance = 1e-3)
    expect_equal(fit$spatial$rho[[1]], attr(glmmTMB::VarCorr(g)$cond$sp, "correlation")[1, 2], tolerance = 1e-3)
  }
})

test_that("nested temporal terms: shared rho, methods and predictions at other times", {
  s <- nested_temporal_data(3)
  d <- s$d[s$d$year != 2004, ]
  fit_with <- function(ar, formula = y ~ x + (1 | year__) + (1 | sp__@year__)) {
    quiet(pglmm(formula, data = d, cov_ranef = list(sp = s$tree, year = ar)))
  }
  ar <- pglmm_ar1(times = stats::setNames(2001:2010, 2001:2010))
  shared <- fit_with(ar)
  own <- fit_with(pglmm_ar1(share_rho = FALSE))
  expect_length(unique(shared$spatial$rho), 1)
  expect_length(unique(own$spatial$rho), 2)
  expect_output(print(summary(shared)), "one rho, year:rho in confint", fixed = TRUE)
  expect_gte(own$logLik, shared$logLik - 1e-6)
  expect_equal(sum(grepl(":rho$", rownames(quiet(confint(shared))))), 1)
  # predictions of the term: the conditional means given the random effects of the species
  fit <- fit_with(ar, y ~ x + (1 | sp__@year__))
  rho <- fit$spatial$rho[[1]]
  nd <- expand.grid(sp = s$tree$tip.label, year = c(2004, 2008, 2010), x = 0, stringsAsFactors = FALSE)
  p <- quiet(predict(fit, newdata = nd, se.fit = TRUE))

  V <- ape::vcv(s$tree, corr = TRUE)
  K <- fit$s2n[[1]] * V[nd$sp, d$sp] * rho^abs(outer(nd$year, d$year, "-"))
  Vy <- fit$s2n[[1]] * V[d$sp, d$sp] * rho^abs(outer(d$year, d$year, "-")) + diag(fit$s2resid[[1]], nrow(d))
  expect_equal(as.vector(unlist(p$fit)), as.vector(fit$B[1] + K %*% solve(Vy, d$y - fit$X %*% fit$B)), tolerance = 1e-6)
  # (later times are less certain)
  se <- matrix(as.vector(p$se.fit), 12)
  expect_true(all(se[, 3] > se[, 2]))
  expect_equal(dim(quiet(simulate(fit, nsim = 2, newdata = nd, re.form = NA))), c(36L, 2L))
  nd$sp[1] <- "another"
  expect_error(quiet(predict(fit, newdata = nd)), "combinations of sp and year")
  # a refit to the same response
  expect_equal(pglmm_refitter(fit)(fit$Y), fit$logLik, tolerance = 1e-6)
})

test_that("the closed forms of the precision blocks of an AR1 process are those of its covariance matrix", {
  for (nodes in list(c(1, 2, 3, 5, 6, 10), c(0, 0.4, 1.7, 2, 3.25, 4))) {
    field <- pglmm_field_ar1(nodes)
    reduced <- pglmm_ar1_reduced(field)
    sets <- list(c(1L, 3L, 6L), integer(0), 2L, 1:6)
    blocks <- pglmm_ar1_blocks(reduced, sets)
    for (par in c(0.3, 1.2, if (field$negative) -0.5)) {
      state <- blocks$state(par)
      C <- as.matrix(solve(pglmm_field_Q(field, c(atanh.rho = par))))
      expect_equal(state$C, C, tolerance = 1e-10, ignore_attr = TRUE)
      h <- 1e-6
      upper <- blocks$state(par + h)
      lower <- blocks$state(par - h)
      expect_equal(blocks$dvalues(par, state), (blocks$values(upper) - blocks$values(lower)) / (2 * h), tolerance = 1e-6)
      expect_equal(blocks$dlogdet(par, state), (upper$logdet - lower$logdet) / (2 * h), tolerance = 1e-6)
      for (k in c(1, 3, 4)) {
        P <- solve(C[sets[[k]], sets[[k]], drop = FALSE])
        expect_equal(blocks$P(state, k), P, tolerance = 1e-9, ignore_attr = TRUE)
        expect_equal(state$logdet[k], -as.numeric(determinant(P)$modulus), tolerance = 1e-9)
        entries <- blocks$entries(k)
        expect_equal(blocks$values(state)[entries$from], P[cbind(entries$a, entries$b)], tolerance = 1e-9)
      }
    }
  }
})

test_that("nested temporal terms: the same fits and predictions without the values that no observation needs", {
  skip_long_on_cran()
  set.seed(5)
  tree <- ape::rcoal(70, tip.label = paste0("sp", 1:70))
  n <- 250
  d <- data.frame(sp = sample(tree$tip.label, n, TRUE), year = 2000 + sample(15, n, TRUE), x = rnorm(n))
  U <- t(chol(ape::vcv(tree, corr = TRUE))) %*% matrix(rnorm(1050), 70) %*% chol(0.7^abs(outer(1:15, 1:15, "-")))
  eta <- 0.3 * d$x + U[cbind(match(d$sp, tree$tip.label), d$year - 2000)]
  d$y <- eta + rnorm(n, 0, 0.6)
  d$z <- rpois(n, exp(eta))
  # unequal steps, whose smallest one is not the unit of the times
  uneven <- stats::setNames(cumsum(c(0, 0.5, 1.3, 2, 0.7, 1, 1, 3, 0.5, 1, 2.2, 1, 1, 0.6, 1, 2)), 2001:2016)
  regular <- stats::setNames(2001:2016, 2001:2016)
  nd <- data.frame(sp = unique(d$sp)[1:3], year = c(2003, 2009, 2016), x = 0)
  for (case in list(list(y ~ x + (1 | sp__@year__), uneven), list(y ~ x + (1 | sp@year__), regular),
                    list(y ~ x + (1 | year__@sp__), regular),
                    list(z ~ x + (1 | sp__@year__), regular, family = "poisson", add.obs.re = FALSE))) {
    results <- function(pruned) {
      if (!pruned) local_mocked_bindings(pglmm_field_pruned = function(...) NULL, .package = "phyr")
      fit <- quiet(do.call(pglmm, c(case[1], case[-(1:2)],
                                    list(data = d, cov_ranef = list(sp = tree, year = pglmm_ar1(case[[2]]))))))
      expect_identical(fit$sparse$reduced, pruned)
      re <- quiet(ranef(fit, condVar = TRUE))[[1]]
      list(fit$logLik, fit$B, fit$B.se, fit$s2n, fit$spatial$rho, re$estimate, re$se, fit$sparse$u,
           quiet(predict(fit, newdata = nd, se.fit = TRUE)), quiet(confint(fit)), pglmm_refitter(fit)(fit$Y))
    }
    expect_equal(results(TRUE), results(FALSE), tolerance = 1e-4, ignore_attr = TRUE)
  }
})

test_that("bayes = TRUE: nested temporal terms; a star phylogeny is that of independent species", {
  skip_if_no_inla()
  s <- nested_temporal_data(4)
  d <- s$d[s$d$year != 2004, ]
  star <- ape::stree(12, "star", tip.label = s$tree$tip.label)
  star$edge.length <- rep(1, 12)
  fit_bayes <- function(formula, tree) {
    quiet(pglmm(formula, data = d, cov_ranef = list(sp = tree, year = pglmm_ar1()), bayes = TRUE,
                bayes_options = list(control.inla = list(int.strategy = "eb", tolerance = 1e-8))))
  }
  a <- fit_bayes(y ~ x + (1 | sp@year__), star)
  b <- fit_bayes(y ~ x + (1 | sp__@year__), star)
  expect_equal(a$logLik, b$logLik, tolerance = 1e-3) # (INLA varies between runs)
  expect_equal(a$B, b$B, tolerance = 2e-3)
  expect_equal(unname(a$spatial$rho), unname(b$spatial$rho), tolerance = 1e-2)
  expect_equal(ranef(a)[[1]]$estimate, ranef(b)[[1]]$estimate, tolerance = 1e-2)
  # a phylogeny: about the same random effects as bayes = FALSE
  bayes <- fit_bayes(y ~ x + (1 | sp__@year__), s$tree)
  ml <- quiet(pglmm(y ~ x + (1 | sp__@year__), data = d, cov_ranef = list(sp = s$tree, year = pglmm_ar1())))
  ra <- ranef(bayes)[[1]]
  rb <- ranef(ml)[[1]]
  expect_gt(cor(ra$estimate, rb$estimate[match(paste(ra$sp, ra$year), paste(rb$sp, rb$year))]), 0.99)
  expect_true("1|sp__@year__:rho" %in% rownames(confint(bayes, level = 0.9)))
})

test_that("AR1 terms with very unequal steps (positions on a transect, clusters): rho is not at a bound", {
  # (accurate for rho_h very close to one: the exact values from d = -expm1())
  f <- pglmm_field_ar1(c(0, 1e-5, 1, 2.5, 4))
  par <- f$unnatural(0.9)
  expect_equal(f$natural(par), 0.9, tolerance = 1e-8)
  expect_equal(f$logdet(f$factor(par)), -sum(log(-expm1(2 * c(1e-5, 1 - 1e-5, 1.5, 1.5) * log(0.9)))), tolerance = 1e-8)
  h <- 1e-5
  expect_equal(f$dlogdet(par, f$factor(par)),
               (f$logdet(f$factor(par + h)) - f$logdet(f$factor(par - h))) / (2 * h), tolerance = 1e-6)
  # (equal steps: the start and the bounds as before)
  f <- pglmm_field_ar1(1:30)
  expect_equal(unname(c(tanh(f$par), tanh(f$upper))), c(0.5, 0.999))
  skip_if_not_installed("glmmTMB")
  transect <- function(km, scale, seed) {
    set.seed(seed)
    n <- length(km)
    u <- t(chol(exp(-as.matrix(dist(km)) / scale) + diag(1e-10, n))) %*% rnorm(n)
    d <- expand.grid(k = seq_len(n), sp = factor(1:6))
    d$site <- paste0("s", d$k)
    d$km <- km[d$k]
    d$x <- rnorm(nrow(d))
    d$y <- 0.3 * d$x + u[d$k] + rnorm(nrow(d))
    d$pos <- glmmTMB::numFactor(d$km)
    d$one <- factor(1)
    d
  }
  set.seed(3)
  uniform <- sort(runif(50, 0, 100))
  clusters <- sort(rep(runif(10, 0, 100), each = 5) + runif(50, 0, 0.05))
  for (km in list(uniform, clusters)) {
    d <- transect(km, 15, 4)
    expect_no_warning(
      fit <- qpglmm(y ~ x + (1 | site__), data = d, REML = FALSE,
                    cov_ranef = list(site = pglmm_ar1(~ km, data = d, group = "site")))
    )
    g <- suppressWarnings(glmmTMB::glmmTMB(y ~ x + (1 | site) + ou(pos + 0 | one), data = d))
    # (clusters: glmmTMB stops at a local optimum, 2.9 log-likelihood units lower;
    # -424.51 is also the maximum with a dense covariance matrix)
    if (identical(km, uniform)) {
      expect_equal(as.numeric(logLik(fit)), as.numeric(logLik(g)), tolerance = 1e-6)
    } else {
      expect_equal(as.numeric(logLik(fit)), -424.5107, tolerance = 1e-5)
    }
    ci <- confint(fit, parm = "1|site__:rho")
    expect_true(ci[1] < fit$spatial$rho && fit$spatial$rho < ci[2])
  }
})

test_that("pglmm_iV() and pglmm_plot_ranef() with an AR1 term whose smallest step is not one unit", {
  set.seed(1)
  t <- c(0, 0.5, 1.7, 3, 3.4, 6, 8, 9.1, 11, 13)
  d <- expand.grid(k = 1:10, sp = 1:6)
  d$t <- t[d$k]
  d$site <- paste0("s", d$k)
  d$y <- 2 * (t(chol(0.8^as.matrix(dist(t)))) %*% rnorm(10))[d$k] + rnorm(60)
  fit <- qpglmm(y ~ 1 + (1 | site__), data = d, cov_ranef = list(site = pglmm_ar1(~ t, data = d, group = "site")))
  v <- stats::setNames(VarCorr(fit)$Variance, rownames(VarCorr(fit)))
  V <- v[["1|site"]] * outer(d$site, d$site, "==") + v[["1|site__"]] * fit$spatial$rho[[1]]^abs(outer(d$t, d$t, "-")) +
    diag(v[["residual"]], 60)
  expect_equal(as.matrix(pglmm_iV(fit)), solve(V), tolerance = 1e-6, ignore_attr = TRUE)
  shown <- as.matrix(pglmm_plot_ranef(fit, show.image = FALSE, show.sim.image = FALSE)$vcv[["1|site__"]])
  expect_equal(shown / shown[1, 1], fit$spatial$rho[[1]]^abs(outer(d$t, d$t, "-")), tolerance = 1e-6, ignore_attr = TRUE)
})

test_that("the fits with an estimated rho are not below those with a fixed one", {
  skip_on_cran()
  # independent years: the fits stopped at a local optimum with a positive rho
  # in 18 of 40 such data sets (these by 1.0 to 1.5 log-likelihood units)
  for (seed in c(21, 26, 32)) {
    set.seed(seed)
    d <- expand.grid(sp = paste0("sp", 1:10), rep = 1:3, year = 2001:2006)
    u <- rnorm(6, 0, 0.6)
    d$x <- rnorm(nrow(d))
    d$y <- 0.5 * d$x + u[d$year - 2000] + rnorm(10)[as.integer(d$sp)] + rnorm(nrow(d))
    ll <- function(ar1) {
      suppressWarnings(suppressMessages(pglmm(y ~ x + (1 | sp) + (1 | year__), data = d, cov_ranef = list(year = ar1))))$logLik
    }
    fixed <- max(vapply(c(-0.95, -0.5, 0.8), function(rho) ll(pglmm_ar1(rho = rho)), 1))
    expect_gt(ll(pglmm_ar1()), fixed - 1e-3)
  }
})

test_that("rho of a term whose variance is zero is printed as not defined", {
  set.seed(1)
  d <- expand.grid(rep = 1:10, year = 1:5)
  d$y <- rep(c(-2, -1, 0, 1, 2, -2, -1, 0, 1, 2), 5) + rep(c(1e-3, -1e-3), 25)
  m <- suppressWarnings(suppressMessages(pglmm(y ~ 1 + (1 | year__), data = d, cov_ranef = list(year = pglmm_ar1()))))
  expect_equal(m$ss[["1|year__"]], 0)
  expect_output(print(m), "not defined")
})

test_that("the checks for other optima stop near the solution, but not at another rho of a term at zero", {
  best <- list(par = c(0.5, 0, 1.2), objective = 10)
  near <- phyr:::pglmm_field_near(best, x0 = c(1, 1, 0.5), var.idx = 1:2)
  expect_true(near(c(0.52, 1e-5, 1.21), 10.01))
  expect_false(near(c(0.52, 1e-5, 1.21), 9.99)) # better: goes on
  expect_false(near(c(0.8, 1e-5, 1.21), 10.01))
  expect_false(near(c(0.52, 0.01, 1.21), 10.01))
  # (the second variance could leave zero at this rho)
  expect_false(near(c(0.5, 0, -0.5), 10))
  expect_false(near(c(0.5, 0, 1.2), Inf))
  # the run ends there, with the point and the number of evaluations
  f <- function(x) sum((x - 1)^2)
  run <- phyr:::pglmm_laplace_optim(f, c(3, 3), c(0, 0), list(), grad = function(x) 2 * (x - 1),
                                    stop.near = function(x, value) value < 0.5)
  expect_true(run$near)
  expect_lt(run$objective, 0.5)
  expect_equal(run$objective, f(run$par))
  expect_gte(run$evaluations[["function"]], 2)
})

test_that("pglmm_ar1(): times from a factor are the values of its levels", {
  d <- data.frame(visit = letters[1:4], year = c(2001, 2003, 2010, 2011))
  times <- function(d) pglmm_ar1(~ year, data = d, group = "visit")$times
  ref <- times(d)
  expect_equal(ref, c(a = 2001, b = 2003, c = 2010, d = 2011))
  expect_equal(times(transform(d, year = factor(year))), ref)
  expect_equal(times(transform(d, year = as.character(year))), ref)
  expect_error(times(transform(d, year = factor(c("first", 2, 3, 4)))), "should be numbers")
})

test_that("species x time terms: variances at unknown times and simulations of new species, tree not ultrametric", {
  set.seed(2)
  years <- c(2001:2004, 2006:2010)
  tree <- ape::rtree(13)
  species <- tree$tip.label[-1]
  d <- expand.grid(sp = species, year = years, stringsAsFactors = FALSE)
  d$y <- rnorm(nrow(d)) + rnorm(nrow(d))
  cr <- list(sp = tree, year = pglmm_ar1(~ year, data = d, group = "year", rho = 0.5))
  m <- qpglmm(y ~ 1 + (1 | sp__@year__), d, cov_ranef = cr, s2.init = 1)
  z <- m$sparse$terms[["1|sp__@year__"]]
  V <- ape::vcv(tree)
  scale <- mean(diag(V)[species])
  # an unknown time: the variance of each species
  rows <- pglmm_field_term_rows(m, z, data.frame(sp = species, year = "unknown"), new.species = TRUE, cov_ranef = cr)
  expect_false(any(rows$known))
  expect_equal(rows$var, unname(diag(V)[species] / scale))
  # new values for a species that is not in the fit, with one that is: their covariances
  nd <- data.frame(sp = tree$tip.label[c(1, 2, 1, 2)], year = c(2003, 2003, 2004, 2004))
  sim <- pglmm_field_sim_newdata(m, "1|sp__@year__", nd, 40000, s2 = 2, cov_ranef = cr)
  expected <- 2 * V[nd$sp, nd$sp] / scale * 0.5^abs(outer(nd$year, nd$year, "-"))
  expect_equal(cov(t(sim)), unname(expected), tolerance = 0.03)
  expect_equal(dim(simulate(m, 3, newdata = nd, re.form = NA, cov_ranef = cr)), c(4L, 3L))
})
