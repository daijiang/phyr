# pglmm_diagnose(): the checks of a fitted model

diagnose_data <- function(n = 200) {
  set.seed(1)
  d <- data.frame(g = factor(rep(1:20, length.out = n)), x = rnorm(n), z = rnorm(n))
  d$eta <- 0.3 + 0.5 * d$x + rnorm(20, 0, 0.6)[d$g]
  d$y <- d$eta + rnorm(n)
  d$count <- rpois(n, exp(d$eta))
  d
}
found <- function(m, status, check) {
  s <- pglmm_diagnose(m)
  s[s$status == status & s$check == check, ]
}

test_that("pglmm_diagnose(): a fit without problems", {
  d <- diagnose_data()
  for (m in list(qpglmm(y ~ x + (1 | g), d), qpglmm(y ~ x + (1 | g), d, sparse = FALSE),
                 qpglmm(count ~ x + (1 | g), d, "poisson", add.obs.re = FALSE),
                 qpglmm(count ~ x + (1 | g), d, "poisson", add.obs.re = FALSE, method = "PQL"))) {
    s <- pglmm_diagnose(m)
    expect_s3_class(s, "data.frame")
    expect_named(s, c("check", "status", "terms", "message"))
    expect_true(all(s$status == "ok"))
    expect_identical(m$fit_warnings, list())
    expect_identical("approximation" %in% s$check, pglmm_is_laplace(m))
    expect_output(print(s), "No problem found: .*convergence")
  }
  expect_error(pglmm_diagnose(lm(y ~ x, d)), "fitted by pglmm")
})

test_that("pglmm_diagnose(): the warnings of the fit, also suppressed", {
  d <- diagnose_data()
  d$sep <- as.integer(d$x > 0)
  suppressWarnings(expect_warning(m <- pglmm(sep ~ x + (1 | g), d, "binomial")))
  quiet.fit <- qpglmm(sep ~ x + (1 | g), d, "binomial")
  expect_identical(pglmm_diagnose(quiet.fit)$message, pglmm_diagnose(m)$message)
  expect_true(any(pglmm_diagnose(m)$status == "warning"))
  # (the terms, and the text of the warning)
  set.seed(2)
  d$positive <- rgamma(200, 3, 3 / exp(d$eta))
  set.seed(1)
  e <- data.frame(g = factor(rep(1:20, length.out = 200)), x = rnorm(200))
  mu <- exp(0.3 + 0.4 * e$x + rnorm(20, sd = 0.5)[e$g])
  e$y <- rgamma(200, 3, rate = 3 / mu)
  m <- qpglmm(y ~ x + (1 | g), e, "tweedie")
  expect_identical(found(m, "warning", "dispersion")$terms, "power")
  d$hurdle <- ifelse(d$z > 0, d$positive, 0)
  m <- qpglmm(hurdle ~ x + (1 | g), d, "hurdle.Gamma", ziformula = ~ z)
  s <- found(m, "warning", "zero inflation")
  expect_match(s$terms, "z")
  expect_match(s$message, "^The zeros of the response are predicted perfectly")
  expect_output(print(pglmm_diagnose(m)), "WARNING, zero inflation \\(.*z\\)")
  # the optimizer
  m <- qpglmm(count ~ x + z + (1 | g), d, "poisson", maxit = 2)
  expect_identical(found(m, "warning", "convergence")$status[1], "warning")
  # after update(), those of the new fit
  expect_false(any(pglmm_diagnose(quiet(update(m, maxit = 500)))$status == "warning"))
})

test_that("pglmm_diagnose(): notes", {
  d <- diagnose_data()
  d$h <- factor(rep(1:5, each = 40))
  set.seed(4)
  d$noise <- rnorm(200)
  m <- qpglmm(noise ~ x + (1 | g) + (1 | h), d)
  s <- found(m, "note", "variances")
  at.zero <- attr(pglmm_is_singular(m), "terms")
  expect_identical(s$terms, c(if (length(at.zero)) paste(at.zero, collapse = ", "), "h"))
  expect_false("h" %in% found(update(m, REML = TRUE), "note", "variances")$terms)
  # collinear covariates, and powers far from zero; not the same covariate centred, or factors without an intercept
  d$x2 <- d$x + rnorm(200, 0, 0.01)
  expect_identical(found(qpglmm(y ~ x + z + x2 + (1 | g), d), "note", "fixed effects")$terms, "x, x2")
  d$year <- 2000 + 1:200 %% 20
  expect_identical(found(qpglmm(y ~ year + I(year^2) + (1 | g), d), "note", "fixed effects")$terms, "year, I(year^2)")
  for (f in list(y ~ scale(year) + I(scale(year)^2) + (1 | g), y ~ 0 + h + x + (1 | g), y ~ x * h + (1 | g))) {
    expect_identical(nrow(found(qpglmm(f, d), "note", "fixed effects")), 0L)
  }
  # no overdispersion, and no zero inflation
  set.seed(5)
  d$even <- rbinom(200, 20, 0.3)
  expect_match(found(qpglmm(even ~ x + (1 | g), d, "nbinomial"), "note", "dispersion")$message, '"poisson"')
  expect_identical(found(qpglmm(even ~ x + (1 | g), d, "zeroinflated.poisson", add.obs.re = FALSE), "note", "zero inflation")$terms, "zi")
})

test_that("pglmm_diagnose(): pglmm_compare(), correlated slopes and bayes = TRUE", {
  set.seed(6)
  tree <- ape::rtree(40)
  d <- data.frame(x = rnorm(40), row.names = tree$tip.label)
  d$y <- d$x + rnorm(40)
  m <- quiet(pglmm_compare(y ~ x, data = d, phy = tree))
  expect_true("species" %in% found(m, "note", "variances")$terms)
  e <- diagnose_data()
  e$y <- 1 + e$x + rnorm(20)[e$g] * (1 + e$x) + rnorm(200, 0, 0.5)
  m <- qpglmm(y ~ x + (1 + x | g), e)
  expect_match(paste(found(m, "note", "variances")$terms, collapse = " "), "1+x|g:cor", fixed = TRUE)
  skip_if_no_inla()
  b <- qpglmm(count ~ x + (1 | g), diagnose_data(), "poisson", bayes = TRUE, add.obs.re = FALSE)
  s <- pglmm_diagnose(b)
  expect_false(any(s$status == "warning"))
  expect_false("variances" %in% s$check)
  b$inla.model$mode$mode.status <- 1
  expect_match(found(b, "warning", "convergence")$message, "INLA reports")
  expect_output(print(pglmm_diagnose(b)), "bayes = TRUE")
})

test_that("pglmm_diagnose(): no overdispersion depends on the means and the numbers of trials", {
  set.seed(1)
  n <- 400
  g <- factor(rep(1:20, each = 20))
  x <- rnorm(n)
  u <- rnorm(20, sd = 0.1)[g]
  d <- data.frame(x, g, count = rnbinom(n, mu = 1e5 * exp(0.1 * x + u), size = 20000))
  p <- plogis(0.1 * x + u)
  d$k <- rbinom(n, 1e5, rbeta(n, p * 2e4, (1 - p) * 2e4))
  # (theta and phi over 10000, and variances 5 to 9 times those of poisson and binomial)
  m <- qpglmm(count ~ x + (1 | g), d, "nbinomial")
  expect_gt(m$theta, 1e4)
  expect_identical(nrow(found(m, "note", "dispersion")), 0L)
  m <- qpglmm(cbind(k, 1e5 - k) ~ x + (1 | g), d, "betabinomial")
  expect_gt(m$phi, 1e4)
  expect_identical(nrow(found(m, "note", "dispersion")), 0L)
  d$k <- rbinom(n, 10, p)
  expect_match(found(qpglmm(cbind(k, 10 - k) ~ x + (1 | g), d, "betabinomial"), "note", "dispersion")$message, '"binomial"')
  # the counts of zero-inflated models
  d$z <- ifelse(runif(n) < 0.3, 0, rbinom(n, 20, 0.3))
  expect_match(found(qpglmm(z ~ x + (1 | g), d, "zeroinflated.nbinomial"), "note", "dispersion")$message, '"zeroinflated.poisson"')
})

test_that("pglmm_diagnose(): the likelihood, and fits without the record of their warnings", {
  d <- diagnose_data()
  d$part <- d$count + 0.25
  expect_match(found(qpglmm(part ~ x + (1 | g), d, "poisson", add.obs.re = FALSE), "warning", "likelihood")$message, "non-integer")
  m <- qpglmm(count ~ x + (1 | g), d, "poisson", add.obs.re = FALSE)
  expect_true("likelihood" %in% pglmm_diagnose(m)$check)
  m$fit_warnings <- NULL
  s <- pglmm_diagnose(m)
  expect_identical(s$status, "note")
  expect_match(s$message, "earlier version")
  m$convcode <- 1
  expect_match(found(m, "warning", "convergence")$message, "code of the optimizer is 1")
  skip_if_no_inla()
  set.seed(1)
  d$binary <- rbinom(200, 1, 0.5)
  b <- qpglmm(binary ~ x + (1 | g), d, "binomial", bayes = TRUE, add.obs.re = FALSE, prior = "inla.default")
  expect_identical(found(b, "warning", "variances")$terms, "1|g")
  # the fit of the initial values is not that of the model
  b <- qpglmm(count ~ x + (1 | g), d, "poisson", bayes = TRUE, sparse = FALSE, ML.init = TRUE, maxit = 2, add.obs.re = FALSE)
  expect_identical(b$fit_warnings, list())
})

test_that("pglmm_is_singular() and pglmm_diagnose(): random slopes in any units, also with sparse = FALSE", {
  set.seed(3)
  d <- data.frame(g = factor(rep(1:20, each = 10)), x = rnorm(200, sd = 100))
  d$y <- 0.002 * d$x + rnorm(20, sd = 0.01)[d$g] * d$x + rnorm(200)
  for (sparse in c(TRUE, FALSE)) {
    for (k in c(1, 1000)) {
      m <- quiet(pglmm(y ~ x + (0 + x | g), transform(d, x = k * x), sparse = sparse,
                       control = pglmm_control(optimizer = if (sparse) "nlminb" else "subplex")))
      expect_equal(k * m$ss[[1]], 0.0123935, tolerance = 1e-3)
      expect_false(pglmm_is_singular(m))
      expect_true(all(pglmm_diagnose(m)$status == "ok"))
    }
  }
  d$noise <- rnorm(200)
  for (k in c(1e-4, 1)) {
    m <- quiet(pglmm(noise ~ x + (0 + x | g), transform(d, x = k * x), sparse = FALSE, control = pglmm_control(optimizer = "subplex")))
    expect_equal(m$ss[[1]] * k * 100 < 1e-4, c(pglmm_is_singular(m)), ignore_attr = TRUE)
  }
})

test_that("pglmm_diagnose(): hurdle models are checked with the positive values, and ziformula with all", {
  set.seed(1)
  d <- data.frame(g = factor(rep(1:20, each = 20)), x = rnorm(400))
  positive <- rgamma(400, 10, 10 / exp(0.3 * d$x + rnorm(20, sd = 0.3)[d$g]))
  d$y <- ifelse(runif(400) < 0.45, 0, positive)
  d$z <- ifelse(d$y > 0, d$x + rnorm(400, sd = 0.01), rnorm(400))
  m <- qpglmm(y ~ x + z + (1 | g), d, "hurdle.Gamma", ziformula = ~ 1)
  expect_identical(found(m, "note", "fixed effects")$terms, "x, z")
  expect_identical(found(qpglmm(y ~ x + z + (1 | g), subset(d, y > 0), "Gamma"), "note", "fixed effects")$terms, "x, z")
  d$z <- d$x + rnorm(400, sd = 0.01)
  m <- qpglmm(y ~ x + (1 | g), d, "hurdle.Gamma", ziformula = ~ x + z)
  expect_identical(found(m, "note", "zero inflation")$terms, "x, z")
  expect_identical(nrow(found(m, "note", "fixed effects")), 0L)
  # positive values in 4 groups only
  d$y <- ifelse(as.integer(d$g) <= 4 & runif(400) < 0.8, positive, 0)
  m <- qpglmm(y ~ x + (1 | g), d, "hurdle.Gamma")
  expect_match(paste(found(m, "note", "variances")$message, collapse = " "), "g: 4")
})
