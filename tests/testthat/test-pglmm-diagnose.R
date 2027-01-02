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
    expect_null(m$fit_warnings)
    expect_identical("approximation" %in% s$check, pglmm_is_laplace(m))
    expect_output(print(s), "No problem found: convergence")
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
