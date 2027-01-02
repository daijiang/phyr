# Centred, scaled and orthogonal covariates of the maximum likelihood fits (R/pglmm-scaling.R)

scaled_data <- function() {
  set.seed(1)
  d <- expand.grid(sp = paste0("t", 1:25), site = paste0("s", 1:10))
  d$x <- rnorm(250)
  eta <- 0.2 + 0.5 * d$x + rnorm(25, 0, 0.7)[d$sp] + rnorm(10, 0, 0.5)[d$site]
  d$y <- eta + rnorm(250)
  d$count <- rpois(250, exp(eta))
  d$f <- factor(rep(1:2, 125))
  d$v <- 0.05
  d
}

test_that("the map of the columns of X: coefficients, determinant and constant", {
  set.seed(2)
  x <- rnorm(60)
  f <- rep(0:1, 30)
  for (x0 in c(0, 1e6)) {
    X <- model.matrix(~ x * f, list(x = x + x0, f = f))
    s <- pglmm_x_cond(X)
    Xs <- X %*% s$A
    expect_gt(rcond(crossprod(Xs) / 60), 1e-4)
    expect_equal(s$logdetA, sum(log(diag(s$A))))
    b <- c(1, 2, 3, 4)
    # (the main effect of f, for x = 0, is known to 1e-6 of x0 times the interaction)
    expect_equal(as.vector(s$A %*% qr.coef(qr(Xs), X %*% b))[c(2, 4)], b[c(2, 4)], tolerance = 1e-5)
    # (well-conditioned columns are only centred and scaled)
    expect_equal(isTRUE(all.equal(s$A, pglmm_x_cond(X, joint = FALSE)$A)), x0 == 0)
  }
  # dependent columns: left as they are, for the check of the model
  X <- cbind(1, x, 2 * x)
  expect_equal(pglmm_x_cond(X)$A, pglmm_x_cond(X, joint = FALSE)$A)
  X <- cbind(1, x = x + 5, z = x + rnorm(60), x^3)
  M <- pglmm_x_orthogonal(X)
  expect_equal(crossprod(X %*% M) / 60, diag(4), tolerance = 1e-8, ignore_attr = TRUE)
  expect_true(all(diag(M) > 0) && all(M[lower.tri(M)] == 0))
})

test_that("interactions with a covariate very far from zero: the same fit", {
  d <- scaled_data()
  fits <- list(
    function(d) qpglmm(count ~ x * f + (1 | sp) + (1 | site), d, family = "poisson", add.obs.re = FALSE),
    function(d) qpglmm(y ~ x * f + (1 | sp) + (1 | site), d),
    function(d) qpglmm(y ~ x * f + (1 | sp), d, REML = TRUE, sparse = FALSE),
    function(d) qpglmm(y ~ f * x + (1 | sp) + (1 | site), d, samp_var = v)
  )
  new <- d[c(3, 50), ]
  for (fit in fits) {
    get <- function(x0) {
      m <- fit(transform(d, x = x + x0))
      p <- predict(m, transform(new, x = x + x0), se.fit = TRUE, re.form = NA)
      list(m$B[4], m$B.se[4], m$B.pvalue[4], confint(m)[4, ], m$logLik, unname(fitted(m)), unname(p$fit[, 1]), unname(p$se.fit))
    }
    ref <- get(0)
    # (the standard error was 1.5e-7 instead of 0.1 with 1e6)
    for (x0 in c(3e5, 1e6, 5e6)) expect_equal(get(x0), ref, tolerance = 1e-4)
  }
})

test_that("ordinal, tweedie and hurdle.Gamma models: the same fit for other units and origins", {
  d <- scaled_data()
  set.seed(7)
  mu <- exp(0.2 + 0.5 * d$x + rnorm(25, 0, 0.6)[d$sp])
  d$z <- rnorm(250)
  positive <- rgamma(250, 3, 3 / mu)
  d$ordinal <- 1 + findInterval(log(mu) + rlogis(250), c(0, 1.5, 3))
  d$tweedie <- pglmm_family_tweedie()$simulate(mu, c(1.4, 1.5), 1)
  d$hurdle.Gamma <- ifelse(runif(250) < plogis(-0.7 + 0.6 * d$z), 0, positive)
  new <- d[c(3, 50), ]
  for (family in c("ordinal", "tweedie", "hurdle.Gamma")) {
    # (k, x0: units and origin of the covariates; s: units of the response)
    get <- function(k = 1, x0 = 0, s = 1) {
      convert <- function(d) transform(d, x = k * x + x0, z = k * z + x0, o = 0.1 * z)
      e <- convert(d)
      e$y <- s * d[[family]]
      m <- qpglmm(y ~ x * f + offset(o) + (1 | sp) + (1 | site), e, family, ziformula = if (family == "hurdle.Gamma") ~ z)
      type <- if (family == "ordinal") "prob" else "response"
      p <- predict(m, convert(new), se.fit = TRUE, re.form = NA, type = type)
      unname(c(k * c(m$B[4], m$B.se[4], confint(m)[4, ], m$zi.coef["z"], m$zi.se["z"]), m$B.pvalue[4], m$s2r,
               m$logLik + if (s != 1) sum(e$y > 0) * log(s) else 0, as.vector(p$fit) / s, as.vector(p$se.fit) / s))
    }
    ref <- get()
    for (change in c(list(list(x0 = 1e6), list(k = 1e4), list(k = 1e-4, x0 = 2)),
                     if (family != "ordinal") list(list(s = 1e-3), list(s = 1e6)))) {
      expect_equal(do.call(get, change), ref, tolerance = 2e-4, info = paste(family, deparse1(change)))
    }
  }
})

test_that("the heterogeneity test does not depend on the origin of the response and covariates", {
  d <- scaled_data()
  set.seed(3)
  d$v <- runif(250, 0.3, 1)
  get <- function(d) {
    h <- pglmm_heterogeneity(qpglmm(y ~ x + offset(o) + (1 | sp) + (1 | site), d, samp_var = v))
    c(h$QE, h$QE.pvalue, h$typical.samp_var, h$table$I2)
  }
  d$o <- 0
  ref <- get(d)
  lm.fit <- lm(y ~ x, d, weights = 1 / d$v)
  expect_equal(ref[1], sum(residuals(lm.fit)^2 / d$v))
  P <- diag(1 / d$v) - (1 / d$v) * model.matrix(lm.fit) %*% summary(lm.fit)$cov.unscaled %*% t(model.matrix(lm.fit) / d$v)
  expect_equal(ref[3], 248 / sum(diag(P)))
  for (e in list(transform(d, y = y + 1e7), transform(d, x = x + 1e7), transform(d, y = y + 1e7, o = 1e7))) {
    expect_equal(get(e), ref, tolerance = 1e-5)
  }
})

test_that("models that are not nested are an error, whatever the origin of the covariates", {
  d <- scaled_data()
  set.seed(20)
  d$z <- rnorm(250)
  d$w <- rnorm(250)
  for (x0 in c(0, 1e7)) {
    e <- transform(d, z = z + x0)
    small <- qpglmm(y ~ z + (1 | sp), e)
    big <- qpglmm(y ~ x + w + (1 | sp), e)
    expect_error(pglmm_check_nested_fixed(small, big), "not nested")
    # nested: another coding, and a slope fixed by an offset
    expect_no_error(pglmm_check_nested_fixed(small, qpglmm(y ~ I(2 * z + 3) + x + (1 | sp), e)))
    expect_no_error(pglmm_check_nested_fixed(qpglmm(y ~ x + offset(z) + (1 | sp), e), qpglmm(y ~ x + z + (1 | sp), e)))
  }
})
