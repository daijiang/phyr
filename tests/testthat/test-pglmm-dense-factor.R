# Dense factorizations of M (pglmm_dense_choose()): the same fits as the sparse
# ones, for crossed species and sites

dense_factor_data <- function(n.sp = 15, n.site = 25, seed = 1) {
  set.seed(seed)
  tree <- ape::rcoal(n.sp, tip.label = paste0("sp", seq_len(n.sp)))
  d <- expand.grid(sp = paste0("sp", seq_len(n.sp)), site = paste0("s", seq_len(n.site)), stringsAsFactors = FALSE)
  d$X <- runif(n.site, 0, 10)[match(d$site, paste0("s", seq_len(n.site)))]
  d$Y <- runif(n.site, 0, 10)[match(d$site, paste0("s", seq_len(n.site)))]
  d$x <- rnorm(nrow(d))
  b.sp <- rnorm(n.sp, 0, 0.7)[match(d$sp, tree$tip.label)]
  b.site <- sin(d$X / 2) + cos(d$Y / 3) + rnorm(n.site, 0, 0.3)[match(d$site, paste0("s", seq_len(n.site)))]
  eta <- 0.3 * d$x + b.sp + b.site
  d$y <- eta + rnorm(nrow(d))
  d$yb <- rbinom(nrow(d), 1, plogis(eta - mean(eta)))
  d$yp <- rpois(nrow(d), exp(0.4 * (eta - mean(eta))))
  list(data = d, tree = tree)
}

# a fit with dense factorizations (dense = TRUE) or sparse ones
fit_dense_or_sparse <- function(dense, ...) {
  old <- options(phyr.dense = dense)
  on.exit(options(old))
  pglmm(...)
}

expect_same_fit <- function(a, b, tol = 1e-7) {
  expect_true(isTRUE(a$sparse$pre$dense))
  expect_false(isTRUE(b$sparse$pre$dense))
  expect_equal(a$logLik, b$logLik, tolerance = tol)
  expect_equal(a$B, b$B, tolerance = tol)
  expect_equal(a$B.se, b$B.se, tolerance = tol)
  expect_equal(c(a$s2r, a$s2n), c(b$s2r, b$s2n), tolerance = 1e-5)
  ra <- ranef(a, condVar = TRUE)
  rb <- ranef(b, condVar = TRUE)
  for (k in names(rb)) {
    expect_equal(ra[[k]]$estimate, rb[[k]]$estimate, tolerance = 1e-5)
    expect_equal(ra[[k]]$se, rb[[k]]$se, tolerance = 1e-5)
  }
}

test_that("dense factorizations give the same fits as sparse ones", {
  s <- dense_factor_data()
  d <- s$data
  cov <- list(sp = s$tree)
  for (args in list(
    list(formula = y ~ x + (1 | sp__) + (1 | site), REML = TRUE),
    list(formula = y ~ x + (1 | sp__) + (1 | site), REML = FALSE),
    list(formula = yb ~ x + (1 | sp__) + (1 | site), family = "binomial"),
    list(formula = yp ~ x + (1 | sp__) + (1 | site), family = "poisson", method = "PQL"))) {
    args <- c(args, list(data = d, cov_ranef = cov))
    fit.dense <- suppressMessages(do.call(fit_dense_or_sparse, c(list(dense = TRUE), args)))
    fit.sparse <- suppressMessages(do.call(fit_dense_or_sparse, c(list(dense = FALSE), args)))
    expect_same_fit(fit.dense, fit.sparse)
    nd <- d[c(1:10, 200:210), ]
    old <- options(phyr.dense = TRUE)
    p.dense <- predict(fit.dense, newdata = nd, se.fit = TRUE)
    options(phyr.dense = FALSE)
    p.sparse <- predict(fit.sparse, newdata = nd, se.fit = TRUE)
    options(old)
    expect_equal(p.dense$fit, p.sparse$fit, tolerance = 1e-6)
    expect_equal(p.dense$se.fit, p.sparse$se.fit, tolerance = 1e-6)
  }
})

test_that("dense factorizations: refits and profile intervals", {
  s <- dense_factor_data(seed = 2)
  d <- s$data
  fit <- fit_dense_or_sparse(TRUE, y ~ x + (1 | sp__) + (1 | site), data = d, cov_ranef = list(sp = s$tree))
  fit.sparse <- fit_dense_or_sparse(FALSE, y ~ x + (1 | sp__) + (1 | site), data = d, cov_ranef = list(sp = s$tree))
  expect_equal(pglmm_refitter(fit)(d$y), fit$logLik, tolerance = 1e-8)
  ci <- suppressMessages(suppressWarnings(confint(fit, parm = "1|site")))
  ci.sparse <- suppressMessages(suppressWarnings(confint(fit.sparse, parm = "1|site")))
  expect_equal(ci, ci.sparse, tolerance = 1e-4)
})

test_that("dense factorizations with a spatial mesh", {
  skip_if_not_installed("fmesher")
  s <- dense_factor_data(n.sp = 10, n.site = 30, seed = 3)
  d <- s$data
  m <- pglmm_mesh(~ X + Y, data = d, group = "site", max.edge = 3)
  args <- list(y ~ x + (1 | sp__) + (1 | site__), data = d, cov_ranef = list(sp = s$tree, site = m))
  fit.dense <- suppressWarnings(do.call(fit_dense_or_sparse, c(list(TRUE), args)))
  fit.sparse <- suppressWarnings(do.call(fit_dense_or_sparse, c(list(FALSE), args)))
  expect_same_fit(fit.dense, fit.sparse, tol = 1e-6)
  expect_equal(fit.dense$spatial$range, fit.sparse$spatial$range, tolerance = 1e-4)
})

test_that("dense factorizations are not used when they would not be faster", {
  s <- dense_factor_data(n.sp = 5, n.site = 10)
  # (a small model: the sparse evaluation takes under 5 ms)
  old <- options(phyr.dense = NA)
  on.exit(options(old))
  fit <- pglmm(y ~ x + (1 | sp__) + (1 | site), data = s$data, cov_ranef = list(sp = s$tree))
  expect_false(isTRUE(fit$sparse$pre$dense))
  # models with auxiliary variables (repulsion) never use them
  options(phyr.dense = TRUE)
  fit.rep <- suppressMessages(pglmm(y ~ x + (1 | sp__@site), data = s$data, cov_ranef = list(sp = s$tree),
                                    repulsion = TRUE, sparse = TRUE))
  expect_false(isTRUE(fit.rep$sparse$pre$dense))
})
