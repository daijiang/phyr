# Spatial terms from a mesh (pglmm_mesh(), SPDE fields)

# a Matern field (smoothness 1) with the given range over the sites, or a
# smooth trend (range = NULL)
spatial_data <- function(n.site = 60, n.sp = 8, seed = 1, range = 3) {
  set.seed(seed)
  xy <- cbind(X = runif(n.site, 0, 10), Y = runif(n.site, 0, 10))
  rownames(xy) <- paste0("s", seq_len(n.site))
  surface <- if (is.null(range)) {
    sin(xy[, 1] / 2) + cos(xy[, 2] / 3)
  } else {
    kd <- sqrt(8) / range * as.matrix(dist(xy))
    V <- ifelse(kd > 0, kd * besselK(pmax(kd, 1e-12), 1), 1)
    as.vector(crossprod(chol(V + 1e-8 * diag(n.site)), rnorm(n.site)))
  }
  names(surface) <- rownames(xy)
  d <- expand.grid(sp = paste0("sp", seq_len(n.sp)), site = rownames(xy), stringsAsFactors = FALSE)
  d$X <- xy[d$site, 1]
  d$Y <- xy[d$site, 2]
  d$x <- rnorm(nrow(d))
  d$y <- 1 + 0.5 * d$x + surface[d$site] + rnorm(n.sp)[match(d$sp, unique(d$sp))] + rnorm(nrow(d))
  list(data = d, coords = xy)
}

test_that("a mesh term with a fixed range is the model with its covariance matrix", {
  skip_if_not_installed("fmesher")
  s <- spatial_data()
  m <- pglmm_mesh(s$coords, range = 3)
  fit <- pglmm(y ~ x + (1 | sp) + (1 | site__), data = s$data, cov_ranef = list(site = m))
  # the covariance matrix of the field at the sites: A Q^-1 A'
  field <- pglmm_field_spde(m)
  V <- as.matrix(m$A %*% Matrix::solve(pglmm_field_Q(field), Matrix::t(m$A)))
  dimnames(V) <- list(rownames(s$coords), rownames(s$coords))
  fit.V <- suppressMessages(pglmm(y ~ x + (1 | sp) + (1 | site__), data = s$data, cov_ranef = list(site = V),
                                  standardize_cov = "none"))
  expect_equal(fit$logLik, fit.V$logLik, tolerance = 1e-6)
  expect_equal(fit$B, fit.V$B, tolerance = 1e-5)
  expect_equal(fit$s2r, fit.V$s2r, tolerance = 1e-4)
  expect_equal(unname(fit$spatial$range), 3)
  expect_length(fit$spatial$par, 0)
})

test_that("values and predictions at sites are those of the model with the covariance matrix", {
  skip_if_not_installed("fmesher")
  s <- spatial_data(70, seed = 4)
  new.sites <- paste0("s", 61:70)
  d <- s$data[!s$data$site %in% new.sites, ]
  nd <- s$data[s$data$site %in% new.sites, ]
  # (cutoff: one node per site, so that the covariance matrix of the sites is not singular)
  m <- pglmm_mesh(~ X + Y, data = d, group = "site", cutoff = 1e-4, range = 3)
  fit <- pglmm(y ~ x + (1 | sp) + (1 | site__), data = d, cov_ranef = list(site = m))
  field <- pglmm_field_spde(m)
  A.all <- fmesher::fm_basis(m$mesh, loc = s$coords)
  V.all <- as.matrix(A.all %*% Matrix::solve(pglmm_field_Q(field), Matrix::t(A.all)))
  dimnames(V.all) <- list(rownames(s$coords), rownames(s$coords))
  sites <- unique(d$site)
  fit.V <- suppressMessages(pglmm(y ~ x + (1 | sp) + (1 | site__), data = d,
                                  cov_ranef = list(site = V.all[sites, sites]), standardize_cov = "none"))
  # the field at the sites of the data
  r <- ranef(fit, condVar = TRUE)[["1|site__"]]
  r.V <- ranef(fit.V, condVar = TRUE)[["1|site__"]]
  r.V <- r.V[match(r$site, r.V$site), ]
  expect_setequal(r$site, sites)
  expect_equal(r$estimate, r.V$estimate, tolerance = 1e-5)
  expect_equal(r$se, r.V$se, tolerance = 1e-5)
  p <- predict(fit, newdata = d[1:20, ], se.fit = TRUE)
  p.V <- predict(fit.V, newdata = d[1:20, ], se.fit = TRUE)
  expect_equal(p$fit, p.V$fit, tolerance = 1e-5)
  expect_equal(p$se.fit, p.V$se.fit, tolerance = 1e-5)
  # new sites, from their locations in newdata: the conditional mean of the
  # field (as the best linear unbiased predictions with the covariance matrix)
  p.new <- predict(fit, newdata = nd, se.fit = TRUE, allow.new.levels = TRUE)
  p.new.V <- predict(fit.V, newdata = nd, se.fit = TRUE, allow.new.levels = TRUE, cov_ranef = list(site = V.all))
  expect_equal(p.new$fit, p.new.V$fit, tolerance = 1e-5)
  expect_equal(p.new$se.fit, p.new.V$se.fit, tolerance = 1e-5)
  # without locations, new sites are an error, or zero with allow.new.levels = TRUE
  nd.noloc <- nd[c("sp", "site", "x")]
  expect_error(predict(fit, newdata = nd.noloc, re.form = ~ (1 | site__)), "Give their locations")
  expect_equal(predict(fit, newdata = nd.noloc, allow.new.levels = TRUE),
               predict(fit, newdata = nd.noloc, re.form = ~ (1 | sp)), ignore_attr = TRUE)
  # new values of the field at new sites (simulate with re.form = NA): their
  # covariance matrix
  set.seed(1)
  nd5 <- nd[!duplicated(nd$site), ][1:5, ]
  sims <- pglmm_field_sim_newdata(fit, "1|site__", nd5, 4000, fit$s2r[["1|site__"]])
  V5 <- fit$s2r[["1|site__"]] * V.all[nd5$site, nd5$site]
  expect_lt(max(abs(stats::cov(t(sims)) - V5)) / max(V5), 0.08)
  expect_equal(nrow(simulate(fit, nsim = 2, newdata = nd, re.form = NA, allow.new.levels = TRUE)), nrow(nd))
})

test_that("refits and profiles estimate the range again", {
  skip_if_not_installed("fmesher")
  s <- spatial_data(50, seed = 7)
  d <- s$data
  m <- pglmm_mesh(s$coords)
  fit <- pglmm(y ~ x + (1 | sp) + (1 | site__), data = d, cov_ranef = list(site = m), REML = FALSE)
  refit <- pglmm_refitter(fit)
  expect_equal(refit(d$y), fit$logLik, tolerance = 1e-8)
  d2 <- d
  d2$y <- simulate(fit, seed = 2)[[1]]
  fit2 <- pglmm(y ~ x + (1 | sp) + (1 | site__), data = d2, cov_ranef = list(site = m), REML = FALSE)
  expect_equal(refit(d2$y), fit2$logLik, tolerance = 1e-8)
  # the profile interval of the range: 1.92 log-likelihood units below the fit
  ci <- confint(fit, parm = "1|site__:range")
  expect_true(ci[1] < fit$spatial$range && fit$spatial$range < ci[2])
  fit.lower <- pglmm(y ~ x + (1 | sp) + (1 | site__), data = d, REML = FALSE,
                     cov_ranef = list(site = pglmm_mesh(s$coords, mesh = m$mesh, range = ci[1])))
  expect_equal(fit$logLik - fit.lower$logLik, qchisq(0.95, 1) / 2, tolerance = 1e-3)
  expect_true("1|site__:range" %in% rownames(confint(fit, parm = "random")))
})

test_that("the gradient over the log range is that of the likelihood", {
  skip_if_not_installed("fmesher")
  s <- spatial_data(40)
  m <- pglmm_mesh(s$coords)
  d <- s$data
  terms <- pglmm_sparse_terms(y ~ x + (1 | sp) + (1 | site__), d, list(site = m))$terms
  setup <- pglmm_sparse_setup(model.matrix(~ x, d), d$y, terms)
  fields <- pglmm_field_terms(setup, terms)
  theta <- c(0.7, 0.4, 0.8)
  for (REML in c(TRUE, FALSE)) {
    f <- function(log.range) {
      pglmm_sparse_LL(theta, pglmm_field_update(setup, fields, log.range)$setup, REML)
    }
    updated <- pglmm_field_update(setup, fields, log(2.5))
    evaluation <- pglmm_sparse_eval(theta, updated$setup)
    h <- 1e-5
    expect_equal(pglmm_field_LL_grad(updated$setup, updated$fields, evaluation, REML),
                 (f(log(2.5) + h) - f(log(2.5) - h)) / (2 * h), tolerance = 1e-6)
  }
})

test_that("the range is estimated at the maximum of the profile likelihood", {
  skip_if_not_installed("fmesher")
  s <- spatial_data()
  m <- pglmm_mesh(s$coords)
  fit <- pglmm(y ~ x + (1 | sp) + (1 | site__), data = s$data, cov_ranef = list(site = m))
  range <- unname(fit$spatial$range)
  expect_true(range > m$range.bounds[1] && range < m$range.bounds[2])
  # fits with the range fixed a little away have lower likelihoods
  for (r in range * c(0.9, 1.1)) {
    fit.r <- pglmm(y ~ x + (1 | sp) + (1 | site__), data = s$data,
                   cov_ranef = list(site = pglmm_mesh(s$coords, mesh = m$mesh, range = r)))
    expect_lt(fit.r$logLik, fit$logLik)
  }
  # the derivative-free optimizers (profile over the range) give the same fit
  fit.sub <- pglmm(y ~ x + (1 | sp) + (1 | site__), data = s$data, cov_ranef = list(site = m),
                   optimizer = "subplex")
  expect_equal(fit.sub$logLik, fit$logLik, tolerance = 1e-5)
  expect_equal(fit.sub$spatial$range, fit$spatial$range, tolerance = 1e-2)
  expect_equal(fit$df, 3 + 3 + 1) # (B, three variances and the residual one, the range)
  expect_output(print(fit), "Range of the spatial terms")
})

test_that("a range at its bound gives a warning", {
  skip_if_not_installed("fmesher")
  s <- spatial_data(range = NULL) # a large-scale trend: the range goes to its upper bound
  expect_warning(pglmm(y ~ x + (1 | sp) + (1 | site__), data = s$data,
                       cov_ranef = list(site = pglmm_mesh(s$coords))), "at its bound")
})

test_that("pglmm_mesh() takes the locations from the data", {
  skip_if_not_installed("fmesher")
  s <- spatial_data(30)
  m1 <- pglmm_mesh(s$coords)
  m2 <- pglmm_mesh(~ X + Y, data = s$data, group = "site")
  expect_equal(m1$coords, m2$coords, ignore_attr = TRUE)
  bad <- s$data
  bad$X[2] <- bad$X[2] + 1 # site s1 at two locations
  expect_error(pglmm_mesh(~ X + Y, data = bad, group = "site"), "more than one location")
  expect_error(pglmm_mesh(unname(s$coords)), "row names")
})

test_that("models without spatial terms yet give clear errors", {
  skip_if_not_installed("fmesher")
  s <- spatial_data(30)
  m <- pglmm_mesh(s$coords)
  d <- s$data
  d$z <- rpois(nrow(d), 2)
  expect_error(pglmm(z ~ x + (1 | site__), data = d, family = "poisson", cov_ranef = list(site = m)),
               "only available for gaussian")
  expect_error(pglmm(y ~ x + (1 | site__), data = d, cov_ranef = list(site = m), sparse = FALSE),
               "need sparse = TRUE")
  expect_error(pglmm(y ~ x + (1 | sp@site__), data = d, cov_ranef = list(site = m)), "nested terms")
  d$site[1] <- "elsewhere"
  expect_error(pglmm(y ~ x + (1 | site__), data = d, cov_ranef = list(site = m)), "not in the mesh")
})
