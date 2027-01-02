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
  expect_error(predict(fit, newdata = nd.noloc, re.form = ~ (1 | site__)), "Give the locations")
  expect_warning(p.noloc <- predict(fit, newdata = nd.noloc, allow.new.levels = TRUE), "without coordinates")
  expect_equal(p.noloc,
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
  skip_long_on_cran()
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
                       cov_ranef = list(site = pglmm_mesh(s$coords)), REML = TRUE), "range of 1|site__ is at its upper bound",
                 fixed = TRUE)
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
  expect_error(pglmm(z ~ x + (1 | site__), data = d, family = "poisson", cov_ranef = list(site = m), method = "PQL"),
               "need method = \"Laplace\"")
  expect_error(pglmm(y ~ x + (1 | site__), data = d, cov_ranef = list(site = m), sparse = FALSE),
               "need sparse = TRUE")
  expect_error(pglmm(y ~ x + (1 | sp__@site__), data = d, cov_ranef = list(site = m, sp = ape::rcoal(8, paste0("sp", 1:8))),
                     repulsion = TRUE), "repulsion")
  d$site[1] <- "elsewhere"
  expect_error(pglmm(y ~ x + (1 | site__), data = d, cov_ranef = list(site = m)), "not in the mesh")
})

# the dense model with the covariance matrix A Q^-1 A' of a mesh with a fixed
# range (one node per site, so that the matrix is not singular)
spatial_dense_pair <- function(s, d, range = 3, max.edge = 3) {
  m <- pglmm_mesh(~ X + Y, data = d, group = "site", cutoff = 1e-4, max.edge = max.edge, range = range)
  A.all <- fmesher::fm_basis(m$mesh, loc = s$coords)
  V.all <- as.matrix(A.all %*% Matrix::solve(pglmm_field_Q(pglmm_field_spde(m)), Matrix::t(A.all)))
  dimnames(V.all) <- list(rownames(s$coords), rownames(s$coords))
  list(mesh = m, V.all = V.all)
}

test_that("nested terms with a mesh are the models with the Kronecker products of covariance matrices", {
  skip_if_not_installed("fmesher")
  s <- spatial_data(30, n.sp = 6, seed = 12)
  d <- s$data
  tree <- ape::rcoal(6, tip.label = paste0("sp", 1:6))
  pair <- spatial_dense_pair(s, d)
  sites <- unique(d$site)
  V <- pair$V.all[sites, sites]
  for (form in c("y ~ x + (1 | sp) + (1 | site__) + (1 | sp@site__)",
                 "y ~ x + (1 | sp__) + (1 | site__) + (1 | sp__@site__)",
                 "y ~ x + (1 | site__@sp)")) {
    fm <- as.formula(form)
    fit <- pglmm(fm, data = d, cov_ranef = list(sp = tree, site = pair$mesh))
    fit.V <- suppressMessages(pglmm(fm, data = d, cov_ranef = list(sp = tree, site = V), standardize_cov = "none"))
    expect_equal(fit$logLik, fit.V$logLik, tolerance = 1e-6, info = form)
    expect_equal(fit$B, fit.V$B, tolerance = 1e-5, info = form)
    nested <- names(fit$s2n)
    r <- ranef(fit, condVar = TRUE)[[nested]]
    r.V <- ranef(fit.V, condVar = TRUE)[[nested]]
    r.V <- r.V[match(paste(r$sp, r$site), paste(r.V$sp, r.V$site)), ]
    expect_equal(r$estimate, r.V$estimate, tolerance = 1e-4, info = form)
    expect_equal(r$se, r.V$se, tolerance = 1e-4, info = form)
    p <- predict(fit, newdata = d[1:25, ], se.fit = TRUE)
    p.V <- predict(fit.V, newdata = d[1:25, ], se.fit = TRUE)
    expect_equal(p$fit, p.V$fit, tolerance = 1e-5, info = form)
    expect_equal(p$se.fit, p.V$se.fit, tolerance = 1e-5, info = form)
  }
})

test_that("nested terms with a mesh: estimated range, gradient, new sites and simulations", {
  skip_if_not_installed("fmesher")
  s <- spatial_data(40, n.sp = 5, seed = 13)
  new.sites <- paste0("s", 36:40)
  d <- s$data[!s$data$site %in% new.sites, ]
  nd <- s$data[s$data$site %in% new.sites, ]
  m <- pglmm_mesh(~ X + Y, data = d, group = "site", max.edge = 3, share_range = FALSE)
  fm <- y ~ x + (1 | sp) + (1 | site__) + (1 | sp@site__)
  # the gradient over the log range of the nested term
  terms <- pglmm_sparse_terms(fm, d, list(site = m))$terms
  setup <- pglmm_sparse_setup(model.matrix(~ x, d), d$y, terms)
  fields <- pglmm_field_terms(setup, terms)
  expect_length(fields, 2)
  theta <- c(0.5, 0.4, 0.8, 0.6)
  par <- log(c(3, 2))
  f <- function(par) pglmm_sparse_LL(theta, pglmm_field_update(setup, fields, par)$setup, TRUE)
  updated <- pglmm_field_update(setup, fields, par)
  grad <- pglmm_field_LL_grad(updated$setup, updated$fields, pglmm_sparse_eval(theta, updated$setup), TRUE)
  h <- 1e-5
  expect_equal(grad, c((f(par + c(h, 0)) - f(par - c(h, 0))) / (2 * h), (f(par + c(0, h)) - f(par - c(0, h))) / (2 * h)),
               tolerance = 1e-6)
  # one range per spatial term (at their bounds with these data: no warning here)
  fit <- suppressWarnings(pglmm(fm, data = d, cov_ranef = list(site = m)))
  expect_named(fit$spatial$range, c("1|site__", "1|sp@site__"))
  expect_equal(pglmm_refitter(fit)(d$y), fit$logLik, tolerance = 1e-8)
  # new sites from their locations: the conditional means from the nodes
  p <- predict(fit, newdata = nd, allow.new.levels = TRUE)
  expect_true(all(is.finite(p)))
  expect_error(predict(fit, newdata = nd[c("sp", "site", "x")], re.form = ~ (1 | sp@site__)),
               "not in the fit or in its mesh")
  # new values of the nested field at the sites of newdata: their covariance
  # matrix s2 kronecker(V_site, I)
  set.seed(3)
  nd2 <- nd[nd$site %in% new.sites[1:2] & nd$sp %in% c("sp1", "sp2"), ]
  sims <- pglmm_field_sim_newdata(fit, "1|sp@site__", nd2, 4000, 1)
  field <- pglmm_field_spde(m)
  field$par[] <- log(fit$spatial$range[["1|sp@site__"]])
  A <- fmesher::fm_basis(m$mesh, loc = as.matrix(nd2[c("X", "Y")]))
  V2 <- as.matrix(A %*% Matrix::solve(pglmm_field_Q(field), Matrix::t(A))) * outer(nd2$sp, nd2$sp, "==")
  expect_lt(max(abs(stats::cov(t(sims)) - V2)) / max(V2), 0.08)
})

test_that("spatial terms of a mesh share one range (share_range = TRUE)", {
  skip_long_on_cran()
  skip_if_not_installed("fmesher")
  s <- spatial_data(30, n.sp = 6, seed = 21)
  d <- s$data
  tree <- ape::rcoal(6, tip.label = paste0("sp", 1:6))
  m <- pglmm_mesh(~ X + Y, data = d, group = "site", max.edge = 3)
  expect_output(print(m), "shared by its terms")
  fm <- y ~ x + (1 | sp__) + (1 | site__) + (1 | sp__@site__)
  # the gradient over the shared log range: the sum over the terms
  terms <- pglmm_sparse_terms(fm, d, list(sp = tree, site = m))$terms
  setup <- pglmm_sparse_setup(model.matrix(~ x, d), d$y, terms)
  fields <- pglmm_field_terms(setup, terms)
  expect_length(fields, 2)
  expect_named(pglmm_field_par(fields)$par, "site:log.range")
  theta <- c(0.5, 0.4, 0.8, 0.6, 0.7)
  f <- function(par) pglmm_sparse_LL(theta, pglmm_field_update(setup, fields, par)$setup, TRUE)
  updated <- pglmm_field_update(setup, fields, log(3))
  expect_equal(vapply(updated$fields, function(f) f$field$par[[1]], 1), rep(log(3), 2))
  grad <- pglmm_field_LL_grad(updated$setup, updated$fields, pglmm_sparse_eval(theta, updated$setup), TRUE)
  h <- 1e-5
  expect_equal(grad, (f(log(3) + h) - f(log(3) - h)) / (2 * h), tolerance = 1e-6)
  # the fit: one range, the maximum of the log-likelihood over a common fixed range
  fit <- pglmm(fm, data = d, cov_ranef = list(sp = tree, site = m), REML = FALSE)
  r <- fit$spatial$range
  expect_named(r, c("1|site__", "1|sp__@site__"))
  expect_equal(r[[1]], r[[2]])
  expect_named(fit$spatial$par, "site:log.range")
  ll.at <- function(range) {
    m.r <- pglmm_mesh(~ X + Y, data = d, group = "site", mesh = m$mesh, range = range)
    pglmm(fm, data = d, cov_ranef = list(sp = tree, site = m.r), REML = FALSE)$logLik
  }
  expect_equal(ll.at(r[[1]]), fit$logLik, tolerance = 1e-6)
  expect_lt(max(ll.at(r[[1]] * 0.8), ll.at(r[[1]] * 1.25)), fit$logLik)
  # one range for each term: at least the log-likelihood of the shared one
  m.free <- pglmm_mesh(~ X + Y, data = d, group = "site", mesh = m$mesh, share_range = FALSE)
  # (here the range of 1|sp__@site__ at its bound, with a warning)
  fit.free <- suppressWarnings(pglmm(fm, data = d, cov_ranef = list(sp = tree, site = m.free), REML = FALSE))
  expect_named(fit.free$spatial$par, c("1|site__:log.range", "1|sp__@site__:log.range"))
  expect_gte(fit.free$logLik, fit$logLik - 1e-6)
  # (one parameter less: the ranges of the two terms are one)
  expect_equal(AIC(fit.free) - AIC(fit), -2 * (fit.free$logLik - fit$logLik) + 2)
  out <- capture.output(summary(fit))
  expect_true(any(grepl("1|site__, 1|sp__@site__: one range, site:range in confint()", out, fixed = TRUE)))
  ci <- confint(fit, parm = "site:range")
  expect_true(ci[1] < r[[1]] && r[[1]] < ci[2])
  expect_equal(pglmm_refitter(fit)(d$y), fit$logLik, tolerance = 1e-8)
  # Laplace fits (the same range for both terms, and the maximum of the
  # log-likelihood over a fixed range)
  d$z <- stats::rpois(nrow(d), exp(0.5 * d$y))
  fm.z <- z ~ x + (1 | site__) + (1 | sp@site__)
  fit.z <- pglmm(fm.z, data = d, cov_ranef = list(site = m), family = "poisson", REML = FALSE)
  r.z <- fit.z$spatial$range[[1]]
  expect_equal(fit.z$spatial$range[[2]], r.z)
  ll.z.at <- function(range) {
    m.z <- pglmm_mesh(~ X + Y, data = d, group = "site", mesh = m$mesh, range = range)
    pglmm(fm.z, data = d, cov_ranef = list(site = m.z), family = "poisson", REML = FALSE)$logLik
  }
  expect_lt(max(ll.z.at(r.z * 0.95), ll.z.at(r.z * 1.05)), fit.z$logLik)
  expect_gt(min(ll.z.at(r.z * 0.95), ll.z.at(r.z * 1.05)), fit.z$logLik - 0.05)
  expect_false(is.null(fit.z$B.cov))
  # bayes = TRUE: one range per term, with a message
  skip_if_no_inla()
  skip_slow()
  expect_message(fit.b <- pglmm(y ~ x + (1 | site__) + (1 | sp@site__), data = d, cov_ranef = list(site = m), bayes = TRUE),
                 "its own range")
  expect_length(fit.b$spatial$range, 2)
})

test_that("slopes of spatial terms (x | site__) are the model with the covariance matrix", {
  skip_if_not_installed("fmesher")
  s <- spatial_data(30, n.sp = 5, seed = 14)
  d <- s$data
  pair <- spatial_dense_pair(s, d)
  sites <- unique(d$site)
  fit <- pglmm(y ~ x + (x | site__), data = d, cov_ranef = list(site = pair$mesh))
  fit.V <- suppressMessages(pglmm(y ~ x + (x | site__), data = d, cov_ranef = list(site = pair$V.all[sites, sites]),
                                  standardize_cov = "none"))
  expect_equal(fit$logLik, fit.V$logLik, tolerance = 1e-6)
  r <- ranef(fit)[["x|site__"]]
  r.V <- ranef(fit.V)[["x|site__"]]
  expect_equal(r$estimate, r.V$estimate[match(r$site, r.V$site)], tolerance = 1e-5)
  expect_equal(predict(fit, newdata = d[1:20, ]), predict(fit.V, newdata = d[1:20, ]), tolerance = 1e-5)
})

# count and binary responses with a spatial field (and species effects)
spatial_glmm_data <- function(n.site = 50, n.sp = 6, seed = 21) {
  s <- spatial_data(n.site, n.sp = n.sp, seed = seed)
  d <- s$data
  eta <- d$y - mean(d$y)
  set.seed(seed)
  d$z <- rpois(nrow(d), exp(0.5 * eta))
  d$b <- rbinom(nrow(d), 1, stats::plogis(eta))
  list(data = d, coords = s$coords)
}

test_that("Laplace fits with a mesh term with a fixed range are the models with its covariance matrix", {
  skip_if_not_installed("fmesher")
  s <- spatial_glmm_data()
  d <- s$data
  pair <- spatial_dense_pair(s, d)
  sites <- unique(d$site)
  V <- pair$V.all[sites, sites]
  for (args in list(list(formula = z ~ x + (1 | sp) + (1 | site__), family = "poisson", REML = TRUE),
                    list(formula = z ~ x + (1 | sp) + (1 | site__), family = "poisson", REML = FALSE),
                    list(formula = b ~ x + (1 | sp) + (1 | site__), family = "binomial", REML = TRUE))) {
    fit <- suppressMessages(do.call(pglmm, c(args, list(data = d, cov_ranef = list(site = pair$mesh)))))
    fit.V <- suppressMessages(do.call(pglmm, c(args, list(data = d, cov_ranef = list(site = V), standardize_cov = "none"))))
    info <- paste(args$family, args$REML)
    expect_equal(fit$logLik, fit.V$logLik, tolerance = 1e-6, info = info)
    # (the intercept and the field at the sites trade off along a nearly flat
    # direction of the likelihood: with ML, the same log-likelihood to 1e-8
    # and intercepts 4e-5 apart)
    expect_equal(fit$B, fit.V$B, tolerance = 1e-4, info = info)
    expect_equal(fit$B.se, fit.V$B.se, tolerance = 1e-4, info = info)
    r <- ranef(fit, condVar = TRUE)[["1|site__"]]
    r.V <- ranef(fit.V, condVar = TRUE)[["1|site__"]]
    r.V <- r.V[match(r$site, r.V$site), ]
    expect_equal(r$estimate, r.V$estimate, tolerance = 1e-4, info = info)
    expect_equal(r$se, r.V$se, tolerance = 1e-5, info = info)
    p <- predict(fit, newdata = d[1:30, ], se.fit = TRUE)
    p.V <- predict(fit.V, newdata = d[1:30, ], se.fit = TRUE)
    expect_equal(p$fit, p.V$fit, tolerance = 1e-5, info = info)
    expect_equal(p$se.fit, p.V$se.fit, tolerance = 1e-5, info = info)
  }
})

test_that("Laplace fits: the gradient over the log range is that of the likelihood", {
  skip_if_not_installed("fmesher")
  s <- spatial_glmm_data()
  d <- s$data
  m <- pglmm_mesh(~ X + Y, data = d, group = "site", max.edge = 3)
  terms <- pglmm_sparse_terms(z ~ x + (1 | sp) + (1 | site__), d, list(site = m))$terms
  X <- model.matrix(~ x, d)
  setup <- pglmm_sparse_setup(X, NULL, terms, weights = TRUE)
  lap <- pglmm_laplace_prep(setup, X, d$z, NULL, "poisson", TRUE)
  updated <- pglmm_laplace_fields(lap, pglmm_field_terms(setup, terms))
  for (REML in c(TRUE, FALSE)) {
    par <- c(if (!REML) c(0.1, 0.3), 0.6, 0.4, 0.8, 0.3)
    ll <- function(log.range) {
      u <- pglmm_laplace_fields(updated$lap, updated$fields, log.range)
      state <- new.env()
      state$beta <- state$beta0 <- c(0.1, 0.3)
      state$v <- rep(0, setup$q)
      state$o <- rep(0, nrow(d))
      keep <- new.env()
      list(ll = pglmm_laplace_ll(par, u$lap, state, REML, fit.beta = REML, keep = keep), keep = keep, u = u)
    }
    at <- ll(log(2.5))
    grad <- pglmm_laplace_grad(at$keep$md, at$keep$ss, at$u$lap, REML, REML, fields = at$u$fields)$field
    h <- 1e-4
    expect_equal(grad, (ll(log(2.5) + h)$ll - ll(log(2.5) - h)$ll) / (2 * h), tolerance = 1e-6, info = paste(REML))
  }
})

test_that("Laplace fits: refits and profiles estimate the range again", {
  skip_if_not_installed("fmesher")
  s <- spatial_glmm_data(seed = 22)
  d <- s$data
  m <- pglmm_mesh(~ X + Y, data = d, group = "site", max.edge = 3)
  for (REML in c(TRUE, FALSE)) {
    fit <- suppressMessages(pglmm(z ~ x + (1 | sp) + (1 | site__), data = d, family = "poisson",
                                  cov_ranef = list(site = m), REML = REML))
    expect_named(fit$spatial$range, "1|site__")
    set.seed(4)
    y.sim <- simulate(fit, nsim = 1)[[1]]
    d.sim <- d
    d.sim$z <- y.sim
    full <- suppressMessages(suppressWarnings(pglmm(z ~ x + (1 | sp) + (1 | site__), data = d.sim, family = "poisson",
                                                    cov_ranef = list(site = m), REML = REML)))
    expect_equal(pglmm_refitter(fit)(y.sim), full$logLik, tolerance = 1e-6)
  }
  ci <- confint(fit, parm = "1|site__:range")
  prof <- pglmm_profile_fun(fit)
  drops <- prof$ll0 - c(prof$prof("1|site__:range", ci[1]^2), prof$prof("1|site__:range", ci[2]^2))
  # (a limit at a bound of the range: the profile there is above the cut)
  at.bound <- abs(log(ci) - log(m$range.bounds)) < 1e-6
  cut <- stats::qchisq(0.95, 1) / 2
  expect_equal(drops[!at.bound], rep(cut, sum(!at.bound)), tolerance = 1e-3)
  expect_true(all(drops[at.bound] < cut))
})

test_that("Laplace fits with nested spatial terms are the models with the Kronecker products", {
  skip_if_not_installed("fmesher")
  s <- spatial_glmm_data(n.site = 30, n.sp = 5, seed = 23)
  d <- s$data
  pair <- spatial_dense_pair(s, d)
  sites <- unique(d$site)
  fm <- b ~ x + (1 | sp) + (1 | site__) + (1 | sp@site__)
  fit <- suppressMessages(pglmm(fm, data = d, family = "binomial", cov_ranef = list(site = pair$mesh)))
  fit.V <- suppressMessages(pglmm(fm, data = d, family = "binomial", cov_ranef = list(site = pair$V.all[sites, sites]),
                                  standardize_cov = "none"))
  expect_equal(fit$logLik, fit.V$logLik, tolerance = 1e-6)
  expect_equal(fit$B, fit.V$B, tolerance = 1e-5)
})

test_that("Laplace fits: the standard errors of the fixed effects include the uncertainty of the range", {
  skip_if_not_installed("fmesher")
  s <- spatial_glmm_data(n.site = 60, n.sp = 5, seed = 24)
  d <- s$data
  d$xs <- d$X / 10 + stats::rnorm(nrow(d), 0, 0.05) # a spatially structured covariate
  m <- pglmm_mesh(~ X + Y, data = d, group = "site", max.edge = 3)
  for (REML in c(TRUE, FALSE)) {
    fit <- suppressMessages(pglmm(z ~ x + xs + (1 | sp) + (1 | site__), data = d, family = "poisson",
                                  cov_ranef = list(site = m), REML = REML, add.obs.re = FALSE))
    # the same model with the range fixed at its estimate: the same fit, with
    # the standard errors for that range
    m.fixed <- pglmm_mesh(~ X + Y, data = d, group = "site", mesh = m$mesh, range = fit$spatial$range[[1]])
    fit.fixed <- suppressMessages(pglmm(z ~ x + xs + (1 | sp) + (1 | site__), data = d, family = "poisson",
                                        cov_ranef = list(site = m.fixed), REML = REML, add.obs.re = FALSE))
    expect_equal(fit$logLik, fit.fixed$logLik, tolerance = 1e-6)
    expect_equal(fit$B, fit.fixed$B, tolerance = 1e-4)
    ratio <- fit$B.se[, 1] / fit.fixed$B.se[, 1]
    expect_true(all(ratio > 1 - 1e-4), info = paste(REML))
    expect_gt(ratio[["xs"]], 1.001)
  }
})

# Bayesian fits (INLA) ----

test_that("bayes = TRUE: a mesh term is the SPDE model of INLA, with its summaries", {
  skip_if_not_installed("fmesher")
  skip_if_no_inla()
  s <- spatial_data(40, n.sp = 4, seed = 5, range = NULL)
  d <- s$data
  m <- pglmm_mesh(~ X + Y, data = d, group = "site")
  ci <- list(int.strategy = "eb", tolerance = 1e-8)
  fit <- quiet(pglmm(y ~ x + (1 | sp) + (1 | site__), data = d, cov_ranef = list(site = m), bayes = TRUE,
                     bayes_options = list(control.inla = ci)))
  # the same model written for INLA, with the same priors, started at the
  # mode of the fit
  n <- nrow(d)
  A <- fmesher::fm_basis(m$mesh, loc = as.matrix(d[, c("X", "Y")]))
  sdres <- sd(residuals(lm(y ~ x, d)))
  pc <- list(prec = list(prior = "pc.prec", param = c(3 * sdres, 0.01)))
  spde <- INLA::inla.spde2.pcmatern(m$mesh, prior.range = m$prior.range, prior.sigma = c(3 * sdres, 0.01))
  # (INLA gets the response and the covariate centred, and the covariate scaled)
  x0 <- mean(d$x)
  x.sd <- sqrt(mean((d$x - x0)^2))
  to_fixed <- function(m) c(mean(d$y) + m[1] - m[2] * x0 / x.sd, m[2] / x.sd)
  pad <- rep(0, m$mesh$n)
  dat <- list(y = d$y - mean(d$y), inla_X1 = c(rep(1, n), pad), inla_X2 = c((d$x - x0) / x.sd, pad),
              sp = c(as.integer(factor(d$sp)), rep(NA, m$mesh$n)), site = c(as.integer(factor(d$site)), rep(NA, m$mesh$n)),
              idx = c(rep(NA, n), seq_len(m$mesh$n)))
  hand <- quiet(INLA::inla(y ~ -1 + inla_X1 + inla_X2 + f(sp, model = "iid", hyper = pc) +
                             f(site, model = "iid", hyper = pc) + f(idx, model = spde),
                           data = dat, control.fixed = fit$inla.model$.args$control.fixed,
                           control.predictor = list(A = cbind(Matrix::Diagonal(n), A), compute = TRUE),
                           control.inla = ci, control.mode = list(theta = fit$inla.model$mode$theta, fixed = TRUE),
                           num.threads = "1:1"))
  expect_equal(fit$inla.model$summary.fixed$mean, to_fixed(hand$summary.fixed$mean), tolerance = 1e-8)
  expect_equal(fit$inla.model$summary.random[[3]]$mean, hand$summary.random$idx$mean, tolerance = 1e-8)
  expect_equal(fit$inla.model$summary.random[[3]]$sd, hand$summary.random$idx$sd, tolerance = 1e-8)
  # the variance is the posterior mean of Stdev^2 (from the marginal of
  # log(Stdev), INLA's internal scale), the range that of Range
  hyper <- fit$inla.model$marginals.hyperpar
  hyper.int <- fit$inla.model$internal.marginals.hyperpar
  expect_equal(fit$s2r[["1|site__"]],
               INLA::inla.emarginal(function(t) exp(2 * t), hyper.int[[grep("^log\\(Stdev\\)", names(hyper.int))]]),
               tolerance = 1e-8)
  expect_equal(fit$s2r[["1|site__"]], INLA::inla.emarginal(function(x) x^2, hyper[[grep("^Stdev", names(hyper))]]),
               tolerance = 1e-3)
  expect_equal(fit$spatial$range[["1|site__"]], INLA::inla.emarginal(identity, hyper[[grep("^Range", names(hyper))]]),
               tolerance = 1e-8)
  # credible intervals: 95% from the summaries of INLA, others from the
  # internal marginals (that of the range and the variance at 95% agree)
  ci95 <- confint(fit)
  expect_true(all(c("1|site__", "1|site__:range") %in% rownames(ci95)))
  expect_equal(unname(ci95["1|site__", ]), fit$inla.model$summary.hyperpar[grep("^Stdev", names(hyper)), c(3, 5)]^2 |>
                 unlist() |> unname(), tolerance = 1e-8)
  ci.marg <- pglmm_bayes_ci(fit, names(fit$B), c("1|site__", "1|site__:range"), 0.025)
  expect_equal(unname(ci.marg[c("1|site__", "1|site__:range"), ]), unname(ci95[c("1|site__", "1|site__:range"), ]),
               tolerance = 0.02)
  ci90 <- confint(fit, level = 0.9)
  expect_true(all(ci90[, 1] > ci95[, 1] & ci90[, 2] < ci95[, 2]))
  expect_output(print(summary(fit)), "Range of the spatial terms \\(estimated\\)")
  # ranef(): the field at the sites, A u_nodes
  re <- ranef(fit)[["1|site__"]]
  A.sites <- fmesher::fm_basis(m$mesh, loc = s$coords[re$site, ])
  expect_equal(re$estimate, as.vector(A.sites %*% hand$summary.random$idx$mean), tolerance = 1e-6)
  # (every site is at a node of the default mesh here, though fmesher's A has,
  # on some platforms, rounding-sized weights next to its ones: the summaries of the sites
  # are those of their nodes, without posterior samples)
  report <- fit$bayes_sparse$report[["1|site__"]]
  expect_null(report$Dlev)
  node <- apply(as.matrix(A.sites), 1, which.max)
  expect_equal(re$sd, hand$summary.random$idx$sd[node], tolerance = 1e-6)
  expect_equal(re$lower, hand$summary.random$idx[["0.025quant"]][node], tolerance = 1e-6)
  # predictions: at the sites of the data, the fitted values; at new
  # locations, the field from the nodes
  nd <- data.frame(sp = "sp1", site = c("s1", "new"), X = c(s$coords["s1", 1], 5), Y = c(s$coords["s1", 2], 5), x = 0)
  p <- predict(fit, newdata = nd, re.form = ~ (1 | site__))
  A.new <- fmesher::fm_basis(m$mesh, loc = as.matrix(nd[, c("X", "Y")]))
  expect_equal(as.vector(p), as.vector(fit$B[1] + A.new %*% hand$summary.random$idx$mean), tolerance = 1e-6)
  expect_error(predict(fit, newdata = nd[2, c("sp", "site", "x")], re.form = ~ (1 | site__)), "not in the fit or in its mesh")
  set.seed(1)
  p.se <- predict(fit, newdata = nd, allow.new.levels = TRUE, se.fit = TRUE)
  expect_true(all(is.finite(p.se$se.fit) & p.se$se.fit > 0))
  expect_equal(dim(simulate(fit, nsim = 2, re.form = NA)), c(n, 2L))
})

test_that("bayes = TRUE: nested, slopes, fixed ranges, offsets and sparse_method = \"flow\" with a mesh", {
  skip_if_not_installed("fmesher")
  skip_if_no_inla()
  skip_slow()
  s <- spatial_glmm_data(40, n.sp = 4, seed = 7)
  d <- s$data
  d$eff <- exp(rnorm(nrow(d), 0, 0.3))
  m <- pglmm_mesh(~ X + Y, data = d, group = "site")
  # the replicates of 1|sp@site__ are ordered as INLA's (site__@sp is the
  # same model with the other order of the columns of the term)
  a <- quiet(pglmm(z ~ x + (1 | sp@site__), data = d, family = "poisson", cov_ranef = list(site = m), bayes = TRUE))
  b <- quiet(pglmm(z ~ x + (1 | site__@sp), data = d, family = "poisson", cov_ranef = list(site = m), bayes = TRUE))
  # (INLA's value differs between runs of the same model, and maybe more on other computers, e.g. those of the CI)
  expect_equal(a$logLik, b$logLik, tolerance = 1e-3)
  ra <- ranef(a)[[1]]
  rb <- ranef(b)[[1]]
  expect_equal(ra$estimate, rb$estimate[match(paste(ra$sp, ra$site), paste(rb$sp, rb$site))], tolerance = 1e-3)
  # ... and close to the Laplace fit
  l <- quiet(pglmm(z ~ x + (1 | sp@site__), data = d, family = "poisson", cov_ranef = list(site = m)))
  rl <- ranef(l)[[1]]
  expect_gt(cor(ra$estimate, rl$estimate[match(paste(ra$sp, ra$site), paste(rl$sp, rl$site))]), 0.98)
  # offsets with the matrix A, and the flow of a phylogeny with a mesh
  phy <- ape::rcoal(4, tip.label = paste0("sp", 1:4))
  f.flow <- quiet(pglmm(z ~ x + offset(log(eff)) + (1 | sp__) + (1 | site__), data = d, family = "poisson",
                        cov_ranef = list(site = m, sp = phy), bayes = TRUE, sparse_method = "flow"))
  f.prec <- quiet(pglmm(z ~ x + offset(log(eff)) + (1 | sp__) + (1 | site__), data = d, family = "poisson",
                        cov_ranef = list(site = m, sp = phy), bayes = TRUE))
  # (two latent models of INLA: their approximations of the marginal
  # likelihood differ by up to about 1e-4 relative, once 9e-4, with the threads of INLA,
  # and the posterior means of the range by up to a few percent from one run
  # to the next)
  expect_equal(f.flow$logLik, f.prec$logLik, tolerance = 2e-3)
  expect_equal(fitted(f.flow), fitted(f.prec), tolerance = 0.01)
  expect_equal(f.flow$spatial$range, f.prec$spatial$range, tolerance = 0.05)
  # a slope with a fixed range: no range among the hyperparameters
  m.fix <- pglmm_mesh(~ X + Y, data = d, group = "site", range = 4)
  f.slope <- quiet(pglmm(z ~ x + (1 | sp) + (x | site__), data = d, family = "poisson",
                         cov_ranef = list(site = m.fix), bayes = TRUE))
  expect_equal(f.slope$spatial$range, c("x|site__" = 4))
  # (the field of INLA at that range: theta1 of the SPDE model, fixed)
  spde.hyper <- Filter(function(h) grepl("x|site__", h$hyperid, fixed = TRUE),
                       f.slope$inla.model$all.hyper$random)
  expect_length(spde.hyper, 1)
  expect_equal(as.numeric(spde.hyper[[1]]$hyper$theta1$initial), log(4))
  expect_true(spde.hyper[[1]]$hyper$theta1$fixed)
  expect_false(any(grepl("^Range", rownames(f.slope$inla.model$summary.hyperpar))))
  expect_false("x|site__:range" %in% rownames(confint(f.slope)))
  # nested terms of a phylogeny and a mesh are not models of INLA
  expect_error(quiet(pglmm(z ~ x + (1 | sp__@site__), data = d, family = "poisson",
                           cov_ranef = list(site = m, sp = phy), bayes = TRUE)), "not available with bayes = TRUE")
  expect_error(pglmm(z ~ x + (1 | site__), data = d, family = "poisson", cov_ranef = list(site = m), bayes = TRUE,
                     sparse = FALSE), "need sparse = TRUE")
})

test_that("the default mesh: field variance at the sites, bounds of the range, sites at new locations", {
  skip_if_not_installed("fmesher")
  s <- spatial_data(80, seed = 31)
  m <- pglmm_mesh(s$coords)
  # the mean variance of the field at the sites, A Q^-1 A', with a range of
  # one diameter: about one (the extension of the mesh is wide enough)
  field <- pglmm_field_spde(m)
  field$par[] <- log(m$diameter)
  v <- Matrix::diag(m$A %*% Matrix::solve(pglmm_field_Q(field), Matrix::t(m$A)))
  expect_lt(abs(mean(v) - 1), 0.05)
  # bounds: twice the median edge between sites, three times the diameter
  expect_equal(m$range.bounds[2], 3 * m$diameter)
  expect_gt(m$range.bounds[1], m$diameter / 15)
  # a site of the fit at another location in newdata: an error
  d <- s$data
  fit <- pglmm(y ~ x + (1 | sp) + (1 | site__), data = d, cov_ranef = list(site = m))
  nd <- d[1:3, ]
  nd$X <- nd$X + 1
  expect_error(predict(fit, newdata = nd), "other locations in newdata")
  expect_true(all(is.finite(predict(fit, newdata = d[1:3, ]))))
})

test_that("profiles keep the range within its bounds", {
  skip_if_not_installed("fmesher")
  s <- spatial_data(range = NULL) # a large-scale trend: the range at its upper bound
  m <- pglmm_mesh(s$coords)
  fit <- suppressWarnings(pglmm(y ~ x + (1 | sp) + (1 | site__), data = s$data, cov_ranef = list(site = m)))
  prof <- pglmm_profile_fun(fit)
  v <- prof$v[["1|site__"]]
  prof$prof("1|site__", 4 * v)
  start <- prof$env$start[["1|site__"]]
  # (the last parameter: the square of the range, on the scale of the fit)
  range.at <- sqrt(start[length(start)] * fit$spatial$range[[1]]^2)
  expect_lte(range.at, m$range.bounds[2] * (1 + 1e-6))
})

test_that("fields reduced to the sites: the same likelihood, derivatives and fits as with the mesh", {
  skip_long_on_cran()
  skip_if_not_installed("fmesher")
  set.seed(5)
  phy <- ape::rcoal(6, tip.label = paste0("sp", 1:6))
  coords <- data.frame(site = paste0("s", 1:15), X = runif(15, 0, 10), Y = runif(15, 0, 10))
  # (two sites at the same location, and four in one triangle: dependent rows)
  coords[2, 2:3] <- coords[1, 2:3]
  coords[4:6, 2:3] <- coords[rep(3, 3), 2:3] + matrix(c(0.01, 0, 0.02, 0, 0.01, 0.01), 3)
  d <- merge(expand.grid(sp = phy$tip.label, site = coords$site, rep = 1:2, stringsAsFactors = FALSE), coords)
  d$x <- rnorm(nrow(d))
  d$g <- 0.3 * d$x + rnorm(6)[match(d$sp, phy$tip.label)] + sin(d$X) + rnorm(90, 0, 0.7)[as.integer(factor(paste(d$sp, d$site)))] +
    rnorm(nrow(d))
  d$count <- rpois(nrow(d), exp(d$g / 2))
  mesh <- pglmm_mesh(~ X + Y, data = coords, group = "site")

  # the basis of the rows of A
  A <- mesh$A[coords$site, ]
  basis <- pglmm_mesh_basis(A)
  expect_equal(as.matrix(basis$T %*% basis$W), as.matrix(A), ignore_attr = TRUE, tolerance = 1e-12)
  expect_lt(nrow(basis$W), nrow(coords) + 3)

  # the field: its covariance matrix, and the derivatives of Q and log|Q|
  full <- pglmm_field_spde(mesh)
  field <- pglmm_field_reduced(full, basis$W)
  par <- c(log.range = log(2.5))
  C <- as.matrix(basis$W %*% Matrix::solve(pglmm_field_Q(full, par), Matrix::t(basis$W)))
  expect_equal(solve(as.matrix(pglmm_field_Q(field, par))), C, ignore_attr = TRUE, tolerance = 1e-7)
  h <- 1e-5
  expect_equal((field$values(par + h) - field$values(par - h)) / (2 * h), field$dvalues(par)[, 1], tolerance = 1e-5)
  logdet <- function(p) field$logdet(field$factor(p))
  expect_equal(logdet(par), -as.numeric(determinant(C)$modulus), tolerance = 1e-8)
  expect_equal((logdet(par + h) - logdet(par - h)) / (2 * h), field$dlogdet(par, field$factor(par)), tolerance = 1e-6)

  # products with dQ of Kronecker products, from the factors
  tree <- phylo_precision(phy)
  nested <- pglmm_field_kron(pglmm_field_fixed(tree$Q, tree$logdetQ), field)
  V <- matrix(rnorm(2 * nested$n), ncol = 2)
  expect_equal(pglmm_field_dQ_mult(nested, V), as.matrix(pglmm_field_matrix(nested, nested$dvalues(nested$par)[, 1]) %*% V),
               tolerance = 1e-10)

  # fits with and without the reduction, and their profiles and refits
  fit <- function(family, y, reduced) {
    if (!reduced) local_mocked_bindings(pglmm_field_reduce = function(...) NULL, .package = "phyr")
    m <- suppressWarnings(suppressMessages(pglmm(
      reformulate(c("x", "(1 | sp__)", "(1 | site__)", "(1 | sp__@site__)"), y), data = d, family = family,
      cov_ranef = list(sp = phy, site = mesh), REML = FALSE, add.obs.re = FALSE
    )))
    expect_identical(isTRUE(m$sparse$reduced), reduced)
    m
  }
  for (family in c("gaussian", "poisson")) {
    y <- if (family == "gaussian") "g" else "count"
    m <- fit(family, y, TRUE)
    m0 <- fit(family, y, FALSE)
    expect_equal(m$logLik, m0$logLik, tolerance = 1e-8)
    expect_equal(m$B, m0$B, tolerance = 1e-4)
    expect_equal(m$B.se, m0$B.se, tolerance = 1e-3)
    expect_equal(fitted(m), fitted(m0), tolerance = 1e-3)
    expect_equal(m$spatial$range, m0$spatial$range, tolerance = 1e-2)
    expect_identical(m$sparse$pre$q, m0$sparse$pre$q) # (the fitted model is that of the mesh)
    expect_equal(pglmm_refitter(m)(d[[y]]), m$logLik, tolerance = 1e-7)
    profile <- pglmm_profile_fun(m)
    expect_equal(profile$ll0, m$logLik, tolerance = 1e-7)
    expect_equal(profile$prof("1|sp__", 0.3), pglmm_profile_fun(m0)$prof("1|sp__", 0.3), tolerance = 1e-6)
  }
})

test_that("the default mesh does not depend on the origin and the units of the coordinates", {
  skip_if_not_installed("fmesher")
  s <- spatial_data(40, n.sp = 3, seed = 2)
  fit <- function(k, b) {
    m <- pglmm_mesh(s$coords * k + b)
    list(mesh = m, fit = suppressWarnings(pglmm(y ~ x + (1 | site__), data = s$data, cov_ranef = list(site = m))))
  }
  ref <- fit(1, 0)
  # (metres of UTM; coordinates over 0.01 units, for which fmesher did not find
  # the triangles of the sites, or did not return)
  for (z in list(c(1, 0.37), c(1e3, 5e6), c(1e-3, -4))) {
    m <- fit(z[1], z[2])
    expect_equal(m$mesh$n.nodes, ref$mesh$n.nodes)
    expect_equal((m$mesh$mesh$loc[, 1:2] - z[2]) / z[1], ref$mesh$mesh$loc[, 1:2], tolerance = 1e-6)
    expect_equal(as.matrix(m$mesh$A %*% m$mesh$mesh$loc[, 1:2]), as.matrix(s$coords * z[1] + z[2]),
                 tolerance = 1e-8, ignore_attr = TRUE)
    expect_equal(m$fit$logLik, ref$fit$logLik, tolerance = 1e-6)
    expect_equal(m$fit$spatial$range[[1]] / z[1], ref$fit$spatial$range[[1]], tolerance = 1e-3)
    expect_equal(m$fit$B.se, ref$fit$B.se, tolerance = 1e-4)
  }
})

test_that("mesh coordinates with the names of other variables of the data", {
  skip_if_not_installed("fmesher")
  set.seed(3)
  d <- expand.grid(rep = 1:8, site = paste0("s", 1:12), stringsAsFactors = FALSE)
  d$x <- rnorm(96)
  d$y <- d$x + rnorm(12)[as.integer(factor(d$site))] + rnorm(96)
  xy <- data.frame(x = runif(12), y = runif(12), row.names = unique(d$site))
  fit <- function(data, mesh) suppressWarnings(pglmm(y ~ x + (1 | site__), data, cov_ranef = list(site = mesh)))
  # predict() took the covariate x and the response y as the locations
  expect_message(m <- fit(d, pglmm_mesh(xy)), "are not the coordinates of site")
  expect_equal(as.vector(predict(m, d[1:5, ])), as.vector(fitted(m))[1:5], tolerance = 1e-6)
  # with their own names, new locations are predicted
  d$lon <- xy[d$site, "x"]
  d$lat <- xy[d$site, "y"]
  msg <- testthat::capture_messages(m2 <- fit(d, pglmm_mesh(~ lon + lat, d, "site")))
  expect_false(any(grepl("are not the coordinates", msg)))
  expect_equal(m2$logLik, m$logLik)
  expect_no_error(predict(m2, transform(d[1:2, ], site = "new", lon = 0.5, lat = 0.5), allow.new.levels = TRUE))
})
