# Space-time terms: (1 | site__@year__), with pglmm_mesh() and pglmm_ar1()

skip_on_cran()

skip_if_not_installed("fmesher")

# sites with a field that changes over the years, not all seen every year
sim_spacetime <- function(n.sites = 15, n.years = 6, keep = 0.7, n.rep = 2, seed = 1) {
  set.seed(seed)
  sites <- data.frame(site = paste0("s", seq_len(n.sites)), X = runif(n.sites, 0, 10), Y = runif(n.sites, 0, 10))
  d <- expand.grid(site = sites$site, year = 2000 + seq_len(n.years), rep = seq_len(n.rep), stringsAsFactors = FALSE)
  U <- t(chol(exp(-as.matrix(dist(sites[2:3])) / 3))) %*% matrix(rnorm(n.sites * n.years), n.sites) %*%
    chol(0.6^abs(outer(seq_len(n.years), seq_len(n.years), "-")))
  d[c("X", "Y")] <- sites[match(d$site, sites$site), 2:3]
  d$x <- rnorm(nrow(d))
  eta <- 0.3 * d$x + U[cbind(match(d$site, sites$site), d$year - 2000)]
  d$y <- eta + rnorm(nrow(d), 0, 0.5)
  d$z <- rpois(nrow(d), exp(eta))
  d <- d[runif(nrow(d)) < keep, ]
  rownames(d) <- NULL
  list(d = d, sites = sites, mesh = pglmm_mesh(~ X + Y, data = sites, group = "site", max.edge = c(2.5, 5)))
}

# the covariance of the space-time term (variance 1) between the rows of d1
# and d2, from its definition
spacetime_cov <- function(mesh, d1, d2, range, rho) {
  kappa2 <- 8 / range^2
  Q <- as.matrix((kappa2 * mesh$fem$c0 + 2 * mesh$fem$g1 + mesh$fem$g2 / kappa2) / (4 * pi))
  A <- function(d) as.matrix(pglmm_mesh_A(mesh$mesh, as.matrix(d[c("X", "Y")])))
  A(d1) %*% solve(Q, t(A(d2))) * rho^abs(outer(d1$year, d2$year, "-"))
}

test_that("1|site__@year__: the likelihood is that of its covariance matrix, and is maximal", {
  s <- sim_spacetime()
  d <- s$d
  cov_ranef <- list(site = s$mesh, year = pglmm_ar1())
  for (REML in c(TRUE, FALSE)) {
    fit <- quiet(pglmm(y ~ x + (1 | site__@year__), data = d, cov_ranef = cov_ranef, REML = REML))
    X <- fit$X
    loglik <- function(p) { # variances, log(range), rho
      V <- p[1] * spacetime_cov(s$mesh, d, d, exp(p[3]), p[4]) + diag(p[2], nrow(d))
      B <- solve(t(X) %*% solve(V, X), t(X) %*% solve(V, d$y))
      r <- d$y - X %*% B
      n <- nrow(d) - if (REML) ncol(X) else 0
      as.numeric(-0.5 * (n * log(2 * pi) + determinant(V)$modulus + sum(r * solve(V, r)) +
                           if (REML) determinant(t(X) %*% solve(V, X))$modulus else 0))
    }
    p <- c(fit$s2n[[1]], fit$s2resid[[1]], log(fit$spatial$range[[1]]), fit$spatial$rho[[1]])
    expect_equal(loglik(p), fit$logLik, tolerance = 1e-7)
    for (k in seq_along(p)) {
      h <- replace(numeric(4), k, 1e-3)
      expect_lt((loglik(p + h) - loglik(p - h)) / 2e-3, 0.01)
      expect_gt((loglik(p + h) - loglik(p - h)) / 2e-3, -0.01)
    }
  }
  # the order of the variables does not matter
  reversed <- quiet(pglmm(y ~ x + (1 | year__@site__), data = d, cov_ranef = cov_ranef, REML = FALSE))
  expect_equal(reversed$logLik, fit$logLik, tolerance = 1e-7)
  expect_equal(unname(reversed$spatial$rho), unname(fit$spatial$rho), tolerance = 1e-4)
  # as the fit with all the nodes of the mesh
  expect_true(fit$sparse$reduced)
  local_mocked_bindings(pglmm_field_reduce = function(...) NULL, .package = "phyr")
  whole <- quiet(pglmm(y ~ x + (1 | site__@year__), data = d, cov_ranef = cov_ranef, REML = FALSE))
  expect_false(isTRUE(whole$sparse$reduced))
  for (el in c("logLik", "B", "B.se", "s2n")) expect_equal(whole[[el]], fit[[el]], tolerance = 1e-5)
  expect_equal(ranef(whole)[[1]], ranef(fit)[[1]], tolerance = 1e-4)
})

test_that("1|site__@year__: shared, separate and fixed parameters", {
  s <- sim_spacetime()
  spacetime <- function(..., mesh = s$mesh, ar1 = pglmm_ar1()) {
    quiet(pglmm(y ~ x + (1 | site__) + (1 | year__) + (1 | site__@year__), data = s$d, REML = FALSE,
                cov_ranef = list(site = mesh, year = ar1), ...))
  }
  shared <- spacetime()
  expect_setequal(names(shared$spatial$par), c("site:log.range", "year:atanh.rho"))
  expect_length(unique(shared$spatial$range), 1)
  expect_length(unique(shared$spatial$rho), 1)
  expect_output(print(summary(shared)), "one range, site:range in confint")
  expect_output(print(summary(shared)), "one rho, year:rho in confint")
  separate <- spacetime(mesh = modifyList(s$mesh, list(share_range = FALSE)), ar1 = pglmm_ar1(share_rho = FALSE))
  expect_setequal(names(separate$spatial$par), c("1|site__:log.range", "1|year__:atanh.rho",
                                                 "1|site__@year__:log.range", "1|site__@year__:atanh.rho"))
  expect_gte(separate$logLik, shared$logLik - 1e-5)
  # one of the two fixed, at the estimate of the other fit: the same model
  one <- quiet(pglmm(y ~ x + (1 | site__@year__), data = s$d, REML = FALSE,
                     cov_ranef = list(site = s$mesh, year = pglmm_ar1())))
  for (fixed in c("range", "rho")) {
    mesh <- s$mesh
    if (fixed == "range") mesh$range <- one$spatial$range[[1]]
    ar1 <- pglmm_ar1(rho = if (fixed == "rho") one$spatial$rho[[1]])
    fit <- quiet(pglmm(y ~ x + (1 | site__@year__), data = s$d, REML = FALSE, cov_ranef = list(site = mesh, year = ar1)))
    expect_equal(fit$logLik, one$logLik, tolerance = 1e-7)
    expect_equal(unname(unlist(fit$spatial[c("range", "rho")])), unname(unlist(one$spatial[c("range", "rho")])), tolerance = 1e-3)
    expect_length(fit$spatial$par, 1)
    expect_equal(unlist(fit$spatial$estimated, use.names = FALSE), c(fixed != "range", fixed != "rho"))
    expect_true(all(is.finite(quiet(confint(fit)))))
  }
  # the optimizers without derivatives
  expect_equal(quiet(pglmm(y ~ x + (1 | site__@year__), data = s$d, REML = FALSE, optimizer = "Nelder-Mead",
                           cov_ranef = list(site = s$mesh, year = pglmm_ar1())))$logLik, one$logLik, tolerance = 1e-5)
})

test_that("1|site__@year__: predictions at new sites and times, intervals, simulations and refits", {
  s <- sim_spacetime()
  d <- s$d
  times <- stats::setNames(2001:2008, 2001:2008)
  fit <- quiet(pglmm(y ~ x + (1 | site__@year__), data = d, REML = FALSE,
                     cov_ranef = list(site = s$mesh, year = pglmm_ar1(times))))
  nd <- rbind(data.frame(site = s$sites$site[1:3], year = c(2002, 2006, 2008), x = 0, s$sites[1:3, 2:3]),
              data.frame(site = "new", year = c(2001, 2007), x = 0, X = 5, Y = 5))
  p <- quiet(predict(fit, newdata = nd, se.fit = TRUE))
  cov.fit <- function(d1, d2) fit$s2n[[1]] * spacetime_cov(s$mesh, d1, d2, fit$spatial$range[[1]], fit$spatial$rho[[1]])
  V <- cov.fit(d, d) + diag(fit$s2resid[[1]], nrow(d))
  K <- cov.fit(nd, d)
  X.new <- cbind(1, nd$x)
  expect_equal(as.vector(unlist(p$fit)), as.vector(X.new %*% fit$B + K %*% solve(V, d$y - fit$X %*% fit$B)), tolerance = 1e-6)
  # (the variance of the random part, and that of the fixed effects given the
  # variances)
  D <- X.new - K %*% solve(V, fit$X)
  var.p <- diag(cov.fit(nd, nd) - K %*% solve(V, t(K)) + D %*% solve(t(fit$X) %*% solve(V, fit$X)) %*% t(D))
  expect_equal(as.vector(p$se.fit), sqrt(var.p), tolerance = 0.01)
  re <- quiet(ranef(fit, condVar = TRUE))[[1]]
  expect_equal(nrow(re), nrow(unique(d[c("site", "year")])))
  expect_true(all(re$se > 0))
  ci <- quiet(confint(fit))
  expect_true(all(c("1|site__@year__:range", "1|site__@year__:rho") %in% rownames(ci)))
  for (what in c("range", "rho")) {
    limits <- ci[paste0("1|site__@year__:", what), ]
    expect_lt(limits[1], fit$spatial[[what]][[1]])
    expect_gt(limits[2], fit$spatial[[what]][[1]])
  }
  # the profile at a limit of rho is that of a fit with this rho
  at.limit <- quiet(pglmm(y ~ x + (1 | site__@year__), data = d, REML = FALSE,
                          cov_ranef = list(site = s$mesh, year = pglmm_ar1(rho = ci["1|site__@year__:rho", 1]))))
  expect_equal(fit$logLik - at.limit$logLik, qchisq(0.95, 1) / 2, tolerance = 1e-3)
  expect_equal(pglmm_refitter(fit)(fit$Y), fit$logLik, tolerance = 1e-6)
  sims <- quiet(simulate(fit, nsim = 3000, newdata = nd, re.form = NA, seed = 1))
  expect_equal(cov(t(as.matrix(sims))), cov.fit(nd, nd) + diag(fit$s2resid[[1]], 5), tolerance = 0.1, ignore_attr = TRUE)
  nd$year[1] <- 2020
  expect_error(quiet(predict(fit, newdata = nd)), "space-time term")
  expect_true(all(is.finite(unlist(quiet(predict(fit, newdata = nd, allow.new.levels = TRUE))))))
})

test_that("1|site__@year__: with other terms, families, and two variables of the same kind", {
  s <- sim_spacetime()
  cov_ranef <- list(site = s$mesh, year = pglmm_ar1())
  fit <- quiet(pglmm(z ~ x + (1 | site__) + (1 | site__@year__), data = s$d, family = "poisson", cov_ranef = cov_ranef,
                     add.obs.re = FALSE))
  expect_equal(fit$convcode, 0)
  expect_equal(pglmm_refitter(fit)(fit$Y), fit$logLik, tolerance = 1e-6)
  expect_true(all(is.finite(quiet(predict(fit, se.fit = TRUE))$se.fit)))
  s$d$area <- s$d$site
  expect_error(quiet(pglmm(y ~ x + (1 | site__@area__), data = s$d, cov_ranef = list(site = s$mesh, area = s$mesh))),
               "two spatial variables")
})

test_that("bayes = TRUE: 1|site__@year__ as the fields of INLA grouped by an AR1 process", {
  skip_if_not_installed("INLA")
  s <- sim_spacetime(n.sites = 25, n.years = 8)
  cov_ranef <- list(site = s$mesh, year = pglmm_ar1())
  ml <- quiet(pglmm(y ~ x + (1 | site__@year__), data = s$d, cov_ranef = cov_ranef))
  for (formula in list(y ~ x + (1 | site__@year__), y ~ x + (1 | year__@site__))) {
    fit <- quiet(pglmm(formula, data = s$d, cov_ranef = cov_ranef, bayes = TRUE))
    expect_true(all(c("range", "rho") %in% names(fit$spatial)))
    expect_equal(nrow(fit$spatial$ci), 2)
    expect_gt(cor(ranef(fit)[[1]]$estimate, ranef(ml)[[1]]$estimate), 0.99)
    expect_equal(as.vector(fit$B), as.vector(ml$B), tolerance = 0.1)
    # (the estimates of ML in the credible intervals)
    expect_true(all(fit$spatial$ci[, 1] < c(ml$spatial$range, ml$spatial$rho) &
                      fit$spatial$ci[, 2] > c(ml$spatial$range, ml$spatial$rho)))
  }
  expect_true(all(is.finite(quiet(confint(fit, level = 0.9)))))
  expect_equal(dim(quiet(simulate(fit, nsim = 2, re.form = NA))), c(nrow(s$d), 2L))
  # a new site
  nd <- data.frame(site = "new", year = 2003, x = 0, X = 5, Y = 5)
  expect_equal(unname(unlist(quiet(predict(fit, newdata = nd)))), unname(unlist(quiet(predict(ml, newdata = nd)))), tolerance = 0.3)
  fixed <- quiet(pglmm(y ~ x + (1 | site__@year__), data = s$d, bayes = TRUE,
                       cov_ranef = list(site = s$mesh, year = pglmm_ar1(rho = 0.5))))
  expect_equal(unname(fixed$spatial$rho), 0.5)
  expect_equal(nrow(fixed$spatial$ci), 1)
})

test_that("plots, messages and predictions for data with several years", {
  skip_if_not_installed("fmesher")
  set.seed(4)
  tree <- ape::rcoal(8, tip.label = paste0("sp", 1:8))
  sites <- data.frame(site = paste0("s", 1:10), X = runif(10, 0, 10), Y = runif(10, 0, 10))
  d <- merge(expand.grid(sp = tree$tip.label, site = sites$site, year = 1:3, stringsAsFactors = FALSE), sites)
  d$x <- rnorm(nrow(d))
  d$y <- d$x + rnorm(8)[match(d$sp, tree$tip.label)] + rnorm(10)[match(d$site, sites$site)] + rnorm(nrow(d))
  mesh <- pglmm_mesh(~ X + Y, d, "site")
  cr <- list(sp = tree, site = mesh, year = pglmm_ar1())
  # a mesh that no term uses
  expect_message(m0 <- pglmm(y ~ x + (1 | sp__) + (1 | site), data = d, cov_ranef = cr[1:2]), "site__")
  # the mean of the years, without warnings of reshape()
  pdf(NULL)
  on.exit(dev.off())
  expect_no_warning(plot_data(m0))
  skip_if_not_installed("gridExtra")
  expect_no_warning(plot_data(m0, predicted = TRUE))
  expect_no_warning(pglmm_plot_ranef(y ~ x + (1 | sp) + (1 | site), data = d, show.image = FALSE, show.sim.image = FALSE))
  m <- suppressWarnings(suppressMessages(pglmm(y ~ x + (1 | sp__) + (1 | site__) + (1 | sp__@site), data = d, cov_ranef = cr[1:2])))
  # new sites: with coordinates, or a warning; the variance of the nested term
  nd <- data.frame(sp = "sp1", site = c("new1", "s1", NA), X = c(5, sites$X[1], 5), Y = c(5, sites$Y[1], 5), x = 0)
  expect_no_warning(p <- predict(m, newdata = nd, se.fit = TRUE, allow.new.levels = TRUE))
  expect_equal(unname(is.na(p$se.fit)), c(FALSE, FALSE, TRUE))
  expect_gte(p$se.fit[[1]]^2, m$s2n[["1|sp__@site"]])
  expect_warning(predict(m, newdata = nd[1, c("sp", "site", "x")], allow.new.levels = TRUE), "without coordinates")
  # coordinates that are not numbers, or infinite, and rows without a site
  d$X2 <- as.character(d$X)
  expect_error(pglmm_mesh(~ X2 + Y, d, "site"), "numeric")
  expect_error(pglmm_mesh(~ X + Y, transform(sites, X = replace(X, 1, Inf)), "site"), "infinite")
  expect_equal(nrow(pglmm_mesh(~ X + Y, transform(sites, site = replace(site, 1, NA)), "site")$coords), 9)
})

test_that("new species of terms nested with years or sites are predicted from the phylogeny", {
  skip_if_not_installed("fmesher")
  set.seed(1)
  tree <- ape::rcoal(9, tip.label = paste0("sp", 1:9))
  C <- ape::vcv(tree)
  sites <- data.frame(site = paste0("s", 1:12), X = runif(12, 0, 10), Y = runif(12, 0, 10))
  all <- merge(expand.grid(sp = tree$tip.label, site = sites$site, year = 1:4, stringsAsFactors = FALSE), sites)
  U <- t(chol(C / mean(diag(C)))) %*% matrix(rnorm(36), 9)
  all$y <- 1 + 2 * U[cbind(match(all$sp, rownames(C)), all$year)] + rnorm(nrow(all), 0, 0.3)
  d <- all[all$sp != "sp5", ]
  d <- d[sort(sample(nrow(d), 250)), ]
  nd <- all[all$sp == "sp5" & all$site %in% c("s1", "s2"), ]
  mesh <- pglmm_mesh(~ X + Y, sites, "site", range = 6)
  # the predictions from the covariance matrices
  site.cov <- function(a, b) {
    Q <- pglmm_field_Q(pglmm_field_spde(mesh))
    as.matrix(mesh$A[a, ] %*% Matrix::solve(Q, Matrix::t(mesh$A[b, ])))
  }
  check <- function(formula, cr, other) {
    fit <- suppressWarnings(suppressMessages(pglmm(formula, data = d, cov_ranef = c(list(sp = tree), cr))))
    # (the covariance matrix of the species of the fit has a mean diagonal of one)
    scale <- fit$scale_factors[[1]] / mean(diag(C)[d$sp])
    K <- function(a, b) fit$s2n[[1]] * scale * C[a$sp, b$sp] * other(a, b)
    V <- K(d, d) + diag(fit$s2resid, nrow(d))
    A <- cbind(solve(V, t(K(nd, d))))
    fixed <- 1 - colSums(A)
    p <- predict(given_par(fit), newdata = nd, cov_ranef = list(sp = tree), se.fit = TRUE)
    expect_equal(as.vector(p$fit), unname(fit$B[1] + as.vector(crossprod(A, d$y - fit$B[1]))), tolerance = 1e-5)
    v <- diag(K(nd, nd)) - rowSums(K(nd, d) * t(A)) + fixed^2 / sum(solve(V))
    expect_equal(unname(p$se.fit), unname(sqrt(v)), tolerance = 1e-4)
    # with the uncertainty of the variances: the derivative of the predictions in the variance of the
    # term relative to that of the residual (r), and the Hessian of the profiled log-likelihood
    at <- function(log.r) {
      k <- function(a, b) scale * C[a$sp, b$sp] * other(a, b)
      R <- exp(log.r) * k(d, d) + diag(nrow(d))
      one <- rep(1, nrow(d))
      b <- sum(solve(R, d$y)) / sum(solve(R, one))
      e <- solve(R, d$y - b)
      list(fit = b + exp(log.r) * as.vector(k(nd, d) %*% e),
           LL = as.numeric(determinant(R)$modulus) / 2 + nrow(d) / 2 * log(sum((d$y - b) * e)))
    }
    log.r <- log(fit$s2n[[1]] / fit$s2resid)
    h <- 1e-3
    side <- lapply(log.r + c(-h, 0, h), at)
    J <- (side[[3]]$fit - side[[1]]$fit) / (2 * h)
    W <- h^2 / (side[[1]]$LL - 2 * side[[2]]$LL + side[[3]]$LL)
    p <- predict(fit, newdata = nd, cov_ranef = list(sp = tree), se.fit = TRUE)
    expect_equal(unname(p$se.fit), unname(sqrt(v + J^2 * W)), tolerance = 1e-3)
  }
  check(y ~ 1 + (1 | sp__@year__), list(year = pglmm_ar1(rho = 0.6)), function(a, b) 0.6^abs(outer(a$year, b$year, "-")))
  check(y ~ 1 + (1 | sp__@site__), list(site = mesh), function(a, b) site.cov(a$site, b$site))
  # the scale of the variances of new combinations with several rows for each
  # species, and a phylogeny that is not ultrametric
  tree <- ape::rtree(9, tip.label = paste0("sp", 1:9))
  C <- ape::vcv(tree)
  d <- rbind(d, d[rep(which(d$sp == names(which.max(diag(C))))[1:5], 8), ])
  check(y ~ 1 + (1 | sp__@site), list(), function(a, b) outer(a$site, b$site, "=="))
})
