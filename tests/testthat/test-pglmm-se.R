# The standard errors of the fixed effects include the uncertainty of the variances
se_data <- function(seed = 6) {
  set.seed(seed)
  phy <- ape::rcoal(12, tip.label = paste0("s", 1:12))
  V <- ape::vcv(phy, corr = TRUE)
  U <- t(chol(V))
  d <- expand.grid(sp = phy$tip.label, site = paste0("p", 1:8), stringsAsFactors = FALSE)
  i <- match(d$sp, phy$tip.label)
  j <- match(d$site, unique(d$site))
  d$x <- rnorm(8)[j]
  d$trait <- as.vector(U %*% rnorm(12))[i]
  eta <- 0.5 + 0.4 * d$x + 0.3 * d$trait + as.vector(U %*% rnorm(12))[i] + rnorm(8, 0, 0.6)[j]
  d$y <- eta + rnorm(nrow(d))
  d$count <- rpois(nrow(d), exp(eta))
  d <- d[sort(sample(nrow(d), 80)), ]
  d$one <- factor(1)
  d$sp1 <- factor(d$sp, rownames(V))
  list(d = d, phy = phy, V = V)
}

test_that("standard errors of gaussian models: as glmmTMB, sparse and dense, ML and REML", {
  skip_on_cran() # (compares with another package)
  skip_if_not_installed("glmmTMB")
  s <- se_data()
  V <- s$V
  for (reml in c(FALSE, TRUE)) {
    g <- suppressWarnings(glmmTMB::glmmTMB(y ~ x + trait + (1 | sp) + propto(0 + sp1 | one, V) + (1 | site), s$d, REML = reml))
    for (sparse in c(TRUE, FALSE)) {
      m <- quiet(pglmm(y ~ x + trait + (1 | sp__) + (1 | site), s$d, cov_ranef = list(sp = s$phy), REML = reml, sparse = sparse))
      expect_equal(unname(m$B.se[, 1]), unname(sqrt(diag(vcov(g)$cond))), tolerance = 1e-3)
      expect_true(all(m$B.se[, 1] >= sqrt(diag(m$B.cov.given))))
    }
  }
})

test_that("standard errors with sampling variances: from the Hessian of the likelihood", {
  set.seed(3)
  n <- 40
  phy <- ape::rcoal(n, tip.label = paste0("s", 1:n))
  V <- ape::vcv(phy, corr = TRUE)
  d <- data.frame(sp = phy$tip.label, x = as.vector(t(chol(V)) %*% rnorm(n)), v = runif(n, 0.05, 0.5))
  d$y <- 1 + 0.4 * d$x + 0.8 * as.vector(t(chol(V)) %*% rnorm(n)) + rnorm(n, 0, 0.4) + rnorm(n, 0, sqrt(d$v))
  # (1|sp and the residual are confounded: only their sum is estimated)
  expect_no_warning(m <- suppressMessages(pglmm(y ~ x + (1 | sp__), d, cov_ranef = list(sp = phy), samp_var = d$v)))
  X <- cbind(1, d$x)
  minus.LL <- function(par) {
    R <- chol(diag(d$v) + par[3] * V + par[4] * diag(n))
    sum(log(diag(R))) + sum(backsolve(R, d$y - X %*% par[1:2], transpose = TRUE)^2) / 2
  }
  vc <- c(m$s2r[["1|sp__"]], m$s2r[["1|sp"]] + m$s2resid)
  H <- optimHess(c(m$B, vc), minus.LL, control = list(ndeps = rep(1e-4, 4)))
  expect_equal(unname(m$B.se[, 1]), unname(sqrt(diag(solve(H)))[1:2]), tolerance = 1e-3)
})

test_that("standard errors of PQL fits: the same with the sparse and the dense code", {
  s <- se_data()
  for (reml in c(FALSE, TRUE)) {
    fit <- function(sparse) {
      quiet(pglmm(count ~ x + trait + (1 | sp__) + (1 | site), s$d, "poisson", cov_ranef = list(sp = s$phy), REML = reml,
                  method = "PQL", sparse = sparse, add.obs.re = FALSE))
    }
    a <- fit(TRUE)
    b <- fit(FALSE)
    expect_equal(a$B.se, b$B.se, tolerance = 5e-3)
    expect_true(any(a$B.se[, 1] > 1.0005 * sqrt(diag(a$B.cov.given))))
  }
})

test_that("the dense code computes the information of the variances without n by n matrices", {
  s <- se_data()
  d <- s$d
  n <- nrow(d)
  X <- cbind(1, d$x)
  Z.sp <- Matrix::Matrix(t(chol(s$V))[match(d$sp, rownames(s$V)), ], sparse = TRUE)
  Z.site <- Matrix::sparse.model.matrix(~ 0 + site, d)
  Zt <- Matrix::t(cbind(Z.sp, Z.site))
  St <- rbind(rep(1:0, c(12, 8)), rep(0:1, c(12, 8)))
  nested <- list(Matrix::Matrix(s$V[d$sp, d$sp] * outer(d$site, d$site, "=="), sparse = TRUE))
  s2r <- c(0.5, 0.3)
  s2n <- 0.4
  iV.factors <- pglmm_iV_factors(rep(1.2, n), s2r, s2n, Zt, St, nested)
  G <- pglmm_dense_G(Zt, St, nested, s2r, s2n, residual = TRUE)
  # the formula, with the matrices
  G.full <- list(as.matrix(Matrix::tcrossprod(Z.sp)), as.matrix(Matrix::tcrossprod(Z.site)), as.matrix(nested[[1]]), diag(n))
  iV <- solve(s2r[1] * G.full[[1]] + s2r[2] * G.full[[2]] + s2n * G.full[[3]] + 1.2 * G.full[[4]])
  cov.b <- solve(t(X) %*% iV %*% X)
  P <- iV - iV %*% X %*% cov.b %*% t(X) %*% iV
  r <- d$y - as.vector(X %*% (cov.b %*% t(X) %*% iV %*% d$y))
  for (reml in c(FALSE, TRUE)) {
    A <- if (reml) P else iV
    G.iV.r <- sapply(G.full, function(g) g %*% iV %*% r)
    traces <- outer(1:4, 1:4, Vectorize(function(i, j) sum(diag(A %*% G.full[[i]] %*% A %*% G.full[[j]]))))
    information <- t(G.iV.r) %*% P %*% G.iV.r - traces / 2
    W <- pglmm_solve_information(information)
    expect_false(is.null(W))
    for (block in c(7L, 500L)) {
      par.cov <- pglmm_dense_par_cov(iV.factors, X, r, G, reml, block = block)
      expect_equal(par.cov$W, W, tolerance = 1e-8, ignore_attr = TRUE)
      expect_equal(as.matrix(par.cov$D), -cov.b %*% t(X) %*% iV %*% G.iV.r, tolerance = 1e-8, ignore_attr = TRUE)
    }
  }
})

test_that("the inverse of a singular information matrix", {
  H <- matrix(1, 2, 2) # only the sum of two variances is estimated
  W <- pglmm_solve_information(H)
  expect_equal(as.numeric(t(c(1, 1)) %*% W %*% c(1, 1)), 1, tolerance = 1e-5)
  expect_null(pglmm_solve_information(diag(c(1, -1))))
  expect_null(pglmm_solve_information(matrix(c(1, 2, 2, 1), 2)))
  expect_equal(pglmm_solve_information(diag(c(1e-8, 1e8))), diag(c(1e8, 1e-8)))
})

test_that("standard errors of predictions and random effects: as glmmTMB", {
  skip_on_cran() # (compares with another package)
  skip_if_not_installed("glmmTMB")
  s <- se_data(8)
  V <- s$V
  d <- s$d
  d$zero <- d$count * rep_len(c(1, 1, 1, 0), nrow(d))
  models <- list(list("y", "gaussian", gaussian()), list("count", "poisson", poisson()),
                 list("zero", "zeroinflated.poisson", poisson()))
  for (model in models) for (reml in c(FALSE, TRUE)) {
    info <- paste(model[[2]], reml)
    g <- suppressWarnings(glmmTMB::glmmTMB(stats::reformulate(c("x", "(1 | sp)", "propto(0 + sp1 | one, V)", "(1 | site)"), model[[1]]),
                                           d, family = model[[3]], REML = reml, ziformula = if (model[[1]] == "zero") ~1 else ~0))
    m <- quiet(pglmm(stats::reformulate(c("x", "(1 | sp__)", "(1 | site)"), model[[1]]), d, model[[2]],
                     cov_ranef = list(sp = s$phy), REML = reml, add.obs.re = FALSE))
    skip_if(!is.finite(logLik(g)))
    expect_equal(m$logLik, as.numeric(logLik(g)), tolerance = 1e-6, info = info)
    for (type in c("link", "response")) {
      expect_equal(unname(predict(m, se.fit = TRUE, type = type)$se.fit), unname(predict(g, se.fit = TRUE, type = type)$se.fit),
                   tolerance = 1e-3, info = info)
    }
    r <- ranef(m, condVar = TRUE)[["1|site"]]
    rg <- as.data.frame(glmmTMB::ranef(g, condVar = TRUE))
    rg <- rg[rg$grpvar == "site", ]
    expect_equal(r$se, rg$condsd[match(r$site, rg$grp)], tolerance = 1e-3, info = info)
    expect_true(all(r$se > ranef(m, condVar = "given")[["1|site"]]$se))
  }
  expect_error(ranef(m, condVar = "all"), "given")
})

test_that("standard errors of random effects: the same with the sparse and the dense code", {
  s <- se_data(8)
  fit <- function(sparse) quiet(pglmm(y ~ x + (1 | sp) + (1 | site), s$d, sparse = sparse, REML = TRUE))
  a <- ranef(fit(TRUE), condVar = TRUE)
  b <- ranef(fit(FALSE), condVar = TRUE)
  for (k in names(a)) expect_equal(b[[k]]$se[match(a[[k]][[1]], b[[k]][[1]])], a[[k]]$se, tolerance = 1e-3)
  # a fit of an earlier version, without the derivatives: given the parameters
  old <- fit(TRUE)
  old$par.cov <- NULL
  expect_equal(ranef(old, condVar = TRUE), ranef(old, condVar = "given"))
  expect_true(all(is.finite(predict(old, se.fit = TRUE)$se.fit)))
})

test_that("ranef(condVar = TRUE) of gaussian models: the derivatives in the fixed effects are those by differences", {
  s <- sim_cor_data(nsp = 15, nsite = 8)
  s$d$w <- rep_len(c(0.5, 1, 2), nrow(s$d))
  for (f in list(y ~ x + (1 | sp__) + (1 | sp__@site), y ~ x + (1 + x | sp__) + (1 | site))) {
    m <- qpglmm(f, s$d, cov_ranef = list(sp = s$phy), weights = "w")
    values <- function(fit) unlist(lapply(phyr:::pglmm_cond_modes(fit), `[[`, "estimate"), use.names = FALSE)
    J.b <- phyr:::pglmm_fit_derivatives(m, values, fixed = TRUE)$J.b
    fit_at <- phyr:::pglmm_fit_shifter(m)
    for (j in 1:2) {
      b <- replace(c(0, 0), j, 0.1)
      expect_equal(J.b[, j], (values(fit_at(m$par.cov$psi, b)) - values(fit_at(m$par.cov$psi, -b))) / 0.2, tolerance = 1e-8)
    }
  }
})

test_that("a fit with shifted parameters without a mode of its random effects is an error, not a derivative", {
  s <- sim_cor_data(phylo = FALSE)
  m <- quiet(pglmm(count ~ x + (1 | sp) + (1 | site), s$d, "poisson"))
  fit_at <- phyr:::pglmm_fit_shifter(m)
  psi <- m$par.cov$psi
  u <- fit_at(psi)$sparse$u
  expect_equal(unname(u), unname(m$sparse$u), tolerance = 1e-5)
  # (exp(eta) overflows)
  expect_error(fit_at(psi, c(800, 0)), "mode of the random effects was not found")
  # the next search does not start from the failed one
  expect_equal(fit_at(psi)$sparse$u, u, tolerance = 1e-8)
  # the standard errors are then given the parameters, with a warning
  given <- predict(given_par(m), type = "link", se.fit = TRUE)
  testthat::local_mocked_bindings(pglmm_laplace_mode_retry = function(...) NULL, .package = "phyr")
  expect_warning(link <- predict(m, type = "link", se.fit = TRUE), "could not be computed")
  expect_equal(link$fit, given$fit)
  expect_true(all(is.finite(link$se.fit)))
})
