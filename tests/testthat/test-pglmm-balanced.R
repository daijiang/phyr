# gaussian models of complete data with a nested term (R/pglmm-balanced.R)

balanced_data <- function(n.rep = 1) {
  set.seed(3)
  phy <- ape::rcoal(8, tip.label = paste0("sp", 1:8))
  d <- expand.grid(sp = phy$tip.label, site = paste0("s", 1:6), rep = seq_len(n.rep), stringsAsFactors = FALSE)
  L <- t(chol(ape::vcv(phy) / max(ape::vcv(phy))))
  W <- L %*% matrix(rnorm(48), 8)
  d$x <- rnorm(nrow(d))
  d$z <- rnorm(nrow(d))
  d$y <- 5 + 0.5 * d$x + W[cbind(match(d$sp, phy$tip.label), match(d$site, unique(d$site)))] +
    rnorm(6)[match(d$site, unique(d$site))] + rnorm(8)[match(d$sp, phy$tip.label)] + rnorm(nrow(d), 0, 0.5)
  list(d = d[sample(nrow(d)), ], phy = phy)
}

test_that("balanced data: the same likelihood, gradient and information as with factorizations", {
  formulas <- list(
    y ~ x + (1 | sp__) + (1 | site) + (1 | sp__@site),
    y ~ x + (1 | site) + (1 | site@sp__),
    y ~ 1 + (1 | sp) + (1 | sp__@site),
    y ~ x + z + (1 | sp__) + (1 | sp@site) + (1 | sp__@site)
  )
  for (n.rep in 1:2) {
    s <- balanced_data(n.rep)
    for (f in formulas[if (n.rep == 1) 1:3 else 1:4]) for (REML in c(TRUE, FALSE)) {
      m <- suppressWarnings(suppressMessages(pglmm(f, data = s$d, cov_ranef = list(sp = s$phy), REML = REML)))
      setup <- pglmm_sparse_with_L(pglmm_fit_setup(m))
      structure <- pglmm_balanced_structure(setup, m$sparse$terms, m$data)
      expect_false(is.null(structure))
      balanced <- pglmm_balanced(setup, structure, m$X, as.numeric(m$Y))
      theta <- c(0.7, 0.5, 0.9, 0.4)[seq_along(m$sparse$theta)]
      e0 <- pglmm_sparse_eval(theta, setup)
      e1 <- pglmm_sparse_eval(theta, balanced)
      expect_equal(pglmm_sparse_LL_value(e1, balanced, REML), pglmm_sparse_LL_value(e0, setup, REML), tolerance = 1e-10)
      expect_equal(e1$B, e0$B, tolerance = 1e-9)
      expect_equal(pglmm_sparse_LL_grad(theta, balanced, e1, REML), pglmm_sparse_LL_grad(theta, setup, e0, REML), tolerance = 1e-8)
      expect_equal(pglmm_sparse_LL_info(theta, balanced, e1, REML), pglmm_sparse_LL_info(theta, setup, e0, REML),
                   tolerance = 1e-8, ignore_attr = TRUE)
      expect_equal(pglmm_sparse_LL_grad(theta, balanced, e1, REML, s2 = 0.4),
                   pglmm_sparse_LL_grad(theta, setup, e0, REML, s2 = 0.4), tolerance = 1e-8)
    }
  }
})

test_that("balanced data: the same fits, profiles and refits as with factorizations", {
  s <- balanced_data()
  s$d$off <- s$d$z / 3
  fit <- function() {
    suppressWarnings(suppressMessages(pglmm(y ~ x + offset(off) + (1 | sp__) + (1 | site) + (1 | sp__@site), data = s$d,
                                            cov_ranef = list(sp = s$phy), REML = FALSE)))
  }
  results <- function() {
    m <- fit()
    list(m = m, ci = confint(m, "random"), refit = pglmm_refitter(m)(s$d$y + s$d$z))
  }
  with.pieces <- results()
  local_mocked_bindings(pglmm_balanced_structure = function(...) NULL, .package = "phyr")
  without <- results()
  expect_equal(with.pieces$m$logLik, without$m$logLik, tolerance = 1e-9)
  expect_equal(with.pieces$m$B, without$m$B, tolerance = 1e-5)
  expect_equal(with.pieces$m$B.se, without$m$B.se, tolerance = 1e-4)
  expect_equal(with.pieces$ci, without$ci, tolerance = 1e-3)
  expect_equal(with.pieces$refit, without$refit, tolerance = 1e-8)
})

test_that("models and data that are not balanced use the factorizations", {
  s <- balanced_data()
  structure_of <- function(formula, data = s$d, ...) {
    m <- suppressWarnings(suppressMessages(pglmm(formula, data = data, cov_ranef = list(sp = s$phy), ...)))
    pglmm_balanced_structure(pglmm_fit_setup(m), m$sparse$terms, m$data)
  }
  f <- y ~ x + (1 | sp__) + (1 | site) + (1 | sp__@site)
  expect_false(is.null(structure_of(f)))
  expect_null(structure_of(f, s$d[-1, ]))
  expect_null(structure_of(f, rbind(s$d, s$d[1, ])))
  expect_null(structure_of(f, weights = rep(1:2, 24)))
  expect_null(structure_of(y ~ x + (1 | sp__) + (1 | site)))
  expect_null(structure_of(y ~ x + (1 | sp__) + (x | site) + (1 | sp__@site)))
})

test_that("nested terms with a mesh: random effects of the nodes from those at the sites", {
  skip_if_not_installed("fmesher")
  s <- balanced_data()
  set.seed(4)
  coords <- data.frame(site = paste0("s", 1:6), X = runif(6, 0, 10), Y = runif(6, 0, 10))
  mesh <- pglmm_mesh(~ X + Y, data = coords, group = "site")
  s$d$count <- rpois(nrow(s$d), exp(s$d$x / 2))
  for (family in c("gaussian", "poisson")) {
    f <- if (family == "gaussian") y ~ x + (1 | sp__) + (x | site__) + (1 | sp__@site__) else count ~ x + (1 | sp__) + (1 | sp__@site__)
    m <- suppressWarnings(suppressMessages(pglmm(f, data = s$d, family = family, cov_ranef = list(sp = s$phy, site = mesh),
                                                 REML = FALSE, add.obs.re = FALSE)))
    expect_true(m$sparse$reduced)
    # the equations of the conditional modes with the matrix of all the nodes:
    # (Z'WZ + Theta^-1 Q Theta^-1) u = Z'W (working residuals)
    setup <- pglmm_fit_setup(m)
    theta <- unname(m$sparse$theta)[setup$term.of.col]
    w <- if (family == "gaussian") rep(1, nrow(s$d)) else m$sparse$w
    M <- setup$M
    M@x <- setup$qx
    keep <- theta > 1e-4
    lhs <- as.vector(Matrix::crossprod(setup$Z, w * (as.vector(m$H) - as.vector(setup$Z %*% m$sparse$u))))
    rhs <- as.vector(M %*% (m$sparse$u / pmax(theta, 1e-4))) / pmax(theta, 1e-4)
    expect_equal(lhs[keep], rhs[keep], tolerance = 1e-5)
  }
})
