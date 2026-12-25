# nested terms with the phylogeny pruned at each site (R/pglmm-prune.R)

prune_data <- function(n.sp = 40, n.site = 20, p = 0.3) {
  set.seed(11)
  phy <- ape::rtree(n.sp)
  phy$edge.length[which(phy$edge[, 2] > n.sp)[c(3, 9)]] <- 0 # (polytomies)
  d <- expand.grid(sp = phy$tip.label, site = paste0("s", seq_len(n.site)), stringsAsFactors = FALSE)
  V <- ape::vcv(phy)
  W <- t(chol(V / max(V))) %*% matrix(rnorm(n.sp * n.site), n.sp)
  d$x <- rnorm(nrow(d))
  d$g <- 0.4 * d$x + as.vector(W) + rnorm(n.sp)[match(d$sp, phy$tip.label)] + rnorm(nrow(d), 0, 0.5)
  d <- d[runif(nrow(d)) < p, ]
  # (some repeated observations, with their own residuals: identical ones have
  # an unbounded likelihood)
  repeated <- transform(d[1:20, ], g = g + rnorm(20, 0, 0.7), x = rnorm(20))
  d <- rbind(d, repeated)
  d$count <- rpois(nrow(d), exp(d$g / 2))
  list(d = d, phy = phy)
}

test_that("pruned terms: the same covariance of the observations, and conditional means of the other nodes", {
  s <- prune_data()
  tree <- phylo_precision(s$phy)
  node <- match(s$d$sp, tree$tip.label)
  site <- as.integer(factor(s$d$site))
  n.site <- max(site)
  n.nodes <- nrow(tree$Q)
  for (node.first in c(TRUE, FALSE)) {
    pruned <- pglmm_prune_term(tree[c("parent", "edge.len")], node, site, n.site, node.first)()
    I <- Matrix::Diagonal(n.site)
    Q <- if (node.first) Matrix::kronecker(I, tree$Q) else Matrix::kronecker(tree$Q, I)
    col <- if (node.first) (site - 1) * n.nodes + node else (node - 1) * n.site + site
    Z <- Matrix::sparseMatrix(i = seq_along(col), j = col, x = 1, dims = c(length(col), ncol(Q)))
    C <- as.matrix(Z %*% Matrix::solve(Q, Matrix::t(Z)))
    expect_equal(as.matrix(pruned$Z %*% Matrix::solve(pruned$Q, Matrix::t(pruned$Z))), C, tolerance = 1e-10, ignore_attr = TRUE)
    expect_equal(pruned$logdetQ, as.numeric(determinant(as.matrix(pruned$Q))$modulus), tolerance = 1e-10)
    expect_lt(ncol(pruned$Z), 2 * nrow(unique(cbind(node, site))))
    # E(u | y) with V = C + I, for all the nodes
    r <- solve(C + diag(nrow(C)), s$d$g)
    expect_equal(pruned$expand(as.vector(Matrix::solve(pruned$Q, Matrix::crossprod(pruned$Z, r)))),
                 as.vector(Matrix::solve(Q, Matrix::crossprod(Z, r))), tolerance = 1e-9)
  }
  # (all the combinations: not pruned)
  all <- expand.grid(node = 1:40, site = 1:5)
  expect_null(pglmm_prune_term(tree[c("parent", "edge.len")], all$node, all$site, 5, TRUE)())
})

test_that("pruned terms: the same fits, profiles, refits and predictions", {
  skip_long_on_cran()
  s <- prune_data()
  coords <- data.frame(site = unique(s$d$site), X = runif(20, 0, 10), Y = runif(20, 0, 10))
  check <- function(formula, family = "gaussian", cov_ranef = list(sp = s$phy), REML = FALSE, profile = FALSE) {
    results <- function(prune) {
      if (!prune) local_mocked_bindings(pglmm_prune_terms = function(...) NULL,
                                         pglmm_field_few_sites = function(...) FALSE, .package = "phyr")
      m <- suppressWarnings(suppressMessages(pglmm(formula, data = s$d, family = family, cov_ranef = cov_ranef,
                                                   REML = REML, add.obs.re = FALSE)))
      expect_identical(isTRUE(m$sparse$reduced), prune)
      new <- expand.grid(sp = s$phy$tip.label[1:4], site = unique(s$d$site)[1:3], x = 0.5)
      list(m = m, predicted = predict(m, newdata = new, allow.new.levels = TRUE),
           refit = pglmm_refitter(m)(m$Y), profile = if (profile) pglmm_profile_fun(m)$prof("1|sp__@site", 0.4))
    }
    r1 <- results(TRUE)
    r0 <- results(FALSE)
    expect_equal(r1$m$logLik, r0$m$logLik, tolerance = 1e-8)
    expect_equal(r1$m$B, r0$m$B, tolerance = 1e-4)
    expect_equal(r1$m$B.se, r0$m$B.se, tolerance = 1e-3)
    expect_equal(r1$m$sparse$u, r0$m$sparse$u, tolerance = 1e-3)
    expect_equal(r1$predicted, r0$predicted, tolerance = 1e-3)
    expect_equal(r1$refit, r0$refit, tolerance = 1e-7)
    expect_equal(r1$profile, r0$profile, tolerance = 1e-6)
  }
  check(g ~ x + (1 | sp__) + (1 | site) + (1 | sp__@site), profile = TRUE)
  check(g ~ x + (x | site) + (1 | site@sp__), REML = TRUE)
  check(count ~ x + (1 | sp__) + (1 | sp__@site), family = "poisson", profile = TRUE)
  check(g ~ x + (1 | sp) + (1 | sp__@site), cov_ranef = list(sp = ape::vcv(s$phy)))
  skip_if_not_installed("fmesher")
  mesh <- pglmm_mesh(~ X + Y, data = coords, group = "site")
  check(g ~ x + (1 | site__) + (1 | sp__@site), cov_ranef = list(sp = s$phy, site = mesh))
  check(count ~ x + (1 | site__) + (1 | sp__@site), family = "poisson", cov_ranef = list(sp = s$phy, site = mesh))
})

test_that("nested terms with a mesh: only the values needed, with the same field, fits and refits", {
  skip_long_on_cran()
  skip_if_not_installed("fmesher")
  s <- prune_data(30, 40, 0.25)
  set.seed(6)
  coords <- data.frame(site = paste0("s", 1:40), X = runif(40, 0, 10), Y = runif(40, 0, 10))
  coords[2, 2:3] <- coords[1, 2:3] # (two sites at the same location)
  mesh <- pglmm_mesh(~ X + Y, data = coords, group = "site")

  # the field: covariance matrix, derivatives, products and conditional means
  basis <- pglmm_mesh_basis(mesh$A[coords$site, ])
  reduced <- pglmm_field_reduced(pglmm_field_spde(mesh), basis$W)
  r <- reduced$n
  tree <- phylo_precision(s$phy)
  n.nodes <- nrow(tree$Q)
  par <- c(log.range = log(2))
  set.seed(7)
  observed <- matrix(FALSE, r, n.nodes)
  observed[, 1:30] <- runif(r * 30) < 0.15
  independent <- list(parent = integer(30), edge.len = rep(1, 30))
  for (tr in list(tree, independent)) {
    nodes <- length(tr$parent)
    pruned <- pglmm_field_pruned(tr, reduced, observed[, seq_len(nodes)])
    expect_lt(pruned$n, 0.9 * r * nodes)
    C <- reduced$factor(par)$C
    V <- if (nodes == 30) diag(30) else as.matrix(Matrix::solve(tree$Q))
    whole <- kronecker(V, C)
    keep <- pruned$columns
    Q <- as.matrix(pglmm_field_Q(pruned, par))
    in.data <- which(observed[, seq_len(nodes)][keep])
    expect_equal(solve(Q)[in.data, in.data], whole[keep[in.data], keep[in.data]], tolerance = 1e-6, ignore_attr = TRUE)
    state <- pruned$factor(par)
    expect_equal(pruned$logdet(state), as.numeric(determinant(Q)$modulus), tolerance = 1e-8)
    h <- 1e-5
    expect_equal((pruned$values(par + h) - pruned$values(par - h)) / (2 * h), pruned$dvalues(par)[, 1], tolerance = 1e-5)
    logdet <- function(p) pruned$logdet(pruned$factor(p))
    expect_equal((logdet(par + h) - logdet(par - h)) / (2 * h), pruned$dlogdet(par, pruned$factor(par)), tolerance = 1e-6)
    b <- rnorm(pruned$n)
    expect_equal(pruned$solve(pruned$factor(par), b), solve(Q, b), tolerance = 1e-6)
  }

  results <- function(formula, family, REML, prune) {
    if (!prune) local_mocked_bindings(pglmm_field_pruned = function(...) NULL, .package = "phyr")
    m <- suppressWarnings(suppressMessages(pglmm(formula, data = s$d, family = family, cov_ranef = list(sp = s$phy, site = mesh),
                                                 REML = REML, add.obs.re = FALSE)))
    fields <- pglmm_field_restore_reduced(m)$fields
    expect_identical(any(vapply(fields, function(f) f$field$type == "pruned", TRUE)), prune)
    list(m = m, refit = pglmm_refitter(m)(m$Y), profile = pglmm_profile_fun(m)$prof(names(m$sparse$theta)[length(m$sparse$theta)], 0.4))
  }
  check <- function(formula, family = "gaussian", REML = FALSE) {
    r1 <- results(formula, family, REML, TRUE)
    r0 <- results(formula, family, REML, FALSE)
    expect_equal(r1$m$logLik, r0$m$logLik, tolerance = 1e-7)
    expect_equal(r1$m$B, r0$m$B, tolerance = 1e-4)
    expect_equal(r1$m$B.se, r0$m$B.se, tolerance = 1e-3)
    expect_equal(r1$m$spatial$range, r0$m$spatial$range, tolerance = 1e-2)
    expect_equal(r1$m$sparse$u, r0$m$sparse$u, tolerance = 1e-2, ignore_attr = TRUE)
    expect_equal(r1$refit, r0$refit, tolerance = 1e-6)
    expect_equal(r1$profile, r0$profile, tolerance = 1e-6)
  }
  check(g ~ x + (1 | sp__) + (1 | sp__@site__))
  check(g ~ x + (1 | site__) + (1 | site__@sp__), REML = TRUE)
  check(count ~ x + (1 | sp) + (1 | sp__@site__), family = "poisson")
  check(count ~ x + (1 | site__) + (1 | sp@site__), family = "poisson")
})

test_that("fits estimated with reduced terms keep the parts of their setup, and build it when needed", {
  skip_long_on_cran()
  s <- prune_data(30, 40, 0.3)
  check <- function(formula, family, cov_ranef) {
    fit <- function(reduce) {
      # (without the reduction: fits with the whole setup)
      if (!reduce) {
        local_mocked_bindings(pglmm_field_reduce = function(...) NULL, pglmm_prune_terms = function(...) NULL, .package = "phyr")
      }
      suppressWarnings(suppressMessages(pglmm(formula, data = s$d, family = family, cov_ranef = cov_ranef, REML = FALSE,
                                              add.obs.re = FALSE)))
    }
    m1 <- fit(TRUE)
    m0 <- fit(FALSE)
    expect_true(m1$sparse$reduced)
    expect_false(m0$sparse$reduced)
    setup <- pglmm_fit_setup(m1)
    setup0 <- pglmm_fit_setup(m0)
    expect_false(is.null(m1$sparse$pre$parts))
    expect_lt(as.numeric(object.size(m1$sparse$pre)), as.numeric(object.size(setup)) / 2)
    expect_equal(setup$qx, setup0$qx, tolerance = 1e-3)
    expect_identical(setup$mi, setup0$mi)
    expect_equal(setup$logdetQ, setup0$logdetQ, tolerance = 1e-3)
    expect_equal(setup$ZtXY, setup0$ZtXY, tolerance = 1e-10)
    expect_equal(ranef(m1, condVar = TRUE), ranef(m0, condVar = TRUE), tolerance = 1e-3)
    M <- cbind(1, s$d$x)
    expect_equal(pglmm_sparse_iV_mult(pglmm_sparse_iV_pieces(m1), M), pglmm_sparse_iV_mult(pglmm_sparse_iV_pieces(m0), M),
                 tolerance = 1e-3, ignore_attr = TRUE)
    new <- s$d[1:15, ]
    expect_equal(predict(m1, newdata = new, se.fit = TRUE), predict(m0, newdata = new, se.fit = TRUE), tolerance = 1e-3)
    expect_equal(pglmm_profile_LRT(m1, re.number = 1)$LR, pglmm_profile_LRT(m0, re.number = 1)$LR, tolerance = 1e-3)
    # the profiles and refits without the reduction, from the kept fields
    p <- local({
      local_mocked_bindings(pglmm_field_restore_reduced = function(...) NULL, .package = "phyr")
      c(pglmm_profile_fun(m1)$prof(names(m1$sparse$theta)[1], 0.5), pglmm_refitter(m1)(m1$Y))
    })
    expect_equal(p, c(pglmm_profile_fun(m1)$prof(names(m1$sparse$theta)[1], 0.5), pglmm_refitter(m1)(m1$Y)), tolerance = 1e-6)
    # saved and read again
    file <- tempfile()
    saveRDS(m1, file)
    expect_equal(predict(readRDS(file), newdata = new, se.fit = TRUE), predict(m1, newdata = new, se.fit = TRUE))
    invisible(m1)
  }
  check(g ~ x + (1 | sp__) + (1 | site) + (1 | sp__@site), "gaussian", list(sp = s$phy))
  check(count ~ x + (1 | site@sp__), "poisson", list(sp = s$phy))
  skip_if_not_installed("fmesher")
  s <- prune_data(8, 12, 0.6)
  set.seed(6)
  coords <- data.frame(site = paste0("s", 1:12), X = runif(12, 0, 10), Y = runif(12, 0, 10))
  mesh <- pglmm_mesh(~ X + Y, data = coords, group = "site", max.edge = c(3, 6))
  check(g ~ x + (1 | sp__) + (1 | site__) + (1 | sp__@site__), "gaussian", list(sp = s$phy, site = mesh))
  check(count ~ x + (1 | sp__) + (1 | sp@site__), "poisson", list(sp = s$phy, site = mesh))
})

test_that("draws from the parts of the setup have the covariance matrix of the terms", {
  skip_long_on_cran()
  set.seed(8)
  Q1 <- phylo_precision(ape::rcoal(4))$Q
  Q2 <- Matrix::forceSymmetric(Matrix::Matrix(crossprod(matrix(rnorm(9), 3)) + diag(3), sparse = TRUE))
  for (factors in list(list(Q1, Q2), list(Q1, Matrix::Diagonal(3)), list(Matrix::Diagonal(3), Q1))) {
    v <- pglmm_draw_kron(factors, 40000)
    V <- solve(as.matrix(Matrix::kronecker(factors[[2]], factors[[1]])))
    d <- sqrt(diag(V))
    expect_lt(max(abs(tcrossprod(v) / ncol(v) - V) / tcrossprod(d)), 0.035)
  }
})

test_that("standard errors of predictions from the reduced terms are those from all the nodes", {
  check <- function(m, newdata, tolerance = 1e-7, ...) {
    expect_false(is.null(m$sparse$pre$parts))
    X <- pglmm_predict_X(m, newdata)$X
    se <- function(whole) pglmm_predict_se_re(m, newdata, X, allow.new.levels = TRUE, whole = whole, ...)
    # (not the matrix of all the nodes)
    reduced <- local({
      local_mocked_bindings(pglmm_fit_setup = function(...) stop("whole setup"), .package = "phyr")
      se(FALSE)
    })
    expect_equal(reduced, se(TRUE), tolerance = tolerance)
    invisible(reduced)
  }
  fit <- function(formula, family, cov_ranef, ...) {
    suppressWarnings(suppressMessages(pglmm(formula, data = s$d, family = family, cov_ranef = cov_ranef, add.obs.re = FALSE, ...)))
  }
  s <- prune_data(30, 40, 0.3)
  full <- expand.grid(sp = s$phy$tip.label, site = unique(s$d$site), stringsAsFactors = FALSE)
  full$x <- seq(-1, 1, length.out = nrow(full))
  # phylogeny pruned at each site; new species with the phylogeny
  s$d <- s$d[!s$d$sp %in% s$phy$tip.label[c(4, 17)], ]
  for (family in c("gaussian", "poisson")) {
    y <- if (family == "gaussian") g ~ x + (1 | sp__) + (1 | sp__@site) else count ~ x + (1 | sp__) + (1 | sp__@site)
    m <- fit(y, family, list(sp = s$phy))
    check(m, s$d[1:20, ])
    se <- check(m, full[1:90, ], cov_ranef = list(sp = s$phy))
    expect_true(all(is.finite(se)))
  }

  skip_if_not_installed("fmesher")
  s <- prune_data(8, 12, 0.6)
  set.seed(6)
  coords <- data.frame(site = paste0("s", 1:12), X = runif(12, 0, 10), Y = runif(12, 0, 10))
  s$d <- merge(s$d, coords)
  s$d$year <- 2001 + seq_len(nrow(s$d)) %% 6
  mesh <- pglmm_mesh(~ X + Y, data = coords, group = "site", max.edge = c(3, 6))
  new <- expand.grid(sp = unique(s$d$sp), site = c(coords$site, "new1", "new2", "nowhere"), stringsAsFactors = FALSE)
  new <- merge(new, rbind(coords, data.frame(site = c("new1", "new2"), X = c(5, 2.2), Y = c(4, 7.1))), all.x = TRUE)
  new$x <- seq(-1, 1, length.out = nrow(new))
  new$year <- 2001 + seq_len(nrow(new)) %% 8
  new$x[3] <- NA
  new$site[5] <- NA
  covs <- list(sp = s$phy, site = mesh, year = pglmm_ar1())
  n.checked <- 0
  for (formula in list(g ~ x + (1 | sp__) + (1 | site__) + (1 | sp__@site__), g ~ x + (1 | site__@sp__),
                       g ~ x + (1 | sp@site__), g ~ x + (1 | site__@sp), g ~ x + (x | site__) + (1 | sp__@site__),
                       g ~ x + (1 | year__) + (1 | sp__@site__), count ~ x + (1 | sp__) + (1 | sp__@site__))) {
    vars <- all.vars(formula)
    m <- fit(formula, if (vars[1] == "g") "gaussian" else "poisson", covs[intersect(names(covs), sub("__$", "", grep("__$", vars, value = TRUE)))])
    if (is.null(m$sparse$pre$parts)) next # (not reduced)
    n.checked <- n.checked + 1
    check(m, new)
    check(m, new[new$site %in% "nowhere", ])
  }
  expect_gte(n.checked, 6)
  # all the combinations (the Kronecker product with the reduced mesh)
  s$d <- merge(expand.grid(sp = s$phy$tip.label, site = coords$site, stringsAsFactors = FALSE), coords)
  s$d$x <- rnorm(nrow(s$d))
  s$d$count <- rpois(nrow(s$d), exp(0.3 * s$d$x + rnorm(12)[match(s$d$site, coords$site)]))
  check(fit(count ~ x + (1 | sp__@site__), "poisson", covs[1:2]), new)
  check(fit(count ~ x + (1 | site__@sp__), "poisson", covs[1:2]), new)
})
