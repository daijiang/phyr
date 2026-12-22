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
  s <- prune_data()
  coords <- data.frame(site = unique(s$d$site), X = runif(20, 0, 10), Y = runif(20, 0, 10))
  check <- function(formula, family = "gaussian", cov_ranef = list(sp = s$phy), REML = FALSE, profile = FALSE) {
    results <- function(prune) {
      if (!prune) local_mocked_bindings(pglmm_prune_terms = function(...) NULL, .package = "phyr")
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
