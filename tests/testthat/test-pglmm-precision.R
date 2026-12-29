# The precision matrices of the random terms: those of phylogenies and covariance
# matrices, their standardization, the three-point pass, repulsion and phylogenetic
# flow, and pglmm_iV(). Fits with them: test-pglmm-sparse.R, test-pglmm-bayes-sparse.R

# ---- phylogenies and covariance matrices ----

test_that("precision matrix of a phylogeny is the inverse of the standardized vcv", {
  set.seed(1)
  trees <- list(ape::rtree(30), ape::rcoal(25), ape::di2multi(ape::rtree(40), tol = 0.3))
  for (tr in trees) {
    for (std in c("diag", "det", "none")) {
      pp <- phyr:::phylo_precision(tr, std)
      V <- ape::vcv(tr)
      if (std == "diag") V <- V / mean(diag(V))
      if (std == "det") {
        V <- V / max(V)
        V <- V / exp(determinant(V)$modulus[1] / ape::Ntip(tr))
      }
      n <- ape::Ntip(tr)
      S <- solve(as.matrix(pp$Q))[seq_len(n), seq_len(n)]
      expect_equal(unname(S), unname(V[tr$tip.label, tr$tip.label]), tolerance = 1e-8)
      expect_equal(pp$logdetQ, as.numeric(determinant(as.matrix(pp$Q))$modulus), tolerance = 1e-8)
      expect_equal(pp$mean.diag, mean(diag(V)), tolerance = 1e-8)
    }
    # the default is "diag"
    expect_equal(phyr:::phylo_precision(tr)$Q, phyr:::phylo_precision(tr, "diag")$Q)
  }
})

test_that("pglmm_matrix_tree() recovers the phylogeny of a covariance matrix, and only then", {
  set.seed(11)
  same_vcv <- function(V, tr) max(abs(ape::vcv(tr)[rownames(V), colnames(V)] - V))
  trees <- list(ape::rcoal(60), ape::rtree(60))
  ct <- ape::stree(40, "left")
  ct$edge.length <- runif(nrow(ct$edge))
  trees[[3]] <- ct # caterpillar
  tp <- ape::rcoal(60)
  trees[[4]] <- ape::di2multi(tp, tol = stats::quantile(tp$edge.length, 0.3)) # polytomies
  for (tr in trees) {
    V <- ape::vcv(tr)
    r <- phyr:::pglmm_matrix_tree(V)
    expect_s3_class(r, "phylo")
    expect_lt(same_vcv(V, r), 1e-12)
    # standardized as pglmm() does
    Vs <- V / max(V)
    Vs <- Vs / exp(determinant(Vs)$modulus[1] / nrow(Vs))
    expect_lt(same_vcv(Vs, phyr:::pglmm_matrix_tree(Vs)), 1e-12)
  }
  # not the covariance matrix of a phylogeny
  xy <- matrix(runif(80), 40)
  Vsp <- exp(-as.matrix(dist(xy)) / 0.3)
  dimnames(Vsp) <- list(paste0("s", 1:40), paste0("s", 1:40))
  expect_null(phyr:::pglmm_matrix_tree(Vsp))
  V <- ape::vcv(ape::rcoal(40))
  expect_null(phyr:::pglmm_matrix_tree(V + 0.5)) # a root edge
  expect_null(phyr:::pglmm_matrix_tree(V + 1e-6 * crossprod(matrix(rnorm(1600), 40)) / 40))
  expect_null(phyr:::pglmm_matrix_tree(unname(V))) # no names
})

test_that("a cov matrix in cov_ranef is reordered to the levels of the data", {
  set.seed(11)
  n <- 30
  phy <- ape::rcoal(n)
  phy$tip.label <- paste0("s", 1:n)
  u <- ape::rTraitCont(phy, sigma = 1)
  d <- data.frame(sp = rep(sample(phy$tip.label), each = 4))
  d$x <- rnorm(nrow(d))
  d$y <- 0.5 * d$x + u[d$sp] + rnorm(nrow(d), sd = 0.5)
  V <- ape::vcv(phy) # in the order of tips, not of the levels in the data
  expect_false(identical(rownames(V), unique(d$sp)))
  m.phy <- quiet(pglmm(y ~ x + (1 | sp__), data = d, cov_ranef = list(sp = phy)))
  m.mat <- quiet(pglmm(y ~ x + (1 | sp__), data = d, cov_ranef = list(sp = V)))
  expect_equal(m.mat$logLik, m.phy$logLik, tolerance = 1e-6)
  expect_equal(m.mat$B, m.phy$B, tolerance = 1e-5)
  expect_equal(m.mat$s2r, m.phy$s2r, tolerance = 1e-3)
  # matrix with more levels than the data
  d2 <- d[d$sp %in% phy$tip.label[1:20], ]
  m.phy2 <- quiet(pglmm(y ~ x + (1 | sp__), data = d2, cov_ranef = list(sp = phy)))
  m.mat2 <- quiet(pglmm(y ~ x + (1 | sp__), data = d2, cov_ranef = list(sp = V)))
  expect_equal(m.mat2$B, m.phy2$B, tolerance = 1e-5)
  # row and column names must agree
  V.bad <- V
  colnames(V.bad) <- rev(colnames(V.bad))
  expect_error(quiet(pglmm(y ~ x + (1 | sp__), data = d, cov_ranef = list(sp = V.bad))), "row and column names")
})

test_that("standardize_cov: \"diag\", \"det\" and \"none\" give the same fit on different scales", {
  set.seed(42)
  k <- 30
  tree <- ape::rcoal(k, tip.label = paste0("s", 1:k))
  tree$edge.length <- tree$edge.length * 3 / max(ape::node.depth.edgelength(tree)) # height of 3
  C <- ape::vcv(tree, corr = TRUE)
  d <- data.frame(sp = rep(tree$tip.label, each = 6))
  d$x <- rnorm(nrow(d))
  u <- setNames(as.vector(t(chol(0.3 * C)) %*% rnorm(k)), rownames(C))
  d$y <- 1 + d$x + u[d$sp] + rnorm(k, sd = 0.4)[match(d$sp, tree$tip.label)] + rnorm(nrow(d), sd = 0.5)
  fit <- function(...) quiet(pglmm(y ~ x + (1 | sp__), data = d, ...))
  a <- fit(cov_ranef = list(sp = tree))
  t1 <- fit(cov_ranef = list(sp = tree), standardize_cov = "det")
  b <- fit(cov_ranef = list(sp = tree), standardize_cov = "none")
  m <- fit(cov_ranef = list(sp = C), standardize_cov = "none")
  expect_identical(a$standardize_cov, "diag")
  expect_identical(t1$standardize_cov, "det")
  expect_identical(b$standardize_cov, "none")
  for (z in list(t1, b, m)) {
    expect_equal(z$logLik, a$logLik, tolerance = 1e-6)
    expect_equal(z$B, a$B, tolerance = 1e-5)
  }
  # "diag": scale factors of one, and the variance of an average level (for
  # an ultrametric tree, the correlation matrix of the tree)
  expect_equal(unname(a$scale_factors), c(1, 1))
  expect_equal(a$s2r, t1$s2r * t1$scale_factors[names(t1$s2r)], tolerance = 1e-4)
  expect_equal(m$s2r, a$s2r, tolerance = 1e-4)
  expect_equal(b$s2r[["1|sp__"]] * 3, a$s2r[["1|sp__"]], tolerance = 1e-4)
  expect_equal(unname(b$scale_factors), c(1, 3))
  # the scale factors of "det" grow with the number of species
  expect_gt(t1$scale_factors[["1|sp__"]], 2)
  # TRUE and FALSE (before phyr 1.9.7) are "det" and "none"
  expect_identical(fit(cov_ranef = list(sp = tree), standardize_cov = TRUE)$standardize_cov, "det")
  expect_identical(fit(cov_ranef = list(sp = tree), standardize_cov = FALSE)$standardize_cov, "none")
  expect_equal(fit(cov_ranef = list(sp = tree), standardize_cov = TRUE)$s2r, t1$s2r)
  expect_error(fit(cov_ranef = list(sp = tree), standardize_cov = "max"), "should be one of")
  expect_error(fit(cov_ranef = list(sp = tree), standardize_cov = NA), "standardize_cov must be")
  # a covariance matrix: the same as its phylogeny ("diag" and "det"), and no
  # warning when it is not standardized
  expect_equal(fit(cov_ranef = list(sp = ape::vcv(tree)))$s2r, a$s2r, tolerance = 1e-4)
  expect_equal(fit(cov_ranef = list(sp = ape::vcv(tree)), standardize_cov = "det")$s2r, t1$s2r,
               tolerance = 1e-4)
  expect_silent(suppressMessages(pglmm(y ~ x + (1 | sp__), data = d,
    cov_ranef = list(sp = C), standardize_cov = "none")))
  # sparse precision path
  for (z in list(a, t1, b)) {
    s <- fit(cov_ranef = list(sp = tree), standardize_cov = z$standardize_cov, sparse = TRUE)
    expect_identical(s$standardize_cov, z$standardize_cov)
    expect_equal(s$logLik, a$logLik, tolerance = 1e-4)
    expect_equal(s$scale_factors, z$scale_factors, tolerance = 1e-8)
    expect_equal(s$s2r, z$s2r, tolerance = 1e-2)
  }
  # the precision matrix of the phylogeny with "diag": the inverse of its
  # correlation matrix (branch lengths divided by the height of the tree)
  pp <- phyr:::phylo_precision(tree, "diag")
  S <- solve(as.matrix(pp$Q))[seq_len(k), seq_len(k)]
  expect_equal(unname(S), unname(C[tree$tip.label, tree$tip.label]), tolerance = 1e-8)
  expect_equal(pp$logdetQ, as.numeric(determinant(as.matrix(pp$Q))$modulus), tolerance = 1e-8)
  expect_equal(pp$mean.diag, 1)
  expect_equal(pp$len.scale, 1 / 3)
  # prep_dat_pglmm() and pglmm_compare() follow the option
  pd <- quiet(prep_dat_pglmm(y ~ x + (1 | sp__), d, list(sp = tree)))
  expect_equal(unname(pd$random.effects[["1|sp__"]]$covar), unname(C), tolerance = 1e-10)
  pd <- quiet(prep_dat_pglmm(y ~ x + (1 | sp__), d, list(sp = tree), standardize_cov = TRUE))
  expect_equal(as.numeric(determinant(pd$random.effects[["1|sp__"]]$covar)$modulus), 0)
})

test_that("standardize_cov = \"diag\" with nested terms, repulsion, Laplace and pglmm_compare()", {
  set.seed(7)
  nsp <- 20
  nsite <- 8
  tree <- ape::rcoal(nsp, tip.label = paste0("sp", 1:nsp))
  C <- ape::vcv(tree, corr = TRUE)
  Ci <- solve(C)
  Ci <- Ci / mean(diag(Ci))
  d <- expand.grid(sp = tree$tip.label, site = paste0("s", 1:nsite), stringsAsFactors = FALSE)
  d$x <- rnorm(nrow(d))
  b <- as.vector(t(chol(C)) %*% rnorm(nsp))
  # attraction (C) or repulsion (C^-1) within sites
  un <- c(replicate(nsite, t(chol(C)) %*% rnorm(nsp)))
  ur <- c(replicate(nsite, t(chol(Ci)) %*% rnorm(nsp)))
  e <- rnorm(nrow(d), sd = 0.5)
  site.eff <- rnorm(nsite)[match(d$site, unique(d$site))]
  d$y <- 1 + 0.5 * d$x + b[match(d$sp, tree$tip.label)] + site.eff + un + e
  d$yr <- 1 + 0.5 * d$x + b[match(d$sp, tree$tip.label)] + site.eff + 1.5 * ur + e
  for (rep in c(FALSE, TRUE)) {
    f <- if (rep) yr ~ x + (1 | sp__) + (1 | site) + (1 | sp__@site) else
      y ~ x + (1 | sp__) + (1 | site) + (1 | sp__@site)
    fit <- function(...) quiet(pglmm(f, data = d, cov_ranef = list(sp = tree), repulsion = rep, ...))
    a <- fit(sparse = FALSE)
    t1 <- fit(sparse = FALSE, standardize_cov = "det")
    expect_equal(t1$logLik, a$logLik, tolerance = 1e-6)
    # with repulsion, the covariance matrix C^-1 also has a mean diagonal of one
    expect_equal(unname(a$scale_factors), rep(1, 4))
    expect_gt(a$s2n[["1|sp__@site"]], 0.1)
    expect_equal(a$s2n, t1$s2n * t1$scale_factors[names(t1$s2n)], tolerance = 1e-3)
    expect_equal(a$s2r, t1$s2r * t1$scale_factors[names(t1$s2r)], tolerance = 1e-3)
    # the sparse code (with the auxiliary variables of repulsion)
    s <- fit(sparse = TRUE)
    expect_equal(s$logLik, a$logLik, tolerance = 1e-5)
    expect_equal(s$scale_factors, a$scale_factors, tolerance = 1e-8)
    expect_equal(s$s2n, a$s2n, tolerance = 1e-3)
    expect_equal(s$s2r, a$s2r, tolerance = 1e-3)
    # a covariance matrix given instead of the phylogeny (dense inverse)
    m <- quiet(pglmm(f, data = d, cov_ranef = list(sp = ape::vcv(tree) * 5), repulsion = rep,
                     sparse = TRUE))
    expect_equal(m$logLik, a$logLik, tolerance = 1e-5)
    expect_equal(m$s2n, a$s2n, tolerance = 1e-3)
  }
  re <- quiet(prep_dat_pglmm(yr ~ x + (1 | sp__@site), d, list(sp = tree), repulsion = TRUE))
  expect_equal(mean(Matrix::diag(re$random.effects[["1|sp__@site"]][[1]])), 1)

  # Laplace approximation (binomial)
  d$pa <- as.integer(d$y > 1)
  fl <- function(...) quiet(pglmm(pa ~ x + (1 | sp__) + (1 | site), data = d, family = "binomial",
                                  cov_ranef = list(sp = tree), ...))
  a <- fl()
  t1 <- fl(standardize_cov = "det")
  expect_identical(a$method, "Laplace")
  expect_equal(t1$logLik, a$logLik, tolerance = 1e-6)
  expect_equal(unname(a$scale_factors), rep(1, 3))
  expect_equal(a$s2r, t1$s2r * t1$scale_factors[names(t1$s2r)], tolerance = 1e-3)

  # pglmm_compare()
  dc <- data.frame(x = rnorm(nsp), row.names = tree$tip.label)
  dc$y <- dc$x + b + rnorm(nsp, sd = 0.3)
  a <- quiet(pglmm_compare(y ~ x, data = dc, phy = tree))
  t1 <- quiet(pglmm_compare(y ~ x, data = dc, phy = tree, standardize_cov = "det"))
  n1 <- quiet(pglmm_compare(y ~ x, data = dc, phy = tree, standardize_cov = FALSE))
  expect_identical(a$standardize_cov, "diag")
  expect_identical(n1$standardize_cov, "none")
  expect_equal(t1$logLik, a$logLik, tolerance = 1e-6)
  expect_equal(n1$logLik, a$logLik, tolerance = 1e-6)
  expect_equal(a$s2n[[1]], t1$s2n[[1]] * t1$scale_factors[[1]], tolerance = 1e-3)
  expect_equal(unname(a$scale_factors[1]), 1)
})

test_that("branch lengths and parents of phylo_precision() match the tree", {
  set.seed(3)
  tr <- ape::rtree(15)
  pp <- phyr:::phylo_precision(tr, standardize = FALSE)
  expect_equal(pp$len.scale, 1)
  nt <- ape::Ntip(tr)
  root <- nt + 1
  idx <- function(node) node - (node > root)
  # the branch leading to each row of Q, and its parent row (0: the root)
  expect_equal(pp$edge.len[idx(tr$edge[, 2])], tr$edge.length)
  expect_equal(pp$parent[idx(tr$edge[, 2])], ifelse(tr$edge[, 1] == root, 0, idx(tr$edge[, 1])))
  # standardized: the same tree with all branches times len.scale
  ps <- phyr:::phylo_precision(tr)
  expect_equal(ps$edge.len, pp$edge.len * ps$len.scale)
})

test_that("phylo_flow() handles internal branches of length zero", {
  set.seed(4)
  tr <- ape::rcoal(12)
  int <- which(tr$edge[, 2] > ape::Ntip(tr))
  tr$edge.length[int[2]] <- 0
  pp <- phyr:::phylo_precision(tr, standardize = FALSE)
  expect_true(all(pp$edge.len > 0)) # collapsed to a polytomy
  Fm <- phyr:::phylo_flow(pp)
  S <- as.matrix(Fm %*% Matrix::Diagonal(x = 1 / pp$edge.len) %*% Matrix::t(Fm))
  V <- ape::vcv(tr)[pp$tip.label, pp$tip.label]
  expect_equal(unname(S), unname(V), tolerance = 1e-8)
})

# ---- three-point pass (C++) ----

test_that("three-point pass matches dense algebra", {
  set.seed(11)
  for (type in c("ultra", "nonultra", "polytomy")) {
    phy <- switch(type,
      ultra = ape::rcoal(60), nonultra = ape::rtree(60),
      polytomy = ape::di2multi(ape::rcoal(60), tol = 0.05))
    po <- ape::reorder.phylo(phy, "postorder")
    n <- ape::Ntip(po)
    y <- rnorm(n)
    d <- runif(n, 0, 0.3)
    tp <- phyr:::.three_point(po$edge[, 1], po$edge[, 2], po$edge.length, d, y, n, po$Nnode)
    V <- ape::vcv(po) + diag(d)
    Vi <- solve(V)
    ref <- c(determinant(V)$modulus, sum(Vi), sum(Vi %*% y) / sum(Vi), sum(y * (Vi %*% y)) - sum(Vi %*% y)^2 / sum(Vi))
    expect_equal(tp, ref, tolerance = 1e-10, ignore_attr = TRUE)
  }
})

test_that("three-point pass returns NA for a non-positive tip variance", {
  phy <- ape::reorder.phylo(ape::rcoal(10), "postorder")
  d <- rep(0, 10)
  d[3] <- -10
  tp <- phyr:::.three_point(phy$edge[, 1], phy$edge[, 2], phy$edge.length, d, rnorm(10), 10, phy$Nnode)
  expect_true(all(is.na(tp)))
})

# ---- repulsion and phylogenetic flow ----

test_that("phylogenetic flow with rate variances 1 / branch length gives the standardized vcv", {
  set.seed(1)
  trees <- list(ape::rtree(30), ape::rcoal(25), ape::di2multi(ape::rtree(40), tol = 0.3))
  for (tr in trees) {
    for (std in c("diag", "det", "none")) {
      pp <- phyr:::phylo_precision(tr, standardize = std)
      Fm <- phyr:::phylo_flow(pp)
      n <- ape::Ntip(tr)
      # F diag(1 / l) F' is the covariance matrix of the tips of Q
      S <- as.matrix(Fm %*% Matrix::Diagonal(x = 1 / pp$edge.len) %*% Matrix::t(Fm))
      Vq <- solve(as.matrix(pp$Q))[seq_len(n), seq_len(n)]
      expect_equal(unname(S), unname(Vq), tolerance = 1e-8)
      # the rows of F hold the branch lengths, on the scale of the tree times len.scale
      depth <- ape::node.depth.edgelength(tr)[seq_len(n)]
      expect_equal(unname(Matrix::rowSums(Fm)), depth * pp$len.scale, tolerance = 1e-8)
    }
  }
})

test_that("row_kronecker() gives the rows of kronecker(F2, F1)", {
  A1 <- Matrix::Matrix(matrix(c(1, 0, 2, 3, 0, 1), 2), sparse = TRUE)
  A2 <- Matrix::Matrix(matrix(c(0, 1, 4, 0), 2), sparse = TRUE)
  K <- phyr:::row_kronecker(A1, A2)
  for (i in 1:2) {
    expect_equal(as.vector(K[i, ]), as.vector(kronecker(as.vector(A2[i, ]), as.vector(A1[i, ]))))
  }
})

test_that("the precision matrices of repulsion for INLA give the covariance matrices of the dense code", {
  set.seed(4)
  tr <- ape::rtree(15)
  tr$tip.label <- paste0("sp", 1:15)
  ts <- ape::di2multi(ape::rcoal(6), tol = 0.2) # with a polytomy
  ts$tip.label <- paste0("s", 1:6)
  d <- expand.grid(sp = tr$tip.label, site = ts$tip.label, stringsAsFactors = FALSE)
  d$y <- rnorm(nrow(d))
  for (std in c("diag", "det")) {
    vt <- function(t) {
      pp <- phyr:::phylo_precision(t, standardize = std)
      n <- ape::Ntip(t)
      solve(as.matrix(pp$Q))[1:n, 1:n]
    }
    Vsp <- vt(tr)
    Vs <- vt(ts)
    # covariance matrix with repulsion: the inverse, standardized again with "diag"
    rc <- function(V) {
      Vi <- solve(V)
      if (std == "diag") Vi / mean(diag(Vi)) else Vi
    }
    cases <- list(
      list(f = y ~ (1 | sp__@site), r = TRUE, C = kronecker(diag(6), rc(Vsp))),
      list(f = y ~ (1 | sp__@site__), r = c(TRUE, FALSE), C = kronecker(Vs, rc(Vsp))),
      list(f = y ~ (1 | sp__@site__), r = c(FALSE, TRUE), C = kronecker(rc(Vs), Vsp)),
      list(f = y ~ (1 | sp__@site__), r = c(TRUE, TRUE), C = kronecker(rc(Vs), rc(Vsp)))
    )
    for (cs in cases) {
      tm <- phyr:::pglmm_sparse_terms(cs$f, d, list(sp = tr, site = ts), standardize_cov = std,
                                      repulsion = cs$r, kirchhoff = TRUE)
      z <- tm$terms[[1]]
      expect_length(z$aux, 0)
      col <- as.vector(z$Z %*% seq_len(ncol(z$Z)))
      Qd <- as.matrix(z$Q)
      expect_equal(solve(Qd)[col, col], cs$C, tolerance = 1e-5, ignore_attr = TRUE)
      expect_equal(z$logdetQ, as.numeric(determinant(Qd)$modulus), tolerance = 1e-8)
    }
  }
})

# ---- inverse of the covariance matrix of the observations ----

test_that("pglmm_iV() gives the inverse covariance matrix that is not stored anymore", {
  set.seed(8)
  nsp <- 12
  phy <- ape::rcoal(nsp)
  phy$tip.label <- paste0("s", 1:nsp)
  d <- expand.grid(sp = phy$tip.label, site = paste0("st", 1:8), stringsAsFactors = FALSE)
  d <- d[sample(nrow(d), 80), ]
  d$x <- rnorm(80)
  d$y <- rnorm(80) + 0.5 * d$x
  d$cnt <- rpois(80, 2)
  fit_all <- function(sparse) {
    list(
      quiet(pglmm(y ~ x + (1 | sp__) + (1 | site), data = d, cov_ranef = list(sp = phy), sparse = sparse)),
      quiet(pglmm(y ~ x + (1 | sp__) + (1 | site) + (1 | sp__@site), data = d, cov_ranef = list(sp = phy),
                  sparse = sparse)),
      quiet(pglmm(y ~ x + (1 | sp__@site), data = d, cov_ranef = list(sp = phy), sparse = sparse)),
      quiet(pglmm(cnt ~ x + (1 | sp__) + (1 | site), data = d, family = "poisson", cov_ranef = list(sp = phy),
                  sparse = sparse, method = "PQL")),
      quiet(pglmm(cnt > 1 ~ x + (1 | sp) + (1 | sp__@site), data = d, family = "binomial",
                  cov_ranef = list(sp = phy), sparse = sparse, method = "PQL"))
    )
  }
  # sparse = TRUE (the default): from the sparse factorization
  for (m in fit_all(NULL)) {
    expect_false(is.null(m$sparse))
    iV <- pglmm_iV(m)
    expect_equal(dim(iV), c(80L, 80L))
    expect_equal(iV, t(iV))
    expect_equal(solve(t(m$X) %*% iV %*% m$X), as.matrix(m$B.cov.given), tolerance = 1e-6, ignore_attr = TRUE)
    expect_equal(phyr:::pglmm_iV_diag(m), diag(iV), tolerance = 1e-8)
  }
  for (m in fit_all(FALSE)) {
    expect_null(m$iV)
    iV <- pglmm_iV(m)
    expect_equal(dim(iV), c(80L, 80L))
    expect_equal(iV, t(iV))
    # the covariance matrix of fixed effects given the variances is the inverse of X' iV X
    expect_equal(solve(t(m$X) %*% iV %*% m$X), as.matrix(m$B.cov.given), tolerance = 1e-6, ignore_attr = TRUE)
    # V built from the estimates and the structure of random terms
    V <- diag(phyr:::pglmm_V_diag_part(m))
    if (length(m$s2r)) {
      w <- as.vector(Matrix::crossprod(m$St, as.numeric(m$s2r)))
      V <- V + as.matrix(Matrix::crossprod(m$Zt, w * m$Zt))
    }
    for (j in seq_along(m$nested)) V <- V + as.numeric(m$s2n)[j] * as.matrix(m$nested[[j]])
    expect_equal(iV %*% V, diag(80), tolerance = 1e-6, ignore_attr = TRUE)
    expect_equal(phyr:::pglmm_iV_diag(m), diag(iV), tolerance = 1e-8)
  }
})

test_that("tree_inverse_diagonal() is the diagonal of the inverse of the covariance matrix", {
  set.seed(512)
  for (k in 1:12) {
    n <- sample(5:60, 1)
    tr <- if (k %% 2) ape::rtree(n) else ape::rcoal(n)
    # (with polytomies)
    tr <- ape::di2multi(tr, tol = as.numeric(quantile(tr$edge.length, 0.25)))
    if (k %% 3 == 1) tr <- ape::reorder.phylo(tr, "postorder")
    pp <- phylo_precision(tr, standardize = c("diag", "det", "none")[k %% 3 + 1])
    expect_equal(phylo_repulsion(pp)$tip.var, unname(diag(solve(ape::vcv(tr) * pp$len.scale))), tolerance = 1e-8)
  }
  # a very short terminal branch
  tr$edge.length[tr$edge[, 2] == 1] <- 1e-9
  pp <- phylo_precision(tr)
  expect_equal(phylo_repulsion(pp)$tip.var, unname(diag(solve(ape::vcv(tr) * pp$len.scale))), tolerance = 1e-8)
})
