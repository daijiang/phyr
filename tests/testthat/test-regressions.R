# regression tests for bugs that gave wrong results silently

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

test_that("c++ and R code agree for nested terms that are not block-diagonal", {
  set.seed(3)
  nsp <- 8
  ph <- ape::rcoal(nsp)
  ph$tip.label <- paste0("s", 1:nsp)
  # unbalanced data sorted by site; the size of the first site divides n
  k <- c(3, 5, 8, 6, 4, 7, 8, 5, 6, 8, 3, 3)
  set.seed(101)
  dd <- do.call(rbind, lapply(seq_along(k), function(i) {
    data.frame(site = paste0("st", i), sp = sample(ph$tip.label, k[i]))
  }))
  dd$x <- rnorm(nrow(dd))
  dd$y <- rnorm(nrow(dd)) + 0.5 * dd$x
  dd$pa <- rbinom(nrow(dd), 1, 0.5)
  f <- y ~ x + (1 | sp__@site)
  for (opt in c("lbfgs", "bobyqa")) {
    m.cpp <- quiet(pglmm(f, data = dd, cov_ranef = list(sp = ph), cpp = TRUE, optimizer = opt))
    m.r <- quiet(pglmm(f, data = dd, cov_ranef = list(sp = ph), cpp = FALSE, optimizer = opt))
    expect_equal(m.cpp$logLik, m.r$logLik, tolerance = 1e-5)
    expect_equal(m.cpp$B, m.r$B, tolerance = 1e-3)
  }
  b.cpp <- quiet(pglmm(pa ~ x + (1 | sp__@site), data = dd, family = "binomial", cov_ranef = list(sp = ph)))
  b.r <- quiet(pglmm(pa ~ x + (1 | sp__@site), data = dd, family = "binomial", cov_ranef = list(sp = ph), cpp = FALSE))
  expect_equal(b.cpp$B, b.r$B, tolerance = 1e-4)
  expect_equal(b.cpp$B.se, b.r$B.se, tolerance = 1e-4)

  # balanced data: the result does not depend on the order of nested terms
  set.seed(4)
  ns <- 6
  ps <- ape::rcoal(ns)
  ps$tip.label <- paste0("st", 1:ns)
  db <- expand.grid(sp = ph$tip.label, site = ps$tip.label, stringsAsFactors = FALSE)
  db$x <- rnorm(nrow(db))
  db$y <- rnorm(nrow(db))
  db$cnt <- rpois(nrow(db), 2)
  cr <- list(sp = ph, site = ps)
  g1 <- quiet(pglmm(y ~ x + (1 | sp__@site) + (1 | sp@site__), data = db, cov_ranef = cr))
  g2 <- quiet(pglmm(y ~ x + (1 | sp@site__) + (1 | sp__@site), data = db, cov_ranef = cr))
  g3 <- quiet(pglmm(y ~ x + (1 | sp__@site) + (1 | sp@site__), data = db, cov_ranef = cr, cpp = FALSE))
  expect_equal(g1$logLik, g2$logLik, tolerance = 1e-5)
  expect_equal(g1$logLik, g3$logLik, tolerance = 1e-5)
  h1 <- quiet(pglmm(y ~ x + (1 | sp__@site) + (1 | sp@site), data = db, cov_ranef = cr))
  h2 <- quiet(pglmm(y ~ x + (1 | sp@site) + (1 | sp__@site), data = db, cov_ranef = cr))
  expect_equal(h1$logLik, h2$logLik, tolerance = 1e-5)
  p1 <- quiet(pglmm(cnt ~ x + (1 | sp__@site), data = db, family = "poisson", cov_ranef = cr))
  p2 <- quiet(pglmm(cnt ~ x + (1 | sp__@site), data = db, family = "poisson", cov_ranef = cr, cpp = FALSE))
  expect_equal(p1$B, p2$B, tolerance = 1e-4)
})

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
    expect_equal(solve(t(m$X) %*% iV %*% m$X), as.matrix(m$B.cov), tolerance = 1e-6, ignore_attr = TRUE)
    expect_equal(phyr:::pglmm_iV_diag(m), diag(iV), tolerance = 1e-8)
  }
  for (m in fit_all(FALSE)) {
    expect_null(m$iV)
    iV <- pglmm_iV(m)
    expect_equal(dim(iV), c(80L, 80L))
    expect_equal(iV, t(iV))
    # the covariance matrix of fixed effects is the inverse of X' iV X
    expect_equal(solve(t(m$X) %*% iV %*% m$X), as.matrix(m$B.cov), tolerance = 1e-6, ignore_attr = TRUE)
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

test_that("the hint about the BLAS library is only for Macs with the reference BLAS", {
  ref <- "/Library/Frameworks/R.framework/Versions/4.6/Resources/lib/libRblas.0.dylib"
  expect_true(phyr:::blas_hint_needed("Darwin", ref, TRUE))
  expect_false(phyr:::blas_hint_needed("Darwin", ref, FALSE))
  expect_false(phyr:::blas_hint_needed("Darwin", sub("0.dylib", "vecLib.dylib", ref), TRUE))
  expect_false(phyr:::blas_hint_needed("Linux", "/usr/lib/libblas.so.3", FALSE))
  expect_false(phyr:::blas_hint_needed("Windows", "", FALSE))
  # small data sets, or the option turned off: no message
  expect_silent(phyr:::pglmm_blas_hint(50))
  old <- options(phyr.blas.hint = FALSE)
  expect_silent(phyr:::pglmm_blas_hint(1e5))
  options(old)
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

test_that("the hint about sparse = TRUE is only for large models with phylogenies", {
  st <- phyr:::.phyr_state
  old.shown <- st$sparse.hint.shown
  on.exit(st$sparse.hint.shown <- old.shown)
  big <- ape::rtree(600)
  small <- ape::rtree(20)
  st$sparse.hint.shown <- FALSE
  expect_silent(phyr:::pglmm_sparse_hint(100, list(small)))          # small model
  expect_silent(phyr:::pglmm_sparse_hint(5000, list(ape::vcv(big)))) # matrix, not a tree
  expect_silent(phyr:::pglmm_sparse_hint(5000, list(NULL)))          # no phylogeny
  old <- options(phyr.sparse.hint = FALSE)
  expect_silent(phyr:::pglmm_sparse_hint(5000, list(big)))
  options(old)
  expect_message(phyr:::pglmm_sparse_hint(100, list(big)), "sparse = TRUE", class = "phyr_message_hint")
  expect_silent(phyr:::pglmm_sparse_hint(5000, list(big)))           # once per session
})

test_that("repulsion is used when bayes nested matrices are prepared as a list", {
  set.seed(1)
  tr <- ape::rtree(8)
  d <- expand.grid(sp = tr$tip.label, site = paste0("s", 1:5))
  d$y <- rbinom(nrow(d), 1, 0.5)
  re <- function(rep) {
    suppressMessages(prep_dat_pglmm(y ~ 1 + (1 | sp__@site), d, list(sp = tr),
      repulsion = rep, family = "binomial", bayes = TRUE,
      bayes_nested_matrix_as_list = TRUE
    )$random.effects)
  }
  a <- re(FALSE)
  b <- re(TRUE)
  k <- length(a)
  # the inverse, standardized again to a mean diagonal of one
  S <- solve(a[[k]][[3]])
  expect_equal(b[[k]][[3]], S / mean(diag(S)))
})

test_that("a single repulsion = TRUE inverts the phylogenies of species only", {
  set.seed(2)
  tr <- ape::rtree(6)
  ts <- ape::rtree(4, tip.label = paste0("s", 1:4))
  d <- expand.grid(sp = tr$tip.label, site = ts$tip.label)
  d$y <- rnorm(nrow(d))
  tm <- phyr:::pglmm_parse_re(y ~ (1 | sp__@site__) + (1 | sp@site__) + (1 | sp__@site) + (1 | sp@site),
                              d)$terms
  rr <- function(r) unlist(lapply(phyr:::pglmm_re_repulsion(tm, r), function(t) t$repulsion[t$phy]))
  expect_equal(rr(TRUE), c(TRUE, FALSE, FALSE, TRUE))
  expect_equal(rr(FALSE), rep(FALSE, 4))
  re <- function(rep) {
    r <- prep_dat_pglmm(y ~ 1 + (1 | sp__@site__), d, list(sp = tr, site = ts), repulsion = rep)$random.effects
    as.matrix(r[[length(r)]][[1]])
  }
  expect_equal(re(TRUE), re(c(TRUE, FALSE)))
  expect_false(isTRUE(all.equal(re(TRUE), re(c(TRUE, TRUE)))))
  fit <- function(...) quiet(pglmm(y ~ 1 + (1 | sp__@site__), d, cov_ranef = list(sp = tr, site = ts), ...))
  expect_equal(fit(repulsion = TRUE, sparse = TRUE)$logLik, fit(repulsion = TRUE)$logLik, tolerance = 1e-4)
})

test_that("pglmm_plot_ranef() works with models fitted with the sparse code", {
  # models fitted with sparse = TRUE or method = "Laplace" (the defaults) do
  # not keep the covariance matrices of their random terms
  set.seed(1)
  phy <- ape::rcoal(6, tip.label = paste0("s", 1:6))
  ts <- ape::rcoal(4, tip.label = paste0("t", 1:4))
  d <- expand.grid(sp = phy$tip.label, site = ts$tip.label, stringsAsFactors = FALSE)
  d$y <- rnorm(nrow(d))
  d$cnt <- rpois(nrow(d), 2)
  cr <- list(sp = phy, site = ts)
  vcv_of <- function(...) {
    m <- quiet(pglmm(..., data = d, cov_ranef = cr))
    pdf(NULL)
    on.exit(grDevices::dev.off())
    lapply(pglmm_plot_ranef(x = m, show.image = FALSE, show.sim.image = FALSE)$vcv, as.matrix)
  }
  f <- y ~ 1 + (1 | sp__) + (1 | site) + (1 | sp__@site__)
  expect_equal(vcv_of(f, repulsion = c(TRUE, FALSE)),
               vcv_of(f, repulsion = c(TRUE, FALSE), sparse = FALSE))
  f <- cnt ~ 1 + (1 | sp__) + (1 | sp__@site)
  v <- vcv_of(f, family = "poisson")
  expect_named(v, c("1|sp", "1|sp__", "1|sp__@site", "1|obs"))
  expect_equal(v, vcv_of(f, family = "poisson", sparse = FALSE, method = "PQL"))
  # models without phylogenies (no cov_ranef: NULL with the sparse code, NA with the dense one)
  for (sparse in c(TRUE, FALSE)) {
    m <- quiet(pglmm(y ~ 1 + (1 | sp) + (1 | site), data = d, sparse = sparse))
    expect_named(pglmm_plot_ranef(m, show.image = FALSE)$vcv, c("1|sp", "1|site"))
  }
  # the images with the phylogenies of the species and of the sites (the latter
  # was an error: the color key was on the same side), also not ultrametric
  skip_if_not_installed("gridExtra")
  skip_if_not_installed("latticeExtra")
  pdf(NULL)
  on.exit(grDevices::dev.off())
  phy$edge.length[1] <- phy$edge.length[1] * 1.5
  m <- quiet(pglmm(y ~ 1 + (1 | sp__) + (1 | site__), data = d, cov_ranef = list(sp = phy, site = ts)))
  p <- pglmm_plot_ranef(m, show.sim.image = TRUE, add.tree.site = TRUE)
  expect_named(p$plt_sim_list, names(m$random.effects))
  expect_named(p$plt_sim_list[[1]]$legend, c("left", "top", "right"), ignore.order = TRUE)
  # (the rows and columns in the order of the tips of the dendrograms, which can
  # differ from that of tip.label; the dendrogram of the sites from the bottom)
  phy2 <- ape::rotateConstr(ts, rev(ts$tip.label))
  m <- quiet(pglmm(y ~ 1 + (1 | site__), data = d, cov_ranef = list(site = phy2)))
  p <- pglmm_plot_ranef(m, show.sim.image = TRUE, add.tree.sp = FALSE, add.tree.site = TRUE)
  shown <- labels(p$plt_sim_list[[1]]$legend$right$args$x)
  expect_equal(shown, rev(rownames(p$sim[[1]])))
})

test_that("plot_bayes() works when the posterior of a precision has a long right tail", {
  testthat::skip_on_cran()
  skip_if_no_inla()
  testthat::skip_if_not_installed("ggridges")
  # the posteriors of the precisions of 1|site and disturbance|sp__ reach about
  # 3e5; inla.tmarginal(sqrt(1 / x)) of them gave NaN and plot_bayes() failed
  m <- quiet(pglmm(pres ~ disturbance + (1 | sp__) + (1 | site) + (disturbance | sp__) + (1 | sp__@site),
                   data = oldfield$data, cov_ranef = list(sp = oldfield$phy), family = "binomial",
                   bayes = TRUE, prior = "pc.prior.auto"))
  set.seed(1)
  p <- plot_bayes(m, n_samp = 2000)
  expect_s3_class(p, "ggplot")
  sds <- p$data[p$data$effect_type == "Random Effects", ]
  expect_true(all(is.finite(sds$val) & sds$val > 0))
  # posterior medians of the standard deviations are those of INLA
  med <- tapply(sds$val, as.character(sds$var), median)[names(m$random.effects)]
  expect_equal(as.vector(med), as.vector(1 / sqrt(m$inla.model$summary.hyperpar[, "0.5quant"])), tolerance = 0.1)
})
