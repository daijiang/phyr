# pglmm(sparse = TRUE): sparse precision matrix of the phylogeny

sim_sparse_data <- function(nsp = 40, nsite = 10, ultrametric = TRUE) {
  set.seed(42)
  phy <- if (ultrametric) ape::rcoal(nsp) else ape::rtree(nsp)
  phy$tip.label <- paste0("sp", seq_len(nsp))
  d <- expand.grid(sp = phy$tip.label, site = paste0("s", seq_len(nsite)), stringsAsFactors = FALSE)
  V <- ape::vcv(phy)
  V <- V / max(V)
  d$x <- rnorm(nrow(d))
  b_phy <- as.vector(t(chol(V)) %*% rnorm(nsp)) * 2
  b_sp <- rnorm(nsp, 0, 0.7)
  b_site <- rnorm(nsite)
  i.sp <- match(d$sp, phy$tip.label)
  d$y <- 1 + 0.5 * d$x + b_phy[i.sp] + b_sp[i.sp] + b_site[match(d$site, unique(d$site))] +
    rnorm(nrow(d))
  list(d = d[sample(nrow(d), round(0.8 * nrow(d))), ], phy = phy)
}

# fits of the sparse (m2) and dense (m1) code of the same model
expect_same_fit <- function(m2, m1) {
  expect_equal(m2$logLik, m1$logLik, tolerance = 1e-6)
  expect_equal(m2$s2r, m1$s2r, tolerance = 1e-2)
  expect_equal(m2$s2n, m1$s2n, tolerance = 1e-2)
  expect_equal(m2$s2resid, m1$s2resid, tolerance = 1e-3)
  expect_equal(m2$B, m1$B, tolerance = 1e-3)
  expect_equal(m2$B.se, m1$B.se, tolerance = 1e-3)
  expect_equal(m2$AIC, m1$AIC, tolerance = 1e-6)
  expect_equal(m2$scale_factors, m1$scale_factors, tolerance = 1e-8)
}

# ranef(condVar = TRUE) of the sparse (m2) and dense (m1) fits: the same
# levels, and estimates and standard errors within tolerance
expect_same_ranef <- function(m2, m1, tolerance) {
  r1 <- ranef(m1, condVar = TRUE)
  r2 <- ranef(m2, condVar = TRUE)
  expect_identical(names(r2), names(r1))
  for (k in names(r1)) {
    lab <- setdiff(names(r1[[k]]), c("estimate", "se"))
    expect_identical(r2[[k]][lab], r1[[k]][lab])
    expect_equal(r2[[k]]$estimate, r1[[k]]$estimate, tolerance = tolerance)
    expect_equal(r2[[k]]$se, r1[[k]]$se, tolerance = tolerance)
  }
}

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

test_that("sparse and dense likelihoods are the same at the same parameters", {
  s <- sim_sparse_data()
  f <- y ~ x + (1 | sp__) + (1 | site) + (x | sp__)
  m1 <- pglmm(f, s$d, sparse = FALSE, cov_ranef = list(sp = s$phy))
  tm <- phyr:::pglmm_sparse_terms(f, s$d, list(sp = s$phy))
  pre <- phyr:::pglmm_sparse_setup(m1$X, m1$Y, tm$terms)
  for (REML in c(TRUE, FALSE)) {
    for (th in list(c(0.5, 1, 2, 0.3, 0.7), c(0, 0.4, 0, 0, 1), rep(0, 5))) {
      expect_equal(
        phyr:::pglmm_sparse_LL(th, pre, REML),
        phyr:::pglmm_gaussian_LL_calc(th, m1$X, m1$Y, m1$Zt, m1$St, list(), REML, FALSE),
        tolerance = 1e-8
      )
    }
  }
})

test_that("pglmm(sparse = TRUE) gives the same fit as the default code", {
  for (ultrametric in c(TRUE, FALSE)) {
    s <- sim_sparse_data(ultrametric = ultrametric)
    f <- y ~ x + (1 | sp__) + (1 | site)
    for (REML in c(TRUE, FALSE)) {
      m1 <- pglmm(f, s$d, sparse = FALSE, cov_ranef = list(sp = s$phy), REML = REML,
                  optimizer = "nelder-mead-nlopt", reltol = 1e-10)
      m2 <- pglmm(f, s$d, cov_ranef = list(sp = s$phy), REML = REML, sparse = TRUE, reltol = 1e-10)
      expect_same_fit(m2, m1)
    }
  }
})

test_that("methods work for models fitted with sparse = TRUE", {
  s <- sim_sparse_data()
  f <- y ~ x + (1 | sp__) + (1 | site)
  m1 <- pglmm(f, s$d, sparse = FALSE, cov_ranef = list(sp = s$phy), optimizer = "nelder-mead-nlopt", reltol = 1e-10)
  m2 <- pglmm(f, s$d, cov_ranef = list(sp = s$phy), sparse = TRUE, reltol = 1e-10)
  expect_output(print(m2), "1\\|sp__")
  expect_same_ranef(m2, m1, tolerance = 1e-2)
  expect_equal(fitted(m2), fitted(m1), tolerance = 1e-3)
  expect_equal(residuals(m2), residuals(m1), tolerance = 1e-2)
  nd <- s$d[1:10, ]
  nd$x <- 0
  expect_equal(predict(m2, nd), predict(m1, nd), tolerance = 1e-3)
  # a likelihood ratio test (the other parameters estimated again), which is at
  # most the conditional test of the dense fit (the other parameters at their
  # estimates)
  expect_identical(names(m2$ss)[2], "1|sp__")
  m0 <- pglmm(y ~ x + (1 | sp) + (1 | site), s$d, sparse = TRUE, reltol = 1e-10)
  expect_equal(pglmm_profile_LRT(m2, 2)$LR, 2 * (m2$logLik - m0$logLik), tolerance = 1e-5)
  expect_lte(pglmm_profile_LRT(m2, 2)$LR, suppressWarnings(pglmm_profile_LRT(m1, 2))$LR + 1e-6)
  expect_equal(dim(simulate(m2, nsim = 2)), c(nrow(s$d), 2L))
  # estimates of the internal nodes
  rn <- phyr:::pglmm_cond_modes_sparse(m2, nodes = TRUE)[["1|sp__"]]
  expect_equal(nrow(rn), ape::Ntip(s$phy) + s$phy$Nnode - 1)
  # new values of the random effects: same covariance matrix as the dense model
  set.seed(1)
  sim <- simulate(m2, nsim = 4000, re.form = NA)
  V <- solve(pglmm_iV(m1))
  expect_equal(dim(sim), c(nrow(s$d), 4000L))
  expect_equal(mean(apply(sim, 1, var)) / mean(diag(V)), 1, tolerance = 0.05)
  expect_gt(cor(as.vector(cov(t(sim))), as.vector(V)), 0.98)
  # inverse of the covariance matrix, from the sparse factorization: the same
  # as the dense model, and the inverse of V = s2resid (I + Z Theta Q^-1 Theta Z')
  # at the estimates of the sparse fit
  iV2 <- pglmm_iV(m2)
  expect_equal(iV2, pglmm_iV(m1), tolerance = 1e-3)
  pre <- pglmm_fit_setup(m2)
  Q <- pre$M
  Q@x <- pre$qx
  ZT <- as.matrix(pre$Z %*% Matrix::Diagonal(x = m2$sparse$theta[pre$term.of.col]))
  V2 <- as.numeric(m2$s2resid) * (diag(nrow(ZT)) + ZT %*% solve(as.matrix(Q), t(ZT)))
  expect_equal(iV2 %*% V2, diag(nrow(ZT)), tolerance = 1e-8)
  expect_equal(phyr:::pglmm_iV_diag(m2), diag(iV2), tolerance = 1e-10)
  # leave-one-out predictions (gaussian.pred = "tip_rm")
  p2 <- pglmm_predicted_values(m2, gaussian.pred = "tip_rm")$Y_hat
  expect_equal(p2, pglmm_predicted_values(m1, gaussian.pred = "tip_rm")$Y_hat, tolerance = 1e-3)
  H <- as.vector(m2$H)
  expect_equal(p2, as.vector(m2$X %*% m2$B) + H - as.vector(iV2 %*% H) / diag(iV2), tolerance = 1e-8)
})

test_that("sparse = NULL (the default) uses the sparse code whenever it supports the model", {
  s <- sim_sparse_data(nsp = 15, nsite = 5)
  q <- function(...) suppressWarnings(suppressMessages(pglmm(...)))
  expect_false(is.null(q(y ~ x + (1 | sp__) + (1 | site), s$d, cov_ranef = list(sp = s$phy))$sparse))
  expect_false(is.null(q(y ~ x + (1 | sp__) + (x | sp), s$d, cov_ranef = list(sp = s$phy))$sparse))
  # covariance matrices: their (dense) inverse; random.effects lists too
  V <- ape::vcv(s$phy)
  expect_false(is.null(q(y ~ x + (1 | sp__), s$d, cov_ranef = list(sp = V))$sparse))
  re <- list(list(1, sp = factor(s$d$sp), covar = diag(length(unique(s$d$sp)))))
  expect_false(is.null(q(y ~ x, s$d, random.effects = re)$sparse))
  # TRUE and FALSE are used as given (TRUE stops for what the sparse code does
  # not support, see below); other values are errors
  expect_null(q(y ~ x + (1 | sp__) + (1 | site), s$d, cov_ranef = list(sp = s$phy), sparse = FALSE)$sparse)
  expect_false(is.null(q(y ~ x + (1 | sp__), s$d, cov_ranef = list(sp = s$phy), sparse = TRUE)$sparse))
  expect_error(q(y ~ x + (1 | sp__), s$d, cov_ranef = list(sp = s$phy), sparse = NA), "TRUE, FALSE or NULL")
  expect_error(q(y ~ x + (1 | sp__), s$d, cov_ranef = list(sp = s$phy), sparse = "yes"), "TRUE, FALSE or NULL")
  expect_true(phyr:::pglmm_sparse_default(y ~ x + (1 | sp), NULL, bayes = TRUE))
  expect_true(phyr:::pglmm_sparse_default(y ~ x + (1 | sp), NULL, bayes = FALSE))
  # nested terms of slopes with bayes = TRUE: the dense code (the sparse code
  # stopped with "Nested random term for slope is not allowed yet")
  expect_false(phyr:::pglmm_sparse_default(y ~ x + (1 | sp__) + (x | sp__@site), NULL, bayes = TRUE))
  expect_true(phyr:::pglmm_sparse_default(y ~ x + (1 | sp__) + (1 | sp__@site), NULL, bayes = TRUE))
  expect_error(pglmm(y ~ x + (1 | sp__) + (x | sp__@site), s$d, cov_ranef = list(sp = s$phy)),
               "only available with bayes = TRUE")
})

test_that("sparse = TRUE stops for what it does not support", {
  s <- sim_sparse_data(nsp = 15, nsite = 5)
  # one value of repulsion for each phylogenetic variable of nested terms
  expect_error(
    pglmm(y ~ x + (1 | sp__) + (1 | sp__@site), s$d, cov_ranef = list(sp = s$phy), sparse = TRUE,
          repulsion = c(TRUE, FALSE)),
    "repulsion should have one value, or one value per phylogenetic variable"
  )
  expect_error(
    pglmm(y ~ x + (1 | sp__) + (x | sp__@site), s$d, cov_ranef = list(sp = s$phy), sparse = TRUE),
    "slope"
  )
  # extra tips are dropped with a warning; rows with NA are dropped
  d <- s$d[s$d$sp != "sp1", ]
  d$y[3] <- NA
  d$x[5] <- NA
  expect_warning(
    m <- pglmm(y ~ x + (1 | sp__), d, cov_ranef = list(sp = s$phy), sparse = TRUE),
    "Drop species"
  )
  expect_equal(nrow(m$X), nrow(d) - 2)
})

# nested terms: phylogenies of species and sites, unbalanced data (not all
# species at all sites), some combinations observed twice, rows not sorted
sim_nested_data <- function(nsp = 20, nsite = 6, ultrametric = TRUE) {
  set.seed(7)
  phy <- if (ultrametric) ape::rcoal(nsp) else ape::rtree(nsp)
  phy$tip.label <- paste0("sp", seq_len(nsp))
  phy_site <- if (ultrametric) ape::rcoal(nsite) else ape::rtree(nsite)
  phy_site$tip.label <- paste0("s", seq_len(nsite))
  d <- expand.grid(sp = phy$tip.label, site = phy_site$tip.label, stringsAsFactors = FALSE)
  V <- ape::vcv(phy)
  V <- V / max(V)
  d$x <- rnorm(nrow(d))
  i.sp <- match(d$sp, phy$tip.label)
  b_phy <- as.vector(t(chol(V)) %*% rnorm(nsp))
  b_site <- rnorm(nsite)
  b_nested <- as.vector(t(chol(V)) %*% matrix(rnorm(nsp * nsite), nsp)) # sp__@site
  d$y <- 1 + 0.5 * d$x + b_phy[i.sp] + b_site[match(d$site, phy_site$tip.label)] + b_nested +
    rnorm(nrow(d))
  d <- d[sample(nrow(d), round(0.8 * nrow(d))), ]
  d2 <- d[1:8, ]
  d2$y <- d2$y + rnorm(8)
  d <- rbind(d, d2)
  rownames(d) <- NULL
  list(d = d[sample(nrow(d)), ], phy = phy, phy_site = phy_site)
}

test_that("sparse and dense likelihoods are the same for nested terms", {
  for (ultrametric in c(TRUE, FALSE)) {
    s <- sim_nested_data(ultrametric = ultrametric)
    cr <- list(sp = s$phy, site = s$phy_site)
    fs <- list(
      y ~ x + (1 | sp__) + (1 | site) + (1 | sp__@site),
      y ~ x + (1 | sp@site__) + (1 | sp__) + (1 | site__) + (1 | sp@site),
      y ~ x + (1 | sp__) + (1 | site__) + (1 | sp__@site__),
      y ~ x + (1 | sp__@site)
    )
    for (f in fs) {
      pd <- prep_dat_pglmm(f, s$d, cr)
      dm <- get_design_matrix(pd$formula, s$d, pd$random.effects)
      tm <- phyr:::pglmm_sparse_terms(f, s$d, cr)
      # parameters: non-nested terms, then nested terms
      expect_identical(
        names(tm$terms),
        names(pd$random.effects)[order(lengths(pd$random.effects) != 3)]
      )
      pre <- phyr:::pglmm_sparse_setup(dm$X, dm$Y, tm$terms)
      nt <- length(tm$terms)
      set.seed(1)
      for (REML in c(TRUE, FALSE)) {
        for (th in list(runif(nt, 0.2, 2), c(0, runif(nt - 1)), c(runif(nt - 1), 0), rep(0, nt))) {
          expect_equal(
            phyr:::pglmm_sparse_LL(th, pre, REML),
            phyr:::pglmm_gaussian_LL_calc(th, dm$X, dm$Y, dm$Zt, dm$St, dm$nested, REML, FALSE),
            tolerance = 1e-8
          )
        }
      }
    }
  }
})

test_that("pglmm(sparse = TRUE) gives the same fit as the default code for nested terms", {
  s <- sim_nested_data(ultrametric = FALSE)
  cr <- list(sp = s$phy, site = s$phy_site)
  fs <- list(
    y ~ x + (1 | sp__) + (1 | site) + (1 | sp__@site),
    y ~ x + (1 | sp@site__) + (1 | sp__) + (1 | site__) + (1 | sp@site),
    y ~ x + (1 | sp__) + (1 | site__) + (1 | sp__@site__)
  )
  for (f in fs) {
    for (REML in c(TRUE, FALSE)) {
      m2 <- pglmm(f, s$d, cov_ranef = cr, REML = REML, sparse = TRUE, reltol = 1e-10)
      # the optimizers of the default code can stop short on these data (for the
      # first formula with REML, which one does depends on the platform), so the
      # sparse fit must be at least as good as the default code from its own
      # starting values ...
      m0 <- pglmm(f, s$d, sparse = FALSE, cov_ranef = cr, REML = REML, optimizer = "subplex", reltol = 1e-10,
                  maxit = 5000)
      expect_gte(m2$logLik, m0$logLik - 1e-6)
      # ... and the default code started at the sparse estimates must stay there
      m1 <- pglmm(f, s$d, sparse = FALSE, cov_ranef = cr, REML = REML, optimizer = "subplex", reltol = 1e-10,
                  maxit = 5000, s2.init = m2$ss^2)
      expect_same_fit(m2, m1)
      expect_identical(names(m2$ss), names(m1$ss))
      expect_identical(names(m2$random.effects), names(m1$random.effects))
    }
  }
})

test_that("methods work for models with nested terms fitted with sparse = TRUE", {
  s <- sim_nested_data()
  cr <- list(sp = s$phy, site = s$phy_site)
  f <- y ~ x + (1 | sp__@site) + (1 | sp__) + (1 | site__) + (1 | sp@site)
  m1 <- pglmm(f, s$d, sparse = FALSE, cov_ranef = cr, optimizer = "nelder-mead-nlopt", reltol = 1e-10)
  m2 <- pglmm(f, s$d, cov_ranef = cr, sparse = TRUE, reltol = 1e-10)
  expect_output(print(m2), "1\\|sp__@site")
  expect_identical(rownames(VarCorr(m2)), rownames(VarCorr(m1)))
  expect_same_ranef(m2, m1, tolerance = 1e-2)
  # one row per combination in the data
  expect_equal(nrow(ranef(m2)[["1|sp__@site"]]), nrow(unique(s$d[c("sp", "site")])))
  expect_equal(fitted(m2), fitted(m1), tolerance = 1e-3)
  expect_equal(residuals(m2), residuals(m1), tolerance = 1e-2)
  expect_equal(predict(m2), predict(m1), tolerance = 1e-3)
  nd <- s$d[1:10, ]
  nd$x <- 0
  expect_equal(predict(m2, nd), predict(m1, nd), tolerance = 1e-3)
  # a combination of species and site that is not in the data
  sp.new <- setdiff(s$phy$tip.label, s$d$sp[s$d$site == "s1"])[1]
  nd2 <- data.frame(sp = sp.new, site = "s1", x = 0)
  expect_error(predict(m2, nd2), "not in the data")
  expect_equal(predict(m2, nd2, allow.new.levels = TRUE),
               predict(m1, nd2, allow.new.levels = TRUE), tolerance = 1e-3)
  # profile likelihood ratio test of the nested terms (last in ss)
  i.nested <- length(m2$s2r) + seq_along(m2$s2n)
  lr <- pglmm_profile_LRT(m2, i.nested[1])$LR
  expect_gte(lr, 0)
  expect_lte(lr, suppressWarnings(pglmm_profile_LRT(m1, i.nested[1]))$LR + 1e-6)
})

test_that("sparse and dense likelihoods are the same for nested terms with repulsion", {
  s <- sim_nested_data(ultrametric = FALSE)
  cr <- list(sp = s$phy, site = s$phy_site)
  cases <- list(
    list(y ~ x + (1 | sp__) + (1 | site) + (1 | sp__@site), TRUE),
    list(y ~ x + (1 | sp__) + (1 | site__) + (1 | sp@site__), TRUE),
    list(y ~ x + (1 | sp__) + (1 | site__) + (1 | sp__@site__), c(TRUE, FALSE)),
    list(y ~ x + (1 | sp__) + (1 | site__) + (1 | sp__@site__), c(FALSE, TRUE)),
    list(y ~ x + (1 | sp__) + (1 | site__) + (1 | sp__@site__), TRUE),
    # one value for each phylogenetic variable of the nested terms, in order
    list(y ~ x + (1 | sp__@site) + (1 | sp) + (1 | sp@site__) + (1 | sp__@site__), c(TRUE, FALSE, TRUE, FALSE))
  )
  for (std in c("diag", "det", "none")) {
    for (cs in cases) {
      pd <- prep_dat_pglmm(cs[[1]], s$d, cr, repulsion = cs[[2]], standardize_cov = std)
      dm <- get_design_matrix(pd$formula, s$d, pd$random.effects)
      tm <- phyr:::pglmm_sparse_terms(cs[[1]], s$d, cr, std, repulsion = cs[[2]])
      pre <- phyr:::pglmm_sparse_setup(dm$X, dm$Y, tm$terms)
      nt <- length(tm$terms)
      expect_equal(
        unname(vapply(tm$terms, function(z) z$mean.diag, 1)[tm$formula.order]),
        unname(phyr:::compute_scale_factors(pd$random.effects)),
        tolerance = 1e-8
      )
      set.seed(2)
      for (REML in c(TRUE, FALSE)) {
        for (th in list(runif(nt, 0.2, 2), c(0, runif(nt - 1)), c(runif(nt - 1), 0), rep(0, nt))) {
          expect_equal(
            phyr:::pglmm_sparse_LL(th, pre, REML),
            phyr:::pglmm_gaussian_LL_calc(th, dm$X, dm$Y, dm$Zt, dm$St, dm$nested, REML, FALSE),
            tolerance = 1e-8
          )
        }
      }
    }
  }
})

test_that("pglmm(sparse = TRUE) with repulsion gives the same fit and methods as the default code", {
  s <- sim_nested_data()
  cr <- list(sp = s$phy, site = s$phy_site)
  cases <- list(
    list(y ~ x + (1 | sp__) + (1 | site) + (1 | sp__@site), TRUE),
    list(y ~ x + (1 | sp__) + (1 | site__) + (1 | sp__@site__), c(TRUE, FALSE))
  )
  for (cs in cases) {
    m1 <- pglmm(cs[[1]], s$d, sparse = FALSE, cov_ranef = cr, repulsion = cs[[2]], optimizer = "subplex",
                reltol = 1e-10, maxit = 5000)
    m2 <- pglmm(cs[[1]], s$d, cov_ranef = cr, repulsion = cs[[2]], sparse = TRUE, reltol = 1e-10)
    expect_same_fit(m2, m1)
    expect_same_ranef(m2, m1, tolerance = 1e-2)
    expect_equal(fitted(m2), fitted(m1), tolerance = 1e-3)
    expect_equal(residuals(m2), residuals(m1), tolerance = 1e-2)
    nd <- s$d[1:10, ]
    nd$x <- 0
    expect_equal(predict(m2, nd), predict(m1, nd), tolerance = 1e-3)
  }
})

test_that("the default optimizer of sparse = TRUE avoids a known poor optimum", {
  # data where Nelder-Mead (the previous default) stopped 0.21 log-likelihood
  # units below the optimum found by the default code
  set.seed(4)
  phy <- ape::rtree(25)
  phy$tip.label <- paste0("sp", 1:25)
  phs <- ape::rtree(8)
  phs$tip.label <- paste0("s", 1:8)
  d <- expand.grid(sp = phy$tip.label, site = phs$tip.label, stringsAsFactors = FALSE)
  d$x <- rnorm(nrow(d))
  V <- ape::vcv(phy)
  V <- V / max(V)
  b_phy <- as.vector(t(chol(V)) %*% rnorm(25))
  b_site <- rnorm(8)
  e_nest <- as.vector(t(chol(V)) %*% matrix(rnorm(25 * 8), 25)) * 0.7
  d$y <- 1 + 0.5 * d$x + b_phy[match(d$sp, phy$tip.label)] + b_site[match(d$site, phs$tip.label)] +
    e_nest + rnorm(nrow(d))
  d <- d[sort(sample(nrow(d), round(0.7 * nrow(d)))), ]
  f <- y ~ x + (1 | sp__) + (1 | site__) + (1 | sp__@site__) + (1 | sp@site__)
  cr <- list(sp = phy, site = phs)
  # the reference is the best of two careful dense fits: one optimizer alone
  # can stop at the poor optimum with some BLAS (subplex did on macOS CI)
  ref <- max(vapply(c("subplex", "bobyqa"), function(o) {
    pglmm(f, d, sparse = FALSE, cov_ranef = cr, standardize_cov = FALSE, optimizer = o, reltol = 1e-10,
          maxit = 5000)$logLik
  }, numeric(1)))
  m2 <- pglmm(f, d, cov_ranef = cr, standardize_cov = FALSE, sparse = TRUE)
  expect_gte(m2$logLik, ref - 1e-4)
  # the other optimizers can be chosen
  for (o in c("nelder-mead-nlopt", "bobyqa")) {
    expect_true(is.finite(pglmm(f, d, cov_ranef = cr, sparse = TRUE, optimizer = o)$logLik))
  }
})

# binomial and poisson models
sim_glmm_data <- function(nsp = 18, nsite = 6) {
  set.seed(11)
  phy <- ape::rtree(nsp)
  phy$tip.label <- paste0("sp", seq_len(nsp))
  phy_site <- ape::rcoal(nsite)
  phy_site$tip.label <- paste0("s", seq_len(nsite))
  d <- expand.grid(sp = phy$tip.label, site = phy_site$tip.label, stringsAsFactors = FALSE)
  d$x <- rnorm(nrow(d))
  V <- ape::vcv(phy)
  V <- V / max(V)
  i.sp <- match(d$sp, phy$tip.label)
  eta <- -0.2 + 0.6 * d$x + as.vector(t(chol(V)) %*% rnorm(nsp))[i.sp] +
    rnorm(nsite)[match(d$site, phy_site$tip.label)] + rnorm(nrow(d), 0, 0.4)
  d$pa <- rbinom(nrow(d), 1, plogis(eta))
  d$succ <- rbinom(nrow(d), 4, plogis(eta))
  d$fail <- 4 - d$succ
  d$cnt <- rpois(nrow(d), exp(eta))
  d <- d[sample(nrow(d), round(0.85 * nrow(d))), ]
  rownames(d) <- NULL
  list(d = d, phy = phy, phy_site = phy_site)
}

test_that("sparse and dense PQL likelihoods are the same for binomial and poisson models", {
  s <- sim_glmm_data()
  cr <- list(sp = s$phy, site = s$phy_site)
  cases <- list(
    list("x + (1 | sp__) + (1 | site) + (x | sp__)", FALSE),
    list("x + (1 | sp__) + (1 | site__) + (1 | sp__@site)", FALSE),
    list("x + (1 | sp__) + (1 | site__) + (1 | sp__@site__)", c(TRUE, FALSE))
  )
  resp <- list(c("pa", "binomial"), c("cbind(succ, fail)", "binomial"), c("cnt", "poisson"))
  set.seed(3)
  for (rp in resp) {
    for (cs in cases) {
      f <- as.formula(paste(rp[1], "~", cs[[1]]))
      pd <- suppressMessages(prep_dat_pglmm(f, s$d, cr, repulsion = cs[[2]], family = rp[2]))
      dm <- get_design_matrix(pd$formula, s$d, pd$random.effects)
      has.obs <- "1|obs" %in% names(pd$random.effects)
      expect_equal(has.obs, rp[1] != "pa")
      tm <- phyr:::pglmm_sparse_terms(f, s$d, cr, repulsion = cs[[2]])
      pre <- phyr:::pglmm_sparse_setup(dm$X, NULL, tm$terms, weights = TRUE)
      q <- length(tm$terms) + has.obs
      n <- nrow(dm$X)
      for (REML in c(TRUE, FALSE)) {
        for (th in list(runif(q, 0.2, 2), c(0, runif(q - 1)), c(runif(q - 1), 0))) {
          mu <- if (rp[2] == "binomial") plogis(rnorm(n)) else exp(rnorm(n))
          H <- rnorm(n)
          w <- if (rp[2] == "binomial") dm$size * mu * (1 - mu) else mu
          expect_equal(
            phyr:::pglmm_sparse_glmm_LL(th, pre, w, cbind(dm$X, H), REML, has.obs),
            phyr:::pglmm_LL_cpp(th, matrix(H), dm$X, dm$Zt, dm$St, matrix(mu), dm$nested, REML,
                                FALSE, rp[2], dm$size),
            tolerance = 1e-8
          )
        }
      }
    }
  }
})

test_that("pglmm(sparse = TRUE) gives the same fit and methods as the default code for binomial and poisson models", {
  s <- sim_glmm_data()
  cr <- list(sp = s$phy, site = s$phy_site)
  cases <- list(
    list(pa ~ x + (1 | sp__) + (1 | site), "binomial", TRUE, NA),
    list(cbind(succ, fail) ~ x + (1 | sp__) + (1 | site__), "binomial", FALSE, "1\\|obs"),
    list(cnt ~ x + (1 | sp__) + (1 | site) + (1 | sp__@site), "poisson", TRUE, "1\\|obs")
  )
  for (cs in cases) {
    # tight tolerances, so that both reach the fixed point of the PQL iterations
    m1 <- suppressMessages(pglmm(cs[[1]], s$d, sparse = FALSE, family = cs[[2]], cov_ranef = cr, REML = cs[[3]],
                                 optimizer = "subplex", reltol = 1e-12, maxit = 5000, tol.pql = 1e-8,
                                 method = "PQL"))
    # the same (derivative-free) optimizer, so that the comparison is of the
    # algebra, not of where two optimizers stop on a flat likelihood
    expect_message(
      m2 <- pglmm(cs[[1]], s$d, family = cs[[2]], cov_ranef = cr, REML = cs[[3]], sparse = TRUE,
                  optimizer = "subplex", reltol = 1e-12, maxit = 5000, tol.pql = 1e-8, method = "PQL"),
      cs[[4]]
    )
    # the default optimizer (nlminb() with analytic gradients) reaches the
    # same fit; the likelihood of the second case is so flat that the
    # parameters differ more
    m3 <- suppressMessages(pglmm(cs[[1]], s$d, family = cs[[2]], cov_ranef = cr, REML = cs[[3]],
                                 sparse = TRUE, reltol = 1e-12, tol.pql = 1e-8, method = "PQL"))
    expect_equal(m3$logLik, m1$logLik, tolerance = 1e-5)
    expect_equal(m3$B, m1$B, tolerance = 1e-4)
    expect_equal(m3$ss^2, m1$ss^2, tolerance = 1e-2)
    # on Windows, the two PQL fits differ by about 1e-5 (relative) in B and
    # 1e-4 in the conditional modes: where subplex stops on a flat likelihood
    expect_equal(m2$B, m1$B, tolerance = 1e-4)
    expect_equal(m2$B.se, m1$B.se, tolerance = 1e-5)
    expect_equal(m2$ss^2, m1$ss^2, tolerance = 1e-4)
    expect_equal(m2$logLik, m1$logLik, tolerance = 1e-5)
    expect_equal(m2$AIC, m1$AIC, tolerance = 1e-5)
    expect_equal(m2$scale_factors, m1$scale_factors, tolerance = 1e-8)
    expect_identical(names(m2$ss), names(m1$ss))
    expect_identical(names(m2$s2r), names(m1$s2r))
    expect_identical(names(m2$s2n), names(m1$s2n))
    expect_identical(names(m2$random.effects), names(m1$random.effects))
    expect_equal(fitted(m2), fitted(m1), tolerance = 1e-5)
    expect_equal(residuals(m2), residuals(m1), tolerance = 1e-5)
    expect_equal(predict(m2), predict(m1), tolerance = 1e-5)
    nd <- s$d[1:10, ]
    nd$x <- 0
    expect_equal(predict(m2, nd, type = "response"), predict(m1, nd, type = "response"), tolerance = 1e-5)
    expect_same_ranef(m2, m1, tolerance = 5e-4)
    expect_equal(suppressWarnings(pglmm_profile_LRT(m2, 2))$LR,
                 suppressWarnings(pglmm_profile_LRT(m1, 2))$LR, tolerance = 1e-4)
    expect_output(print(m2), "1\\|sp__")
    expect_equal(dim(simulate(m2, nsim = 2)), c(nrow(s$d), 2L))
    # inverse of the covariance matrix of the working response
    expect_equal(pglmm_iV(m2), pglmm_iV(m1), tolerance = 1e-4)
  }
})

test_that("covariance matrices in cov_ranef give the same fits as the dense code and as phylogenies", {
  s <- sim_sparse_data(nsp = 25, nsite = 6)
  V <- ape::vcv(s$phy)
  f <- y ~ x + (1 | sp__) + (1 | site) + (1 | sp__@site)
  q <- function(...) suppressWarnings(suppressMessages(pglmm(...)))
  for (reml in c(TRUE, FALSE)) {
    ms <- q(f, s$d, cov_ranef = list(sp = V), REML = reml)
    md <- q(f, s$d, cov_ranef = list(sp = V), REML = reml, sparse = FALSE)
    mp <- q(f, s$d, cov_ranef = list(sp = s$phy), REML = reml)
    expect_false(is.null(ms$sparse))
    expect_equal(ms$logLik, md$logLik, tolerance = 1e-6)
    expect_equal(ms$B, md$B, tolerance = 1e-4)
    expect_equal(ms$logLik, mp$logLik, tolerance = 1e-8)
    expect_equal(ms$ss, mp$ss, tolerance = 1e-5)
    expect_equal(ranef(ms), ranef(mp), tolerance = 1e-5)
    expect_equal(predict(ms, newdata = s$d[1:5, ]), predict(mp, newdata = s$d[1:5, ]), tolerance = 1e-6)
  }
  # binomial with PQL: the same model as the dense code
  d <- s$d
  d$pa <- as.numeric(d$y > median(d$y))
  fb <- pa ~ x + (1 | sp__) + (1 | site)
  ps <- q(fb, d, "binomial", cov_ranef = list(sp = V), method = "PQL")
  pp <- q(fb, d, "binomial", cov_ranef = list(sp = s$phy), method = "PQL")
  expect_false(is.null(ps$sparse))
  expect_equal(ps$logLik, pp$logLik, tolerance = 1e-6)
  # a matrix that is not positive definite (two species with the same rows)
  V2 <- V
  V2[, 2] <- V2[, 1]
  V2[2, ] <- V2[1, ]
  expect_error(q(y ~ x + (1 | sp__), s$d, cov_ranef = list(sp = V2)), "not positive definite")
  expect_error(q(y ~ x + (1 | sp__), s$d, cov_ranef = list(sp = V2), sparse = FALSE), "not positive definite")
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

test_that("covariance matrices of phylogenies use their sparse precision matrix, with a message", {
  s <- sim_sparse_data(nsp = 25, nsite = 6)
  V <- ape::vcv(s$phy)
  f <- y ~ x + (1 | sp__) + (1 | site) + (1 | sp__@site)
  q <- function(...) suppressWarnings(suppressMessages(pglmm(...)))
  ms <- q(f, s$d, cov_ranef = list(sp = V))
  mp <- q(f, s$d, cov_ranef = list(sp = s$phy))
  # the internal nodes are levels of the phylogenetic term
  expect_gt(ncol(ms$sparse$pre$Z), nlevels(factor(s$d$sp)) * 2 + 6)
  expect_equal(ncol(ms$sparse$pre$Z), ncol(mp$sparse$pre$Z))
  expect_equal(ms$logLik, mp$logLik, tolerance = 1e-10)
  expect_equal(ranef(ms), ranef(mp), tolerance = 1e-6)
  # a matrix that is not that of a phylogeny: its inverse (no internal nodes)
  xy <- matrix(runif(50), 25)
  Vsp <- exp(-as.matrix(dist(xy)) / 0.3)
  dimnames(Vsp) <- dimnames(V)
  mx <- q(f, s$d, cov_ranef = list(sp = Vsp))
  expect_equal(ncol(mx$sparse$pre$Z), 2 * 25 + 6 + 25 * 6)
  expect_equal(mx$logLik, q(f, s$d, cov_ranef = list(sp = Vsp), sparse = FALSE)$logLik, tolerance = 1e-6)
  # the messages, once per session each
  withr_state <- phyr:::.phyr_state
  rm(list = intersect(c("matrix.tree.hint.shown", "matrix.dense.hint.shown"), ls(withr_state)),
     envir = withr_state)
  op <- options(phyr.matrix.hint = TRUE)
  on.exit(options(op), add = TRUE)
  fit <- function(cv) suppressWarnings(pglmm(y ~ x + (1 | sp__), s$d, cov_ranef = list(sp = cv)))
  expect_message(fit(V), "is that of a phylogeny")
  expect_no_message(fit(V))
  expect_message(fit(Vsp), "not that of a phylogeny")
  expect_no_message(fit(s$phy))
})

# ---- gradients of the sparse code ----

# Selected inverse of sparse factorizations, and the analytic gradients of the
# likelihoods of models fitted with sparse = TRUE and method = "Laplace"

set.seed(11)

nsp <- 25

nsite <- 5

phy_g <- ape::rcoal(nsp, tip.label = paste0("sp", 1:nsp))

phys_g <- ape::rcoal(nsite, tip.label = paste0("site", 1:nsite))

dg <- expand.grid(sp = phy_g$tip.label, site = phys_g$tip.label, stringsAsFactors = FALSE)

dg <- dg[sample(nrow(dg), 100), ]

rownames(dg) <- NULL

dg$x <- rnorm(nrow(dg))
eta_g <- 0.3 + 0.5 * dg$x + rnorm(nsp)[match(dg$sp, phy_g$tip.label)] + rnorm(nrow(dg), sd = 0.3)

dg$y <- eta_g + rnorm(nrow(dg))
dg$cnt <- rpois(nrow(dg), exp(eta_g))
dg$nb <- rnbinom(nrow(dg), mu = exp(eta_g), size = 2)
dg$succ <- rbinom(nrow(dg), 5, plogis(eta_g))
dg$fail <- 5 - dg$succ
dg$ga <- rgamma(nrow(dg), shape = 3, rate = 3 / exp(eta_g))
crg <- list(sp = phy_g, site = phys_g)

Xg <- model.matrix(~x, dg)

# central finite differences
num_grad <- function(f, x, h = 1e-6) {
  vapply(seq_along(x), function(i) {
    e <- replace(numeric(length(x)), i, h)
    (f(x + e) - f(x - e)) / (2 * h)
  }, 1)
}

rel_err <- function(a, b) max(abs(a - b)) / max(abs(b))

test_that("the selected inverse gives the entries of the inverse on the pattern of the matrix", {
  A <- Matrix::rsparsematrix(150, 150, 0.02)
  A <- Matrix::forceSymmetric(Matrix::crossprod(A) + Matrix::Diagonal(150))
  T <- as(as(Matrix::triu(as(A, "generalMatrix")), "generalMatrix"), "TsparseMatrix")
  Ai <- solve(as.matrix(A))
  # simplicial LL', LDL', and supernodal factorizations
  for (a in list(c(FALSE, FALSE), c(TRUE, FALSE), c(FALSE, TRUE))) {
    L <- Matrix::Cholesky(A, perm = TRUE, LDL = a[1], super = a[2])
    z <- phyr:::pglmm_sparse_inv_at(L, T@i, T@j)
    expect_lt(max(abs(z - Ai[cbind(T@i + 1, T@j + 1)])), 1e-12)
  }
  # LDL' factorization of the indefinite matrix of a model with repulsion
  tm <- suppressWarnings(phyr:::pglmm_sparse_terms(y ~ 1 + (1 | sp__) + (1 | sp__@site__), dg, crg,
                                                   repulsion = TRUE))
  pre <- phyr:::pglmm_sparse_setup(Xg, dg$y, tm$terms)
  expect_true(pre$ldl)
  M <- pre$M
  M@x <- pre$qx + 0.7^2 * pre$ax
  L <- Matrix::update(pre$L, M)
  Ki <- solve(as.matrix(M))
  z <- phyr:::pglmm_sparse_inv_at(L, pre$mi, pre$mj)
  expect_lt(max(abs(z - Ki[cbind(pre$mi + 1, pre$mj + 1)])) / max(abs(Ki)), 1e-10)
})

test_that("the gradients of the sparse gaussian and PQL likelihoods are correct", {
  for (rep in c(FALSE, TRUE)) {
    f <- y ~ x + (1 | sp__) + (x | sp__) + (1 | site) + (1 | sp__@site)
    tm <- suppressWarnings(phyr:::pglmm_sparse_terms(f, dg, crg, repulsion = rep))
    nt <- length(tm$terms)
    th <- seq(0.4, 1.2, length.out = nt)
    pre <- phyr:::pglmm_sparse_setup(Xg, dg$y, tm$terms)
    for (REML in c(TRUE, FALSE)) {
      ev <- phyr:::pglmm_sparse_eval(th, pre)
      g <- phyr:::pglmm_sparse_LL_grad(th, pre, ev, REML)
      expect_lt(rel_err(g, num_grad(function(t) phyr:::pglmm_sparse_LL(t, pre, REML), th)), 1e-6)
    }
    # PQL variance step, with 1|obs (gradient over its variance)
    prew <- phyr:::pglmm_sparse_setup(Xg, NULL, tm$terms, weights = TRUE)
    w <- runif(nrow(dg), 0.5, 3)
    XH <- cbind(Xg, rnorm(nrow(dg)))
    for (REML in c(TRUE, FALSE)) {
      ev <- phyr:::pglmm_sparse_weval(c(th, sqrt(0.3)), prew, w, XH, TRUE, full = TRUE)
      g <- phyr:::pglmm_sparse_glmm_LL_grad(ev, prew, XH, REML, TRUE)
      fun <- function(x) phyr:::pglmm_sparse_glmm_LL(c(x[seq_len(nt)], sqrt(x[nt + 1])), prew, w, XH, REML, TRUE)
      expect_lt(rel_err(g, num_grad(fun, c(th, 0.3))), 1e-6)
    }
  }
})

test_that("the gradient of the Laplace approximation is correct", {
  cases <- list(
    list(cbind(succ, fail) ~ x + (1 | sp__) + (1 | sp__@site), "binomial"),
    list(cnt ~ x + (1 | sp__) + (1 | sp@site__), "poisson"),
    list(nb ~ x + (1 | sp__) + (1 | site), "nbinomial"),
    list(ga ~ x + (1 | sp__) + (1 | site), "Gamma")
  )
  for (cs in cases) {
    fam <- cs[[2]]
    dd <- suppressMessages(phyr:::pglmm_glmm_data(cs[[1]], dg, fam, TRUE))
    tm <- suppressWarnings(phyr:::pglmm_sparse_terms(cs[[1]], dd$data, crg))
    pre <- phyr:::pglmm_sparse_setup(dd$X, NULL, tm$terms, weights = TRUE)
    lp <- phyr:::pglmm_laplace_prep(pre, dd$X, dd$Y, dd$size, fam, dd$has.obs)
    nt <- length(tm$terms)
    th <- seq(0.4, 1.1, length.out = nt)
    # dispersion (with its analytic derivative)
    phi <- switch(fam, nbinomial = 0.4, Gamma = 0.3, NULL)
    st <- new.env()
    st$beta0 <- st$beta <- c(0.2, 0.4)
    st$v <- rep(0, pre$q)
    st$o <- rep(0, nrow(dd$X))
    for (mode in c("REML", "ML1", "ML2")) {
      REML <- mode == "REML"
      fit.beta <- mode != "ML2"
      # (fixed effects for ML2), standard deviations of terms, variance of 1|obs,
      # dispersion
      x0 <- c(if (!fit.beta) c(0.2, 0.4), th, if (dd$has.obs) 0.2, phi)
      io <- length(x0) - length(phi) # position of the variance of 1|obs
      to_par <- function(x) {
        if (dd$has.obs) x[io] <- sqrt(x[io])
        x
      }
      keep <- new.env()
      phyr:::pglmm_laplace_ll(to_par(x0), lp, st, REML, fit.beta, keep = keep)
      gr <- phyr:::pglmm_laplace_grad(keep$md, keep$ss, lp, REML, fit.beta, phi = keep$phi)
      gn <- num_grad(function(x) phyr:::pglmm_laplace_ll(to_par(x), lp, st, REML, fit.beta), x0, 1e-5)
      expect_lt(rel_err(c(gr$beta, gr$theta, gr$s2, gr$phi), gn), 1e-5)
    }
  }
})

test_that("the log densities of the families are those of dnbinom() and dgamma()", {
  eta <- rnorm(200, 1, 0.8)
  y <- rnbinom(200, mu = exp(eta), size = 2)
  fl <- phyr:::pglmm_family_spec("nbinomial")$laplace(y, 1)
  m <- exp(eta)
  for (phi in c(0, 1e-4, 0.5, 3)) {
    ref <- if (phi == 0) sum(dpois(y, m, log = TRUE)) else sum(dnbinom(y, size = 1 / phi, mu = m, log = TRUE))
    expect_equal(fl$fam(eta, phi)$logp + fl$const, ref, tolerance = 1e-10)
  }
  # near the poisson model, the exact sum (dnbinom() approximates it for very
  # large theta, with errors of about 1e-8 per observation)
  phi <- 1e-10
  l <- log1p(phi * m)
  ref <- sum(vapply(y, function(k) sum(log1p((seq_len(k) - 1) * phi)), 1) - lgamma(y + 1) +
               y * (eta - l) - l / phi)
  expect_equal(fl$fam(eta, phi)$logp + fl$const, ref, tolerance = 1e-12)
  # the derivative in phi at the poisson model
  expect_equal(fl$dphi(eta, 0)$lphi, 0.5 * sum((y - m)^2 - y))
  yg <- rgamma(200, shape = 2, rate = 2 / exp(eta))
  fg <- phyr:::pglmm_family_spec("Gamma")$laplace(yg, 1)
  for (phi in c(0.01, 0.5, 4)) {
    expect_equal(fg$fam(eta, phi)$logp + fg$const,
                 sum(dgamma(yg, shape = 1 / phi, rate = 1 / (phi * exp(eta)), log = TRUE)), tolerance = 1e-10)
  }
})

test_that("ranef(condVar = TRUE) from the selected inverse equals the one from solves", {
  fits <- list(
    suppressWarnings(pglmm(y ~ x + (1 | sp__) + (1 | site) + (1 | sp__@site), dg, cov_ranef = crg,
                           sparse = TRUE)),
    suppressWarnings(suppressMessages(pglmm(cnt ~ x + (1 | sp__) + (1 | site), dg, family = "poisson",
                                            cov_ranef = crg, method = "Laplace")))
  )
  for (m in fits) {
    r1 <- ranef(m, condVar = TRUE)
    m0 <- m
    m0$sparse$pre$ia <- NULL # as models fitted by earlier versions: solves
    r0 <- ranef(m0, condVar = TRUE)
    for (k in names(r1)) expect_equal(r1[[k]]$se, r0[[k]]$se, tolerance = 1e-10)
  }
})

test_that("the derivative-free optimizers can still be used with sparse = TRUE", {
  f <- y ~ x + (1 | sp__) + (1 | site)
  m1 <- suppressWarnings(pglmm(f, dg, cov_ranef = crg, sparse = TRUE))
  m2 <- suppressWarnings(pglmm(f, dg, cov_ranef = crg, sparse = TRUE, optimizer = "subplex",
                               reltol = 1e-12, maxit = 5000))
  expect_equal(m1$logLik, m2$logLik, tolerance = 1e-8)
  expect_equal(m1$B, m2$B, tolerance = 1e-5)
  expect_lt(m1$niter, m2$niter)
})

# ---- three-point pass (C++) ----

# The C++ three-point pass (src/three_point.cpp) against dense algebra.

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
    ref <- c(determinant(V)$modulus, sum(Vi), sum(Vi %*% y), sum(y * (Vi %*% y)))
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

test_that("the information matrix of gaussian models is the average of the observed and expected ones", {
  set.seed(4)
  phy <- ape::rcoal(15, tip.label = paste0("sp", 1:15))
  d <- expand.grid(sp = phy$tip.label, year = 1:6)
  d$x <- rnorm(nrow(d))
  d$y <- 0.4 * d$x + rnorm(15)[as.integer(d$sp)] + rnorm(6)[d$year] + rnorm(nrow(d))
  terms <- pglmm_sparse_terms(y ~ x + (1 | sp__) + (1 | year__), d, list(sp = phy, year = pglmm_ar1()))$terms
  setup <- pglmm_sparse_setup(model.matrix(~x, d), d$y, terms)
  at <- pglmm_field_update(setup, pglmm_field_terms(setup, terms), 0.4)
  theta <- c(0.6, 0.5, 0.7, 0.4)[seq_along(terms)]
  psi <- c(theta, 0.4)
  n <- nrow(d)
  # dense: V (relative to the residual variance) and its derivatives
  V.at <- function(psi) {
    at <- pglmm_field_update(setup, pglmm_field_terms(setup, terms), psi[length(psi)])$setup
    Q <- setup$M
    Q@x <- at$qx
    ZT <- as.matrix(setup$Z) %*% diag(psi[setup$term.of.col])
    diag(n) + ZT %*% solve(as.matrix(Q), t(ZT))
  }
  dV <- lapply(seq_along(psi), function(k) {
    (V.at(replace(psi, k, psi[k] + 1e-5)) - V.at(replace(psi, k, psi[k] - 1e-5))) / 2e-5
  })
  X <- model.matrix(~x, d)
  Vi <- solve(V.at(psi))
  P <- Vi - Vi %*% X %*% solve(t(X) %*% Vi %*% X, t(X) %*% Vi)
  for (REML in c(TRUE, FALSE)) {
    m <- if (REML) n - 2 else n
    s2 <- sum(d$y * (P %*% d$y)) / m
    q <- sapply(dV, function(z) z %*% P %*% d$y)
    dense <- 0.5 * (t(q) %*% P %*% q / s2 - tcrossprod(as.vector(t(q) %*% P %*% d$y)) / (m * s2^2))
    info <- pglmm_sparse_LL_info(theta, at$setup, pglmm_sparse_eval(theta, at$setup), REML, at$fields)
    expect_equal(unname(info), unname(dense), tolerance = 1e-5)
  }
})

test_that("random slopes do not depend on the units of their covariate", {
  set.seed(1)
  d <- data.frame(sp = rep(paste0("sp", 1:15), 10), x = rnorm(150))
  e <- rnorm(15)[match(d$sp, unique(d$sp))] * d$x
  d$count <- rpois(150, exp(e))
  d$y <- e + rnorm(150)
  for (response in c("y", "count")) for (REML in c(TRUE, FALSE)) {
    fit <- function(k) {
      d$z <- d$x * k
      pglmm(as.formula(paste(response, "~ x + (z | sp) + (1 | sp)")), data = d, REML = REML, add.obs.re = FALSE,
            family = if (response == "y") "gaussian" else "poisson")
    }
    ref <- fit(1)
    # (with small units, the variance of the slope stayed at zero; with large
    # ones, it was taken as zero for the standard errors and the messages)
    for (k in c(1e-6, 1e5)) {
      m <- fit(k)
      expect_equal(m$logLik, ref$logLik, tolerance = 1e-7)
      expect_equal(m$s2r * c(k^2, 1), ref$s2r, tolerance = 1e-3)
      expect_equal(m$B.se, ref$B.se, tolerance = 1e-4)
      expect_equal(attr(pglmm_is_singular(m), "terms"), attr(pglmm_is_singular(ref), "terms"))
    }
  }
})

test_that("fits keep the parts of their setup only, and those of earlier versions work", {
  set.seed(11)
  tree <- ape::rcoal(20, tip.label = paste0("sp", 1:20))
  d <- expand.grid(sp = tree$tip.label, site = paste0("s", 1:15), stringsAsFactors = FALSE)
  d$x <- rnorm(300)
  eta <- 0.3 * d$x + rnorm(20)[match(d$sp, tree$tip.label)] + rnorm(15, 0, 0.5)[match(d$site, paste0("s", 1:15))]
  d$y <- eta + rnorm(300)
  d$count <- rpois(300, exp(0.5 * eta))
  d$v <- runif(300, 0.2, 1)
  # (a random slope has auxiliary matrices only with repulsion)
  for (args in list(list(y ~ x + (1 | sp__) + (x | site)), list(y ~ x + (1 | sp__) + (1 | site), weights = d$v),
                    list(y ~ x + (1 | sp__) + (1 | site), samp_var = d$v),
                    list(count ~ x + (1 | sp__) + (1 | site), family = "poisson"),
                    list(y ~ x + (1 | sp) + (1 | sp__@site), repulsion = TRUE))) {
    m <- suppressWarnings(suppressMessages(do.call(pglmm, c(args, list(data = d, cov_ranef = list(sp = tree))))))
    expect_null(m$sparse$pre$M)
    setup <- pglmm_fit_setup(m)
    expect_lt(as.numeric(object.size(m$sparse$pre)), as.numeric(object.size(setup)))
    # (as fitted before, with the setup)
    old <- m
    old$sparse$pre <- setup
    results <- function(m) {
      set.seed(1)
      suppressWarnings(suppressMessages(list(
        ranef(m, condVar = TRUE), predict(m, newdata = d[1:9, ], se.fit = TRUE), vcov(m), VarCorr(m),
        if (is.null(m$samp_var)) pglmm_profile_LRT(m, 1), if (is.null(args$repulsion)) simulate(m, 2, re.form = NA))))
    }
    expect_equal(results(m), results(old), tolerance = 1e-8)
  }
})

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

test_that("the ordering of the reversed matrix gives the same factorization of M", {
  s <- sim_nested_data()
  f <- y ~ x + (1 | sp__) + (1 | site) + (1 | sp__@site)
  for (repulsion in c(FALSE, TRUE)) {
    terms <- pglmm_sparse_terms(f, s$d, list(sp = s$phy), repulsion = repulsion)$terms
    setup <- pglmm_sparse_setup(model.matrix(~x, s$d), s$d$y, terms, factor = FALSE)
    L <- pglmm_cholesky_M(setup$M, setup$ldl, min.ops = Inf) # the order of CHOLMOD only
    L.best <- pglmm_cholesky_M(setup$M, setup$ldl, min.ops = 0) # both orders
    expect_lte(pglmm_factor_ops(L.best), pglmm_factor_ops(L))
    # the reversed order, also when it is not the best one
    reversed <- rev(seq_len(ncol(setup$M)))
    L.reversed <- Matrix::Cholesky(Matrix::forceSymmetric(setup$M[reversed, reversed]), perm = TRUE,
                                   LDL = setup$ldl, super = !setup$ldl)
    L.reversed@perm <- reversed[L.reversed@perm + 1L] - 1L
    # with other values of M
    M <- setup$M
    M@x <- pglmm_sparse_mvals(setup, seq(0.4, 1.2, length.out = length(terms)))
    set.seed(1)
    b <- rnorm(ncol(M))
    for (L2 in list(L.best, L.reversed)) {
      a1 <- Matrix::update(L, M)
      a2 <- Matrix::update(L2, M)
      expect_equal(as.vector(Matrix::solve(a2, b)), as.vector(Matrix::solve(a1, b)), tolerance = 1e-9)
      expect_equal(pglmm_factor_logdet(a2), pglmm_factor_logdet(a1), tolerance = 1e-9)
      expect_equal(pglmm_sparse_inv_at(a2, setup$mi, setup$mj), pglmm_sparse_inv_at(a1, setup$mi, setup$mj),
                   tolerance = 1e-9)
    }
  }
})
