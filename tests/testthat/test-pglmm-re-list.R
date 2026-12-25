# random.effects given as lists, fitted with the sparse code: the same fits as
# the random terms of the formula, and as the dense code (sparse = FALSE)

re_list_data <- function(seed = 3, nsp = 25, nsite = 6) {
  s <- sim_pglmm_data(nsp, nsite, seed, b = 0.3)
  d <- s$d
  phy <- s$phy
  d$sp <- factor(d$sp, phy$tip.label)
  d$site <- factor(d$site)
  # covariance matrix of the species, standardized as pglmm() does
  Vp <- ape::vcv(phy)[levels(d$sp), levels(d$sp)]
  Vp <- Vp / mean(diag(Vp))
  re <- list(
    `1|sp` = list(1, sp = d$sp, covar = diag(nsp)),
    `1|sp__` = list(1, sp = d$sp, covar = Vp),
    `1|site` = list(1, site = d$site, covar = diag(nsite)),
    `1|sp__@site` = list(1, sp = d$sp, covar = Vp, site = d$site)
  )
  list(d = d, phy = phy, Vp = Vp, re = re, nsite = nsite)
}

expect_same_fit <- function(a, b, tol = 1e-6) {
  expect_equal(a$logLik, b$logLik, tolerance = tol)
  expect_equal(unname(a$B), unname(b$B), tolerance = sqrt(tol))
  expect_equal(unname(a$ss), unname(b$ss), tolerance = sqrt(tol))
}

test_that("random.effects lists give the same gaussian fits as the formula and the dense code", {
  s <- re_list_data()
  f <- y ~ x + (1 | sp__) + (1 | site) + (1 | sp__@site)
  for (reml in c(TRUE, FALSE)) {
    m <- qpglmm(y ~ x, s$d, random.effects = s$re, REML = reml)
    expect_false(is.null(m$sparse))
    expect_same_fit(m, qpglmm(f, s$d, cov_ranef = list(sp = s$phy), REML = reml), tol = 1e-8)
    expect_same_fit(m, qpglmm(y ~ x, s$d, random.effects = s$re, REML = reml, sparse = FALSE))
  }
  m <- qpglmm(y ~ x, s$d, random.effects = s$re)
  md <- qpglmm(y ~ x, s$d, random.effects = s$re, sparse = FALSE)
  expect_identical(m$random.effects, s$re)
  expect_identical(rownames(VarCorr(m)), rownames(VarCorr(md)))
  expect_equal(m$scale_factors, md$scale_factors)
  r <- ranef(m)
  rd <- ranef(md)
  expect_named(r, names(rd))
  for (i in seq_along(r)) {
    expect_identical(names(r[[i]]), names(rd[[i]]))
    expect_equal(r[[i]]$estimate, rd[[i]]$estimate, tolerance = 1e-3)
  }
  expect_equal(fitted(m), fitted(md), tolerance = 1e-4)
  # terms named as in formulas: predictions for new data, as the dense code
  expect_equal(predict(m, newdata = s$d[1:10, ]), predict(md, newdata = s$d[1:10, ]), tolerance = 1e-3)
  expect_equal(as.vector(predict(m, newdata = s$d, re.form = NA)), as.vector(m$X %*% m$B))
})

test_that("covariance matrices of the observations: identical rows are merged", {
  s <- re_list_data()
  # the nested term as a matrix of the observations (sp within site)
  Vobs <- kronecker(diag(s$nsite), s$Vp)
  re1 <- c(s$re[1:3], list(`1|sp__@site` = list(Vobs)))
  m1 <- qpglmm(y ~ x, s$d, random.effects = re1)
  expect_false(is.null(m1$sparse))
  expect_same_fit(m1, qpglmm(y ~ x, s$d, random.effects = s$re), tol = 1e-8)
  # replicated observations of the same species at the same site: identical
  # rows, merged into one level (the same model as list(1, sp, Vp, site))
  i2 <- c(seq_len(nrow(s$d)), 1:20)
  d2 <- s$d[i2, ]
  d2$y <- d2$y + c(rep(0, nrow(s$d)), rnorm(20))
  re2 <- lapply(s$re, function(z) {
    z[-c(1, 3)] <- lapply(z[-c(1, 3)], function(v) v[i2])
    z
  })
  re2m <- c(re2[1:3], list(`1|sp__@site` = list(Vobs[i2, i2])))
  a <- qpglmm(y ~ x, d2, random.effects = re2m)
  expect_false(is.null(a$sparse))
  expect_same_fit(a, qpglmm(y ~ x, d2, random.effects = re2), tol = 1e-8)
  expect_same_fit(a, qpglmm(y ~ x, d2, random.effects = re2m, sparse = FALSE), tol = 1e-5)
  expect_equal(nrow(ranef(a)[["1|sp__@site"]]), nrow(d2))
})

test_that("a singular covariance matrix of the observations uses the dense code", {
  s <- re_list_data()
  Vs <- kronecker(diag(s$nsite), s$Vp)
  Vs[1, ] <- 0
  Vs[, 1] <- 0
  re <- list(sp = s$re[[1]], obs = list(Vs))
  m <- qpglmm(y ~ x, s$d, random.effects = re)
  expect_null(m$sparse)
  expect_error(qpglmm(y ~ x, s$d, random.effects = re, sparse = TRUE), "not positive definite")
  expect_error(qpglmm(pa ~ x, s$d, "binomial", random.effects = re), "method = \"PQL\"")
  expect_false(is.null(qpglmm(pa ~ x, s$d, "binomial", random.effects = re, method = "PQL",
                              sparse = FALSE)$H))
})

test_that("binomial and poisson models with random.effects use the Laplace approximation", {
  s <- re_list_data()
  for (fam in c("binomial", "poisson")) {
    y <- if (fam == "binomial") "pa" else "cnt"
    m <- qpglmm(as.formula(paste(y, "~ x")), s$d, fam, random.effects = s$re, REML = FALSE)
    expect_identical(m$method, "Laplace")
    # random.effects give all the random terms: no observation-level term
    mf <- qpglmm(as.formula(paste(y, "~ x + (1 | sp__) + (1 | site) + (1 | sp__@site)")), s$d, fam,
                 cov_ranef = list(sp = s$phy), REML = FALSE, add.obs.re = FALSE)
    expect_same_fit(m, mf, tol = 1e-8)
    # PQL, with the sparse and the dense code
    p <- qpglmm(as.formula(paste(y, "~ x")), s$d, fam, random.effects = s$re, method = "PQL")
    pd <- qpglmm(as.formula(paste(y, "~ x")), s$d, fam, random.effects = s$re, method = "PQL",
                 sparse = FALSE)
    expect_identical(p$method, "PQL")
    expect_false(is.null(p$sparse))
    expect_equal(p$B, pd$B, tolerance = 1e-2)
  }
})

test_that("random.effects lists: rows with missing values, slopes, weights and checks", {
  s <- re_list_data()
  d <- s$d
  d$y[c(3, 40)] <- NA
  d$x[7] <- NA
  m <- qpglmm(y ~ x, d, random.effects = s$re)
  keep <- -c(3, 7, 40)
  re.k <- lapply(s$re, function(z) {
    z[-c(1, 3)] <- lapply(z[-c(1, 3)], function(v) v[keep])
    z
  })
  expect_same_fit(m, qpglmm(y ~ x, s$d[keep, ], random.effects = re.k), tol = 1e-8)
  expect_equal(nrow(m$X), nrow(s$d) - 3)
  # random slopes: list(x, g, covar) is (x | sp__)
  re.s <- list(`1|sp` = s$re[[1]], `x|sp__` = list(s$d$x, sp = s$d$sp, covar = s$Vp))
  ms <- qpglmm(y ~ x, s$d, random.effects = re.s)
  mf <- qpglmm(y ~ x + (1 | sp) + (0 + x | sp__), s$d, cov_ranef = list(sp = s$phy))
  expect_equal(ms$logLik, mf$logLik, tolerance = 1e-6)
  # weights (only with the sparse code for gaussian models)
  s$d$w <- runif(nrow(s$d), 0.5, 2)
  mw <- qpglmm(y ~ x, s$d, random.effects = s$re, weights = w)
  mwf <- qpglmm(y ~ x + (1 | sp__) + (1 | site) + (1 | sp__@site), s$d, cov_ranef = list(sp = s$phy),
                weights = w)
  expect_same_fit(mw, mwf, tol = 1e-8)
  # matrices in the order of their names, with a warning
  re.r <- s$re
  o <- rev(seq_len(nrow(s$Vp)))
  re.r[[2]]$covar <- s$Vp[o, o]
  expect_warning(mr <- pglmm(y ~ x, s$d, random.effects = re.r), "reordering")
  expect_equal(mr$logLik, m <- qpglmm(y ~ x, s$d, random.effects = s$re)$logLik)
  expect_error(pglmm(y ~ x, s$d, random.effects = list(list(1, sp = s$d$sp, covar = diag(3)))),
               "one row and column per level")
  expect_error(pglmm(y ~ x, s$d, random.effects = list(1, 2)), "list of lists")
})

test_that("random.effects: covariance matrices of phylogenies use their sparse precision matrix", {
  s <- re_list_data()
  m <- qpglmm(y ~ x, s$d, random.effects = s$re)
  # the internal nodes of the phylogeny are columns of the phylogenetic terms
  expect_gt(ncol(m$sparse$pre$Z), 2 * nlevels(s$d$sp) + s$nsite + nlevels(s$d$sp) * s$nsite)
  # the same fit with the inverse of the matrix (perturbed slightly so that it
  # is not that of a phylogeny)
  set.seed(4)
  Vx <- s$Vp + 1e-6 * tcrossprod(rnorm(nrow(s$Vp)))
  dimnames(Vx) <- dimnames(s$Vp)
  rex <- s$re
  rex[[2]]$covar <- rex[[4]]$covar <- Vx
  mx <- qpglmm(y ~ x, s$d, random.effects = rex)
  expect_equal(ncol(mx$sparse$pre$Z), 2 * nlevels(s$d$sp) + s$nsite + nlevels(s$d$sp) * s$nsite)
  expect_equal(m$logLik, mx$logLik, tolerance = 1e-4)
  # ranef(): the levels only, in the order of the levels
  r <- ranef(m)
  expect_identical(r[["1|sp__"]]$sp, levels(s$d$sp))
  expect_equal(r[["1|sp__"]]$estimate, ranef(mx)[["1|sp__"]]$estimate, tolerance = 1e-3)
})

test_that("random terms in the formula with random.effects are an error, cov_ranef a warning", {
  set.seed(2)
  phy <- ape::rcoal(15, tip.label = paste0("sp", 1:15))
  d <- expand.grid(sp = phy$tip.label, site = paste0("s", 1:5), stringsAsFactors = FALSE)
  d$y <- rnorm(nrow(d))
  re <- list(sp = list(1, sp = factor(d$sp), covar = diag(15)))
  # (1 | site) was silently not fitted
  expect_error(pglmm(y ~ 1 + (1 | site), d, random.effects = re), "the formula has \\(1 \\| site\\)")
  expect_error(pglmm(y ~ 1 + (1 | site), d, random.effects = re, sparse = FALSE), "would not be fitted")
  expect_warning(pglmm(y ~ 1, d, random.effects = re, cov_ranef = list(sp = phy)), "cov_ranef is not used")
})

test_that("random.effects lists: a phylogenetic term and its non-phylogenetic partner are paired (restarts)", {
  # (they were paired by name, which list terms do not have: the restarts of
  # pglmm_optim_corners() were not run, and the sparse fit stopped at a worse
  # local optimum than the dense one and the formula)
  set.seed(23)
  phy <- ape::rcoal(12, tip.label = paste0("sp", 1:12))
  C <- ape::vcv(phy, corr = TRUE)
  d <- expand.grid(sp = phy$tip.label, site = paste0("s", 1:6), stringsAsFactors = FALSE)
  d$x <- rnorm(72)
  d$y <- 1 + 0.5 * d$x + as.vector(t(chol(C)) %*% rnorm(12))[match(d$sp, phy$tip.label)] + rnorm(72)
  spf <- factor(d$sp, levels = phy$tip.label)
  re <- list(sp = list(1, sp = spf, covar = diag(12)), sp.phy = list(1, sp = spf, covar = C),
             site = list(1, site = factor(d$site), covar = diag(6)))
  a <- quiet(pglmm(y ~ x, data = d, random.effects = re))
  b <- quiet(pglmm(y ~ x, data = d, random.effects = re, sparse = FALSE))
  f <- quiet(pglmm(y ~ x + (1 | sp__) + (1 | site), data = d, cov_ranef = list(sp = phy)))
  expect_equal(a$logLik, f$logLik, tolerance = 1e-6)
  expect_equal(a$logLik, b$logLik, tolerance = 1e-6)
  expect_length(a$sparse$pairs, 1)
  expect_equal(a$sparse$pairs[[1]], c(1L, 2L))
  # (a slope on another covariate is not the partner of an intercept)
  re2 <- list(slope = list(d$x, sp = spf, covar = diag(12)), sp.phy = re$sp.phy)
  expect_length(quiet(pglmm(y ~ x, data = d, random.effects = re2))$sparse$pairs, 0)
})

test_that("random.effects lists with subset, and with missing values in the ziformula", {
  # (the elements of the lists have the rows of the data given: they were not
  # subset with the data, an error)
  set.seed(23)
  phy <- ape::rcoal(12, tip.label = paste0("sp", 1:12))
  C <- ape::vcv(phy, corr = TRUE)
  d <- expand.grid(sp = phy$tip.label, site = paste0("s", 1:6), stringsAsFactors = FALSE)
  d$x <- rnorm(72)
  d$z <- rnorm(72)
  d$y <- rnorm(72)
  d$yp <- rpois(72, exp(0.5 + 0.3 * d$x)) * rbinom(72, 1, plogis(1 + d$z))
  lists <- function(d, nsite) {
    spf <- factor(d$sp, levels = phy$tip.label)
    list(sp = list(1, sp = spf, covar = diag(12)), sp.phy = list(1, sp = spf, covar = C),
         site = list(1, site = factor(d$site), covar = diag(nsite)))
  }
  a <- quiet(pglmm(y ~ x, data = d, random.effects = lists(d, 6), subset = site != "s1"))
  d2 <- d[d$site != "s1", ]
  b <- quiet(pglmm(y ~ x, data = d2, random.effects = lists(d2, 5)))
  expect_equal(a$logLik, b$logLik, tolerance = 1e-10)
  expect_equal(nobs(a), 60)
  expect_false(any(grepl("^\\.pglmm_", names(a$data))))
  d$z[3] <- NA
  z1 <- quiet(pglmm(yp ~ x, data = d, random.effects = lists(d, 6), family = "poisson", ziformula = ~z))
  d3 <- d[-3, ]
  z2 <- quiet(pglmm(yp ~ x, data = d3, random.effects = lists(d3, 6), family = "poisson",
                    ziformula = ~z))
  expect_equal(z1$logLik, z2$logLik, tolerance = 1e-10)
})

test_that("random.effects without data: the variables of the formula from its environment", {
  s <- re_list_data(nsp = 10, nsite = 4)
  m <- qpglmm(y ~ x, s$d, random.effects = s$re[1:3])
  y <- s$d$y
  x <- s$d$x
  expect_same_fit(qpglmm(y ~ x, random.effects = s$re[1:3]), m, tol = 1e-10)
  # (a variable not found: named, instead of an error about the rows of data)
  expect_error(pglmm(yy ~ x, random.effects = s$re[1:3]), "yy of the formula is not in data")
})

test_that("random.effects lists and cov_ranef together with the dense code", {
  set.seed(2)
  phy <- ape::rcoal(15, tip.label = paste0("sp", 1:15))
  d <- expand.grid(sp = phy$tip.label, site = paste0("s", 1:5))
  d$y <- rnorm(nrow(d))
  re <- list(sp = list(1, sp = factor(d$sp), covar = diag(15)),
             site = list(1, site = factor(d$site), covar = diag(5)))
  m <- qpglmm(y ~ 1, d, random.effects = re, cov_ranef = list(sp = phy), sparse = FALSE)
  ms <- qpglmm(y ~ 1, d, random.effects = re)
  expect_equal(m$logLik, ms$logLik, tolerance = 1e-6)
})

test_that("random.effects lists of two, list(covariate, V): slopes with the covariance matrix of the observations", {
  s <- sim_pglmm_data(nsp = 10, nsite = 8)
  slope <- rnorm(8)[match(s$d$site, unique(s$d$site))] * s$d$x
  s$d$y <- s$d$y + slope
  s$d$cnt <- rpois(80, exp(0.5 + slope))
  V <- outer(s$d$site, s$d$site, "==") * 1
  re <- list(list(1, sp = factor(s$d$sp), covar = diag(10)), list(s$d$x, V))
  for (family in c("gaussian", "poisson")) {
    f <- if (family == "gaussian") y ~ x else cnt ~ x
    a <- qpglmm(f, s$d, family = family, random.effects = re, add.obs.re = FALSE)
    b <- qpglmm(update(f, . ~ . + (1 | sp) + (x | site)), s$d, family = family, add.obs.re = FALSE)
    expect_same_fit(a, b)
  }
  # the dense code (which dropped these terms before phyr 1.9.9)
  for (family in c("gaussian", "poisson")) {
    f <- if (family == "gaussian") y ~ x else cnt ~ x
    fit <- function(...) qpglmm(f, s$d, family = family, random.effects = re, method = "PQL", ...)
    a <- fit(sparse = TRUE)
    b <- fit(sparse = FALSE)
    expect_gt(b$s2n, 0.1)
    expect_equal(b$logLik, a$logLik, tolerance = 1e-5)
    expect_equal(as.vector(b$B), as.vector(a$B), tolerance = 1e-3)
    expect_equal(unname(c(b$s2r, b$s2n)), unname(c(a$s2r, a$s2n)), tolerance = 1e-3)
    # the values of ranef() are the slopes
    ra <- ranef(a, condVar = TRUE)[[2]]
    rb <- ranef(b, condVar = TRUE)[[2]]
    expect_equal(rb$estimate, ra$estimate, tolerance = 1e-2)
    expect_equal(rb$se, ra$se, tolerance = 1e-2)
  }
})
