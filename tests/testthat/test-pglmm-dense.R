# The dense code (sparse = FALSE; PQL for binomial and poisson models): its C++
# (cpp = TRUE) and R (cpp = FALSE) versions, random.effects given as lists, and
# lme4. The sparse code is compared with it in test-pglmm-sparse.R.

pglmm_dense <- function(...) suppressWarnings(suppressMessages(pglmm(..., sparse = FALSE, method = "PQL")))

# community data: 5 species at 8 sites, with other names for sp and site too
dense_data <- function() {
  set.seed(1)
  sp <- sample(colnames(comm_a), 5)
  site <- sample(rownames(comm_a), 8)
  d <- data.frame(site = rep(site, times = 5), sp = rep(sp, each = 8),
                  freq = unlist(comm_a[site, sp], use.names = FALSE), stringsAsFactors = FALSE)
  d$shade <- envi$shade[match(d$site, envi$site)]
  d$pa <- as.numeric(d$freq > 0)
  d$freq2 <- 20 - d$freq
  d$prob <- d$freq / 20
  d$Species <- d$sp
  d$Location <- d$site
  d[order(d$site, d$sp), ]
}

expect_same_dense_fit <- function(m1, m2, aic = TRUE) {
  expect_equal(m1$B, m2$B, ignore_attr = TRUE, tolerance = 1e-2)
  expect_equal(m1$B.se, m2$B.se, ignore_attr = TRUE, tolerance = 1e-2)
  expect_equal(m1$ss, m2$ss, ignore_attr = TRUE, tolerance = 1e-2)
  if (aic) expect_equal(m1$AIC, m2$AIC, ignore_attr = TRUE, tolerance = 1e-2)
}

test_that("the C++ and R versions of the dense code give the same fits", {
  skip_slow()
  skip_on_cran()
  d <- dense_data()
  f <- ~ 1 + shade + (1 | sp__) + (1 | site) + (1 | sp__@site)
  fit2 <- function(lhs, ...) {
    fm <- stats::update(f, paste(lhs, "~ ."))
    list(cpp = pglmm_dense(fm, d, cov_ranef = list(sp = phylotree), REML = FALSE, cpp = TRUE, ...),
         r = pglmm_dense(fm, d, cov_ranef = list(sp = phylotree), REML = FALSE, cpp = FALSE, ...))
  }
  m <- fit2("freq", optimizer = "Nelder-Mead")
  expect_same_dense_fit(m$cpp, m$r)
  # other names of the grouping variables
  m2 <- pglmm_dense(freq ~ 1 + shade + (1 | Species__) + (1 | Location) + (1 | Species__@Location),
                    d, cov_ranef = list(Species = phylotree), REML = FALSE, optimizer = "Nelder-Mead")
  expect_same_dense_fit(m$cpp, m2)
  # the R version with the other optimizers
  for (o in c("lbfgs", "nelder-mead-nlopt")) {
    expect_no_error(pglmm_dense(freq ~ 1 + shade + (1 | sp__) + (1 | site), d,
                                cov_ranef = list(sp = phylotree), cpp = FALSE, optimizer = o))
  }
  m <- fit2("freq", family = "poisson")
  expect_same_dense_fit(m$cpp, m$r)
  m <- fit2("cbind(freq, freq2)", family = "binomial", add.obs.re = FALSE)
  expect_same_dense_fit(m$cpp, m$r)
  # (proportions without their numbers of trials: an error, as with the sparse code)
  expect_error(fit2("prob", family = "binomial"), "should be integers")
  m <- fit2("pa", family = "binomial", optimizer = "Nelder-Mead")
  expect_same_dense_fit(m$cpp, m$r, aic = FALSE)
  # an observation-level term given as (1 | sp@site) instead of 1|obs
  m3 <- pglmm_dense(freq ~ 1 + shade + (1 | sp__) + (1 | site) + (1 | sp__@site) + (1 | sp@site), d,
                    cov_ranef = list(sp = phylotree), family = "poisson", REML = FALSE)
  expect_same_dense_fit(fit2("freq", family = "poisson")$cpp, m3)
  # profile likelihood ratio tests
  mb <- pglmm_dense(pa ~ 1 + shade + (1 | sp__) + (1 | site) + (1 | sp__@site), d, family = "binomial",
                    cov_ranef = list(sp = phylotree), REML = FALSE, optimizer = "Nelder-Mead")
  # (conditional on the estimates of the other terms: a warning)
  expect_warning(l1 <- pglmm_profile_LRT(mb, re.number = c(1, 3), cpp = TRUE), "anticonservative")
  l2 <- suppressWarnings(pglmm_profile_LRT(mb, re.number = c(1, 3), cpp = FALSE))
  expect_equal(l1, l2, tolerance = 1e-5)
  # two variances on the boundary: a mixture of chi-square distributions
  expect_equal(l1$Pr, if (l1$LR < 1e-8) 1 else
    0.5 * pchisq(l1$LR, 1, lower.tail = FALSE) + 0.25 * pchisq(l1$LR, 2, lower.tail = FALSE))
})

test_that("bayes = TRUE works with zero-inflated families and pc.prior.auto", {
  skip_on_cran()
  skip_if_no_inla()
  d <- dense_data()
  f <- ~ 1 + shade + (1 | sp__) + (1 | site)
  fit <- function(lhs, ...) {
    qpglmm(stats::update(f, paste(lhs, "~ .")), d, cov_ranef = list(sp = phylotree), bayes = TRUE,
           sparse = FALSE, ...)
  }
  ms <- list(fit("freq", prior = "pc.prior.auto"),
             fit("pa", family = "binomial", prior = "pc.prior.auto"),
             fit("cbind(freq, freq2)", family = "zeroinflated.binomial", add.obs.re = FALSE),
             fit("freq", family = "zeroinflated.poisson"))
  for (m in ms) {
    expect_s3_class(m$inla.model, "inla")
    expect_true(all(is.finite(m$B)))
    expect_length(c(m$s2r, m$s2n), length(m$random.effects))
  }
  expect_false(is.null(ms[[4]]$zi))
})

test_that("random.effects given as lists give the same fit as the formula, with repulsion", {
  skip_on_cran()
  d <- dense_data()
  set.seed(2)
  tree_site <- ape::rtree(n = 8, tip.label = sort(unique(d$site)))
  d$sp <- factor(d$sp)
  d$site <- factor(d$site)
  # standardized as pglmm() does (mean diagonal of one), also after the
  # inversion of repulsion
  std <- function(V, lev) {
    V <- V / mean(diag(V))
    V[lev, lev]
  }
  inv <- function(V) {
    S <- solve(V)
    S / mean(diag(S))
  }
  Vsp <- std(ape::vcv(ape::keep.tip(phylotree, levels(d$sp))), levels(d$sp))
  Vsite <- std(ape::vcv(tree_site), levels(d$site))
  re <- list(
    re.sp = list(1, sp = d$sp, covar = diag(5)), re.sp.phy = list(1, sp = d$sp, covar = Vsp),
    re.site = list(1, site = d$site, covar = diag(8)), re.site.phy = list(1, site = d$site, covar = Vsite),
    re.sp__.site = list(kronecker(diag(8), Vsp)), # repulsion FALSE
    re.sp.site__ = list(kronecker(inv(Vsite), diag(5))), # repulsion TRUE
    re.sp__.site__ = list(kronecker(inv(Vsite), Vsp)) # repulsion FALSE, TRUE
  )
  m1 <- pglmm_dense(freq ~ 1 + shade, data = d, random.effects = re)
  m2 <- pglmm_dense(freq ~ 1 + shade + (1 | sp__) + (1 | site__) + (1 | sp__@site) + (1 | sp@site__) +
                      (1 | sp__@site__), data = d, cov_ranef = list(sp = phylotree, site = tree_site),
                    repulsion = c(FALSE, TRUE, FALSE, TRUE))
  expect_same_dense_fit(m1, m2)
  expect_error(pglmm_dense(freq ~ 1 + shade + (1 | sp__) + (1 | site__), data = d,
                           cov_ranef = list(spi = phylotree)), "named sp in cov_ranef")
})

test_that("pglmm_matrix_structure() does not depend on the family", {
  d <- dense_data()
  ms <- function(...) suppressWarnings(suppressMessages(pglmm_matrix_structure(...)))
  expect_equal(
    ms(freq ~ 1 + shade + (1 | sp__) + (1 | site) + (1 | sp__@site), data = d,
       cov_ranef = list(sp = phylotree), ss = 1),
    ms(pa ~ 1 + shade + (1 | sp__) + (1 | site) + (1 | sp__@site), data = d,
       cov_ranef = list(sp = phylotree), family = "binomial", ss = 1)
  )
})

test_that("the log-likelihood of gaussian models is the same as that of lme4", {
  skip_on_cran() # (compares with another package)
  skip_if_not_installed("lme4")
  set.seed(3)
  d <- expand.grid(sp = paste0("s", 1:12), site = paste0("site", 1:8), stringsAsFactors = FALSE)
  d$x <- rnorm(nrow(d), sd = 3)
  d$y <- 1 + 0.5 * d$x + rnorm(12)[match(d$sp, unique(d$sp))] + rnorm(8, sd = 0.5)[match(d$site, unique(d$site))] +
    rnorm(nrow(d))
  for (reml in c(TRUE, FALSE)) {
    l <- lme4::lmer(y ~ x + (1 | sp) + (1 | site), data = d, REML = reml)
    for (a in list(list(cpp = TRUE, sparse = FALSE), list(cpp = FALSE, sparse = FALSE), list(sparse = TRUE))) {
      m <- suppressMessages(do.call(pglmm, c(list(y ~ x + (1 | sp) + (1 | site), data = d, REML = reml), a)))
      expect_equal(m$logLik, as.numeric(logLik(l)), tolerance = 1e-6)
    }
  }
})

test_that("deprecated and removed names", {
  d <- dense_data()
  f <- freq ~ 1 + shade + (1 | sp__) + (1 | site)
  phy <- ape::keep.tip(phylotree, unique(as.character(d$sp)))
  # communityPGLMM() still works, with a deprecation warning
  expect_warning(m1 <- suppressMessages(communityPGLMM(f, d, cov_ranef = list(sp = phy))),
                 "deprecated")
  m2 <- qpglmm(f, d, cov_ranef = list(sp = phy))
  expect_equal(m1$logLik, m2$logLik)
  expect_warning(communityPGLMM.show.re(x = m2, show.image = FALSE), "deprecated")
  # the arguments tree and tree_site are defunct
  expect_error(pglmm(f, d, tree = phylotree), "removed in phyr 1.9.0.*cov_ranef")
  expect_error(pglmm_plot_ranef(f, d, tree = phylotree, show.image = FALSE), "removed in phyr 1.9.0")
  # removed in phyr 1.9.0: an error names the replacement
  expect_error(communityPGLMM.profile.LRT(m2), "pglmm_profile_LRT")
  expect_error(communityPGLMM.matrix.structure(f, d), "pglmm_matrix_structure")
  expect_error(communityPGLMM.predicted.values(m2), "pglmm_predicted_values")
})

test_that("dense fits: starting values relative to the residual variance, PQL log-likelihood", {
  set.seed(1)
  phy <- ape::rcoal(20, tip.label = paste0("sp", 1:20))
  d <- expand.grid(sp = phy$tip.label, site = paste0("s", 1:6))
  d$y <- 1e4 * (rnorm(6)[as.integer(d$site)] + rnorm(20, sd = 0.5)[as.integer(d$sp)] + rnorm(nrow(d)))
  ms <- qpglmm(y ~ 1 + (1 | sp__) + (1 | site), data = d, cov_ranef = list(sp = phy))
  md <- qpglmm(y ~ 1 + (1 | sp__) + (1 | site), data = d, cov_ranef = list(sp = phy), sparse = FALSE)
  expect_equal(md$logLik, ms$logLik, tolerance = 1e-6)
  # counts above 170 (factorial() overflows) and the number of parameters
  # (no residual variance for poisson models)
  d$cnt <- rpois(nrow(d), 300 * exp(rnorm(20, sd = 0.3)[as.integer(d$sp)]))
  mp <- qpglmm(cnt ~ 1 + (1 | sp) + (1 | site), data = d, family = "poisson", method = "PQL",
               sparse = FALSE, add.obs.re = FALSE)
  mps <- qpglmm(cnt ~ 1 + (1 | sp) + (1 | site), data = d, family = "poisson", method = "PQL",
                add.obs.re = FALSE)
  expect_true(is.finite(mp$logLik))
  expect_equal(mp$logLik, mps$logLik, tolerance = 1e-4)
  expect_equal(mp$AIC, -2 * mp$logLik + 2 * 3)
  expect_equal(mps$AIC, -2 * mps$logLik + 2 * 3)
})

test_that("PQL and dense fits do not depend on the location of covariates", {
  set.seed(4)
  phy <- ape::compute.brlen(ape::rtree(15, tip.label = paste0("sp", 1:15)), method = "Grafen")
  d <- expand.grid(sp = phy$tip.label, site = paste0("s", 1:10), stringsAsFactors = FALSE)
  d$x <- rnorm(nrow(d))
  u <- rnorm(15)[as.integer(factor(d$sp))]
  d$y <- 1 + 0.5 * d$x + u + rnorm(nrow(d))
  d$c <- rpois(nrow(d), exp(0.3 + 0.4 * d$x + 0.5 * u))
  d2 <- d
  d2$x <- d$x + 3e4
  cr <- list(sp = phy)
  cases <- list(list(y ~ x + (1 | sp__) + (1 | site), "gaussian", list(sparse = FALSE)),
                list(c ~ x + (1 | sp__) + (1 | site), "poisson", list(method = "PQL")),
                list(c ~ x + (1 | sp__) + (1 | site), "poisson", list(method = "PQL", sparse = FALSE)))
  for (cs in cases) {
    m1 <- do.call(qpglmm, c(list(cs[[1]], d, family = cs[[2]], cov_ranef = cr), cs[[3]]))
    m2 <- do.call(qpglmm, c(list(cs[[1]], d2, family = cs[[2]], cov_ranef = cr), cs[[3]]))
    expect_equal(m2$B[2], m1$B[2], tolerance = 1e-6)
    expect_equal(m2$B.se[2], m1$B.se[2], tolerance = 1e-6)
    expect_equal(m2$logLik, m1$logLik, tolerance = 1e-8)
    expect_equal(m2$ss, m1$ss, tolerance = 1e-6)
  }
  # dense PQL warns when its iterations do not converge
  expect_warning(pglmm(c ~ x + (1 | sp__) + (1 | site), d, family = "poisson", method = "PQL",
                       sparse = FALSE, cov_ranef = cr, maxit.pql = 1), "PQL iterations did not converge")
})

test_that("unused factor levels are dropped; models without fixed effects stop clearly", {
  skip_on_cran() # (compares with another package)
  set.seed(2)
  d <- data.frame(sp = rep(letters[1:8], 6), site = rep(1:6, each = 8), y = rnorm(48), x = rnorm(48),
                  f = factor(sample(c("a", "b", "c"), 48, TRUE), levels = c("a", "b", "c", "z")))
  m <- qpglmm(y ~ x + f + (1 | sp) + (1 | site), d, REML = TRUE)
  expect_equal(rownames(m$B), c("(Intercept)", "x", "fb", "fc"))
  # a level whose rows all have missing values
  d$x[d$f == "c"] <- NA
  m <- qpglmm(y ~ x + f + (1 | sp) + (1 | site), d, REML = TRUE)
  expect_equal(rownames(m$B), c("(Intercept)", "x", "fb"))
  if (requireNamespace("lme4", quietly = TRUE)) {
    expect_equal(unname(m$B[, 1]), unname(lme4::fixef(lme4::lmer(y ~ x + f + (1 | sp) + (1 | site), d))),
                 tolerance = 1e-5)
  }
  expect_error(pglmm(y ~ 0 + (1 | sp) + (1 | site), d), "without fixed effects")
  # a covariate with a large mean is not taken for a multiple of the intercept
  d$x2 <- d$x + 1e7
  expect_s3_class(qpglmm(y ~ x2 + (1 | sp) + (1 | site), d, REML = TRUE), "communityPGLMM")
})

test_that("the dense PQL code with one random term and optimizer = \"Nelder-Mead\"", {
  # (the C++ code stopped: "With 1 random term and cpp=TRUE use a different optimizer.")
  set.seed(2)
  d <- data.frame(sp = rep(letters[1:10], 6), x = rnorm(60))
  d$y <- rbinom(60, 1, plogis(0.5 * d$x + rnorm(10)[as.integer(factor(d$sp))]))
  m1 <- quiet(pglmm(y ~ x + (1 | sp), d, "binomial", sparse = FALSE, optimizer = "Nelder-Mead"))
  m2 <- quiet(pglmm(y ~ x + (1 | sp), d, "binomial", sparse = FALSE, optimizer = "Nelder-Mead", cpp = FALSE))
  expect_equal(m1$B, m2$B)
  expect_equal(m1$ss, m2$ss)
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

test_that("repulsion = TRUE without effect on (1 | site@sp__): a message", {
  s <- sim_pglmm_data(nsp = 10, nsite = 6)
  L <- t(chol(ape::vcv(s$phy, corr = TRUE)))
  u <- L %*% matrix(rnorm(60), 10) # (a phylogenetic effect within each site)
  s$d$y <- s$d$y + 2 * u[cbind(match(s$d$sp, s$phy$tip.label), match(s$d$site, unique(s$d$site)))]
  fit <- function(f, ...) pglmm(f, s$d, cov_ranef = list(sp = s$phy), ...)
  expect_message(a <- fit(y ~ x + (1 | sp) + (1 | site@sp__), repulsion = TRUE),
                 "no effect on \\(1 \\| site@sp__\\).*write the term as \\(1 \\| sp__@site\\)",
                 class = "phyr_message_repulsion")
  expect_no_message(b <- fit(y ~ x + (1 | sp) + (1 | site@sp__)), class = "phyr_message_repulsion")
  expect_equal(a$logLik, b$logLik)
  expect_no_message(z <- fit(y ~ x + (1 | sp) + (1 | sp__@site), repulsion = TRUE), class = "phyr_message_repulsion")
  expect_gt(abs(z$logLik - b$logLik), 1e-3)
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

test_that("pglmm_matrix_structure(): the R code, and models with nested terms only", {
  s <- sim_pglmm_data(nsp = 6, nsite = 5)
  re <- list(sp = s$phy)
  V.sp <- ape::vcv(s$phy)
  V.sp <- V.sp / mean(diag(V.sp)) # (standardize_cov = "diag")
  sp <- as.character(s$d$sp)
  site <- as.character(s$d$site)
  V.nested <- V.sp[sp, sp] * outer(site, site, "==")
  for (cpp in c(TRUE, FALSE)) {
    V <- pglmm_matrix_structure(y ~ 1 + (1 | sp__@site), s$d, "gaussian", re, cpp = cpp)
    expect_equal(unname(as.matrix(V)), unname(V.nested))
    V <- pglmm_matrix_structure(y ~ 1 + (1 | site) + (1 | sp__@site), s$d, "gaussian", re, ss = c(1, 2), cpp = cpp)
    expect_equal(unname(as.matrix(V)), unname(outer(site, site, "==") + 4 * V.nested))
  }
})

test_that("sparse = FALSE: the fit does not depend on the units of the covariates of random slopes", {
  # (with a standard deviation of 100, lbfgs stopped 20 log-likelihood units below the maximum, and with
  # 10000, Nelder-Mead and bobyqa 54 and 25 units, without a warning)
  set.seed(3)
  d <- data.frame(g = factor(rep(1:20, each = 10)), x = rnorm(200))
  d$y <- 0.2 * d$x + rnorm(20)[d$g] * d$x + rnorm(20, sd = 0.5)[d$g] + rnorm(200)
  fit <- function(data, ...) suppressMessages(pglmm(y ~ x + (1 | g) + (0 + x | g), data, ...))
  sparse <- fit(d)
  for (unit in c(1e-3, 1e4)) {
    scaled <- transform(d, x = x * unit)
    for (optimizer in c("nlminb", "subplex", "Nelder-Mead", "bobyqa")) {
      dense <- expect_no_warning(fit(scaled, sparse = FALSE, optimizer = optimizer))
      expect_equal(dense$logLik, sparse$logLik, tolerance = 1e-5)
      expect_equal(unname(dense$ss * c(1, unit, 1)), unname(sparse$ss), tolerance = 1e-2)
    }
    # (the variances of s2.init are in the units of the data)
    start <- fit(scaled, sparse = FALSE, s2.init = c(0.2, 1 / unit^2))
    expect_equal(start$logLik, sparse$logLik, tolerance = 1e-6)
  }
  # (the R code, and a nested term)
  scaled <- transform(d, x = x * 1e4)
  expect_equal(fit(scaled, sparse = FALSE, cpp = FALSE)$logLik, sparse$logLik, tolerance = 1e-6)
})
