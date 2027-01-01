# Clear errors for common mistakes in the data, the formula and the arguments

err_data <- function() {
  set.seed(1)
  phy <- ape::rcoal(10, tip.label = paste0("Genus_sp", 1:10))
  d <- expand.grid(sp = phy$tip.label, site = paste0("s", 1:4), stringsAsFactors = FALSE)
  d$x <- rnorm(40)
  d$y <- rnorm(40)
  d$pa <- rbinom(40, 1, 0.5)
  list(d = d, phy = phy)
}

test_that("species that are not in the phylogeny are listed, with a hint for spaces", {
  b <- err_data()
  d <- b$d
  d$sp <- gsub("_", " ", d$sp)
  expect_error(pglmm(y ~ x + (1 | sp__), d, cov_ranef = list(sp = b$phy)),
               "10 of the 10 levels of sp are not in the phylogeny.*spaces vs underscores")
  expect_error(pglmm(y ~ x + (1 | sp__), d, cov_ranef = list(sp = b$phy), sparse = FALSE),
               "10 of the 10 levels of sp are not in the phylogeny")
  d <- b$d
  d$sp[1:4] <- "Unknown_sp"
  expect_error(pglmm(y ~ x + (1 | sp__), d, cov_ranef = list(sp = b$phy)),
               "1 of the 11 levels of sp is not in the phylogeny of cov_ranef\\$sp: Unknown_sp\\.")
  V <- ape::vcv(b$phy)
  expect_error(pglmm(y ~ x + (1 | sp__), d, cov_ranef = list(sp = V)), "not in the covariance matrix")
})

test_that("phylogenetic terms without their phylogeny in cov_ranef", {
  b <- err_data()
  expect_error(pglmm(y ~ x + (1 | sp__), b$d, cov_ranef = list(species = b$phy)),
               "named sp in cov_ranef.*cov_ranef has species")
  expect_error(pglmm(y ~ x + (1 | sp__), b$d), "cov_ranef is empty")
  expect_error(pglmm(y ~ x + (1 | sp__), b$d, sparse = FALSE), "cov_ranef is empty")
})

test_that("responses that cannot be fitted by the family", {
  b <- err_data()
  d <- b$d
  cr <- list(sp = b$phy)
  d$zero <- 0
  d$one <- 1
  expect_error(pglmm(zero ~ x + (1 | sp__), d, "binomial", cov_ranef = cr), "0 \\(no success\\) for all")
  expect_error(pglmm(one ~ x + (1 | sp__), d, "binomial", cov_ranef = cr), "all successes")
  expect_error(pglmm(y ~ x + (1 | sp__), d, "binomial", cov_ranef = cr), "should be 0 or 1")
  expect_error(pglmm(zero ~ x + (1 | sp__), d, "poisson", cov_ranef = cr), "0 for all observations")
  # (negative binomial: an intercept of -52 and a positive log-likelihood)
  expect_error(pglmm(zero ~ x + (1 | sp__), d, "nbinomial", cov_ranef = cr), "0 for all observations")
  # infinite responses and covariates (e.g. log(0)): the sparse code returned a
  # fit of NaN, with convcode 0
  d$cnt <- rep(0:3, 10)
  for (sparse in c(TRUE, FALSE)) {
    expect_error(pglmm(log(cnt) ~ x + (1 | sp__), d, cov_ranef = cr, sparse = sparse),
                 "The response has 10 infinite values")
    expect_error(pglmm(y ~ log(cnt) + (1 | sp__), d, cov_ranef = cr, sparse = sparse),
                 "The fixed effect log\\(cnt\\) has infinite values")
  }
  expect_error(pglmm(log(cnt) ~ x + (1 | sp__), d, "poisson", cov_ranef = cr), "infinite value")
  expect_error(pglmm(y ~ x + (1 | sp__), d, "poisson", cov_ranef = cr), "zero or larger")
  expect_error(pglmm(zero ~ x + (1 | sp__), d, "binomial", cov_ranef = cr, method = "PQL"),
               "0 \\(no success\\) for all")
  # a factor (first level: failure) or logical response, as glm()
  d$f <- factor(ifelse(d$pa == 1, "yes", "no"))
  d$l <- d$pa == 1
  m <- qpglmm(pa ~ x + (1 | sp__), d, "binomial", cov_ranef = cr)
  expect_equal(qpglmm(f ~ x + (1 | sp__), d, "binomial", cov_ranef = cr)$logLik, m$logLik)
  expect_equal(qpglmm(l ~ x + (1 | sp__), d, "binomial", cov_ranef = cr)$logLik, m$logLik)
  # also with the dense PQL code ("Estimation of B failed.")
  mp <- qpglmm(pa ~ x + (1 | sp__), d, "binomial", cov_ranef = cr, method = "PQL", sparse = FALSE)
  expect_equal(qpglmm(f ~ x + (1 | sp__), d, "binomial", cov_ranef = cr, method = "PQL", sparse = FALSE)$B,
               mp$B)
  expect_equal(qpglmm(l ~ x + (1 | sp__), d, "binomial", cov_ranef = cr, method = "PQL", sparse = FALSE)$B,
               mp$B)
  # and an error for the other families
  expect_error(pglmm(f ~ x + (1 | sp__), d, cov_ranef = cr), "The response is a factor")
  expect_error(pglmm(l ~ x + (1 | sp__), d, "poisson", cov_ranef = cr), "The response is a logical")
})

test_that("grouping factors with one level, missing variables and misspelled families", {
  b <- err_data()
  d <- b$d
  cr <- list(sp = b$phy)
  d1 <- d
  d1$site <- "s1"
  expect_error(pglmm(y ~ x + (1 | sp__) + (1 | site), d1, cov_ranef = cr),
               "random term 1\\|site has a single level in the data \\(s1\\)")
  expect_error(pglmm(y ~ xx + (1 | sp__), d, cov_ranef = cr), "The variable xx of the formula is not in data")
  # variables of the environment of the formula are fine
  xenv <- d$x
  expect_equal(qpglmm(y ~ xenv + (1 | sp__), d, cov_ranef = cr)$logLik,
               qpglmm(y ~ x + (1 | sp__), d, cov_ranef = cr)$logLik)
  expect_error(pglmm(y ~ x + (1 | sp__), d, "binomal", cov_ranef = cr), "Did you mean \"binomial\"")
  expect_error(pglmm(y ~ x + (1 | sp__), d, "gama", cov_ranef = cr, bayes = TRUE),
               "not available with bayes = TRUE.*Did you mean \"Gamma\"")
})

test_that("observation-level nested terms: 1|obs not added twice, warnings when they cannot be estimated", {
  b <- err_data()
  d <- b$d
  cr <- list(sp = b$phy)
  d$cnt <- rpois(nrow(d), 3)
  d$s <- rbinom(nrow(d), 5, 0.4)
  d$f <- 5 - d$s
  # poisson and binomial with trials: 1|sp@site (one observation per cell) is
  # the observation-level term, so 1|obs is not added
  m <- suppressMessages(pglmm(cnt ~ x + (1 | sp__) + (1 | sp@site), d, "poisson", cov_ranef = cr))
  expect_false("1|obs" %in% names(m$ss))
  m <- suppressMessages(pglmm(cbind(s, f) ~ x + (1 | sp__) + (1 | sp@site), d, "binomial", cov_ranef = cr))
  expect_false("1|obs" %in% names(m$ss))
  # sp__@site does not add sp@site: 1|obs is added
  m <- suppressMessages(pglmm(cnt ~ x + (1 | sp__) + (1 | sp__@site), d, "poisson", cov_ranef = cr))
  expect_true("1|obs" %in% names(m$ss))
  # binary and gaussian data: a warning, and the term is dropped (with a message)
  expect_warning(expect_message(m <- pglmm(pa ~ x + (1 | sp__) + (1 | sp@site), d, "binomial", cov_ranef = cr),
                                "1\\|sp@site was dropped"), "cannot be estimated with binary")
  expect_false("1|sp@site" %in% names(m$ss))
  expect_equal(m$logLik, qpglmm(pa ~ x + (1 | sp__), d, "binomial", cov_ranef = cr)$logLik)
  expect_warning(expect_message(m <- pglmm(y ~ x + (1 | sp__) + (1 | site) + (1 | sp@site), d, cov_ranef = cr),
                                "was dropped"), "confounded with the residual variance")
  expect_equal(deparse(formula(m)), "y ~ x + (1 | sp__) + (1 | site)")
  # families with a dispersion parameter: a warning only (the term is kept)
  expect_warning(m <- suppressMessages(pglmm(cnt ~ x + (1 | sp__) + (1 | sp@site), d, "nbinomial", cov_ranef = cr)),
                 "dispersion parameter \\(theta\\)")
  expect_true("1|sp@site" %in% names(m$ss))
  # no warning with several observations per cell
  d2 <- rbind(d, d)
  d2$y <- rnorm(nrow(d2))
  expect_no_warning(suppressMessages(pglmm(y ~ x + (1 | sp__) + (1 | sp@site), d2, cov_ranef = cr)))
})

test_that("observation-level terms (1 | id), the name obs and binary data given with trials of 1", {
  b <- err_data()
  d <- b$d
  cr <- list(sp = b$phy)
  set.seed(4)
  d$cnt <- rpois(nrow(d), 3)
  d$id <- seq_len(nrow(d))
  # (1 | id), as in lme4: the observation-level term, so 1|obs is not added
  # (the two split the variance)
  ref <- qpglmm(cnt ~ x + (1 | sp__), d, "poisson", cov_ranef = cr)
  for (sparse in c(TRUE, FALSE)) {
    m <- qpglmm(cnt ~ x + (1 | sp__) + (1 | id), d, "poisson", cov_ranef = cr, sparse = sparse,
                method = if (sparse) "Laplace" else "PQL")
    expect_false("1|obs" %in% names(m$ss))
  }
  m <- qpglmm(cnt ~ x + (1 | sp__) + (1 | id), d, "poisson", cov_ranef = cr)
  expect_equal(m$logLik, ref$logLik, tolerance = 1e-6)
  expect_equal(unname(m$ss["1|id"]), unname(ref$ss["1|obs"]), tolerance = 1e-4)
  # gaussian: confounded with the residual, dropped with a warning
  expect_warning(expect_message(m <- pglmm(y ~ x + (1 | sp__) + (1 | id), d, cov_ranef = cr), "was dropped"),
                 "one observation for each level of id")
  expect_equal(m$logLik, qpglmm(y ~ x + (1 | sp__), d, cov_ranef = cr)$logLik)
  # ... and when it is the only random term: a clear error (not the message
  # and warning of its drop, then an error of the fitting code), also for
  # models without random terms (before the messages and errors that need them)
  expect_error(pglmm(y ~ x + (1 | id), d), "Without it, the model has no random terms")
  expect_error(pglmm(pa ~ x + (1 | id), d, "binomial"), "Without it, the model has no random terms")
  expect_error(pglmm(y ~ x, d), "no random terms")
  expect_error(pglmm(y ~ x, d, weights = rep(2, nrow(d))), "no random terms")
  expect_error(expect_no_message(pglmm(cnt ~ x, d, "poisson")), "no random terms")
  expect_error(pglmm(y ~ x, d, random.effects = list()), "no random terms")
  # the term 1|sp of 1|sp__ with one observation per species is not dropped
  d1 <- d[d$site == "s1", ]
  m <- suppressWarnings(qpglmm(y ~ x + (1 | sp__), d1, cov_ranef = cr))
  expect_true("1|sp" %in% names(m$ss))
  # a grouping variable named obs (not one level per observation) would be
  # replaced by, or named as, the term 1|obs that pglmm() adds
  d$obs <- d$sp
  for (sparse in c(TRUE, FALSE)) {
    expect_error(suppressMessages(pglmm(cnt ~ x + (1 | obs) + (1 | site), d, "poisson", sparse = sparse,
                                        method = if (sparse) "Laplace" else "PQL")),
                 "rename the variable obs")
  }
  # binary data given as cbind(y, 1 - y) or with weights of 1: no 1|obs
  m0 <- qpglmm(pa ~ x + (1 | sp__), d, "binomial", cov_ranef = cr)
  m1 <- qpglmm(cbind(pa, 1 - pa) ~ x + (1 | sp__), d, "binomial", cov_ranef = cr)
  m2 <- qpglmm(pa ~ x + (1 | sp__), d, "binomial", cov_ranef = cr, weights = rep(1, nrow(d)))
  expect_false("1|obs" %in% names(m1$ss))
  expect_false("1|obs" %in% names(m2$ss))
  expect_equal(m1$logLik, m0$logLik, tolerance = 1e-8)
  expect_equal(m2$logLik, m0$logLik, tolerance = 1e-8)
})

test_that("cov_ranef: clear errors for objects that are not phylogenies or covariance matrices", {
  b <- err_data()
  d <- b$d
  V <- ape::vcv(b$phy)
  f <- y ~ x + (1 | sp__)
  for (sparse in c(TRUE, FALSE)) {
    # ("object 'Vphy' not found" for these)
    expect_error(pglmm(f, d, cov_ranef = list(sp = c(b$phy, b$phy)), sparse = sparse),
                 "cov_ranef\\$sp has several phylogenies \\(multiPhylo\\)")
    expect_error(pglmm(f, d, cov_ranef = list(sp = as.dist(V)), sparse = sparse),
                 "distance matrix \\(dist\\), not a covariance matrix")
    expect_error(pglmm(f, d, cov_ranef = list(sp = "tree"), sparse = sparse), "of class character")
    expect_error(pglmm(f, d, cov_ranef = b$phy, sparse = sparse), "cov_ranef should be a list")
    expect_error(pglmm(f, d, cov_ranef = list(b$phy), sparse = sparse), "should have names")
    # a data frame of numbers is a matrix
    m0 <- pglmm(f, d, cov_ranef = list(sp = V), sparse = sparse)
    m1 <- pglmm(f, d, cov_ranef = list(sp = as.data.frame(V)), sparse = sparse)
    expect_equal(m1$logLik, m0$logLik)
    # elements that no term uses are ignored (the dense code gave errors)
    m2 <- pglmm(f, d, cov_ranef = list(sp = b$phy, genus = b$phy, site = diag(2)), sparse = sparse)
    expect_equal(m2$logLik, pglmm(f, d, cov_ranef = list(sp = b$phy), sparse = sparse)$logLik)
  }
})

test_that("covariance matrices that cannot be used: the cause, the levels at fault and a fix", {
  b <- err_data()
  sp <- b$phy$tip.label
  fit <- function(V, ...) suppressWarnings(pglmm(y ~ x + (1 | sp__), b$d, cov_ranef = list(sp = V), ...))
  # a phylogeny with two tips joined by branches of length zero
  tr0 <- b$phy
  tips <- which(tr0$edge[, 2] <= 10)
  sib <- tips[duplicated(tr0$edge[tips, 1])][1] # a tip whose sister is a tip
  pair <- tr0$edge[tr0$edge[, 1] == tr0$edge[sib, 1], 2]
  tr0$edge.length[tr0$edge[, 2] %in% pair] <- 0
  expect_error(fit(tr0), paste0("phylogeny of variable sp.*", tr0$tip.label[pair[1]], " and ",
                                tr0$tip.label[pair[2]], ".*branches of length zero"))
  expect_error(fit(tr0, sparse = FALSE), "branches of length zero")
  # identical trait values
  s <- setNames(c(1, 1, 2:9), sp)
  expect_error(fit(exp(-abs(outer(s, s, "-")))),
               paste0(sp[1], " and ", sp[2], ".*same trait values.*diag\\(V\\).*not positive definite"))
  # fewer traits than species
  tt <- matrix(rnorm(20), 10, dimnames = list(sp, NULL))
  expect_error(fit(tcrossprod(tt)), "exact combinations of other levels.*T %\\*% t\\(T\\)")
  # not a covariance matrix (e.g. edited by hand)
  V <- diag(10)
  dimnames(V) <- list(sp, sp)
  V[1:3, 1:3] <- c(1, 0.9, 0.1, 0.9, 1, 0.9, 0.1, 0.9, 1)
  expect_error(fit(V), "not a valid covariance matrix.*nearPD")
  # not symmetric, missing values and zero variances
  V2 <- diag(10)
  dimnames(V2) <- list(sp, sp)
  V2[1:3, 1:3] <- c(1, 0.9, 0.1, 0.9, 1, 0.9, 0.1, 0.9, 1)
  V2[2, 5] <- 0.3
  expect_error(fit(V2), "not symmetric")
  # also when the matrix would pass the test of positive definiteness, which
  # uses only its upper triangle
  V5 <- diag(10) + 0.5
  dimnames(V5) <- list(sp, sp)
  V5[1, 2] <- 0.6
  expect_true(pglmm_is_pd(V5))
  ab <- rownames(V5)[1:2] # named in either order (the matrix is reordered to the levels)
  expect_error(fit(V5), paste0("not symmetric: the value for (", ab[1], " and ", ab[2], "|",
                               ab[2], " and ", ab[1], ") "))
  V3 <- ape::vcv(b$phy)
  V3[4, 4] <- 0
  expect_error(fit(V3), paste0("variance \\(diagonal value\\) of ", sp[4]))
  V3 <- ape::vcv(b$phy)
  V3[4, 5] <- V3[5, 4] <- NA
  expect_error(fit(V3), "missing or infinite values")
  # the suggested fix works
  V4 <- tcrossprod(tt)
  expect_s3_class(fit(V4 + diag(1e-6 * mean(diag(V4)), nrow(V4))), "communityPGLMM")
})

test_that("clear errors and checks of inputs", {
  set.seed(1)
  phy <- ape::rcoal(20, tip.label = paste0("sp", 1:20))
  d <- expand.grid(sp = phy$tip.label, site = paste0("s", 1:6))
  d$x <- rnorm(nrow(d))
  d$x2 <- 2 * d$x
  d$y <- rnorm(nrow(d)) + rnorm(20)[as.integer(d$sp)]
  cr <- list(sp = phy)
  # rank-deficient fixed effects
  expect_error(qpglmm(y ~ x + x2 + (1 | sp__) + (1 | site), d, cov_ranef = cr), "\"x2\" is a linear")
  expect_error(qpglmm(y ~ x + x2 + (1 | sp) + (1 | site), d, family = "gaussian", sparse = FALSE),
               "not identifiable")
  # complete separation
  d$yb <- as.numeric(d$x > 0)
  # (there is no finite estimate: an error, or a warning about the standard
  # errors, depending on where the optimizer stops)
  messages <- character(0)
  tryCatch(
    withCallingHandlers(suppressMessages(pglmm(yb ~ x + (1 | sp__) + (1 | site), d, family = "binomial", cov_ranef = cr)),
                        warning = function(w) {
                          messages <<- c(messages, conditionMessage(w))
                          invokeRestart("muffleWarning")
                        }),
    error = function(e) messages <<- c(messages, conditionMessage(e))
  )
  expect_true(any(grepl("complete separation", messages)))
  # s2.init with one value per term
  expect_error(qpglmm(y ~ 1 + (1 | sp__) + (1 | site), d, cov_ranef = cr, s2.init = c(1, 2)),
               "one value per random term")
  # rows with missing weights are dropped
  w <- runif(nrow(d), 0.5, 2)
  w[3] <- NA
  m <- qpglmm(y ~ 1 + (1 | sp__) + (1 | site), d, cov_ranef = cr, weights = w)
  expect_equal(nrow(m$X), nrow(d) - 1)
  m2 <- qpglmm(y ~ 1 + (1 | sp__) + (1 | site), d[-3, ], cov_ranef = cr, weights = w[-3])
  expect_equal(m$logLik, m2$logLik)
  # pglmm_profile_LRT() needs the terms to test
  expect_error(pglmm_profile_LRT(m), "re.number must give")
  expect_error(pglmm_profile_LRT(m, 4), "re.number must give")
})

test_that("rows with missing values: a message, and the numbers in the summary", {
  set.seed(9)
  phy <- ape::rcoal(10, tip.label = paste0("sp", 1:10))
  d <- data.frame(sp = rep(paste0("sp", 1:10), 6), site = rep(paste0("s", 1:6), each = 10))
  d$x <- rnorm(60)
  d$y <- rnorm(60)
  d$x[1:3] <- NA
  d$y[5] <- NA
  expect_message(m <- pglmm(y ~ x + (1 | sp__) + (1 | site), d, cov_ranef = list(sp = phy), REML = TRUE),
                 "4 rows of the data with missing values \\(in y, x\\) were not used")
  expect_output(print(m), "Number of observations: 56; groups: sp, 10; site, 6")
  # no message without missing values
  m0 <- quiet(pglmm(y ~ 1 + (1 | sp__) + (1 | site), d[-c(1:3, 5), ], cov_ranef = list(sp = phy), REML = TRUE))
  expect_no_message(pglmm(y ~ 1 + (1 | sp) + (1 | site), d[-c(1:3, 5), ], REML = TRUE))
  # anova() says that it refits by ML, once (not the message of the refits)
  expect_message(anova(m0, m), "refitting model\\(s\\) with ML")
  msgs <- testthat::capture_messages(anova(m0, m))
  expect_length(msgs, 1)
  # missing weights, with random.effects lists
  w <- rep(1, 60)
  w[10] <- NA
  expect_message(pglmm(y ~ 1 + (1 | sp) + (1 | site), d[-c(1:3, 5), ], weights = w[-c(1:3, 5)], REML = TRUE),
                 "1 row of the data with missing values \\(in weights\\) was not used")
  re <- list(sp = list(1, sp = factor(d$sp), covar = diag(10)))
  expect_message(pglmm(y ~ x, d, random.effects = re, REML = TRUE), "4 rows of the data")
  # pglmm_compare(): the tips are dropped
  dc <- data.frame(y = rnorm(10), x = rnorm(10), row.names = phy$tip.label)
  dc$x[2:3] <- NA
  expect_message(z <- pglmm_compare(y ~ x, data = dc, phy = phy, REML = TRUE),
                 "their species were dropped from the phylogeny")
  expect_output(print(z), "Number of species: 8")
})

test_that("s2.init and B.init are checked once, and variances of 0 are moved away from 0", {
  set.seed(1)
  d <- data.frame(sp = factor(rep(letters[1:10], each = 6)), site = factor(rep(1:6, 10)))
  d$x <- rnorm(60)
  d$y <- d$x + rnorm(10)[d$sp] + rnorm(60)
  expect_error(pglmm(y ~ x + (1 | sp), d, B.init = c(1, 2, 3)),
               "one value per fixed effect \\(2: \\(Intercept\\), x\\); it has 3")
  expect_error(pglmm(y ~ x + (1 | sp), d, s2.init = -1), "finite, non-negative")
  expect_error(pglmm(y ~ x + (1 | sp), d, s2.init = NA), "finite, non-negative")
  expect_error(pglmm(y ~ x + (1 | sp), d, s2.init = "a"), "finite, non-negative")
  # the dense code started at a variance of 0 stayed there
  m0 <- quiet(pglmm(y ~ x + (1 | sp) + (1 | site), d, sparse = FALSE, s2.init = 0))
  m1 <- quiet(pglmm(y ~ x + (1 | sp) + (1 | site), d, sparse = FALSE))
  expect_equal(m0$s2r, m1$s2r, tolerance = 1e-5)
  expect_gt(m0$s2r[1], 0.5)
  # one value or one per random term (and for gaussian models, optionally the
  # residual variance, as ss^2 of a fit), also with the dense code (which
  # recycled or cut other lengths)
  for (sparse in c(TRUE, FALSE)) {
    expect_error(pglmm(y ~ x + (1 | sp) + (1 | site), d, sparse = sparse, s2.init = c(0.1, 0.2, 0.3, 0.4)),
                 "one value per random term \\(2\\) \\(or 3 values.*it has 4")
    m3 <- quiet(pglmm(y ~ x + (1 | sp) + (1 | site), d, sparse = sparse, s2.init = m1$ss^2))
    expect_equal(m3$s2r, m1$s2r, tolerance = 1e-4)
  }
  d$cnt <- rpois(60, 3)
  expect_error(quiet(pglmm(cnt ~ x + (1 | sp) + (1 | site), d, "poisson", method = "PQL", sparse = FALSE,
                           s2.init = c(0.1, 0.2, 0.3, 0.4))), "one value per random term \\(3\\)")
})

test_that("levels of the fixed effects whose responses are all 0 (or all successes) are named", {
  set.seed(1)
  d <- data.frame(sp = factor(rep(letters[1:10], each = 6)), site = factor(rep(paste0("s", 1:6), 10)))
  d$x <- rnorm(60)
  d$cnt <- rpois(60, exp(0.5 + d$x + rnorm(10)[d$sp]))
  d$cnt[d$site == "s3"] <- 0
  d$b <- rbinom(60, 1, 0.5)
  d$b[d$site == "s3"] <- 1
  expect_error(pglmm(cnt ~ x + site + (1 | sp), d, family = "poisson"), "site = s3 \\(all 0\\)")
  expect_error(pglmm(cnt ~ x + site + (1 | sp), d, family = "poisson", method = "PQL"), "site = s3")
  expect_error(pglmm(b ~ x + site + (1 | sp), d, family = "binomial"),
               "site = s3 \\(all successes\\)")
  # as a random term
  expect_no_error(suppressWarnings(suppressMessages(pglmm(cnt ~ x + (1 | site) + (1 | sp), d,
                                                          family = "poisson"))))
  # a factor only in an interaction (slopes by level) has finite estimates
  d$hab <- factor(rep(c("a", "b", "c"), 20))
  d$cnt3 <- d$cnt
  d$cnt3[d$hab == "a"] <- 0
  m <- suppressMessages(pglmm(cnt3 ~ x + hab:x + (1 | sp), d, family = "poisson"))
  expect_true(all(is.finite(m$B)))
})

test_that("clear errors: non-integer successes, zero-inflated binomial, level of intervals", {
  set.seed(1)
  d <- data.frame(sp = factor(rep(letters[1:10], each = 6)), x = rnorm(60), p = runif(60))
  d$y <- d$x + rnorm(60)
  expect_no_warning(expect_error(pglmm(p ~ x + (1 | sp), d, family = "binomial", weights = rep(3, 60)),
                                 "should be integers"))
  # (zero-inflated binomial models are also fitted with bayes = FALSE: the check
  # of binomial responses)
  expect_error(pglmm(p ~ x + (1 | sp), d, family = "zeroinflated.binomial"), "should be integers")
  m <- suppressMessages(pglmm(y ~ x + (1 | sp), d))
  expect_error(predict(m, interval = "confidence", level = 2), "between 0 and 1")
  # a covariance matrix that is standardized silently
  V <- ape::vcv(ape::rcoal(10, tip.label = letters[1:10])) * 3
  expect_no_warning(suppressMessages(pglmm(y ~ x + (1 | sp__), d, cov_ranef = list(sp = V), sparse = FALSE)))
})

test_that("formulas given as strings, misspelled families with weights, a phylogeny as family", {
  b <- err_data()
  d <- b$d
  cr <- list(sp = b$phy)
  # ("No random terms specified, use lm or glm instead")
  m <- pglmm("y ~ x + (1 | sp__)", d, cov_ranef = cr)
  expect_equal(m$logLik, pglmm(y ~ x + (1 | sp__), d, cov_ranef = cr)$logLik)
  # the family is checked first ("weights of binomail models need method = 'Laplace'")
  expect_error(pglmm(pa ~ x + (1 | sp__), d, "binomail", cov_ranef = cr, weights = rep(2, nrow(d))),
               "Did you mean \"binomial\"")
  # a phylogeny in third position ("Was the data frame given as the second argument?")
  expect_error(pglmm(y ~ x + (1 | sp__), d, b$phy), "Was a phylogeny given as the third argument")
  # pglmm_compare(): a formula as a string
  dc <- data.frame(x = rnorm(10), row.names = b$phy$tip.label)
  dc$y <- dc$x + rnorm(10)
  expect_equal(pglmm_compare("y ~ x", data = dc, phy = b$phy)$B, pglmm_compare(y ~ x, data = dc, phy = b$phy)$B)
})

test_that("repulsion of the wrong length names the terms, and unrooted phylogenies give a warning", {
  b <- err_data()
  d <- b$d
  cr <- list(sp = b$phy)
  # ("The number of repulsion terms specified is not correct: please double check")
  expect_error(pglmm(y ~ x + (1 | sp__) + (1 | sp__@site), d, cov_ranef = cr, repulsion = c(TRUE, FALSE)),
               "one value per phylogenetic variable of the nested terms \\(1: sp__ of 1\\|sp__@site\\); it has 2")
  # an unrooted phylogeny (not ultrametric, basal trichotomy): its basal node
  # is the root (no warning before)
  set.seed(2)
  tr <- ape::unroot(ape::rtree(length(b$phy$tip.label), tip.label = b$phy$tip.label))
  expect_false(ape::is.rooted(tr))
  expect_warning(pglmm(y ~ x + (1 | sp__), d, cov_ranef = list(sp = tr)), "phylogeny of sp is unrooted")
  expect_warning(pglmm_compare(y ~ x, data = data.frame(x = rnorm(length(tr$tip.label)), y = rnorm(length(tr$tip.label)),
                                                        row.names = tr$tip.label), phy = tr),
                 "phylogeny of sp is unrooted")
  # rooted or ultrametric phylogenies (e.g. with a basal polytomy): no warning
  expect_no_warning(pglmm(y ~ x + (1 | sp__), d, cov_ranef = list(sp = ape::root(tr, 1, resolve.root = TRUE))))
  poly <- ape::read.tree(text = paste0("((Genus_sp1:1,Genus_sp2:1):2,(Genus_sp3:1,Genus_sp4:1):2,",
                                        "(Genus_sp5:2,(Genus_sp6:1,Genus_sp7:1):1):1,",
                                        "(Genus_sp8:1,(Genus_sp9:0.5,Genus_sp10:0.5):0.5):2);"))
  expect_false(ape::is.rooted(poly))
  expect_no_warning(pglmm(y ~ x + (1 | sp__), d, cov_ranef = list(sp = poly)))
})

test_that("complete separation by a covariate gives a warning (huge standard errors)", {
  set.seed(1)
  d <- data.frame(g = factor(rep(1:10, each = 20)), x = rnorm(200))
  d$y <- as.numeric(d$x > 0)
  expect_warning(suppressMessages(pglmm(y ~ x + (1 | g), d, family = "binomial")),
                 "complete separation")
})

test_that("groups with responses at a bound are named, also combinations of levels", {
  set.seed(1)
  d <- expand.grid(rep = 1:20, sex = c("female", "male"), region = c("back", "belly", "crown"))
  d$g <- factor(rep(1:10, length.out = nrow(d)))
  d$y <- rep(0:1, length.out = nrow(d))
  f <- y ~ region * sex + (1 | g)
  expect_identical(pglmm_extreme_levels(f, d, "binomial", interactions = TRUE), character(0))
  d$y[d$sex == "female" & d$region == "back"] <- 0
  d$y[d$sex == "male" & d$region == "crown"] <- 1
  # (only the levels of the main effects stop pglmm() before the fit)
  expect_identical(pglmm_extreme_levels(f, d, "binomial"), character(0))
  back <- "region = back and sex = female (all 0)"
  expect_identical(pglmm_extreme_levels(f, d, "binomial", interactions = TRUE),
                   c(back, "region = crown and sex = male (all successes)"))
  # counts: only zeros are at a bound; no interaction in the model: finite estimates
  expect_identical(pglmm_extreme_levels(f, d, "poisson", interactions = TRUE), back)
  expect_identical(pglmm_extreme_levels(y ~ region + sex + (1 | g), d, "binomial", interactions = TRUE), character(0))
  expect_identical(pglmm_extreme_levels(y ~ 1 + (1 | g), d, "binomial", interactions = TRUE), character(0))
  # a level is not repeated for its combinations
  d$y[d$region == "back"] <- 0
  expect_identical(pglmm_extreme_levels(f, d, "binomial", interactions = TRUE)[1:2],
                   c("region = back (all 0)", "region = crown and sex = male (all successes)"))
  # in the error or the warning of pglmm() (it depends on where the optimizer stops)
  d$y <- rep(0:1, length.out = nrow(d))
  d$y[d$sex == "female" & d$region == "back"] <- 0
  messages <- character(0)
  tryCatch(
    withCallingHandlers(suppressMessages(pglmm(f, d, family = "binomial")), warning = function(w) {
      messages <<- c(messages, conditionMessage(w))
      invokeRestart("muffleWarning")
    }),
    error = function(e) messages <<- c(messages, conditionMessage(e))
  )
  expect_true(any(grepl(back, messages, fixed = TRUE)))
  # also when the optimizer stops at a large finite estimate, without huge standard errors
  # (whatever the way the fit ends on this computer)
  for (k in c(33, 57, 58, 184)) {
    set.seed(k)
    n <- sample(c(10, 20, 30), 1)
    e <- expand.grid(rep = seq_len(n), sex = c("female", "male"), region = c("back", "belly", "crown"))
    e$g <- factor(rep(1:10, length.out = nrow(e)))
    e$y <- if (k %% 2) rep(0:1, length.out = nrow(e)) else rbinom(nrow(e), 1, 0.5)
    e$y[e$sex == "female" & e$region == "back"] <- 0
    e <- e[sample(nrow(e)), ]
    messages <- character(0)
    tryCatch(
      withCallingHandlers(suppressMessages(pglmm(f, e, family = if (k %% 3) "binomial" else "poisson")),
                          warning = function(w) {
                            messages <<- c(messages, conditionMessage(w))
                            invokeRestart("muffleWarning")
                          }),
      error = function(e) messages <<- c(messages, conditionMessage(e))
    )
    expect_true(any(grepl(back, messages, fixed = TRUE)), info = k)
  }
})

test_that("responses of the wrong type, no complete rows and duplicated tip labels give clear errors", {
  b <- err_data()
  d <- b$d
  cr <- list(sp = b$phy)
  d$ch <- rep(c("a", "b"), length.out = nrow(d))
  d$c1 <- 2
  d$na <- NA_real_
  d$nonint <- seq(0.5, 5, length.out = nrow(d))
  # (character responses were coerced to NA, with a warning: an error or a fit
  # of the other rows)
  for (fam in c("gaussian", "binomial", "poisson")) {
    expect_error(pglmm(ch ~ x + (1 | sp__), d, fam, cov_ranef = cr), "character vector")
  }
  expect_error(pglmm(cbind(y, x) ~ 1 + (1 | sp__), d, cov_ranef = cr), "matrix of 2 columns")
  expect_error(pglmm(na ~ x + (1 | sp__), d, cov_ranef = cr), "None of the 40 rows")
  # (standard errors of 0, without a message)
  expect_error(pglmm(c1 ~ x + (1 | sp__), d, cov_ranef = cr), "2 for all observations")
  # (one warning, not one per observation)
  w <- character(0)
  withCallingHandlers(suppressMessages(pglmm(nonint ~ x + (1 | sp__), d, "poisson", cov_ranef = cr)),
                      warning = function(x) {
                        w <<- c(w, conditionMessage(x))
                        invokeRestart("muffleWarning")
                      })
  expect_length(grep("non-integer", w), 1)
  # duplicated tip labels (the rows were matched to the first of them)
  phy <- b$phy
  phy$tip.label[2] <- phy$tip.label[1]
  expect_error(pglmm(y ~ x + (1 | sp__), d, cov_ranef = list(sp = phy)), "1 duplicated tip label")
  V <- ape::vcv(phy)
  expect_error(pglmm(y ~ x + (1 | sp__), d, cov_ranef = list(sp = V)), "1 duplicated row name")
  dc <- data.frame(y = rnorm(9), row.names = unique(phy$tip.label))
  expect_error(pglmm_compare(y ~ 1, phy = phy, data = dc), "phy has 1 duplicated tip label")
})

test_that("gaussian models with no more observations than fixed effects give a clear error", {
  # (the sparse code returned a residual variance of -Inf and a log-likelihood
  # of -1e10 with REML, an unbounded one with ML; the dense code "Estimation of
  # B failed")
  b <- err_data()
  cr <- list(sp = b$phy)
  for (args in list(list(), list(REML = FALSE), list(sparse = FALSE))) {
    expect_error(quiet(do.call(pglmm, c(list(y ~ x + (1 | sp__), b$d[1:2, ], cov_ranef = cr), args))),
                 "2 observations and 2 fixed effects: gaussian models need more observations")
  }
  expect_true(is.finite(qpglmm(y ~ x + (1 | sp__), b$d[1:5, ], cov_ranef = cr)$logLik))
  # and never a log-likelihood from the value of the likelihood where it
  # cannot be evaluated (1e10)
  local_mocked_bindings(pglmm_sparse_LL_value = function(...) 1e10)
  expect_error(qpglmm(y ~ x + (1 | sp__), b$d, cov_ranef = cr),
               "The likelihood of the gaussian model could not be evaluated")
})

test_that("the dense code (PQL) checks the response of the family, as the sparse code", {
  # (it failed inside glm(), "y values must be 0 <= y <= 1", or solve(),
  # "solution not found")
  b <- err_data()
  d <- b$d
  cr <- list(sp = b$phy)
  d$two <- ifelse(d$pa == 1, 2, 0)
  d$half <- d$pa
  d$half[1] <- 0.5
  d$neg <- rpois(40, 2)
  d$neg[1] <- -1
  d$zero <- 0
  for (sparse in c(TRUE, FALSE)) {
    pql <- function(f, family) pglmm(f, d, family, cov_ranef = cr, method = "PQL", sparse = sparse)
    expect_error(pql(two ~ x + (1 | sp__), "binomial"), "should be 0 or 1")
    expect_error(pql(half ~ x + (1 | sp__), "binomial"), "should be integers")
    expect_error(pql(neg ~ x + (1 | sp__), "poisson"), "needs counts \\(zero or larger\\)")
    expect_error(pql(zero ~ x + (1 | sp__), "binomial"), "0 \\(no success\\) for all")
    expect_error(pql(zero ~ x + (1 | sp__), "poisson"), "The response is 0 for all observations")
  }
})

test_that("constant Gamma and beta responses give a clear error", {
  # (the dispersion went to its bound: shape or phi 1e8, logLik +890)
  b <- err_data()
  d <- b$d
  d$two <- 2
  d$p4 <- 0.4
  expect_error(qpglmm(two ~ x + (1 | sp__), d, "Gamma", cov_ranef = list(sp = b$phy)),
               "The response is 2 for all observations")
  expect_error(qpglmm(p4 ~ x + (1 | sp__), d, "beta", cov_ranef = list(sp = b$phy)),
               "The response is 0.4 for all observations")
})

test_that("clear errors for NA flags, y ~ ., (0 | g) and variables that are functions", {
  set.seed(1)
  d <- data.frame(y = rnorm(40), x = rnorm(40), sp = rep(letters[1:8], 5),
                  site = rep(LETTERS[1:5], each = 8))
  expect_error(pglmm(y ~ x + (1 | sp), d, REML = NA), "REML must be TRUE or FALSE")
  expect_error(pglmm(y ~ x + (1 | sp), d, bayes = NA), "bayes must be TRUE or FALSE")
  expect_error(pglmm(y ~ x + (1 | sp@site), d, repulsion = NA), "repulsion must be TRUE or FALSE")
  expect_error(pglmm(y ~ t + (1 | sp), d), "The variable t of the formula is not in data")
  expect_error(pglmm(y ~ . + (1 | sp), d), "Formulas with \\. .* are not supported")
  expect_error(pglmm(y ~ x + (0 | sp), d), "Random terms without an intercept")
})

test_that("method in any case, optimizer = \"nlminb\", deviance() of PQL fits", {
  set.seed(3)
  d <- data.frame(sp = rep(paste0("sp", 1:10), 6), site = rep(paste0("s", 1:6), each = 10))
  d$y <- rnorm(60, sd = 2)
  d$cnt <- rpois(60, 3)
  m1 <- pglmm(cnt ~ 1 + (1 | sp) + (1 | site), d, family = "poisson", method = "laplace")
  expect_true(pglmm_is_laplace(m1))
  expect_error(pglmm(cnt ~ 1 + (1 | sp), d, family = "poisson", method = "lapl"), "should be one of")
  mp <- pglmm(cnt ~ 1 + (1 | sp) + (1 | site), d, family = "poisson", method = "pql")
  expect_true(pglmm_is_pql(mp))
  expect_warning(deviance(mp), "working response")
  m <- pglmm(y ~ 1 + (1 | sp) + (1 | site), d)
  expect_equal(pglmm(y ~ 1 + (1 | sp) + (1 | site), d, optimizer = "nlminb")$logLik, m$logLik)
  md <- pglmm(y ~ 1 + (1 | sp) + (1 | site), d, sparse = FALSE, optimizer = "nlminb")
  expect_equal(md$logLik, m$logLik, tolerance = 1e-6)
})

test_that("conditions have phyr classes and name the function the user called", {
  d <- data.frame(sp = rep(paste0("sp", 1:5), 4), site = rep(1:4, each = 5), y = rnorm(20))
  f <- function() pglmm(y ~ 1 + (1 | sp) + (1 | nosuch), data = d)
  e <- tryCatch(f(), error = identity)
  expect_s3_class(e, "phyr_error")
  expect_identical(conditionCall(e), quote(pglmm()))
  d$y[1] <- NA
  expect_message(pglmm(y ~ 1 + (1 | sp), data = d), class = "phyr_message_rows_dropped")
  d$cnt <- rpois(20, 2)
  expect_message(pglmm(cnt ~ 1 + (1 | sp), data = d, family = "poisson", method = "PQL",
                       add.obs.re = TRUE), class = "phyr_message_obs_term")
  # species of the phylogeny without data
  s <- err_data()
  expect_warning(suppressMessages(pglmm(y ~ 1 + (1 | sp__), s$d[s$d$sp != "Genus_sp1", ],
                                                    cov_ranef = list(sp = s$phy))),
                 class = "phyr_warning_species_dropped")
  # all the conditions of phyr have the base classes
  expect_warning(suppressMessages(pglmm(y ~ 1 + (1 | sp__), s$d[s$d$sp != "Genus_sp1", ],
                                        cov_ranef = list(sp = s$phy))),
                 class = "phyr_warning")
  expect_message(pglmm(y ~ 1 + (1 | sp), data = d), class = "phyr_message")
})

test_that("the messages of common mistakes, in full", {
  s <- err_data()
  d <- s$d
  phy <- s$phy
  # species written with spaces in the data, with underscores in the phylogeny
  d2 <- d
  d2$sp <- sub("_", " ", d2$sp)
  expect_snapshot(pglmm(y ~ x + (1 | sp__), d2, cov_ranef = list(sp = phy)), error = TRUE)
  # a phylogenetic term without its phylogeny
  expect_snapshot(pglmm(y ~ x + (1 | sp__), d), error = TRUE)
  # a covariance matrix without the names of the species
  expect_snapshot(pglmm(y ~ x + (1 | sp__), d, cov_ranef = list(sp = unname(ape::vcv(phy)))), error = TRUE)
  # a response that the family cannot fit
  expect_snapshot(pglmm(x ~ 1 + (1 | sp__), d, family = "binomial", cov_ranef = list(sp = phy)), error = TRUE)
  # data with no rows
  expect_snapshot(pglmm(y ~ x + (1 | sp__), d[0, ], cov_ranef = list(sp = phy)), error = TRUE)
})

test_that("the data are checked first, with clear messages", {
  set.seed(1)
  phy <- ape::rcoal(6, tip.label = paste0("sp", 1:6))
  d <- data.frame(sp = rep(paste0("sp", 1:6), 4), site = rep(paste0("s", 1:4), each = 6), x = rnorm(24))
  d$y <- d$x + rnorm(24)
  f <- y ~ x + (1 | sp__) + (1 | site)
  expect_error(pglmm(f, d[0, ], cov_ranef = list(sp = phy)), "`data` has no rows")
  expect_error(pglmm(f, as.matrix(d), cov_ranef = list(sp = phy)), "should be a data frame")
  d2 <- d
  d2$x <- NA
  expect_error(pglmm(f, d2, cov_ranef = list(sp = phy)), "None of the 24 rows")
  V <- ape::vcv(phy)
  dimnames(V) <- NULL
  expect_error(pglmm(f, d, cov_ranef = list(sp = V)), "has no row and column names")
  d2 <- d
  d2$sp <- as.integer(factor(d2$sp))
  expect_error(pglmm(f, d2, cov_ranef = list(sp = phy)), "levels of sp are numbers")
  d2 <- d
  d2$sp <- sub("sp", "sp ", d2$sp)
  for (sparse in c(TRUE, FALSE)) {
    expect_error(pglmm(f, d2, cov_ranef = list(sp = phy), sparse = sparse), "only in spaces")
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

test_that("smooth terms of mgcv: an error that suggests ns(), which works", {
  p <- sim_pglmm_data(nsp = 15, nsite = 5, seed = 3)
  d <- p$d
  expect_error(pglmm(y ~ s(x) + (1 | sp), data = d), "splines::ns(x, 3)", fixed = TRUE)
  expect_error(pglmm(y ~ s(x), data = d), "s(x) are not available", fixed = TRUE)
  # (as text: R CMD check looks for mgcv:: in the code of the tests)
  expect_error(pglmm(as.formula("y ~ mgcv::te(x, n) + (1 | sp)"), data = d), "not available")
  expect_error(pglmm(cnt ~ x + (1 | sp), data = d, family = "poisson", ziformula = ~ s(x)), "not available")
  one <- d[!duplicated(d$sp), ]
  rownames(one) <- one$sp
  expect_error(pglmm_compare(y ~ s(x), data = one, phy = p$phy), "splines::ns(x, 3)", fixed = TRUE)
  # (another function s() of the user)
  s <- function(z) z^2
  expect_equal(logLik(qpglmm(y ~ s(x) + (1 | sp), data = d)), logLik(qpglmm(y ~ I(x^2) + (1 | sp), data = d)))
  # the basis of ns() for new data is that of the fit
  m <- qpglmm(y ~ splines::ns(x, 3) + (1 | sp__), data = d, cov_ranef = list(sp = p$phy))
  expect_equal(predict(m, newdata = d[1:4, ]), predict(m)[1:4, , drop = FALSE], tolerance = 1e-8, ignore_attr = TRUE)
})

test_that("clear errors: formulas without a response, missing covariates of random.effects", {
  set.seed(1)
  phy <- ape::rcoal(20)
  d <- data.frame(x = rnorm(20), y = rnorm(20), g = gl(5, 4), row.names = phy$tip.label)
  expect_error(pglmm(~ x + (1 | g), data = d), "no response")
  expect_error(pglmm_compare(~ x, data = d, phy = phy), "no response")
  z <- replace(d$x, 2, NA)
  expect_error(pglmm(y ~ x, data = d, random.effects = list(list(z, g = d$g, covar = diag(5)))), "missing values")
  # a covariance matrix with the names of its rows only
  V <- diag(5) + 0.2
  ref <- qpglmm(y ~ x, data = d, random.effects = list(list(1, g = d$g, covar = V)))
  rownames(V) <- 1:5
  expect_equal(qpglmm(y ~ x, data = d, random.effects = list(list(1, g = d$g, covar = V)))$logLik, ref$logLik)
})

test_that("rm_sp_noobs() and rm_site_noobs() keep the species and sites with missing values", {
  m <- rbind(a = c(s1 = NA, s2 = 0, s3 = 1), b = c(0, 0, 2), c = 0)
  expect_equal(colnames(rm_sp_noobs(m)), c("s1", "s3"))
  expect_equal(rownames(rm_site_noobs(m)), c("a", "b"))
})
