# Random terms of the formula: checks and missing values, for all code paths

formula_data <- function() {
  set.seed(1)
  nsp <- 12
  nsite <- 6
  phy <- ape::rcoal(nsp, tip.label = paste0("s", seq_len(nsp)))
  d <- expand.grid(sp = paste0("s", seq_len(nsp)), site = paste0("t", seq_len(nsite)),
                   stringsAsFactors = FALSE)
  d$x <- rnorm(nrow(d))
  d$z <- rnorm(nrow(d))
  d$f <- factor(sample(c("a", "b", "c"), nrow(d), TRUE))
  d$y <- 1 + 0.5 * d$x + rnorm(nsp)[match(d$sp, phy$tip.label)] + rnorm(nrow(d))
  d$cnt <- rpois(nrow(d), 3)
  d$succ <- rbinom(nrow(d), 5, 0.4)
  d$fail <- 5 - d$succ
  list(d = d, phy = phy)
}

# estimates of two fits
expect_same_fit <- function(a, b) {
  expect_equal(nrow(a$X), nrow(b$X))
  expect_equal(a$B, b$B, tolerance = 1e-6)
  expect_equal(a$s2r, b$s2r, tolerance = 1e-6)
  expect_equal(a$s2n, b$s2n, tolerance = 1e-6)
  expect_equal(a$logLik, b$logLik, tolerance = 1e-6)
}

test_that("random slopes need numeric covariates that are columns of data", {
  s <- formula_data()
  s$d$fc <- as.character(s$d$f)
  for (sp in c(TRUE, FALSE)) {
    expect_error(pglmm(y ~ x + (f | sp), s$d, cov_ranef = list(sp = s$phy), sparse = sp),
                 "not numeric \\(class factor\\)")
    expect_error(pglmm(y ~ x + (fc | sp), s$d, cov_ranef = list(sp = s$phy), sparse = sp),
                 "not numeric \\(class character\\)")
    expect_error(pglmm(y ~ x + (log(abs(x)) | sp), s$d, cov_ranef = list(sp = s$phy), sparse = sp),
                 "must be a column of data \\(e.g. compute it")
  }
})

test_that("random terms with unknown or unsupported grouping variables stop clearly", {
  s <- formula_data()
  for (sp in c(TRUE, FALSE)) {
    expect_error(pglmm(y ~ x + (1 | spp__), s$d, cov_ranef = list(sp = s$phy), sparse = sp),
                 "grouping variable spp of the random term \\(1 \\| spp__\\) is not in the data")
    expect_error(pglmm(y ~ x + (1 | sp@sitee), s$d, cov_ranef = list(sp = s$phy), sparse = sp),
                 "grouping variable sitee")
    # (one covariate: test-pglmm-correlated.R)
    expect_error(pglmm(y ~ x + (x + eff | sp), s$d, cov_ranef = list(sp = s$phy), sparse = sp),
                 "\\(x1 \\+ x2 \\|\\| sp\\)")
  }
})

test_that("interactions of grouping factors (lme4) are nested terms", {
  s <- formula_data()
  # two observations per species and site (with one, 1|sp@site of gaussian
  # data is confounded with the residual variance, and is dropped)
  s$d <- rbind(s$d, transform(s$d, y = y + rnorm(nrow(s$d))))
  for (sp in c(TRUE, FALSE)) {
    b <- qpglmm(y ~ x + (1 | sp__) + (1 | sp@site), s$d, cov_ranef = list(sp = s$phy), sparse = sp)
    a <- qpglmm(y ~ x + (1 | sp__) + (1 | sp:site), s$d, cov_ranef = list(sp = s$phy), sparse = sp)
    expect_same_fit(a, b)
    expect_true("1|sp@site" %in% names(a$s2n))
    # the same term twice is fitted once
    a <- qpglmm(y ~ x + (1 | sp__) + (1 | sp:site) + (1 | sp@site), s$d, cov_ranef = list(sp = s$phy),
            sparse = sp)
    expect_same_fit(a, b)
    # 1 | site/sp is 1 | site + 1 | sp:site
    a <- qpglmm(y ~ x + (1 | site/sp), s$d, sparse = sp)
    b <- qpglmm(y ~ x + (1 | site) + (1 | sp@site), s$d, sparse = sp)
    expect_same_fit(a, b)
  }
  # Laplace
  a <- qpglmm(cnt ~ x + (1 | sp__) + (1 | site:sp), s$d, family = "poisson", cov_ranef = list(sp = s$phy))
  b <- qpglmm(cnt ~ x + (1 | sp__) + (1 | site@sp), s$d, family = "poisson", cov_ranef = list(sp = s$phy))
  expect_same_fit(a, b)
})

test_that("a term included by a phylogenetic term is dropped, not fitted twice", {
  s <- formula_data()
  for (sp in c(TRUE, FALSE)) {
    expect_message(
      a <- pglmm(y ~ x + (1 | sp) + (1 | sp__), s$d, cov_ranef = list(sp = s$phy), sparse = sp),
      "\\(1 \\| sp\\) is dropped"
    )
    b <- qpglmm(y ~ x + (1 | sp__), s$d, cov_ranef = list(sp = s$phy), sparse = sp)
    expect_named(a$s2r, c("1|sp", "1|sp__"))
    expect_same_fit(a, b)
  }
  # also for slopes; (1 | site) is kept
  a <- qpglmm(y ~ x + (x | sp) + (x | sp__) + (1 | site), s$d, cov_ranef = list(sp = s$phy))
  expect_named(a$s2r, c("x|sp", "x|sp__", "1|site"))
})

test_that("rows with missing values in any variable of the model are dropped, for all code paths", {
  s <- formula_data()
  d <- s$d
  d$x[c(1, 5, 30)] <- NA     # fixed effect
  d$site[c(2, 7)] <- NA      # grouping variable
  d$z[c(3, 40)] <- NA        # covariate of a random slope only
  for (fm in list(y ~ x + (1 | sp__) + (1 | site) + (z | sp),
                  y ~ x + (1 | sp__) + (1 | sp__@site))) {
    ok <- complete.cases(d[, intersect(c("x", "site", "z"), all.vars(fm))])
    for (sp in c(TRUE, FALSE)) {
      a <- qpglmm(fm, d, cov_ranef = list(sp = s$phy), sparse = sp)
      b <- qpglmm(fm, d[ok, ], cov_ranef = list(sp = s$phy), sparse = sp)
      expect_same_fit(a, b)
      expect_equal(nrow(a$data), sum(ok))
    }
  }
  for (method in c("Laplace", "PQL")) {
    a <- qpglmm(cnt ~ x + (1 | sp__) + (1 | site), d, family = "poisson",
            cov_ranef = list(sp = s$phy), method = method, sparse = FALSE)
    b <- qpglmm(cnt ~ x + (1 | sp__) + (1 | site), d[complete.cases(d[, c("x", "site")]), ],
            family = "poisson", cov_ranef = list(sp = s$phy), method = method, sparse = FALSE)
    expect_same_fit(a, b)
  }
})

test_that("missing values in a cbind() response drop only those rows", {
  s <- formula_data()
  d <- s$d
  d$succ[c(4, 9)] <- NA
  for (sp in c(TRUE, FALSE)) {
    a <- qpglmm(cbind(succ, fail) ~ x + (1 | sp__), d, family = "binomial",
            cov_ranef = list(sp = s$phy), sparse = sp, method = "PQL")
    expect_equal(nrow(a$data), nrow(d) - 2)
    expect_false(anyNA(a$data$sp))
  }
})

test_that("a nested term is an observation-level term when each combination appears once", {
  s <- formula_data()
  expect_true(phyr:::pglmm_one_obs_per_cell(s$d, c("sp", "site")))
  # unbalanced, still one observation per combination: no 1|obs added
  d <- s$d[-c(3, 17, 40), ]
  expect_true(phyr:::pglmm_one_obs_per_cell(d, c("sp", "site")))
  for (method in c("Laplace", "PQL")) {
    for (sp in c(TRUE, FALSE)) {
      a <- qpglmm(cnt ~ x + (1 | sp__) + (1 | sp@site), d, family = "poisson",
              cov_ranef = list(sp = s$phy), method = method, sparse = sp)
      expect_false("1|obs" %in% c(names(a$s2r), names(a$s2n)))
    }
  }
  # as many rows as combinations, but one combination twice: 1|obs is added
  d <- s$d
  d$site[1] <- d$site[13]
  expect_false(phyr:::pglmm_one_obs_per_cell(d, c("sp", "site")))
  for (sp in c(TRUE, FALSE)) {
    a <- qpglmm(cnt ~ x + (1 | sp__) + (1 | sp@site), d, family = "poisson",
            cov_ranef = list(sp = s$phy), method = "PQL", sparse = sp)
    expect_true("1|obs" %in% names(a$s2n))
  }
})

test_that("slopes written as (0 + x | sp) or (x || sp) are named x|sp by all code paths", {
  s <- formula_data()
  # (-1 + x | sp), (x - 1 | sp) and (x + 0 | sp) as in lme4: "several covariates" or
  # "The covariate x - 1 ... must be a column of data"
  fms <- list(y ~ x + (1 | sp) + (0 + x | sp), y ~ x + (x || sp), y ~ x + (1 | sp) + (-1 + x | sp),
              y ~ x + (1 | sp) + (x - 1 | sp), y ~ x + (1 | sp) + (x + 0 | sp))
  for (fm in fms) {
    for (sp in c(TRUE, FALSE)) {
      a <- qpglmm(fm, s$d, cov_ranef = list(sp = s$phy), sparse = sp)
      expect_named(a$s2r, c("1|sp", "x|sp"))
      expect_equal(nrow(predict(a, newdata = s$d[1:5, ])), 5)
    }
  }
  # (x | sp) is the slope alone, as the documentation warns (in lme4, it is (1 + x | sp))
  for (fms in list(c(y ~ x + (x | sp), y ~ x + (0 + x | sp)), c(y ~ x + (x | sp__), y ~ x + (0 + x | sp__)))) {
    short <- qpglmm(fms[[1]], s$d, cov_ranef = list(sp = s$phy))
    full <- qpglmm(fms[[2]], s$d, cov_ranef = list(sp = s$phy))
    expect_false(any(grepl("^1", names(short$s2r))))
    expect_equal(short$s2r, full$s2r)
    expect_equal(short$logLik, full$logLik)
  }
  # non-syntactic names ("The grouping variable `my sp` ... is not in the data")
  s$d$`my sp` <- s$d$sp
  s$d$`my x` <- s$d$x
  expect_error(qpglmm(y ~ x + (1 | `my sp`), s$d), "need syntactic names.*`my sp`")
  expect_error(qpglmm(y ~ x + (1 | sp) + (`my x` | sp), s$d), "need syntactic names.*`my x`")
  expect_error(qpglmm(y ~ x + (1 | sp@`my sp`), s$d), "need syntactic names.*`my sp`")
})

test_that("grouping variables can have __ inside their names", {
  s <- formula_data()
  s$d$my__sp <- s$d$sp
  a <- qpglmm(y ~ x + (1 | my__sp), s$d, sparse = FALSE)
  b <- qpglmm(y ~ x + (1 | sp), s$d, sparse = FALSE)
  expect_equal(unname(a$s2r), unname(b$s2r), tolerance = 1e-6)
  a <- qpglmm(y ~ x + (1 | my__sp__), s$d, cov_ranef = list(my__sp = s$phy), sparse = FALSE)
  b <- qpglmm(y ~ x + (1 | sp__), s$d, cov_ranef = list(sp = s$phy), sparse = FALSE)
  expect_equal(unname(a$s2r), unname(b$s2r), tolerance = 1e-6)
})

test_that("one parser gives the random terms to all code paths", {
  s <- formula_data()
  f <- y ~ x + (1 | sp) + (x | sp) + (0 + x | sp__) + (1 | site/sp) + (1 | sp__@site)
  expect_message(p <- phyr:::pglmm_parse_re(f, s$d), "\\(x \\| sp\\) is dropped")
  # the standard form: no 0 +, @ for interactions, no term included twice
  expect_equal(p$formula, y ~ x + (1 | sp) + (x | sp__) + (1 | sp@site) + (1 | site) + (1 | sp__@site))
  # parsing the standard form gives it back, without messages
  expect_silent(p2 <- phyr:::pglmm_parse_re(p$formula, s$d))
  expect_identical(p2$formula, p$formula)
  expect_identical(p2$terms, p$terms)
  expect_equal(vapply(p$terms, `[[`, "", "name"),
               c("1|sp", "x|sp", "x|sp__", "1|sp@site", "1|site", "1|sp__@site"))
  expect_setequal(p$vars, c("sp", "x", "site"))
  # the dense and sparse code build the same terms
  pd <- suppressMessages(prep_dat_pglmm(p$formula, s$d, list(sp = s$phy)))
  tm <- phyr:::pglmm_sparse_terms(p$formula, s$d, list(sp = s$phy))
  expect_equal(names(pd$random.effects), names(tm$terms)[tm$formula.order])
  # pglmm_compare(): the phylogenetic term only
  pc <- phyr:::pglmm_parse_re(y ~ x + (1 | sp__), s$d, phylo_only = TRUE)
  expect_equal(vapply(pc$terms, `[[`, "", "name"), "1|sp__")
  expect_true(pc$terms[[1]]$phylo_only)
})

test_that("prep_dat_pglmm() checks the formula as pglmm() does", {
  s <- formula_data()
  expect_error(prep_dat_pglmm(y ~ x + (f | sp), s$d), "not numeric")
  expect_error(prep_dat_pglmm(y ~ x + (1 | spp), s$d), "grouping variable spp")
  pd <- suppressMessages(prep_dat_pglmm(y ~ x + (1 | sp:site), s$d))
  expect_named(pd$random.effects, "1|sp@site")
})

test_that("fitted models keep their random terms, used by ranef() and predict()", {
  s <- formula_data()
  # names of levels with ___ (used to separate the levels of nested terms)
  d <- s$d
  d$site <- sub("t", "plot___", d$site)
  nd <- d[c(1, 20, 40), ]
  p <- list()
  for (sp in c(TRUE, FALSE)) {
    m <- qpglmm(y ~ x + (1 | sp__) + (x | sp) + (1 | sp__@site), d, cov_ranef = list(sp = s$phy), sparse = sp)
    expect_named(m$re_terms, c("1|sp", "1|sp__", "x|sp", "1|sp__@site"))
    expect_equal(m$re_terms[["1|sp__@site"]]$group, c("sp", "site"))
    r <- ranef(m)[["1|sp__@site"]]
    expect_equal(names(r)[1:2], c("sp", "site"))
    expect_true(all(grepl("^plot___", r$site)))
    p[[as.character(sp)]] <- predict(m, newdata = nd)[, 1]
    # models without re_terms (fitted with earlier versions) use the term names
    m0 <- m
    m0$re_terms <- NULL
    if (sp) expect_equal(predict(m0, newdata = nd), predict(m, newdata = nd))
  }
  expect_equal(p[["TRUE"]], p[["FALSE"]], tolerance = 1e-4)
  # pglmm_compare(): the phylogenetic term only
  dc <- data.frame(y = rnorm(12), x = rnorm(12), row.names = s$phy$tip.label)
  m <- suppressWarnings(suppressMessages(pglmm_compare(y ~ x, data = dc, phy = s$phy, sparse = FALSE)))
  expect_named(m$re_terms, "1|sp__")
  expect_true(m$re_terms[[1]]$phylo_only)
  expect_equal(ranef(m)[[1]]$sp, rownames(dc))
})

test_that("contrasts set on factors are used by all code paths and predict()", {
  s <- formula_data()
  d <- s$d
  contrasts(d$f) <- contr.sum(3)
  cr <- list(sp = s$phy)
  nm <- c("(Intercept)", "x", "f1", "f2")
  m <- pglmm(y ~ x + f + (1 | sp__), d, cov_ranef = cr)
  expect_equal(rownames(m$B), nm)
  expect_equal(rownames(pglmm(y ~ x + f + (1 | sp__), d, cov_ranef = cr, sparse = FALSE)$B), nm)
  expect_equal(rownames(suppressMessages(pglmm(cbind(succ, fail) ~ x + f + (1 | sp__), d, "binomial",
                                               cov_ranef = cr))$B), nm)
  # the same fit as treatment contrasts (another parameterization; ML, since
  # the restricted likelihood depends on it)
  m0 <- pglmm(y ~ x + f + (1 | sp__), s$d, cov_ranef = cr, REML = FALSE)
  m1 <- pglmm(y ~ x + f + (1 | sp__), d, cov_ranef = cr, REML = FALSE)
  expect_equal(m1$logLik, m0$logLik, tolerance = 1e-8)
  expect_equal(unname(m1$B[1, 1] + m1$B[3, 1]), unname(m0$B[1, 1]), tolerance = 1e-5)
  # predictions of newdata, without warnings
  expect_no_warning(p <- predict(m, newdata = d[1:5, ]))
  expect_equal(unname(p[, 1]), unname(fitted(m)[1:5]), tolerance = 1e-8)
  # unused levels: dropped, with a warning that the contrasts are reset
  d2 <- d
  d2$f <- factor(d2$f, levels = c("a", "b", "c", "d"))
  contrasts(d2$f) <- contr.sum(4)
  expect_warning(m2 <- pglmm(y ~ x + f + (1 | sp__), d2, cov_ranef = cr, REML = FALSE), "contrasts set on it")
  expect_equal(m2$logLik, m0$logLik, tolerance = 1e-8)
})

test_that("the contrasts argument gives the fit of lmer(contrasts = ) with all code paths", {
  s <- formula_data()
  d <- s$d
  cr <- list(sp = s$phy)
  nm <- c("(Intercept)", "x", "f1", "f2")
  ctr <- list(f = "contr.sum")
  m <- pglmm(y ~ x + f + (1 | sp), d, contrasts = ctr, REML = TRUE)
  expect_equal(rownames(m$B), nm)
  expect_equal(colnames(model.matrix(m)), nm)
  skip_if_not_installed("lme4")
  l <- lme4::lmer(y ~ x + f + (1 | sp), d, contrasts = ctr)
  expect_equal(unname(m$B[, 1]), unname(lme4::fixef(l)), tolerance = 1e-5)
  expect_equal(unname(sqrt(diag(m$B.cov.given))), unname(sqrt(diag(as.matrix(vcov(l))))), tolerance = 1e-4)
  expect_equal(m$logLik, as.numeric(logLik(l)), tolerance = 1e-6)
  # a function, a matrix, and a character variable: the same fit
  expect_equal(pglmm(y ~ x + f + (1 | sp), d, contrasts = list(f = contr.sum), REML = TRUE)$B, m$B)
  expect_equal(pglmm(y ~ x + f + (1 | sp), d, contrasts = list(f = contr.sum(3)), REML = TRUE)$B, m$B, ignore_attr = TRUE)
  d$fc <- as.character(d$f)
  mc <- pglmm(y ~ x + fc + (1 | sp), d, contrasts = list(fc = "contr.sum"), REML = TRUE)
  expect_equal(unname(mc$B), unname(m$B))
  # all the code paths
  fits <- list(
    list(y ~ x + f + (1 | sp__) + (1 | site)),
    list(y ~ x + f + (1 | sp__) + (1 | site), sparse = FALSE),
    list(cbind(succ, fail) ~ x + f + (1 | sp__) + (1 | site), family = "binomial"),
    list(cbind(succ, fail) ~ x + f + (1 | sp__) + (1 | site), family = "binomial", method = "PQL"),
    list(cbind(succ, fail) ~ x + f + (1 | sp__) + (1 | site), family = "binomial", method = "PQL",
         sparse = FALSE)
  )
  d2 <- d
  contrasts(d2$f) <- contr.sum(3)
  for (a in fits) {
    m1 <- do.call(qpglmm, c(a, list(data = d, cov_ranef = cr, contrasts = ctr)))
    expect_equal(rownames(m1$B), nm)
    # (the same as contrasts set on the factor)
    expect_equal(m1$B, do.call(qpglmm, c(a, list(data = d2, cov_ranef = cr)))$B)
    # predictions of newdata with the contrasts of the fit
    expect_no_warning(p <- predict(m1, newdata = d[1:5, ], type = "response"))
    expect_equal(unname(p[, 1]), unname(fitted(m1)[1:5]), tolerance = 1e-6)
  }
  # emmeans: the marginal means do not depend on the contrasts (ML fits)
  skip_if_not_installed("emmeans")
  ms <- pglmm(y ~ x + f + (1 | sp), d, contrasts = ctr, REML = FALSE)
  mt <- pglmm(y ~ x + f + (1 | sp), d, REML = FALSE)
  es <- as.data.frame(emmeans::emmeans(ms, ~ f))
  et <- as.data.frame(emmeans::emmeans(mt, ~ f))
  expect_equal(es$emmean, et$emmean, tolerance = 1e-5)
  expect_equal(es$SE, et$SE, tolerance = 1e-4)
  # update() keeps the contrasts
  expect_equal(rownames(quiet(update(ms, . ~ . + (1 | site)))$B), nm)
})

test_that("the contrasts argument: pglmm_compare(), bayes = TRUE and errors", {
  s <- formula_data()
  d <- s$d
  expect_error(pglmm(y ~ x + f + (1 | sp), d, contrasts = list("contr.sum")), "named list")
  expect_error(pglmm(y ~ x + f + (1 | sp), d, contrasts = list(x = "contr.sum")), "x is not a factor")
  expect_error(pglmm(y ~ x + f + (1 | sp), d, contrasts = list(f = "contr.nope")), "contrast function")
  expect_error(pglmm(y ~ x + f + (1 | sp), d, contrasts = list(f = contr.sum(4))), "3 levels")
  expect_warning(m <- pglmm(y ~ x + f + (1 | sp), d, contrasts = list(f = "contr.sum", g = "contr.sum")),
                 "g of contrasts is not a variable of the fixed effects")
  expect_equal(rownames(m$B), c("(Intercept)", "x", "f1", "f2"))
  # unused levels (e.g. of rows dropped by subset) are dropped before the
  # contrasts are set, without a warning
  expect_no_warning(m2 <- qpglmm(y ~ x + f + (1 | sp), d, subset = f != "c", contrasts = list(f = "contr.sum")))
  expect_equal(rownames(m2$B), c("(Intercept)", "x", "f1"))
  # pglmm_compare()
  set.seed(1)
  phy <- ape::rcoal(30)
  dc <- data.frame(x = rnorm(30), f = factor(sample(letters[1:3], 30, TRUE)), row.names = phy$tip.label)
  dc$y <- dc$x + as.numeric(dc$f) + rnorm(30)
  z <- pglmm_compare(y ~ x + f, data = dc, phy = phy, contrasts = list(f = "contr.sum"))
  dc2 <- dc
  contrasts(dc2$f) <- contr.sum(3)
  expect_equal(z$B, pglmm_compare(y ~ x + f, data = dc2, phy = phy)$B)
  expect_equal(rownames(z$B), c("(Intercept)", "x", "f1", "f2"))
  skip_on_cran()
  skip_if_no_inla()
  b <- qpglmm(y ~ x + f + (1 | sp__), d, cov_ranef = list(sp = s$phy), bayes = TRUE,
              contrasts = list(f = "contr.sum"))
  expect_equal(names(coef(b)), c("(Intercept)", "x", "f1", "f2"))
  bt <- qpglmm(y ~ x + f + (1 | sp__), d, cov_ranef = list(sp = s$phy), bayes = TRUE)
  # (the same model: the mean of the level "a" is the same)
  expect_equal(unname(coef(b)[1] + coef(b)[3]), unname(coef(bt)[1]), tolerance = 0.02)
})

test_that("covariates of the environment of the formula follow the rows of data", {
  s <- formula_data()
  d <- s$d
  cr <- list(sp = s$phy)
  zz <- rnorm(nrow(d))
  d$x[c(5, 17)] <- NA
  # rows dropped for missing values ("variable lengths differ (found for 'zz')")
  for (sparse in c(TRUE, FALSE)) {
    m <- suppressMessages(pglmm(y ~ x + zz + (1 | sp__), d, cov_ranef = cr, sparse = sparse))
    d2 <- d
    d2$zz <- zz
    m2 <- suppressMessages(pglmm(y ~ x + zz + (1 | sp__), d2, cov_ranef = cr, sparse = sparse))
    expect_equal(m$B, m2$B)
  }
  # pglmm_compare() resorts the rows to the order of the tips: such a
  # covariate was used in its own order (slope -0.35 instead of 0.91)
  set.seed(1)
  phy <- ape::rcoal(30)
  dc <- data.frame(x = rnorm(30), row.names = phy$tip.label)
  dc$y <- dc$x + rnorm(30)
  dc <- dc[sample(30), ]
  zc <- dc$x
  a <- suppressWarnings(pglmm_compare(y ~ x, data = dc, phy = phy))
  b <- suppressWarnings(pglmm_compare(y ~ zc, data = dc, phy = phy))
  expect_equal(unname(b$B[2]), unname(a$B[2]))
})

test_that("responses that are one-dimensional arrays are fitted by all code paths", {
  # (y <- array(...), as in the examples of ?pglmm: the dense code failed with
  # "missing value where TRUE/FALSE needed")
  s <- formula_data()
  d <- s$d
  d$ya <- array(d$y)
  d$pa <- array(as.numeric(d$y > median(d$y)))
  for (sp in c(TRUE, FALSE)) {
    m0 <- qpglmm(y ~ x + (1 | sp) + (1 | site), d, sparse = sp)
    m1 <- qpglmm(ya ~ x + (1 | sp) + (1 | site), d, sparse = sp)
    expect_equal(m1$logLik, m0$logLik)
    # binary data: no 1|obs
    expect_false("1|obs" %in% names(qpglmm(pa ~ x + (1 | sp) + (1 | site), d, "binomial", sparse = sp)$ss))
  }
})

test_that("subset gives the fit of the rows given, as lm() and lme4", {
  s <- formula_data()
  d <- s$d
  cr <- list(sp = s$phy)
  keep <- d$site != "t1" & d$x > -1.5
  dk <- d[keep, ]
  fits <- list(
    list(y ~ x + (1 | sp__) + (1 | site)),
    list(y ~ x + (1 | sp__) + (1 | site), sparse = FALSE),
    list(cbind(succ, fail) ~ x + (1 | sp__) + (1 | site), family = "binomial"),
    list(cbind(succ, fail) ~ x + (1 | sp__) + (1 | site), family = "binomial", method = "PQL")
  )
  for (a in fits) {
    m0 <- do.call(qpglmm, c(a, list(data = dk, cov_ranef = cr)))
    m <- quiet(do.call(pglmm, c(a, list(data = d, cov_ranef = cr, subset = quote(site != "t1" & x > -1.5)))))
    expect_same_fit(m, m0)
  }
  # the forms of subset: an expression, a logical vector, indices, row names
  m0 <- qpglmm(y ~ x + (1 | sp__) + (1 | site), dk, cov_ranef = cr, REML = TRUE)
  expect_same_fit(qpglmm(y ~ x + (1 | sp__) + (1 | site), d, cov_ranef = cr, subset = site != "t1" & x > -1.5, REML = TRUE), m0)
  expect_same_fit(qpglmm(y ~ x + (1 | sp__) + (1 | site), d, cov_ranef = cr, subset = keep, REML = TRUE), m0)
  expect_same_fit(qpglmm(y ~ x + (1 | sp__) + (1 | site), d, cov_ranef = cr, subset = which(keep), REML = TRUE), m0)
  expect_same_fit(qpglmm(y ~ x + (1 | sp__) + (1 | site), d, cov_ranef = cr, subset = -which(!keep), REML = TRUE), m0)
  expect_same_fit(qpglmm(y ~ x + (1 | sp__) + (1 | site), d, cov_ranef = cr, subset = rownames(d)[keep], REML = TRUE), m0)
  # NA in a logical subset: the row is not used, as lm()
  kna <- keep
  kna[!keep][1] <- NA
  expect_same_fit(qpglmm(y ~ x + (1 | sp__) + (1 | site), d, cov_ranef = cr, subset = kna, REML = TRUE), m0)
  # as lmer()
  skip_if_not_installed("lme4")
  m <- qpglmm(y ~ x + (1 | sp) + (1 | site), d, subset = site != "t1" & x > -1.5, REML = TRUE)
  l <- lme4::lmer(y ~ x + (1 | sp) + (1 | site), d, subset = site != "t1" & x > -1.5)
  expect_equal(unname(m$B[, 1]), unname(lme4::fixef(l)), tolerance = 1e-4)
  expect_equal(m$logLik, as.numeric(logLik(l)), tolerance = 1e-6)
})

test_that("subset with weights, covariates of the environment, missing values and update()", {
  s <- formula_data()
  d <- s$d
  cr <- list(sp = s$phy)
  keep <- d$site != "t1"
  # weights of all the rows (a vector), and covariates of the environment of the formula
  w <- runif(nrow(d), 0.5, 2)
  zz <- rnorm(nrow(d))
  m <- qpglmm(y ~ x + zz + (1 | sp__), d, cov_ranef = cr, weights = w, subset = keep)
  d2 <- d
  d2$w <- w
  d2$zz <- zz
  expect_same_fit(m, qpglmm(y ~ x + zz + (1 | sp__), d2[keep, ], cov_ranef = cr, weights = w))
  # missing values in the rows used, with na.exclude: the rows of the subset
  d$x[c(10, 20)] <- NA # (row 10 is in t1, not used)
  m <- qpglmm(y ~ x + (1 | sp__), d, cov_ranef = cr, subset = site != "t1", na.action = na.exclude)
  expect_length(residuals(m), sum(keep))
  expect_identical(unclass(m$na.action), c("20" = 20L - sum(!keep)))
  # update() and anova() keep subset; levels of a dropped site do not remain
  m2 <- quiet(update(m, . ~ . + (1 | site)))
  expect_equal(nobs(m2), sum(keep) - 1)
  expect_false("t1" %in% ranef(m2)[["1|site"]]$site)
  expect_s3_class(quiet(anova(m2, m)), "anova")
  # errors
  expect_error(pglmm(y ~ x + (1 | sp__), d, cov_ranef = cr, subset = c(TRUE, FALSE)),
               "one value per row of data")
  expect_error(pglmm(y ~ x + (1 | sp__), d, cov_ranef = cr, subset = c("1", "nope")), "nope")
  expect_error(pglmm(y ~ x + (1 | sp__), d, cov_ranef = cr, subset = site == "none"), "no rows")
})

test_that("subset of pglmm_compare(), and with bayes = TRUE", {
  set.seed(1)
  phy <- ape::rcoal(30)
  dc <- data.frame(x = rnorm(30), row.names = sample(phy$tip.label))
  dc$y <- dc$x + rnorm(30)
  keep <- dc$x > -1
  z0 <- suppressWarnings(pglmm_compare(y ~ x, data = dc[keep, ], phy = phy))
  # (no warning for the species left out by subset; the rows are resorted)
  w <- character(0)
  z <- withCallingHandlers(
    suppressMessages(pglmm_compare(y ~ x, data = dc, phy = phy, subset = x > -1)),
    warning = function(e) {
      w <<- c(w, conditionMessage(e))
      invokeRestart("muffleWarning")
    }
  )
  expect_false(any(grepl("not contained", w)))
  expect_equal(z$B, z0$B)
  expect_equal(z$logLik, z0$logLik)
  expect_identical(names(residuals(z)), rownames(dc)[keep])
  skip_on_cran()
  skip_if_no_inla()
  s <- formula_data()
  m <- qpglmm(y ~ x + (1 | sp__) + (1 | site), s$d, cov_ranef = list(sp = s$phy), bayes = TRUE,
              subset = site != "t1")
  expect_equal(nrow(m$data), sum(s$d$site != "t1"))
  expect_false("t1" %in% ranef(m)[["1|site"]]$site)
})

test_that("variables of the ziformula outside the data are subset with it", {
  # (an error: "internal error: the rows of the ziformula")
  set.seed(5)
  d <- expand.grid(sp = paste0("sp", 1:10), site = paste0("s", 1:6), stringsAsFactors = FALSE)
  d$x <- rnorm(nrow(d))
  d$yp <- rpois(nrow(d), 2) * rbinom(nrow(d), 1, 0.7)
  zz <- rnorm(nrow(d))
  e1 <- quiet(pglmm(yp ~ x + (1 | sp) + (1 | site), data = d, family = "poisson", ziformula = ~zz,
                    subset = site != "s1"))
  d$zz <- zz
  e2 <- quiet(pglmm(yp ~ x + (1 | sp) + (1 | site), data = d[d$site != "s1", ], family = "poisson",
                    ziformula = ~zz))
  expect_equal(e1$logLik, e2$logLik, tolerance = 1e-10)
})

test_that("random terms with more than two grouping variables, (1 | a/b/c) and (1 | a:b:c), as lme4", {
  set.seed(5)
  d <- expand.grid(c = 1:4, b = 1:3, a = 1:5, rep = 1:2)
  d[c("a", "b", "c")] <- lapply(d[c("a", "b", "c")], factor)
  d$x <- rnorm(nrow(d))
  d$y <- rnorm(5)[d$a] + rnorm(15)[as.integer(interaction(d$a, d$b))] +
    rnorm(60, sd = 0.5)[as.integer(interaction(d$a, d$b, d$c))] + rnorm(nrow(d), sd = 0.5)
  # (an error before: nested terms have two grouping variables)
  m <- pglmm(y ~ x + (1 | a/b/c), d, REML = FALSE)
  m2 <- pglmm(y ~ x + (1 | a) + (1 | a:b) + (1 | a:b:c), d, REML = FALSE)
  expect_equal(m2$logLik, m$logLik)
  expect_setequal(names(m$ss), c("1|a", "1|b@a", "1|c.b.a", "residual"))
  expect_equal(formula(m), y ~ x + (1 | c:b:a) + (1 | b@a) + (1 | a), ignore_attr = TRUE)
  expect_false("c.b.a" %in% names(d))
  # refits from the data of the call, and predictions of newdata
  expect_equal(update(m, . ~ . - x)$logLik, pglmm(y ~ (1 | a/b/c), d, REML = FALSE)$logLik)
  nd <- d[c(1, 5, 9), ]
  expect_equal(predict(m, newdata = nd)[, 1], predict(m)[c(1, 5, 9), 1], ignore_attr = TRUE)
  expect_equal(dim(simulate(m, newdata = nd, nsim = 2, seed = 1)), c(3, 2))
  d2 <- d
  d2$c.b.a <- 1
  expect_error(pglmm(y ~ x + (1 | a/b/c), d2), "have a column c.b.a")
  skip_on_cran() # (compares with another package)
  skip_if_not_installed("lme4")
  l <- lme4::lmer(y ~ x + (1 | a/b/c), d, REML = FALSE)
  expect_equal(m$logLik, as.numeric(logLik(l)), tolerance = 1e-6)
  expect_equal(unname(predict(m, newdata = nd)[, 1]), unname(predict(l, newdata = nd)), tolerance = 1e-4)
  lr <- lme4::lmer(y ~ x + (1 | a/b/c), d)
  expect_equal(update(m, REML = TRUE)$logLik, as.numeric(logLik(lr)), tolerance = 1e-6)
})

test_that("without data, the variables (grouping variables too) are found in the environment, as lm()", {
  set.seed(1)
  ph <- ape::rcoal(10)
  sp <- rep(ph$tip.label, 4)
  site <- rep(paste0("s", 1:4), each = 10)
  x <- rnorm(40)
  y <- x + rnorm(40)
  d <- data.frame(sp, site, x, y)
  ref <- pglmm(y ~ x + (1 | sp__) + (1 | site), d, cov_ranef = list(sp = ph))
  # (an error before: "The grouping variable sp of the random term (1 | sp__) is not in the data")
  m <- pglmm(y ~ x + (1 | sp__) + (1 | site), cov_ranef = list(sp = ph))
  expect_equal(m$logLik, ref$logLik)
  expect_equal(pglmm(y ~ x + (1 | sp__) + (1 | site), data = NULL, cov_ranef = list(sp = ph))$logLik,
               ref$logLik)
  expect_equal(predict(m, newdata = d[1:2, ]), predict(ref, newdata = d[1:2, ]))
  expect_equal(update(m, REML = FALSE)$logLik, update(ref, REML = FALSE)$logLik)
  # inside a function
  f <- function() {
    yy <- y
    g <- site
    pglmm(yy ~ x + (1 | g))
  }
  expect_equal(f()$logLik, pglmm(y ~ x + (1 | site), d)$logLik)
  expect_error(pglmm_compare(y[1:10] ~ x[1:10], phy = ph), "needs data")
})

test_that("responses that are calls work without fixed terms (y ~ (1 | g))", {
  set.seed(1)
  d <- data.frame(sp = paste0("s", 1:10), x = rnorm(100), k = rbinom(100, 5, 0.4), y = exp(rnorm(100)))
  fit <- function(f, ...) suppressMessages(pglmm(f, data = d, ...))
  expect_equal(fit(log(y) ~ (1 | sp))$logLik, fit(log(y) ~ 1 + (1 | sp))$logLik)
  m <- fit(cbind(k, 5 - k) ~ x + (1 | sp), family = "binomial")
  m0 <- fit(cbind(k, 5 - k) ~ 1 + (1 | sp), family = "binomial")
  # (update() gives cbind(k, 5 - k) ~ (1 | sp))
  expect_equal(suppressMessages(update(m, . ~ . - x))$logLik, m0$logLik)
})

test_that("a term with one level per observation is dropped from formulas with names with spaces", {
  set.seed(4)
  d <- data.frame(g = gl(10, 6), x = rnorm(60), plot = factor(1:60))
  d$y <- d$x + rnorm(10)[d$g] + rnorm(60)
  d[c("a b", "the group", "the plot", "the y")] <- d[c("x", "g", "plot", "y")]
  ref <- qpglmm(y ~ x + (1 | g) + (1 | plot), data = d)
  m <- qpglmm(`the y` ~ `a b` + (1 | g) + (1 | plot), data = d)
  expect_equal(m$logLik, ref$logLik)
  expect_equal(unname(coef(m)), unname(coef(ref)))
  f <- pglmm_drop_terms(log(`the y`) ~ `a b` + offset(x / 2) + (1 | `the group`) + (1 | `the plot`), "1|the plot")
  expect_equal(f, log(`the y`) ~ `a b` + offset(x / 2) + (1 | `the group`))
  expect_equal(pglmm_drop_terms(y ~ 1 + (1 | g), "1|g"), y ~ 1)
})
