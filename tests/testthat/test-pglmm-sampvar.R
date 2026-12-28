# Known sampling variances (samp_var) and pglmm_heterogeneity()

# ---- samp_var ----

# Known sampling variances (samp_var of pglmm()): phylogenetic meta-analysis,
# checked against metafor::rma.mv() with the phylogenetic correlation matrix

samp_var_data <- function(seed = 1, nsp = 60, multi = FALSE) {
  set.seed(seed)
  phy <- ape::rcoal(nsp, tip.label = paste0("sp", 1:nsp))
  C <- ape::vcv(phy, corr = TRUE)
  ns <- if (multi) sample(1:4, nsp, replace = TRUE) else rep(1, nsp)
  d <- data.frame(sp = rep(phy$tip.label, ns), stringsAsFactors = FALSE)
  n <- nrow(d)
  d$obs <- factor(seq_len(n))
  d$sp2 <- d$sp
  d$x <- rnorm(n)
  up <- setNames(as.vector(t(chol(C)) %*% rnorm(nsp)) * sqrt(0.4), phy$tip.label)
  us <- setNames(rnorm(nsp, 0, sqrt(0.15)), phy$tip.label)
  d$vi <- runif(n, 0.02, 0.6)
  d$yi <- -0.3 + 0.4 * d$x + up[d$sp] + (if (multi) us[d$sp] else 0) +
    rnorm(n, 0, sqrt(0.08)) + rnorm(n, 0, sqrt(d$vi))
  list(d = d, phy = phy, C = C)
}

expect_rma <- function(p, r, tol.var = 1e-4) {
  expect_equal(p$logLik, as.numeric(logLik(r)), tolerance = 1e-7)
  expect_equal(unname(p$B[, 1]), unname(coef(r)), tolerance = 1e-5)
  # (metafor: given the variances)
  expect_equal(unname(sqrt(diag(p$B.cov.given))), unname(r$se), tolerance = 1e-4)
  v <- c(p$s2r, p$s2n, if (p$samp_var.resid) p$s2resid)
  expect_equal(sort(unname(v)), sort(r$sigma2), tolerance = tol.var)
}

test_that("one effect size per species: as rma.mv() with ~1|sp (phylogeny) and ~1|obs", {
  skip_on_cran() # (compares with another package)
  skip_if_not_installed("metafor")
  b <- samp_var_data()
  for (reml in c(FALSE, TRUE)) {
    r <- metafor::rma.mv(yi, vi, mods = ~x, random = list(~ 1 | sp, ~ 1 | obs), R = list(sp = b$C),
                         data = b$d, method = if (reml) "REML" else "ML",
                         control = list(REMLf = FALSE))
    # (1 | sp) is the observation-level term with one row per species: no
    # residual (add.obs.re = FALSE), as rma.mv()
    p <- qpglmm(yi ~ x + (1 | sp__), data = b$d, cov_ranef = list(sp = b$phy), samp_var = vi,
                REML = reml, add.obs.re = FALSE)
    expect_rma(p, r)
    # with the residual and the observation-level term given explicitly
    p2 <- qpglmm(yi ~ x + (1 | sp__) + (1 | obs), data = b$d, cov_ranef = list(sp = b$phy),
                 samp_var = vi, REML = reml, add.obs.re = FALSE)
    expect_equal(p2$logLik, p$logLik, tolerance = 1e-7)
    # without any variance beyond the phylogeny (phylo_only, as pglmm_compare())
    r0 <- metafor::rma.mv(yi, vi, mods = ~x, random = ~ 1 | sp, R = list(sp = b$C), data = b$d,
                          method = if (reml) "REML" else "ML", control = list(REMLf = FALSE))
    d0 <- b$d
    d0$.pglmm_samp_var <- d0$vi
    p0 <- quiet(pglmm_fit(yi ~ x + (1 | sp__), data = d0, cov_ranef = list(sp = b$phy),
                          REML = reml, add.obs.re = FALSE, phylo_only = TRUE))
    expect_rma(p0, r0)
  }
})

test_that("pglmm_compare() with samp_var: as rma.mv() with ~1|sp (phylogeny) (and ~1|obs)", {
  skip_on_cran() # (compares with another package)
  skip_if_not_installed("metafor")
  b <- samp_var_data(4)
  d <- b$d
  rownames(d) <- d$sp
  for (reml in c(FALSE, TRUE)) {
    meth <- if (reml) "REML" else "ML"
    r <- metafor::rma.mv(yi, vi, mods = ~x, random = list(~ 1 | sp, ~ 1 | obs), R = list(sp = b$C),
                         data = d, method = meth, control = list(REMLf = FALSE))
    p <- quiet(pglmm_compare(yi ~ x, data = d, phy = b$phy, samp_var = vi, REML = reml))
    expect_rma(p, r)
    r0 <- metafor::rma.mv(yi, vi, mods = ~x, random = ~ 1 | sp, R = list(sp = b$C), data = d,
                          method = meth, control = list(REMLf = FALSE))
    p0 <- quiet(pglmm_compare(yi ~ x, data = d, phy = b$phy, samp_var = vi, REML = reml,
                              add.obs.re = FALSE))
    expect_rma(p0, r0)
  }
})

test_that("several effect sizes per species: (1|sp__) and the residual, as rma.mv()", {
  skip_on_cran() # (compares with another package)
  skip_if_not_installed("metafor")
  b <- samp_var_data(2, multi = TRUE)
  for (reml in c(FALSE, TRUE)) {
    r <- metafor::rma.mv(yi, vi, mods = ~x, random = list(~ 1 | sp, ~ 1 | sp2, ~ 1 | obs),
                         R = list(sp2 = b$C), data = b$d, method = if (reml) "REML" else "ML",
                         control = list(REMLf = FALSE))
    p <- qpglmm(yi ~ x + (1 | sp__), data = b$d, cov_ranef = list(sp = b$phy), samp_var = vi,
                REML = reml)
    expect_rma(p, r)
    # the conditional modes (BLUPs)
    re <- ranef(p)
    br <- metafor::ranef(r)
    expect_equal(re[["1|sp__"]]$estimate[match(rownames(br$sp2), re[["1|sp__"]]$sp)],
                 br$sp2$intrcpt, tolerance = 1e-5)
    expect_equal(re[["1|sp"]]$estimate[match(rownames(br$sp), re[["1|sp"]]$sp)],
                 br$sp$intrcpt, tolerance = 1e-5)
    # fitted values: X b + Z u
    expect_equal(unname(fitted(p)),
                 unname(fitted(r) + br$sp[b$d$sp, 1] + br$sp2[b$d$sp, 1]), tolerance = 1e-5)
  }
  # profile likelihood intervals of the variances, as confint() of rma.mv()
  ci <- quiet(confint(p))
  rc <- quiet(confint(r))
  expect_equal(unname(ci[c("1|sp", "1|sp__", "residual"), ]),
               unname(rbind(rc[[1]]$random[1, 2:3], rc[[2]]$random[1, 2:3], rc[[3]]$random[1, 2:3])),
               tolerance = 1e-3)
})

test_that("samp_var: a column name, a string or a vector; scale of the response; methods", {
  b <- samp_var_data(3, nsp = 40, multi = TRUE)
  d <- b$d
  p1 <- qpglmm(yi ~ x + (1 | sp__), data = d, cov_ranef = list(sp = b$phy), samp_var = vi, REML = TRUE)
  p2 <- qpglmm(yi ~ x + (1 | sp__), data = d, cov_ranef = list(sp = b$phy), samp_var = "vi", REML = TRUE)
  vv <- d$vi
  p3 <- qpglmm(yi ~ x + (1 | sp__), data = d, cov_ranef = list(sp = b$phy), samp_var = vv, REML = TRUE)
  expect_equal(p2$logLik, p1$logLik)
  expect_equal(p3$logLik, p1$logLik)
  # the response in other units: the variances scale with it
  d$y1000 <- d$yi * 1000
  d$v1000 <- d$vi * 1e6
  p4 <- qpglmm(y1000 ~ x + (1 | sp__), data = d, cov_ranef = list(sp = b$phy), samp_var = v1000, REML = TRUE)
  expect_equal(p4$logLik, p1$logLik - (nrow(d) - 2) * log(1000), tolerance = 1e-7)
  expect_equal(unname(p4$B[, 1]), 1000 * unname(p1$B[, 1]), tolerance = 1e-6)
  expect_equal(unname(c(p4$s2r, p4$s2resid)), 1e6 * unname(c(p1$s2r, p1$s2resid)), tolerance = 1e-5)
  # rows with missing sampling variances are dropped
  d$vna <- d$vi
  d$vna[1:3] <- NA
  p5 <- qpglmm(yi ~ x + (1 | sp__), data = d, cov_ranef = list(sp = b$phy), samp_var = vna, REML = TRUE)
  p6 <- qpglmm(yi ~ x + (1 | sp__), data = d[-(1:3), ], cov_ranef = list(sp = b$phy), samp_var = vi, REML = TRUE)
  expect_equal(p5$logLik, p6$logLik)
  # the profile likelihood at the estimates, and refits to the response
  expect_equal(pglmm_profile_fun(p1)$ll0, p1$logLik, tolerance = 1e-8)
  expect_equal(pglmm_refitter(p1)(d$yi), p1$logLik, tolerance = 1e-8)
  # residuals divided by their standard deviations (v + s2_e)
  expect_equal(residuals(p1, scaled = TRUE),
               residuals(p1) / sqrt(d$vi + as.numeric(p1$s2resid)))
  expect_equal(dim(simulate(p1, nsim = 2)), c(nrow(d), 2L))
  # errors
  expect_error(qpglmm(yi ~ x + (1 | sp__), data = d, cov_ranef = list(sp = b$phy), samp_var = vi,
                      sparse = FALSE), "sparse")
  expect_error(qpglmm(yi ~ x + (1 | sp__), data = d, cov_ranef = list(sp = b$phy), samp_var = vi,
                      weights = vi), "not both")
  expect_error(qpglmm(yi ~ x + (1 | sp__), data = d, cov_ranef = list(sp = b$phy), samp_var = -vi),
               "positive")
  expect_error(qpglmm(round(yi > 0) ~ x + (1 | sp__), data = d, family = "binomial",
                      cov_ranef = list(sp = b$phy), samp_var = vi), "gaussian")
})

test_that("samp_var without residual (add.obs.re = FALSE): no residual variance in the output", {
  b <- samp_var_data(5, nsp = 40, multi = TRUE)
  p <- qpglmm(yi ~ x + (1 | sp__), data = b$d, cov_ranef = list(sp = b$phy), samp_var = vi,
              add.obs.re = FALSE)
  expect_null(p$s2resid)
  expect_equal(rownames(VarCorr(p)), c("1|sp", "1|sp__"))
  expect_output(print(p), "1|sp__")
  expect_equal(p$df, 4)
  expect_equal(residuals(p, scaled = TRUE), residuals(p) / sqrt(b$d$vi))
  expect_equal(pglmm_profile_fun(p)$ll0, p$logLik, tolerance = 1e-8)
  expect_equal(pglmm_refitter(p)(b$d$yi), p$logLik, tolerance = 1e-8)
})

test_that("pglmm_heterogeneity(): I2, typical sampling variance and QE as metafor", {
  skip_on_cran() # (compares with another package)
  skip_if_not_installed("metafor")
  b <- samp_var_data(seed = 3, multi = TRUE)
  r <- metafor::rma.mv(yi, vi, mods = ~x, random = list(~ 1 | sp, ~ 1 | sp2, ~ 1 | obs),
                       R = list(sp = b$C), data = b$d, control = list(REMLf = FALSE))
  p <- qpglmm(yi ~ x + (1 | sp__), data = b$d, cov_ranef = list(sp = b$phy), samp_var = vi, REML = TRUE)
  h <- pglmm_heterogeneity(p)
  expect_s3_class(h, "pglmm_heterogeneity")
  expect_equal(rownames(h$table), c("1|sp", "1|sp__", "residual", "total"))
  # the formula of the metafor FAQ for rma.mv()
  W <- diag(1 / r$vi)
  X <- model.matrix(r)
  P <- W - W %*% X %*% solve(t(X) %*% W %*% X) %*% t(X) %*% W
  vt <- (r$k - r$p) / sum(diag(P))
  expect_equal(h$typical.samp_var, vt, tolerance = 1e-10)
  expect_equal(h$QE, r$QE, tolerance = 1e-8)
  expect_equal(h$QE.df, r$k - r$p)
  expect_equal(h$QE.pvalue, r$QEp, tolerance = 1e-6)
  # (a p-value that is not nearly zero: larger sampling variances)
  b$d$v5 <- 5 * b$d$vi
  h5 <- pglmm_heterogeneity(qpglmm(yi ~ x + (1 | sp__), data = b$d, cov_ranef = list(sp = b$phy), samp_var = v5, REML = TRUE))
  r5 <- metafor::rma(yi, v5, mods = ~x, data = b$d)
  expect_gt(r5$QEp, 1e-3)
  expect_equal(h5$QE.pvalue, r5$QEp, tolerance = 1e-6)
  # (rma.mv: sp is the phylogenetic term, sp2 the other one)
  i2 <- r$sigma2[c(2, 1, 3)] / (sum(r$sigma2) + vt)
  expect_equal(unname(h$table$I2), c(i2, sum(i2)), tolerance = 1e-4)
  expect_equal(sum(h$table$share[1:3]), 1)
  expect_equal(h$table$share[2], h$table$Variance[2] / h$table$Variance[4])
  # with an intercept only: the typical sampling variance of Higgins and Thompson
  p0 <- qpglmm(yi ~ 1 + (1 | sp__), data = b$d, cov_ranef = list(sp = b$phy), samp_var = vi, REML = TRUE)
  w <- 1 / b$d$vi
  expect_equal(pglmm_heterogeneity(p0)$typical.samp_var,
               (length(w) - 1) * sum(w) / (sum(w)^2 - sum(w^2)), tolerance = 1e-10)
  # summary() has them and prints them
  s <- summary(p)
  expect_equal(s$heterogeneity, h)
  out <- capture.output(print(s))
  expect_true(any(grepl("^Heterogeneity", out)))
  expect_true(any(grepl("QE\\(df = ", out)))
  # models without sampling variances: none
  q <- qpglmm(yi ~ x + (1 | sp__), data = b$d, cov_ranef = list(sp = b$phy), REML = TRUE)
  expect_null(summary(q)$heterogeneity)
  expect_false(any(grepl("^Heterogeneity", capture.output(summary(q)))))
  expect_error(pglmm_heterogeneity(q), "samp_var")
})

test_that("pglmm_heterogeneity(): terms with covariance matrices not standardized, slopes, no residual", {
  b <- samp_var_data(seed = 4, multi = TRUE)
  b$d$x2 <- 2 * b$d$x
  # standardize_cov = "none": the variance of a term times the mean diagonal of its matrix
  phy <- b$phy
  phy$edge.length <- 3 * phy$edge.length
  p <- qpglmm(yi ~ x + (1 | sp__), data = b$d, cov_ranef = list(sp = phy), samp_var = vi,
              standardize_cov = "none")
  h <- pglmm_heterogeneity(p)
  sf <- p$scale_factors
  expect_equal(unname(h$table[c("1|sp", "1|sp__"), "Variance"]),
               unname(c(p$s2r["1|sp"] * sf["1|sp"], p$s2r["1|sp__"] * sf["1|sp__"])))
  # slopes: the variance times the mean square of the covariate
  # (data with variation among the slopes), so that the units of the covariate do not matter
  set.seed(5)
  slope <- setNames(rnorm(length(phy$tip.label), 0, 0.6), phy$tip.label)
  b$d$y2 <- b$d$yi + slope[b$d$sp] * b$d$x
  p2 <- qpglmm(y2 ~ x2 + (1 | sp) + (x2 | sp), data = b$d, samp_var = vi)
  h2 <- pglmm_heterogeneity(p2)
  expect_gt(p2$s2r["x2|sp"], 0.01)
  expect_equal(h2$table["x2|sp", "Variance"], unname(p2$s2r["x2|sp"]) * mean(b$d$x2^2))
  b$d$x100 <- 100 * b$d$x2
  h100 <- pglmm_heterogeneity(qpglmm(y2 ~ x100 + (1 | sp) + (x100 | sp), data = b$d, samp_var = vi))
  expect_equal(unname(as.matrix(h100$table)), unname(as.matrix(h2$table)), tolerance = 1e-4)
  # with a phylogeny that is not standardized: also times the mean diagonal of its matrix
  p4 <- qpglmm(y2 ~ x2 + (1 | sp) + (x2 | sp__), data = b$d, cov_ranef = list(sp = phy), samp_var = vi,
               standardize_cov = "none")
  s4 <- c(p4$s2r["x2|sp"], p4$s2r["x2|sp__"]) * p4$scale_factors[c("x2|sp", "x2|sp__")] * mean(b$d$x2^2)
  expect_equal(pglmm_heterogeneity(p4)$table[names(s4), "Variance"], unname(s4))
  # no residual (add.obs.re = FALSE): only the terms
  p3 <- qpglmm(yi ~ x + (1 | sp__), data = b$d, cov_ranef = list(sp = b$phy), samp_var = vi,
               add.obs.re = FALSE)
  expect_equal(rownames(pglmm_heterogeneity(p3)$table), c("1|sp", "1|sp__", "total"))
})
