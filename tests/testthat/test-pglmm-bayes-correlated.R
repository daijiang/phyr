# Correlated random intercepts and slopes with bayes = TRUE (see also
# test-pglmm-correlated.R)

test_that("bayes = TRUE: correlated terms agree with maximum likelihood", {
  skip_if_no_inla()
  s <- sim_cor_data(nsp = 40)
  cov <- list(sp = s$phy)
  form <- y ~ x + (1 + x | sp__) + (1 | site)
  one <- list(num.threads = "1:1")
  fit <- pglmm_no_prior_warning(form, s$d, cov_ranef = cov, bayes = TRUE, bayes_options = one)
  ml <- qpglmm(form, s$d, cov_ranef = cov)
  expect_equal(as.vector(fit$B), as.vector(ml$B), tolerance = 0.15)
  expect_named(fit$spatial$cor, c("1+x|sp", "1+x|sp__"))
  expect_equal(cor(fitted(fit), fitted(ml)), 1, tolerance = 0.01)
  r <- ranef(fit)
  expect_named(r, names(ranef(ml)))
  expect_gt(cor(r[["x|sp__"]]$estimate, ranef(ml)[["x|sp__"]]$estimate), 0.95)
  v <- VarCorr(fit)
  expect_equal(v["x|sp__", "Corr"], fit$spatial$cor[["1+x|sp__"]])
  ci <- confint(fit)
  expect_true(all(c("1+x|sp:cor", "1+x|sp__:cor") %in% rownames(ci)))
  expect_true(ci["1+x|sp__:cor", 1] < v["x|sp__", "Corr"] && v["x|sp__", "Corr"] < ci["1+x|sp__:cor", 2])
  # narrower with a lower level (from the marginals)
  expect_true(diff(confint(fit, level = 0.5)["1+x|sp__:cor", ]) < diff(ci["1+x|sp__:cor", ]))
  p <- predict(fit, newdata = s$d[1:4, ], se.fit = TRUE)
  expect_equal(as.vector(p$fit), unname(fitted(fit)[1:4]), tolerance = 0.1)
  expect_equal(dim(simulate(fit, 3, re.form = NA)), c(nrow(s$d), 3))

  # in other units
  s$d$y1000 <- 1000 * s$d$y
  big <- pglmm_no_prior_warning(update(form, y1000 ~ .), s$d, cov_ranef = cov, bayes = TRUE, bayes_options = one)
  expect_equal(big$spatial$cor[["1+x|sp__"]], fit$spatial$cor[["1+x|sp__"]], tolerance = 0.05)
  expect_equal(unname(big$s2r) / 1e6, unname(fit$s2r), tolerance = 0.05)
})

test_that("bayes = TRUE: correlated terms with other families, options and ML.init", {
  skip_if_no_inla()
  skip_slow()
  s <- sim_cor_data(phylo = FALSE)
  one <- list(num.threads = "1:1")
  form <- count ~ x + (1 + x | sp) + (1 | site)
  for (prior in c("pc.prior.auto", "inla.default")) {
    fit <- pglmm_no_prior_warning(form, s$d, family = "nbinomial", bayes = TRUE, prior = prior, bayes_options = one)
    expect_true(all(is.finite(c(fit$s2r, fit$spatial$cor, fit$B))))
  }
  fit <- pglmm_no_prior_warning(form, s$d, family = "poisson", bayes = TRUE, ML.init = TRUE, bayes_options = one)
  ml <- qpglmm(form, s$d, family = "poisson")
  expect_equal(fit$spatial$cor[["1+x|sp"]], ml$spatial$cor[["1+x|sp"]], tolerance = 0.4)
})
