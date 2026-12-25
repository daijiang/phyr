# Correlated random intercepts and slopes with bayes = TRUE (see also
# test-pglmm-correlated.R)

test_that("bayes = TRUE: correlated terms agree with maximum likelihood", {
  skip_if_no_rgeneric()
  s <- sim_cor_data(nsp = 40)
  cov <- list(sp = s$phy)
  form <- y ~ x + (1 + x | sp__) + (1 | site)
  one <- list(num.threads = "1:1")
  fit <- pglmm_no_prior_warning(form, s$d, cov_ranef = cov, bayes = TRUE, bayes_options = one, REML = TRUE)
  ml <- qpglmm(form, s$d, cov_ranef = cov, REML = TRUE)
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
  big <- pglmm_no_prior_warning(update(form, y1000 ~ .), s$d, cov_ranef = cov, bayes = TRUE, bayes_options = one, REML = TRUE)
  expect_equal(big$spatial$cor[["1+x|sp__"]], fit$spatial$cor[["1+x|sp__"]], tolerance = 0.05)
  expect_equal(unname(big$s2r) / 1e6, unname(fit$s2r), tolerance = 0.05)
})

test_that("bayes = TRUE: correlated terms with other families, options and ML.init", {
  skip_if_no_rgeneric()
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

test_that("the model of INLA of correlated terms has the covariance matrix and priors of the pair", {
  # (run here by R itself: also where INLA cannot run models defined in R)
  tree <- ape::rcoal(8)
  C <- ape::vcv(tree, corr = TRUE)
  Q <- methods::as(Matrix::Matrix(solve(C), sparse = TRUE), "generalMatrix")
  model <- pglmm_cor_rgeneric
  environment(model) <- list2env(list(
    Q.term = Q, logdetQ.term = -as.numeric(determinant(C)$modulus), init = c(0, 0, 0),
    prior.prec = list(list(prior = "pc.prec", param = c(1, 0.1)), list(prior = "loggamma", param = c(2, 0.5)))
  ), parent = baseenv())
  v <- c(1.7, 0.4)
  r <- -0.6
  theta <- c(-log(v), log((1 + r) / (1 - r)))
  S <- matrix(c(v[1], r * sqrt(prod(v)), r * sqrt(prod(v)), v[2]), 2)
  expect_equal(unname(as.matrix(solve(model("Q", theta)))), unname(kronecker(S, C)), tolerance = 1e-8)
  # the log density of the values at zero
  expect_equal(model("log.norm.const", theta),
               -8 * log(2 * pi) - as.numeric(determinant(kronecker(S, C))$modulus) / 2, tolerance = 1e-8)
  # pc.prec(u, a): P(sd > u) = a, exponential density of the standard deviation; the
  # gamma prior of the precision; r uniform (each on the scale of theta)
  rate <- -log(0.1)
  log.prior <- dexp(sqrt(v[1]), rate, log = TRUE) + log(sqrt(v[1]) / 2) +
    dgamma(1 / v[2], 2, 0.5, log = TRUE) - log(v[2]) + log((1 - r^2) / 4)
  expect_equal(model("log.prior", theta), log.prior, tolerance = 1e-8)
  expect_equal(model("initial"), c(0, 0, 0))
  expect_length(model("mu"), 0)
  expect_true(all(as.matrix(model("graph"))[as.matrix(model("Q", theta)) != 0] != 0))
})

test_that("correlated terms: the error says when INLA cannot run models defined in R", {
  skip_if_not_installed("INLA")
  argus <- list(formula = y ~ no.such.variable, data = list(y = 1:3))
  local_mocked_bindings(pglmm_inla_rgeneric_works = function() FALSE)
  expect_error(suppressWarnings(pglmm_bayes_cor_inla(argus)), "another version of R")
  local_mocked_bindings(pglmm_inla_rgeneric_works = function() TRUE)
  err <- expect_error(suppressWarnings(pglmm_bayes_cor_inla(argus)))
  expect_no_match(conditionMessage(err), "another version of R")
})
