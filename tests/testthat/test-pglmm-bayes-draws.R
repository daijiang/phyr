# Draws from the joint posterior of models fitted with bayes = TRUE
# (R/pglmm-bayes-draws.R), for predict(se.fit, interval), simulate(full = TRUE)
# and ranef()

test_that("draws from a sparse precision matrix have its inverse as covariance matrix", {
  set.seed(1)
  Q <- Matrix::crossprod(Matrix::rsparsematrix(12, 12, 0.3)) + Matrix::Diagonal(12)
  V <- solve(as.matrix(Q))
  # a mixture of two configurations of the hyperparameter; the upper triangle
  # of Q is enough, as INLA stores it
  config <- function(mean, theta, Q) {
    list(theta = theta, log.posterior = 0, improved.mean = rep(mean, 12), skewness = rep(NA_real_, 12), Q = Q)
  }
  general <- function(Q) as(as(Q, "generalMatrix"), "CsparseMatrix")
  fit <- list(
    summary.hyperpar = data.frame(mean = 0, row.names = "Precision for g"),
    misc = list(from.theta = list(exp), configs = list(
      .preopt = TRUE, contents = list(tag = c("Predictor", "g", "x"), start = c(1, 3, 14), length = c(2, 11, 1)),
      A = Matrix::sparseMatrix(1:2, c(1, 12), x = c(2, 1), dims = c(2, 12)), pA = matrix(0, 0, 2), offsets = c(10, 0),
      config = list(config(0, 0, general(Matrix::triu(Q))), config(5, 1, general(Q)))
    ))
  )
  expect_true(phyr:::pglmm_bayes_can_draw(fit$misc$configs))
  a <- phyr:::pglmm_bayes_posterior_draws(fit, 40000, c("g", "x"))
  expect_equal(rownames(a$latent), c(paste0("g:", 1:11), "x:1"))
  second <- a$hyper["Precision for g", ] > 1.5
  expect_equal(mean(second), 0.5, tolerance = 0.03)
  for (rows in list(!second, second)) {
    expect_lt(max(abs(stats::cov(t(a$latent[, rows])) - V) / sqrt(tcrossprod(diag(V)))), 0.05)
  }
  expect_equal(unname(rowMeans(a$latent[, second])), rep(5, 12), tolerance = 0.02)
  # the linear predictor: A x + offset
  eta <- phyr:::pglmm_bayes_posterior_draws(fit, 40000, "Predictor")$latent
  expect_equal(unname(rowMeans(eta)), c(15, 2.5), tolerance = 0.03)
  expect_equal(var(eta[1, eta[1, ] < Inf]), 4 * V[1, 1] + 25, tolerance = 0.05)
  expect_equal(dim(phyr:::pglmm_bayes_posterior_draws(fit, 1, "x")$latent), c(1, 1))
})

test_that("the draws of phyr have the distribution of those of INLA::inla.posterior.sample()", {
  skip_if_no_inla()
  skip_slow()
  s <- sim_cor_data(nsp = 25, nsite = 10)
  d <- s$d
  d$o <- 0.5 * d$x
  one <- list(num.threads = "1:1")
  fit <- function(...) {
    pglmm_no_prior_warning(..., data = d, cov_ranef = list(sp = s$phy), bayes = TRUE, bayes_options = one)
  }
  fits <- list(
    poisson = fit(count ~ x + offset(o) + (1 | sp__), family = "poisson"),
    # (the results of INLA are converted to the units of the response)
    gaussian = fit(I(100 * y) ~ x + (1 | sp__) + (1 | site)),
    flow = fit(count ~ x + offset(o) + (1 | sp__), family = "poisson", sparse_method = "flow")
  )
  set.seed(1)
  for (m in fits) {
    inla.fit <- m$inla.model
    expect_true(phyr:::pglmm_bayes_can_draw(inla.fit$misc$configs))
    predictor <- if (phyr:::pglmm_bayes_has_A(m)) "APredictor" else "Predictor"
    for (select in list(predictor, c(inla.fit$names.fixed, names(inla.fit$summary.random)))) {
      a <- phyr:::pglmm_bayes_draws_cholesky(inla.fit, 4000, select)
      b <- phyr:::pglmm_bayes_draws_inla(inla.fit, 4000, select)
      expect_identical(lapply(a, dimnames), lapply(b, dimnames))
      for (part in c("latent", "hyper")) {
        # (in standard deviations; the largest of hundreds of differences)
        sd.b <- apply(b[[part]], 1, sd)
        expect_lt(max(abs(rowMeans(a[[part]]) - rowMeans(b[[part]])) / sd.b), 0.12)
      }
      expect_lt(max(abs(apply(a$latent, 1, sd) / apply(b$latent, 1, sd) - 1)), 0.15)
    }
  }
})

test_that("bayes = TRUE: predict() with the random effects agrees with the marginals of INLA", {
  skip_if_no_inla()
  s <- sim_cor_data(nsp = 25, nsite = 10)
  m <- pglmm_no_prior_warning(count ~ x + (1 | sp__) + (1 | site), s$d, family = "poisson", cov_ranef = list(sp = s$phy),
                              add.obs.re = FALSE, bayes = TRUE, bayes_options = list(num.threads = "1:1"))
  marginal <- m$inla.model$summary.linear.predictor
  set.seed(1)
  p <- predict(m, se.fit = TRUE, interval = "credible", nsamp = 4000)
  expect_equal(unname(p$se.fit), marginal$sd, tolerance = 0.05)
  expect_lt(max(abs(p$fit[, "lower"] - marginal[["0.025quant"]]) / marginal$sd), 0.3)
  expect_lt(max(abs(p$fit[, "upper"] - marginal[["0.975quant"]]) / marginal$sd), 0.3)
  # the same rows as new data
  q <- predict(m, newdata = s$d, se.fit = TRUE, nsamp = 4000)
  expect_equal(unname(q$se.fit), marginal$sd, tolerance = 0.05)
  # one draw, and the draws follow the seed of R
  expect_equal(dim(simulate(m, 1, full = TRUE)), c(nrow(s$d), 1))
  expect_identical(simulate(m, 2, full = TRUE, seed = 3), simulate(m, 2, full = TRUE, seed = 3))
  # what phyr cannot draw is left to INLA
  configs <- m$inla.model$misc$configs
  expect_true(phyr:::pglmm_bayes_can_draw(configs))
  skewed <- constrained <- classic <- configs
  skewed$config[[1]]$skewness[3] <- 0.2
  constrained$constr <- list(nc = 1)
  classic$.preopt <- FALSE
  for (z in list(skewed, constrained, classic)) expect_false(phyr:::pglmm_bayes_can_draw(z))
  not.definite <- m
  not.definite$inla.model$misc$configs$config <- lapply(configs$config, function(cf) {
    cf$Q <- -cf$Q
    cf
  })
  local_mocked_bindings(pglmm_bayes_draws_inla = function(fit, k, select) stop("draws of INLA"), .package = "phyr")
  expect_error(predict(not.definite, se.fit = TRUE), "draws of INLA")
})
