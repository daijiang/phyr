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
      expect_identical(lapply(a[names(b)], dimnames), lapply(b, dimnames))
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

test_that("tip_rm predictions with bayes = TRUE are those of refits without each observation (#50)", {
  skip_if_no_inla()
  s <- sim_bayes_data(nsp = 10, nsite = 4)
  d <- s$d
  set.seed(2)
  d$y <- 2 + 0.5 * d$x + rnorm(10)[as.integer(factor(d$sp))] + rnorm(nrow(d), 0, 0.7)
  cr <- list(sp = s$phy)
  fit <- quiet(pglmm(y ~ x + (1 | sp__), d, cov_ranef = cr, bayes = TRUE))
  loo <- pglmm_predicted_values(fit, gaussian.pred = "tip_rm")$Y_hat
  expect_gt(max(abs(loo - pglmm_predicted_values(fit)$Y_hat)), 0.1)
  for (i in c(3, 17, 30)) {
    refit <- quiet(pglmm(y ~ x + (1 | sp__), d[-i, ], cov_ranef = cr, bayes = TRUE))
    expect_equal(loo[i], predict(refit, newdata = d[i, ])[[1]], tolerance = 0.01)
  }
  # units of the response, and prior weights
  d$large <- d$y * 1e4
  fit.large <- quiet(pglmm(large ~ x + (1 | sp__), d, cov_ranef = cr, bayes = TRUE))
  expect_equal(pglmm_predicted_values(fit.large, gaussian.pred = "tip_rm")$Y_hat / 1e4, loo, tolerance = 0.01)
  d$w <- rep(c(1, 4), length.out = nrow(d))
  weighted <- quiet(pglmm(y ~ x + (1 | sp__), d, cov_ranef = cr, bayes = TRUE, weights = w))
  refit <- quiet(pglmm(y ~ x + (1 | sp__), d[-4, ], cov_ranef = cr, bayes = TRUE, weights = w))
  expect_equal(pglmm_predicted_values(weighted, gaussian.pred = "tip_rm")$Y_hat[4],
               predict(refit, newdata = d[4, ])[[1]], tolerance = 0.01)
  no.samples <- quiet(pglmm(y ~ x + (1 | sp__), d, cov_ranef = cr, bayes = TRUE, posterior.sample = FALSE))
  expect_error(pglmm_predicted_values(no.samples, gaussian.pred = "tip_rm"), "posterior.sample = TRUE")
  expect_error(pglmm_posterior_draws(no.samples), "posterior.sample = TRUE")
})

test_that("pglmm_posterior_draws() has the posteriors of confint(), for all kinds of parameters (#90)", {
  skip_if_no_inla()
  s <- sim_bayes_data(nsp = 15, nsite = 8)
  d <- s$d
  set.seed(3)
  d$year <- rep(1:6, length.out = nrow(d))
  eta <- 0.4 * d$x + rnorm(15, 0, 0.6)[as.integer(factor(d$sp))]
  d$y <- eta + rnorm(nrow(d))
  d$count <- rnbinom(nrow(d), mu = exp(eta + 1), size = 2) * rbinom(nrow(d), 1, 0.8)
  d$trials <- 8
  d$success <- rbinom(nrow(d), 8, stats::rbeta(nrow(d), 5 * plogis(eta), 5 * (1 - plogis(eta))))
  cr <- list(sp = s$phy)
  check <- function(fit, extra = NULL) {
    set.seed(1)
    draws <- pglmm_posterior_draws(fit, 4000)
    ci <- confint(fit, level = 0.8)
    expect_equal(dim(draws), c(4000L, nrow(ci) + length(extra)))
    expect_true(all(c(rownames(ci), names(extra)) %in% names(draws)))
    q <- t(vapply(draws[rownames(ci)], quantile, c(0, 0), probs = c(0.1, 0.9), names = FALSE))
    width <- ci[, 2] - ci[, 1]
    expect_lt(max(abs(q - ci) / width), 0.04)
    for (nm in names(extra)) {
      q <- quantile(draws[[nm]], c(0.025, 0.975), names = FALSE)
      expect_lt(max(abs(q - unlist(extra[[nm]])) / diff(unlist(extra[[nm]]))), 0.06)
    }
    draws
  }
  fit <- function(formula, ...) quiet(pglmm(formula, d, ..., bayes = TRUE))
  gaussian <- fit(y ~ x + (1 | sp__) + (1 | year__), cov_ranef = c(cr, list(year = pglmm_ar1())))
  draws <- check(gaussian)
  # correlation of the fixed effects
  raw <- d$x
  d$x <- d$x + 3
  shifted <- fit(y ~ x + (1 | sp))
  draws <- check(shifted)
  expect_equal(cor(draws[["(Intercept)"]], draws$x), stats::cov2cor(as.matrix(vcov(shifted)))[1, 2], tolerance = 0.05)
  d$x <- raw
  zinb <- fit(count ~ x + (1 | sp), family = "zeroinflated.nbinomial")
  check(zinb, list(theta = zinb$theta.ci, zi = zinb$zi.ci))
  bb <- fit(cbind(success, trials - success) ~ x + (1 | sp), family = "betabinomial")
  check(bb, list(phi = bb$phi.ci))
  zi <- fit(count ~ x + (1 | sp), family = "poisson", ziformula = ~ x)
  check(zi)
  expect_equal(nrow(pglmm_posterior_draws(gaussian, 1)), 1)
  expect_error(pglmm_posterior_draws(gaussian, 0), "ndraws")
  expect_error(pglmm_posterior_draws(qpglmm(y ~ x + (1 | sp), d)), "bayes = TRUE")
})

test_that("the draws of the same new level are the same, and those of related species correlated", {
  skip_if_no_inla()
  set.seed(1)
  tree <- ape::rtree(16, tip.label = paste0("sp", 1:16))
  C <- ape::vcv(tree)
  sp <- tree$tip.label
  all <- expand.grid(sp = sp, site = paste0("s", 1:5), stringsAsFactors = FALSE)
  all$x <- rnorm(nrow(all))
  U <- t(chol(C / mean(diag(C)))) %*% matrix(rnorm(80), 16)
  all$y <- 1 + all$x + 1.5 * as.vector(U) + rnorm(80, 0, 0.3)
  # two sister species and another one are new
  pair <- which(tree$edge[, 2] <= 16)
  sisters <- Find(function(p) length(p) == 2, split(tree$edge[pair, 2], tree$edge[pair, 1]))
  out <- unique(c(sp[sisters], setdiff(sp, sp[sisters])[1]))
  d <- all[!all$sp %in% out, ]
  nd <- data.frame(sp = out[c(1, 2, 3, 1, 1, 2)], site = c("s1", "s1", "s1", "s1", "s2", "s2"), x = 0)
  b <- quiet(phyr::pglmm(y ~ x + (1 | sp__@site), d, cov_ranef = list(sp = tree), bayes = TRUE,
                         bayes_options = list(num.threads = "1:1")))
  k <- 4000
  set.seed(2)
  draws <- pglmm_bayes_predict_draws(b, k, ranef = TRUE)
  r <- pglmm_predict_ranef(b, nd, cov_ranef = list(sp = tree), draws = draws)
  expect_identical(r[1, ], r[4, ])
  # the residual part, given the draws of the species of the fit, divided by the standard deviation of
  # the term
  S <- unique(d$sp)
  u <- draws$u[[1]]
  lev <- ranef(b)[[1]]
  w <- solve(C[S, S], C[S, out])
  given <- vapply(1:6, function(i) {
    as.vector(crossprod(u[match(paste(S, nd$site[i]), paste(lev$sp, lev$site)), ], w[, nd$sp[i]]))
  }, numeric(k))
  z <- (t(r) - given) / sqrt(draws$s2[1, ])
  cond <- (C[out, out] - crossprod(C[S, out], w)) * b$scale_factors[[1]] / mean(diag(C)[d$sp])
  same.site <- outer(nd$site, nd$site, "==")
  expected <- cond[nd$sp, nd$sp] * same.site
  size <- sqrt(outer(diag(expected), diag(expected)))
  expect_lt(max(abs(cov(z) - expected) / size), 0.1)
  # independent levels, through predict()
  g <- quiet(phyr::pglmm(y ~ x + (1 | site), all, bayes = TRUE, bayes_options = list(num.threads = "1:1")))
  new <- data.frame(x = 0, site = c("new", "new", "other", "s1"))
  p <- predict(g, new, allow.new.levels = TRUE, interval = "credible", nsamp = 500)
  expect_identical(unname(p[1, ]), unname(p[2, ]))
  expect_false(p[1, "lower"] == p[3, "lower"])
})

test_that("the draws of new species in terms nested with times have their covariances", {
  skip_if_no_inla()
  set.seed(3)
  tree <- ape::rcoal(12, tip.label = paste0("sp", 1:12))
  C <- ape::vcv(tree)
  all <- expand.grid(sp = tree$tip.label, year = 1:8, stringsAsFactors = FALSE)
  all$y <- rnorm(96) + as.vector(t(chol(C / max(C))) %*% matrix(rnorm(96), 12))
  d <- all[!all$sp %in% c("sp1", "sp2"), ]
  b <- quiet(phyr::pglmm(y ~ 1 + (1 | sp__@year__), d, cov_ranef = list(sp = tree, year = pglmm_ar1(rho = 0.6)),
                         bayes = TRUE, bayes_options = list(num.threads = "1:1")))
  nd <- data.frame(sp = c("sp1", "sp2", "sp1", "sp1", "sp5"), year = c(2, 2, 3, 2, 2))
  term <- pglmm_field_term(b, names(b$bayes_sparse$fields)[1])
  cr <- list(sp = tree)
  z <- pglmm_field_draw_new_species(b, term, nd, cr, 20000)
  rows <- pglmm_field_term_rows(b, term, nd, new.species = TRUE, cov_ranef = cr)
  S <- unique(d$sp)
  K <- (C - C[, S] %*% solve(C[S, S], C[S, ])) * pglmm_new_level_scale(b, term$name, C, "sp", TRUE)
  expected <- K[nd$sp, nd$sp] * 0.6^abs(outer(nd$year, nd$year, "-"))
  expect_equal(unname(diag(expected)), rows$var, tolerance = 1e-8)
  expect_lt(max(abs(cov(t(z)) - expected)), 0.04 * max(expected))
  expect_identical(z[1, ], z[4, ])
  p <- predict(b, nd, cov_ranef = cr, interval = "credible", nsamp = 200)
  expect_identical(unname(p[1, ]), unname(p[4, ]))
})
