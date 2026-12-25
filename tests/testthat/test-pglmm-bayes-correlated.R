# Correlated random intercepts and slopes with bayes = TRUE (see also
# test-pglmm-correlated.R)

test_that("bayes = TRUE: correlated terms agree with maximum likelihood", {
  skip_if_no_rgeneric()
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

test_that("bayes = TRUE: correlated intercepts and slopes with all the families and links", {
  skip_if_no_rgeneric()
  skip_slow()
  families <- list(binomial = "binomial", probit = binomial("probit"), cloglog = binomial("cloglog"), trials = "binomial",
                   poisson = "poisson", nbinomial = "nbinomial", Gamma = "Gamma", beta = "beta",
                   betabinomial = "betabinomial", zeroinflated.poisson = "zeroinflated.poisson",
                   zeroinflated.nbinomial = "zeroinflated.nbinomial", zeroinflated.binomial = "zeroinflated.binomial")
  for (phylo in c(FALSE, TRUE)) {
    s <- sim_cor_data(nsp = 40, nsite = 20, rho = 0.7, seed = 4, phylo = phylo, keep = 0.7)
    d <- s$d
    n <- nrow(d)
    set.seed(9)
    d$size <- 8
    mu <- exp(0.5 + 0.7 * d$eta)
    p <- plogis(d$eta)
    present <- rbinom(n, 1, 0.8)
    beta <- function(phi) pmin(pmax(rbeta(n, p * phi, (1 - p) * phi), 1e-4), 1 - 1e-4)
    for (name in names(families)) {
      d$r <- switch(name,
        binomial = , probit = , cloglog = rbinom(n, 1, p),
        trials = rbinom(n, 8, p),
        poisson = rpois(n, mu),
        nbinomial = rnbinom(n, mu = mu, size = 2),
        Gamma = rgamma(n, 3, 3 / mu),
        beta = beta(8),
        betabinomial = rbinom(n, 8, beta(6)),
        zeroinflated.poisson = present * rpois(n, mu),
        zeroinflated.nbinomial = present * rnbinom(n, mu = mu, size = 2),
        zeroinflated.binomial = present * rbinom(n, 8, p))
      trials <- name %in% c("trials", "betabinomial", "zeroinflated.binomial")
      form <- if (trials) cbind(r, size - r) ~ x + (1 | site) else r ~ x + (1 | site)
      form <- update(form, if (phylo) . ~ . + (1 + x | sp__) else . ~ . + (1 + x | sp))
      cov <- if (phylo) list(sp = s$phy)
      fit <- pglmm_no_prior_warning(form, d, family = families[[name]], cov_ranef = cov, bayes = TRUE,
                                    bayes_options = list(num.threads = "1:1"))
      ml <- qpglmm(form, d, family = families[[name]], cov_ranef = cov)
      pair <- if (phylo) "1+x|sp__" else "1+x|sp"
      # the correlation estimated by ML in the credible interval, and the
      # fixed effects of ML (in their standard errors)
      ci <- confint(fit, parm = paste0(pair, ":cor"))
      r <- ml$spatial$cor[[pair]]
      expect_true(ci[1] < r && r < ci[2] + 0.05, label = paste(name, pair, "interval has the ML estimate"))
      expect_lt(max(abs(as.vector(fit$B) - as.vector(ml$B)) / as.vector(ml$B.se)), 0.5, label = paste(name, pair))
      expect_true(all(is.finite(predict(fit, d[1:3, ], type = "response", se.fit = TRUE)$se.fit)))
      expect_true(all(is.finite(as.matrix(simulate(fit, 2, re.form = NA)))))
    }
  }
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
