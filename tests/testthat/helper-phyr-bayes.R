# Data and functions shared by the test files of bayes = TRUE

sim_bayes_data <- function(nsp = 20, nsite = 4, seed = 3) {
  set.seed(seed)
  phy <- ape::rcoal(nsp)
  phy$tip.label <- paste0("sp", seq_len(nsp))
  d <- expand.grid(sp = phy$tip.label, site = paste0("s", seq_len(nsite)), stringsAsFactors = FALSE)
  V <- ape::vcv(phy)
  V <- V / max(V)
  i.sp <- match(d$sp, phy$tip.label)
  d$x <- rnorm(nrow(d))
  eta <- -0.3 + 0.6 * d$x + as.vector(t(chol(V)) %*% rnorm(nsp))[i.sp] + rnorm(nsp, 0, 0.5)[i.sp]
  d$n <- 6
  d$succ <- rbinom(nrow(d), d$n, plogis(eta))
  d$fail <- d$n - d$succ
  d$yb <- rbinom(nrow(d), 1, plogis(eta))
  d$y <- eta + rnorm(nrow(d))
  d$count <- rpois(nrow(d), exp(0.5 + 0.5 * eta))
  list(d = d, phy = phy)
}

# fits with one thread (fits of the same model can still differ by about 1e-3
# between runs, depending on the load of the machine)
fit_bayes <- function(formula, s, ..., bayes_options = list(num.threads = "1:1")) {
  pglmm_no_prior_warning(formula, data = s$d, cov_ranef = list(sp = s$phy), bayes = TRUE,
                         bayes_options = bayes_options, ...)
}

# pglmm() without the warning that a variance is about its prior: the fits of
# these tests use the default priors of INLA, with which several variances of
# the small simulated data sets are set by the prior (the warning is tested in
# test-pglmm-bayes.R, with phyr::pglmm())
pglmm_no_prior_warning <- function(...) {
  withCallingHandlers(phyr::pglmm(...), warning = function(w) {
    if (grepl("is about its prior", conditionMessage(w))) invokeRestart("muffleWarning")
  })
}

sim_bayes_sparse_data <- function(nsp = 25, nsite = 6) {
  set.seed(7)
  phy <- ape::rcoal(nsp)
  phy$tip.label <- paste0("sp", seq_len(nsp))
  phy_site <- ape::rcoal(nsite)
  phy_site$tip.label <- paste0("s", seq_len(nsite))
  d <- expand.grid(sp = phy$tip.label, site = phy_site$tip.label, stringsAsFactors = FALSE)
  V <- ape::vcv(phy)
  V <- V / max(V)
  d$x <- rnorm(nrow(d))
  i.sp <- match(d$sp, phy$tip.label)
  d$y <- 1 + 0.5 * d$x + as.vector(t(chol(V)) %*% rnorm(nsp))[i.sp] * 1.5 +
    rnorm(nsp, 0, 0.7)[i.sp] + rnorm(nsite)[match(d$site, phy_site$tip.label)] + rnorm(nrow(d))
  d$yb <- rbinom(nrow(d), 1, plogis(d$y - 1))
  list(d = d[sample(nrow(d), round(0.8 * nrow(d))), ], phy = phy, phy_site = phy_site)
}

# Fits of correlated intercepts and slopes with all the families and links, against
# maximum likelihood (phylo: with a phylogeny). The two halves are in files of
# their own, test-pglmm-bayes-correlated-families.R and -phylo.R, which can run at
# the same time: each takes about a minute.
expect_cor_families <- function(phylo) {
  families <- list(binomial = "binomial", probit = binomial("probit"), cloglog = binomial("cloglog"), trials = "binomial",
                   poisson = "poisson", nbinomial = "nbinomial", Gamma = "Gamma", beta = "beta",
                   ordbeta = "ordbeta", betabinomial = "betabinomial", zeroinflated.poisson = "zeroinflated.poisson",
                   zeroinflated.nbinomial = "zeroinflated.nbinomial", zeroinflated.binomial = "zeroinflated.binomial",
                   ordinal = "ordinal", tweedie = "tweedie", hurdle.Gamma = "hurdle.Gamma")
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
      ordbeta = phyr:::pglmm_family_ordbeta()$simulate(p, c(8, -1.5, 2), 1),
      betabinomial = rbinom(n, 8, beta(6)),
      zeroinflated.poisson = present * rpois(n, mu),
      zeroinflated.nbinomial = present * rnbinom(n, mu = mu, size = 2),
      zeroinflated.binomial = present * rbinom(n, 8, p),
      ordinal = 1 + findInterval(d$eta + rlogis(n), c(0, 1, 2)),
      tweedie = phyr:::pglmm_family_tweedie()$simulate(mu, c(1.2, 1.5), 1),
      hurdle.Gamma = present * rgamma(n, 3, 3 / mu))
    trials <- name %in% c("trials", "betabinomial", "zeroinflated.binomial")
    form <- if (trials) cbind(r, size - r) ~ x + (1 | site) else r ~ x + (1 | site)
    form <- update(form, if (phylo) . ~ . + (1 + x | sp__) else . ~ . + (1 + x | sp))
    cov <- if (phylo) list(sp = s$phy)
    fit <- pglmm_no_prior_warning(form, d, family = families[[name]], cov_ranef = cov, bayes = TRUE,
                                  bayes_options = list(num.threads = "1:1"))
    ml <- qpglmm(form, d, family = families[[name]], cov_ranef = cov, REML = TRUE)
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
