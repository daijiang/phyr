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
