# Helpers shared by the test files (sourced by testthat before the tests)

# the boundary (singular) fit message is tested in test-pglmm-optimizer.R
options(phyr.boundary.message = FALSE)
# the message about covariance matrices and phylogenies is tested in test-pglmm-sparse.R
options(phyr.matrix.hint = FALSE)
# the message about covariates of random slopes is tested in test-pglmm-correlated.R
options(phyr.center.hint = FALSE)

# evaluate without messages and warnings
quiet <- function(expr) suppressWarnings(suppressMessages(expr))

# pglmm() without messages and warnings
qpglmm <- function(...) quiet(pglmm(...))

# INLA can be installed without a working inla binary (the binary is missing on
# Linux arm64 and on some macOS builds), so skip_if_not_installed("INLA") is not
# enough: check once that a tiny model can be fitted.
inla_works <- local({
  ok <- NULL
  function() {
    if (is.null(ok)) {
      ok <<- requireNamespace("INLA", quietly = TRUE) && isTRUE(tryCatch({
        fit <- quiet(INLA::inla(y ~ 1, data = data.frame(y = c(0.1, -0.3, 0.5, 1.2)),
                                num.threads = "1:1"))
        is.numeric(fit$summary.fixed$mean)
      }, error = function(e) FALSE))
    }
    ok
  }
})

# Tests that take 10 seconds or more run only with the environment variable
# PHYR_TEST_SLOW=true (set in the GitHub workflows), so that the suite is quick
# to run while developing: Sys.setenv(PHYR_TEST_SLOW = "true") runs them all.
skip_slow <- function() {
  if (!identical(tolower(Sys.getenv("PHYR_TEST_SLOW")), "true")) {
    testthat::skip("slow test (set PHYR_TEST_SLOW=true to run it)")
  }
}

# Tests of 3 seconds or more are skipped on CRAN, whose checks have a time limit
# (not with PHYR_TEST_SLOW=true, nor with NOT_CRAN=true, e.g. devtools::test())
skip_long_on_cran <- function() {
  if (!identical(tolower(Sys.getenv("PHYR_TEST_SLOW")), "true")) testthat::skip_on_cran()
}

skip_if_no_inla <- function() {
  testthat::skip_if_not_installed("INLA")
  if (!inla_works()) testthat::skip("INLA is installed but its inla binary does not run here")
}

# The models of INLA defined in R (those of correlated intercepts and slopes) run in
# the R inside its program, which does not load the packages of a newer R
skip_if_no_rgeneric <- local({
  ok <- NULL
  function() {
    skip_if_no_inla()
    if (is.null(ok)) ok <<- pglmm_inla_rgeneric_works()
    if (!ok) testthat::skip("the models of INLA defined in R (rgeneric) do not run here")
  }
})

# Simulated community data for tests: nsp species of a coalescent tree phy
# (tips sp1, sp2, ...) at nsite sites (s1, s2, ...), with a covariate x and the
# linear predictor eta = b0 + b * x + a phylogenetic effect (sd_phy; the
# covariance matrix of the tree scaled to a maximum of one) + a species effect
# (sd_sp) + a site effect (sd_site). Responses: y (gaussian), pa (binary), cnt
# (poisson) and succ of n trials (1 to 4), with fail = n - succ.
sim_pglmm_data <- function(nsp = 20, nsite = 5, seed = 1, b0 = 0, b = 0.4, sd_phy = 1,
                           sd_sp = 0, sd_site = 0.5) {
  set.seed(seed)
  phy <- ape::rcoal(nsp, tip.label = paste0("sp", seq_len(nsp)))
  d <- expand.grid(sp = phy$tip.label, site = paste0("s", seq_len(nsite)), stringsAsFactors = FALSE)
  i <- match(d$sp, phy$tip.label)
  j <- match(d$site, unique(d$site))
  V <- ape::vcv(phy)
  V <- V / max(V)
  d$x <- rnorm(nrow(d))
  eta <- b0 + b * d$x + sd_phy * as.vector(t(chol(V)) %*% rnorm(nsp))[i] +
    rnorm(nsp, sd = sd_sp)[i] + rnorm(nsite, sd = sd_site)[j]
  d$y <- eta + rnorm(nrow(d))
  d$pa <- rbinom(nrow(d), 1, plogis(eta))
  d$cnt <- rpois(nrow(d), exp(eta))
  d$n <- sample(1:4, nrow(d), replace = TRUE)
  d$succ <- rbinom(nrow(d), d$n, plogis(eta))
  d$fail <- d$n - d$succ
  list(d = d, phy = phy)
}

# Data with correlated intercepts and slopes of the species (rho), used by the
# tests of (1 + x | sp)
sim_cor_data <- function(nsp = 40, nsite = 15, rho = 0.6, seed = 2, phylo = TRUE, keep = 0.6) {
  set.seed(seed)
  phy <- ape::rcoal(nsp, tip.label = paste0("t", seq_len(nsp)))
  L <- if (phylo) t(chol(ape::vcv(phy, corr = TRUE))) else diag(nsp)
  z0 <- rnorm(nsp)
  b0 <- as.vector(L %*% z0)
  b1 <- 0.6 * as.vector(L %*% (rho * z0 + sqrt(1 - rho^2) * rnorm(nsp)))
  d <- expand.grid(sp = phy$tip.label, site = paste0("s", seq_len(nsite)), stringsAsFactors = FALSE)
  d$x <- rnorm(nrow(d))
  i <- match(d$sp, phy$tip.label)
  d$eta <- 0.3 * d$x + b0[i] + b1[i] * d$x + rnorm(nsite, 0, 0.5)[match(d$site, unique(d$site))]
  d$y <- d$eta + rnorm(nrow(d))
  d$count <- rpois(nrow(d), exp(0.5 * d$eta + 0.3))
  list(d = d[runif(nrow(d)) < keep, ], phy = phy)
}

# A fit whose standard errors of predictions are given the variances (as those of fits of
# earlier versions)
given_par <- function(m) {
  m["par.cov"] <- list(NULL)
  m
}
