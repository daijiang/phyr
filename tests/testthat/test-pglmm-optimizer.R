# The optimizer of the likelihood: restarts from the corners of pairs of terms, local
# optima, results that do not depend on the units of the data, and estimates at the
# boundary (spatial and temporal terms: see also test-pglmm-temporal.R and
# test-pglmm-spatial.R)

# ---- local optima and restarts ----

test_that("the default optimizer of sparse = TRUE avoids a known poor optimum", {
  # data where Nelder-Mead (the previous default) stopped 0.21 log-likelihood
  # units below the optimum found by the default code
  set.seed(4)
  phy <- ape::rtree(25)
  phy$tip.label <- paste0("sp", 1:25)
  phs <- ape::rtree(8)
  phs$tip.label <- paste0("s", 1:8)
  d <- expand.grid(sp = phy$tip.label, site = phs$tip.label, stringsAsFactors = FALSE)
  d$x <- rnorm(nrow(d))
  V <- ape::vcv(phy)
  V <- V / max(V)
  b_phy <- as.vector(t(chol(V)) %*% rnorm(25))
  b_site <- rnorm(8)
  e_nest <- as.vector(t(chol(V)) %*% matrix(rnorm(25 * 8), 25)) * 0.7
  d$y <- 1 + 0.5 * d$x + b_phy[match(d$sp, phy$tip.label)] + b_site[match(d$site, phs$tip.label)] +
    e_nest + rnorm(nrow(d))
  d <- d[sort(sample(nrow(d), round(0.7 * nrow(d)))), ]
  f <- y ~ x + (1 | sp__) + (1 | site__) + (1 | sp__@site__) + (1 | sp@site__)
  cr <- list(sp = phy, site = phs)
  # the reference is the best of two careful dense fits: one optimizer alone
  # can stop at the poor optimum with some BLAS (subplex did on macOS CI)
  ref <- max(vapply(c("subplex", "bobyqa"), function(o) {
    pglmm(f, d, sparse = FALSE, cov_ranef = cr, standardize_cov = FALSE, optimizer = o, reltol = 1e-10,
          maxit = 5000)$logLik
  }, numeric(1)))
  m2 <- pglmm(f, d, cov_ranef = cr, standardize_cov = FALSE, sparse = TRUE)
  expect_gte(m2$logLik, ref - 1e-4)
  # the other optimizers can be chosen
  for (o in c("nelder-mead-nlopt", "bobyqa")) {
    expect_true(is.finite(pglmm(f, d, cov_ranef = cr, sparse = TRUE, optimizer = o)$logLik))
  }
})

test_that("zero-inflated models fit from the default start (log densities not concave)", {
  # the observed information of a zero is negative where its log density is
  # convex: M was not positive definite at the start (v = 0) and the fits
  # failed ("NA/NaN gradient evaluation") for 7 of 20 such data sets
  set.seed(1)
  d <- expand.grid(sp = factor(1:30), site = factor(1:15))
  d$x <- rnorm(nrow(d))
  eta <- 1.3 + 0.5 * d$x + rnorm(30, sd = 0.8)[d$sp] + rnorm(15, sd = 0.5)[d$site]
  d$y <- rpois(nrow(d), exp(eta)) * (runif(nrow(d)) > 0.6)
  m <- pglmm(y ~ x + (1 | sp) + (1 | site), data = d, family = "zeroinflated.poisson", REML = TRUE,
             add.obs.re = FALSE)
  # (the fit from a start where it worked)
  m0 <- pglmm(y ~ x + (1 | sp) + (1 | site), data = d, family = "zeroinflated.poisson", s2.init = 0.05, REML = TRUE,
              add.obs.re = FALSE)
  expect_equal(m$logLik, m0$logLik, tolerance = 1e-8)
  expect_equal(m$logLik, -668.6678, tolerance = 1e-6)
  # non-positive definite matrices are an error of phyr (Matrix 1.7 gives
  # "leading principal minor ... is not positive" after CHOLMOD's warning)
  pre <- list(L = NULL, ldl = FALSE)
  M <- Matrix::forceSymmetric(Matrix::Matrix(diag(3) - 2, sparse = TRUE))
  expect_error(phyr:::pglmm_laplace_factor(pre, M), "The matrix of the mode is not positive definite")
  # with auxiliary variables (repulsion), the LDL' factorization of K =
  # [M0 C; C' -B] does not fail: M = M0 + C B^-1 C' is positive definite only
  # when D has as many negative pivots as auxiliary variables (K had been
  # accepted with M indefinite, and the mode was then a saddle point)
  pre <- list(L = NULL, ldl = TRUE, q = 2L, qa = 3L)
  K <- function(m0) Matrix::forceSymmetric(Matrix::Matrix(
    rbind(c(1, 0, 0), c(0, m0, 1), c(0, 1, -1)), sparse = TRUE))
  expect_error(phyr:::pglmm_laplace_factor(pre, K(-3)), "The matrix of the mode is not positive definite")
  expect_equal(sum(Matrix::diag(phyr:::pglmm_laplace_factor(pre, K(1))) < 0), 1L)
  skip_on_cran()
  skip_if_not_installed("glmmTMB")
  g <- glmmTMB::glmmTMB(y ~ x + (1 | sp) + (1 | site), data = d, family = poisson, ziformula = ~1, REML = TRUE)
  expect_equal(m$logLik, as.numeric(logLik(g)), tolerance = 1e-6)
})

test_that("joint ML fits restart from the corners of pairs of terms (zero-inflated negative binomial)", {
  skip_on_cran()
  # from the solution with b in the mode, the joint fit stayed at an optimum
  # with 1|sp__ at zero, 0.40 below that of glmmTMB (-681.064)
  set.seed(3)
  tr <- ape::rcoal(30)
  tr$tip.label <- paste0("s", 1:30)
  d <- expand.grid(sp = tr$tip.label, site = paste0("site", 1:15), stringsAsFactors = FALSE)
  V <- ape::vcv(tr)
  V <- V / mean(diag(V))
  bsp <- setNames(as.vector(t(chol(V)) %*% rnorm(30)) * 0.7, tr$tip.label)
  bsite <- setNames(rnorm(15, sd = 0.5), paste0("site", 1:15))
  d$x <- rnorm(nrow(d))
  d$eta <- 0.3 + 0.5 * d$x + bsp[d$sp] + bsite[d$site] + rnorm(30)[match(d$sp, tr$tip.label)] * 0.3
  set.seed(3)
  y0 <- rpois(nrow(d), exp(d$eta + 1)) * (runif(nrow(d)) > 0.6) # (as in the original check)
  d$y <- rnbinom(nrow(d), mu = exp(d$eta + 1), size = 3) * (runif(nrow(d)) > 0.6)
  m <- pglmm(y ~ x + (1 | sp__) + (1 | site), data = d, family = "zeroinflated.nbinomial",
             cov_ranef = list(sp = tr), REML = FALSE)
  expect_gt(m$ss[["1|sp__"]], 0.1)
  skip_if_not_installed("glmmTMB")
  d$spf <- factor(d$sp, levels = tr$tip.label)
  d$dummy <- factor(1)
  rownames(V) <- colnames(V) <- tr$tip.label
  g <- glmmTMB::glmmTMB(y ~ x + (1 | spf) + propto(0 + spf | dummy, V) + (1 | site), ziformula = ~1,
                        data = d, family = glmmTMB::nbinom2)
  expect_equal(m$logLik, as.numeric(logLik(g)), tolerance = 1e-6)
})

test_that("a better optimum behind a corner of a pair of terms is found (gamma model)", {
  # (the restart from this corner is 3.7 units worse after 2 iterations, but its
  # optimum is 0.67 better than that of the first run)
  set.seed(160)
  tr <- ape::rcoal(60)
  V <- ape::vcv(tr)
  R <- chol(V / max(V))
  d <- expand.grid(sp = tr$tip.label, site = paste0("s", 1:10), stringsAsFactors = TRUE)
  d$x <- rnorm(nrow(d))
  k <- match(d$sp, tr$tip.label)
  eta <- 0.4 + 0.5 * d$x + sqrt(0.5) * as.vector(crossprod(R, rnorm(60)))[k] + 0.5 * rnorm(60)[k] +
    rnorm(10, 0, 0.4)[d$site]
  d$y <- rgamma(nrow(d), 2, 2 / exp(eta))
  fit <- function(...) {
    suppressMessages(pglmm(y ~ x + (1 | sp__) + (1 | site), data = d, family = "Gamma", REML = FALSE,
                           cov_ranef = list(sp = tr), ...))
  }
  m <- fit()
  expect_gt(m$logLik, fit(s2.init = c(0.24, 1e-6, 0.09))$logLik - 1e-5)
  expect_equal(m$ss[["1|sp__"]], 0)
})

test_that("Gamma and beta models whose dispersion goes to zero", {
  # one observation of each combination of the nested term, with little or no
  # residual variation: weights of up to 1e8. The mode searches stopped early in
  # some of the differences of the Hessian, and the standard error of the
  # intercept was up to 14 times too small, depending on the units of y
  sim <- function(seed) {
    set.seed(seed)
    d <- expand.grid(sp = paste0("sp", 1:20), year = 1:15)
    d$x <- rnorm(nrow(d))
    u <- matrix(rnorm(300, 0, 0.8), 20) %*% chol(0.8^abs(outer(1:15, 1:15, "-")))
    d$eta <- 0.4 * d$x + as.vector(u)
    d
  }
  fit <- function(y, d, family) {
    d$y <- y
    suppressWarnings(suppressMessages(
      pglmm(y ~ x + (1 | sp@year__), data = d, family = family, cov_ranef = list(year = pglmm_ar1()), REML = FALSE)
    ))
  }
  d <- sim(7)
  se <- vapply(c(1, 1.001, 1.1), function(k) fit(exp(d$eta) * k, d, "Gamma")$B.se[, 1], numeric(2))
  # (glmmTMB: 0.12088)
  expect_equal(se[1, ], rep(0.12088, 3), tolerance = 1e-3)
  expect_equal(se[2, 2:3], se[2, c(1, 1)], tolerance = 1e-3)
  expect_equal(fit(plogis(d$eta), d, "beta")$B.se[, 1], c(0.12088, 0.021864), tolerance = 1e-3, ignore_attr = TRUE)
  # an optimum inside (shape of 90), 0.08 log-likelihood units better than that
  # with a dispersion of zero
  d <- sim(3)
  ll <- vapply(c(1, 1.001, 1.1), function(k) {
    m <- fit(exp(d$eta) * k, d, "Gamma")
    c(m$logLik + sum(log(m$Y)), m$shape)
  }, numeric(2))
  expect_equal(ll[1, ], rep(-221.8115, 3), tolerance = 1e-5)
  expect_equal(ll[2, ], rep(90.12, 3), tolerance = 0.02)
  # the log density and its derivative in the dispersion, near its lower bound
  f <- pglmm_family_gamma()$laplace(c(1, 2, 3), 1)
  eta <- log(c(1, 2, 3)) + c(1e-4, -2e-4, 1e-4)
  for (phi in c(1e-3, 1e-5)) {
    expect_equal(sum(dgamma(c(1, 2, 3), 1 / phi, rate = 1 / (phi * exp(eta)), log = TRUE)), f$fam(eta, phi)$logp + f$const,
                 tolerance = 1e-6)
    h <- phi * 1e-3
    expect_equal(f$dphi(eta, phi)$lphi, (f$fam(eta, phi + h)$logp - f$fam(eta, phi - h)$logp) / (2 * h), tolerance = 1e-5)
  }
})

test_that("Hessians from finite differences are computed again when they are not symmetric", {
  A <- matrix(c(4, 1, 1, 3), 2)
  # a gradient with an error at one of the points
  g <- function(x) as.vector(A %*% x) + (if (x[1] > 0.5 && x[1] < 0.5005) c(0, 0.001) else 0)
  expect_equal(pglmm_num_hessian_grad(g, c(0.5, 1)), A, tolerance = 1e-6)
  bad <- function(x) as.vector(A %*% x) + (if (x[1] > 0.5) c(0, 0.1) else 0)
  expect_null(pglmm_num_hessian_grad(bad, c(0.5, 1)))
  expect_equal(pglmm_hess_asymmetry(A), 0)
})

test_that("REML beta models do not stop at the starting values (a bad warm start of the mode)", {
  # a trial point with the variance near zero left a mode with large v, a bad
  # start at the next point: the fit stopped at the starting variance (0.25)
  # with a log-likelihood of about -2e5, and no warning
  set.seed(6)
  d <- data.frame(site = factor(rep(1:12, each = 25)), x = rnorm(300))
  mu <- plogis(-0.2 + 0.4 * d$x + rnorm(12, 0, 0.3)[d$site])
  d$b <- rbeta(300, mu * 10, (1 - mu) * 10)
  m <- suppressWarnings(pglmm(b ~ x + (1 | site), d, family = "beta", REML = TRUE))
  expect_gt(m$logLik, 100)
  expect_false(isTRUE(all.equal(m$s2r, 0.25)))
  skip_on_cran()
  skip_if_not_installed("glmmTMB")
  g <- glmmTMB::glmmTMB(b ~ x + (1 | site), d, family = glmmTMB::beta_family(), REML = TRUE)
  expect_equal(m$logLik, as.numeric(logLik(g)), tolerance = 1e-6)
  expect_equal(unname(m$s2r), unname(glmmTMB::VarCorr(g)$cond$site[1]), tolerance = 1e-4)
})

test_that("Gamma and beta models with a variance at zero give no warnings", {
  # (the factorization of a matrix that is not positive definite, at a bad
  # start of the mode, and digamma(0) in the line search, gave warnings)
  set.seed(2)
  nsp <- 30
  phy <- ape::rcoal(nsp)
  phy$tip.label <- paste0("sp", seq_len(nsp))
  d <- expand.grid(sp = phy$tip.label, site = paste0("s", 1:6), stringsAsFactors = FALSE)
  d$x <- rnorm(nrow(d))
  # no species effects: the variances are estimated at (or near) zero
  d$yg <- rgamma(nrow(d), 3, 3 / exp(0.3 + 0.5 * d$x))
  d$yb <- rbeta(nrow(d), 4 * plogis(d$x), 4 * (1 - plogis(d$x)))
  for (r in c(TRUE, FALSE)) {
    g <- expect_no_warning(suppressMessages(pglmm(yg ~ x + (1 | sp__), data = d, family = "Gamma",
                                                  cov_ranef = list(sp = phy), REML = r)))
    b <- expect_no_warning(suppressMessages(pglmm(yb ~ x + (1 | sp__), data = d, family = "beta",
                                                  cov_ranef = list(sp = phy), REML = r)))
  }
})

# ---- units and location of the data ----

test_that("random slopes do not depend on the units of their covariate", {
  set.seed(1)
  d <- data.frame(sp = rep(paste0("sp", 1:15), 10), x = rnorm(150))
  e <- rnorm(15)[match(d$sp, unique(d$sp))] * d$x
  d$count <- rpois(150, exp(e))
  d$y <- e + rnorm(150)
  for (response in c("y", "count")) for (REML in c(TRUE, FALSE)) {
    fit <- function(k) {
      d$z <- d$x * k
      pglmm(as.formula(paste(response, "~ x + (z | sp) + (1 | sp)")), data = d, REML = REML, add.obs.re = FALSE,
            family = if (response == "y") "gaussian" else "poisson")
    }
    ref <- fit(1)
    # (with small units, the variance of the slope stayed at zero; with large
    # ones, it was taken as zero for the standard errors and the messages)
    for (k in c(1e-6, 1e5)) {
      m <- fit(k)
      expect_equal(m$logLik, ref$logLik, tolerance = 1e-7)
      expect_equal(m$s2r * c(k^2, 1), ref$s2r, tolerance = 1e-3)
      expect_equal(m$B.se, ref$B.se, tolerance = 1e-4)
      expect_equal(attr(pglmm_is_singular(m), "terms"), attr(pglmm_is_singular(ref), "terms"))
    }
  }
})

test_that("covariates with a large mean do not change slopes, standard errors or logLik", {
  skip_on_cran()
  set.seed(6)
  phy <- ape::rcoal(30, tip.label = paste0("sp", 1:30))
  d <- expand.grid(sp = phy$tip.label, site = paste0("s", 1:8))
  d$x <- rnorm(nrow(d))
  d$y <- rnorm(nrow(d)) + rnorm(30)[as.integer(d$sp)] + 0.5 * rnorm(8)[as.integer(d$site)]
  d$yb <- rbinom(nrow(d), 1, plogis(d$y - mean(d$y)))
  d$cnt <- rpois(nrow(d), exp(0.5 + 0.3 * (d$y - mean(d$y))))
  d2 <- d
  d2$x <- d$x + 1e5 # e.g. coordinates in metres
  for (fam in c("gaussian", "binomial", "poisson")) {
    for (reml in c(TRUE, FALSE)) {
      f <- as.formula(paste(c(gaussian = "y", binomial = "yb", poisson = "cnt")[fam],
                            "~ x + (1 | sp__) + (1 | site)"))
      m1 <- qpglmm(f, data = d, family = fam, cov_ranef = list(sp = phy), REML = reml)
      m2 <- qpglmm(f, data = d2, family = fam, cov_ranef = list(sp = phy), REML = reml)
      lab <- paste(fam, reml)
      expect_equal(m2$B[2], m1$B[2], tolerance = 1e-5, label = lab)
      expect_equal(m2$B.se[2], m1$B.se[2], tolerance = 1e-4, label = lab)
      expect_equal(m2$B[1] + 1e5 * m2$B[2], m1$B[1], tolerance = 1e-4, label = lab)
      expect_equal(m2$logLik, m1$logLik, tolerance = 1e-7, label = lab)
    }
  }
})

test_that("profiles, standard errors and fits do not depend on the units of the data", {
  set.seed(1)
  tree <- ape::rcoal(20, tip.label = paste0("sp", 1:20))
  d <- expand.grid(sp = tree$tip.label, site = paste0("s", 1:8), stringsAsFactors = FALSE)
  d$x <- rnorm(160)
  eta <- 0.5 * d$x + as.vector(t(chol(ape::vcv(tree, corr = TRUE))) %*% rnorm(20))[match(d$sp, tree$tip.label)]
  d$y <- eta + rnorm(8)[match(d$site, unique(d$site))] + rnorm(160)
  d$sv <- runif(160, 0.1, 0.4)
  cr <- list(sp = tree)
  fit <- function(formula, ...) suppressWarnings(suppressMessages(pglmm(formula, data = d, cov_ranef = cr, ...)))
  # the units of the response: the likelihood ratios were 318 instead of 58,
  # and the intervals had no width or missing limits
  for (samp.var in c(FALSE, TRUE)) {
    stats.of <- function(s) {
      d$z <<- d$y * s
      d$v <<- d$sv * s^2
      m <- if (samp.var) fit(z ~ x + (1 | sp__) + (1 | site), samp_var = v) else fit(z ~ x + (1 | sp__) + (1 | site))
      list(LR = c(pglmm_profile_LRT(m, 2)$LR, pglmm_profile_LRT(m, 3)$LR), ci = confint(m)[-(1:2), ] / s^2)
    }
    expected <- stats.of(1)
    for (s in c(1e-5, 1e4)) expect_equal(stats.of(s), expected, tolerance = 1e-3)
  }
  # covariates that are far from zero: predict() stopped (singular system),
  # and the limits of confint() were missing for REML fits
  d$n <- rpois(160, exp(eta))
  d$year <- sample(1950:2020, 160, TRUE)
  d$centred <- d$year - 1985
  for (family in c("gaussian", "poisson")) {
    r <- lapply(list(n ~ year + I(year^2) + (1 | sp__), n ~ centred + I(centred^2) + (1 | sp__)), function(f) {
      m <- fit(f, family = family)
      list(logLik(m)[1], predict(m, se.fit = TRUE)$se.fit, pglmm_profile_LRT(m, 2)$LR, unname(confint(m)[4:5, ]))
    })
    expect_equal(r[[1]], r[[2]], tolerance = 1e-4)
  }
  # the same without an intercept, but with a factor
  d$g <- factor(rep(1:4, 40))
  d$far <- d$x + 5e6
  near <- fit(y ~ 0 + g + x + (1 | sp))
  far <- fit(y ~ 0 + g + far + (1 | sp))
  expect_equal(logLik(far)[1], logLik(near)[1], tolerance = 1e-7)
  expect_equal(c(far$B[5], far$B.se[5]), c(near$B[5], near$B.se[5]), tolerance = 1e-5)
})

# ---- estimates at the boundary ----

# Boundary (singular) fits: pglmm_is_singular() and the message of pglmm()

boundary_data <- function(sp_sd = 0, seed = 2) {
  set.seed(seed)
  nsp <- 40
  phy <- ape::rcoal(nsp, tip.label = paste0("sp", 1:nsp))
  d <- expand.grid(sp = phy$tip.label, site = paste0("s", 1:15), stringsAsFactors = FALSE)
  d$x <- rnorm(nrow(d))
  u_sp <- rnorm(nsp, sd = sp_sd)
  d$y <- 0.3 * d$x + rnorm(15, sd = 0.6)[match(d$site, paste0("s", 1:15))] +
    u_sp[match(d$sp, phy$tip.label)] + rnorm(nrow(d))
  d$pa <- rbinom(nrow(d), 1, plogis(d$y))
  list(d = d, phy = phy)
}

test_that("fits with a variance at zero are singular, with a message", {
  old0 <- options(phyr.boundary.message = TRUE)
  on.exit(options(old0), add = TRUE)
  b <- boundary_data(sp_sd = 0)
  expect_message(m <- pglmm(y ~ x + (1 | sp__) + (1 | site), data = b$d, cov_ranef = list(sp = b$phy)),
                 "boundary \\(singular\\) fit: the variances of 1\\|sp, 1\\|sp__ are")
  s <- pglmm_is_singular(m)
  expect_true(s)
  expect_equal(attr(s, "terms"), c("1|sp", "1|sp__"))
  # binomial (Laplace): standard deviations on the link scale
  m2 <- suppressMessages(pglmm(pa ~ x + (1 | sp__) + (1 | site), data = b$d, family = "binomial",
                               cov_ranef = list(sp = b$phy)))
  expect_true("1|sp__" %in% attr(pglmm_is_singular(m2), "terms"))
  # the option turns the message off
  options(phyr.boundary.message = FALSE)
  expect_no_message(pglmm(y ~ x + (1 | sp__) + (1 | site), data = b$d, cov_ranef = list(sp = b$phy)))
  # pglmm_compare(): no phylogenetic signal in a trait
  dd <- data.frame(y = rnorm(40), row.names = b$phy$tip.label)
  options(phyr.boundary.message = TRUE)
  mc <- suppressMessages(suppressWarnings(pglmm_compare(y ~ 1, data = dd, phy = b$phy)))
  if (pglmm_is_singular(mc)) {
    expect_message(suppressWarnings(pglmm_compare(y ~ 1, data = dd, phy = b$phy)),
                   class = "phyr_message_boundary")
  }
})

test_that("fits away from the boundary are not singular, without a message, on any scale of the response", {
  old <- options(phyr.boundary.message = TRUE)
  on.exit(options(old))
  b <- boundary_data(sp_sd = 1)
  expect_no_message(m <- pglmm(y ~ x + (1 | sp) + (1 | site), data = b$d))
  expect_false(pglmm_is_singular(m))
  expect_length(attr(pglmm_is_singular(m), "terms"), 0)
  # a larger tolerance flags the term with the smallest standard deviation
  expect_true(pglmm_is_singular(m, tol = 10))
  # the check does not depend on the scale of a gaussian response
  b$d$y <- b$d$y * 1e4
  expect_false(pglmm_is_singular(qpglmm(y ~ x + (1 | sp) + (1 | site), data = b$d)))
})

test_that("variances that the data do not determine are bounded, with a warning", {
  set.seed(1)
  phy <- ape::rcoal(15, tip.label = paste0("sp", 1:15))
  d <- expand.grid(sp = phy$tip.label, site = paste0("s", 1:10), stringsAsFactors = FALSE)
  d$x <- rnorm(nrow(d))
  d$pa <- as.numeric(d$sp == "sp1") # all the presences in one species
  fit <- function(...) {
    pglmm(pa ~ x + (1 | sp__) + (1 | site), data = d, family = "binomial", cov_ranef = list(sp = phy), ...)
  }
  # (REML: an error, the variance going to 1e16)
  expect_warning(m <- fit(REML = TRUE), "standard deviation of .*1\\|sp.* is very large")
  expect_lte(max(sqrt(m$s2r)), 100 * (1 + 1e-8))
  expect_true(all(is.finite(m$B.se)))
  expect_warning(fit(REML = FALSE), "standard deviation of 1\\|sp is very large")
  # (the bound is that of the values of the terms: not for a covariate with small units)
  d$count <- rpois(nrow(d), exp(rnorm(15)[match(d$sp, phy$tip.label)] * d$x))
  d$x.small <- d$x * 1e-6
  expect_no_warning(m1 <- pglmm(count ~ x + (x | sp), data = d, family = "poisson", add.obs.re = FALSE))
  expect_no_warning(m2 <- pglmm(count ~ x + (x.small | sp), data = d, family = "poisson", add.obs.re = FALSE))
  expect_gt(m1$s2r, 0.1)
  expect_equal(m2$s2r * 1e-12, m1$s2r, tolerance = 1e-4, ignore_attr = TRUE)
  expect_equal(m2$logLik, m1$logLik, tolerance = 1e-7)
})

test_that("a residual variance of (nearly) zero: the fit is at the optimum, and confint() has its limits", {
  # (one observation per species and site, all the variation in the random terms)
  small_residual_data <- function(seed) {
    set.seed(seed)
    phy <- ape::rtree(10, tip.label = paste0("s", 1:10))
    d <- expand.grid(sp = phy$tip.label, site = paste0("p", 1:8), stringsAsFactors = FALSE)
    d$g <- sample(letters[1:3], 80, TRUE)
    d$y <- as.vector(t(chol(ape::vcv(phy))) %*% matrix(rnorm(80), 10)) + rnorm(30)[as.integer(factor(paste(d$sp, d$g)))]
    list(d = d, phy = phy)
  }
  form <- y ~ 1 + (1 | sp__@site) + (1 | sp@g)
  # the optimizer stopped 0.8 log-likelihood units too low
  z <- small_residual_data(18)
  m <- qpglmm(form, z$d, cov_ranef = list(sp = z$phy), REML = TRUE)
  expect_lt(m$s2resid, 1e-4)
  expect_equal(m$logLik, -121.3527, tolerance = 1e-5) # (optim() with the dense likelihood)
  # the profiles went to ratios of the variances where the likelihood is
  # lost in rounding errors: missing limits, and "a larger log-likelihood"
  z <- small_residual_data(4)
  m <- qpglmm(form, z$d, cov_ranef = list(sp = z$phy), REML = TRUE)
  expect_lt(m$s2resid, 1e-4)
  expect_no_warning(ci <- confint(m))
  expect_true(all(is.finite(ci)))
  v <- m$s2n
  expect_true(all(ci[names(v), 1] < v & v < ci[names(v), 2]))
})

test_that("the solution is the best point when nlminb() returns the parameters of a rejected step", {
  # (a small data set where it did: the fit was 1.0 log-likelihood units below that of the
  # model without the nested term, whose variance is zero)
  set.seed(158)
  nsp <- sample(c(6, 10, 20), 1)
  nsite <- sample(c(3, 6, 10), 1)
  phy <- ape::rcoal(nsp, tip.label = paste0("s", 1:nsp))
  U <- t(chol(ape::vcv(phy, corr = TRUE)))
  d <- expand.grid(sp = phy$tip.label, site = paste0("p", 1:nsite), stringsAsFactors = FALSE)
  i <- match(d$sp, phy$tip.label)
  j <- match(d$site, unique(d$site))
  d$x <- rnorm(nsite)[j]
  d$t <- as.vector(U %*% rnorm(nsp))[i]
  v <- rexp(3, 3) * rbinom(3, 1, 0.7)
  eta <- 0.3 + 0.3 * d$x + sqrt(v[1]) * as.vector(U %*% rnorm(nsp))[i] + rnorm(nsp, 0, sqrt(v[2]))[i] +
    rnorm(nsite, 0, sqrt(v[3]))[j]
  d$y <- eta + rnorm(nrow(d), 0, 0.7)
  rpois(nrow(d), exp(eta)) # (the random numbers of the data set)
  rbinom(nrow(d), 1, plogis(eta))
  runif(nrow(d))
  d <- d[sort(sample(nrow(d), ceiling(0.8 * nrow(d)))), ]
  fit <- function(formula) quiet(pglmm(formula, d, cov_ranef = list(sp = phy), REML = TRUE))
  without <- fit(y ~ x + t + (1 | sp__) + (1 | site))
  nested <- fit(y ~ x + t + (1 | sp__) + (1 | site) + (1 | sp__@site))
  expect_equal(nested$logLik, without$logLik, tolerance = 1e-6)
  # nlminb() replaced by a function that returns a wrong point
  wrong <- function(start, objective, ...) {
    list(par = start, objective = objective(start / 2), convergence = 0L, iterations = 1L,
         evaluations = c("function" = 2L, gradient = 0L), message = "")
  }
  testthat::local_mocked_bindings(nlminb = wrong, .package = "stats")
  out <- pglmm_laplace_optim(function(x) x^2, 2, 0, list())
  expect_equal(out$par, 1)
  expect_equal(out$objective, 1)
})

test_that("a dispersion at zero, with all the variation in the random terms, is checked for a better optimum", {
  # (seen in a hurdle Gamma model with (1 | sp@year__), 4 log-likelihood units below the optimum, but there it
  # depended on rounding errors: here, a function of a variance and a dispersion with two such optima)
  f <- function(x) {
    min(4 + 10 * (x[1] - 1.3)^2 + 10 * x[2], 40 * (x[1] - 0.3)^2 + 5 * (x[2] - 0.5)^2)
  }
  run <- function(x, iter.max = 100) {
    nlminb(x, f, lower = c(pglmm_var_lb, 1e-8), control = list(iter.max = iter.max))
  }
  x0 <- c(1, 0.5)
  expect_equal(run(x0)$par, c(1.3, 1e-8), tolerance = 1e-4)
  best <- pglmm_optim_corners(run, x0, list(), var.idx = 1, disp.idx = 2)
  expect_equal(best$par, c(0.3, 0.5), tolerance = 1e-4)
})
