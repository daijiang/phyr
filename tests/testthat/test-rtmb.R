# The analytic derivatives of the likelihoods against the automatic ones of the package RTMB,
# from likelihoods written separately (rtmb-reference.R). No model is fitted, except in the last
# test. (Longer comparisons: data-raw/rtmb-check.) The name of this file makes it the last one,
# as RTMB, once loaded, adds methods to functions such as solve() for the tests that follow.

skip_on_cran()
skip_if_not_installed("RTMB")

ref <- new.env(parent = asNamespace("RTMB"))
sys.source(test_path("rtmb-reference.R"), ref)

# the largest difference, relative to the values (or to the largest one, for those near zero)
rel_diff <- function(x, reference) max(abs(x - reference) / pmax(abs(reference), 1e-3 * max(abs(reference)), 1e-12))

test_that("families: the log densities and their derivatives", {
  set.seed(1)
  n <- 15
  eta <- rnorm(n, 0, 1.2)
  size <- rep(c(1, 4, 12), 5)
  wt <- runif(n, 0.3, 3)
  Z <- cbind(1, rnorm(n))
  count <- rnbinom(n, mu = exp(eta), size = 1)
  successes <- rbinom(n, size, plogis(eta))
  inside <- pmin(pmax(rbeta(n, 2 * plogis(eta), 2 * plogis(-eta)), 1e-3), 1 - 1e-3)
  with_zeros <- function(y) replace(y, seq(1, n, 3), 0)
  check <- function(family, y, phi = numeric(0), link = "logit", wt = NULL, Z = NULL, obs = FALSE, tolerance = 1e-9) {
    spec <- pglmm_family_spec(if (link == "logit") family else structure(family, link = link))
    if (family == "ordinal") spec <- spec$for_response(y) # (its number of categories)
    laplace <- do.call(spec$laplace, c(list(y, size, wt), if (grepl("^(zero|hurdle)", family)) list(Z), if (obs) list(obs = TRUE)))
    f <- laplace$fam(eta, if (length(phi)) phi else 0)
    f$logp <- f$logp + laplace$const
    if (is.function(f$dw)) f$dw <- f$dw()
    if (length(phi)) f <- c(f, laplace$dphi(eta, phi))
    density <- if (obs) ref$ref_density_obs(family) else ref$ref_density(family, link)
    reference <- ref$ref_family_derivatives(density, eta, phi, y, size, Z, if (is.null(wt)) 1 else wt)
    for (what in names(reference)) {
      expect_lt(rel_diff(f[[what]], reference[[what]]), tolerance, label = paste(family, link, what))
    }
  }
  for (link in c("logit", "probit", "cloglog")) check("binomial", successes, link = link)
  check("poisson", count, wt = wt)
  check("nbinomial", count, 0.7, wt = wt)
  check("Gamma", rgamma(n, 2) * exp(eta), 0.5, wt = wt)
  check("beta", inside, 0.2, wt = wt)
  check("betabinomial", successes, 0.3)
  check("ordbeta", replace(inside, 1:6, rep(0:1, 3)), c(0.2, -1, 0.7), wt = wt)
  category <- replace(1 + findInterval(eta + rlogis(n), c(0, 1, 2.5)), 1:4, 1:4)
  check("ordinal", category, log(c(0.9, 1.4)), wt = wt)
  check("ordinal", pmin(category, 2))
  check("tweedie", with_zeros(pmin(rgamma(n, 1.5) * exp(eta), 8)), c(-0.3, 0.4), wt = wt)
  check("hurdle.Gamma", with_zeros(rgamma(n, 2) * exp(eta)), c(0.5, 0.4), wt = wt)
  check("hurdle.Gamma", with_zeros(rgamma(n, 2) * exp(eta)), c(0.5, -0.5, 0.3), Z = Z)
  check("zeroinflated.poisson", with_zeros(count), 0.4, wt = wt)
  check("zeroinflated.binomial", with_zeros(successes), 0.4)
  check("zeroinflated.nbinomial", with_zeros(count), c(0.6, -0.5, 0.3), wt = wt, Z = Z)
  # (1|obs integrated out by quadrature)
  check("zeroinflated.poisson", with_zeros(count), c(-0.5, 0.3, 0.5), Z = Z, obs = TRUE, tolerance = 1e-6)
  check("zeroinflated.binomial", with_zeros(successes), c(0.4, 0.5), obs = TRUE, tolerance = 1e-6)
})

test_that("binomial(cloglog): the derivatives at large and small linear predictors", {
  fam <- function(eta, y, n) phyr:::family_binomial_cpp(eta, y, n - y, 2L)
  # failures: log(1 - p) = -exp(eta), whose derivatives are all -exp(eta) (dw was 2.6e10 times
  # too large at eta = 30, and NaN at -750)
  eta <- c(-750, -40, -5, 0, 2, 8, 15, 20, 30, 250)
  f <- fam(eta, rep(0, 10), rep(3, 10))
  for (what in c("w", "dw")) expect_equal(f[[what]], 3 * exp(eta), tolerance = 1e-14)
  expect_equal(f$g, -3 * exp(eta), tolerance = 1e-14)
  expect_equal(f$logp, -sum(3 * exp(eta)), tolerance = 1e-14)
  # successes: with e = exp(eta), g = 1 - e / 2 + e^2 / 12, w = e / 2 - e^2 / 6 and dw = e / 2 - e^2 / 3 for small e,
  # zero for large ones
  eta <- c(-750, -40, -15)
  e <- exp(eta)
  f <- fam(eta, rep(2, 3), rep(2, 3))
  expect_equal(f$g, 2 - e + e^2 / 6, tolerance = 1e-12)
  expect_equal(f$w, e - e^2 / 3, tolerance = 1e-12)
  expect_equal(f$dw, e - 2 * e^2 / 3, tolerance = 1e-12)
  expect_equal(f$logp, 2 * sum(eta - e / 2), tolerance = 1e-12)
  f <- fam(c(10, 250, 800), rep(2, 3), rep(2, 3))
  expect_identical(unlist(f[c("g", "w", "dw", "logp")], use.names = FALSE), numeric(10))
  # mixed counts: finite, and the sums of both
  eta <- seq(-20, 5, 0.5)
  k <- length(eta)
  f <- fam(eta, rep(2, k), rep(5, k))
  for (what in c("g", "w", "dw")) {
    expect_equal(f[[what]], fam(eta, rep(2, k), rep(2, k))[[what]] + fam(eta, rep(0, k), rep(3, k))[[what]], tolerance = 1e-13)
  }
  reference <- ref$ref_family_derivatives(ref$ref_density("binomial", "cloglog"), eta[eta > -8 & eta < 3], numeric(0),
                                          rep(2, 21), rep(5, 21), NULL, 1)
  f <- fam(eta[eta > -8 & eta < 3], rep(2, 21), rep(5, 21))
  for (what in c("g", "w", "dw")) expect_lt(rel_diff(f[[what]], reference[[what]]), 1e-9)
})

# n observations of n.sp species at n.site sites (with coordinates) and years
rtmb_data <- function(n = 60, n.sp = 7, n.site = 8, years = c(1, 2, 3, 5), seed = 1) {
  set.seed(seed)
  tree <- ape::rcoal(n.sp, tip.label = paste0("sp", seq_len(n.sp)))
  sites <- data.frame(site = paste0("s", seq_len(n.site)), X = runif(n.site, 0, 10), Y = runif(n.site, 0, 10))
  d <- expand.grid(sp = tree$tip.label, site = sites$site, year = years, stringsAsFactors = FALSE)
  # (in random order, but first the rows with a new species, site or year: all are in the data)
  d <- d[sample(nrow(d)), ]
  new <- which(!duplicated(d$sp) | !duplicated(d$site) | !duplicated(d$year))
  d <- d[sort(union(new, seq_len(nrow(d)))[seq_len(n)]), ]
  stopifnot(length(new) <= n)
  d[c("X", "Y")] <- sites[match(d$site, sites$site), c("X", "Y")]
  d$x <- rnorm(n)
  eta <- 0.3 + 0.4 * d$x + rnorm(n.sp, 0, 0.6)[match(d$sp, tree$tip.label)] + rnorm(n.site, 0, 0.6)[match(d$site, sites$site)]
  d$y <- eta + rnorm(n, 0, 0.5)
  d$count <- rnbinom(n, mu = exp(eta), size = 3)
  d$present <- rbinom(n, 1, plogis(eta))
  d$w <- runif(n, 0.5, 2)
  list(d = d, tree = tree, sites = sites)
}

# The terms of a model, at values of the standard deviations and parameters of the terms, for
# phyr (setup, fields) and for the reference (random). reduce: with the terms reduced to the
# values that the data need, as pglmm() does
rtmb_model <- function(random, s, make_setup, reduce = FALSE) {
  mesh <- if (grepl("site__", random)) pglmm_mesh(~ X + Y, data = s$sites, group = "site", max.edge = c(5, 9))
  cov_ranef <- list(sp = s$tree, site = mesh, year = pglmm_ar1())
  used <- vapply(names(cov_ranef), function(v) grepl(paste0(v, "__"), random), TRUE)
  re.parsed <- pglmm_parse_re(as.formula(paste("y ~ x +", random)), s$d)
  terms <- pglmm_sparse_terms(NULL, s$d, cov_ranef[used], re.parsed = re.parsed)$terms
  names.terms <- names(terms)
  if (reduce) {
    reduced <- pglmm_field_reduce(terms, NULL, make_setup)
    terms <- reduced$terms
  }
  setup <- if (reduce) reduced$setup else make_setup(terms)
  fields <- pglmm_field_terms(setup, terms)
  index <- pglmm_field_index(fields)
  bounds <- pglmm_field_par(fields)
  fields.ref <- lapply(seq_along(fields), function(f) list(k = fields[[f]]$k, names = names(fields[[f]]$field$par), at = index[[f]]))
  list(setup = setup, fields = fields, sd = rep_len(c(0.7, 0.4, 0.9), length(terms)),
       types = vapply(fields, function(f) f$field$type, ""),
       # (between the starting values and the bounds)
       par = unname(bounds$par + 0.3 * (bounds$upper - bounds$par)),
       random = ref$ref_terms(names.terms, fields.ref, s$d, s$tree, mesh))
}

expect_gaussian_gradient <- function(random, s, wt = NULL, reduce = FALSE, types = NULL) {
  X <- cbind(1, s$d$x)
  model <- rtmb_model(random, s, function(terms) pglmm_sparse_setup(X, s$d$y, terms, prior.weights = wt), reduce)
  if (!is.null(types)) expect_identical(model$types, types)
  updated <- pglmm_field_update(model$setup, model$fields, model$par)
  evaluation <- pglmm_sparse_eval(model$sd, updated$setup)
  for (REML in c(FALSE, TRUE)) {
    tape <- RTMB::MakeTape(ref$ref_gaussian(model$random, X, s$d$y, REML, wt), c(model$sd, model$par))
    gradient <- c(pglmm_sparse_LL_grad(model$sd, updated$setup, evaluation, REML),
                  if (length(model$par)) pglmm_field_LL_grad(updated$setup, updated$fields, evaluation, REML))
    reference <- as.vector(tape$jacobian(c(model$sd, model$par)))
    info <- paste(random, if (REML) "REML" else "ML")
    expect_lt(max(abs(gradient - reference)) / max(1, abs(reference)), 1e-7, label = info)
    # (the constants of the weights are in both; those of the scaled X are not, for REML)
    if (!REML) {
      value <- pglmm_sparse_LL_value(evaluation, updated$setup, REML)
      expect_equal(value, as.numeric(tape(c(model$sd, model$par))), tolerance = 1e-9, info = info)
    }
  }
}

test_that("gaussian models: the gradients over the variances and the parameters of the terms", {
  s <- rtmb_data()
  expect_gaussian_gradient("(1 | sp__) + (1 | site) + (1 | sp__@site)", s, wt = s$d$w)
  expect_gaussian_gradient("(1 + x | sp__)", s)
  expect_gaussian_gradient("(1 | year__) + (1 | sp@year__)", s)
  # times that are not evenly spaced
  expect_gaussian_gradient("(1 | sp__) + (1 | sp__@year__)", rtmb_data(years = c(0, 0.7, 1.1, 2.9)), wt = s$d$w)
  # all the combinations, and few of them (the terms are pruned to those of the data)
  expect_gaussian_gradient("(1 | sp__) + (1 | sp__@site)", rtmb_data(56, years = 1))
  expect_gaussian_gradient("(1 | sp__@year__)", rtmb_data(80, n.sp = 40, years = 1:14), reduce = TRUE, types = "pruned")
})

test_that("gaussian models with spatial terms: the gradients", {
  skip_if_not_installed("fmesher")
  s <- rtmb_data()
  expect_gaussian_gradient("(1 | site__) + (x | site__)", s)
  expect_gaussian_gradient("(1 | site__) + (1 | year__) + (1 | site__@year__)", s, wt = s$d$w)
  expect_gaussian_gradient("(1 | site__) + (1 | sp__@site__)", s, reduce = TRUE, types = c("reduced", "kron"))
  expect_gaussian_gradient("(1 | sp__@site__)", rtmb_data(80, n.sp = 35, n.site = 16, years = 1), reduce = TRUE, types = "pruned")
})

expect_laplace_gradient <- function(random, family, response, s, phi = numeric(0), obs = FALSE) {
  X <- cbind(1, s$d$x)
  y <- s$d[[response]]
  n <- length(y)
  model <- rtmb_model(random, s, function(terms) pglmm_sparse_setup(X, NULL, terms, weights = TRUE))
  lap <- pglmm_laplace_prep(model$setup, X, y, rep(1, n), family, obs)
  fields <- model$fields
  if (length(fields)) {
    updated <- pglmm_laplace_fields(lap, fields, model$par)
    lap <- updated$lap
    fields <- updated$fields
  }
  joint <- ref$ref_joint(model$random, X, y, ref$ref_density(family))
  b <- c(0.2, 0.3)
  s2 <- if (obs) 0.3
  for (REML in c(FALSE, TRUE)) {
    state <- list2env(list(beta = b, beta0 = b, v = rep(0, model$setup$q), o = rep(0, n), tol = 1e-20))
    keep <- new.env()
    value <- pglmm_laplace_ll(c(if (!REML) b, model$sd, if (obs) sqrt(s2), phi), lap, state, REML, fit.beta = REML, keep = keep)
    gradient <- pglmm_laplace_grad(keep$md, keep$ss, lap, REML, REML, phi = keep$phi, fields = fields)
    reference <- ref$ref_laplace(joint, model$random, list(b = b, sd = model$sd, par = model$par, phi = phi, s2 = s2), REML)
    info <- paste(random, family, if (REML) "REML" else "ML")
    expect_equal(value, -reference$value, tolerance = 1e-9, info = info)
    parts <- c(b = "beta", sd = "theta", par = "field", phi = "phi", s2 = "s2")
    expect_setequal(names(reference$gradient), c(if (!REML) "b", "sd", if (length(model$par)) "par", if (length(phi)) "phi", if (obs) "s2"))
    for (what in names(reference$gradient)) {
      g <- reference$gradient[[what]]
      expect_lt(max(abs(gradient[[parts[[what]]]] + g)) / max(1, abs(g)), 1e-7, label = paste(info, what))
    }
  }
}

test_that("Laplace approximations: the likelihood and its gradient", {
  s <- rtmb_data()
  expect_laplace_gradient("(1 | sp__) + (1 | site) + (1 | sp__@site)", "nbinomial", "count", s, phi = 0.4)
  expect_laplace_gradient("(1 + x | sp__)", "poisson", "count", s, obs = TRUE)
  expect_laplace_gradient("(1 | year__) + (1 | sp__@year__)", "binomial", "present", s)
  skip_if_not_installed("fmesher")
  expect_laplace_gradient("(1 | site__) + (1 | site__@year__)", "poisson", "count", s)
})

test_that("models are fitted when RTMB is loaded, which has its own solve()", {
  s <- rtmb_data()
  for (REML in c(FALSE, TRUE)) {
    fit <- qpglmm(count ~ x + (1 | sp__), data = s$d, family = "poisson", cov_ranef = list(sp = s$tree), REML = REML)
    expect_true(all(is.finite(fit$B.se)))
    expect_true(is.finite(fit$logLik))
  }
})
