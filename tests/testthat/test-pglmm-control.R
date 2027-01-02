# pglmm_control(), the arguments given directly, and the default of REML

control_data <- function() {
  set.seed(11)
  phy <- ape::rcoal(20, tip.label = paste0("s", 1:20))
  d <- expand.grid(sp = phy$tip.label, site = paste0("p", 1:8))
  d$x <- rnorm(nrow(d))
  d$y <- 0.5 * d$x + rnorm(20)[d$sp] + rnorm(8)[d$site] + rnorm(nrow(d))
  d$count <- rpois(nrow(d), exp(0.3 * d$x + 0.5 * rnorm(20)[d$sp]))
  list(d = d, phy = phy)
}

test_that("the settings can be given by control or directly, with the same fit", {
  dat <- control_data()
  d <- dat$d
  by.control <- pglmm(y ~ x + (1 | sp), data = d,
                      control = pglmm_control(optimizer = "bobyqa", s2.init = 0.1, maxit = 300))
  direct <- pglmm(y ~ x + (1 | sp), data = d, optimizer = "bobyqa", s2.init = 0.1, maxit = 300)
  expect_identical(by.control$B, direct$B)
  expect_identical(by.control$ss, direct$ss)
  expect_identical(pglmm(y ~ x + (1 | sp), data = d, control = list(s2.init = 0.1))$B,
                   pglmm(y ~ x + (1 | sp), data = d, s2.init = 0.1)$B)
  # (those given directly replace those of control)
  merged <- phyr:::pglmm_control_merge(pglmm_control(maxit = 10, s2.init = 1), list(maxit = 20, s2.init = NULL))
  expect_equal(merged$maxit, 20)
  expect_null(merged$s2.init)
  expect_true("s2.init" %in% names(merged))
  expect_setequal(attr(merged, "given"), c("maxit", "s2.init"))
})

test_that("pglmm_fit() gets all the settings of pglmm_control()", {
  args <- phyr:::pglmm_control_args(pglmm_control())
  expect_true(all(names(args) %in% names(formals(phyr:::pglmm_fit_model))))
  expect_false(args$reltol.given)
  expect_false(args$ML.init.given)
  args <- phyr:::pglmm_control_args(pglmm_control(reltol = 1e-6, ML.init = FALSE))
  expect_true(args$reltol.given && args$ML.init.given)
  expect_equal(args$reltol, 1e-6)
})

test_that("unknown arguments are an error, with a hint", {
  dat <- control_data()
  f <- y ~ x + (1 | sp)
  expect_error(pglmm(f, data = dat$d, optimzer = "bobyqa"), "unused argument: optimzer. Did you mean optimizer?")
  expect_error(pglmm(f, data = dat$d, something = 1), "unused argument: something.$")
  expect_error(pglmm(f, data = dat$d, control = list(a = 1)), "no argument a")
  expect_error(pglmm(f, data = dat$d, control = 1), "pglmm_control\\(\\)")
  expect_error(pglmm(f, data = dat$d, tree = dat$phy), "cov_ranef")
  expect_error(pglmm(f, data = dat$d, control = pglmm_control(cpp = NA)), "cpp must be TRUE or FALSE")
  expect_error(pglmm_compare(y ~ x, data = dat$d, phy = dat$phy, sparse_method = "flow"), "only available for pglmm")
})

test_that("update() changes the settings of either form", {
  dat <- control_data()
  d <- dat$d
  direct <- pglmm(y ~ x + (1 | sp), data = d, s2.init = 0.1, maxit = 300)
  expect_equal(update(direct, maxit = 400, evaluate = FALSE)$maxit, 400)
  new <- update(direct, control = pglmm_control(maxit = 200), evaluate = FALSE)
  expect_false(any(c("s2.init", "maxit") %in% names(new)))
  by.control <- pglmm(y ~ x + (1 | sp), data = d, control = pglmm_control(s2.init = 0.1))
  expect_equal(update(by.control, s2.init = 0.5)$call$s2.init, 0.5)
  # settings passed through ... of another function
  wrapper <- function(...) pglmm(y ~ x + (1 | sp), data = d, ...)
  fit <- wrapper(maxit = 300, s2.init = 0.2)
  expect_equal(fit$call$s2.init, 0.2)
  expect_equal(update(fit, REML = TRUE)$B, pglmm(y ~ x + (1 | sp), data = d, REML = TRUE, s2.init = 0.2)$B)
})

test_that("models are fitted by maximum likelihood by default, as lme4 with REML = FALSE", {
  skip_if_not_installed("lme4")
  dat <- control_data()
  fit <- pglmm(y ~ x + (1 | sp) + (1 | site), data = dat$d)
  expect_false(fit$REML)
  ref <- lme4::lmer(y ~ x + (1 | sp) + (1 | site), data = dat$d, REML = FALSE)
  expect_equal(as.numeric(logLik(fit)), as.numeric(logLik(ref)), tolerance = 1e-6)
  glm.fit <- pglmm(count ~ x + (1 | sp), data = dat$d, family = "poisson", add.obs.re = FALSE)
  glm.ref <- lme4::glmer(count ~ x + (1 | sp), data = dat$d, family = "poisson")
  expect_equal(as.numeric(logLik(glm.fit)), as.numeric(logLik(glm.ref)), tolerance = 1e-5)
  species <- dat$d[1:20, ]
  rownames(species) <- species$sp
  expect_false(pglmm_compare(y ~ x, data = species, phy = dat$phy)$REML)
})

test_that("summary() and the message of singular fits explain the added 1|obs", {
  dat <- control_data()
  fit <- pglmm(count ~ x + (1 | sp), data = dat$d, family = "poisson")
  expect_output(print(fit), "added by add.obs.re = TRUE")
  without <- pglmm(count ~ x + (1 | sp), data = dat$d, family = "poisson", add.obs.re = FALSE)
  expect_false(any(grepl("add.obs.re", capture.output(print(without)))))
  old <- options(phyr.boundary.message = TRUE)
  on.exit(options(old))
  at.zero <- fit
  at.zero$ss[["1|obs"]] <- 0
  expect_message(phyr:::pglmm_boundary_message(at.zero), "adds for overdispersion")
})

test_that("settings of the other kind of fit give a message", {
  # (each setting is in one group)
  both <- c("s2.init", "B.init", "sparse")
  expect_setequal(c(phyr:::pglmm_control_ml, phyr:::pglmm_control_inla, both), names(formals(pglmm_control)))
  expect_false(anyDuplicated(c(phyr:::pglmm_control_ml, phyr:::pglmm_control_inla, both)) > 0)
  d <- control_data()$d
  f <- y ~ x + (1 | sp)
  expect_message(pglmm(f, d, calc.DIC = FALSE, bayes_options = list(num.threads = 1)),
                 "calc.DIC, bayes_options are for INLA")
  # (not for the defaults, and the settings that are used)
  expect_no_message(pglmm(f, d, control = pglmm_control(calc.DIC = TRUE, maxit = 400, sparse = TRUE, s2.init = 1)))
  unused <- function(...) suppressMessages(phyr:::pglmm_control_unused(...))
  given <- c("optimizer", "maxit", "s2.init", "calc.WAIC")
  expect_equal(unused(given, bayes = FALSE, ML.init = FALSE, sparse = TRUE), "calc.WAIC")
  expect_equal(unused(given, bayes = TRUE, ML.init = FALSE, sparse = TRUE), c("optimizer", "maxit"))
  expect_equal(unused(given, bayes = TRUE, ML.init = TRUE, sparse = TRUE), "optimizer")
  expect_length(unused(given, bayes = TRUE, ML.init = TRUE, sparse = FALSE), 0)
  skip_if_no_inla()
  expect_message(pglmm(f, d, bayes = TRUE, optimizer = "bobyqa"), "optimizer is for maximum likelihood")
})

test_that("wrong values of the settings give clear errors", {
  d <- control_data()$d
  fit <- function(...) pglmm(y ~ x + (1 | sp), d, ...)
  for (value in list(-1, 0, "a", NA_real_, Inf, c(1e-6, 1e-8))) {
    expect_error(fit(reltol = value), "reltol should be a positive number")
    expect_error(fit(tol.pql = value), "tol.pql should be a positive number")
  }
  for (value in list(0, "a", NULL, c(1, 2), Inf)) {
    expect_error(fit(maxit = value), "maxit should be a number of iterations")
    expect_error(fit(maxit.pql = value), "maxit.pql should be a number of iterations")
  }
  expect_error(fit(optimizer = "foo"), "optimizer should be one of")
  expect_error(fit(sparse_method = "foo"), "sparse_method should be one of")
  expect_error(fit(bayes_options = 3), "bayes_options should be a list")
  sp <- d$sp
  expect_error(pglmm(d$y ~ d$x + (1 | sp)), "Give the data frame with the variables")
})
