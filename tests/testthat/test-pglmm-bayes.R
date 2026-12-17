# pglmm(bayes = TRUE): the model given to INLA, and the methods of its fits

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

# fits with one thread, which are deterministic
fit_bayes <- function(formula, s, ...) {
  pglmm(formula, data = s$d, cov_ranef = list(sp = s$phy), bayes = TRUE,
        bayes_options = list(num.threads = "1:1"), ...)
}

test_that("binomial responses given as expressions, factors or logicals are those of glm()", {
  skip_if_no_inla()
  s <- sim_bayes_data()
  ref <- fit_bayes(cbind(succ, fail) ~ x + (1 | sp__), s, family = "binomial")
  # the numbers of successes are the evaluated first column of cbind()
  m <- fit_bayes(cbind(n - fail, fail) ~ x + (1 | sp__), s, family = "binomial")
  expect_equal(m$B, ref$B, tolerance = 1e-6)
  expect_equal(m$s2r, ref$s2r, tolerance = 1e-6)
  expect_equal(as.vector(m$Y), s$d$succ)
  expect_equal(unname(m$size), s$d$n)
  # the fitted model keeps its data as given
  expect_false(".pglmm_response" %in% names(m$data))

  ref <- fit_bayes(yb ~ x + (1 | sp__), s, family = "binomial")
  s$d$yf <- factor(ifelse(s$d$yb == 1, "present", "absent"))
  s$d$yl <- s$d$yb == 1
  for (sparse in c(TRUE, FALSE)) {
    mf <- fit_bayes(yf ~ x + (1 | sp__), s, family = "binomial", sparse = sparse)
    ml <- fit_bayes(yl ~ x + (1 | sp__), s, family = "binomial", sparse = sparse)
    expect_equal(as.vector(mf$Y), s$d$yb)
    expect_equal(mf$B, ref$B, tolerance = if (sparse) 1e-6 else 1e-3)
    expect_equal(ml$B, mf$B, tolerance = 1e-6)
  }
  # transformed gaussian responses
  s$d$ey <- exp(s$d$y)
  ref <- fit_bayes(y ~ x + (1 | sp__), s)
  m <- fit_bayes(log(ey) ~ x + (1 | sp__), s)
  expect_equal(m$B, ref$B, tolerance = 1e-4)
})
