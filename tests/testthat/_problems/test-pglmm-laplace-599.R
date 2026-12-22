# Extracted from test-pglmm-laplace.R:599

# setup ------------------------------------------------------------------------
library(testthat)
test_env <- simulate_test_env(package = "phyr", path = "..")
attach(test_env, warn.conflicts = FALSE)

# prequel ----------------------------------------------------------------------
dense_laplace <- function(beta, ss, dm, family, REML = FALSE, phi = NULL) {
  X <- dm$X
  Y <- dm$Y
  size <- dm$size
  n <- length(Y)
  p <- ncol(X)
  q.nn <- if (is.null(dm$St)) 0 else nrow(dm$St)
  A <- cbind(if (q.nn) t(as.matrix(dm$Zt)), do.call(cbind, rep(list(diag(n)), length(dm$nested))))
  Pl <- list()
  if (q.nn) Pl[[1]] <- diag(1 / as.vector(Matrix::crossprod(dm$St, ss[seq_len(q.nn)]^2)), nrow(dm$Zt))
  for (j in seq_along(dm$nested)) {
    Pl[[length(Pl) + 1]] <- solve(as.matrix(dm$nested[[j]])) / ss[q.nn + j]^2
  }
  P <- as.matrix(Matrix::bdiag(Pl))
  ldP <- as.numeric(determinant(P)$modulus)
  if (REML) {
    A <- cbind(X, A)
    P <- as.matrix(Matrix::bdiag(matrix(0, p, p), P))
  }
  off <- if (REML) rep(0, n) else as.vector(X %*% beta)
  x <- rep(0, ncol(A))
  if (REML) x[seq_len(p)] <- beta
  # score g and observed information w of log p(y | eta)
  fam <- function(eta) {
    if (family == "binomial") {
      pr <- plogis(eta)
      list(g = Y - size * pr, w = size * pr * (1 - pr), lp = sum(dbinom(Y, size, pr, log = TRUE)))
    } else if (family == "poisson") {
      m <- exp(eta)
      list(g = Y - m, w = m, lp = sum(dpois(Y, m, log = TRUE)))
    } else if (family == "nbinomial") {
      m <- exp(eta)
      list(g = (Y - m) / (1 + phi * m), w = m * (1 + phi * Y) / (1 + phi * m)^2,
           lp = sum(dnbinom(Y, size = 1 / phi, mu = m, log = TRUE)))
    } else { # Gamma
      m <- exp(eta)
      list(g = (Y / m - 1) / phi, w = Y / (m * phi),
           lp = sum(dgamma(Y, shape = 1 / phi, rate = 1 / (phi * m), log = TRUE)))
    }
  }
  for (it in 1:100) {
    f <- fam(off + drop(A %*% x))
    dx <- solve(crossprod(A, f$w * A) + P, drop(crossprod(A, f$g)) - drop(P %*% x))
    x <- x + dx
    if (max(abs(dx)) < 1e-12) break
  }
  f <- fam(off + drop(A %*% x))
  f$lp - 0.5 * sum(x * drop(P %*% x)) + 0.5 * ldP -
    0.5 * as.numeric(determinant(crossprod(A, f$w * A) + P)$modulus) +
    (if (REML) 0.5 * p * log(2 * pi) else 0)
}
new_laplace <- function(formula, data, family, cov_ranef, beta, ss, REML = FALSE,
                        repulsion = FALSE, phi = NULL) {
  dd <- quiet(phyr:::pglmm_glmm_data(formula, data, family))
  tm <- quiet(phyr:::pglmm_sparse_terms(formula, dd$data, cov_ranef, "diag", repulsion))
  pre <- phyr:::pglmm_sparse_setup(dd$X, NULL, tm$terms, weights = TRUE)
  lp <- phyr:::pglmm_laplace_prep(pre, dd$X, dd$Y, dd$size, family, dd$has.obs)
  st <- new.env()
  st$beta <- st$beta0 <- beta
  st$v <- rep(0, pre$q)
  st$o <- rep(0, nrow(dd$X))
  if (REML) {
    phyr:::pglmm_laplace_ll(c(ss, phi), lp, st, REML = TRUE)
  } else {
    phyr:::pglmm_laplace_ll(c(beta, ss, phi), lp, st)
  }
}
sim_laplace_data <- function(nsp = 15, nsite = 6, seed = 11) {
  set.seed(seed)
  phy <- ape::rcoal(nsp)
  phy$tip.label <- paste0("sp", seq_len(nsp))
  d <- expand.grid(sp = phy$tip.label, site = paste0("s", seq_len(nsite)), stringsAsFactors = FALSE)
  d <- d[sample(nrow(d), round(0.85 * nrow(d))), ]
  d$x <- rnorm(nrow(d))
  eta <- -0.3 + 0.6 * d$x + rnorm(nsp)[match(d$sp, phy$tip.label)] +
    rnorm(nsite, 0, 0.5)[match(d$site, unique(d$site))]
  d$y <- rbinom(nrow(d), 1, plogis(eta))
  d$s <- rbinom(nrow(d), 5, plogis(eta))
  d$f <- 5 - d$s
  d$cnt <- rpois(nrow(d), exp(0.5 + eta / 2))
  list(d = d, phy = phy)
}

# test -------------------------------------------------------------------------
set.seed(6)
d <- expand.grid(sp = paste0("sp", 1:30), year = 1:15)
d$x <- rnorm(nrow(d))
u <- rnorm(30, 0, 0.5)[as.integer(d$sp)] + rnorm(nrow(d), 0, 0.9)
d$y <- exp(0.4 * d$x + u)
se <- vapply(c(1, 1.001, 0.999, 1.1), function(k) {
    d$y <- d$y * k
    m <- suppressWarnings(suppressMessages(pglmm(y ~ x + (1 | sp) + (1 | sp@year), data = d, family = "Gamma", REML = FALSE)))
    m$B.se[, 1]
  }, numeric(2))
g <- suppressMessages(pglmm(log(y) ~ x + (1 | sp), data = d, REML = FALSE))
expect_equal(se, matrix(g$B.se[, 1], 2, 4), tolerance = 0.01, ignore_attr = TRUE)
