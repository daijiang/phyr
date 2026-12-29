# Loads RTMB, phyr (from the library PHYR_LIB, if given) and the reference likelihoods, which
# are those of tests/testthat/test-rtmb.R. Sourced by the other scripts, from this directory.
suppressMessages(library(RTMB))
lib <- Sys.getenv("PHYR_LIB")
if (nzchar(lib)) library(phyr, lib.loc = lib) else library(phyr)
phyr.ns <- asNamespace("phyr")
source("../../tests/testthat/rtmb-reference.R")
out.dir <- Sys.getenv("RTMB_CHECK_OUT", tempdir())

# replaces the function name of phyr by make(old function), e.g. to record its arguments
wrap <- function(name, make) {
  old <- get(name, phyr.ns)
  force(old)
  assignInNamespace(name, make(old), phyr.ns)
}
quiet <- function(expr) suppressMessages(suppressWarnings(expr))
# at most k elements of x, evenly spread
spread <- function(x, k) x[unique(round(seq(1, length(x), length.out = k)))]

# the evaluations of the gradients of a fit, in record$points ----

record <- new.env()
field_values <- function(fields) if (length(fields)) unname(phyr.ns$pglmm_field_par(fields)$par) else numeric(0)
add_point <- function(...) record$points[[length(record$points) + 1]] <- list(...)
wrap("pglmm_sparse_LL_grad", function(old) function(theta, setup, evaluation, REML, s2 = NULL, Minv.ia = NULL) {
  gradient <- old(theta, setup, evaluation, REML, s2, Minv.ia)
  if (is.null(s2)) {
    add_point(gaussian = TRUE, sd = unname(theta), par = numeric(0), REML = REML, gradient = gradient,
              value = phyr.ns$pglmm_sparse_LL_value(evaluation, setup, REML))
  }
  gradient
})
wrap("pglmm_field_LL_grad", function(old) function(setup, fields, evaluation, REML, ...) {
  gradient <- old(setup, fields, evaluation, REML, ...)
  k <- length(record$points)
  record$points[[k]]$par <- field_values(fields)
  record$points[[k]]$gradient <- c(record$points[[k]]$gradient, gradient)
  record$fields <- fields
  record$setup <- setup
  gradient
})
wrap("pglmm_laplace_ll", function(old) function(par, lap, state, REML = FALSE, fit.beta = REML, keep = NULL) {
  value <- old(par, lap, state, REML, fit.beta, keep)
  record$last <- list(all = par, lap = lap, value = -value)
  value
})
wrap("pglmm_laplace_grad", function(old) function(mode, sd.terms, lap, REML = FALSE, fit.beta = REML, phi = 0, fields = NULL) {
  gradient <- old(mode, sd.terms, lap, REML, fit.beta, phi, fields)
  if (length(fields)) record$fields <- fields
  # (the models with b in the mode but not REML have no counterpart in the reference)
  if (REML || !fit.beta) {
    add_point(gaussian = FALSE, sd = unname(sd.terms), par = field_values(fields), REML = REML, gradient = gradient, phi = phi,
              fields = fields, all = record$last$all, lap = record$last$lap, value = record$last$value)
  }
  gradient
})

# A point p of record$points of a Laplace approximation against the reference: minus the
# log-likelihood (value) and its gradient (reference), with that of the fit and that after a
# search for the mode with a much smaller tolerance than in the fits (tight). dispersions: the
# parameters phi of the family; those of p with 1|obs integrated out in the family have its
# variance s2 last. ...: other arguments of ref_joint()
compare_laplace <- function(p, random, y, density, dispersions = NULL, ...) {
  X <- as.matrix(p$lap$X) # (centred and scaled by the fit)
  n <- nrow(X)
  n.terms <- length(random$terms)
  b <- if (p$REML) rep(0, ncol(X)) else p$all[seq_len(ncol(X))]
  integrated <- isTRUE(p$lap$obs.integrated)
  s2 <- if (p$lap$has.obs) p$sd[n.terms + 1]^2
  parameters <- list(b = b, sd = p$sd[seq_len(n.terms)], par = p$par, phi = c(dispersions, if (integrated) s2), s2 = if (!integrated) s2)
  laplace <- ref_laplace(ref_joint(random, X, y, density, ...), random, parameters, p$REML)
  parts <- names(laplace$gradient)
  select <- function(g) {
    g <- list(b = g$beta, sd = g$theta, par = g$field, phi = c(g$phi, if (integrated) g$s2), s2 = g$s2)[parts]
    -unlist(g, use.names = FALSE)
  }
  state <- list2env(list(beta = b, beta0 = b, v = rep(0, p$lap$pre$q), o = rep(0, n), tol = 1e-20))
  keep <- new.env()
  phyr.ns$pglmm_laplace_ll(p$all, p$lap, state, p$REML, p$REML, keep)
  tight <- select(phyr.ns$pglmm_laplace_grad(keep$md, keep$ss, p$lap, p$REML, p$REML, phi = keep$phi, fields = p$fields))
  fit <- select(p$gradient)
  # (at a standard deviation of zero, the sign of its derivative is arbitrary)
  zero <- rep(parts, lengths(laplace$gradient)) %in% c("sd", "s2") & abs(unlist(parameters[parts])) < 1e-3
  list(value = laplace$value, reference = unlist(laplace$gradient, use.names = FALSE), fit = fit, tight = tight,
       use = !zero & is.finite(fit))
}
