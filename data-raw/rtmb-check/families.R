# All the derivatives of the log density of each family (see ref_family_derivatives()) for
# many values of the linear predictor and of the parameters, up to extreme ones:
#   Rscript families.R
# Values of 1e-9 or more are computed again with more accurate references (sums instead of
# differences of lgamma(), and a grid of the quadrature adapted to each observation).
source("common.R")

rel_diff <- function(x, reference) max(abs(x - reference) / pmax(abs(reference), 1e-3 * max(abs(reference)), 1e-12))
quantities <- c("logp", "g", "w", "dw", "lphi", "gphi", "wphi")

phyr_derivatives <- function(case, eta, phi, y) {
  spec <- phyr.ns$pglmm_family_spec(if (case$link == "logit") case$family else structure(case$family, link = case$link))
  # (the number of categories of ordinal models)
  if (case$family == "ordinal") spec <- spec$for_response(y)
  args <- c(list(y, case$n, case$wt), if (grepl("^(zero|hurdle)", case$family)) list(case$Z), if (case$obs) list(obs = TRUE))
  laplace <- do.call(spec$laplace, args)
  f <- laplace$fam(eta, if (length(phi)) phi else 0)
  f$logp <- f$logp + laplace$const
  if (is.function(f$dw)) f$dw <- f$dw()
  c(f, if (length(phi)) laplace$dphi(eta, phi))
}

# more accurate references ----

# sum_{k < y} log(b + k phi) for each observation
log_rising <- function(y, b, phi) {
  "[<-" <- RTMB::ADoverload("[<-")
  out <- 0 * b + 0 * y
  for (k in seq_len(max(y)) - 1) {
    i <- which(y > k)
    out[i] <- out[i] + log(b[i] + k * phi)
  }
  out
}
nbinomial_accurate <- function(eta, y, phi) {
  log_rising(y, 1 + 0 * y + 0 * phi, phi) - base::lgamma(y + 1) + y * eta - (y + 1 / phi) * log1p(phi * exp(eta))
}
accurate_density <- function(case, eta0, phi0) {
  if (case$obs) {
    # a grid centred and scaled for each observation (constants, from eta0 and phi0)
    s20 <- phi0[length(phi0)]
    return(function(eta, phi, y, n, Z) {
      k <- length(phi)
      sd <- sqrt(phi[k])
      center <- vapply(seq_along(y), function(i) {
        optimize(function(z) y[i] * sqrt(s20) * z - exp(eta0[i] + sqrt(s20) * z) - z^2 / 2, c(-60, 60), maximum = TRUE, tol = 1e-10)$maximum
      }, 1)
      scale <- 1 / sqrt(1 + s20 * exp(eta0 + sqrt(s20) * center))
      grid <- seq(-16, 16, by = 0.05)
      count <- if (case$family == "zeroinflated.poisson") function(e) ref_poisson(e, y) else function(e) ref_binomial(e, y, n)
      at <- function(t) {
        z <- center + scale * t
        count(eta + sd * z) + dnorm(z, log = TRUE) + log(0.05 * scale)
      }
      total <- at(grid[1])
      for (t in grid[-1]) total <- logspace_add(total, at(t))
      ref_zero_inflated(total, y, ref_logit_zi(phi[seq_len(k - 1)], Z))
    })
  }
  switch(case$family,
    nbinomial = function(eta, phi, y, n, Z) nbinomial_accurate(eta, y, phi[1]),
    zeroinflated.nbinomial = function(eta, phi, y, n, Z) {
      ref_zero_inflated(nbinomial_accurate(eta, y, phi[1]), y, ref_logit_zi(phi[-1], Z))
    },
    betabinomial = function(eta, phi, y, n, Z) {
      base::lchoose(n, y) + log_rising(y, 1 / (1 + exp(-eta)), phi[1]) + log_rising(n - y, 1 / (1 + exp(eta)), phi[1]) -
        log_rising(n, 1 + 0 * n + 0 * phi[1], phi[1])
    },
    # (products: the difference of the probabilities of two close cutpoints loses its digits)
    ordinal = function(eta, phi, y, n, Z) {
      cuts <- c(0, if (length(phi)) cumsum(exp(phi)))
      out <- 0 * eta
      for (k in seq_len(length(cuts) + 1)) {
        i <- which(y == k)
        if (!length(i)) next
        if (k > 1) out[i] <- out[i] - ref_softplus(-(eta[i] - cuts[k - 1]))
        if (k <= length(cuts)) out[i] <- out[i] - ref_softplus(eta[i] - cuts[k])
        if (k > 1 && k <= length(cuts)) out[i] <- out[i] + log(-expm1(-exp(phi[k - 1])))
      }
      out
    },
    ref_density(case$family, case$link))
}

# cases ----

n <- 36
set.seed(1)
etas <- list(moderate = rnorm(n, 0, 1.2), wide = seq(-6, 6, length.out = n))
size <- rep(c(1, 4, 12), 12)
large <- rep(c(800, 50, 2000), 12)
Z <- cbind(1, rnorm(n))
wt <- runif(n, 0.3, 3)
counts <- function(eta) pmin(rnbinom(n, mu = pmin(exp(eta), 50), size = 1), 500)
successes <- function(size) function(eta) rbinom(n, size, plogis(0.6 * eta))
gammas <- function(eta) rgamma(n, 2) * exp(eta) / 2 + 1e-6
inside <- function(eta) pmin(pmax(rbeta(n, 2 * plogis(eta) + 0.3, 2 * plogis(-eta) + 0.3), 1e-4), 1 - 1e-4)
at_bounds <- function(eta) replace(inside(eta), 1:16, rep(0:1, 8))
with_zeros <- function(f) function(eta) replace(f(eta), seq(1, n, 3), 0)
cases <- list()
add <- function(family, y, phis = list(numeric(0)), n = size, Z = NULL, wt = NULL, link = "logit", obs = FALSE, label = "") {
  cases[[length(cases) + 1]] <<- list(family = family, y = y, phis = phis, n = n, Z = Z, wt = wt, link = link, obs = obs, label = label)
}
for (link in c("logit", "probit", "cloglog")) add("binomial", successes(size), link = link)
add("poisson", counts)
add("poisson", counts, wt = wt, label = "weights")
dispersions <- list(1e-6, 1e-3, 0.05, 0.7, 5, 50)
add("nbinomial", counts, dispersions)
add("nbinomial", counts, dispersions, wt = wt, label = "weights")
add("nbinomial", function(eta) counts(eta) * 1e5 + 7, list(0.05, 0.7, 5), label = "counts above 1e6")
for (family in c("Gamma", "beta")) {
  add(family, if (family == "Gamma") gammas else inside, dispersions)
  add(family, if (family == "Gamma") gammas else inside, dispersions, wt = wt, label = "weights")
}
add("betabinomial", successes(size), dispersions)
add("betabinomial", successes(large), dispersions, n = large, label = "up to 2000 trials")
cuts <- lapply(list(0.001, 0.05, 0.7, 5), c, -1, 0.7)
add("ordbeta", at_bounds, c(cuts, list(c(0.3, -4, 2.5), c(0.3, 1, -5))))
add("ordbeta", at_bounds, cuts, wt = wt, label = "weights")
# (all the k categories in the data)
categories <- function(k) function(eta) replace(1 + findInterval(eta + rlogis(n), seq(0, 2.5, length.out = k - 1)), seq_len(k), seq_len(k))
add("ordinal", categories(4), list(log(c(0.8, 1.2)), c(-7, 2), c(1.5, -3)))
add("ordinal", categories(4), list(log(c(0.8, 1.2))), wt = wt, label = "weights")
add("ordinal", categories(3), list(0.2, -8))
add("ordinal", categories(7), list(rep(-0.7, 5), c(-3, 0, 1, -1, 0.5)), label = "7 categories")
# (phi >= 0.05: the reference sums 150 terms)
powers <- list(c(0, 0), c(-1.5, 0.5), c(1, -2), c(0.5, 2), c(2, -3), c(-0.5, 3))
biomass <- function(eta) replace(pmin(rgamma(n, 1.5) * exp(pmin(eta, 1.5)) / 1.5 + 1e-3, 8), seq(1, n, 3), 0)
add("tweedie", biomass, powers)
add("tweedie", biomass, powers, wt = wt, label = "weights")
odds <- list(1e-6, 0.01, 0.5, 20)
add("hurdle.Gamma", with_zeros(gammas), list(c(1e-3, 0.5), c(0.5, 1e-4), c(5, 20)))
add("hurdle.Gamma", with_zeros(gammas), list(c(0.5, 0.5)), wt = wt, label = "weights")
add("zeroinflated.poisson", with_zeros(counts), odds)
add("zeroinflated.poisson", with_zeros(counts), odds, wt = wt, label = "weights")
add("zeroinflated.binomial", with_zeros(successes(size)), odds)
add("zeroinflated.nbinomial", with_zeros(counts), list(c(1e-5, 0.5), c(0.05, 0.01), c(0.7, 0.5), c(5, 20)), wt = wt, label = "weights")
coefs <- list(c(-0.5, 0.3), c(-6, 1), c(3, -1))
add("zeroinflated.poisson", with_zeros(counts), coefs, Z = Z, label = "ziformula")
add("zeroinflated.binomial", with_zeros(successes(size)), coefs, Z = Z, label = "ziformula")
add("hurdle.Gamma", with_zeros(gammas), lapply(coefs, function(x) c(0.4, x)), Z = Z, wt = wt, label = "ziformula, weights")
add("zeroinflated.nbinomial", with_zeros(counts), lapply(coefs, function(x) c(0.4, x)), Z = Z, wt = wt, label = "ziformula, weights")
with.obs <- list(c(0.5, 0.01), c(0.5, 0.5), c(0.05, 2))
add("zeroinflated.poisson", with_zeros(counts), with.obs, obs = TRUE, wt = wt, label = "1|obs, weights")
add("zeroinflated.binomial", with_zeros(successes(size)), with.obs, obs = TRUE, label = "1|obs")
add("zeroinflated.poisson", with_zeros(counts), list(c(-0.5, 0.3, 0.5), c(-2, 1, 1.5)), Z = Z, obs = TRUE, label = "1|obs, ziformula")

check <- function(k) {
  case <- cases[[k]]
  grid <- expand.grid(phi = seq_along(case$phis), eta = names(etas), stringsAsFactors = FALSE)
  do.call(rbind, lapply(seq_len(nrow(grid)), function(r) {
    eta <- etas[[grid$eta[r]]]
    phi <- case$phis[[grid$phi[r]]]
    set.seed(k)
    y <- case$y(eta)
    ours <- phyr_derivatives(case, eta, phi, y)
    compare <- function(density) {
      reference <- ref_family_derivatives(density, eta, phi, y, case$n, case$Z, if (is.null(case$wt)) 1 else case$wt)
      vapply(setNames(quantities, quantities), function(q) if (is.null(reference[[q]])) NA else rel_diff(ours[[q]], reference[[q]]), 1)
    }
    out <- compare(if (case$obs) ref_density_obs(case$family) else ref_density(case$family, case$link))
    # (the sums are over the counts: not for the very large ones)
    if (any(out > 1e-9 | is.nan(out), na.rm = TRUE) && max(y) < 1e4) out <- pmin(out, compare(accurate_density(case, eta, phi)), na.rm = TRUE)
    data.frame(family = paste(case$family, if (case$link != "logit") case$link), label = case$label, eta = grid$eta[r],
               phi = paste(signif(phi, 2), collapse = ","), t(signif(out, 2)))
  }))
}
result <- do.call(rbind, parallel::mclapply(seq_along(cases), check, mc.cores = 6, mc.preschedule = FALSE))
options(width = 200)
cat(nrow(result), "cases; largest relative differences:\n")
print(aggregate(result[quantities], result[c("family", "label")], max), row.names = FALSE)
cat("\nabove 1e-9:\n")
print(result[apply(result[quantities], 1, max, na.rm = TRUE) > 1e-9, ], row.names = FALSE)
