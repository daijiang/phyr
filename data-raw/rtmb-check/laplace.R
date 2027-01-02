# The Laplace approximation of the log-likelihood and its gradient for all the families, with
# 1|obs, prior weights, offsets and ziformula, at points visited by the optimizer:
#   Rscript laplace.R
source("common.R")

set.seed(4)
n.sp <- 14
n.site <- 7
tree <- ape::rcoal(n.sp)
L <- ape::vcv(tree)
L <- t(chol(L / mean(diag(L))))
d <- expand.grid(sp = tree$tip.label, site = paste0("s", seq_len(n.site)), stringsAsFactors = FALSE)
d <- d[sort(sample(nrow(d), 80)), ]
n <- nrow(d)
i <- match(d$sp, tree$tip.label)
j <- match(d$site, unique(d$site))
d$x <- rnorm(n)
d$z <- rnorm(n)
d$w <- runif(n, 0.5, 2)
d$size <- sample(2:12, n, replace = TRUE)
d$o <- rnorm(n, 0, 0.3)
eta <- 0.3 + 0.5 * d$x + (L %*% rnorm(n.sp, sd = 0.7))[i] + rnorm(n.sp, sd = 0.4)[i] + rnorm(n.site, sd = 0.5)[j] +
  (L %*% matrix(rnorm(n.sp * n.site, sd = 0.6), n.sp))[cbind(i, j)]
p <- plogis(eta)
present <- rbinom(n, 1, plogis(1 - 0.8 * d$z))
d$count <- rpois(n, exp(eta + rnorm(n, sd = 0.5)))
d$count.nb <- rnbinom(n, mu = exp(eta), size = 1.5)
d$binary <- rbinom(n, 1, p)
d$k <- rbinom(n, d$size, plogis(eta + rnorm(n, sd = 0.5)))
d$positive <- rgamma(n, 2) * exp(eta) / 2
d$proportion <- pmin(pmax(rbeta(n, 5 * p, 5 * (1 - p)), 1e-4), 1 - 1e-4)
d$cover <- ifelse(eta < -0.8, 0, ifelse(eta > 1.6, 1, d$proportion))
d$count.zero <- present * d$count
d$count.nb.zero <- present * d$count.nb
d$k.zero <- present * d$k
d$class <- 1 + findInterval(eta + rlogis(n), c(0, 0.8, 2))
d$positive.zero <- present * d$positive
d$biomass <- rgamma(n, shape = rpois(n, exp(0.5 * eta) / 0.6) * 0.9, scale = 1.1 * exp(0.5 * eta))
stopifnot(length(unique(d$class)) == 4, any(d$biomass == 0))

terms <- "+ (1 | sp__) + (1 | site)"
nested <- "+ (1 | sp__) + (1 | site) + (1 | sp__@site)"
model <- function(family, response, random = terms, obs = FALSE, weights = FALSE, offset = FALSE, zi = FALSE, link = "logit") {
  list(family = family, response = response, random = random, obs = obs, weights = weights, offset = offset, zi = zi, link = link)
}
models <- list(
  model("poisson", "count", nested), model("poisson", "count", nested, obs = TRUE),
  model("poisson", "count", nested, weights = TRUE, offset = TRUE), model("binomial", "binary", nested),
  model("binomial", "k", nested, obs = TRUE), model("binomial", "binary", nested, link = "probit"),
  model("binomial", "binary", nested, link = "cloglog"), model("nbinomial", "count.nb", nested),
  model("nbinomial", "count.nb", nested, weights = TRUE), model("Gamma", "positive", nested),
  model("Gamma", "positive", nested, weights = TRUE, offset = TRUE), model("beta", "proportion"),
  model("beta", "proportion", weights = TRUE), model("ordbeta", "cover"), model("betabinomial", "k"),
  model("zeroinflated.poisson", "count.zero"), model("zeroinflated.nbinomial", "count.nb.zero"), model("zeroinflated.binomial", "k.zero"),
  model("zeroinflated.poisson", "count.zero", zi = TRUE), model("zeroinflated.nbinomial", "count.nb.zero", zi = TRUE),
  model("zeroinflated.binomial", "k.zero", zi = TRUE), model("zeroinflated.poisson", "count.zero", obs = TRUE),
  model("zeroinflated.binomial", "k.zero", obs = TRUE, zi = TRUE),
  model("ordinal", "class"), model("ordinal", "class", nested), model("ordinal", "class", weights = TRUE, offset = TRUE),
  model("tweedie", "biomass"), model("tweedie", "biomass", nested), model("tweedie", "biomass", weights = TRUE, offset = TRUE),
  model("hurdle.Gamma", "positive.zero"), model("hurdle.Gamma", "positive.zero", weights = TRUE, offset = TRUE),
  model("hurdle.Gamma", "positive.zero", nested, zi = TRUE))

check <- function(m, REML) {
  trials <- m$response %in% c("k", "k.zero")
  left <- if (trials) sprintf("cbind(%s, size - %s)", m$response, m$response) else m$response
  args <- list(as.formula(paste(left, "~ x", if (m$offset) "+ offset(o)", m$random)), d, REML = REML, add.obs.re = m$obs, cov_ranef = list(sp = tree),
               family = if (m$link == "logit") m$family else binomial(m$link))
  if (m$weights) args$weights <- d$w
  if (m$zi) args$ziformula <- ~ z
  record$points <- list()
  fit <- quiet(do.call(pglmm, args))
  Z <- if (m$zi) as.matrix(record$Z)
  random <- ref_terms(names(fit$sparse$terms), list(), d, tree)
  integrated <- isTRUE(record$points[[1]]$lap$obs.integrated)
  density <- if (integrated) ref_density_obs(m$family) else ref_density(m$family, m$link)
  result <- NULL
  for (reml in unique(vapply(record$points, `[[`, TRUE, "REML"))) {
    for (p in spread(Filter(function(p) p$REML == reml, record$points), 7)) {
      # (Gamma models that approach a shape of infinity: the series of its constant)
      options(large.shape = m$family == "Gamma" && p$phi < 1e-4)
      compared <- compare_laplace(p, random, d[[m$response]], density, dispersions = if (p$lap$has.disp) unname(p$phi),
                                  size = if (trials) d$size else rep(1, n), wt = if (m$weights) d$w else 1, offset = if (m$offset) d$o else 0,
                                  Z = Z)
      largest <- function(g) max(abs(g - compared$reference)[compared$use]) / max(1, abs(compared$reference[compared$use]))
      result <- rbind(result, data.frame(reml = reml, value = compared$value - p$value, fit = largest(compared$fit), tight = largest(compared$tight)))
    }
  }
  data.frame(family = m$family, link = m$link, obs = m$obs, weights = m$weights, offset = m$offset, ziformula = m$zi,
             nested = m$random == nested, REML = REML, points = nrow(result), value = signif(max(abs(result$value)), 2),
             gradient.fit = signif(max(result$fit), 2), gradient.tight = signif(max(result$tight), 2))
}
# (the model matrix of the ziformula, centred and scaled by the fit)
wrap("pglmm_laplace_prep", function(old) function(setup, X, Y, size, family, has.obs, offset = NULL, wt = NULL, Zz = NULL, spec = NULL) {
  record$Z <- Zz
  old(setup, X, Y, size, family, has.obs, offset, wt, Zz, spec)
})
jobs <- expand.grid(REML = c(FALSE, TRUE), m = seq_along(models))
result <- parallel::mclapply(seq_len(nrow(jobs)), function(k) {
  tryCatch(check(models[[jobs$m[k]]], jobs$REML[k]), error = function(e) paste("job", k, conditionMessage(e)))
}, mc.cores = 6, mc.preschedule = FALSE)
failed <- !vapply(result, is.data.frame, TRUE)
if (any(failed)) print(unlist(result[failed]))
result <- do.call(rbind, result[!failed])
options(width = 200)
print(result, row.names = FALSE)
cat(nrow(result), "fits,", sum(result$points), "points,", sum(failed), "errors\n")
