# Posterior draws of the parameters of a Bayesian model

Draws from the posterior of the fixed effects, the variances of the
random terms and the other parameters of a model fitted by
[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) or
[`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md)
with `bayes = TRUE`, e.g. to compute the posterior of a function of
several parameters.

## Usage

``` r
pglmm_posterior_draws(object, ndraws = 1000)
```

## Arguments

- object:

  A model fitted with `bayes = TRUE` (and `posterior.sample = TRUE`, the
  default).

- ndraws:

  Number of draws.

## Value

A data frame with one row per draw and one column per parameter, with
the names of [`confint()`](https://rdrr.io/r/stats/confint.html): the
fixed effects, the variances of the random terms (and `residual`), and
if the model has them, ranges, `rho` and correlations of random terms,
the dispersion parameter (`theta`, `shape` or `phi`), the `power` of
Tweedie models, the cutpoints `cutzero` and `cutone` of ordered beta
models and those of ordinal models (e.g. `low|medium`, without the first
one, 0), and the probability of zero inflation `zi` (or the coefficients
of `ziformula`, `zi~...`). Use
[`set.seed()`](https://rdrr.io/r/base/Random.html) for reproducible
draws.

## Details

The values of a row are drawn together, so that correlations between the
parameters are kept (those between the variances and other
hyperparameters approximately: INLA explores them on a grid). The
distribution of each parameter is its posterior in the fitted model, the
one of [`confint()`](https://rdrr.io/r/stats/confint.html) and
[`summary()`](https://rdrr.io/r/base/summary.html). INLA is not run
again.

For draws of the fitted values or predictions, use
[simulate()](https://daijiang.github.io/phyr/reference/simulate.communityPGLMM.md)
with `full = TRUE`, or the intervals of
[predict()](https://daijiang.github.io/phyr/reference/predict.communityPGLMM.md);
for the credible intervals of the parameters with other levels,
`confint(fit, level = 0.8)`.

## See also

[`plot_bayes()`](https://daijiang.github.io/phyr/reference/plot_bayes.md),
[`confint.communityPGLMM()`](https://daijiang.github.io/phyr/reference/confint.communityPGLMM.md)

## Examples

``` r
# \donttest{
if (requireNamespace("INLA", quietly = TRUE)) {
  dat <- data.frame(
    site = rep(rownames(comm_a), times = ncol(comm_a)),
    sp = rep(colnames(comm_a), each = nrow(comm_a)),
    freq = unlist(comm_a, use.names = FALSE)
  )
  dat$shade <- envi$shade[match(dat$site, envi$site)]
  phy <- ape::keep.tip(phylotree, unique(dat$sp))
  fit <- pglmm(freq ~ shade + (1 | sp__) + (1 | site), data = dat,
    cov_ranef = list(sp = phy), bayes = TRUE)
  draws <- pglmm_posterior_draws(fit, ndraws = 2000)
  head(draws)
  # an 80% credible interval
  quantile(draws$shade, c(0.1, 0.9))
  # the proportion of the variance among species that is phylogenetic
  quantile(draws[["1|sp__"]] / (draws[["1|sp"]] + draws[["1|sp__"]]), c(0.025, 0.5, 0.975))
}
#>        2.5%         50%       97.5% 
#> 0.006507277 0.736617467 0.999256888 
# }
```
