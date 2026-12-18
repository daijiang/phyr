# AIC of a communityPGLMM model for drop1() and step()

[`extractAIC()`](https://rdrr.io/r/stats/extractAIC.html) gives the
number of parameters and the AIC of a model fitted by maximum likelihood
(`REML = FALSE`) with `method = "Laplace"` (the default), so that
[`stats::drop1()`](https://rdrr.io/r/stats/add1.html) and
[`stats::step()`](https://rdrr.io/r/stats/step.html) can compare models
with different fixed effects. Restricted likelihoods (`REML = TRUE`, the
default of gaussian models) of models with different fixed effects
cannot be compared, nor can the log-likelihoods of PQL fits: these fits,
and those with `bayes = TRUE`, are an error. Refit REML fits by maximum
likelihood to use these functions, e.g.
`fit <- update(fit, REML = FALSE)`.

## Usage

``` r
# S3 method for class 'communityPGLMM'
extractAIC(fit, scale = 0, k = 2, ...)
```

## Arguments

- fit:

  A model fitted by
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) or
  [`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md).

- scale:

  Not used.

- k:

  The weight of the number of parameters (2 for AIC, `log(nobs)` for
  BIC).

- ...:

  Not used.

## Value

The number of parameters and the AIC (or the criterion of `k`).
