# Covariance matrix of the fixed effects

The covariance matrix of the estimates of the fixed effects (`B.cov` of
the fitted model). For models fitted with `bayes = TRUE`, it is their
posterior covariance matrix: the posterior correlations of INLA (of its
Gaussian approximation), with the posterior standard deviations
(`B.se`).

## Usage

``` r
# S3 method for class 'communityPGLMM'
vcov(object, full = FALSE, ...)
```

## Arguments

- object:

  A model fitted by
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) or
  [`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md).

- full:

  For zero-inflated models fitted with `bayes = FALSE`: `TRUE` gives the
  covariance matrix of the fixed effects and the coefficients of zero
  inflation (logit scale, named `"zi~(Intercept)"`, ...), as
  `vcov(full = TRUE)` of `glmmTMB` (without the variances). Other models
  have only that of the fixed effects (with a warning).

- ...:

  Ignored.

## Value

A matrix, with the names of the fixed effects.
