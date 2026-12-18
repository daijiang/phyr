# Prior weights of a communityPGLMM model

The prior weights of the fit (`weights` of
[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md); for
binomial models, the numbers of trials, also of
`cbind(successes, failures)`, as
[`glm()`](https://rdrr.io/r/stats/glm.html) and `lme4`), one per
observation used, and 1 for all observations of a fit without weights.
With `na.action = na.exclude`, `NA` for the rows with missing values (as
[`fitted()`](https://rdrr.io/r/stats/fitted.values.html)).

## Usage

``` r
# S3 method for class 'communityPGLMM'
weights(object, ...)
```

## Arguments

- object:

  A model fitted by
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) or
  [`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md).

- ...:

  Not used.

## Value

A numeric vector.
