# Prior weights of a communityPGLMM model

The prior weights of the fit (`weights` of
[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md); for
binomial proportions, the numbers of trials), one per observation used,
and 1 for all observations of a fit without weights.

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
