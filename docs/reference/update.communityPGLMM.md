# Update and refit a pglmm model

Refits a model fitted by
[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) or
[`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md)
with changed arguments, e.g. another formula (`. ~ . + z`),
`REML = FALSE`, other data or another `ziformula`, as
[`stats::update()`](https://rdrr.io/r/stats/update.html). The call of
the model is evaluated, as
[`update()`](https://rdrr.io/r/stats/update.html) of `lme4`, in the
environment of its formula (so that models fitted inside functions can
be updated), then in the global environment, then where
[`update()`](https://rdrr.io/r/stats/update.html) is called.

## Usage

``` r
# S3 method for class 'communityPGLMM'
update(object, formula., ..., evaluate = TRUE)
```

## Arguments

- object:

  A model fitted by
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) or
  [`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md).

- formula.:

  Changes to the formula (see
  [`stats::update.formula()`](https://rdrr.io/r/stats/update.formula.html)).

- ...:

  Other arguments of
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) to
  change.

- evaluate:

  If `FALSE`, the updated call is returned instead.

## Value

The refitted model (or its call).
