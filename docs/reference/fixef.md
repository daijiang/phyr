# Extract fixed-effects estimates

Extract the fixed-effects estimates

## Usage

``` r
# S3 method for class 'communityPGLMM'
fixef(object, ...)
```

## Arguments

- object:

  A fitted model with class communityPGLMM.

- ...:

  Ignored.

## Value

A data frame with one row per fixed effect. For `bayes = FALSE`, the
columns `Value` (estimate), `Std.Error`, `Zscore` and `Pvalue` (Wald
test); for `bayes = TRUE`, `Value` (posterior summary, see
`marginal.summ` of
[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md)),
`Std.Error` (posterior standard deviation), and `lower.CI` and
`upper.CI` (95% credible interval).

## Details

Extract the estimates of the fixed-effects parameters from a fitted
model: with their standard errors, Z scores and p-values
(`bayes = FALSE`), or with their posterior standard deviations and 95%
credible intervals (`bayes = TRUE`).
