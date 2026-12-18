# Summary information of fitted model

The variances of random terms that are printed are those of
[`VarCorr()`](https://daijiang.github.io/phyr/reference/VarCorr.md). For
a term with a covariance matrix (e.g. `1|sp__`) they are on the scale of
the standardized matrix: with the default `standardize_cov = "diag"` of
[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md), the
variance of an average level, comparable with the variances of other
terms; with `"det"` or `"none"`, multiply them by `scale_factors` of the
fitted model first (see the Details of
[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md)).

## Usage

``` r
# S3 method for class 'communityPGLMM'
summary(object, digits = max(3, getOption("digits") - 3), ...)

# S3 method for class 'summary.communityPGLMM'
print(x, digits = x$digits, ...)
```

## Arguments

- object:

  A fitted model with class communityPGLMM.

- digits:

  Minimal number of significant digits for printing, as in
  [`print.default`](https://rdrr.io/r/base/print.default.html).

- ...:

  Additional arguments, currently ignored.

- x:

  Output of [`summary()`](https://rdrr.io/r/base/summary.html).

## Value

An object of class `summary.communityPGLMM`, printed by its
[`print()`](https://rdrr.io/r/base/print.html) method: a list with the
fitted model (`fit`), the table of the fixed effects (`coefficients`, as
[`fixef()`](https://daijiang.github.io/phyr/reference/fixef.md)), the
variances of the random terms (`varcor`, as
[`VarCorr()`](https://daijiang.github.io/phyr/reference/VarCorr.md)),
for models with known sampling variances (`samp_var`) the heterogeneity
statistics of
[`pglmm_heterogeneity()`](https://daijiang.github.io/phyr/reference/pglmm_heterogeneity.md)
(`heterogeneity`: the I2 of each term and the test of residual
heterogeneity, also printed), and `digits`.
