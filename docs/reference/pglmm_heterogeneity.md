# Heterogeneity of models with known sampling variances

Summaries of the heterogeneity of a gaussian model fitted by
[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) or
[`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md)
with known sampling variances (`samp_var`), as in a (phylogenetic)
meta-analysis: how much of the variation of the effect sizes beyond
their sampling variances each random term (and the residual) explains,
and the test of residual heterogeneity.
[`summary()`](https://rdrr.io/r/base/summary.html) shows them.

## Usage

``` r
pglmm_heterogeneity(x)

# S3 method for class 'pglmm_heterogeneity'
print(x, digits = max(3, getOption("digits") - 3), ...)
```

## Arguments

- x:

  A gaussian model fitted by
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) or
  [`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md)
  with `samp_var`.

- digits:

  Minimal number of significant digits for printing.

- ...:

  Not used.

## Value

A list of class `"pglmm_heterogeneity"`: `table`, a data frame with one
row per random term, then the residual (unless `add.obs.re = FALSE`) and
`"total"`, and the columns `Variance`, `I2` and `share` (proportions);
`typical.samp_var`, `QE`, `QE.df` and `QE.pvalue`.

## Details

With the sampling variances \\v_i\\, \\W = diag(1 / v_i)\\ and the model
matrix \\X\\ of the fixed effects (\\n\\ rows, \\p\\ columns), \\P = W -
W X (X' W X)^{-1} X' W\\:

- the typical sampling variance is \\\tilde v = (n - p) / tr(P)\\
  (Higgins and Thompson 2002, with the moderators of Nakagawa and Santos
  2012; with an intercept only, \\(n - 1) \sum w_i / ((\sum w_i)^2 -
  \sum w_i^2)\\);

- the variance of each term is that of an average observation: its
  variance times the mean diagonal of its covariance matrix (one with
  `standardize_cov = "diag"`, the default) and, for slopes (`x | sp`),
  the mean of the squares of the covariate;

- `I2` of a term is its variance over the total variance \\\sum_k
  \sigma^2_k + \tilde v\\, so that the `I2` of the terms add up to the
  total \\I^2 = \sum_k \sigma^2_k / (\sum_k \sigma^2_k + \tilde v)\\,
  the proportion of the variance of the effect sizes that is not
  sampling variance (Nakagawa and Santos 2012; the formula of the
  metafor FAQ for `rma.mv()`);

- `share` is the variance of the term over the variance of all the terms
  (without the sampling variances): for the phylogenetic term, the
  phylogenetic heritability \\H^2\\ of Nakagawa and Santos (2012);

- `QE` is the test of residual heterogeneity, \\Q_E = y' P y\\ (the
  response minus its offset), with \\n - p\\ degrees of freedom under
  the null hypothesis that the effect sizes differ only by their
  sampling variances (as
  [`metafor::rma.mv()`](https://wviechtb.github.io/metafor/reference/rma.mv.html)).

## References

Higgins JPT, Thompson SG (2002) Quantifying heterogeneity in a
meta-analysis. Statistics in Medicine 21: 1539-1558.

Nakagawa S, Santos ESA (2012) Methodological issues and advances in
biological meta-analysis. Evolutionary Ecology 26: 1253-1274.

## Examples

``` r
set.seed(1)
phy <- ape::rcoal(40, tip.label = paste0("sp", 1:40))
d <- data.frame(sp = rep(phy$tip.label, each = 2))
d$vi <- runif(nrow(d), 0.05, 0.3) # known sampling variances of the effect sizes
u <- t(chol(ape::vcv(phy, corr = TRUE))) %*% rnorm(40)
d$yi <- 0.2 + 0.5 * u[match(d$sp, phy$tip.label)] + rnorm(nrow(d), 0, sqrt(0.05 + d$vi))
m <- pglmm(yi ~ 1 + (1 | sp__), data = d, cov_ranef = list(sp = phy), samp_var = vi)
#> boundary (singular) fit: the variance of 1|sp is (close to) zero; see ?pglmm_is_singular
pglmm_heterogeneity(m)
#> 
#> Heterogeneity (known sampling variances; typical sampling variance 0.1263):
#>          Variance    I2  share
#> 1|sp      0.00000  0.0%   0.0%
#> 1|sp__    0.31403 58.1%  75.9%
#> residual  0.09996 18.5%  24.1%
#> total     0.41398 76.6% 100.0%
#> Test of residual heterogeneity: QE(df = 79) = 303, p-value < 2.2e-16
```
