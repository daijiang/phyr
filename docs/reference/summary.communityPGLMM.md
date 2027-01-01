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

## Details

For models fitted by maximum likelihood (`REML = FALSE`, the default), a
note gives the grouping variables with few levels: less than 10, or less
than 30 species for phylogenetic terms (less than 100 for
[`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md),
with one value per species). Their variances are underestimated, by more
than about 10% compared with `REML = TRUE` in simulations.

## Examples

``` r
# community data: abundance of each species at each site
dat <- data.frame(
  site = rep(rownames(comm_a), times = ncol(comm_a)),
  sp = rep(colnames(comm_a), each = nrow(comm_a)),
  freq = unlist(comm_a, use.names = FALSE)
)
dat$shade <- envi$shade[match(dat$site, envi$site)]
phy <- ape::keep.tip(phylotree, unique(dat$sp))
fit <- pglmm(freq ~ shade + (1 | sp__) + (1 | site),
  data = dat, cov_ranef = list(sp = phy)
)
#> boundary (singular) fit: the variances of 1|sp__, 1|site are (close to) zero; see ?pglmm_is_singular
summary(fit)
#> Linear mixed model fit by maximum likelihood
#> 
#> Formula: freq ~ shade + (1 | sp__) + (1 | site)
#> 
#> logLik    AIC    BIC 
#> -463.3  938.6  959.1 
#> 
#> Random effects:
#>          Variance Std.Dev
#> 1|sp       0.7389  0.8596
#> 1|sp__     0.0000  0.0000
#> 1|site     0.0000  0.0000
#> residual   3.2601  1.8056
#> 
#> Number of observations: 225; groups: sp, 15; site, 15
#> (maximum likelihood underestimates variances with few levels (sp, 15):
#>  use REML = TRUE if they are of interest)
#> 
#> Fixed effects:
#>                 Value Std.Error Zscore  Pvalue    
#> (Intercept) -0.191042  0.392341 -0.487 0.62631    
#> shade        0.022692  0.006725  3.374 0.00074 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
```
