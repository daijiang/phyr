# Update and refit a pglmm model

Refits a model fitted by
[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) or
[`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md)
with changed arguments, e.g. another formula (`. ~ . + z`),
`REML = FALSE`, other data or another `ziformula`, as
[`stats::update()`](https://rdrr.io/r/stats/update.html). The call of
the model is evaluated in the first of these environments where its
variables (e.g. the data) are found: the environment of its formula (so
that models fitted inside functions can be updated), the global
environment, and where [`update()`](https://rdrr.io/r/stats/update.html)
is called.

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
  change (also those of
  [`pglmm_control()`](https://daijiang.github.io/phyr/reference/pglmm_control.md),
  as `s2.init = 0.1`; a new `control` replaces all these settings of the
  model).

- evaluate:

  If `FALSE`, the updated call is returned instead.

## Value

The refitted model (or its call).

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
# without the phylogenetic term
update(fit, . ~ . - (1 | sp__) + (1 | sp))
#> boundary (singular) fit: the variance of 1|site is (close to) zero; see ?pglmm_is_singular
#> Linear mixed model fit by maximum likelihood
#> 
#> Formula: freq ~ shade + (1 | site) + (1 | sp)
#> 
#> logLik    AIC    BIC 
#> -463.3  936.6  953.7 
#> 
#> Random effects:
#>          Variance Std.Dev
#> 1|site     0.0000  0.0000
#> 1|sp       0.7389  0.8596
#> residual   3.2601  1.8056
#> 
#> Number of observations: 225; groups: site, 15; sp, 15
#> 
#> Fixed effects:
#>                 Value Std.Error Zscore  Pvalue    
#> (Intercept) -0.191042  0.392341 -0.487 0.62631    
#> shade        0.022692  0.006725  3.374 0.00074 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
```
