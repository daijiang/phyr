# Fixed effects of a fitted pglmm

[`coef()`](https://rdrr.io/r/stats/coef.html) returns the estimates of
the fixed effects as a named vector (as for
[`stats::lm()`](https://rdrr.io/r/stats/lm.html) and
[`stats::glm()`](https://rdrr.io/r/stats/glm.html)), so that functions
that use [`coef()`](https://rdrr.io/r/stats/coef.html) and
[`vcov()`](https://rdrr.io/r/stats/vcov.html) work with these models;
[`fixef()`](https://daijiang.github.io/phyr/reference/fixef.md) returns
them with their standard errors and p-values, and
[`ranef()`](https://daijiang.github.io/phyr/reference/ranef.md) the
estimates of the random effects.
[`df.residual()`](https://rdrr.io/r/stats/df.residual.html) is the
number of observations minus the number of parameters (fixed effects,
variances, and the dispersion of some families), as for lme4.

## Usage

``` r
# S3 method for class 'communityPGLMM'
coef(object, ...)

# S3 method for class 'communityPGLMM'
df.residual(object, ...)
```

## Arguments

- object:

  A model fitted by
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) or
  [`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md).

- ...:

  Ignored.

## Value

[`coef()`](https://rdrr.io/r/stats/coef.html): a named numeric vector;
[`df.residual()`](https://rdrr.io/r/stats/df.residual.html): a number.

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
coef(fit)
#> (Intercept)       shade 
#>  -0.1910424   0.0226918 
df.residual(fit)
#> [1] 219
```
