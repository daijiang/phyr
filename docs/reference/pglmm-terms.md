# Terms and model matrix of the fixed effects of a PGLMM

[`terms()`](https://rdrr.io/r/stats/terms.html) gives the terms object
of the fixed effects of a model fitted by
[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) or
[`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md),
and [`model.matrix()`](https://rdrr.io/r/stats/model.matrix.html) its
design matrix of the fixed effects. They are used, with
[vcov()](https://daijiang.github.io/phyr/reference/vcov.communityPGLMM.md)
and [fixef()](https://daijiang.github.io/phyr/reference/fixef.md), by
packages such as emmeans, marginaleffects and effects (see
[pglmm-packages](https://daijiang.github.io/phyr/reference/pglmm-packages.md)).

## Usage

``` r
# S3 method for class 'communityPGLMM'
terms(x, fixed.only = TRUE, ...)

# S3 method for class 'communityPGLMM'
model.matrix(object, ...)
```

## Arguments

- x, object:

  A model fitted by
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) or
  [`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md).

- fixed.only:

  Only `TRUE` (the fixed effects) is available.

- ...:

  Ignored.

## Value

[`terms()`](https://rdrr.io/r/stats/terms.html): a terms object;
[`model.matrix()`](https://rdrr.io/r/stats/model.matrix.html): the
design matrix of the fixed effects, with one row per observation used in
the fit.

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
terms(fit)
#> freq ~ shade
#> attr(,"variables")
#> list(freq, shade)
#> attr(,"factors")
#>       shade
#> freq      0
#> shade     1
#> attr(,"term.labels")
#> [1] "shade"
#> attr(,"order")
#> [1] 1
#> attr(,"intercept")
#> [1] 1
#> attr(,"response")
#> [1] 1
#> attr(,".Environment")
#> <environment: 0x772bd7cfc8>
#> attr(,"predvars")
#> list(freq, shade)
#> attr(,"dataClasses")
#>      freq     shade 
#> "numeric" "numeric" 
head(model.matrix(fit))
#>   (Intercept) shade
#> 1           1  20.9
#> 2           1  45.1
#> 3           1  58.9
#> 4           1  19.7
#> 5           1  56.6
#> 6           1  87.0
```
