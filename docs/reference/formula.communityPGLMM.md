# Formula of a fitted pglmm

Formula of a fitted pglmm

## Usage

``` r
# S3 method for class 'communityPGLMM'
formula(x, fixed.only = FALSE, ...)
```

## Arguments

- x:

  A model fitted by
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) or
  [`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md).

- fixed.only:

  Only the fixed effects (`TRUE`), or with the random terms (`FALSE`,
  the default).

- ...:

  Ignored.

## Value

The formula of the model, as given to
[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) (or
[`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md)).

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
formula(fit)
#> freq ~ shade + (1 | sp__) + (1 | site)
#> <environment: 0x77310aaa18>
```
