# Prior weights of a communityPGLMM model

The prior weights of the fit (`weights` of
[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md); for
binomial models, the numbers of trials, also of
`cbind(successes, failures)`, as
[`glm()`](https://rdrr.io/r/stats/glm.html) and `lme4`), one per
observation used, and 1 for all observations of a fit without weights.
With `na.action = na.exclude`, `NA` for the rows with missing values (as
[`fitted()`](https://rdrr.io/r/stats/fitted.values.html)).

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
head(weights(fit))
#> [1] 1 1 1 1 1 1
```
