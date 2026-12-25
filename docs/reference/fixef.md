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
fixef(fit)
#>                  Value   Std.Error     Zscore       Pvalue
#> (Intercept) -0.1910424 0.392341396 -0.4869291 0.6263086111
#> shade        0.0226918 0.006725212  3.3741393 0.0007404688
```
