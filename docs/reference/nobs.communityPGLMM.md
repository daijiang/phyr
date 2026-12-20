# Number of Observation in a communityPGLMM Model

Number of Observation in a communityPGLMM Model

## Usage

``` r
# S3 method for class 'communityPGLMM'
nobs(object, use.fallback = FALSE, ...)
```

## Arguments

- object:

  a fitted model object.

- use.fallback:

  logical: should fallback methods be used to try to guess the value?

- ...:

  further arguments to be passed to methods.

## Value

The number of observations used to fit the model (an integer).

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
#> boundary (singular) fit: the variances of 1|sp, 1|site are (close to) zero; see ?pglmm_is_singular
nobs(fit)
#> [1] 225
```
