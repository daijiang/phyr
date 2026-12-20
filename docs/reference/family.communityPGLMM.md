# Family Objects for communityPGLMM objects

Family Objects for communityPGLMM objects

## Usage

``` r
# S3 method for class 'communityPGLMM'
family(object, ...)
```

## Arguments

- object:

  the function `family` accesses the `family` objects which are stored
  within objects created by modelling functions (e.g., `glm`).

- ...:

  further arguments passed to methods.

## Value

An object of class `family` (see
[`stats::family()`](https://rdrr.io/r/stats/family.html)), with the
estimated dispersion parameter of the families that have one (e.g. the
`theta` of negative binomial models).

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
family(fit)
#> 
#> Family: gaussian 
#> Link function: identity 
#> 
```
