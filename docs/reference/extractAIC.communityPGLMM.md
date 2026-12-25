# AIC of a communityPGLMM model for drop1() and step()

[`extractAIC()`](https://rdrr.io/r/stats/extractAIC.html) gives the
number of parameters and the AIC of a model fitted by maximum likelihood
(`REML = FALSE`) with `method = "Laplace"` (the defaults), so that
[`stats::drop1()`](https://rdrr.io/r/stats/add1.html) and
[`stats::step()`](https://rdrr.io/r/stats/step.html) can compare models
with different fixed effects. Restricted likelihoods (`REML = TRUE`) of
models with different fixed effects cannot be compared, nor can the
log-likelihoods of PQL fits: these fits, and those with `bayes = TRUE`,
are an error. Refit REML fits by maximum likelihood to use these
functions, e.g. `fit <- update(fit, REML = FALSE)`.

## Usage

``` r
# S3 method for class 'communityPGLMM'
extractAIC(fit, scale = 0, k = 2, ...)
```

## Arguments

- fit:

  A model fitted by
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) or
  [`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md).

- scale:

  Not used.

- k:

  The weight of the number of parameters (2 for AIC, `log(nobs)` for
  BIC).

- ...:

  Not used.

## Value

The number of parameters and the AIC (or the criterion of `k`).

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
extractAIC(fit)
#> [1]   6.0000 938.6402
AIC(fit)
#> [1] 938.6402
drop1(fit)
#> boundary (singular) fit: the variance of 1|sp__ is (close to) zero; see ?pglmm_is_singular
#> Single term deletions
#> 
#> Model:
#> freq ~ shade + (1 | sp__) + (1 | site)
#>        Df    AIC
#> <none>    938.64
#> shade   1 946.06
```
