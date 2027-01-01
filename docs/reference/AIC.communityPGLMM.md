# AIC and BIC of communityPGLMM models

The AIC and BIC of one model, or a table of those of several models, as
[`stats::AIC()`](https://rdrr.io/r/stats/AIC.html) and
[`stats::BIC()`](https://rdrr.io/r/stats/AIC.html). Those of models
fitted by REML (`REML = TRUE`) can only be compared between models with
the same fixed effects, all fitted by REML: with several models, a
warning is given when their fixed effects differ, or when others are
fitted by maximum likelihood (`REML = FALSE`, the default). Fit the
models by maximum likelihood then, e.g. `update(fit, REML = FALSE)`;
[`anova()`](https://rdrr.io/r/stats/anova.html) does it itself. There is
no warning when the AIC of each model is computed with its own call,
e.g. `AIC(fit1) - AIC(fit2)`, or by other packages.

## Usage

``` r
# S3 method for class 'communityPGLMM'
AIC(object, ..., k = 2)

# S3 method for class 'communityPGLMM'
BIC(object, ...)
```

## Arguments

- object:

  A model fitted by
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) or
  [`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md)
  with `bayes = FALSE`.

- ...:

  Other models fitted to the same data.

- k:

  The weight of the number of parameters (2 for AIC).

## Value

With one model, its AIC or BIC; with several, a data frame with the
number of parameters (`df`) and the AIC or BIC of each.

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
fit0 <- pglmm(freq ~ shade + (1 | sp) + (1 | site), data = dat)
#> boundary (singular) fit: the variance of 1|site is (close to) zero; see ?pglmm_is_singular
AIC(fit0, fit)
#>      df      AIC
#> fit0  5 936.6402
#> fit   6 938.6402
BIC(fit0, fit)
#>      df      BIC
#> fit0  5 953.7207
#> fit   6 959.1368
```
