# Tidy and glance methods for pglmm fits

Methods of the generics
[`tidy()`](https://generics.r-lib.org/reference/tidy.html) and
[`glance()`](https://generics.r-lib.org/reference/glance.html) (package
generics, used by broom and broom.mixed), for models fitted by
[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) and
[`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md).
Among others, they make
[`mice::pool()`](https://amices.org/mice/reference/pool.html) work, to
combine the fits of a model with several candidate phylogenies with
Rubin's rules (treating the trees as imputations).

## Usage

``` r
# S3 method for class 'communityPGLMM'
tidy(
  x,
  effects = c("fixed", "ran_pars"),
  conf.int = FALSE,
  conf.level = 0.95,
  labels = c("phyr", "broom.mixed"),
  exponentiate = FALSE,
  ...
)

# S3 method for class 'communityPGLMM'
glance(x, ...)
```

## Arguments

- x:

  A model fitted by
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) or
  [`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md).

- effects:

  The rows to return: `"fixed"`, `"ran_pars"` (variances and
  correlations of the random terms), or both (default), and `"ran_vals"`
  (the values of
  [`ranef()`](https://daijiang.github.io/phyr/reference/ranef.md) for
  each level, with their conditional, or posterior, standard deviations
  as `std.error`, and a column `level`). For zero-inflated models, the
  fixed effects include the coefficients of zero inflation (logit scale;
  those of `ziformula`, or with `bayes = FALSE` the intercept of a
  constant zi), and a column `component` tells them (`"zi"`) from the
  others (`"cond"`), as `broom.mixed` for `glmmTMB`.

- conf.int:

  Add confidence intervals (`conf.low`, `conf.high`)?

- conf.level:

  Their confidence level.

- labels:

  The labels of the random terms: `"phyr"` (variances, labeled by the
  names of the terms) or `"broom.mixed"` (standard deviations, labeled
  as `broom.mixed`, see Details).

- exponentiate:

  Exponentiate the fixed effects and their confidence intervals (odds
  ratios of binomial models with the logit link, ratios of means with
  the log link; for zero-inflated models, also the odds ratios of the
  coefficients of zero inflation)? The standard errors are those of the
  exponentiated values (delta method), the statistics and p-values those
  of the coefficients, as `broom.mixed`. With `bayes = TRUE`, the
  exponential of the posterior mean.

- ...:

  Ignored.

## Value

A data frame.

## Details

[`tidy()`](https://generics.r-lib.org/reference/tidy.html) gives one row
per fixed effect (`effect = "fixed"`), with its estimate, standard
error, z statistic and p-value, and one row per random term
(`effect = "ran_pars"`, `group` the name of the term as in
[`VarCorr()`](https://daijiang.github.io/phyr/reference/VarCorr.md),
`term = "var"`), with its variance (on the scale of the standardized
covariance matrices for phylogenetic terms, see `standardize_cov` of
[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md)). With
`conf.int = TRUE`, the confidence intervals of
[`confint.communityPGLMM()`](https://daijiang.github.io/phyr/reference/confint.communityPGLMM.md)
(profile likelihood intervals for the variances, which need several fits
of the model).

With `labels = "broom.mixed"`, the rows of the random terms are labeled
as
[`broom.mixed::tidy()`](https://generics.r-lib.org/reference/tidy.html)
labels those of `lme4` fits (with its default `scales = "sdcor"`):
standard deviations, with `group` the grouping variable(s) of the term
(e.g. `"sp__"` for `(1 | sp__)`, `"sp__@site"` for `(1 | sp__@site)`,
and `"Residual"`), and `term` `"sd__(Intercept)"`, `"sd__x"` for a slope
of `x`, or `"sd__Observation"` for the residual standard deviation;
their confidence intervals are the square roots of those of the
variances.

For models fitted with `bayes = TRUE`,
[`tidy()`](https://generics.r-lib.org/reference/tidy.html) gives the
posterior means (or other summaries, see `marginal.summ` of
[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md)) with
the posterior standard deviations of the fixed effects as `std.error`,
no statistic and p-value, and the credible intervals with
`conf.int = TRUE`.
[`glance()`](https://generics.r-lib.org/reference/glance.html) gives
`logLik`, `AIC` and `BIC` for `bayes = FALSE` (see
[`logLik.communityPGLMM()`](https://daijiang.github.io/phyr/reference/logLik.communityPGLMM.md)),
and for `bayes = TRUE` the marginal log-likelihood of INLA as `logLik`,
with `DIC` and `WAIC`.

## Examples

``` r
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
tidy(fit)
#>     effect    group        term   estimate   std.error  statistic      p.value
#> 1    fixed     <NA> (Intercept) -0.1910424 0.392341396 -0.4869291 0.6263086111
#> 2    fixed     <NA>       shade  0.0226918 0.006725212  3.3741393 0.0007404688
#> 3 ran_pars     1|sp         var  0.7389079          NA         NA           NA
#> 4 ran_pars   1|sp__         var  0.0000000          NA         NA           NA
#> 5 ran_pars   1|site         var  0.0000000          NA         NA           NA
#> 6 ran_pars residual         var  3.2600851          NA         NA           NA
glance(fit)
#>   nobs    sigma    logLik      AIC      BIC DIC WAIC df.residual
#> 1  225 1.805571 -463.3201 938.6402 959.1368  NA   NA         219
# \donttest{
# the same model with 10 candidate trees, combined with Rubin's rules
if (requireNamespace("mice", quietly = TRUE)) {
trees <- replicate(10, ape::rcoal(length(phy$tip.label), tip.label = phy$tip.label),
                   simplify = FALSE)
fits <- lapply(trees, function(tr) {
  pglmm(freq ~ shade + (1 | sp__) + (1 | site), data = dat, cov_ranef = list(sp = tr))
})
summary(mice::pool(mice::as.mira(fits)))
}
#> boundary (singular) fit: the variances of 1|sp__, 1|site are (close to) zero; see ?pglmm_is_singular
#> boundary (singular) fit: the variances of 1|sp__, 1|site are (close to) zero; see ?pglmm_is_singular
#> boundary (singular) fit: the variances of 1|sp__, 1|site are (close to) zero; see ?pglmm_is_singular
#> boundary (singular) fit: the variances of 1|sp__, 1|site are (close to) zero; see ?pglmm_is_singular
#> boundary (singular) fit: the variances of 1|sp__, 1|site are (close to) zero; see ?pglmm_is_singular
#> boundary (singular) fit: the variances of 1|sp__, 1|site are (close to) zero; see ?pglmm_is_singular
#> boundary (singular) fit: the variances of 1|sp__, 1|site are (close to) zero; see ?pglmm_is_singular
#> boundary (singular) fit: the variances of 1|sp__, 1|site are (close to) zero; see ?pglmm_is_singular
#> boundary (singular) fit: the variances of 1|sp__, 1|site are (close to) zero; see ?pglmm_is_singular
#> boundary (singular) fit: the variances of 1|sp__, 1|site are (close to) zero; see ?pglmm_is_singular
#>          term   estimate   std.error  statistic      df      p.value
#> 1 (Intercept) -0.1910424 0.392341394 -0.4869291 217.027 0.6268000193
#> 2       shade  0.0226918 0.006725212  3.3741393 217.027 0.0008769658
# }
```
