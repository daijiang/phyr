# Autocorrelation in time (AR1) for a random term of pglmm()

Gives the times of the levels of a temporal random term of
[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) such as
`(1 | year__)`, given as `cov_ranef = list(year = pglmm_ar1())`. The
term is then a first-order autoregressive process (AR1) over time, whose
variance and correlation `rho` between consecutive times are estimated.
As for phylogenetic and spatial terms (see
[`pglmm_mesh()`](https://daijiang.github.io/phyr/reference/pglmm_mesh.md)),
`(1 | year__)` fits two terms: `1|year__`, the AR1 process, and
`1|year`, independent among levels.

## Usage

``` r
pglmm_ar1(
  times = NULL,
  data = NULL,
  group = NULL,
  rho = NULL,
  share_rho = TRUE
)
```

## Arguments

- times:

  The time (or the position along a line) of each level of the grouping
  variable: `NULL` (default) when the levels are numbers (e.g. years),
  which are then the times; a named numeric vector (names: the levels);
  or a one-sided formula such as `~ week`, with `data` and `group` (a
  factor with numbers as levels gives these numbers). Times without data
  (e.g. future years to predict) can be included.

- data, group:

  With a formula as `times`: the data (e.g. those of
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md)) and
  the name of its column of the levels. Each level must have a single
  time.

- rho:

  A fixed correlation, not estimated; `NULL` (default): estimated.

- share_rho:

  If `TRUE` (default), the temporal terms of the grouping variable (e.g.
  `1|year__` and `1|sp__@year__`) have the same `rho`; `FALSE`: one for
  each term.

## Value

An object of class `pglmm_ar1`.

## Details

The correlation between the values at times `t` and `t'` is
`rho^|t - t'|`, in the units of the times (for consecutive years, `rho`
is the correlation from one year to the next, the AR1 of
`glmmTMB::ar1()` and of INLA). Gaps and unequal steps are allowed (a
continuous-time AR1, or Ornstein-Uhlenbeck process); `rho` can be
negative only when the smallest step is one unit and the others are
whole numbers. Times can be in any unit (e.g. dates in days for yearly
surveys): `rho` is then per unit (per day; `rho^365.25` per year), and
the fit does not depend on the units. The precision matrix of the
process is tridiagonal, so that long series are fast.

The "times" can also be positions along a line, for a spatial term of
sites on a transect, a coast, a river without branches, or a gradient of
elevation or depth:
`cov_ranef = list(site = pglmm_ar1(~ km, data = d, group = "site"))`
with `(1 | site__)`. The correlation `rho^distance` is the exponential
one, `exp(-distance / scale)` with `scale = -1 / log(rho)`. For sites on
a map (two coordinates), use
[`pglmm_mesh()`](https://daijiang.github.io/phyr/reference/pglmm_mesh.md).

It works for gaussian models, the other families with the Laplace
approximation, and `bayes = TRUE` (INLA's `"ar1"` model, for times that
are whole numbers; the prior of `rho` is INLA's default). Not yet with
`method = "PQL"` or with sampling variances (`samp_var`). In the fitted
model, [`summary()`](https://rdrr.io/r/base/summary.html) gives `rho`,
[`ranef()`](https://daijiang.github.io/phyr/reference/ranef.md) the
values of the process at the times of the levels,
[`confint()`](https://rdrr.io/r/stats/confint.html) a profile interval
of `rho` (row `"1|year__:rho"`), and
[`predict()`](https://rdrr.io/r/stats/predict.html) and
[`simulate()`](https://rdrr.io/r/stats/simulate.html) with `newdata` the
values at the times of the fit and at the other times given to
`pglmm_ar1(times = )`.

Nested terms give each level of another variable its own process over
time, all with the same variance and `rho`: `(1 | sp@year__)`,
independent among species (`ar1(year + 0 | sp)` in glmmTMB);
`(1 | sp__@year__)`, with the phylogeny of the species, so that closely
related species change in similar ways over time (the covariance of
species i at time t and species j at time t' is `V[i, j] rho^|t - t'|`);
and `(1 | site@year__)`, for sites. They are in addition to the terms of
the variables themselves, e.g.
`(1 | sp__) + (1 | year__) + (1 | sp__@year__)`. Combinations without
data are no problem, and
[`predict()`](https://rdrr.io/r/stats/predict.html) gives the values of
the levels of the fit at any time of `pglmm_ar1(times = )`.

With a mesh for the sites, `(1 | site__@year__)` is a space-time term: a
spatial field that changes over time (the covariance of sites s and s'
at times t and t' is that of their distance, see
[`pglmm_mesh()`](https://daijiang.github.io/phyr/reference/pglmm_mesh.md),
times `rho^|t - t'|`), with its variance, range and `rho` estimated. It
is the model of the AR1 spatiotemporal fields of sdmTMB
(`spatiotemporal = "ar1"`), and the likelihood and the estimates are the
same with the same mesh. The sites can be the same every year, some of
them missing in some years, or new ones each year. Add `(1 | site__)`
for the spatial pattern that all the years have in common, and
`(1 | year__)` for the changes that all the sites have in common; the
data need repeated years over many sites to separate them.
[`predict()`](https://rdrr.io/r/stats/predict.html) gives maps for any
site and any time of `pglmm_ar1(times = )`.

By default (`share_rho = TRUE`), all the temporal terms of the variable
have one `rho`, as the spatial terms of a mesh have one range: a `rho`
for each term is often poorly determined, and tests of a term with its
own `rho` find effects that are not there more often (the `rho` of a
term without variance is not defined; in simulations of 15 species over
12 years without a nested effect, 15% instead of 10% of the tests of
`1|sp@year__` had P \< 0.05, and 9% instead of 6% of those of
`1|sp__@year__`; with 20 sites over 10 years, 13% instead of 7% of those
of `1|site__@year__`, for the range and `rho`). For small data sets,
prefer
[`pglmm_boot_LRT()`](https://daijiang.github.io/phyr/reference/pglmm_boot_LRT.md)
to
[`pglmm_profile_LRT()`](https://daijiang.github.io/phyr/reference/pglmm-profile-LRT.md),
look at the profile interval of `rho`
([`confint()`](https://rdrr.io/r/stats/confint.html)), and fix `rho`
when the data say little about it. INLA cannot share `rho` between
terms: with `bayes = TRUE`, each term has its own.

## See also

The vignette "Phylogenetic, spatial and temporal models with pglmm()"

## Examples

``` r
# \donttest{
set.seed(1)
d <- expand.grid(sp = paste0("sp", 1:10), year = 2001:2030)
u <- as.vector(arima.sim(list(ar = 0.7), n = 30, sd = sqrt(1 - 0.7^2)))
d$x <- rnorm(nrow(d))
d$y <- 0.5 * d$x + u[d$year - 2000] + rnorm(10)[as.integer(d$sp)] + rnorm(nrow(d))
fit <- pglmm(y ~ x + (1 | sp) + (1 | year__), data = d, cov_ranef = list(year = pglmm_ar1()))
#> boundary (singular) fit: the variance of 1|year is (close to) zero; see ?pglmm_is_singular
summary(fit)
#> Linear mixed model fit by maximum likelihood
#> 
#> Formula: y ~ x + (1 | sp) + (1 | year__)
#> 
#> logLik    AIC    BIC 
#> -482.7  979.4 1005.3 
#> 
#> Random effects:
#>          Variance Std.Dev
#> 1|sp       0.9263  0.9625
#> 1|year     0.0000  0.0000
#> 1|year__   0.5944  0.7709
#> residual   1.1409  1.0681
#> 
#> Correlation of the AR1 terms (rho) (estimated):
#>             rho
#> 1|year__ 0.6422
#> 
#> Number of observations: 300; groups: sp, 10; year, 30
#> 
#> Fixed effects:
#>               Value Std.Error Zscore   Pvalue    
#> (Intercept) 0.70284   0.42254  1.663   0.0962 .  
#> x           0.52053   0.06662  7.813 5.56e-15 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
confint(fit, parm = "1|year__:rho")
#>                  2.5 %    97.5 %
#> 1|year__:rho 0.3027756 0.9198339
# the changes over time of each species, similar in related species
tree <- ape::rcoal(10, tip.label = paste0("sp", 1:10))
fit2 <- pglmm(y ~ x + (1 | sp__) + (1 | year__) + (1 | sp__@year__), data = d,
              cov_ranef = list(sp = tree, year = pglmm_ar1()))
#> boundary (singular) fit: the variances of 1|sp__, 1|year are (close to) zero; see ?pglmm_is_singular
summary(fit2)
#> Linear mixed model fit by maximum likelihood
#> 
#> Formula: y ~ x + (1 | sp__) + (1 | year__) + (1 | sp__@year__)
#> 
#> logLik    AIC    BIC 
#> -480.8  979.6 1013.0 
#> 
#> Random effects:
#>               Variance Std.Dev
#> 1|sp            0.9063  0.9520
#> 1|sp__          0.0000  0.0000
#> 1|year          0.0000  0.0000
#> 1|year__        0.5482  0.7404
#> 1|sp__@year__   0.1759  0.4194
#> residual        1.0677  1.0333
#> 
#> Correlation of the AR1 terms (rho) (estimated):
#>                 rho
#> 1|year__      0.672
#> 1|sp__@year__ 0.672
#> (1|year__, 1|sp__@year__: one rho, year:rho in confint())
#> 
#> Number of observations: 300; groups: sp, 10; year, 30
#> (maximum likelihood underestimates variances with few levels (sp, 10):
#>  use REML = TRUE if they are of interest)
#> 
#> Fixed effects:
#>               Value Std.Error Zscore   Pvalue    
#> (Intercept) 0.72753   0.43955  1.655   0.0979 .  
#> x           0.53458   0.06646  8.043 8.76e-16 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
# }
```
