# Tidy and glance methods for phylogenetic signal

Methods of the generics
[`tidy()`](https://generics.r-lib.org/reference/tidy.html) and
[`glance()`](https://generics.r-lib.org/reference/glance.html) (package
generics, used by broom) for the results of
[`phylo_signal()`](https://daijiang.github.io/phyr/reference/phylo_signal.md),
to get them as one-row data frames. The columns are the same for lambda
and K, with or without test, so the results of several traits (or of
both methods) can be combined with
[`rbind()`](https://rdrr.io/r/base/cbind.html) or
[`dplyr::bind_rows()`](https://dplyr.tidyverse.org/reference/bind_rows.html).

## Usage

``` r
# S3 method for class 'phylo_signal'
tidy(x, ...)

# S3 method for class 'phylo_signal'
glance(x, ...)

# S3 method for class 'phylo_signal'
nobs(object, ...)
```

## Arguments

- x:

  An object of class "phylo_signal", from
  [`phylo_signal()`](https://daijiang.github.io/phyr/reference/phylo_signal.md).

- ...:

  Ignored.

- object:

  An object of class "phylo_signal".

## Value

A data frame with one row
([`nobs()`](https://rdrr.io/r/stats/nobs.html): a number).

## Details

[`tidy()`](https://generics.r-lib.org/reference/tidy.html) gives `term`
(`"lambda"` or `"K"`), `estimate`, `statistic` (the likelihood ratio of
the test of lambda = 0; `NA` for K, whose test has no statistic other
than K itself), `p.value` and `method` (the test). Without test
(`test = FALSE`), `statistic`, `p.value` and `method` are `NA`.

[`glance()`](https://generics.r-lib.org/reference/glance.html) gives
`nobs` (the number of species), `sig2`, `logLik`, `logLik0` (the
log-likelihood at lambda = 0, for lambda with test) and `nsim` (the
number of randomizations, for K with test); `NA` where they do not
apply. For K, `sig2` and `logLik` are `NA` without standard errors (see
[`phylo_signal()`](https://daijiang.github.io/phyr/reference/phylo_signal.md)).

[`nobs()`](https://rdrr.io/r/stats/nobs.html) gives the number of
species too.

## Examples

``` r
set.seed(1)
phy <- ape::rcoal(100)
dat <- data.frame(sp = phy$tip.label, se = runif(100, 0.1, 0.3))
dat$mass <- as.vector(t(chol(ape::vcv(phy))) %*% rnorm(100)) + rnorm(100, 0, dat$se)
dat$len <- rnorm(100)

fit <- phylo_signal(mass, phy, se = se, data = dat, species = sp)
tidy(fit)
#>     term estimate statistic     p.value                             method
#> 1 lambda  1.00023  88.56486 4.91951e-21 Likelihood-ratio test (lambda = 0)
glance(fit)
#>   nobs     sig2    logLik  logLik0 nsim
#> 1  100 1.564193 -46.17107 -90.4535   NA

# several traits in one data frame
do.call(rbind, lapply(c("mass", "len"), function(v) {
  cbind(trait = v, tidy(phylo_signal(v, phy, data = dat, species = sp)))
}))
#>   trait   term  estimate statistic      p.value
#> 1  mass lambda 0.9707713  83.84936 5.339477e-20
#> 2   len lambda 0.0000000   0.00000 1.000000e+00
#>                               method
#> 1 Likelihood-ratio test (lambda = 0)
#> 2 Likelihood-ratio test (lambda = 0)
```
