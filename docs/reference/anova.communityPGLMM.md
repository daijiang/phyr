# Likelihood ratio tests of nested models

Compares models fitted by
[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) (or
[`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md))
to the same data, with likelihood ratio tests of each model against the
previous one (in the order of their number of parameters), as
[`anova()`](https://rdrr.io/r/stats/anova.html) of lme4.

## Usage

``` r
# S3 method for class 'communityPGLMM'
anova(object, ..., refit = TRUE)
```

## Arguments

- object:

  A model fitted by
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) or
  [`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md).

- ...:

  Other models fitted to the same data.

- refit:

  Refit the REML fits by maximum likelihood when the fixed effects of
  the models differ, or when some of the models are fitted by REML and
  others by maximum likelihood.

## Value

A data frame of class `anova`, with the number of parameters, `AIC`,
`BIC` (with `log(nobs)`), the log-likelihood, the deviance (minus twice
the log-likelihood), and the likelihood ratio statistic `Chisq`, its
degrees of freedom and p-value.

## Details

The models must have been fitted with `bayes = FALSE`, and binomial and
poisson models with `method = "Laplace"` (the log-likelihood of PQL is
not that of the model). Restricted log-likelihoods (`REML = TRUE`) can
only be compared between models with the same fixed effects: when the
fixed effects differ, the REML fits are refitted by maximum likelihood
(`refit = TRUE`, with
[`update()`](https://rdrr.io/r/stats/update.html)), with a message.

When the models differ by the variance of a random term, the null value
(a variance of zero) is at the boundary of its range, and the p-value of
the chi-square test is conservative: for one variance, it is about twice
the correct one (see also
[`pglmm_profile_LRT()`](https://daijiang.github.io/phyr/reference/pglmm-profile-LRT.md),
which halves it).

The models must be fitted to the same data (observations, response,
numbers of trials, weights and sampling variances), or it is an error.
The chi-square test is only valid for nested models (the smaller one is
the larger one with some parameters fixed), which is not checked; for
others, compare their `AIC`.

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
anova(fit0, fit)
#> fit0: freq ~ shade + (1 | sp) + (1 | site)
#> fit: freq ~ shade + (1 | sp__) + (1 | site)
#> 
#>      npar    AIC    BIC  logLik deviance Chisq Df Pr(>Chisq)
#> fit0    5 936.64 953.72 -463.32   926.64                    
#> fit     6 938.64 959.14 -463.32   926.64     0  1          1
```
