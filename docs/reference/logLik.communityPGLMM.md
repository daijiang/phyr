# Log-likelihood of a communityPGLMM Model

The log-likelihood of a model fitted with `bayes = FALSE` (the
restricted log-likelihood if `REML = TRUE`), with the number of
parameters as attribute `df`, so that
[`stats::AIC()`](https://rdrr.io/r/stats/AIC.html) gives `x$AIC`. For
the families other than gaussian, it is the approximate log-likelihood
calculated by
[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md): with
`method = "Laplace"` (the default), the Laplace approximation of the
marginal log-likelihood (the same as
[`lme4::glmer()`](https://rdrr.io/pkg/lme4/man/glmer.html) and
`glmmTMB()` with `REML = FALSE`), and `df` is the number of fixed
effects, variances and dispersion parameters (`theta`, `shape`, `phi`,
`zi`); with `method = "PQL"` (binomial and poisson models), the
log-likelihood of the gaussian model of the working response, which is
not comparable with that of other software nor between models (a warning
is given; [`anova()`](https://rdrr.io/r/stats/anova.html) refuses PQL
fits). The number of observations is attribute `nobs`, so that
[`stats::BIC()`](https://rdrr.io/r/stats/AIC.html) gives `x$BIC`. For
models fitted with `bayes = TRUE` it is an error: the marginal
log-likelihood of INLA is `x$logLik`, and the DIC and WAIC are `x$DIC`
and `x$WAIC`.

## Usage

``` r
# S3 method for class 'communityPGLMM'
logLik(object, ...)
```

## Arguments

- object:

  A fitted model with class communityPGLMM.

- ...:

  Additional arguments, currently ignored.

## Value

An object of class `logLik`.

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
logLik(fit)
#> 'log Lik.' -463.3201 (df=6)
```
