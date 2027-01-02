# Residual standard deviation and deviance of a communityPGLMM model

[`sigma()`](https://rdrr.io/r/stats/sigma.html) gives the residual
standard deviation of gaussian models, as
[`lme4::sigma()`](https://rdrr.io/pkg/lme4/man/sigma.html): the square
root of `s2resid` (the posterior summary for `bayes = TRUE`). For Gamma
and hurdle Gamma models it is the square root of the dispersion
(`1 / shape`, as [`sigma()`](https://rdrr.io/r/stats/sigma.html) of
[`lme4::glmer()`](https://rdrr.io/pkg/lme4/man/glmer.html) and
`glmmTMB`). As [`sigma()`](https://rdrr.io/r/stats/sigma.html) of
`glmmTMB`, it is the dispersion parameter `theta` of negative binomial
models (also zero-inflated ones), the precision parameter `phi` of beta,
ordered beta and beta-binomial models, and the dispersion `phi` of
Tweedie models (whose variance is `phi * mu^power`); 1 for binomial,
ordinal and poisson models and the zero-inflated versions (no dispersion
parameter). The probability of zero inflation `zi` is not part of
[`sigma()`](https://rdrr.io/r/stats/sigma.html).

## Usage

``` r
# S3 method for class 'communityPGLMM'
sigma(object, ...)

# S3 method for class 'communityPGLMM'
deviance(object, ...)
```

## Arguments

- object:

  A model fitted by
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) or
  [`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md).

- ...:

  Not used.

## Value

A number.

## Details

[`deviance()`](https://rdrr.io/r/stats/deviance.html) gives minus twice
the log-likelihood (the restricted log-likelihood for `REML = TRUE`) of
models fitted with `bayes = FALSE`, as
[`deviance()`](https://rdrr.io/r/stats/deviance.html) of `lme4` for
maximum likelihood fits; `NA` for `bayes = TRUE`. For PQL fits it is
that of the gaussian model of the working response, with the warning of
[`logLik.communityPGLMM()`](https://daijiang.github.io/phyr/reference/logLik.communityPGLMM.md).
The deviance residuals are given by
[`residuals.communityPGLMM()`](https://daijiang.github.io/phyr/reference/residuals.communityPGLMM.md).

## Examples

``` r
set.seed(1)
d <- data.frame(sp = rep(paste0("sp", 1:10), 5), site = rep(paste0("s", 1:5), each = 10))
d$y <- rnorm(50) + rnorm(10)[as.integer(factor(d$sp))]
m <- pglmm(y ~ 1 + (1 | sp) + (1 | site), data = d)
#> boundary (singular) fit: the variance of 1|site is (close to) zero; see ?pglmm_is_singular
sigma(m)
#> [1] 0.8458399
deviance(m)
#> [1] 143.8521
```
